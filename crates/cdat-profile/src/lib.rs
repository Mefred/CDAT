//! Canonical CDVP 1.0 through 1.7 subsets. See docs/profile-format.md.
use cdat_core::{MAX_VERTICES, RATE};
use sha2::{Digest, Sha256};

const IDS: [[u8; 4]; 12] = [
    *b"META", *b"BASE", *b"CHRT", *b"VERT", *b"SIMP", *b"INDX", *b"RSNS", *b"GLOT", *b"NOIS",
    *b"TRAN", *b"SAFE", *b"HASH",
];
pub const LIMIT: usize = 4096;
type Result<T> = std::result::Result<T, &'static str>;
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HarmonicBalance {
    /// Global, low, central and high pitch median H2-H4 relative to H1.
    pub levels: [[f32; 3]; 4],
    pub counts: [u32; 3],
}
impl HarmonicBalance {
    pub fn at(&self, relative: f32) -> [f32; 3] {
        let (side, t) = if relative < 1. {
            (0, (1. - relative) / 0.18)
        } else {
            (2, (relative - 1.) / 0.30)
        };
        let interpolate = |i: usize, j: usize| {
            let n = self.counts[i] as f32;
            let global = self.levels[0][j];
            global + (self.levels[i + 1][j] - global) * (n / (n + 250.))
        };
        std::array::from_fn(|j| {
            let mid = interpolate(1, j);
            mid + (interpolate(side, j) - mid) * t.clamp(0., 1.)
        })
    }
}
#[derive(Debug, Clone, PartialEq)]
pub struct VowelStats {
    pub count: u32,
    pub mean: cdat_core::Envelope,
    pub deviation: cdat_core::Envelope,
}
#[derive(Debug, Clone, PartialEq)]
pub struct SpeechStats {
    pub count: u32,
    pub mean: cdat_core::Envelope,
    pub covariance: cdat_core::Covariance,
}
#[derive(Debug, Clone, PartialEq)]
pub struct Profile {
    pub speech: Option<SpeechStats>,
    pub vowels: Option<VowelStats>,
    pub id: [u8; 16],
    pub recordings: u32,
    pub frames: u32,
    pub pitch: [f32; 3],
    pub rms: f32,
    pub harmonic_db: Option<HarmonicBalance>,
    pub upper_formants: Option<[f32; 2]>,
    pub spectrum: Option<cdat_core::Spectrum>,
    pub high_fraction: Option<f32>,
    pub vertices: Vec<Vertex>,
    pub noise: Vec<NoiseRegion>,
}
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NoiseRegion {
    pub observations: u32,
    pub power: [f32; 8],
}
impl NoiseRegion {
    /// Power centroid in units of 1.5 kHz bands.
    pub fn centroid(&self) -> f32 {
        self.power
            .iter()
            .enumerate()
            .map(|(i, p)| (i as f32 + 0.5) * p)
            .sum()
    }
}
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Vertex {
    pub formants: [f32; 3],
    pub confidence: f32,
    pub harmonics: [f32; 8],
}
fn floats(values: &[f32]) -> Vec<u8> {
    values.iter().flat_map(|v| v.to_le_bytes()).collect()
}
fn word(data: &[u8], i: usize) -> u32 {
    u32::from_le_bytes(data[i..i + 4].try_into().unwrap())
}
fn array<const N: usize>(data: &[u8]) -> [f32; N] {
    std::array::from_fn(|i| f32::from_bits(word(data, i * 4)))
}
fn align(n: usize) -> usize {
    n.next_multiple_of(64)
}
fn layout(n: usize, regions: usize, minor: u8) -> [(usize, usize); 12] {
    [
        (1, 24),
        (
            1,
            match minor {
                7 => 292 + 4 * (cdat_core::DETAIL + cdat_core::MOMENTS),
                6 => 128 + 8 * cdat_core::DETAIL,
                5 => 124,
                4 => 28 + 4 * cdat_core::VOICE_BANDS,
                3 => 20 + 4 * cdat_core::VOICE_BANDS,
                2 => 20,
                _ => 16,
            },
        ),
        (1 + usize::from(regions > 0), 8),
        (n, 4),
        (n.saturating_sub(1), 8),
        (n, 4),
        (n, 12),
        (n, 32),
        (regions, if regions == 0 { 4 } else { 36 }),
        (0, 4),
        (1, 8),
        (1, 32),
    ]
}
impl Profile {
    pub fn minor(&self) -> u8 {
        if self.speech.is_some() {
            7
        } else if self.vowels.is_some() {
            6
        } else if self.harmonic_db.is_some() {
            5
        } else if self.upper_formants.is_some() {
            4
        } else if self.spectrum.is_some() {
            3
        } else if self.high_fraction.is_some() {
            2
        } else {
            u8::from(!self.noise.is_empty())
        }
    }
    pub fn validate(&self) -> Result<()> {
        let n = self.vertices.len();
        if !(1..=MAX_VERTICES).contains(&n)
            || self.recordings == 0
            || self.frames < n as u32
            || !self.pitch.iter().all(|x| (60.0..=500.0).contains(x))
            || !self.pitch.is_sorted()
            || !(0.00001..=1.).contains(&self.rms)
        {
            return Err("invalid coverage or baseline");
        }
        if let Some(x) = self.high_fraction {
            if self.frames < 500 || !(0.0..=1.).contains(&x) {
                return Err("invalid voiced power fraction");
            }
        }
        if let Some(power) = self.spectrum {
            if self.high_fraction.is_none()
                || !power.iter().all(|v| (0.0..=1.).contains(v))
                || (power.iter().sum::<f32>() - 1.).abs() > 1e-5
            {
                return Err("invalid voiced spectrum");
            }
        }
        if let Some(a) = &self.speech {
            if self.vowels.is_none()
                || a.count < 2000
                || !a.mean.iter().all(|x| (-80.0..=0.).contains(x))
                || !a.covariance.iter().all(|x| x.abs() <= 1600.)
                || (0..cdat_core::DETAIL).any(|i| a.covariance[cdat_core::packed(i, i)] < 0.)
                || cdat_core::factor(&a.covariance, 0.01).is_none()
            {
                return Err("invalid active speech moments");
            }
        }
        if let Some(v) = &self.vowels {
            if self.harmonic_db.is_none()
                || !(1000..=self.frames).contains(&v.count)
                || !v.mean.iter().all(|x| (-80.0..=0.).contains(x))
                || !v.deviation.iter().all(|x| (0.0..=40.).contains(x))
            {
                return Err("invalid vowel statistics");
            }
        }
        if let Some(db) = self.harmonic_db {
            if self.upper_formants.is_none()
                || self.frames < 2000
                || db.counts.iter().map(|&n| u64::from(n)).sum::<u64>() != u64::from(self.frames)
                || !db
                    .levels
                    .iter()
                    .flatten()
                    .all(|x| (-60.0..=30.).contains(x))
            {
                return Err("invalid harmonic balance");
            }
        }
        if let Some([f2, f3]) = self.upper_formants {
            if self.spectrum.is_none()
                || self.frames < 1000
                || !(500.0..=3500.).contains(&f2)
                || !(1300.0..=5000.).contains(&f3)
                || f2 + 100. > f3
            {
                return Err("invalid upper formant medians");
            }
        }
        if self.noise.len() > 4 {
            return Err("too many noise regions");
        }
        let mut previous = 0.;
        for region in &self.noise {
            let center = region.centroid();
            if region.observations < 5
                || !region.power.iter().all(|x| (0.0..=1.).contains(x))
                || (region.power.iter().sum::<f32>() - 1.).abs() > 1e-5
                || region.power[2..].iter().sum::<f32>() < 0.44999
                || center <= previous
            {
                return Err("invalid noise envelope");
            }
            previous = center;
        }
        let mut last = 0.;
        for v in &self.vertices {
            let [a, b, c] = v.formants;
            if !(150.0..=1200.).contains(&a)
                || !(500.0..=3500.).contains(&b)
                || !(1300.0..=5000.).contains(&c)
                || a + 100. > b
                || b + 100. > c
                || a < last
                || !(0.0..=1.).contains(&v.confidence)
                || !v.harmonics.iter().all(|h| (0.0..=1.).contains(h))
                || (v.harmonics.iter().sum::<f32>() - 1.).abs() > 1e-5
            {
                return Err("invalid acoustic vertex");
            }
            last = a;
        }
        Ok(())
    }
    pub fn encode(&self) -> Result<Vec<u8>> {
        self.validate()?;
        let n = self.vertices.len();
        let mut data = vec![0; 64 * 13];
        data[..8].copy_from_slice(b"CDVP\x01\0\0\0");
        data[6] = self.minor();
        for (i, v) in [(8, 64u32), (16, RATE as u32), (20, 12), (24, 64)] {
            data[i..i + 4].copy_from_slice(&v.to_le_bytes());
        }
        data[40..56].copy_from_slice(&self.id);
        for (i, (count, stride)) in layout(n, self.noise.len(), self.minor())
            .into_iter()
            .enumerate()
        {
            let offset = align(data.len());
            data.resize(offset, 0);
            let d = (i + 1) * 64;
            data[d..d + 4].copy_from_slice(&IDS[i]);
            for (j, v) in [offset, count * stride, count].into_iter().enumerate() {
                let k = d + 8 + j * 8;
                data[k..k + 8].copy_from_slice(&(v as u64).to_le_bytes());
            }
            data[d + 32..d + 36].copy_from_slice(&(stride as u32).to_le_bytes());
            data[d + 36] = 1;
            match &IDS[i] {
                b"META" => {
                    data.extend(self.id);
                    data.extend(self.recordings.to_le_bytes());
                    data.extend(self.frames.to_le_bytes());
                }
                b"BASE" => {
                    data.extend(floats(&self.pitch));
                    data.extend(self.rms.to_le_bytes());
                    if let Some(x) = self.high_fraction {
                        data.extend(x.to_le_bytes());
                    }
                    if let Some(power) = self.spectrum {
                        data.extend(floats(&power));
                    }
                    if let Some(formants) = self.upper_formants {
                        data.extend(floats(&formants));
                    }
                    if let Some(db) = self.harmonic_db {
                        for row in db.levels {
                            data.extend(floats(&row));
                        }
                        for count in db.counts {
                            data.extend(count.to_le_bytes());
                        }
                    }
                    if let Some(v) = &self.vowels {
                        data.extend(v.count.to_le_bytes());
                        data.extend(floats(&v.mean));
                        data.extend(floats(&v.deviation));
                    }
                    if let Some(a) = &self.speech {
                        data.extend(a.count.to_le_bytes());
                        data.extend(floats(&a.mean));
                        data.extend(floats(&a.covariance));
                    }
                }
                b"CHRT" => {
                    data.extend([1, 0, 0, 0, 3, 0, 0, 0]);
                    if !self.noise.is_empty() {
                        data.extend([3, 0, 0, 0, 8, 0, 0, 0]);
                    }
                }
                b"NOIS" => {
                    for region in &self.noise {
                        data.extend(region.observations.to_le_bytes());
                        data.extend(floats(&region.power));
                    }
                }
                b"VERT" => {
                    for v in &self.vertices {
                        data.extend(v.confidence.to_le_bytes())
                    }
                }
                b"SIMP" => {
                    for j in 0..count {
                        data.extend((j as u32).to_le_bytes());
                        data.extend((j as u32 + 1).to_le_bytes())
                    }
                }
                b"INDX" => {
                    for j in 0..n {
                        data.extend((j as u32).to_le_bytes())
                    }
                }
                b"RSNS" => {
                    for v in &self.vertices {
                        data.extend(floats(&v.formants))
                    }
                }
                b"GLOT" => {
                    for v in &self.vertices {
                        data.extend(floats(&v.harmonics))
                    }
                }
                b"SAFE" => data.extend(floats(&[2., 0.98])),
                b"HASH" => data.extend([0; 32]),
                _ => {}
            }
        }
        let size = data.len();
        data[32..40].copy_from_slice(&(size as u64).to_le_bytes());
        let hash = Sha256::digest(&data);
        data[size - 32..].copy_from_slice(&hash);
        Ok(data)
    }
    pub fn decode(data: &[u8]) -> Result<Self> {
        if !(832..=LIMIT).contains(&data.len())
            || &data[..6] != b"CDVP\x01\0"
            || data[6] > 7
            || data[7] != 0
        {
            return Err("invalid CDVP size or version");
        }
        // Never address memory through an untrusted offset. Derive every range from bounded n.
        let n = word(data, 4 * 64 + 24) as usize;
        if !(1..=MAX_VERTICES).contains(&n) {
            return Err("invalid vertex count");
        }
        let regions = word(data, 9 * 64 + 24) as usize;
        if regions > 4 || (data[6] < 2 && (data[6] == 0) != (regions == 0)) {
            return Err("invalid noise region count");
        }
        let mut pos = 832;
        let mut sections = [&data[..0]; 12];
        for (i, (count, stride)) in layout(n, regions, data[6]).into_iter().enumerate() {
            pos = align(pos);
            sections[i] = data
                .get(pos..pos + count * stride)
                .ok_or("truncated section")?;
            pos += count * stride;
        }
        let p = Self {
            id: data[40..56].try_into().unwrap(),
            recordings: word(sections[0], 16),
            frames: word(sections[0], 20),
            pitch: array(sections[1]),
            speech: (data[6] >= 7).then(|| SpeechStats {
                count: word(sections[1], 288),
                mean: array(&sections[1][292..]),
                covariance: array(&sections[1][292 + 4 * cdat_core::DETAIL..]),
            }),
            vowels: (data[6] >= 6).then(|| VowelStats {
                count: word(sections[1], 124),
                mean: array(&sections[1][128..]),
                deviation: array(&sections[1][128 + 4 * cdat_core::DETAIL..]),
            }),
            harmonic_db: (data[6] >= 5).then(|| HarmonicBalance {
                levels: std::array::from_fn(|i| array(&sections[1][64 + i * 12..])),
                counts: std::array::from_fn(|i| word(sections[1], 112 + 4 * i)),
            }),
            upper_formants: (data[6] >= 4).then(|| array(&sections[1][56..])),
            spectrum: (data[6] >= 3).then(|| array(&sections[1][20..])),
            high_fraction: (data[6] >= 2).then(|| f32::from_bits(word(sections[1], 16))),
            rms: f32::from_bits(word(sections[1], 12)),
            noise: sections[8]
                .as_chunks::<36>()
                .0
                .iter()
                .map(|v| NoiseRegion {
                    observations: word(v, 0),
                    power: array(&v[4..]),
                })
                .collect(),
            vertices: (0..n)
                .map(|i| Vertex {
                    confidence: f32::from_bits(word(sections[3], 4 * i)),
                    formants: array(&sections[6][12 * i..]),
                    harmonics: array(&sections[7][32 * i..]),
                })
                .collect(),
        };
        // Also verifies topology, certificates, padding, full-width fields and digest.
        if p.encode()? != data {
            return Err("noncanonical layout, safety data or checksum");
        }
        Ok(p)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn round_trip_and_corruption() {
        for n in [1, 2, 16] {
            let p = Profile {
                id: [7; 16],
                recordings: 1,
                frames: 30,
                pitch: [100., 120., 150.],
                rms: 0.2,
                speech: None,
                vowels: None,
                harmonic_db: None,
                upper_formants: None,
                spectrum: None,
                high_fraction: None,
                noise: vec![],
                vertices: vec![
                    Vertex {
                        formants: [400., 1600., 2600.],
                        confidence: 0.8,
                        harmonics: [0.125; 8]
                    };
                    n
                ],
            };
            let mut b = p.encode().unwrap();
            assert_eq!(Profile::decode(&b).unwrap(), p);
            for i in 0..b.len() {
                assert!(Profile::decode(&b[..i]).is_err());
                b[i] ^= 128;
                assert!(Profile::decode(&b).is_err());
                b[i] ^= 128;
            }
            for (section, bad) in [
                (4, 99u32),
                (5, u32::MAX),
                (6, f32::NAN.to_bits()),
                (7, f32::INFINITY.to_bits()),
                (10, 3f32.to_bits()),
            ] {
                if section == 4 && n == 1 {
                    continue;
                }
                let mut x = b.clone();
                let k = word(&x, (section + 1) * 64 + 8) as usize;
                x[k..k + 4].copy_from_slice(&bad.to_le_bytes());
                let end = x.len() - 32;
                x[end..].fill(0);
                let h = Sha256::digest(&x);
                x[end..].copy_from_slice(&h);
                assert!(Profile::decode(&x).is_err());
            }
        }
    }
}
