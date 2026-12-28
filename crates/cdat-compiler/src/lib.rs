mod noise;
mod speech;
use cdat_analysis::{offline, HISTORY};
use cdat_core::{FFT, HOP, MAX_VERTICES, VOICE_BANDS, VOICE_EDGES, WINDOW};
use cdat_profile::{Profile, Vertex};
use rustfft::{num_complex::Complex64, FftPlanner};
use sha2::{Digest, Sha256};

#[derive(Default)]
pub struct Compiler {
    hash: Sha256,
    speech: speech::Corpus,
    noise: noise::NoiseCorpus,
    recordings: u32,
    vowels: u32,
    mean: [f64; cdat_core::DETAIL],
    m2: [f64; cdat_core::DETAIL],
    fractions: Vec<f64>,
    spectrum: [f64; VOICE_BANDS],
    frames: Vec<(f64, f64, Vertex)>,
}
impl Compiler {
    pub fn add(&mut self, x: &[f64]) -> Result<usize, &'static str> {
        if x.iter().any(|v| !v.is_finite() || v.abs() > 1.) {
            return Err("invalid PCM level");
        }
        self.hash.update((x.len() as u64).to_le_bytes());
        for s in x {
            self.hash.update(s.to_le_bytes())
        }
        self.recordings += 1;
        self.noise.add(x);
        self.speech.add(x);
        let before = self.frames.len();
        let fft = FftPlanner::new().plan_fft_forward(FFT);
        let mut scratch = vec![Complex64::default(); fft.get_inplace_scratch_len()];
        let window: [f64; WINDOW] = std::array::from_fn(|i| {
            (std::f64::consts::PI * i as f64 / WINDOW as f64)
                .sin()
                .powi(2)
        });
        for (i, chunk) in x.windows(HISTORY).step_by(4 * HOP).enumerate() {
            let Some(e) = offline(chunk.try_into().unwrap(), (i * 4 * HOP) as i64 + 960) else {
                continue;
            };
            if e.confidence < 0.4 {
                continue;
            }
            // Prime the crossover on the first half of the history.
            let mut split = cdat_core::VoicedSplit::default();
            let mut total = 0.;
            let mut high = 0.;
            for (j, &sample) in chunk.iter().enumerate() {
                let y = split.high(sample);
                if j >= HISTORY / 2 {
                    high += y * y;
                    total += sample * sample;
                }
            }
            self.fractions.push((high / total.max(1e-12)).min(1.));
            let mut bins = [Complex64::default(); FFT];
            for ((bin, x), w) in bins.iter_mut().zip(&chunk[HISTORY - WINDOW..]).zip(&window) {
                bin.re = x * w;
            }
            fft.process_with_scratch(&mut bins, &mut scratch);
            if let Some(db) =
                cdat_core::vowel_envelope(&std::array::from_fn(|i| bins[i].norm_sqr()))
            {
                self.vowels += 1;
                for (j, x) in db.into_iter().enumerate() {
                    let delta = x as f64 - self.mean[j];
                    self.mean[j] += delta / self.vowels as f64;
                    self.m2[j] += delta * (x as f64 - self.mean[j]);
                }
            }
            let power: [f64; VOICE_BANDS] = std::array::from_fn(|j| {
                bins[VOICE_EDGES[j]..VOICE_EDGES[j + 1]]
                    .iter()
                    .map(|b| b.norm_sqr())
                    .sum()
            });
            let energy = power.iter().sum::<f64>();
            if energy > 1e-12 {
                // Weight by amplitude rather than power to temper loud vowels.
                for (sum, p) in self.spectrum.iter_mut().zip(power) {
                    *sum += p / energy.sqrt();
                }
            }
            let sum = e.amplitude.iter().sum::<f64>();
            self.frames.push((
                e.pitch,
                e.rms,
                Vertex {
                    formants: e.formants.map(|x| x as f32),
                    confidence: e.confidence as f32,
                    harmonics: e.amplitude.map(|x| (x / sum) as f32),
                },
            ));
        }
        Ok(self.frames.len() - before)
    }
    pub fn finish(mut self) -> Result<Profile, &'static str> {
        let n = self.frames.len();
        if n == 0 {
            return Err("no reliable oral voiced frames");
        }
        self.frames.sort_by(|a, b| a.0.total_cmp(&b.0));
        let pitch = [10, 50, 90].map(|q| self.frames[(n - 1) * q / 100].0 as f32);
        self.frames.sort_by(|a, b| a.1.total_cmp(&b.1));
        let rms = self.frames[n / 2].1 as f32;
        // Confidence weighted farthest-point sampling in log frequency.
        let mut distances = vec![1.; n];
        let mut vertices = Vec::new();
        for _ in 0..MAX_VERTICES {
            let mut best = 0.0004;
            let mut selected = None;
            for ((_, _, v), d) in self.frames.iter().zip(&distances) {
                let score = *d * v.confidence as f64;
                if score > best {
                    best = score;
                    selected = Some(*v);
                }
            }
            let Some(v) = selected else { break };
            vertices.push(v);
            for ((_, _, u), d) in self.frames.iter().zip(&mut distances) {
                let dist = u
                    .formants
                    .iter()
                    .zip(v.formants)
                    .map(|(&x, y)| (x as f64 / y as f64).ln().powi(2))
                    .sum::<f64>();
                *d = d.min(dist);
            }
        }
        vertices.sort_by(|a, b| a.formants[0].total_cmp(&b.formants[0]));
        let high_fraction = (n >= 500).then(|| {
            self.fractions.sort_by(f64::total_cmp);
            self.fractions[n / 2] as f32
        });
        let energy = self.spectrum.iter().sum::<f64>();
        let spectrum =
            (n >= 500 && energy > 0.).then(|| self.spectrum.map(|v| (v / energy) as f32));
        let upper_formants = (n >= 1000 && spectrum.is_some()).then(|| {
            [1, 2].map(|i| {
                let (_, (_, _, vertex), _) = self.frames.select_nth_unstable_by(n / 2, |a, b| {
                    a.2.formants[i].total_cmp(&b.2.formants[i])
                });
                vertex.formants[i]
            })
        });
        // Use the complete corpus, since the sparse vertices overrepresent
        // unusual vowels. Take ratios within each frame before pooling.
        let harmonic_db = (n >= 2000 && upper_formants.is_some()).then(|| {
            let mut groups: [Vec<[f32; 3]>; 3] = std::array::from_fn(|_| Vec::new());
            for (hz, _, v) in &self.frames {
                let r = *hz as f32 / pitch[1];
                let bucket = usize::from(r >= 0.9) + usize::from(r > 1.15);
                groups[bucket].push([1, 2, 3].map(|i| v.harmonics[i] / v.harmonics[0].max(1e-6)));
            }
            let median = |mut rows: Vec<[f32; 3]>| {
                let mid = rows.len() / 2;
                [0, 1, 2].map(|i| {
                    let (_, v, _) = rows.select_nth_unstable_by(mid, |a, b| a[i].total_cmp(&b[i]));
                    (20. * v[i].max(0.001).log10()).clamp(-60., 30.)
                })
            };
            let global = median(groups.iter().flatten().copied().collect());
            let counts = groups.each_ref().map(|g| g.len() as u32);
            let [low, mid, high] = groups.map(|g| if g.is_empty() { global } else { median(g) });
            cdat_profile::HarmonicBalance {
                levels: [global, low, mid, high],
                counts,
            }
        });
        let vowels =
            (harmonic_db.is_some() && self.vowels >= 1000).then(|| cdat_profile::VowelStats {
                count: self.vowels,
                mean: self.mean.map(|x| x as f32),
                deviation: self.m2.map(|x| (x / self.vowels as f64).sqrt() as f32),
            });
        let p = Profile {
            speech: vowels.as_ref().and_then(|_| self.speech.finish()),
            vowels,
            harmonic_db,
            upper_formants,
            spectrum,
            high_fraction,
            id: self.hash.finalize()[..16].try_into().unwrap(),
            recordings: self.recordings,
            frames: n.try_into().map_err(|_| "too many frames")?,
            pitch,
            rms,
            noise: self.noise.regions(),
            vertices,
        };
        p.validate()?;
        Ok(p)
    }
}

#[test]
fn sustained_coverage_enables_repeatable_balance() {
    let tone: Vec<_> = (0..(HISTORY + 499 * 4 * HOP))
        .map(|i| {
            let phase = std::f64::consts::TAU * i as f64 / 384.;
            0.1 * (phase.sin() + (4. * phase).sin() + (12. * phase).sin() + (20. * phase).sin())
        })
        .collect();
    let compile = || {
        let mut compiler = Compiler::default();
        assert_eq!(compiler.add(&tone).unwrap(), 500);
        compiler.finish().unwrap()
    };
    let p = compile();
    assert_eq!(p.minor(), 3);
    let spectrum = p.spectrum.unwrap();
    assert!(spectrum[2] + spectrum[4] + spectrum[6] > 0.7);
    assert!((0.3..0.6).contains(&p.high_fraction.unwrap()));
    assert_eq!(p.encode().unwrap(), compile().encode().unwrap());
    let mut long = Compiler::default();
    long.add(&tone).unwrap();
    long.add(&tone).unwrap();
    let extended = long.finish().unwrap();
    assert_eq!(extended.minor(), 4);
    assert_eq!(
        extended.upper_formants,
        Some([p.vertices[0].formants[1], p.vertices[0].formants[2]])
    );
}

#[test]
fn sustained_pitch_uses_global_fallback_for_unseen_registers() {
    let tone: Vec<_> = (0..(HISTORY + 1999 * 4 * HOP))
        .map(|i| {
            let phase = std::f64::consts::TAU * i as f64 / 384.;
            0.1 * (phase.sin() + (4. * phase).sin() + (12. * phase).sin() + (20. * phase).sin())
        })
        .collect();
    let mut compiler = Compiler::default();
    compiler.add(&tone).unwrap();
    let p = compiler.finish().unwrap();
    let h = p.harmonic_db.unwrap();
    assert_eq!(p.minor(), 5);
    assert_eq!(h.counts, [0, 2000, 0]);
    assert_eq!(h.levels[0], h.levels[1]);
    assert_eq!(h.levels[0], h.levels[3]);
    assert!(h.levels[0][2].abs() < 0.1);
    assert_eq!(Profile::decode(&p.encode().unwrap()).unwrap(), p);
}
