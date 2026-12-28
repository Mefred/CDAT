pub const RATE: usize = 48000;
pub const HOP: usize = 120;
pub const WINDOW: usize = 960;
pub const FFT: usize = 1024;
pub const DELAY: usize = WINDOW - HOP;
pub const TAPS: usize = 128;
pub const MAX_VERTICES: usize = 16;
pub type Block = [f32; HOP];

/// Two cascaded bilinear high-pass sections at 600 Hz, unity at Nyquist.
#[derive(Default)]
pub struct VoicedSplit([f64; 2]);
impl VoicedSplit {
    pub fn high(&mut self, mut sample: f64) -> f64 {
        const G: f64 = 0.037_804_754_170_896_5; // tan(pi/80)/(1+tan(pi/80))
        for state in &mut self.0 {
            let delta = sample - *state;
            *state += 2. * G * delta;
            sample = (1. - G) * delta;
        }
        sample
    }
}

/// Voiced spectral envelope, in 46.875 Hz bins. Ignore DC and sub-pitch rumble.
pub const VOICE_EDGES: [usize; 10] = [3, 6, 10, 15, 23, 35, 52, 78, 116, 176];
pub const VOICE_BANDS: usize = VOICE_EDGES.len() - 1;
pub type Spectrum = [f32; VOICE_BANDS];

/// Triangular envelope bands spaced 375 Hz apart. Both profile compilation
/// and output analysis use the same window, energy reference and vowel gate.
pub const DETAIL: usize = 20;
pub type Envelope = [f32; DETAIL];
pub fn vowel_envelope(power: &[f64; 176]) -> Option<Envelope> {
    let energy = power[3..].iter().sum::<f64>();
    if energy < 1e-6 || power[3..18].iter().sum::<f64>() < 0.6 * energy {
        return None;
    }
    Some(std::array::from_fn(|i| {
        let center = 8 * (i + 1);
        let area = (center - 7..=center + 7)
            .map(|k| {
                if k < 3 {
                    0.
                } else {
                    power[k] * (1. - k.abs_diff(center) as f64 / 8.)
                }
            })
            .sum::<f64>();
        (10. * (area / energy).clamp(1e-8, 1.).log10()) as f32
    }))
}

#[test]
fn vowel_bands_are_level_invariant_and_ignore_rumble_and_frication() {
    let mut power = [0.; 176];
    assert!(vowel_envelope(&power).is_none());
    power[120] = 1.;
    assert!(vowel_envelope(&power).is_none());
    power[8] = 3.;
    let a = vowel_envelope(&power).unwrap();
    assert!((a[14] + 6.0206).abs() < 0.001);
    power[0] = 5000.;
    assert_eq!(Some(a), vowel_envelope(&power.map(|x| x * 0.02)));
}
/// Short-time log power envelopes, including consonants, on a 512-point
/// FFT grid. Triangles have 375 Hz spacing and share power at the edges.
pub const SHORT: usize = 4 * HOP;
pub const SHORT_FFT: usize = 512;
pub const MOMENTS: usize = DETAIL * (DETAIL + 1) / 2;
pub type Covariance = [f32; MOMENTS];

pub fn packed(row: usize, col: usize) -> usize {
    row * (row + 1) / 2 + col
}

pub fn speech_envelope(power: &[f32; 86]) -> Option<(f32, Envelope)> {
    let energy = power[1..].iter().sum::<f32>();
    if energy < 1e-5 || !energy.is_finite() {
        return None;
    }
    let bands = std::array::from_fn(|j| {
        let c = 4 * (j + 1);
        let sum = (c - 3..=c + 3)
            .map(|k| power[k] * (1. - k.abs_diff(c) as f32 * 0.25))
            .sum::<f32>();
        10. * (sum / energy).clamp(1e-8, 1.).log10()
    });
    Some((energy, bands))
}

/// Lower triangular square root of the regularized covariance. Reject
/// non-positive pivots before a profile can drive the real-time path.
pub fn factor(cov: &Covariance, ridge: f32) -> Option<Covariance> {
    let mut l = [0.; MOMENTS];
    for i in 0..DETAIL {
        for j in 0..=i {
            let index = packed(i, j);
            let mut d = cov[index];
            for k in 0..j {
                d -= l[packed(i, k)] * l[packed(j, k)];
            }
            if i == j {
                if d + ridge <= 0. || !(d + ridge).is_finite() {
                    return None;
                }
                l[index] = (d + ridge).sqrt();
            } else {
                l[index] = d / l[packed(j, j)];
            }
        }
    }
    Some(l)
}
