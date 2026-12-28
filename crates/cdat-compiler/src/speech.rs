//! Pool active speech envelopes without storing any waveforms in CDVP.
use cdat_core::{packed, speech_envelope, Envelope, DETAIL, MOMENTS, SHORT, SHORT_FFT};
use cdat_profile::SpeechStats;
use rustfft::{num_complex::Complex64, FftPlanner};

pub(super) struct Corpus {
    count: u32,
    mean: [f64; DETAIL],
    m2: [f64; MOMENTS],
}

impl Default for Corpus {
    fn default() -> Self {
        Self {
            count: 0,
            mean: [0.; DETAIL],
            m2: [0.; MOMENTS],
        }
    }
}
impl Corpus {
    pub fn add(&mut self, x: &[f64]) {
        let fft = FftPlanner::new().plan_fft_forward(SHORT_FFT);
        let mut scratch = vec![Complex64::default(); fft.get_inplace_scratch_len()];
        let win: [f64; SHORT] = std::array::from_fn(|i| {
            (std::f64::consts::PI * i as f64 / SHORT as f64)
                .sin()
                .powi(2)
        });
        let mut frames = Vec::new();
        for block in x.as_chunks::<SHORT>().0 {
            let mut bins = [Complex64::default(); SHORT_FFT];
            for ((bin, &s), w) in bins.iter_mut().zip(block).zip(win) {
                bin.re = s * w;
            }
            fft.process_with_scratch(&mut bins, &mut scratch);
            if let Some(obs) = speech_envelope(&std::array::from_fn(|i| bins[i].norm_sqr() as f32))
            {
                frames.push(obs);
            }
        }
        if frames.is_empty() {
            return;
        }
        let idx = (frames.len() - 1) * 9 / 10;
        let &(p90, _) = &*frames
            .select_nth_unstable_by(idx, |a, b| a.0.total_cmp(&b.0))
            .1;
        let floor = p90 * 0.0004;
        for (power, obs) in frames {
            if power >= floor {
                self.include(obs);
            }
        }
    }
    fn include(&mut self, obs: Envelope) {
        self.count += 1;
        for i in 0..DETAIL {
            let delta = obs[i] as f64 - self.mean[i];
            self.mean[i] += delta / self.count as f64;
            for j in 0..=i {
                self.m2[packed(i, j)] += delta * (obs[j] as f64 - self.mean[j]);
            }
        }
    }
    pub fn finish(&self) -> Option<SpeechStats> {
        if self.count < 2000 {
            return None;
        }
        let covariance = self.m2.map(|x| (x / self.count as f64) as f32);
        let trace = (0..DETAIL).map(|i| covariance[packed(i, i)]).sum::<f32>();
        (trace >= DETAIL as f32 * 4.).then(|| SpeechStats {
            count: self.count,
            mean: self.mean.map(|x| x as f32),
            covariance,
        })
    }
}

#[test]
fn covariance_includes_cross_band_changes_and_requires_variation() {
    let mut data = Corpus::default();
    for _ in 0..2000 {
        data.include([-20.; DETAIL]);
    }
    assert!(data.finish().is_none());
    for _ in 0..2000 {
        data.include(std::array::from_fn(
            |i| if i % 2 == 0 { -12. } else { -28. },
        ));
    }
    let result = data.finish().unwrap();
    assert_eq!(result.count, 4000);
    assert_eq!(result.mean[0], -16.);
    assert_eq!(result.covariance[packed(0, 0)], 16.);
    assert_eq!(result.covariance[packed(1, 0)], -16.);
    assert!(cdat_core::factor(&result.covariance, 0.01).is_some());
}
