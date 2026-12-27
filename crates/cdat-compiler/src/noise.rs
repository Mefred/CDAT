use cdat_analysis::noise_offline;
use cdat_core::{FFT, HOP, WINDOW};
use cdat_profile::NoiseRegion;
use rustfft::{num_complex::Complex64, FftPlanner};

#[derive(Default)]
pub struct NoiseCorpus {
    sums: [[f64; 8]; 4],
    counts: [u32; 4],
}

impl NoiseCorpus {
    pub fn add(&mut self, input: &[f64]) {
        let fft = FftPlanner::new().plan_fft_forward(FFT);
        let mut scratch = vec![Complex64::default(); fft.get_inplace_scratch_len()];
        let window: [f64; WINDOW] =
            std::array::from_fn(|i| (std::f64::consts::PI * i as f64 / WINDOW as f64).sin());
        let mut consecutive = 0;
        for frame in input.windows(WINDOW).step_by(4 * HOP) {
            let mut bins = [Complex64::default(); FFT];
            for (i, s) in frame.iter().enumerate() {
                bins[i].re = s * window[i];
            }
            fft.process_with_scratch(&mut bins, &mut scratch);
            let powers = std::array::from_fn(|i| bins[i].norm_sqr());
            let Some((bands, _)) = noise_offline(&powers).filter(|(_, c)| *c >= 0.5) else {
                consecutive = 0;
                continue;
            };
            consecutive += 1;
            // Reject isolated bursts and the first two onset frames.
            if consecutive < 3 {
                continue;
            }
            let centroid = bands
                .iter()
                .enumerate()
                .map(|(i, p)| (i as f64 + 0.5) * p)
                .sum::<f64>();
            let index = (centroid / 2.) as usize;
            for (sum, p) in self.sums[index].iter_mut().zip(bands) {
                *sum += p;
            }
            self.counts[index] += 1;
        }
    }
    pub fn regions(self) -> Vec<NoiseRegion> {
        self.sums
            .into_iter()
            .zip(self.counts)
            .filter(|(_, n)| *n >= 5)
            .map(|(sum, observations)| NoiseRegion {
                observations,
                power: sum.map(|x| (x / observations as f64) as f32),
            })
            .collect()
    }
}

#[test]
fn ignores_silence_and_tones_but_keeps_sustained_noise() {
    let mut c = NoiseCorpus::default();
    c.add(&[0.; 9600]);
    c.add(&std::array::from_fn::<_, 9600, _>(|i| {
        (i as f64 * 0.9).sin() * 0.1
    }));
    assert_eq!(c.counts, [0; 4]);
    let mut seed = 42u32;
    let noise: Vec<_> = (0..24000)
        .map(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            seed as i32 as f64 / 21474836480.
        })
        .collect();
    c.add(&noise);
    let regions = c.regions();
    assert!(!regions.is_empty());
    assert!(regions.iter().all(|r| r.observations >= 5));
}
