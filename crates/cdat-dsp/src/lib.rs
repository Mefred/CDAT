pub mod masks;
use cdat_core::*;
pub use rustfft::num_complex::Complex32 as C;
use rustfft::{Fft, FftPlanner};
use std::sync::Arc;

pub struct Bank {
    forward: Arc<dyn Fft<f32>>,
    inverse: Arc<dyn Fft<f32>>,
    scratch: Vec<C>,
    window: [f32; WINDOW],
    input: [f32; WINDOW],
    bins: [C; FFT],
    sum: [f32; WINDOW],
    norm: [f32; WINDOW],
    branch_sum: [f32; WINDOW],
    branch: [C; FFT],
    next: i64,
}
impl Default for Bank {
    fn default() -> Self {
        let mut planner = FftPlanner::new();
        let forward = planner.plan_fft_forward(FFT);
        let inverse = planner.plan_fft_inverse(FFT);
        let scratch = vec![
            C::default();
            forward
                .get_inplace_scratch_len()
                .max(inverse.get_inplace_scratch_len())
        ];
        Self {
            forward,
            inverse,
            scratch,
            window: std::array::from_fn(|i| {
                (std::f32::consts::PI * i as f32 / WINDOW as f32).sin()
            }),
            input: [0.; WINDOW],
            bins: [C::default(); FFT],
            sum: [0.; WINDOW],
            norm: [0.; WINDOW],
            branch_sum: [0.; WINDOW],
            branch: [C::default(); FFT],
            next: -(DELAY as i64),
        }
    }
}
impl Bank {
    /// Discard overlap across a discontinuity, keeping FFT plans and scratch.
    pub fn reset(&mut self) {
        self.input.fill(0.);
        self.sum.fill(0.);
        self.branch_sum.fill(0.);
        self.norm.fill(0.);
        self.next = -(DELAY as i64);
    }

    pub fn process(
        &mut self,
        x: &Block,
        edit: impl FnOnce(i64, &[f32; WINDOW], &mut [C; FFT]),
    ) -> Block {
        self.process_inner(x, |t, input, bins, _| {
            edit(t, input, bins);
            false
        })
        .0
    }

    /// Share analysis, timestamps and normalization across the dry path and
    /// one independently masked branch. The caller fills the second spectrum.
    pub fn process_pair(
        &mut self,
        x: &Block,
        split: impl FnOnce(i64, &mut [C; FFT], &mut [C; FFT]),
    ) -> (Block, Block) {
        self.process_inner(x, |t, _, bins, branch| {
            branch.fill(C::default());
            split(t, bins, branch);
            true
        })
    }

    fn process_inner(
        &mut self,
        x: &Block,
        edit: impl FnOnce(i64, &[f32; WINDOW], &mut [C; FFT], &mut [C; FFT]) -> bool,
    ) -> (Block, Block) {
        self.input.copy_within(HOP.., 0);
        self.input[DELAY..].copy_from_slice(x);
        self.bins.fill(C::default());
        for ((b, s), w) in self
            .bins
            .iter_mut()
            .zip(self.input.iter())
            .zip(self.window.iter())
        {
            b.re = s * w;
        }
        self.forward
            .process_with_scratch(&mut self.bins, &mut self.scratch);
        if edit(self.next, &self.input, &mut self.bins, &mut self.branch) {
            self.inverse
                .process_with_scratch(&mut self.branch, &mut self.scratch);
            for i in 0..WINDOW {
                self.branch_sum[i] += self.branch[i].re * self.window[i] / FFT as f32;
            }
        }
        self.inverse
            .process_with_scratch(&mut self.bins, &mut self.scratch);
        for i in 0..WINDOW {
            self.sum[i] += self.bins[i].re * self.window[i] / FFT as f32;
            self.norm[i] += self.window[i].powi(2);
        }
        let normalize = |sum: &[f32; WINDOW]| {
            std::array::from_fn(|i| {
                if self.next < 0 {
                    0.
                } else {
                    sum[i] / self.norm[i]
                }
            })
        };
        let y = (normalize(&self.sum), normalize(&self.branch_sum));
        for buf in [&mut self.sum, &mut self.norm, &mut self.branch_sum] {
            buf.copy_within(HOP.., 0);
            buf[DELAY..].fill(0.);
        }
        self.next += HOP as i64;
        y
    }
}
#[test]
fn reconstruction() {
    let mut bank = Bank::default();
    let mut samples = vec![0.; HOP * 1300];
    for i in 0..HOP {
        samples[i * HOP * 10 + i] = 1.;
    }
    let mut seed = 1u32;
    for (i, x) in samples[1200 * HOP..].iter_mut().enumerate() {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let t = i as f32;
        *x = match i / 3000 {
            0 => (0.05 * t).sin(),
            1 => (0.0001 * t * t).sin(),
            2 => seed as i32 as f32 / 2147483648.,
            _ => 0.,
        };
    }
    let mut out = Vec::new();
    for (i, x) in samples.as_chunks::<HOP>().0.iter().enumerate() {
        out.extend(bank.process(x, |start, _, _| {
            assert_eq!(start, (i * HOP) as i64 - DELAY as i64)
        }))
    }
    for _ in 0..DELAY / HOP {
        out.extend(bank.process(&[0.; HOP], |_, _, _| {}))
    }
    assert!(out[..DELAY].iter().all(|x| *x == 0.));
    for (x, y) in samples.iter().zip(&out[DELAY..]) {
        assert!((x - y).abs() < 2e-6);
    }
}

impl Bank {
    /// Analyze an independent output window without advancing the WOLA timeline.
    fn analyze_output(&mut self, x: &[f32; WINDOW]) {
        self.bins.fill(C::default());
        for ((bin, s), w) in self.bins.iter_mut().zip(x).zip(&self.window) {
            bin.re = s * w * w;
        }
        self.forward
            .process_with_scratch(&mut self.bins, &mut self.scratch);
    }
    pub fn vowel(&mut self, x: &[f32; WINDOW]) -> Option<Envelope> {
        self.analyze_output(x);
        vowel_envelope(&std::array::from_fn(|k| self.bins[k].norm_sqr() as f64))
    }
    pub fn voiced_power(&mut self, x: &[f32; WINDOW]) -> Spectrum {
        self.analyze_output(x);
        std::array::from_fn(|j| {
            self.bins[VOICE_EDGES[j]..VOICE_EDGES[j + 1]]
                .iter()
                .map(|b| b.norm_sqr())
                .sum()
        })
    }
}
