//! Complementary evidence masks for the real-valued WOLA spectrum.
use super::{C, FFT, HOP, RATE};
use std::f32::consts::TAU;

pub const BINS: usize = FFT / 2 + 1;

#[derive(Clone, Copy, Debug, Default)]
pub struct Mask {
    pub harmonic: f32,
    pub turbulence: f32,
    pub transient: f32,
    pub residual: f32,
}

pub struct Separator {
    previous: [C; BINS],
    advance: [C; BINS],
    onset: f32,
}

impl Default for Separator {
    fn default() -> Self {
        Self {
            previous: [C::default(); BINS],
            advance: std::array::from_fn(|k| {
                C::from_polar(1., TAU * (k * HOP % FFT) as f32 / FFT as f32)
            }),
            onset: 0.,
        }
    }
}

impl Separator {
    pub fn reset(&mut self) {
        self.previous.fill(C::default());
        self.onset = 0.;
    }

    pub fn analyze(&mut self, bins: &[C; FFT], pitch: Option<(f32, f32)>) -> [Mask; BINS] {
        let (hz, confidence) = pitch
            .filter(|(f, c)| (60.0..=500.).contains(f) && c.is_finite())
            .map(|(f, c)| (f, c.clamp(0., 1.)))
            .unwrap_or((1., 0.));
        let mut power = [0.; BINS];
        let mut flux = 0.;
        let mut total = 0.;
        for (k, p) in power.iter_mut().enumerate() {
            *p = bins[k].norm_sqr();
            flux += (p.sqrt() - self.previous[k].norm()).max(0.).powi(2);
            total += *p;
        }
        let attack = ((flux / (total + 1e-8) - 0.04) * 3.).clamp(0., 1.);
        self.onset = attack.max(0.72 * self.onset);

        // Pool 16 bins (~750 Hz) for a local geometric/arithmetic power ratio.
        let mut masks = [Mask::default(); BINS];
        for (band, group) in power.chunks(16).enumerate() {
            let n = group.len() as f32;
            let mean = group.iter().sum::<f32>() / n;
            let geometric = (group.iter().map(|x| (x + 1e-12).ln()).sum::<f32>() / n).exp();
            let flat = (geometric / (mean + 1e-12)).clamp(0., 1.);
            for (j, &p) in group.iter().enumerate() {
                let k = band * 16 + j;
                let predicted = self.previous[k] * self.advance[k];
                let coherence = ((bins[k] * predicted.conj()).re
                    / ((p * predicted.norm_sqr()).sqrt() + 1e-12))
                    .clamp(0., 1.);
                let f = k as f32 * RATE as f32 / FFT as f32;
                let nearest = (f / hz).round().max(1.);
                let offset = (f - nearest * hz) / (hz * 0.3).clamp(35., 90.);
                let salience = 1. / (1. + offset.powi(4));
                let periodic = confidence * salience * (0.6 + 0.4 * coherence);
                let rise = (1. - predicted.norm() / (p.sqrt() + 1e-9)).clamp(0., 1.);
                let transient = self.onset * (0.5 + 0.5 * rise) * (1. - 0.5 * periodic);
                let harmonic = (1. - transient) * periodic;
                let rest = (1. - transient) * (1. - periodic);
                let noise = (flat * (1.5 - 0.5 * coherence)).clamp(0., 1.);
                masks[k] = Mask {
                    harmonic,
                    transient,
                    turbulence: rest * noise,
                    residual: rest * (1. - noise),
                };
                self.previous[k] = bins[k];
            }
        }
        masks
    }
}

/// Apply a real gain to both halves of a Hermitian spectrum.
pub fn apply_mask(bins: &mut [C; FFT], masks: &[Mask; BINS], gain: impl Fn(Mask) -> f32) {
    for (k, &m) in masks.iter().enumerate() {
        let g = gain(m);
        bins[k] *= g;
        if k != 0 && k != FFT / 2 {
            bins[FFT - k] *= g;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bank, Block, DELAY};
    #[test]
    fn complementary_reconstruction() {
        let mut banks: [Bank; 4] = std::array::from_fn(|_| Bank::default());
        let mut states: [Separator; 4] = std::array::from_fn(|_| Separator::default());
        let mut seed = 25u32;
        let mut inputs = Vec::new();
        for frame in 0..80 {
            let input: Block = std::array::from_fn(|i| {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                match frame {
                    0..=10 => 0.,
                    11 => f32::from(i == 32),
                    12..=40 => (TAU * 187.5 * (frame * HOP + i) as f32 / RATE as f32).sin(),
                    _ => seed as i32 as f32 / 2147483648.,
                }
            });
            inputs.push(input);
            let mut sum = [0.; HOP];
            for j in 0..4 {
                let y = banks[j].process(&input, |_, _, bins| {
                    let masks = states[j].analyze(bins, Some((187.5, 0.95)));
                    apply_mask(bins, &masks, |m| {
                        let w = [m.harmonic, m.turbulence, m.transient, m.residual];
                        assert!(w.iter().all(|v| (0.0..=1.).contains(v)));
                        assert!((w.iter().sum::<f32>() - 1.).abs() < 3e-7);
                        w[j]
                    });
                });
                for i in 0..HOP {
                    sum[i] += y[i];
                }
            }
            if frame >= DELAY / HOP {
                for (a, b) in sum.into_iter().zip(inputs[frame - DELAY / HOP]) {
                    assert!((a - b).abs() < 2e-6);
                }
            }
        }
    }

    #[test]
    fn distinguishes_stationary_tone_noise_and_attack() {
        let mut state = Separator::default();
        let mut bins = [C::default(); FFT];
        bins[16].re = 1.;
        for _ in 0..25 {
            state.analyze(&bins, Some((250., 1.)));
            bins[16] *= state.advance[16];
        }
        assert!(state.analyze(&bins, Some((250., 1.)))[16].harmonic > 0.99);
        bins.fill(C::new(1., 0.));
        assert!(state.analyze(&bins, None)[100].transient > 0.9);
        for _ in 0..25 {
            state.analyze(&bins, None);
        }
        assert!(state.analyze(&bins, None)[100].turbulence > 0.99);
    }
}
