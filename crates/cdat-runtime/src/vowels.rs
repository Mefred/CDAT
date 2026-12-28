//! Causal log-envelope transport on the rendered signal. Measure before this
//! stage to keep the speaker estimate independent of the applied gains.
use super::{timbre::Bell, Budget};
use cdat_core::*;
use cdat_dsp::Bank;
use cdat_profile::VowelStats;

pub(super) struct Matcher {
    history: [f32; WINDOW],
    mean: Envelope,
    variance: Envelope,
    gain: Envelope,
    filters: [Bell; DETAIL],
    tick: usize,
    count: u32,
    mix: f32,
    valid: bool,
}

impl Default for Matcher {
    fn default() -> Self {
        Self {
            history: [0.; WINDOW],
            mean: [0.; DETAIL],
            variance: [0.; DETAIL],
            gain: [0.; DETAIL],
            filters: std::array::from_fn(|j| {
                let mut filter = Bell::default();
                filter.center(375. * (j + 1) as f32);
                filter
            }),
            tick: 0,
            count: 0,
            mix: 0.,
            valid: false,
        }
    }
}

impl Matcher {
    pub(super) fn seed(&mut self, prior: Self) {
        self.mean = prior.mean;
        self.variance = prior.variance;
        self.count = prior.count;
    }
    fn learn(&mut self, obs: Envelope, target: &VowelStats) {
        self.count = self.count.saturating_add(1);
        let rate = 1. / self.count.min(300) as f32;
        let support = (self.count as f32 / 150.).min(1.);
        for (j, x) in obs.into_iter().enumerate() {
            let delta = x - self.mean[j];
            self.mean[j] += rate * delta;
            self.variance[j] = (1. - rate) * (self.variance[j] + rate * delta * delta);
            let offset = target.mean[j] - self.mean[j];
            let slope = ((target.deviation[j].powi(2) + 9.) / (self.variance[j] + 9.))
                .sqrt()
                .clamp(0.70, 1.55);
            let contrast = (slope - 1.) * (x - self.mean[j]);
            let weight = if j == 0 { 0.35 } else { 1. };
            // Keep the bright tail of sibilants out of the vowel correction.
            let amount = if j >= 9 {
                0.58 * ((self.mean[j] + 17. - x) / 10.).clamp(0., 1.)
            } else {
                0.58
            };
            let db = (amount * offset + 0.90 * contrast).clamp(-7., 4.) * support * weight;
            self.gain[j] = 10f32.powf(db / 20.) - 1.;
        }
    }
    pub fn apply(
        &mut self,
        bank: &mut Bank,
        block: &mut Block,
        target: &VowelStats,
        voiced: bool,
        strength: f32,
        budget: Budget,
    ) {
        self.history.copy_within(HOP.., 0);
        self.history[DELAY..].copy_from_slice(block);
        self.tick ^= 1;
        if self.tick == 0 && budget == Budget::Full {
            self.valid = false;
            if voiced {
                if let Some(obs) = bank.vowel(&self.history) {
                    self.valid = true;
                    self.learn(obs, target);
                }
            }
        }
        if self.count == 0 {
            return;
        }
        let dry = *block;
        for (j, filter) in self.filters.iter_mut().enumerate() {
            filter.slew(block, self.gain[j], 1. / (j + 1) as f32, 0.075);
        }
        let goal = if self.valid && voiced && budget != Budget::FadeToDry {
            strength
        } else {
            0.
        };
        let step = (goal - self.mix).clamp(-0.25, 0.15);
        for (i, (x, y)) in block.iter_mut().zip(dry).enumerate() {
            *x = y + (*x - y) * (self.mix + step * (i + 1) as f32 / HOP as f32);
        }
        self.mix += step;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn target() -> VowelStats {
        VowelStats {
            count: 3000,
            mean: [-30.; DETAIL],
            deviation: [10.; DETAIL],
        }
    }

    #[test]
    fn matched_moments_are_neutral_and_contrast_is_bounded() {
        let mut m = Matcher::default();
        let mut t = target();
        for _ in 0..100 {
            m.learn([-20.; DETAIL], &t);
            m.learn([-40.; DETAIL], &t);
        }
        assert!(m.gain.iter().all(|x| x.abs() < 1e-5));
        t.deviation.fill(40.);
        m.learn([-20.; DETAIL], &t);
        assert!(m.gain[4] > 0.4 && m.gain[4] < 0.59);
        m.learn([-40.; DETAIL], &t);
        assert!(m.gain[4] < -0.3 && m.gain[4] > -0.56);
    }

    #[test]
    fn no_learning_on_noise_or_overload_and_fades_to_dry() {
        let mut m = Matcher::default();
        let mut b = Bank::default();
        let tone = |n: usize| {
            std::array::from_fn(|i| {
                let t = std::f32::consts::TAU * (n * HOP + i) as f32 / 240.;
                0.1 * (t.sin() + 0.4 * (8. * t).sin())
            })
        };
        let mut y = tone(0);
        for n in 0..400 {
            y = tone(n);
            m.apply(&mut b, &mut y, &target(), n >= 20, 1., Budget::Full);
            if n < 20 {
                assert_eq!(y, tone(n));
            }
        }
        assert!(m.count >= 180 && y != tone(399));
        let count = m.count;
        for n in 0..12 {
            y = tone(n);
            let budget = if n < 6 {
                Budget::HoldFilter
            } else {
                Budget::FadeToDry
            };
            m.apply(&mut b, &mut y, &target(), true, 1., budget);
        }
        assert_eq!(m.count, count);
        assert_eq!(y, tone(11));
    }
}
