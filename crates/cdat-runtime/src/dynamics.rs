//! Preserve relative syllable energy across pitch and timbre changes. Both
//! taps are aligned to the WOLA output clock and precede this correction.
use super::Budget;
use cdat_core::*;

#[derive(Default)]
pub(super) struct Dynamics {
    history: [[f32; 2]; 6],
    mean: f32,
    weight: f32,
    gain: f32,
}

impl Dynamics {
    pub(super) fn seed(&mut self, prior: Self) {
        self.mean = prior.mean;
        self.weight = prior.weight;
    }
    pub fn apply(
        &mut self,
        source: &[f32],
        output: &mut Block,
        peak: f32,
        strength: f32,
        budget: Budget,
    ) {
        let energy = |block: &[f32]| block.iter().map(|x| x * x).sum::<f32>();
        self.history.rotate_left(1);
        self.history[5] = [energy(source), energy(output)];
        let mut goal = 0.;
        if budget != Budget::FadeToDry && strength > 0. {
            let mut power = [0.; 2];
            for pair in self.history {
                power[0] += pair[0];
                power[1] += pair[1];
            }
            if power[0] > 0.001 && power[1] > 0.001 {
                let ratio = (0.5 * (power[0] / power[1]).ln()).clamp(-0.7, 0.9);
                if budget == Budget::Full {
                    self.weight = (1. + self.weight).min(260.);
                    self.mean += (ratio - self.mean) / self.weight;
                }
                let adjust = (ratio - self.mean).clamp(-0.45, 0.45);
                goal = ((0.82 * adjust).exp() - 1.) * strength;
                if goal > 0. {
                    goal *= ((0.8 - peak) / 0.3).clamp(0., 1.);
                }
            }
        }
        let speed = if budget == Budget::FadeToDry {
            0.25
        } else {
            0.06
        };
        let step = (goal - self.gain).clamp(-speed, speed);
        for (i, y) in output.iter_mut().enumerate() {
            *y *= 1. + self.gain + step * (i + 1) as f32 / HOP as f32;
        }
        self.gain += step;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ignores_constant_gain_and_reduces_syllable_level_errors() {
        let mut d = Dynamics::default();
        for i in 0..300 {
            let amplitude = if i % 80 < 40 { 0.1 } else { 0.2 };
            let mut y = [amplitude * 0.75; HOP];
            d.apply(&[amplitude; HOP], &mut y, amplitude, 1., Budget::Full);
            assert!(d.gain.abs() < 1e-5);
        }
        for (level, sign) in [(0.04, 1.), (0.15, -1.)] {
            for _ in 0..20 {
                let mut y = [level; HOP];
                d.apply(&[0.1; HOP], &mut y, 0.1, 1., Budget::Full);
                assert!((-0.32..0.46).contains(&d.gain));
            }
            assert!(sign * d.gain > 0.18);
        }
    }

    #[test]
    fn no_boost_near_peaks_or_after_emergency_release() {
        let mut d = Dynamics::default();
        for _ in 0..20 {
            let mut y = [0.05; HOP];
            d.apply(&[0.2; HOP], &mut y, 0.95, 1., Budget::HoldFilter);
            assert_eq!(y, [0.05; HOP]);
        }
        for _ in 0..20 {
            let mut y = [0.05; HOP];
            d.apply(&[0.2; HOP], &mut y, 0.2, 1., Budget::HoldFilter);
        }
        assert!(d.gain > 0.3);
        for _ in 0..3 {
            let mut y = [0.; HOP];
            d.apply(&[0.; HOP], &mut y, 0., 0., Budget::FadeToDry);
            assert_eq!(y, [0.; HOP]);
        }
        assert_eq!(d.weight, 0.);
        assert_eq!(d.gain, 0.);
    }
}
