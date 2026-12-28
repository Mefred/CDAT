//! Estimate speaker-wide resonance offsets, leaving short-term vowel motion
//! in the signal. The two histograms share the compiler's 25 Hz LPC grid.
use super::timbre::Bell;
use cdat_core::{Block, HOP};

struct Resonance {
    mass: [f32; 201],
    center: f32,
    cut: Bell,
    boost: Bell,
}
impl Default for Resonance {
    fn default() -> Self {
        Self {
            mass: [0.; 201],
            center: 0.,
            cut: Bell::default(),
            boost: Bell::default(),
        }
    }
}
impl Resonance {
    fn observe(&mut self, source: f32, target: f32) {
        let index = (source / 25.).round() as usize;
        self.mass[index.min(200)] += 1.;
        let mut total = 0.;
        for m in &mut self.mass {
            *m *= 0.999;
            total += *m;
        }
        let mut left = total * 0.5;
        let bin = self
            .mass
            .iter()
            .position(|m| {
                left -= m;
                left <= 0.
            })
            .unwrap_or(index);
        let hz = bin as f32 * 25.;
        if self.center == 0. {
            self.center = hz;
        }
        self.center += (hz - self.center).clamp(-4., 4.);
        self.cut.center(self.center);
        self.boost.center(target);
    }

    fn apply(&mut self, block: &mut Block) {
        // Swapping pole and zero damping makes the two responses inverse
        // when centers agree. Fade in the pair as a unit, not individual poles.
        const BROAD: f32 = 0.40;
        const NARROW: f32 = 0.18;
        self.cut.fixed(block, NARROW / BROAD - 1., BROAD);
        self.boost.fixed(block, BROAD / NARROW - 1., NARROW);
    }
}

#[derive(Default)]
pub(super) struct Tract {
    pairs: [Resonance; 2],
    updates: u32,
    mix: f32,
    gap: u16,
}

impl Tract {
    pub(super) fn seed(&mut self, prior: Self, target: [f32; 2]) {
        self.updates = prior.updates;
        for ((pair, old), hz) in self.pairs.iter_mut().zip(prior.pairs).zip(target) {
            pair.mass = old.mass;
            pair.center = old.center;
            pair.cut.center(pair.center);
            pair.boost.center(hz);
        }
    }
    pub fn warp(&self, target: [f32; 2]) -> f32 {
        if self.updates < 80 {
            return 0.;
        }
        let ratios = [
            target[0] / self.pairs[0].center,
            target[1] / self.pairs[1].center,
        ];
        ((ratios[0] * ratios[1]).sqrt() - 1.).clamp(-0.08, 0.18)
    }
    pub fn observe(&mut self, formants: [f32; 3], target: [f32; 2]) {
        self.updates = self.updates.saturating_add(1);
        self.gap = 0;
        for ((pair, &source), reference) in self.pairs.iter_mut().zip(&formants[1..]).zip(target) {
            pair.observe(source, reference);
        }
    }
    pub fn apply(&mut self, block: &mut Block, strength: f32, budget: super::Budget) {
        if self.updates == 0 {
            return;
        }
        let dry = *block;
        for pair in &mut self.pairs {
            pair.apply(block);
        }
        self.gap = self.gap.saturating_add(1);
        let change = if budget == super::Budget::FadeToDry {
            -self.mix.min(0.25)
        } else if self.gap >= 160 {
            -self.mix.min(0.025)
        } else {
            let goal = strength * (self.updates as f32 / 240.).min(1.);
            (goal - self.mix).clamp(-0.02, 0.02)
        };
        for (i, (x, y)) in block.iter_mut().zip(dry).enumerate() {
            *x = y + (*x - y) * (self.mix + change * (i + 1) as f32 / HOP as f32);
        }
        self.mix += change;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Budget;
    use std::f32::consts::TAU;

    fn tone() -> Block {
        std::array::from_fn(|i| {
            let phase = TAU * i as f32 / HOP as f32;
            0.05 * ((3. * phase).sin() + (5. * phase).sin())
        })
    }

    #[test]
    fn equal_centers_cancel_even_during_startup() {
        let mut t = Tract::default();
        for _ in 0..300 {
            t.observe([400., 1200., 2800.], [1200., 2800.]);
            let mut out = tone();
            t.apply(&mut out, 1., Budget::Full);
            assert!(out.iter().zip(tone()).all(|(a, b)| (a - b).abs() < 2e-6));
        }
    }

    #[test]
    fn moves_resonance_and_releases_on_overload() {
        let mut t = Tract::default();
        let mut out = tone();
        for _ in 0..400 {
            t.observe([400., 1200., 2800.], [2000., 2800.]);
            out = tone();
            t.apply(&mut out, 1., Budget::Full);
        }
        let level = |n: f32| {
            let mut z = [0.; 2];
            for (i, v) in out.iter().enumerate() {
                let (s, c) = (TAU * n * i as f32 / HOP as f32).sin_cos();
                z[0] += v * s;
                z[1] += v * c;
            }
            z[0].hypot(z[1])
        };
        assert!(level(5.) > 3. * level(3.));
        t.observe([400., 2700., 3800.], [2000., 2800.]);
        assert_eq!(t.pairs[0].center, 1200.);
        for _ in 0..5 {
            out = tone();
            t.apply(&mut out, 1., Budget::FadeToDry);
        }
        assert_eq!(out, tone());
    }
}
