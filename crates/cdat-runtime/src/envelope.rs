use cdat_core::{Block, VoicedSplit, HOP, WINDOW};

/// Estimate the typical spectral balance *after* grain synthesis, before EQ.
/// A rolling window avoids training on a fraction of a low-pitch cycle.
#[derive(Default)]
pub(super) struct Envelope {
    split: VoicedSplit,
    powers: [(f64, f64); WINDOW / HOP],
    cursor: usize,
    typical: Option<f32>,
    low: f32,
    amount: f32,
}

impl Envelope {
    pub fn apply(&mut self, signal: &mut Block, target: f32, evidence: f32) {
        let mut total = 0.;
        let mut high = 0.;
        for &sample in signal.iter() {
            let x = f64::from(sample);
            total += x * x;
            high += self.split.high(x).powi(2);
        }
        self.powers[self.cursor] = (total, high);
        self.cursor = (self.cursor + 1) % self.powers.len();
        let (total, high) = self
            .powers
            .iter()
            .fold((0., 0.), |(a, b), (x, y)| (a + x, b + y));
        if evidence > 0. && total > 1e-5 {
            let fraction = (high / total).min(1.) as f32;
            let typical = self.typical.get_or_insert(fraction);
            // Bounded influence of isolated bright vowels and adjacent frication.
            *typical += (fraction - *typical).clamp(-0.04, 0.04) * 0.025;
        }
        let source = self.typical.unwrap_or(target);
        let goal = evidence * (((target + 0.025) / (source + 0.025)).sqrt() - 1.).clamp(-0.5, 0.35);
        let next = self.amount + (goal - self.amount).clamp(-0.125, 0.125);
        for (i, x) in signal.iter_mut().enumerate() {
            let d = *x - self.low;
            let high = 0.9621952 * d;
            self.low += 0.07560951 * d;
            *x += high * (self.amount + (next - self.amount) * (i + 1) as f32 / HOP as f32);
        }
        self.amount = next;
    }
}

#[test]
fn voiced_shelf_moves_both_ways_and_releases() {
    for (target, sign) in [(0.01, -1.), (0.95, 1.)] {
        let mut env = Envelope::default();
        let tone: Block = std::array::from_fn(|i| {
            let phase = std::f32::consts::TAU * i as f32 / HOP as f32;
            0.1 * (phase.sin() + (6. * phase).sin())
        });
        let energy = |x: Block| x.iter().map(|v| v * v).sum::<f32>();
        for _ in 0..100 {
            let mut block = tone;
            env.apply(&mut block, target, 1.);
        }
        let mut out = tone;
        env.apply(&mut out, target, 1.);
        assert!(sign * (energy(out) - energy(tone)) > 0.1);
        for _ in 0..5 {
            out = tone;
            env.apply(&mut out, target, 0.);
        }
        assert_eq!(out, tone);
    }
}
