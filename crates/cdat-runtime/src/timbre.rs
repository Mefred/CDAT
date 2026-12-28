//! Long-term matching on the actual shifted output. The analysis tap precedes
//! the bell cascade, so gains cannot feed back into the estimated source.
use cdat_core::*;
use cdat_dsp::Bank;

#[derive(Default)]
pub(super) struct Bell {
    band: f32,
    low: f32,
    gain: f32,
    g: f32,
}

impl Bell {
    fn apply(&mut self, block: &mut Block, goal: f32) {
        self.filter(block, goal, 0.48);
    }
    pub fn center(&mut self, hz: f32) {
        self.g = (std::f32::consts::PI * hz / RATE as f32).tan();
    }
    pub fn fixed(&mut self, block: &mut Block, gain: f32, k: f32) {
        self.gain = gain;
        self.filter(block, gain, k);
    }
    pub(super) fn filter(&mut self, block: &mut Block, goal: f32, k: f32) {
        self.slew(block, goal, k, 0.012);
    }
    pub(super) fn slew(&mut self, block: &mut Block, goal: f32, k: f32, limit: f32) {
        let g = self.g;
        // Trapezoidal state-variable bandpass with unity center response.
        let norm = 1. / (1. + g * (g + k));
        let change = (goal - self.gain).clamp(-limit, limit);
        for (i, x) in block.iter_mut().enumerate() {
            let high = (*x - (k + g) * self.band - self.low) * norm;
            let band = self.band + g * high;
            self.band += 2. * g * high;
            self.low += 2. * g * band;
            *x += k * band * (self.gain + change * (i + 1) as f32 / HOP as f32);
        }
        self.gain += change;
    }
}

pub(super) struct Timbre {
    bells: [Bell; VOICE_BANDS],
    history: [f32; WINDOW],
    power: Spectrum,
    goal: Spectrum,
    tick: usize,
    mix: f32,
    updates: u16,
    gap: u16,
}

impl Default for Timbre {
    fn default() -> Self {
        Self {
            bells: std::array::from_fn(|i| Bell {
                g: (std::f32::consts::PI * ((VOICE_EDGES[i] * VOICE_EDGES[i + 1]) as f32).sqrt()
                    / FFT as f32)
                    .tan(),
                ..Bell::default()
            }),
            history: [0.; WINDOW],
            power: [0.; VOICE_BANDS],
            goal: [0.; VOICE_BANDS],
            tick: 0,
            mix: 0.,
            updates: 0,
            gap: 0,
        }
    }
}

impl Timbre {
    pub(super) fn seed(&mut self, prior: Self) {
        self.power = prior.power;
        self.goal = prior.goal;
        self.updates = prior.updates;
    }
    fn learn(&mut self, bands: Spectrum, target: Spectrum) {
        let energy = bands.iter().sum::<f32>();
        if energy < 1e-4 {
            return;
        }
        self.updates = self.updates.saturating_add(1);
        let weight = energy.sqrt().recip();
        // Bound the influence of short frication bursts on voiced bands.
        for ((p, x), t) in self.power.iter_mut().zip(bands).zip(target) {
            let x = x.min(energy * (t * 15. + 0.001));
            *p = 0.99 * *p + x * weight;
        }
        let total = self.power.iter().sum::<f32>();
        for ((gain, p), t) in self.goal.iter_mut().zip(self.power).zip(target) {
            let ratio = (t + 0.0002) / (p / total + 0.0002);
            let exponent = if ratio > 1. { 0.45 } else { 0.72 };
            let correction = ratio.powf(exponent).clamp(0.35, 1.65) - 1.;
            *gain = correction * (self.updates as f32 / 45.).min(1.);
        }
    }

    pub fn apply(
        &mut self,
        bank: &mut Bank,
        block: &mut Block,
        target: Spectrum,
        evidence: f32,
        budget: super::Budget,
    ) {
        self.history.copy_within(HOP.., 0);
        self.history[DELAY..].copy_from_slice(block);
        self.tick = (self.tick + 1) % 4;
        if self.tick == 0 && evidence > 0. && budget == super::Budget::Full {
            self.learn(bank.voiced_power(&self.history), target);
        }
        let dry = *block;
        for (bell, goal) in self.bells.iter_mut().zip(self.goal) {
            bell.apply(block, goal);
        }
        // Gating on every missed pitch frame modulates syllables. Keep
        // the last blend across short gaps, releasing on prolonged silence.
        self.gap = if evidence > 0. {
            0
        } else {
            self.gap.saturating_add(1)
        };
        let change = if budget == super::Budget::FadeToDry {
            -self.mix.min(0.25)
        } else if self.gap >= 160 {
            -self.mix.min(0.025)
        } else {
            (evidence - self.mix).clamp(0., 0.1)
        };
        for (i, (x, y)) in block.iter_mut().zip(dry).enumerate() {
            *x = y + (*x - y) * (self.mix + change * (i + 1) as f32 / HOP as f32);
        }
        self.mix += change;
    }
}

#[test]
fn adjusts_tonal_balance_and_releases_without_learning_from_overload() {
    use super::Budget;
    let mut eq = Timbre::default();
    let mut bank = Bank::default();
    let mut target = [0.; VOICE_BANDS];
    target[1] = 0.9;
    target[5] = 0.1;
    let tone: Block = std::array::from_fn(|i| {
        let phase = std::f32::consts::TAU * i as f32 / HOP as f32;
        0.05 * (phase.sin() + (5. * phase).sin())
    });
    let mut output = tone;
    for _ in 0..400 {
        output = tone;
        eq.apply(&mut bank, &mut output, target, 1., Budget::Full);
    }
    let magnitude = |h: f32| {
        let mut v = [0.; 2];
        for (i, x) in output.iter().enumerate() {
            let (s, c) = (std::f32::consts::TAU * i as f32 * h / HOP as f32).sin_cos();
            v[0] += x * s;
            v[1] += x * c;
        }
        v[0].hypot(v[1])
    };
    assert!(magnitude(1.) > 2. * magnitude(5.));
    let power = eq.power;
    for _ in 0..8 {
        output = tone;
        eq.apply(&mut bank, &mut output, target, 1., Budget::HoldFilter);
    }
    for _ in 0..5 {
        output = tone;
        eq.apply(&mut bank, &mut output, target, 0., Budget::FadeToDry);
    }
    assert_eq!(power, eq.power);
    assert_eq!(output, tone);
}

#[test]
fn isolated_burst_has_bounded_influence_on_weak_band() {
    let mut eq = Timbre::default();
    let mut target = [0.; VOICE_BANDS];
    target[0] = 0.999;
    target[8] = 0.001;
    for _ in 0..100 {
        eq.learn(target, target);
    }
    assert!(eq.goal[8].abs() < 1e-4);
    let mut burst = [0.; VOICE_BANDS];
    burst[8] = 1.;
    eq.learn(burst, target);
    assert!((-0.2..0.).contains(&eq.goal[8]));
}
