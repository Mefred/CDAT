use cdat_core::{Block, HOP, RATE};

#[derive(Default)]
struct Section {
    band: f32,
    low: f32,
}

impl Section {
    fn process(&mut self, block: &mut Block, g: f32, k: f32, start: f32, end: f32) {
        let norm = 1. / (1. + g * (g + k));
        for (i, x) in block.iter_mut().enumerate() {
            let high = (*x - (k + g) * self.band - self.low) * norm;
            let band = self.band + g * high;
            self.band += 2. * g * high;
            self.low += 2. * g * band;
            *x += (high - *x) * (start + (end - start) * (i + 1) as f32 / HOP as f32);
        }
    }
}

/// Suppress low-frequency residue during sustained large upward shifts.
/// Keep the filter warm across short gaps where pitch evidence disappears.
#[derive(Default)]
pub(super) struct Subpitch {
    first: Section,
    second: Section,
    depth: f32,
    steep_goal: f32,
    mix: f32,
    goal: f32,
    gap: u8,
}

impl Subpitch {
    pub fn apply(&mut self, block: &mut Block, p10: f32, ratio: Option<f32>, emergency: bool) {
        if let Some(r) = ratio {
            self.gap = 0;
            self.goal = ((r - 1.7) / 0.4).clamp(0., 1.);
        } else {
            self.gap = self.gap.saturating_add(1);
            if self.gap >= 160 {
                self.goal = 0.;
            }
        }
        self.filter(block, 0.72 * p10, emergency, false);
    }

    /// With a measured spectrum, remove sub-fundamental energy before
    /// estimating the correction, including gaps in source F0 tracking.
    pub fn condition(
        &mut self,
        block: &mut Block,
        p10: f32,
        strength: f32,
        ratio: Option<f32>,
        emergency: bool,
    ) {
        self.goal = strength;
        // Retain the last transposition through gaps. A missed period is
        // exactly where a low unshifted fundamental can return.
        if let Some(r) = ratio {
            self.steep_goal = ((r - 1.7) / 0.4).clamp(0., 1.);
        }
        self.filter(block, 0.9 * p10, emergency, true);
    }

    fn filter(&mut self, block: &mut Block, cutoff: f32, emergency: bool, steep: bool) {
        if emergency {
            self.goal = 0.;
        }
        let step = if emergency { 0.25 } else { 0.025 };
        let next = self.mix + (self.goal - self.mix).clamp(-step, step);
        let g = (std::f32::consts::PI * cutoff.min(160.) / RATE as f32).tan();
        // Morph from one Butterworth section to the two quadratic
        // factors of the fourth-order response for large upward shifts.
        let next_depth = self.depth + (self.steep_goal - self.depth).clamp(-0.0125, 0.0125);
        let k = std::f32::consts::SQRT_2;
        self.first
            .process(block, g, k + next_depth * (1.847759 - k), self.mix, next);
        if steep {
            self.second.process(
                block,
                g,
                0.76536685,
                self.depth * self.mix,
                next_depth * next,
            );
        }
        self.depth = next_depth;
        self.mix = next;
    }
}

#[test]
fn rejects_low_residue_only_during_large_shifts() {
    let mut filter = Subpitch::default();
    let mut sine = [0.; 2];
    let mut cosine = [0.; 2];
    for hop in 0..400 {
        let wave = |i: usize, hz: f32| {
            (std::f32::consts::TAU * hz * (hop * HOP + i) as f32 / RATE as f32).sin()
        };
        let dry = std::array::from_fn(|i| 0.1 * (wave(i, 80.) + wave(i, 200.)));
        let mut block = dry;
        let ratio = match hop {
            0..100 => Some(1.3),
            100..350 => Some(2.5),
            _ => None,
        };
        filter.apply(&mut block, 165., ratio, hop >= 390);
        if !(100..395).contains(&hop) {
            assert_eq!(block, dry);
        }
        if (200..300).contains(&hop) {
            for (i, x) in block.iter().enumerate() {
                for (k, hz) in [80., 200.].into_iter().enumerate() {
                    let phase = std::f32::consts::TAU * hz * (hop * HOP + i) as f32 / RATE as f32;
                    sine[k] += x * phase.sin();
                    cosine[k] += x * phase.cos();
                }
            }
        }
    }
    // 12000 samples at amplitude 0.1 give 600 for an unfiltered tone.
    assert!(sine[0].hypot(cosine[0]) < 270.);
    assert!(sine[1].hypot(cosine[1]) > 550.);
}

#[test]
fn large_shifts_attenuate_residue_through_pitch_gaps() {
    let measure = |ratio| {
        let mut filter = Subpitch::default();
        let mut components = [[0.; 2]; 2];
        for hop in 0..400 {
            let phase = |i, hz| std::f32::consts::TAU * (hop * HOP + i) as f32 * hz / RATE as f32;
            let mut signal =
                std::array::from_fn(|i| 0.1 * (phase(i, 80.).sin() + phase(i, 200.).sin()));
            filter.condition(&mut signal, 165., 1., (hop < 300).then_some(ratio), false);
            if hop >= 300 {
                for (i, x) in signal.iter().enumerate() {
                    for (z, hz) in components.iter_mut().zip([80., 200.]) {
                        let (s, c) = phase(i, hz).sin_cos();
                        z[0] += s * x;
                        z[1] += c * x;
                    }
                }
            }
        }
        components.map(|[s, c]| s.hypot(c))
    };
    let normal = measure(1.3);
    let raised = measure(2.4);
    assert!(raised[0] < 0.35 * normal[0]);
    assert!(raised[1] > 0.95 * normal[1]);
}
