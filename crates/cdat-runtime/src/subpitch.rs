use cdat_core::{Block, HOP, RATE};

/// Suppress low-frequency residue during sustained large upward shifts.
/// Keep the filter warm across short gaps where pitch evidence disappears.
#[derive(Default)]
pub(super) struct Subpitch {
    band: f32,
    low: f32,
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
        self.filter(block, 0.72 * p10, emergency);
    }

    /// With a measured spectrum, remove sub-fundamental energy before
    /// estimating the correction, including gaps in source F0 tracking.
    pub fn condition(&mut self, block: &mut Block, p10: f32, strength: f32, emergency: bool) {
        self.goal = strength;
        self.filter(block, 0.9 * p10, emergency);
    }

    fn filter(&mut self, block: &mut Block, cutoff: f32, emergency: bool) {
        if emergency {
            self.goal = 0.;
        }
        let step = if emergency { 0.25 } else { 0.025 };
        let next = self.mix + (self.goal - self.mix).clamp(-step, step);
        // Bilinear second-order Butterworth high-pass in integrator form.
        let g = (std::f32::consts::PI * cutoff.min(160.) / RATE as f32).tan();
        let k = std::f32::consts::SQRT_2;
        let norm = 1. / (1. + g * (g + k));
        for (i, x) in block.iter_mut().enumerate() {
            let high = (*x - (k + g) * self.band - self.low) * norm;
            let band = self.band + g * high;
            self.band += 2. * g * high;
            self.low += 2. * g * band;
            *x += (high - *x) * (self.mix + (next - self.mix) * (i + 1) as f32 / HOP as f32);
        }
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
