//! Measure harmonics after pitch and tract changes, before correction.
use super::{timbre::Bell, Budget};
use cdat_core::{Block, HOP, WINDOW};
use cdat_profile::HarmonicBalance;
use std::f32::consts::TAU;

struct History([f32; WINDOW]);
impl Default for History {
    fn default() -> Self {
        Self([0.; WINDOW])
    }
}

#[derive(Default)]
pub(super) struct Harmonics {
    history: History,
    periods: [f32; WINDOW / HOP],
    tick: usize,
    hz: f32,
    filters: [Bell; 3],
    error: [f32; 3],
    count: u16,
    mix: f32,
}

// A sliding 20 ms Hann projection. Four-sample means keep the
// recurrence short; H4 is at most 2 kHz for supported pitches.
fn levels(samples: &[f32; WINDOW], hz: f32) -> Option<[f32; 3]> {
    let mut re = [0.; 4];
    let mut im = [0.; 4];
    let mut c = [1.; 4];
    let mut s = [0.; 4];
    let steps = [1., 2., 3., 4.].map(|h| (TAU * h * hz / 12000.).sin_cos());
    let mut energy = 0.;
    for (i, part) in samples.as_chunks::<4>().0.iter().enumerate() {
        let x = part.iter().sum::<f32>() * 0.25;
        energy += x * x;
        let y = x * (0.5 - 0.5 * (TAU * i as f32 / 240.).cos());
        for j in 0..4 {
            re[j] += y * c[j];
            im[j] += y * s[j];
            let (a, b) = steps[j];
            (c[j], s[j]) = (c[j] * b - s[j] * a, s[j] * b + c[j] * a);
        }
    }
    let power: [f32; 4] = std::array::from_fn(|i| re[i] * re[i] + im[i] * im[i]);
    if energy < 1e-6 || power[0] < energy * 0.3 {
        return None;
    }
    Some([1, 2, 3].map(|i| 10. * (power[i] / power[0]).max(1e-6).log10()))
}

impl Harmonics {
    pub fn apply(
        &mut self,
        block: &mut Block,
        pitch: Option<f32>,
        target: HarmonicBalance,
        median: f32,
        strength: f32,
        budget: Budget,
    ) {
        self.history.0.copy_within(HOP.., 0);
        self.history.0[WINDOW - HOP..].copy_from_slice(block);
        self.periods.rotate_left(1);
        self.periods[WINDOW / HOP - 1] = pitch.unwrap_or_default();
        self.tick = (self.tick + 1) % 4;
        if self.tick == 0 && budget == Budget::Full {
            let hz = self.periods[4];
            if hz > 0. && self.periods.iter().all(|x| (x - hz).abs() < 0.10 * hz) {
                if let Some(obs) = levels(&self.history.0, hz) {
                    let desired = target.at(hz / median);
                    self.count = self.count.saturating_add(1);
                    for j in 0..3 {
                        let diff = desired[j] - obs[j];
                        self.error[j] += (diff - self.error[j]).clamp(-4., 4.) * 0.075;
                    }
                }
            }
        }
        if self.count == 0 {
            return;
        }
        if let Some(f) = pitch {
            if self.hz == 0. || self.mix == 0. {
                self.hz = f;
            }
            self.hz += (f - self.hz).clamp(-6., 6.);
        }
        let dry = *block;
        for (j, filter) in self.filters.iter_mut().enumerate() {
            filter.center((j + 2) as f32 * self.hz);
            let db = (self.error[j] * 1.05).clamp(-12., 3.);
            filter.filter(block, 10f32.powf(db / 20.) - 1., 0.24);
        }
        let goal = if pitch.is_some() && budget != Budget::FadeToDry {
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

#[test]
fn moves_third_harmonic_and_releases_on_overload() {
    let target = HarmonicBalance {
        levels: [[-6., -24., -20.]; 4],
        counts: [0, 2000, 0],
    };
    let mut state = Harmonics::default();
    let mut tail = [0.; WINDOW];
    for n in 0..408 {
        let mut block = std::array::from_fn(|i| {
            let t = TAU * (n * HOP + i) as f32 / 240.;
            0.1 * (t.sin() + 0.5 * (2. * t).sin() + 0.5 * (3. * t).sin() + 0.1 * (4. * t).sin())
        });
        state.apply(&mut block, Some(200.), target, 200., 1., Budget::Full);
        if n >= 400 {
            tail[(n - 400) * HOP..(n - 399) * HOP].copy_from_slice(&block);
        }
    }
    let ratios = levels(&tail, 200.).unwrap();
    assert!(
        ratios[1] < -12. && (ratios[0] + 6.).abs() < 3.,
        "{ratios:?}"
    );
    let count = state.count;
    for _ in 0..5 {
        let mut block = [0.1; HOP];
        state.apply(&mut block, None, target, 200., 1., Budget::FadeToDry);
    }
    let mut block = [0.1; HOP];
    state.apply(&mut block, None, target, 200., 1., Budget::FadeToDry);
    assert_eq!(block, [0.1; HOP]);
    assert_eq!(state.count, count);
}
