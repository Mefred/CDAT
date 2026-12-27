mod noise;
use cdat_analysis::{observe, Period, HISTORY};
use cdat_core::*;
use cdat_dsp::{
    masks::{apply_mask, Separator},
    Bank,
};
use cdat_manifold::Solver;
use cdat_profile::Profile;
use cdat_wshst::{Grains, Synth};

const BINS: usize = 224;

struct Baseline {
    mass: [f32; BINS],
    sum: [f32; BINS],
    frames: u32,
    previous: Option<(f32, f32, f32)>,
    missed: u8,
}

impl Default for Baseline {
    fn default() -> Self {
        Self {
            mass: [0.; BINS],
            sum: [0.; BINS],
            frames: 0,
            previous: None,
            missed: 0,
        }
    }
}

impl Baseline {
    fn map(&mut self, hz: f32, target: [f32; 3], confidence: f32) -> f32 {
        if confidence < 0.4 {
            return hz;
        }
        // Forget on voiced time only. Keep the within-bin mean so a steady
        // tone does not pick up an audible detuning from histogram rounding.
        let x = hz.ln();
        let bin = (((hz / 60.).ln() * 100.) as usize).min(BINS - 1);
        let mut total = 0.;
        for (i, (m, s)) in self.mass.iter_mut().zip(&mut self.sum).enumerate() {
            let weight = if i == bin { confidence } else { 0. };
            *m = *m * 0.9995 + weight;
            *s = *s * 0.9995 + x * weight;
            total += *m;
        }
        let [lo, mid, hi] = [0.1, 0.5, 0.9].map(|q| {
            let mut left = q * total;
            for (&m, &s) in self.mass.iter().zip(&self.sum) {
                left -= m;
                if left <= 0. && m > 0. {
                    return s / m;
                }
            }
            x
        });
        self.frames = self.frames.saturating_add(1);
        let range = if self.frames < 400 || hi - lo < 0.08 {
            1.
        } else {
            ((target[2] / target[0]).ln() / (hi - lo)).clamp(0.72, 1.2)
        };
        let shift = (target[1].ln() + range * (x - mid) - x).clamp(-1., 1.);
        (x + shift).exp().clamp(60., 500.)
    }

    fn track(
        &mut self,
        period: Option<Period<f32>>,
        target: [f32; 3],
        strength: f32,
    ) -> Option<(f32, f32, f32)> {
        let Some(p) = period.filter(|p| p.confidence >= 0.4) else {
            self.missed = self.missed.saturating_add(1);
            if self.missed > 3 {
                self.previous = None;
            }
            let (a, b, w) = self.previous?;
            return Some((a, b, w * (1. - 0.15 * self.missed as f32)));
        };
        let mapped = self.map(p.hz, target, p.confidence);
        let hz = p.hz * (mapped / p.hz).powf(strength);
        let gain = (p.confidence * 1.8).min(1.) * (strength * 8.).min(1.);
        self.missed = 0;
        self.previous = Some((p.hz, hz.clamp(60., 500.), gain));
        self.previous
    }
}
/// Live scheduling is external. Every tier advances the same sample timeline.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Budget {
    Full,
    HoldFilter,
    FadeToDry,
}

#[derive(Default)]
pub struct Engine {
    bank: Bank,
    separator: Separator,
    noise: noise::Shaper,
    pub shaped: u64,
    history: History,
    solver: Solver,
    synth: Synth,
    grains: Grains,
    baseline: Baseline,
    profile: Option<Profile>,
    strength: f32,
    pitch: bool,
    pub limited: u64,
    pub max_reduction: f32,
    pub voiced: u64,
}
struct History([f32; HISTORY]);
impl Default for History {
    fn default() -> Self {
        Self([0.; HISTORY])
    }
}
impl Engine {
    pub fn new(p: Profile, strength: f32, pitch: bool) -> Result<Self, &'static str> {
        p.validate()?;
        if !(0.0..=1.).contains(&strength) {
            return Err("strength must be 0 to 1");
        }
        Ok(Self {
            profile: Some(p),
            strength,
            pitch,
            ..Self::default()
        })
    }
    /// A discontinuity invalidates phase and overlap, but not the speaker baseline.
    pub fn discontinuity(&mut self) {
        self.bank.reset();
        self.noise = noise::Shaper::default();
        self.separator.reset();
        self.history.0.fill(0.);
        self.solver = Solver::default();
        self.synth = Synth::default();
        self.grains = Grains::default();
        self.baseline.previous = None;
    }
    pub fn process(&mut self, input: &Block) -> Block {
        self.process_with_budget(input, Budget::Full)
    }
    pub fn process_with_budget(&mut self, input: &Block, budget: Budget) -> Block {
        let clean = input.map(|x| if x.is_finite() { x.clamp(-1., 1.) } else { 0. });
        if self.strength == 0. {
            return self.bank.process(&clean, |_, _, _| {});
        }
        let samples = &mut self.history.0;
        samples.copy_within(HOP.., 0);
        samples[HISTORY - HOP..].copy_from_slice(&clean);
        let Some(p) = &self.profile else {
            return self.bank.process(&clean, |_, _, _| {});
        };
        let mut estimate = None;
        let mut period = None;
        let (base, eligible) = self.bank.process_pair(&clean, |start, bins, branch| {
            if budget == Budget::FadeToDry {
                self.separator.reset();
                self.noise = noise::Shaper::default();
                return;
            }
            if start >= 0 {
                (period, estimate) = observe(samples, start);
            }
            let pitch = period.map(|e| (e.hz, e.confidence));
            let masks = self.separator.analyze(bins, pitch);
            branch.copy_from_slice(bins);
            apply_mask(branch, &masks, |m| m.harmonic + 0.65 * m.residual);
            let periodic = period.map_or(0., |e| e.confidence);
            if self
                .noise
                .apply(bins, &masks, &p.noise, self.strength * (1. - periodic))
            {
                self.shaped += 1;
            }
        });

        let state = estimate.map(|e| {
            self.voiced += 1;
            let v = self.solver.solve(p, e.formants);
            (e, v)
        });
        let refit = budget == Budget::Full;
        let wet = if self.pitch {
            let track = if budget == Budget::FadeToDry {
                self.baseline.previous = None;
                None
            } else {
                self.baseline.track(period, p.pitch, self.strength)
            };
            let delta = self.grains.correction(samples, track);
            let shifted = std::array::from_fn(|i| eligible[i] + delta[i]);
            self.synth
                .color(shifted, state, 0.18 * self.strength, refit)
        } else {
            let fixed = state.map(|(e, v)| (e, v, e.pitch));
            self.synth
                .render_with_budget(eligible, fixed, self.strength, refit)
        };
        // The grain correction is relative to the aligned full-band input.
        // Keep the WOLA noise edit and apply color only to the shifted branch.
        std::array::from_fn(|i| {
            let x = base[i] + (wet[i] - eligible[i]);
            if !x.is_finite() {
                return 0.;
            }
            if x.abs() > 0.98 {
                self.limited += 1;
                self.max_reduction = self.max_reduction.max(1. - 0.98 / x.abs());
            }
            x.clamp(-0.98, 0.98)
        })
    }
}
#[test]
fn relative_mapping() {
    let mut baseline = Baseline::default();
    let target = [130., 160., 190.];
    assert_eq!(baseline.map(120., target, 0.2), 120.);
    for _ in 0..400 {
        baseline.map(120., target, 1.);
    }
    let raised = baseline.map(132., target, 1.);
    assert!((raised - 176.).abs() < 0.1);
}

#[test]
fn short_gaps_release_and_do_not_train() {
    let mut baseline = Baseline::default();
    let target = [150., 190., 235.];
    let period = Period {
        hz: 80.,
        confidence: 1.,
        start: 0,
    };
    for _ in 0..200 {
        baseline.track(Some(period), target, 1.);
    }
    let mut last = 1.;
    for _ in 0..3 {
        let (_, hz, weight) = baseline.track(None, target, 1.).unwrap();
        assert!((hz - 190.).abs() < 0.1);
        assert!(weight < last);
        last = weight;
    }
    assert!(baseline.track(None, target, 1.).is_none());
    assert_eq!(baseline.frames, 200);
}
