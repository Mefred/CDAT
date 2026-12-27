mod noise;
use cdat_analysis::{stream, HISTORY};
use cdat_core::*;
use cdat_dsp::{
    masks::{apply_mask, Separator},
    Bank,
};
use cdat_manifold::Solver;
use cdat_profile::Profile;
use cdat_wshst::Synth;

#[derive(Default)]
struct Baseline {
    quantiles: [f32; 3],
    frames: u32,
}
impl Baseline {
    fn map(&mut self, hz: f32, target: [f32; 3], confidence: f32) -> f32 {
        let x = hz.ln();
        if confidence < 0.4 {
            return hz;
        }
        if self.frames == 0 {
            self.quantiles = [x - 0.1, x, x + 0.1]
        }
        self.frames = self.frames.saturating_add(1);
        let step = if self.frames < 200 { 0.004 } else { 0.00025 };
        for (m, q) in self.quantiles.iter_mut().zip([0.1, 0.5, 0.9]) {
            *m += (x - *m).clamp(-step * (1. - q), step * q);
        }
        let [lo, mid, hi] = self.quantiles;
        let range = if self.frames < 2000 {
            1.
        } else {
            ((target[2] / target[0]).ln() / (hi - lo).max(0.05)).clamp(0.75, 1.25)
        };
        let shift = (target[1].ln() + range * (x - mid) - x).clamp(-0.5, 0.5);
        (x + shift * (self.frames as f32 / 100.).min(1.) * confidence)
            .exp()
            .clamp(60., 500.)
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
        let (base, eligible) = self.bank.process_pair(&clean, |start, bins, branch| {
            if budget == Budget::FadeToDry {
                self.separator.reset();
                self.noise = noise::Shaper::default();
                return;
            }
            if start >= 0 {
                estimate = stream(samples, start);
            }
            let pitch = estimate.map(|e| (e.pitch, e.confidence));
            let masks = self.separator.analyze(bins, pitch);
            branch.copy_from_slice(bins);
            apply_mask(branch, &masks, |m| m.harmonic + 0.65 * m.residual);
            let periodic = estimate.map_or(0., |e| e.confidence);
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
            let pitch = if self.pitch {
                let mapped = self
                    .baseline
                    .map(e.pitch, p.pitch, e.confidence * v.confidence);
                e.pitch * (mapped / e.pitch).powf(self.strength)
            } else {
                e.pitch
            };
            (e, v, pitch)
        });
        let wet =
            self.synth
                .render_with_budget(eligible, state, self.strength, budget == Budget::Full);
        // Add only the change in the eligible branch. The complementary
        // turbulence, transient and reserved residual stay phase aligned.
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
