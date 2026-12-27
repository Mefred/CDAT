use cdat_analysis::{stream, HISTORY};
use cdat_core::*;
use cdat_dsp::Bank;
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
#[derive(Default)]
pub struct Engine {
    bank: Bank,
    history: [History; 2],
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
struct History([f32; WINDOW]);
impl Default for History {
    fn default() -> Self {
        Self([0.; WINDOW])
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
    pub fn process(&mut self, input: &Block) -> Block {
        let clean = input.map(|x| if x.is_finite() { x.clamp(-1., 1.) } else { 0. });
        let mut start = 0;
        let dry = self.bank.process(&clean, |t, _, _| start = t);
        if self.strength == 0. {
            return dry;
        }
        let [prev, current] = &mut self.history;
        prev.0.copy_within(HOP.., 0);
        prev.0[DELAY..].copy_from_slice(&current.0[..HOP]);
        current.0.copy_within(HOP.., 0);
        current.0[DELAY..].copy_from_slice(&clean);
        if start < 0 {
            return dry;
        }
        let Some(p) = &self.profile else { return dry };
        let samples: [f32; HISTORY] =
            std::array::from_fn(|i| self.history[i / WINDOW].0[i % WINDOW]);
        let state = stream(&samples, start).map(|e| {
            self.voiced += 1;
            let v = self.solver.solve(p, e.formants);
            let pitch = if self.pitch {
                self.baseline.map(
                    e.pitch,
                    p.pitch,
                    e.confidence * v.confidence * self.strength,
                )
            } else {
                e.pitch
            };
            (e, v, pitch)
        });
        self.synth.render(dry, state, self.strength).map(|x| {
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
