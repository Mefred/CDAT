mod fir;
use cdat_analysis::Estimate;
use cdat_core::*;
use cdat_profile::Vertex;
use std::f32::consts::TAU;

#[derive(Default)]
pub struct Synth {
    filter: fir::Filter,
    source_phase: [f32; 8],
    target_phase: [f32; 8],
    source_amp: [f32; 8],
    target_amp: [f32; 8],
    weight: f32,
    previous: Option<(Estimate<f32>, Vertex, f32)>,
}
impl Synth {
    pub fn render(
        &mut self,
        dry: Block,
        observation: Option<(Estimate<f32>, Vertex, f32)>,
        strength: f32,
    ) -> Block {
        self.render_with_budget(dry, observation, strength, true)
    }
    pub fn render_with_budget(
        &mut self,
        dry: Block,
        observation: Option<(Estimate<f32>, Vertex, f32)>,
        strength: f32,
        refit: bool,
    ) -> Block {
        let desired = observation.map_or(0., |(e, v, _)| e.confidence * v.confidence * strength);
        let Some((e, v, pitch)) = observation.or(self.previous) else {
            return dry;
        };
        if self.previous.is_none() {
            self.source_phase = e.phase;
            self.target_phase = e.phase;
            self.source_amp = e.amplitude;
        }
        self.previous = Some((e, v, pitch));
        let norm = |a: [f32; 8]| a.iter().map(|x| x * x).sum::<f32>().sqrt();
        let level = norm(e.amplitude).min(1.414 * e.rms) / norm(v.harmonics);
        let target = v.harmonics.map(|h| h * level);
        let mut residual = dry;
        let mut replacement = [0.; HOP];
        let mut weights = [0.; HOP];
        let end = self.weight + (desired - self.weight).clamp(-0.25, 0.25);
        for (i, w) in weights.iter_mut().enumerate() {
            *w = self.weight + (end - self.weight) * (i + 1) as f32 / HOP as f32
        }
        for h in 0..8 {
            let omega = TAU * (h + 1) as f32 / RATE as f32;
            let drift = if observation.is_some() {
                (e.phase[h] - self.source_phase[h] + TAU * 0.5).rem_euclid(TAU) - TAU * 0.5
            } else {
                0.
            };
            let ds = omega * e.pitch + drift / HOP as f32;
            let dt = omega * pitch;
            for i in 0..HOP {
                let t = i as f32 / HOP as f32;
                let a = self.source_amp[h] + t * (e.amplitude[h] - self.source_amp[h]);
                let b = self.target_amp[h] + t * (target[h] - self.target_amp[h]);
                residual[i] -= weights[i] * a * self.source_phase[h].cos();
                replacement[i] += weights[i] * b * self.target_phase[h].cos();
                self.source_phase[h] += ds;
                self.target_phase[h] += dt;
            }
            self.source_phase[h] = self.source_phase[h].rem_euclid(TAU);
            self.target_phase[h] = self.target_phase[h].rem_euclid(TAU);
        }
        self.target_amp = target;
        self.source_amp = e.amplitude;
        let mut filtered = residual;
        self.filter
            .apply(e.formants, v.formants, &mut filtered, refit);
        self.weight = end;
        if end == 0. {
            *self = Self::default();
        }
        std::array::from_fn(|i| {
            residual[i] + weights[i] * (filtered[i] - residual[i]) + replacement[i]
        })
    }
}
