mod dynamics;
mod envelope;
mod harmonics;
mod noise;
mod speech;
mod subpitch;
mod timbre;
mod tract;
mod vowels;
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
    pending: Option<(f32, u8)>,
}

impl Default for Baseline {
    fn default() -> Self {
        Self {
            mass: [0.; BINS],
            sum: [0.; BINS],
            frames: 0,
            previous: None,
            missed: 0,
            pending: None,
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
        let (span, goal) = if x < mid {
            (mid - lo, (target[1] / target[0]).ln())
        } else {
            (hi - mid, (target[2] / target[1]).ln())
        };
        // Ramp in separately for the low and high registers. A speaker who
        // has yet to use one side keeps their own intervals on that side.
        let evidence = ((self.frames as f32 - 160.) / 480.).clamp(0., 1.)
            * ((span - 0.04) / 0.06).clamp(0., 1.);
        let range = 1. + evidence * ((goal / span.max(0.04)).clamp(0.58, 1.32) - 1.);
        let shift = (target[1].ln() + range * (x - mid) - x).clamp(-1., 1.);
        (x + shift).exp().clamp(60., 500.)
    }

    fn reset_track(&mut self) {
        self.previous = None;
        self.pending = None;
        self.missed = 0;
    }

    // A sudden octave error would alter both the period used for grain
    // placement and the oral estimate used for color. Gate them together.
    fn suspect_jump(&mut self, period: Option<Period<f32>>) -> bool {
        let hz = period.filter(|p| p.confidence >= 0.4).map(|p| p.hz);
        let (Some((last, _, _)), Some(hz)) = (self.previous, hz) else {
            self.pending = None;
            return false;
        };
        if (0.625..=1.6).contains(&(hz / last)) {
            self.pending = None;
            return false;
        }
        let count = match self.pending {
            Some((prior, n)) if (0.9..=1.1).contains(&(hz / prior)) => n + 1,
            _ => 1,
        };
        if count >= 4 {
            self.pending = None;
            return false;
        }
        self.pending = Some((hz, count));
        true
    }

    fn track(
        &mut self,
        period: Option<Period<f32>>,
        target: [f32; 3],
        strength: f32,
    ) -> Option<(f32, f32, f32)> {
        let Some(p) = period.filter(|p| p.confidence >= 0.4) else {
            self.missed = self.missed.saturating_add(1);
            // Compare to the last reliable period, never to another bridge.
            // This bounds drift and keeps weak frames out of the histogram.
            if let (Some((a, b, w)), Some(p)) = (self.previous, period) {
                if self.missed <= 6 && p.confidence >= 0.15 && (0.92..=1.08).contains(&(p.hz / a)) {
                    return Some((p.hz, (p.hz * b / a).clamp(60., 500.), w * 0.9));
                }
            }
            if self.missed > 3 {
                self.previous = None;
            }
            let (a, b, w) = self.previous?;
            return Some((a, b, w * (1. - 0.15 * self.missed as f32)));
        };
        let mapped = self.map(p.hz, target, p.confidence);
        // Limit changes to the transposition ratio, leaving the speaker's
        // own pitch movement intact when the histogram median changes bins.
        let mut shift = (mapped / p.hz).ln() * strength;
        // Suppress sub-perceptual detuning that otherwise accumulates
        // read offset and interpolation loss across a long steady vowel.
        let amount = ((shift.abs() - 0.005) / 0.01).clamp(0., 1.);
        shift *= amount;
        if let Some((source, output, _)) = self.previous {
            let prior = (output / source).ln();
            shift = shift.clamp(prior - 0.006, prior + 0.006);
        }
        let hz = p.hz * shift.exp();
        // Mixing dry and shifted periodic signals produces two fundamentals.
        // Once accepted, use the full correction with the existing grain ramp.
        let gain = (strength * 8.).min(1.);
        self.missed = 0;
        self.previous = Some((p.hz, hz.clamp(60., 500.), gain));
        self.previous
    }
}
fn env_at(freq: f32, pitch: f32, harmonics: [f32; 8]) -> f32 {
    if freq <= 0.0 || pitch <= 0.0 {
        return 1e-6;
    }
    let h = freq / pitch; // 1-based harmonic number
    if h < 0.8 || h > 8.2 {
        // extrapolate with gentle tilt
        if h < 0.8 {
            return harmonics[0].max(1e-5);
        }
        let tail = harmonics[7].max(1e-5);
        let decay = (-(h - 8.0) * 0.08).exp();
        return (tail * decay).max(1e-6);
    }
    let i = (h - 1.0).clamp(0.0, 7.0);
    let i0 = i.floor() as usize;
    let i1 = (i0 + 1).min(7);
    let t = i - i0 as f32;
    (harmonics[i0] * (1.0 - t) + harmonics[i1] * t).max(1e-6)
}

fn envelope_gains(
    out: &mut [f32; 513],
    src_pitch: f32,
    tgt_pitch: f32,
    src_harmonics: [f32; 8],
    tgt_harmonics: [f32; 8],
    confidence: f32,
) {
    // Cube-root compressed spectral envelope ratio, smoothed over bands.
    // This is a lightweight structured sparse transport: local nonnegative
    // gains with bounded support and smoothness.
    let sum = src_harmonics.iter().sum::<f32>().max(1e-9);
    let src_harmonics = src_harmonics.map(|x| x / sum);
    let mut prev = 1.0f32;
    for (k, gain) in out.iter_mut().enumerate().skip(1) {
        let freq = k as f32 * RATE as f32 / FFT as f32;
        if freq >= src_pitch.max(tgt_pitch) * 8.5 + 800. {
            break;
        }
        let s = env_at(freq, src_pitch, src_harmonics).cbrt();
        let t = env_at(freq, tgt_pitch, tgt_harmonics).cbrt();
        let mut g = (t / s.max(1e-4)).clamp(0.6, 1.7);
        // Limit gain far from voiced energy.
        if freq > src_pitch * 8.5 && freq > tgt_pitch * 8.5 {
            let roll = ((freq - src_pitch.max(tgt_pitch) * 8.5) / 800.0).clamp(0.0, 1.0);
            g = 1.0 + (g - 1.0) * (1.0 - roll);
        }
        // Smooth to avoid ringing.
        let smoothed = prev + (g - prev) * 0.35;
        prev = smoothed;
        *gain = 1.0 + (smoothed - 1.0) * confidence;
    }
    out[0] = 1.0;
}

/// Live scheduling is external. Every tier advances the same sample timeline.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Budget {
    Full,
    HoldFilter,
    /// Skip analysis and propagate a reliable voiced track for at most 10 ms.
    HoldTrack,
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
    tract: tract::Tract,
    envelope: envelope::Envelope,
    subpitch: subpitch::Subpitch,
    harmonics: harmonics::Harmonics,
    timbre: timbre::Timbre,
    vowels: vowels::Matcher,
    baseline: Baseline,
    profile: Option<Profile>,
    strength: f32,
    pitch: bool,
    headroom: f32,
    dynamics: dynamics::Dynamics,
    speech: Option<speech::Transport>,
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
            speech: p
                .speech
                .as_ref()
                .filter(|_| pitch && strength > 0.)
                .map(speech::Transport::new)
                .transpose()?,
            profile: Some(p),
            strength,
            pitch,
            ..Self::default()
        })
    }
    /// Estimate source statistics before opening the stream. Discard the
    /// scratch engine's waveform, overlap, phase, filter state and counters.
    /// Input is mono 48 kHz. Calibration is outside the real-time path.
    pub fn calibrated(p: Profile, strength: f32, source: &[f64]) -> Result<Self, &'static str> {
        if strength == 0. {
            return Err("source calibration requires positive strength");
        }
        let target = p.upper_formants;
        let mut prior = Self::new(p, strength, true)?;
        for frame in source.chunks(HOP) {
            let mut block = [0.; HOP];
            for (dst, &sample) in block.iter_mut().zip(frame) {
                *dst = sample as f32;
            }
            prior.process(&block);
        }
        for _ in 0..prior.delay_samples() / HOP {
            prior.process(&[0.; HOP]);
        }
        if prior.baseline.frames < 200 {
            return Err("source calibration needs at least 0.5 seconds of reliable pitch");
        }
        let mut fresh = Self::new(prior.profile.take().unwrap(), strength, true)?;
        prior.baseline.reset_track();
        fresh.baseline = prior.baseline;
        if let Some(hz) = target {
            fresh.tract.seed(prior.tract, hz);
        }
        fresh.timbre.seed(prior.timbre);
        fresh.harmonics.seed(prior.harmonics);
        fresh.vowels.seed(prior.vowels);
        fresh.dynamics.seed(prior.dynamics);
        if let (Some(dst), Some(src)) = (&mut fresh.speech, prior.speech) {
            dst.seed(src);
        }
        Ok(fresh)
    }
    /// Total processing delay, excluding device buffering. Fixed at construction.
    pub fn delay_samples(&self) -> usize {
        DELAY
            + if self.speech.is_some() {
                cdat_dsp::ShortBank::DELAY
            } else {
                0
            }
    }
    /// A discontinuity invalidates phase and overlap, but not the speaker baseline.
    pub fn discontinuity(&mut self) {
        self.bank.reset();
        if let Some(s) = &mut self.speech {
            s.reset();
        }
        self.headroom = 0.;
        self.dynamics = dynamics::Dynamics::default();
        self.noise = noise::Shaper::default();
        self.separator.reset();
        self.history.0.fill(0.);
        self.solver = Solver::default();
        self.synth = Synth::default();
        self.grains = Grains::default();
        self.tract = tract::Tract::default();
        self.envelope = envelope::Envelope::default();
        self.subpitch = subpitch::Subpitch::default();
        self.harmonics = harmonics::Harmonics::default();
        self.timbre = timbre::Timbre::default();
        self.vowels = vowels::Matcher::default();
        self.baseline.reset_track();
    }
    pub fn process(&mut self, input: &Block) -> Block {
        self.process_with_budget(input, Budget::Full)
    }
    /// A missed deadline must never start a pitch track or extend an
    /// already weak track beyond four hops since reliable evidence.
    pub fn emergency_budget(&self) -> Budget {
        if self.pitch
            && self.baseline.previous.is_some()
            && self.baseline.pending.is_none()
            && self.baseline.missed < 4
        {
            Budget::HoldTrack
        } else {
            Budget::FadeToDry
        }
    }
    pub fn process_with_budget(&mut self, input: &Block, budget: Budget) -> Block {
        let budget = if budget == Budget::HoldTrack {
            self.emergency_budget()
        } else {
            budget
        };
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
            if matches!(budget, Budget::FadeToDry | Budget::HoldTrack) {
                self.separator.reset();
                self.noise = noise::Shaper::default();
                return;
            }
            if start >= 0 {
                (period, estimate) = observe(samples, start);
                if self.pitch && self.baseline.suspect_jump(period) {
                    period = None;
                    estimate = None;
                }
            }
            let pitch = period.map(|e| (e.hz, e.confidence));
            let masks = self.separator.analyze(bins, pitch);
            branch.copy_from_slice(bins);
            // Keep the transient, turbulence and remaining residual in the base path.
            apply_mask(branch, &masks, |m| m.harmonic + 0.25 * m.residual);

            // This envelope is defined on the unshifted frequency grid.
            // Pitched mode measures the rendered harmonics downstream instead.
            if let Some(e) = estimate.filter(|_| !self.pitch) {
                let conf = (e.confidence * self.strength).clamp(0., 1.);
                if conf > 0.01 {
                    let v = self.solver.peek(p, e.formants);
                    // Use vertex confidence softly; far formants still get some transport.
                    let vconf = (conf * (0.25 + 0.75 * v.confidence)).clamp(0., 1.);
                    let src_pitch = e.pitch.max(60.);
                    let tgt_pitch = src_pitch;
                    let mut spectral = [1.0f32; 513];
                    envelope_gains(
                        &mut spectral,
                        src_pitch,
                        tgt_pitch,
                        e.amplitude,
                        v.harmonics,
                        vconf,
                    );
                    for k in 1..513 {
                        let m = masks[k];
                        let hweight = (m.harmonic / (m.harmonic + m.residual + 1e-6)).clamp(0., 1.);
                        let g = 1.0 + (spectral[k] - 1.0) * hweight;
                        branch[k] *= g;
                        if k != cdat_core::FFT / 2 {
                            branch[cdat_core::FFT - k] *= g;
                        }
                    }
                }
            }

            let periodic = period.map_or(0., |e| e.confidence);
            if self.noise.apply(
                bins,
                &masks,
                &p.noise,
                self.strength * (1. - periodic),
                start,
            ) {
                self.shaped += 1;
            }
        });

        let state = estimate.map(|e| {
            self.voiced += 1;
            let v = self.solver.solve(p, e.formants);
            (e, v)
        });
        let refit = budget == Budget::Full;
        let mut rendered_pitch = None;
        let wet = if self.pitch {
            let track = if budget == Budget::FadeToDry {
                self.baseline.reset_track();
                None
            } else if budget == Budget::HoldTrack {
                // Use new waveform samples but keep the last pitch ratio and
                // advancing grain clock. No invented observations enter the fit.
                self.baseline.missed += 1;
                self.baseline.previous
            } else {
                self.baseline.track(period, p.pitch, self.strength)
            };
            if let (Some(target), Some(e)) = (
                p.upper_formants,
                estimate.filter(|e| e.confidence >= 0.4 && refit),
            ) {
                self.tract.observe(e.formants, target);
            }
            rendered_pitch = track.map(|(_, b, _)| b);
            let warp = p.upper_formants.map_or(0., |t| self.tract.warp(t)) * self.strength;
            let delta = self.grains.warped(samples, track, warp);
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
        let mut output = std::array::from_fn(|i| base[i] + (wet[i] - eligible[i]));
        if let Some(target) = p.high_fraction.filter(|_| self.pitch) {
            let evidence = period
                .filter(|e| e.confidence >= 0.4)
                .map_or(0., |e| e.confidence * self.strength);
            let emergency = budget == Budget::FadeToDry;
            if let Some(power) = p.spectrum {
                self.subpitch.condition(
                    &mut output,
                    p.pitch[0],
                    self.strength,
                    self.baseline.previous.map(|(a, b, _)| b / a),
                    emergency,
                );
                self.timbre.apply(
                    &mut self.bank,
                    &mut output,
                    power,
                    if evidence > 0. { self.strength } else { 0. },
                    budget,
                );
            } else {
                self.envelope.apply(&mut output, target, evidence);
                self.subpitch.apply(
                    &mut output,
                    p.pitch[0],
                    self.baseline.previous.map(|(a, b, _)| b / a),
                    emergency,
                );
            }
        }
        if self.pitch && p.upper_formants.is_some() {
            self.tract.apply(&mut output, self.strength, budget);
        }
        if let Some(balance) = p.harmonic_db.filter(|_| self.pitch) {
            self.harmonics.apply(
                &mut output,
                rendered_pitch,
                balance,
                p.pitch[1],
                self.strength,
                budget,
            );
        }
        if let Some(v) = p.vowels.as_ref().filter(|_| self.pitch) {
            self.vowels.apply(
                &mut self.bank,
                &mut output,
                v,
                rendered_pitch.is_some(),
                self.strength,
                budget,
            );
        }
        if self.pitch && p.spectrum.is_some() {
            let peak = samples[WINDOW..].iter().fold(0_f32, |p, x| p.max(x.abs()));
            if p.vowels.is_some() {
                self.dynamics.apply(
                    &samples[WINDOW..WINDOW + HOP],
                    &mut output,
                    peak,
                    if rendered_pitch.is_some() {
                        self.strength
                    } else {
                        0.
                    },
                    budget,
                );
            }
            let reserve = if budget == Budget::FadeToDry {
                0.
            } else {
                (peak - 0.78).max(0.) * self.strength
            };
            let release = if budget == Budget::FadeToDry {
                0.06
            } else {
                0.004
            };
            let step = (reserve - self.headroom).clamp(-release, 0.055);
            for (i, x) in output.iter_mut().enumerate() {
                *x *= 1. - (self.headroom + step * (i + 1) as f32 / HOP as f32);
            }
            self.headroom += step;
        }
        if let Some(s) = &mut self.speech {
            output = s.apply(&output, self.strength, budget);
        }
        output.map(|x| {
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

#[test]
fn octave_outliers_do_not_train_or_recolor() {
    for jump in [80., 320.] {
        let mut baseline = Baseline::default();
        let mut step = |hz| {
            let p = Some(Period {
                hz,
                confidence: 1.,
                start: 0,
            });
            let accepted = if baseline.suspect_jump(p) { None } else { p };
            baseline.track(accepted, [130., 180., 230.], 1.).unwrap()
        };
        let initial = step(160.);
        for _ in 0..3 {
            let held = step(jump);
            assert_eq!((held.0, held.1), (initial.0, initial.1));
        }
        assert_eq!(step(160.).0, 160.);
        for _ in 0..3 {
            assert_eq!(step(jump).0, 160.);
        }
        assert_eq!(step(jump).0, jump);
        assert_eq!(baseline.frames, 3);
    }
}

#[test]
fn median_change_preserves_inflection_and_slews_the_shift() {
    let mut baseline = Baseline::default();
    let mut step = |hz| {
        let p = Period {
            hz,
            confidence: 1.,
            start: 0,
        };
        let target = [130., 180., 230.];
        baseline.track(Some(p), target, 1.).unwrap().1
    };
    let first = step(120.);
    let raised = step(150.);
    assert!((raised / first - 1.25).abs() < 0.01);
    for _ in 0..50 {
        step(150.);
    }
    assert!((step(150.) - 180.).abs() < 0.1);
}

#[test]
fn weak_pitch_can_bridge_but_never_start_or_train_a_track() {
    let mut tracker = Baseline::default();
    let p = |hz, confidence| {
        Some(Period {
            hz,
            confidence,
            start: 0,
        })
    };
    let target = [150., 180., 220.];
    assert!(tracker.track(p(100., 0.25), target, 1.).is_none());
    let strong = tracker.track(p(100., 0.42), target, 1.).unwrap();
    assert_eq!(strong.2, 1.);
    for _ in 0..6 {
        let bridged = tracker.track(p(105., 0.25), target, 1.).unwrap();
        assert_eq!(bridged.0, 105.);
        assert!((bridged.1 - 189.).abs() < 0.01);
        assert_eq!(bridged.2, 0.9);
        assert_eq!(tracker.previous, Some(strong));
    }
    assert!(tracker.track(p(105., 0.25), target, 1.).is_none());
    assert_eq!(tracker.frames, 1);
    tracker.track(p(100., 1.), target, 1.);
    for weak in [p(200., 0.25), p(100., 0.1), p(110., 0.25)] {
        assert_eq!(tracker.track(weak, target, 1.).unwrap().0, 100.);
    }
    assert!(tracker.track(None, target, 1.).is_none());
    assert_eq!(tracker.frames, 2);
}

#[cfg(test)]
fn test_profile() -> Profile {
    Profile {
        id: [0; 16],
        recordings: 1,
        frames: 500,
        pitch: [100., 150., 220.],
        rms: 0.1,
        high_fraction: Some(0.2),
        spectrum: Some([1. / 9.; 9]),
        speech: None,
        vowels: None,
        harmonic_db: None,
        upper_formants: None,
        noise: vec![],
        vertices: vec![cdat_profile::Vertex {
            formants: [500., 1500., 2500.],
            confidence: 1.,
            harmonics: [0.125; 8],
        }],
    }
}

#[test]
fn calibration_preserves_relative_pitch_without_replaying_the_reference() {
    let reference: Vec<_> = (0..48023)
        .map(|n| 0.1 * (std::f64::consts::TAU * n as f64 / 400.).sin())
        .collect();
    assert!(Engine::calibrated(test_profile(), 1., &[0.; 30000]).is_err());
    assert!(Engine::calibrated(test_profile(), 0., &reference).is_err());
    let mut engine = Engine::calibrated(test_profile(), 1., &reference).unwrap();
    assert!(engine.baseline.frames >= 350);
    assert!(engine.baseline.previous.is_none());
    assert_eq!((engine.voiced, engine.shaped, engine.limited), (0, 0, 0));
    for _ in 0..40 {
        assert_eq!(engine.process(&[0.; HOP]), [0.; HOP]);
    }
    // First phrase begins 20% above this speaker's normal register.
    for n in 0..30 {
        engine.process(&std::array::from_fn(|i| {
            0.1 * (std::f32::consts::TAU * (n * HOP + i) as f32 * 144. / RATE as f32).sin()
        }));
    }
    let (source, mapped, _) = engine.baseline.previous.unwrap();
    assert!((source - 144.).abs() < 1.);
    assert!((mapped - 180.).abs() < 2., "{mapped}");
}

#[test]
fn loud_input_reserves_headroom_and_emergency_releases_it() {
    let mut engine = Engine::new(test_profile(), 1., true).unwrap();
    for _ in 0..4 {
        engine.process(&[1.; HOP]);
    }
    assert!((engine.headroom - 0.22).abs() < 1e-6);
    for _ in 0..4 {
        engine.process_with_budget(&[1.; HOP], Budget::FadeToDry);
    }
    assert_eq!(engine.headroom, 0.);
    engine.process(&[1.; HOP]);
    engine.discontinuity();
    assert_eq!(engine.headroom, 0.);
}

#[test]
fn near_unison_stays_aligned_without_preventing_later_motion() {
    let mut b = Baseline::default();
    let p = Period {
        hz: 170.,
        confidence: 1.,
        start: 0,
    };
    let same = b.track(Some(p), [165., 170.1, 175.], 1.).unwrap();
    assert_eq!(same.0, same.1);
    for _ in 0..40 {
        b.track(Some(p), [185., 200., 225.], 1.);
    }
    assert!((b.previous.unwrap().1 - 200.).abs() < 0.01);
}

#[test]
fn fixed_pitch_envelope_is_independent_of_recording_level() {
    let src = [0.125; 8];
    let target = [0.25, 0.25, 0.25, 0.05, 0.05, 0.05, 0.05, 0.05];
    let gains = |x| {
        let mut out = [1.; 513];
        envelope_gains(&mut out, 150., 150., x, target, 1.);
        out
    };
    let a = gains(src);
    assert_eq!(a, gains(src.map(|x| x * 0.125)));
    assert!(a[50..].iter().all(|x| *x == 1.));
}

#[test]
fn separate_registers_map_asymmetric_intervals_and_keep_unseen_motion() {
    let mut b = Baseline::default();
    let target = [150., 180., 225.];
    for _ in 0..200 {
        for f in [120., 150., 150., 150., 180.] {
            b.map(f, target, 1.);
        }
    }
    for (x, y) in [(120., 150.), (150., 180.), (180., 225.)] {
        assert!((b.map(x, target, 1.) - y).abs() < 0.1);
    }
    let mut b = Baseline::default();
    for _ in 0..400 {
        b.map(120., target, 1.);
        b.map(150., target, 1.);
        b.map(150., target, 1.);
    }
    assert!((b.map(165., target, 1.) - 198.).abs() < 0.1);
}
