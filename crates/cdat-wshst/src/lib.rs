mod fir;
use cdat_analysis::{Estimate, HISTORY};
use cdat_core::*;
use cdat_profile::Vertex;
use std::f32::consts::{PI, TAU};

#[derive(Default)]
pub struct Synth {
    filter: fir::Filter,
    tilt: Tilt,
    source_phase: [f32; 8],
    target_phase: [f32; 8],
    source_amp: [f32; 8],
    target_amp: [f32; 8],
    weight: f32,
    previous: Option<(Estimate<f32>, Vertex, f32)>,
}
impl Synth {
    /// Shape the pitched branch without exciting a second oscillator bank.
    pub fn color(
        &mut self,
        mut signal: Block,
        observation: Option<(Estimate<f32>, Vertex)>,
        strength: f32,
        refit: bool,
    ) -> Block {
        let desired = observation.map_or(0., |(e, v)| e.confidence * v.confidence * strength);
        let current = observation.map(|(e, v)| (e, v, e.pitch));
        let Some((e, v, pitch)) = current.or(self.previous) else {
            return signal;
        };
        self.previous = Some((e, v, pitch));
        let dry = signal;
        self.filter
            .apply(e.formants, v.formants, &mut signal, refit);
        let end = self.weight + (desired - self.weight).clamp(-0.25, 0.25);
        let mut out = std::array::from_fn(|i| {
            let t = (i + 1) as f32 / HOP as f32;
            let gain = self.weight + t * (end - self.weight);
            dry[i] + gain * (signal[i] - dry[i])
        });
        let balance = low_fraction(v.harmonics) - low_fraction(e.amplitude);
        self.tilt.apply(&mut out, 1.2 * desired * balance);
        self.weight = end;
        if end == 0. && self.tilt.amount == 0. {
            *self = Self::default();
        }
        out
    }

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

/// Two overlapping grains. Offsets are relative to the delayed dry sample.
/// The active pair remains fixed until its crossfade completes.
#[derive(Default)]
pub struct Grains {
    left: f32,
    right: f32,
    duration: f32,
    age: f32,
    warp: f32,
    mix: f32,
}

fn read(buf: &[f32; HISTORY], position: f32) -> f32 {
    let i = position.floor() as usize;
    let t = position - i as f32;
    let [a, b, c, d] = [buf[i - 1], buf[i], buf[i + 1], buf[i + 2]];
    let slope = 0.5 * (c - a);
    let bend = a - 2.5 * b + 2. * c - 0.5 * d;
    let cubic = 0.5 * (d - a) + 1.5 * (b - c);
    b + t * (slope + t * (bend + t * cubic))
}

// A 23 ms pitch estimate can miss the local period during a glide.
// Register neighboring pulse shapes around the current synthesis mark.
fn register(buf: &[f32; HISTORY], center: f32, lag: f32) -> f32 {
    let a = center.round() as usize;
    let b = a + lag.round() as usize;
    let radius = ((lag * 0.05) as usize).min(24);
    if a < 96 || b + 96 + radius >= HISTORY {
        return 0.;
    }
    let score = |start: usize| {
        let mut product = 0.;
        let mut power = 1e-8;
        for i in (0..192).step_by(3) {
            let x = buf[a - 96 + i];
            let y = buf[start - 96 + i];
            product += x * y;
            power += x * x + y * y;
        }
        2. * product / power
    };
    let initial = score(b);
    if initial > 0.985 {
        return 0.;
    }
    let mut best = initial.max(0.60);
    let mut pos = b;
    for j in (b - radius..=b + radius).step_by(2) {
        let v = score(j);
        if v > best {
            best = v;
            pos = j;
        }
    }
    if best < initial + 0.025 || pos == b {
        return 0.;
    }
    let l = score(pos - 1);
    let r = score(pos + 1);
    let delta = (0.5 * (r - l) / (2. * best - r - l).max(1e-6)).clamp(-1., 1.);
    (pos - a) as f32 + delta - lag
}

impl Grains {
    fn advance(&mut self, source: f32, target: f32) {
        self.left = self.right;
        self.duration = RATE as f32 / target;
        let period = RATE as f32 / source;
        // Select the nearest whole source cycle to the next synthesis mark.
        // Offsets stay within half a source period (400 samples at 60 Hz).
        let next = self.left - self.duration;
        self.right = next - period * (next / period).round();
    }

    /// Return a correction to add to the aligned output. An absent track
    /// releases the previous pair without jumping to a new period.
    pub fn correction(&mut self, buf: &[f32; HISTORY], track: Option<(f32, f32, f32)>) -> Block {
        self.warped(buf, track, 0.)
    }

    /// Change the local read rate around each fixed synthesis mark.
    /// The extra displacement stays below 177 samples even at 60 Hz.
    pub fn warped(
        &mut self,
        buf: &[f32; HISTORY],
        track: Option<(f32, f32, f32)>,
        warp: f32,
    ) -> Block {
        let (source, target, weight) = match track {
            Some((a, b, w)) if (60.0..=500.).contains(&a) && (60.0..=500.).contains(&b) => {
                (a, b, w.clamp(0., 1.))
            }
            _ if self.mix > 0. => (0., 0., 0.),
            _ => return [0.; HOP],
        };
        if self.duration == 0. {
            // Start the grain clock on a strong pulse, independent of the
            // hop boundary. One source cycle fits in the existing lookahead.
            let period = RATE as f32 / source;
            let cycle = &buf[WINDOW..WINDOW + period.ceil() as usize];
            let mut peak = 0;
            for (i, x) in cycle.iter().enumerate() {
                if x.abs() > cycle[peak].abs() {
                    peak = i;
                }
            }
            self.age = (period - peak as f32) % period;
            self.advance(source, target);
            // At most eight additional marks for the allowed 60–500 Hz.
            while self.age >= self.duration {
                self.age -= self.duration;
                self.advance(source, target);
            }
        }
        let end = self.mix + (weight - self.mix).clamp(-0.25, 0.25);
        let warp = if warp.is_finite() { warp } else { 0. };
        let step = (warp.clamp(-0.15, 0.22) - self.warp).clamp(-0.002, 0.002);
        let delta = std::array::from_fn(|i| {
            if self.age >= self.duration {
                self.age -= self.duration;
                if source > 0. {
                    self.advance(source, target);
                    let jump = self.right + self.duration - self.left;
                    if jump > 1. && (source / target - 1.).abs() > 0.08 {
                        let center = (WINDOW + i) as f32 + self.left - self.age;
                        let shift = register(buf, center, jump);
                        self.right = (self.right + shift).clamp(-400., 400.);
                    }
                } else {
                    self.left = self.right;
                }
            }
            let x = (WINDOW + i) as f32;
            let rate = self.warp + step * (i + 1) as f32 / HOP as f32;
            let a = read(buf, x + self.left + self.age * rate);
            let b = read(buf, x + self.right + (self.age - self.duration) * rate);
            let blend = 0.5 - 0.5 * (PI * self.age / self.duration).cos();
            self.age += 1.;
            let gain = self.mix + (end - self.mix) * (i + 1) as f32 / HOP as f32;
            gain * (a + blend * (b - a) - buf[WINDOW + i])
        });
        self.warp += step;
        self.mix = end;
        if end == 0. {
            *self = Self {
                warp: self.warp,
                ..Self::default()
            };
        }
        delta
    }
}

#[test]
fn aligned_identity_and_release() {
    let buf = std::array::from_fn(|i| (i as f32 * 0.17).sin());
    let mut grains = Grains::default();
    for hz in [60., 125., 500.] {
        let track = Some((hz, hz, 1.));
        let mut identity = Grains::default();
        for _ in 0..20 {
            assert_eq!(identity.correction(&buf, track), [0.; HOP]);
        }
        for _ in 0..20 {
            let delta = grains.correction(&buf, Some((hz, 192., 1.)));
            assert!(delta.iter().all(|x| x.is_finite()));
        }
    }
    for _ in 0..4 {
        grains.correction(&buf, None);
    }
    assert_eq!(grains.correction(&buf, None), [0.; HOP]);
}

#[test]
fn move_harmonics_in_both_directions() {
    for (source, target) in [(80., 190.), (125., 160.), (240., 160.)] {
        let mut grains = Grains::default();
        let mut buf = [0.; HISTORY];
        let mut output = Vec::new();
        for n in 0..240 {
            buf.copy_within(HOP.., 0);
            for (i, x) in buf[HISTORY - HOP..].iter_mut().enumerate() {
                let t = (n * HOP + i) as f32 / RATE as f32;
                *x = (TAU * source * t).sin() + (TAU * source * 3. * t).sin();
            }
            let delta = grains.correction(&buf, Some((source, target, 1.)));
            if n >= 40 {
                output.extend((0..HOP).map(|i| buf[WINDOW + i] + delta[i]));
            }
        }
        let level = |hz: f32| {
            let (mut re, mut im) = (0., 0.);
            for (i, &x) in output.iter().enumerate() {
                let (s, c) = (TAU * hz * i as f32 / RATE as f32).sin_cos();
                re += x * c;
                im += x * s;
            }
            re.hypot(im) / output.len() as f32
        };
        assert!(level(target) > 0.01);
        assert!(level(target) > 5. * level(source));
    }
}

/// Fraction of measured harmonic power in the first four partials.
fn low_fraction(amplitudes: [f32; 8]) -> f32 {
    let power = amplitudes.map(|a| a * a);
    let total = power.iter().sum::<f32>();
    (power[..4].iter().sum::<f32>() + 0.01 * total) / (1.02 * total + 1e-12)
}

#[derive(Default)]
struct Tilt {
    memory: f32,
    amount: f32,
}

impl Tilt {
    fn apply(&mut self, block: &mut Block, requested: f32) {
        let target = requested.clamp(-0.22, 0.22);
        let end = self.amount + (target - self.amount).clamp(-0.055, 0.055);
        for (i, x) in block.iter_mut().enumerate() {
            // First-order all-pass, approximately quadrature at 760 Hz.
            // Adding it favors lows and subtracting it favors highs.
            let phase = self.memory - 0.905 * *x;
            self.memory = *x + 0.905 * phase;
            let t = (i + 1) as f32 / HOP as f32;
            *x += (self.amount + t * (end - self.amount)) * phase;
        }
        self.amount = end;
    }
}

#[test]
fn tilt_follows_target_balance_and_releases() {
    let dark = [1., 0., 0., 0., 0., 0., 0., 0.];
    let bright = [0., 0., 0., 0., 0., 1., 0., 0.];
    let adjustment = low_fraction(dark) - low_fraction(bright);
    let mut tilt = Tilt::default();
    for amount in [adjustment, -adjustment, 0.] {
        let mut power = [0.; 2];
        for n in 0..24 {
            let tone = |i: usize, h: f32| {
                let t = (n * HOP + i) as f32 / RATE as f32;
                (TAU * 200. * h * t).sin()
            };
            let dry = std::array::from_fn(|i| tone(i, 1.) + tone(i, 6.));
            let mut wet = dry;
            tilt.apply(&mut wet, amount);
            if n >= 16 {
                for (i, x) in wet.iter().enumerate() {
                    power[0] += x * tone(i, 1.);
                    power[1] += x * tone(i, 6.);
                }
                if amount == 0. {
                    assert_eq!(wet, dry);
                }
            }
        }
        if amount != 0. {
            assert!((power[0] - power[1]) * amount > 100.);
        }
    }
}

#[test]
fn pulse_strength_does_not_depend_on_start_phase() {
    // A pulse half a source period away from an arbitrary grain center
    // would fall exactly on a window zero during an octave-up shift.
    for offset in [0, 60, 120, 180, 240, 360, 479] {
        let mut grains = Grains::default();
        let mut pulses = 0;
        for n in 0..24 {
            let buf = std::array::from_fn(|i| {
                let index = (n * HOP + i) % 480;
                f32::from(u8::from(index == offset))
            });
            let delta = grains.correction(&buf, Some((100., 200., 1.)));
            if n >= 4 {
                for (i, change) in delta.iter().enumerate() {
                    let x = buf[WINDOW + i] + change;
                    if (n * HOP + i) % 240 == offset % 240 {
                        assert!((x - 1.).abs() < 1e-5);
                        pulses += 1;
                    } else {
                        assert!(x.abs() < 1e-5);
                    }
                }
            }
        }
        assert_eq!(pulses, 10);
    }
}

#[test]
fn changes_resonance_without_moving_the_pulse_train() {
    let mut grains = Grains::default();
    let mut sums = [[0.; 2]; 3];
    for n in 0..160 {
        let phase = |i: usize| TAU * (n * HOP + i) as f32 / 480.;
        let buf = std::array::from_fn(|i| phase(i).cos() + (10. * phase(i)).cos());
        let change = grains.warped(&buf, Some((100., 100., 1.)), 0.1);
        if n < 80 {
            continue;
        }
        for (i, d) in change.iter().enumerate() {
            let sample = buf[WINDOW + i] + d;
            for (sum, h) in sums.iter_mut().zip([1., 10., 11.]) {
                let (s, c) = (h * phase(i)).sin_cos();
                sum[0] += sample * s;
                sum[1] += sample * c;
            }
        }
    }
    let [fundamental, old, new] = sums.map(|[s, c]| s.hypot(c) / 4800.);
    assert!(fundamental > 0.9 && new > 0.9 && old < 0.1);
}

#[test]
fn register_tracks_local_cycle_and_rejects_silence_and_edges() {
    let x = std::array::from_fn(|i| {
        let t = TAU * i as f32 / 320.;
        0.2 * (t.sin() + 0.8 * (5. * t).sin())
    });
    for estimate in [309., 331.] {
        let lag = estimate + register(&x, 960., estimate);
        assert!((lag - 320.).abs() < 0.25, "{lag}");
    }
    assert_eq!(register(&x, 960., 320.), 0.);
    assert_eq!(register(&[0.; HISTORY], 960., 309.), 0.);
    assert_eq!(register(&x, 1400., 800.), 0.);
}

#[test]
fn extreme_glides_keep_grain_reads_within_history() {
    let mut state = Grains::default();
    let mut x = [0.; HISTORY];
    let mut phase = 0_f32;
    for i in 0..1200 {
        let hz = 280. + 220. * (i as f32 * 0.07).sin();
        let target = 280. - 220. * (i as f32 * 0.31).cos();
        x.copy_within(HOP.., 0);
        for y in &mut x[HISTORY - HOP..] {
            phase += TAU * hz / RATE as f32;
            *y = phase.sin();
        }
        let block = state.warped(&x, Some((hz, target, 1.)), 0.22);
        assert!(block.iter().all(|v| v.is_finite()));
        assert!(state.left.abs() <= 400. && state.right.abs() <= 400.);
    }
}
