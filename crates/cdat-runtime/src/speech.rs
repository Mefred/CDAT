//! Match the joint distribution of the rendered log spectrum. The transform
//! uses small triangular solves, so it needs no iteration in the callback.
use super::Budget;
use cdat_core::*;
use cdat_dsp::{ShortBank, C};
use cdat_profile::SpeechStats;

const RIDGE: f32 = 9.;
struct Moments {
    count: u32,
    peak: f32,
    mean: Envelope,
    cov: Covariance,
    lower: Option<Covariance>,
}
impl Default for Moments {
    fn default() -> Self {
        Self {
            count: 0,
            peak: 0.,
            mean: [0.; DETAIL],
            cov: [0.; MOMENTS],
            lower: None,
        }
    }
}
impl Moments {
    fn learn(&mut self, obs: Envelope) {
        self.count = self.count.saturating_add(1);
        let rate = 1. / self.count.min(1200) as f32;
        let delta: Envelope = std::array::from_fn(|i| obs[i] - self.mean[i]);
        for i in 0..DETAIL {
            self.mean[i] += rate * delta[i];
            for j in 0..=i {
                let c = &mut self.cov[packed(i, j)];
                *c = (1. - rate) * (*c + rate * delta[i] * delta[j]);
            }
        }
        if self.count.is_multiple_of(8) {
            self.lower = factor(&self.cov, RIDGE);
        }
    }
    fn correction(&self, obs: Envelope, mean: Envelope, target: &Covariance) -> Envelope {
        let Some(source) = &self.lower else {
            return [0.; DETAIL];
        };
        let mut z = [0.; DETAIL];
        let mut db = [0.; DETAIL];
        for i in 0..DETAIL {
            let mut residual = obs[i] - self.mean[i];
            let mut mapped = mean[i];
            for (j, &value) in z[..i].iter().enumerate() {
                residual -= source[packed(i, j)] * value;
                mapped += target[packed(i, j)] * value;
            }
            z[i] = (residual / source[packed(i, i)]).clamp(-4., 4.);
            mapped += target[packed(i, i)] * z[i];
            db[i] = (mapped - obs[i]).clamp(-12., 12.);
        }
        db
    }
}

pub(super) struct Transport {
    bank: ShortBank,
    state: Moments,
    target: Covariance,
    mean: Envelope,
}
impl Transport {
    pub(super) fn seed(&mut self, prior: Self) {
        self.state = prior.state;
        self.state.peak = 0.;
    }
    pub fn new(stats: &SpeechStats) -> Result<Self, &'static str> {
        Ok(Self {
            bank: ShortBank::default(),
            state: Moments::default(),
            target: factor(&stats.covariance, RIDGE)
                .ok_or("invalid regularized speech covariance")?,
            mean: stats.mean,
        })
    }
    pub fn reset(&mut self) {
        self.bank.reset();
        self.state = Moments::default();
    }
    pub fn apply(&mut self, block: &Block, strength: f32, budget: Budget) -> Block {
        let state = &mut self.state;
        self.bank.process(block, |bins| {
            if budget == Budget::FadeToDry {
                return;
            }
            let power = std::array::from_fn(|i| bins[i].norm_sqr());
            let Some((energy, obs)) = speech_envelope(&power) else {
                return;
            };
            if budget == Budget::Full {
                state.peak = (state.peak * 0.998).max(energy);
                if energy > state.peak * 0.0001 {
                    state.learn(obs);
                }
            }
            let active = (energy / (state.peak * 0.0001).max(1e-5)).min(1.);
            let support = active * ((state.count as f32 - 80.) / 400.).clamp(0., 1.);
            if support == 0. {
                return;
            }
            let db = state.correction(obs, self.mean, &self.target);
            shape(bins, &power, db, strength * support);
        })
    }
}

fn shape(bins: &mut [C; SHORT_FFT], power: &[f32; 86], db: Envelope, amount: f32) {
    let mut gains = [1.; 86];
    let mut original = 0.;
    let mut shaped = 0.;
    for k in 1usize..86 {
        let j = (k / 4).saturating_sub(1).min(DETAIL - 1);
        let t = if k < 4 { 0. } else { (k % 4) as f32 * 0.25 };
        let x = db[j] + t * (db[(j + 1).min(DETAIL - 1)] - db[j]);
        gains[k] = 10f32.powf(x * amount * (k as f32 / 5.).min(1.) / 20.);
        original += power[k];
        shaped += power[k] * gains[k] * gains[k];
    }
    let norm = (original / shaped.max(1e-12)).sqrt();
    for k in 1usize..86 {
        let gain = (gains[k] * norm).clamp(0.25, 4.);
        gains[k] = gain;
        bins[k] *= gain;
        bins[SHORT_FFT - k] *= gain;
    }
    // Return to unity over the next kHz to avoid a sharp band edge.
    for k in 86..96 {
        let gain = 1. + (gains[85] - 1.) * (96 - k) as f32 / 11.;
        bins[k] *= gain;
        bins[SHORT_FFT - k] *= gain;
    }
}

#[test]
fn matched_covariance_is_neutral_and_off_diagonal_changes_follow_the_input() {
    let mut m = Moments::default();
    for i in 0..512 {
        let mut obs = [-30.; DETAIL];
        obs[0] += if i % 2 == 0 { 3. } else { -3. };
        obs[1] += if i % 4 < 2 { 4. } else { -4. };
        m.learn(obs);
    }
    let mut obs = m.mean;
    obs[0] += 3.;
    let src = m.lower.unwrap();
    let neutral = m.correction(obs, m.mean, &src);
    assert!(neutral.iter().all(|x| x.abs() < 1e-4));
    let mut target = src;
    target[packed(1, 0)] = 3.;
    let change = m.correction(obs, m.mean, &target);
    assert!(change[1] > 2. && change[0].abs() < 1e-5);
    obs[0] -= 6.;
    assert!(m.correction(obs, m.mean, &target)[1] < -2.);
}

#[test]
fn relieves_spectral_errors_without_changing_phase_or_level() {
    let mut bins = [C::new(0.1, 0.2); SHORT_FFT];
    for k in 1..SHORT_FFT / 2 {
        bins[SHORT_FFT - k] = bins[k].conj();
    }
    let power = std::array::from_fn(|i| bins[i].norm_sqr());
    let mut db = [0.; DETAIL];
    db[4] = 6.;
    db[8] = -6.;
    shape(&mut bins, &power, db, 1.);
    assert!(bins[20].norm() > 3. * bins[36].norm());
    let after = bins[1..86].iter().map(|b| b.norm_sqr()).sum::<f32>();
    assert!((after - power[1..].iter().sum::<f32>()).abs() < 1e-5);
    for k in 1..86 {
        assert_eq!(bins[k].im, 2. * bins[k].re);
        assert_eq!(bins[k], bins[SHORT_FFT - k].conj());
    }
}
