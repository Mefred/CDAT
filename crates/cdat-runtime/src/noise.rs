use cdat_analysis::noise_stream;
use cdat_core::FFT;
use cdat_dsp::{
    masks::{Mask, BINS},
    C,
};
use cdat_profile::NoiseRegion;

#[derive(Default)]
pub struct Shaper {
    delta: [f32; 8],
    bias: f32,
}

fn correction(source: [f32; 8], regions: &[NoiseRegion]) -> ([f32; 8], f32) {
    let mut target = [0.; 8];
    let mut sum = 0.;
    let mut coverage = 0f32;
    for region in regions {
        // Hellinger affinity of normalized power spectra. Drop unsupported
        // regions smoothly instead of amplifying a weak or missing band.
        let affinity = source
            .iter()
            .zip(region.power)
            .map(|(a, b)| (a * b).sqrt())
            .sum::<f32>();
        let w = ((affinity - 0.75) * 4.).clamp(0., 1.).powi(2)
            * (region.observations as f32 / 20.).min(1.);
        coverage = coverage.max(w);
        sum += w;
        for (t, power) in target.iter_mut().zip(region.power) {
            *t += w * power;
        }
    }
    if sum < 1e-6 {
        return ([0.; 8], 0.);
    }
    let delta = std::array::from_fn(|i| {
        if i == 0 {
            return 0.;
        }
        ((target[i] / sum + 0.01) / (source[i] + 0.01))
            .sqrt()
            .clamp(0.71, 1.41)
            - 1.
    });
    (delta, coverage)
}

impl Shaper {
    pub fn apply(
        &mut self,
        bins: &mut [C; FFT],
        masks: &[Mask; BINS],
        regions: &[NoiseRegion],
        strength: f32,
        start: i64,
    ) -> bool {
        if regions.is_empty() {
            return false;
        }
        let power = std::array::from_fn(|i| bins[i].norm_sqr());
        let Some((source, confidence)) = noise_stream(&power) else {
            self.delta = self.delta.map(|v| v * 0.75);
            return false;
        };
        // Estimate how much noise energy falls above 4.5 kHz within
        // a common 3–7.5 kHz passband. Exclude higher, codec-dependent bins.
        let total = regions.iter().map(|r| r.observations as f32).sum::<f32>();
        let mut power = [0.; 3];
        for r in regions {
            for (sum, x) in power.iter_mut().zip(&r.power[2..5]) {
                *sum += x * (r.observations as f32 / total);
            }
        }
        let fraction = |p: &[f32]| (p[1] + p[2]) / p.iter().sum::<f32>().max(1e-6);
        if strength > 0.
            && total >= 50.
            && confidence > 0.5
            && source[2..5].iter().sum::<f32>() > 0.5
            && power.iter().sum::<f32>() > 0.2
        {
            self.bias += 0.025 * (fraction(&power) - fraction(&source[2..5]) - self.bias);
        }
        let slope = self.bias.signum() * ((self.bias.abs() - 0.18) / 0.17).clamp(0., 1.);
        let (desired, coverage) = correction(source, regions);
        for (d, t) in self.delta.iter_mut().zip(desired) {
            *d += 0.25 * (t - *d);
        }
        let weight = strength * confidence * coverage;
        if strength == 0. || (weight == 0. && slope == 0.) {
            return false;
        }
        let deficit = ((self.bias - 0.26) / 0.14).clamp(0., 1.);
        let mut transfer = 0.;
        if total >= 200. && deficit > 0. && source[2..5].iter().sum::<f32>() > 0.5 {
            let missing =
                ((fraction(&power) - fraction(&source[2..5]) - 0.15) / 0.38).clamp(0., 1.);
            transfer = strength * (confidence * 2.).min(1.) * deficit * missing;
            transport(bins, masks, start, transfer);
        }
        // Interpolate between band centers and taper the upper edge to unity.
        for k in 16..256 {
            let pos = (k - 16) as f32 / 32.;
            let i = pos as usize;
            let next = self.delta.get(i + 1).copied().unwrap_or_default();
            let t = if i == 7 {
                (pos - i as f32) * 2.
            } else {
                pos - i as f32
            };
            let change = self.delta[i] + t * (next - self.delta[i]);
            let f = k as f32 / 32.;
            let taper = ((f - 1.5) * 1.5).clamp(0., 1.) * (6. - f).clamp(0., 1.);
            let mut tilt = ((f - 3.25) * 1.6).clamp(-1., 1.) * slope * taper;
            if (128..160).contains(&k) {
                tilt *= 1. - transfer;
            }
            let mask = masks[k];
            let frication = (mask.turbulence * 1.6)
                .min(1. - mask.transient - mask.harmonic)
                .max(0.);
            let correction = (1. + 0.65 * tilt).powi(2) - 1.;
            let gain = (1.
                + weight * mask.turbulence * change
                + strength * confidence * frication * correction)
                .clamp(0.35, 2.5);
            bins[k] *= gain;
            bins[FFT - k] *= gain;
        }
        true
    }
}

// Translate diffuse energy from 3–4.5 kHz into 6–7.5 kHz.
// A 64-bin shift turns through 7.5 cycles per hop. Alternate the sign
// so translated components add coherently across overlapping frames.
fn transport(bins: &mut [C; FFT], masks: &[Mask; BINS], start: i64, amount: f32) {
    let phase = if start.rem_euclid(16) == 0 { 1. } else { -1. };
    let support = |m: Mask| {
        (3. * m.turbulence)
            .min(1. - m.harmonic - m.transient)
            .max(0.)
    };
    for k in 64..96 {
        let j = k + 64;
        let edge = ((k - 63).min(96 - k) as f32 / 4.).min(1.);
        let (a, b) = (bins[k], bins[j]);
        let w = support(masks[k]).min(support(masks[j]));
        let s = 0.92 * phase * amount * w * edge;
        let c = (1. - s * s).sqrt();
        bins[k] = a * c - b * s;
        bins[j] = a * s + b * c;
        bins[FFT - k] = bins[k].conj();
        bins[FFT - j] = bins[j].conj();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn bounded_and_coverage_gated() {
        let source = [0.125; 8];
        let region = NoiseRegion {
            power: [0.1, 0.05, 0.05, 0.1, 0.1, 0.1, 0.2, 0.3],
            observations: 40,
        };
        let (delta, coverage) = correction(source, &[region]);
        assert!(coverage > 0.5 && delta[7] > 0. && delta[2] < 0.);
        assert!(delta.iter().all(|d| (0.71..=1.41).contains(&(1. + d))));
        assert_eq!(
            correction([0., 0., 0., 0., 0., 0., 0., 1.], &[region]).1,
            0.
        );
    }
}

#[test]
fn long_term_frication_needs_support_and_spares_transients() {
    let target = NoiseRegion {
        observations: 100,
        power: [0., 0., 0.1, 0.45, 0.45, 0., 0., 0.],
    };
    let mut bins = [C::default(); FFT];
    for i in 64..160 {
        bins[i] = C::new(if i < 96 { 0.2 } else { 0.04 }, 0.);
        bins[FFT - i] = bins[i].conj();
    }
    let mut mask = [Mask {
        turbulence: 1.,
        ..Mask::default()
    }; BINS];
    mask[144] = Mask {
        transient: 1.,
        ..Mask::default()
    };
    let mut eq = Shaper::default();
    let mut sparse = Shaper::default();
    let mut out = bins;
    for _ in 0..80 {
        out = bins;
        eq.apply(&mut out, &mask, &[target], 1., 0);
        let mut tmp = bins;
        sparse.apply(
            &mut tmp,
            &mask,
            &[NoiseRegion {
                observations: 5,
                ..target
            }],
            1.,
            0,
        );
    }
    assert_eq!(sparse.bias, 0.);
    assert!(eq.bias > 0.35);
    assert_eq!(out[144], bins[144]);
    assert!(out[145].re > bins[145].re && out[80].re < bins[80].re);
    for i in 64..160 {
        assert_eq!(out[i], out[FFT - i].conj());
        assert!((0.349..=2.501).contains(&(out[i].re / bins[i].re)));
    }
}

#[test]
fn rotation_preserves_pair_energy_and_protects_both_ends() {
    let mut mask = [Mask {
        turbulence: 1.,
        ..Mask::default()
    }; BINS];
    let mut bins = [C::default(); FFT];
    for k in 64..160 {
        bins[k] = C::new(1. / k as f32, (k as f32).sin());
        bins[FFT - k] = bins[k].conj();
    }
    mask[70] = Mask {
        harmonic: 1.,
        ..Mask::default()
    };
    mask[144] = Mask {
        transient: 1.,
        ..Mask::default()
    };
    let mut out = bins;
    transport(&mut out, &mask, 0, 1.);
    for k in 64..96 {
        let power = |x: &[C; FFT]| x[k].norm_sqr() + x[k + 64].norm_sqr();
        assert!((power(&out) - power(&bins)).abs() < 1e-6);
        for j in [k, k + 64] {
            assert_eq!(out[j], out[FFT - j].conj());
            if k == 70 || k == 80 {
                assert_eq!(out[j], bins[j]);
            }
        }
    }
}

#[test]
fn frequency_translation_stays_coherent_across_wola_hops() {
    use cdat_core::{DELAY, HOP};
    use cdat_dsp::Bank;
    let mask = [Mask {
        turbulence: 1.,
        ..Mask::default()
    }; BINS];
    let mut bank = Bank::default();
    let tone =
        |k: usize, t: usize| (std::f32::consts::TAU * (k * t % FFT) as f32 / FFT as f32).sin();
    let mut error = 0.;
    for hop in 0..48 {
        let block = std::array::from_fn(|i| tone(80, hop * HOP + i));
        let output = bank.process(&block, |start, _, bins| transport(bins, &mask, start, 1.));
        if hop >= 16 {
            for (i, x) in output.iter().enumerate() {
                let t = hop * HOP + i - DELAY;
                let expected = (1. - 0.92f32.powi(2)).sqrt() * tone(80, t) + 0.92 * tone(144, t);
                error += (expected - x).powi(2);
            }
        }
    }
    assert!((error / (32 * HOP) as f32).sqrt() < 0.01);
}
