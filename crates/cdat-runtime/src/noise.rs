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
    ) -> bool {
        if regions.is_empty() {
            return false;
        }
        let power = std::array::from_fn(|i| bins[i].norm_sqr());
        let Some((source, confidence)) = noise_stream(&power) else {
            self.delta = self.delta.map(|v| v * 0.75);
            return false;
        };
        let (desired, coverage) = correction(source, regions);
        for (d, t) in self.delta.iter_mut().zip(desired) {
            *d += 0.25 * (t - *d);
        }
        let weight = strength * confidence * coverage;
        if weight == 0. {
            return false;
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
            let gain = 1. + weight * masks[k].turbulence * change;
            bins[k] *= gain;
            bins[FFT - k] *= gain;
        }
        true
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
