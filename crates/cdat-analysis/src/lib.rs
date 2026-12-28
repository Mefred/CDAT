//! Shared offline (f64) and streaming (f32) analysis.
pub mod acid;

pub const HISTORY: usize = 1920;
#[derive(Debug, Clone, Copy)]
pub struct Estimate<T> {
    pub pitch: T,
    pub confidence: T,
    pub rms: T,
    pub formants: [T; 3],
    pub amplitude: [T; 8],
    pub phase: [T; 8],
    pub start: i64,
}
macro_rules! estimator {
    ($name:ident,$inner:ident,$t:ty) => {
        pub fn $name(input: &[$t; HISTORY], start: i64) -> Option<Estimate<$t>> {
            $inner(input, start, &mut None)
        }
        fn $inner(
            input: &[$t; HISTORY],
            start: i64,
            period: &mut Option<Period<$t>>,
        ) -> Option<Estimate<$t>> {
            let tau = std::f64::consts::TAU as $t;
            let rms = (input[960..].iter().map(|s| s * s).sum::<$t>() / 960.).sqrt();
            if !rms.is_finite() || rms < 0.0001 {
                return None;
            }
            let mut x = [0.0 as $t; 480];
            for (s, chunk) in x.iter_mut().zip(input.chunks_exact(4)) {
                *s = chunk.iter().sum::<$t>() * 0.25;
            }
            let mean = x.iter().sum::<$t>() / 480.;
            for s in &mut x {
                *s -= mean
            }
            // Fixed 23 ms support for each lag. Prefer the earliest near-best peak.
            let mut scores = [0.0 as $t; 202];
            // Adjacent lanes evaluate adjacent lags in reverse order. The
            // summation order within each lag stays chronological.
            let mut dots = [0.; 179];
            let mut energies = [1e-12; 179];
            for (i, &a) in x[201..].iter().enumerate() {
                for (lane, &b) in x[i..i + 179].iter().enumerate() {
                    dots[lane] += a * b;
                    energies[lane] += a * a + b * b;
                }
            }
            for lane in 0..179 {
                scores[201 - lane] = 2. * dots[lane] / energies[lane];
            }
            let best = scores[24..=200].iter().copied().fold(0.0 as $t, <$t>::max);
            if best < 0.55 {
                return None;
            }
            let k = (24..=200).find(|&k| {
                scores[k] >= best * 0.94 && scores[k] >= scores[k - 1] && scores[k] >= scores[k + 1]
            })?;
            let delta = 0.5 * (scores[k + 1] - scores[k - 1])
                / (2. * scores[k] - scores[k - 1] - scores[k + 1]).max(1e-8);
            let pitch = (12000. / (k as $t + delta)).clamp(60., 500.);
            *period = Some(Period {
                hz: pitch,
                confidence: ((scores[k] - 0.55) / 0.45).clamp(0., 1.),
                start,
            });
            // Pre-emphasized, windowed order-14 autocorrelation LPC at 12 kHz.
            for i in (1..480).rev() {
                x[i] = (x[i] - 0.96 * x[i - 1]) * (tau * i as $t / 960.).sin().powi(2);
            }
            x[0] = 0.;
            let mut r = [0.; 15];
            for (i, v) in r.iter_mut().enumerate() {
                *v = x[i..].iter().zip(x.iter()).map(|(a, b)| a * b).sum::<$t>();
            }
            let mut a = [0.; 15];
            a[0] = 1.;
            let mut err = r[0] * 1.0001 + 1e-12;
            for i in 1..15 {
                let k = -(0..i).map(|j| a[j] * r[i - j]).sum::<$t>() / err;
                if !k.is_finite() || k.abs() >= 1. {
                    return None;
                }
                let old = a;
                for j in 1..=i {
                    a[j] += k * old[i - j];
                }
                err *= 1. - k * k;
            }
            let mut power = [0.; 203];
            for (i, p) in power.iter_mut().enumerate() {
                let (s, c) = (tau * i as $t / 480.).sin_cos();
                let (mut re, mut im) = (0., 0.);
                for v in a.iter().rev() {
                    (re, im) = (re * c - im * s + v, re * s + im * c);
                }
                *p = re * re + im * im;
            }
            let mut formants = [0.; 3];
            let mut count = 0;
            for i in 6..=200 {
                let hz = (25 * i) as $t;
                if power[i] < power[i - 1]
                    && power[i] <= power[i + 1]
                    && hz >= [150., 500., 1300.][count]
                    && (count == 0 || hz >= formants[count - 1] + 100.)
                {
                    if hz > [1200., 3500., 5000.][count] {
                        return None;
                    }
                    formants[count] = hz;
                    count += 1;
                    if count == 3 {
                        break;
                    }
                }
            }
            if count < 3 {
                return None;
            }
            let mut amplitude = [0.; 8];
            let mut phase = [0.; 8];
            // All projections use the same window. Advance the eight complex
            // oscillators together so each windowed sample is computed once.
            let mut sin = [0.; 8];
            let mut cos = [0.; 8];
            for h in 0..8 {
                let omega = tau * pitch * (h + 1) as $t / 48000.;
                (sin[h], cos[h]) = omega.sin_cos();
            }
            let mut re = [0.; 8];
            let mut im = [0.; 8];
            let mut u = [1.; 8];
            let mut v = [0.; 8];
            for (i, sample) in input[960..].iter().enumerate() {
                let w = (tau * i as $t / 1920.).sin().powi(2) * sample;
                for h in 0..8 {
                    re[h] += u[h] * w;
                    im[h] -= v[h] * w;
                    (u[h], v[h]) = (u[h] * cos[h] - v[h] * sin[h], u[h] * sin[h] + v[h] * cos[h]);
                }
            }
            for h in 0..8 {
                amplitude[h] = re[h].hypot(im[h]) / 240.;
                phase[h] = im[h].atan2(re[h]);
            }
            let total = amplitude.iter().sum::<$t>();
            if !total.is_finite() || total < 0.1 * rms {
                return None;
            }
            Some(Estimate {
                pitch,
                confidence: ((scores[k] - 0.55) / 0.45).clamp(0., 1.),
                rms,
                formants,
                amplitude,
                phase,
                start,
            })
        }
    };
}
#[derive(Clone, Copy, Debug)]
pub struct Period<T> {
    pub hz: T,
    pub confidence: T,
    pub start: i64,
}
estimator!(stream, analyze_stream, f32);
estimator!(offline, analyze_offline, f64);

/// A reliable period can be present even when LPC yields fewer than three peaks.
pub fn observe(input: &[f32; HISTORY], start: i64) -> (Option<Period<f32>>, Option<Estimate<f32>>) {
    let mut period = None;
    let oral = analyze_stream(input, start, &mut period);
    (period, oral)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn period_is_independent_of_formants() {
        let x = std::array::from_fn(|i| (std::f32::consts::TAU * i as f32 / 320.).sin() * 0.1);
        let (p, _) = observe(&x, 120);
        let p = p.unwrap();
        assert_eq!(p.start, 120);
        assert!((p.hz - 150.).abs() < 0.2 && p.confidence > 0.99);
        assert!(observe(&[0.; HISTORY], 120).0.is_none());
    }
    #[test]
    fn vowel() {
        assert!(stream(&[0.; HISTORY], 0).is_none());
        let x = std::array::from_fn(|i| {
            (1..=38)
                .map(|h| {
                    let f = h as f64 * 125.;
                    let gain = [500., 1500., 2500.]
                        .iter()
                        .map(|p| 1. / (1. + ((f - p) / 90.).powi(2)))
                        .sum::<f64>();
                    gain * (std::f64::consts::TAU * f * i as f64 / 48000.).sin() * 0.1
                })
                .sum::<f64>()
        });
        let e = offline(&x, 0).unwrap();
        assert!((e.pitch - 125.).abs() < 2.);
        for (a, b) in e.formants.into_iter().zip([500., 1500., 2500.]) {
            assert!((a - b).abs() < 250., "{e:?}");
        }
        assert!(stream(&x.map(|v| v as f32), 0).is_some());
    }
}

/// Normalized powers in eight contiguous 1.5 kHz bands and reliability.
/// Input is unnormalized FFT bin power from a 960-sample sqrt-Hann frame.
macro_rules! turbulence {
    ($name:ident,$t:ty) => {
        pub fn $name(power: &[$t; 256]) -> Option<([$t; 8], $t)> {
            let mut bands = [0.; 8];
            let mut diffuse = 0.;
            for (i, group) in power.as_chunks::<32>().0.iter().enumerate() {
                let energy = group.iter().sum::<$t>();
                bands[i] = energy;
                if i >= 2 {
                    let geometric =
                        (group.iter().map(|v| (v + 1e-12).ln()).sum::<$t>() / 32.).exp();
                    diffuse += geometric * 32.;
                }
            }
            let total = bands.iter().sum::<$t>();
            let high = bands[2..].iter().sum::<$t>();
            if !total.is_finite() || total < 0.25 || high < 0.45 * total {
                return None;
            }
            let confidence = ((diffuse / high - 0.18) / 0.32).clamp(0., 1.)
                * ((high / total - 0.45) / 0.25).clamp(0., 1.);
            (confidence > 0.).then(|| (bands.map(|x| x / total), confidence))
        }
    };
}
turbulence!(noise_offline, f64);
turbulence!(noise_stream, f32);
