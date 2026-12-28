use cdat_core::{HOP, RATE, TAPS};
use std::f32::consts::TAU;
type Kernel = [f32; TAPS];
pub struct Filter {
    coeff: Kernel,
    history: Kernel,
}
impl Default for Filter {
    fn default() -> Self {
        let mut coeff = [0.; TAPS];
        coeff[0] = 1.;
        Self {
            coeff,
            history: [0.; TAPS],
        }
    }
}
fn response(formants: [f32; 3]) -> Kernel {
    let mut r = [0.; TAPS];
    for f in formants {
        let (s, c) = (TAU * f / RATE as f32).sin_cos();
        let (mut x, mut y) = (1., 0.);
        for v in &mut r {
            *v += x;
            (x, y) = (0.975 * (x * c - y * s), 0.975 * (x * s + y * c));
        }
    }
    let norm = r.iter().map(|x| x * x).sum::<f32>().sqrt();
    r.map(|x| x / norm)
}
fn project(d: &mut Kernel) {
    // Limit total gain while allowing enough freedom for formant movement.
    let limit = 1.35;
    if d.iter().map(|x| x.abs()).sum::<f32>() <= limit {
        return;
    }
    let (mut lo, mut hi) = (0., d.iter().copied().map(f32::abs).fold(0., f32::max));
    for _ in 0..20 {
        let mid = (lo + hi) * 0.5;
        if d.iter().map(|x| (x.abs() - mid).max(0.)).sum::<f32>() > limit - 0.00001 {
            lo = mid
        } else {
            hi = mid
        }
    }
    for x in d {
        *x = x.signum() * (x.abs() - hi).max(0.)
    }
}
impl Filter {
    fn fit(&self, source: [f32; 3], target: [f32; 3]) -> Kernel {
        // Near-identity: avoid injecting gain from response-model mismatch.
        let rel = source
            .iter()
            .zip(target)
            .map(|(a, b)| ((a - b) / b).abs())
            .fold(0.0f32, f32::max);
        if rel < 0.02 {
            let mut id = [0.; TAPS];
            id[0] = 1.;
            return id;
        }
        let s = response(source);
        let t = response(target);
        let cost = |d: &Kernel, grad: &mut Kernel| {
            let mut loss = 0.;
            for k in 0..TAPS {
                let weight = 0.01 + 0.0001 * (k * k) as f32;
                loss += weight * d[k] * d[k] + 0.1 * (d[k] - self.coeff[k]).powi(2);
                grad[k] = weight * d[k] + 0.1 * (d[k] - self.coeff[k]);
            }
            // Accumulate the truncated convolution by tap. Each contiguous
            // suffix can be vectorized without reassociating its dot products.
            let mut errors = t.map(|x| -x);
            for (j, &tap) in d.iter().enumerate() {
                for (e, &r) in errors[j..].iter_mut().zip(&s) {
                    *e += r * tap;
                }
            }
            for (i, error) in errors.into_iter().enumerate() {
                loss += error * error;
                for (g, &r) in grad.iter_mut().zip(s[..=i].iter().rev()) {
                    *g += r * error;
                }
            }
            loss
        };
        let mut d = self.coeff;
        let mut g = [0.; TAPS];
        let mut loss = cost(&d, &mut g);
        let mut step = 0.04;
        for _ in 0..5 {
            let mut trial = std::array::from_fn(|i| d[i] - step * g[i]);
            if !trial.iter().all(|v| v.is_finite()) {
                break;
            }
            project(&mut trial);
            let mut next = [0.; TAPS];
            let value = cost(&trial, &mut next);
            if value.is_finite() && value <= loss {
                d = trial;
                loss = value;
                g = next
            } else {
                step *= 0.5
            }
        }
        d
    }
    pub fn apply(
        &mut self,
        source: [f32; 3],
        target: [f32; 3],
        samples: &mut [f32; HOP],
        refit: bool,
    ) {
        let next = if refit {
            self.fit(source, target)
        } else {
            self.coeff
        };
        for (i, x) in samples.iter_mut().enumerate() {
            let t = (i + 1) as f32 / HOP as f32;
            self.history.copy_within(..TAPS - 1, 1);
            self.history[0] = *x;
            *x = self
                .history
                .iter()
                .zip(self.coeff.iter().zip(next.iter()))
                .map(|(s, (a, b))| s * (a + t * (b - a)))
                .sum();
        }
        self.coeff = next;
    }
}
#[test]
fn bounded() {
    let mut f = Filter::default();
    for _ in 0..20 {
        f.apply(
            [200., 800., 1700.],
            [900., 2700., 4500.],
            &mut [1.; HOP],
            true,
        );
        assert!(f.coeff.iter().map(|x| x.abs()).sum::<f32>() <= 2.);
    }
    let mut d = [10.; TAPS];
    project(&mut d);
    assert!(d.iter().sum::<f32>() <= 2.);
}
