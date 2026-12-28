//! Offline acoustic comparison. A distance is not a speaker probability.
use crate::{offline, HISTORY};
use cdat_core::{HOP, RATE, WINDOW};
use rustfft::{num_complex::Complex64, FftPlanner};

const N: usize = 10;
type Row = [f64; N];
const SCALE: Row = [30., 120., 250., 350., 500., 6., 0.1, 6., 9., 9.];

#[derive(Clone, Default)]
struct Moments {
    mass: f64,
    mean: Row,
    scatter: [Row; N],
}
impl Moments {
    fn add(&mut self, x: Row, weight: f64) {
        let delta: Row = std::array::from_fn(|i| x[i] - self.mean[i]);
        self.mass += weight;
        for (m, d) in self.mean.iter_mut().zip(delta) {
            *m += d * weight / self.mass;
        }
        for (row, d) in self.scatter.iter_mut().zip(delta) {
            for ((v, y), m) in row.iter_mut().zip(x).zip(self.mean) {
                *v += weight * d * (y - m);
            }
        }
    }
    fn squared(&self, other: &Self) -> f64 {
        // Cholesky solve for the pooled, regularized Mahalanobis distance.
        let mut l = [[0.; N]; N];
        let mut y = [0.; N];
        for i in 0..N {
            for j in 0..=i {
                let pooled =
                    0.5 * (self.scatter[i][j] / self.mass + other.scatter[i][j] / other.mass);
                let value = 0.75 * pooled - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
                l[i][j] = if i == j {
                    (value + 0.25 * SCALE[i].powi(2)).sqrt()
                } else {
                    value / l[j][j]
                };
            }
            let prior = (0..i).map(|j| l[i][j] * y[j]).sum::<f64>();
            y[i] = (self.mean[i] - other.mean[i] - prior) / l[i][i];
        }
        y.iter().map(|x| x * x).sum::<f64>() / N as f64
    }
}

#[derive(Default)]
pub struct Acid {
    groups: [Moments; 3],
    pooled: Moments,
    pub accepted: usize,
}

pub fn measure(samples: &[f64]) -> Acid {
    let mut out = Acid::default();
    let fft = FftPlanner::new().plan_fft_forward(WINDOW);
    let mut bins = [Complex64::default(); WINDOW];
    let mut scratch = vec![Complex64::default(); fft.get_inplace_scratch_len()];
    let window: [f64; WINDOW] = std::array::from_fn(|i| {
        (std::f64::consts::PI * i as f64 / WINDOW as f64)
            .sin()
            .powi(2)
    });
    for (i, chunk) in samples.windows(HISTORY).step_by(4 * HOP).enumerate() {
        let Some(e) = offline(chunk.try_into().unwrap(), (i * 4 * HOP + WINDOW) as i64)
            .filter(|e| e.confidence >= 0.6)
        else {
            continue;
        };
        for ((bin, x), w) in bins.iter_mut().zip(&chunk[WINDOW..]).zip(window) {
            *bin = Complex64::new(x * w, 0.);
        }
        fft.process_with_scratch(&mut bins, &mut scratch);
        let (mut moment, mut total, mut low, mut hf) = (0., 0., 0., 0.);
        for (k, b) in bins.iter().enumerate().take(WINDOW / 2).skip(1) {
            let f = k as f64 * RATE as f64 / WINDOW as f64;
            let p = b.norm_sqr();
            moment += p * f;
            total += p;
            if f < 1500. {
                low += p;
            }
            if f >= 3000. {
                hf += p;
            }
        }
        if total < 1e-12 {
            continue;
        }
        let [f1, f2, f3] = e.formants;
        let [h2, h3, h4] = [1, 2, 3].map(|j| {
            (20. * (e.amplitude[0].max(1e-9) / e.amplitude[j].max(1e-9)).log10()).clamp(-30., 60.)
        });
        let tilt = 10. * ((low + 1e-12) / ((total - low).max(0.) + 1e-12)).log10();
        // Broad articulation strata, invariant to uniform tract scaling.
        let ratio = f2 / f1;
        let group = usize::from(ratio > 2.5) + usize::from(ratio > 4.);
        let row = [
            e.pitch,
            f1,
            f2,
            f3,
            moment / total,
            tilt,
            hf / total,
            h2,
            h3,
            h4,
        ];
        out.groups[group].add(row, e.confidence);
        out.pooled.add(row, e.confidence);
        out.accepted += 1;
    }
    out
}

/// Unconditioned comparison for known parallel material such as generated vowels.
pub fn pooled_distance(a: &Acid, b: &Acid) -> Option<f64> {
    (a.pooled.mass.min(b.pooled.mass) >= 5.).then(|| a.pooled.squared(&b.pooled).sqrt())
}

/// Only compare well-supported common acoustic contexts.
pub fn distance(a: &Acid, b: &Acid) -> Option<f64> {
    let mut sum = 0.;
    let mut mass = 0.;
    for (x, y) in a.groups.iter().zip(&b.groups) {
        let w = x.mass.min(y.mass);
        if w >= 5. {
            sum += w * x.squared(y);
            mass += w;
        }
    }
    (mass > 0.).then(|| (sum / mass).sqrt())
}

#[test]
fn excludes_unsupported_and_regularizes_constant_signals() {
    let empty = measure(&[0.; 1]);
    assert_eq!(distance(&empty, &empty), None);
    let mut a = Acid::default();
    let mut b = Acid::default();
    a.groups[0].add([1.; N], 10.);
    b.groups[1].add([2.; N], 10.);
    assert_eq!(distance(&a, &b), None);
    b.groups[0].add([2.; N], 10.);
    assert_eq!(distance(&a, &a), Some(0.));
    assert_eq!(distance(&a, &b), distance(&b, &a));
    assert!(distance(&a, &b).unwrap() > 0.);
}
