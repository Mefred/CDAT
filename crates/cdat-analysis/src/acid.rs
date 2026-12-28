use crate::{offline, HISTORY};
use cdat_core::{HOP, RATE, WINDOW};
use std::f64::consts::TAU;

#[derive(Clone, Copy, Debug, Default)]
pub struct Acid {
    pub f0: f64,
    pub f1: f64,
    pub f2: f64,
    pub f3: f64,
    pub rms: f64,
    pub centroid_hz: f64,
    pub tilt_db: f64,
    pub hf_ratio: f64,
    pub h1_h2: f64,
}

fn hann(n: usize) -> Vec<f64> {
    (0..n)
        .map(|i| 0.5 - 0.5 * ((TAU * i as f64) / (n as f64 - 1.)).cos())
        .collect()
}

pub fn measure(samples: &[f64]) -> Acid {
    let mut f0s = Vec::new();
    let mut f1s = Vec::new();
    let mut f2s = Vec::new();
    let mut f3s = Vec::new();
    let mut rmss = Vec::new();
    let mut h1 = 0.0f64;
    let mut h2 = 0.0f64;
    let mut hcount = 0.0f64;
    for (i, chunk) in samples.windows(HISTORY).step_by(4 * HOP).enumerate() {
        if let Some(e) = offline(chunk.try_into().unwrap(), (i * 4 * HOP) as i64 + 960) {
            if e.confidence >= 0.6 {
                f0s.push(e.pitch);
                f1s.push(e.formants[0]);
                f2s.push(e.formants[1]);
                f3s.push(e.formants[2]);
                rmss.push(e.rms);
                h1 += e.amplitude[0];
                h2 += e.amplitude[1];
                hcount += 1.0;
            }
        }
    }
    let med = |v: &mut Vec<f64>| {
        if v.is_empty() {
            return 0.0;
        }
        v.sort_by(f64::total_cmp);
        v[v.len() / 2]
    };
    let n = WINDOW.min(samples.len());
    let start = (samples.len().saturating_sub(n)) / 2;
    let w = hann(n);
    let mut bins = vec![rustfft::num_complex::Complex64::default(); n];
    for (i, b) in bins.iter_mut().enumerate() {
        b.re = samples[start + i] * w[i];
    }
    let mut planner = rustfft::FftPlanner::new();
    let fft = planner.plan_fft_forward(n);
    fft.process(&mut bins);
    let mut num = 0.0;
    let mut den = 0.0;
    let mut low = 0.0;
    let mut high = 0.0;
    let mut hf = 0.0;
    for k in 1..n / 2 {
        let p = bins[k].norm_sqr();
        let f = k as f64 * RATE as f64 / n as f64;
        num += f * p;
        den += p;
        if f < 1500.0 {
            low += p;
        } else {
            high += p;
        }
        if f >= 3000.0 {
            hf += p;
        }
    }
    let centroid = if den > 0.0 { num / den } else { 0.0 };
    let tilt_db = 10.0 * ((low + 1e-12) / (high + 1e-12)).log10();
    let hf_ratio = hf / (den + 1e-12);
    let h1_h2 = if hcount > 0.0 && h2 > 1e-9 {
        20.0 * ((h1 / hcount) / (h2 / hcount) + 1e-9).log10()
    } else {
        0.0
    };
    Acid {
        f0: med(&mut f0s),
        f1: med(&mut f1s),
        f2: med(&mut f2s),
        f3: med(&mut f3s),
        rms: med(&mut rmss),
        centroid_hz: centroid,
        tilt_db,
        hf_ratio,
        h1_h2,
    }
}

/// Normalized distance (ACID-like). Lower means more similar.
pub fn distance(a: Acid, b: Acid) -> f64 {
    let dims = [
        ((a.f0 - b.f0) / 30.0),
        ((a.f1 - b.f1) / 120.0),
        ((a.f2 - b.f2) / 250.0),
        ((a.f3 - b.f3) / 350.0),
        ((a.rms - b.rms) / 0.05),
        ((a.centroid_hz - b.centroid_hz) / 500.0),
        ((a.tilt_db - b.tilt_db) / 6.0),
        ((a.hf_ratio - b.hf_ratio) / 0.1),
        ((a.h1_h2 - b.h1_h2) / 6.0),
    ];
    (dims.iter().map(|d| d * d).sum::<f64>() / dims.len() as f64).sqrt()
}
