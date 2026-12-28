use cdat_analysis::offline;
use cdat_compiler::Compiler;
use cdat_core::{HOP, RATE, WINDOW};
use cdat_runtime::Engine;
use std::f64::consts::TAU;

pub struct Metrics {
    pub name: String,
    pub f0_hz: f64,
    pub f0_err_hz: f64,
    pub spec_lsd_db: f64,
    pub harmonic_corr: f64,
    pub rms: f64,
}

fn synth_vowel(f0: f64, formants: [f64; 3], n: usize, breath: f64) -> Vec<f64> {
    let mut seed = 0x9e3779b97f4a7c15u64;
    let mut noise = |amp: f64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        ((seed as f64 / u64::MAX as f64) * 2. - 1.) * amp
    };
    (0..n)
        .map(|i| {
            let t = i as f64 / RATE as f64;
            let mut s = 0.0;
            for h in 1..=80 {
                let f = h as f64 * f0;
                if f > RATE as f64 * 0.48 {
                    break;
                }
                let gain = formants
                    .iter()
                    .map(|p| 1.0 / (1.0 + ((f - p) / 90.0).powi(2)))
                    .sum::<f64>();
                let tilt = 1.0 / (h as f64).powf(1.1);
                s += gain * tilt * (TAU * f * t).sin();
            }
            s * 0.08 + noise(breath)
        })
        .collect()
}

fn hann(n: usize) -> Vec<f64> {
    (0..n)
        .map(|i| 0.5 - 0.5 * ((TAU * i as f64) / (n as f64 - 1.)).cos())
        .collect()
}

fn log_mag_spectrum(frame: &[f64], window: &[f64]) -> Vec<f64> {
    let n = frame.len();
    let mut bins = vec![rustfft::num_complex::Complex64::default(); n];
    for (i, b) in bins.iter_mut().enumerate() {
        b.re = frame[i] * window[i];
    }
    let mut planner = rustfft::FftPlanner::new();
    let fft = planner.plan_fft_forward(n);
    fft.process(&mut bins);
    bins[..n / 2 + 1]
        .iter()
        .map(|c| (c.norm_sqr() + 1e-12).ln())
        .collect()
}

fn lsd(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len().min(b.len());
    let mut sum = 0.0;
    for i in 0..n {
        let d = a[i] - b[i];
        sum += d * d;
    }
    (sum / n as f64).sqrt() * (10.0 / std::f64::consts::LN_10)
}

fn mean_f0(samples: &[f64]) -> f64 {
    let mut vals = Vec::new();
    for (i, chunk) in samples
        .windows(cdat_analysis::HISTORY)
        .step_by(4 * HOP)
        .enumerate()
    {
        if let Some(e) = offline(chunk.try_into().unwrap(), (i * 4 * HOP) as i64 + 960) {
            if e.confidence >= 0.6 {
                vals.push(e.pitch);
            }
        }
    }
    if vals.is_empty() {
        return 0.0;
    }
    vals.sort_by(f64::total_cmp);
    vals[vals.len() / 2]
}

fn harmonic_mags(samples: &[f64], f0: f64) -> Vec<f64> {
    let n = WINDOW.min(samples.len());
    let start = (samples.len().saturating_sub(n)) / 2;
    let w = hann(n);
    let mut mags = Vec::new();
    for h in 1..=16 {
        let f = f0 * h as f64;
        if f > RATE as f64 * 0.45 {
            mags.push(0.0);
            continue;
        }
        let mut re = 0.0;
        let mut im = 0.0;
        for i in 0..n {
            let phase = TAU * f * i as f64 / RATE as f64;
            let v = samples[start + i] * w[i];
            re += v * phase.cos();
            im -= v * phase.sin();
        }
        mags.push(re.hypot(im) / n as f64);
    }
    mags
}

fn harmonic_corr(a: &[f64], b: &[f64], f0: f64) -> f64 {
    let ha = harmonic_mags(a, f0);
    let hb = harmonic_mags(b, f0);
    let ma = ha.iter().sum::<f64>() / ha.len() as f64;
    let mb = hb.iter().sum::<f64>() / hb.len() as f64;
    let mut num = 0.0;
    let mut da = 0.0;
    let mut db = 0.0;
    for (&x, &y) in ha.iter().zip(&hb) {
        let x = x - ma;
        let y = y - mb;
        num += x * y;
        da += x * x;
        db += y * y;
    }
    if da <= 1e-12 || db <= 1e-12 {
        return 0.0;
    }
    num / (da.sqrt() * db.sqrt())
}

fn spectral_lsd(a: &[f64], b: &[f64]) -> f64 {
    let n = WINDOW.min(a.len()).min(b.len());
    let w = hann(n);
    let sa = &a[a.len().saturating_sub(n) / 2..][..n];
    let sb = &b[b.len().saturating_sub(n) / 2..][..n];
    let la = log_mag_spectrum(sa, &w);
    let lb = log_mag_spectrum(sb, &w);
    lsd(&la, &lb)
}

fn rms(x: &[f64]) -> f64 {
    (x.iter().map(|v| v * v).sum::<f64>() / x.len().max(1) as f64).sqrt()
}

pub fn run_synthetic() -> Vec<Metrics> {
    let mut out = Vec::new();
    let n = RATE * 2;
    let target = synth_vowel(170.0, [500., 1500., 2500.], n, 0.0005);
    let source = synth_vowel(120.0, [700., 1200., 2600.], n, 0.0005);

    let mut compiler = Compiler::default();
    compiler.add(&target).expect("target compile");
    let profile = compiler.finish().expect("profile");
    eprintln!(
        "profile pitch {:?} formants {:?}",
        profile.pitch,
        profile.vertices.get(0).map(|v| v.formants)
    );

    {
        let mut engine = Engine::default();
        let y = crate::process(&mut engine, &source, false);
        let y64: Vec<f64> = y.iter().map(|&v| v as f64).collect();
        let f0 = mean_f0(&y64);
        let src_f0 = mean_f0(&source);
        out.push(Metrics {
            name: "identity_bypass".into(),
            f0_hz: f0,
            f0_err_hz: (f0 - src_f0).abs(),
            spec_lsd_db: spectral_lsd(&source, &y64),
            harmonic_corr: harmonic_corr(&source, &y64, src_f0.max(1.0)),
            rms: rms(&y64),
        });
    }

    {
        let mut engine = Engine::new(profile.clone(), 1.0, true).expect("engine");
        let y = crate::process(&mut engine, &source, false);
        let y64: Vec<f64> = y.iter().map(|&v| v as f64).collect();
        let f0 = mean_f0(&y64);
        let target_f0 = mean_f0(&target);
        out.push(Metrics {
            name: "convert_to_target".into(),
            f0_hz: f0,
            f0_err_hz: (f0 - 170.0).abs().min((f0 - target_f0).abs()),
            spec_lsd_db: spectral_lsd(&target, &y64),
            harmonic_corr: harmonic_corr(&target, &y64, target_f0.max(1.0)),
            rms: rms(&y64),
        });
    }

    {
        let mut engine = Engine::new(profile.clone(), 1.0, false).expect("engine");
        let y = crate::process(&mut engine, &source, false);
        let y64: Vec<f64> = y.iter().map(|&v| v as f64).collect();
        let f0 = mean_f0(&y64);
        let src_f0 = mean_f0(&source);
        out.push(Metrics {
            name: "convert_no_pitch".into(),
            f0_hz: f0,
            f0_err_hz: (f0 - src_f0).abs(),
            spec_lsd_db: spectral_lsd(&target, &y64),
            harmonic_corr: harmonic_corr(&target, &y64, src_f0.max(1.0)),
            rms: rms(&y64),
        });
    }

    {
        let mut engine = Engine::new(profile.clone(), 1.0, true).expect("engine");
        let y = crate::process(&mut engine, &target, false);
        let y64: Vec<f64> = y.iter().map(|&v| v as f64).collect();
        let f0 = mean_f0(&y64);
        let target_f0 = mean_f0(&target);
        out.push(Metrics {
            name: "self_convert".into(),
            f0_hz: f0,
            f0_err_hz: (f0 - target_f0).abs(),
            spec_lsd_db: spectral_lsd(&target, &y64),
            harmonic_corr: harmonic_corr(&target, &y64, target_f0.max(1.0)),
            rms: rms(&y64),
        });
    }

    {
        let mut engine = Engine::new(profile.clone(), 1.0, false).expect("engine");
        let y = crate::process(&mut engine, &target, false);
        let y64: Vec<f64> = y.iter().map(|&v| v as f64).collect();
        let f0 = mean_f0(&y64);
        let target_f0 = mean_f0(&target);
        out.push(Metrics {
            name: "self_convert_no_pitch".into(),
            f0_hz: f0,
            f0_err_hz: (f0 - target_f0).abs(),
            spec_lsd_db: spectral_lsd(&target, &y64),
            harmonic_corr: harmonic_corr(&target, &y64, target_f0.max(1.0)),
            rms: rms(&y64),
        });
    }

    {
        let mut engine = Engine::new(profile, 0.0, true).expect("engine");
        let y = crate::process(&mut engine, &source, false);
        let y64: Vec<f64> = y.iter().map(|&v| v as f64).collect();
        let f0 = mean_f0(&y64);
        let src_f0 = mean_f0(&source);
        out.push(Metrics {
            name: "strength_zero".into(),
            f0_hz: f0,
            f0_err_hz: (f0 - src_f0).abs(),
            spec_lsd_db: spectral_lsd(&source, &y64),
            harmonic_corr: harmonic_corr(&source, &y64, src_f0.max(1.0)),
            rms: rms(&y64),
        });
    }

    out
}

pub fn print_report(metrics: &[Metrics]) {
    println!("name\tf0_hz\tf0_err_hz\tspec_lsd_db\tharm_corr\trms");
    for m in metrics {
        println!(
            "{}\t{:.2}\t{:.2}\t{:.3}\t{:.4}\t{:.5}",
            m.name, m.f0_hz, m.f0_err_hz, m.spec_lsd_db, m.harmonic_corr, m.rms
        );
    }
}

pub fn run_acid_report() {
    let n = RATE * 2;
    let target = synth_vowel(170.0, [500., 1500., 2500.], n, 0.0005);
    let source = synth_vowel(120.0, [700., 1200., 2600.], n, 0.0005);
    let mut compiler = Compiler::default();
    compiler.add(&target).expect("target compile");
    let profile = compiler.finish().expect("profile");
    let mut engine = Engine::new(profile, 1.0, true).expect("engine");
    let y = crate::process(&mut engine, &source, false);
    let y64: Vec<f64> = y.iter().map(|&v| v as f64).collect();

    let a_src = cdat_analysis::acid::measure(&source);
    let a_tgt = cdat_analysis::acid::measure(&target);
    let a_out = cdat_analysis::acid::measure(&y64);
    let d_out_tgt = cdat_analysis::acid::distance(a_out, a_tgt);
    let d_out_src = cdat_analysis::acid::distance(a_out, a_src);
    let d_src_tgt = cdat_analysis::acid::distance(a_src, a_tgt);
    println!("acid_distance source->target={:.4}", d_src_tgt);
    println!(
        "acid_distance output->target={:.4} (lower=more target-like)",
        d_out_tgt
    );
    println!(
        "acid_distance output->source={:.4} (higher=less source leakage)",
        d_out_src
    );
    println!(
        "acid_leakage_ratio output_src/output_tgt={:.4} (>1 means closer to target)",
        d_out_src / d_out_tgt.max(1e-9)
    );
}
