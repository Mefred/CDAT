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

fn log_mag_spectrum(frame: &[f64], window: &[f64], fft: &dyn rustfft::Fft<f64>) -> Vec<f64> {
    let mut bins: Vec<_> = frame
        .iter()
        .zip(window)
        .map(|(s, w)| rustfft::num_complex::Complex64::new(s * w, 0.))
        .collect();
    fft.process(&mut bins);
    bins[..frame.len() / 2 + 1]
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

fn harmonic_corr(a: &[f64], b: &[f64], f0: f64, measured: f64) -> f64 {
    let ha = harmonic_mags(a, f0);
    let hb = harmonic_mags(b, measured);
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

fn scores(a: &[f64], b: &[f64], reference: f64, measured: f64) -> (f64, f64) {
    let w = hann(WINDOW);
    let fft = rustfft::FftPlanner::new().plan_fft_forward(WINDOW);
    let mut total = 0.;
    let mut corr = 0.;
    let mut n = 0.;
    for (x, y) in a.windows(WINDOW).zip(b.windows(WINDOW)).step_by(WINDOW) {
        let distance = lsd(
            &log_mag_spectrum(x, &w, fft.as_ref()),
            &log_mag_spectrum(y, &w, fft.as_ref()),
        );
        total += distance * distance;
        corr += harmonic_corr(x, y, reference, measured);
        n += 1.;
    }
    ((total / n).sqrt(), corr / n)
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
        profile.vertices.first().map(|v| v.formants)
    );

    {
        let mut engine = Engine::default();
        let y = crate::process(&mut engine, &source, false);
        let y64: Vec<f64> = y.iter().map(|&v| v as f64).collect();
        let f0 = mean_f0(&y64);
        let src_f0 = mean_f0(&source);
        let (spec_lsd_db, harmonic_corr) = scores(&source, &y64, src_f0, f0);
        out.push(Metrics {
            name: "identity_bypass".into(),
            f0_hz: f0,
            f0_err_hz: (f0 - src_f0).abs(),
            spec_lsd_db,
            harmonic_corr,
            rms: rms(&y64),
        });
    }

    {
        let mut engine = Engine::new(profile.clone(), 1.0, true).expect("engine");
        let y = crate::process(&mut engine, &source, false);
        let y64: Vec<f64> = y.iter().map(|&v| v as f64).collect();
        let f0 = mean_f0(&y64);
        let (spec_lsd_db, harmonic_corr) = scores(&target, &y64, 170., f0);
        out.push(Metrics {
            name: "convert_to_target".into(),
            f0_hz: f0,
            f0_err_hz: (f0 - 170.0).abs(),
            spec_lsd_db,
            harmonic_corr,
            rms: rms(&y64),
        });
    }

    {
        let mut engine = Engine::new(profile.clone(), 1.0, false).expect("engine");
        let y = crate::process(&mut engine, &source, false);
        let y64: Vec<f64> = y.iter().map(|&v| v as f64).collect();
        let f0 = mean_f0(&y64);
        let src_f0 = mean_f0(&source);
        let (spec_lsd_db, harmonic_corr) = scores(&target, &y64, 170., f0);
        out.push(Metrics {
            name: "convert_no_pitch".into(),
            f0_hz: f0,
            f0_err_hz: (f0 - src_f0).abs(),
            spec_lsd_db,
            harmonic_corr,
            rms: rms(&y64),
        });
    }

    {
        let mut engine = Engine::new(profile.clone(), 1.0, true).expect("engine");
        let y = crate::process(&mut engine, &target, false);
        let y64: Vec<f64> = y.iter().map(|&v| v as f64).collect();
        let f0 = mean_f0(&y64);
        let target_f0 = mean_f0(&target);
        let (spec_lsd_db, harmonic_corr) = scores(&target, &y64, 170., f0);
        out.push(Metrics {
            name: "self_convert".into(),
            f0_hz: f0,
            f0_err_hz: (f0 - target_f0).abs(),
            spec_lsd_db,
            harmonic_corr,
            rms: rms(&y64),
        });
    }

    {
        let mut engine = Engine::new(profile.clone(), 1.0, false).expect("engine");
        let y = crate::process(&mut engine, &target, false);
        let y64: Vec<f64> = y.iter().map(|&v| v as f64).collect();
        let f0 = mean_f0(&y64);
        let target_f0 = mean_f0(&target);
        let (spec_lsd_db, harmonic_corr) = scores(&target, &y64, 170., f0);
        out.push(Metrics {
            name: "self_convert_no_pitch".into(),
            f0_hz: f0,
            f0_err_hz: (f0 - target_f0).abs(),
            spec_lsd_db,
            harmonic_corr,
            rms: rms(&y64),
        });
    }

    {
        let mut engine = Engine::new(profile, 0.0, true).expect("engine");
        let y = crate::process(&mut engine, &source, false);
        let y64: Vec<f64> = y.iter().map(|&v| v as f64).collect();
        let f0 = mean_f0(&y64);
        let src_f0 = mean_f0(&source);
        let (spec_lsd_db, harmonic_corr) = scores(&source, &y64, src_f0, f0);
        out.push(Metrics {
            name: "strength_zero".into(),
            f0_hz: f0,
            f0_err_hz: (f0 - src_f0).abs(),
            spec_lsd_db,
            harmonic_corr,
            rms: rms(&y64),
        });
    }

    // Exact counterfactuals from the generator, using the same noise sequence.
    for (name, hz, formants) in [
        ("oracle_pitch_only", 170., [700., 1200., 2600.]),
        ("oracle_formants_only", 120., [500., 1500., 2500.]),
        ("oracle_both", 170., [500., 1500., 2500.]),
    ] {
        let y = synth_vowel(hz, formants, n, 0.0005);
        let (spec_lsd_db, harmonic_corr) = scores(&target, &y, 170., hz);
        out.push(Metrics {
            name: name.into(),
            f0_hz: hz,
            f0_err_hz: (hz - 170.).abs(),
            spec_lsd_db,
            harmonic_corr,
            rms: rms(&y),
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

    compare(&source, &target, &y64);
}

pub fn compare(source: &[f64], target: &[f64], output: &[f64]) {
    use cdat_analysis::acid::{distance, measure};
    let [s, t, o] = [source, target, output].map(measure);
    println!(
        "accepted voiced frames source={} target={} output={}",
        s.accepted, t.accepted, o.accepted
    );
    for (name, a, b) in [
        ("source->target", &s, &t),
        ("output->target", &o, &t),
        ("output->source", &o, &s),
    ] {
        if let Some(d) = cdat_analysis::acid::pooled_distance(a, b) {
            println!("pooled distance {name}={d:.4}");
        }
        match distance(a, b) {
            Some(d) => println!("acoustic distance {name}={d:.4}"),
            None => println!(
                "acoustic distance {name}=unavailable (insufficient shared voiced evidence)"
            ),
        }
    }
}
