mod input;
use cdat_compiler::Compiler;
use cdat_core::RATE;
use cdat_profile::{Profile, LIMIT};
use std::{fs, io::Read, path::Path};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn load(path: &str) -> Result<Profile> {
    let mut bytes = Vec::new();
    fs::File::open(path)?
        .take(LIMIT as u64 + 1)
        .read_to_end(&mut bytes)?;
    Ok(Profile::decode(&bytes)?)
}
fn report(p: &Profile) {
    println!("CDVP 1.{}  {:02x?}", p.minor(), p.id);
    println!("{} recordings, {} oral frames", p.recordings, p.frames);
    println!("pitch p10/50/90 {:?} Hz, RMS {:.4}", p.pitch, p.rms);
    if let Some(a) = &p.speech {
        println!(
            "{} active speech envelopes with cross-band covariance",
            a.count
        );
    }
    if let Some(v) = &p.vowels {
        println!(
            "{} vowel envelopes, mean {:.1?} dB, deviation {:.1?} dB",
            v.count, v.mean, v.deviation
        );
    }
    if let Some(db) = p.harmonic_db {
        println!("median H2/H3/H4 relative to H1 {db:.2?} dB");
    }
    if let Some([f2, f3]) = p.upper_formants {
        println!("median F2/F3 {f2:.1}/{f3:.1} Hz");
    }
    if let Some(power) = p.spectrum {
        println!("voiced band powers {power:.5?}");
    }
    if let Some(x) = p.high_fraction {
        println!("voiced high-pass power fraction {x:.4}");
    }
    if p.noise.is_empty() {
        println!("missing: fricative, nasal, whisper, transient, irregular");
    } else {
        println!("missing: nasal, whisper, transient, irregular");
        for r in &p.noise {
            println!(
                "fricative centroid {:.0} Hz, {} observations",
                r.centroid() * 1500.,
                r.observations
            );
        }
    }
    println!(
        "oral voiced: {} vertices, harmonic replacement available",
        p.vertices.len()
    );
    for v in &p.vertices {
        println!("  {:?} Hz  confidence {:.3}", v.formants, v.confidence)
    }
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let arg = |i: usize| args.get(i).map(String::as_str).ok_or("missing argument");
    let flag = |key: &str| arg(args.iter().position(|v| v == key).ok_or("missing option")? + 1);
    let calibrate = args.iter().any(|a| a == "--source-reference");
    if calibrate
        && (args.iter().any(|a| a == "--no-pitch" || a == "--bypass")
            || !matches!(arg(0)?, "convert" | "live" | "benchmark"))
    {
        return Err("--source-reference requires pitch-enabled convert, live or benchmark".into());
    }
    let make_engine = || -> Result<cdat_runtime::Engine> {
        let strength = if args.iter().any(|a| a == "--strength") {
            flag("--strength")?.parse()?
        } else {
            1.
        };
        let profile = load(flag("--profile")?)?;
        if calibrate {
            let reference = input::read(Path::new(flag("--source-reference")?))?;
            return Ok(cdat_runtime::Engine::calibrated(
                profile, strength, &reference,
            )?);
        }
        Ok(cdat_runtime::Engine::new(
            profile,
            strength,
            !args.iter().any(|a| a == "--no-pitch"),
        )?)
    };
    match arg(0)? {
        #[cfg(feature = "live")]
        "devices" => cdat_audio::devices()?,
        #[cfg(feature = "live")]
        "live" => {
            let option = |key: &str| {
                if args.iter().any(|v| v == key) {
                    flag(key).map(Some)
                } else {
                    Ok(None)
                }
            };
            let engine = if args.iter().any(|v| v == "--bypass") {
                cdat_runtime::Engine::default()
            } else {
                make_engine()?
            };
            let seconds = option("--seconds")?.map(str::parse::<u32>).transpose()?;
            if seconds == Some(0) {
                return Err("--seconds must be positive".into());
            }
            cdat_audio::live_for(
                engine,
                option("--input-device")?,
                option("--output-device")?,
                seconds.map(|v| std::time::Duration::from_secs(v.into())),
                option("--prefill-hops")?.map(str::parse).transpose()?.unwrap_or(cdat_audio::DEFAULT_PREFILL_HOPS),
            )?
        }
        #[cfg(not(feature = "live"))]
        "devices" | "live" => return Err("rebuild with --features live".into()),
        "compare" => {
            let read=|key| input::read(Path::new(flag(key)?));
            cdat_bench::eval::compare(&read("--source")?,&read("--target")?,&read("--output")?);
        }
        "evaluate" => {
            let metrics = cdat_bench::eval::run_synthetic();
            cdat_bench::eval::print_report(&metrics);
            cdat_bench::eval::run_acid_report();
        }
        "convert" | "benchmark" | "test-identity" => {
            let cmd = arg(0)?;
            let x = input::read(Path::new(if cmd == "convert" {
                arg(1)?
            } else {
                flag("--input")?
            }))?;
            let mut engine = if cmd == "test-identity" || args.iter().any(|x| x == "--bypass") {
                cdat_runtime::Engine::default()
            } else {
                make_engine()?
            };
            let y = cdat_bench::process(&mut engine, &x, cmd == "benchmark");
            eprintln!(
                "voiced hops {}, noise frames {}, limited samples {}, peak reduction {:.3}",
                engine.voiced, engine.shaped, engine.limited, engine.max_reduction
            );
            if cmd == "test-identity" {
                let error = x
                    .iter()
                    .zip(y)
                    .map(|(a, b)| (*a as f32 - b).abs())
                    .fold(0., f32::max);
                println!("maximum absolute error {error}");
                if error > 2e-6 {
                    return Err("identity tolerance exceeded".into());
                }
            } else if cmd == "convert" {
                let mut w = hound::WavWriter::create(
                    flag("--output")?,
                    hound::WavSpec {
                        channels: 1,
                        sample_rate: RATE as u32,
                        bits_per_sample: 32,
                        sample_format: hound::SampleFormat::Float,
                    },
                )?;
                for s in y {
                    w.write_sample(s)?
                }
                w.finalize()?;
            }
        }

        "validate" => {
            let p = load(arg(1)?)?;
            println!("valid CDVP 1.{}", p.minor())
        }
        "inspect" => report(&load(arg(1)?)?),
        "compile" => {
            let input = Path::new(arg(1)?);
            if !input.is_dir() && !input::supported(input) {
                return Err("expected a WAV or M4A file".into());
            }
            let mut files = if input.is_dir() {
                fs::read_dir(input)?
                    .map(|entry| entry.map(|e| e.path()))
                    .collect::<std::io::Result<Vec<_>>>()?
            } else {
                vec![input.to_owned()]
            };
            files.sort();
            let mut c = Compiler::default();
            for file in files {
                if input::supported(&file) {
                    match input::read(&file) {
                        Ok(x) => {
                            eprintln!("{}: {} accepted oral frames", file.display(), c.add(&x)?)
                        }
                        Err(e) if !input.is_dir() => return Err(e),
                        Err(e) => eprintln!("rejected {}: {e}", file.display()),
                    }
                }
            }
            let p = c.finish()?;
            report(&p);
            fs::write(flag("--output")?, p.encode()?)?;
        }
        _ => return Err(
            "expected compile, inspect, validate, convert, benchmark, compare, evaluate or test-identity"
                .into(),
        ),
    }
    Ok(())
}
