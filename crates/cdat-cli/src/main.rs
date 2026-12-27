use cdat_compiler::Compiler;
use cdat_core::RATE;
use cdat_profile::{Profile, LIMIT};
use std::{fs, io::Read, path::Path};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn wav(path: &Path) -> Result<Vec<f64>> {
    let mut reader = hound::WavReader::open(path)?;
    let spec = reader.spec();
    if spec.channels == 0 || !(8000..=192000).contains(&spec.sample_rate) {
        return Err("unsupported WAV format".into());
    }
    let samples = match spec.sample_format {
        hound::SampleFormat::Float => reader
            .samples::<f32>()
            .map(|s| s.map(f64::from))
            .collect::<std::result::Result<Vec<_>, _>>()?,
        hound::SampleFormat::Int => reader
            .samples::<i32>()
            .map(|s| s.map(|v| v as f64 / 2f64.powi(spec.bits_per_sample as i32 - 1)))
            .collect::<std::result::Result<Vec<_>, _>>()?,
    };
    let mono: Vec<_> = samples
        .chunks_exact(spec.channels as usize)
        .map(|c| c.iter().sum::<f64>() / c.len() as f64)
        .collect();
    if mono.is_empty() || mono.iter().any(|x| !x.is_finite() || x.abs() > 1.) {
        return Err("empty or invalid WAV".into());
    }
    if spec.sample_rate as usize == RATE {
        return Ok(mono);
    }
    let ratio = spec.sample_rate as f64 / RATE as f64;
    let cutoff = (1. / ratio).min(1.);
    Ok((0..(mono.len() as f64 / ratio).round() as usize)
        .map(|i| {
            let t = i as f64 * ratio;
            let mut sum = 0.;
            let mut norm = 0.;
            for (j, sample) in mono
                .iter()
                .enumerate()
                .take(t as usize + 25)
                .skip((t as usize).saturating_sub(23))
            {
                let d = std::f64::consts::PI * (j as f64 - t);
                let u = d * cutoff;
                let w = (1. + (d / 24.).cos()) * if u.abs() < 1e-9 { 1. } else { u.sin() / u };
                sum += sample * w;
                norm += w;
            }
            (sum / norm).clamp(-1., 1.)
        })
        .collect())
}
fn load(path: &str) -> Result<Profile> {
    let mut bytes = Vec::new();
    fs::File::open(path)?
        .take(LIMIT as u64 + 1)
        .read_to_end(&mut bytes)?;
    Ok(Profile::decode(&bytes)?)
}
fn minor(p: &Profile) -> u8 {
    u8::from(!p.noise.is_empty())
}
fn report(p: &Profile) {
    println!("CDVP 1.{}  {:02x?}", minor(p), p.id);
    println!("{} recordings, {} oral frames", p.recordings, p.frames);
    println!("pitch p10/50/90 {:?} Hz, RMS {:.4}", p.pitch, p.rms);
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
    let make_engine = || -> Result<cdat_runtime::Engine> {
        let strength = if args.iter().any(|a| a == "--strength") {
            flag("--strength")?.parse()?
        } else {
            1.
        };
        Ok(cdat_runtime::Engine::new(
            load(flag("--profile")?)?,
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
                option("--prefill-hops")?.unwrap_or("3").parse()?,
            )?
        }
        #[cfg(not(feature = "live"))]
        "devices" | "live" => return Err("rebuild with --features live".into()),
        "convert" | "benchmark" | "test-identity" => {
            let cmd = arg(0)?;
            let x = wav(Path::new(if cmd == "convert" {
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
            println!("valid CDVP 1.{}", minor(&p))
        }
        "inspect" => report(&load(arg(1)?)?),
        "compile" => {
            let input = Path::new(arg(1)?);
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
                if file
                    .extension()
                    .is_some_and(|x| x.eq_ignore_ascii_case("wav"))
                {
                    match wav(&file) {
                        Ok(x) => {
                            eprintln!("{}: {} accepted oral frames", file.display(), c.add(&x)?)
                        }
                        Err(e) => eprintln!("rejected {}: {e}", file.display()),
                    }
                }
            }
            let p = c.finish()?;
            report(&p);
            fs::write(flag("--output")?, p.encode()?)?;
        }
        _ => {
            return Err(
                "expected compile, inspect, validate, convert, benchmark or test-identity".into(),
            )
        }
    }
    Ok(())
}
