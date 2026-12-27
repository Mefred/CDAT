//! Local file decoding is deliberately isolated from the live audio engine.
use super::Result;
use cdat_core::RATE;
use std::{fs::File, path::Path};
use symphonia::core::{
    formats::{probe::Hint, TrackType},
    io::MediaSourceStream,
};

pub fn supported(path: &Path) -> bool {
    path.extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("wav") || ext.eq_ignore_ascii_case("m4a"))
}

pub fn read(path: &Path) -> Result<Vec<f64>> {
    if path
        .extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("m4a"))
    {
        m4a(path)
    } else {
        wav(path)
    }
}

fn m4a(path: &Path) -> Result<Vec<f64>> {
    let stream = MediaSourceStream::new(Box::new(File::open(path)?), Default::default());
    let mut hint = Hint::new();
    hint.with_extension("m4a");
    let mut format = symphonia::default::get_probe().probe(
        &hint,
        stream,
        Default::default(),
        Default::default(),
    )?;
    let track = format
        .default_track(TrackType::Audio)
        .ok_or("M4A has no audio track")?;
    let id = track.id;
    let params = track
        .codec_params
        .as_ref()
        .and_then(|c| c.audio())
        .ok_or("unsupported M4A audio track")?;
    let mut decoder =
        symphonia::default::get_codecs().make_audio_decoder(params, &Default::default())?;
    let mut mono = Vec::new();
    let mut interleaved = Vec::<f64>::new();
    let mut layout = None;
    while let Some(packet) = format.next_packet()? {
        if packet.track_id != id {
            continue;
        }
        let decoded = decoder.decode(&packet)?;
        let rate = decoded.spec().rate();
        let channels = decoded.spec().channels().count();
        if !(8000..=192000).contains(&rate)
            || channels == 0
            || layout.is_some_and(|old| old != (rate, channels))
        {
            return Err("unsupported or changing M4A sample rate or channel count".into());
        }
        layout = Some((rate, channels));
        interleaved.resize(decoded.samples_interleaved(), 0.);
        decoded.copy_to_slice_interleaved(&mut interleaved);
        for frame in interleaved.chunks_exact(channels) {
            let sample = frame.iter().sum::<f64>() / channels as f64;
            if !sample.is_finite() {
                return Err("nonfinite decoded M4A sample".into());
            }
            // Lossy decoding can overshoot full scale.
            mono.push(sample.clamp(-1., 1.));
        }
    }
    let (rate, _) = layout.ok_or("empty M4A audio track")?;
    resample(mono, rate)
}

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
    resample(mono, spec.sample_rate)
}

fn resample(mono: Vec<f64>, rate: u32) -> Result<Vec<f64>> {
    if mono.is_empty() || mono.iter().any(|x| !x.is_finite() || x.abs() > 1.) {
        return Err("empty or invalid audio".into());
    }
    if rate as usize == RATE {
        return Ok(mono);
    }
    let frames = (mono.len() as u64 * RATE as u64 + rate as u64 / 2) / rate as u64;
    if frames == 0 {
        return Err("recording shorter than one output sample".into());
    }
    let step = rate as usize;
    let mut a = step;
    let mut b = RATE;
    while b != 0 {
        (a, b) = (b, a % b);
    }
    let phases = RATE / a;
    let advance = step / a;
    let cutoff = (RATE as f64 / rate as f64).min(1.);
    // A 44.1 kHz source repeats its fractional sample positions every 160
    // output frames. Build the kernels once, in playback order.
    let kernels: Vec<[f64; 48]> = (0..phases.min(frames as usize))
        .map(|i| {
            let fraction = (i as u64 * advance as u64 % phases as u64) as f64 / phases as f64;
            std::array::from_fn(|k| {
                let d = std::f64::consts::PI * (k as f64 - 23. - fraction);
                let u = d * cutoff;
                (1. + (d / 24.).cos()) * if u.abs() < 1e-9 { 1. } else { u.sin() / u }
            })
        })
        .collect();
    let mut output = Vec::with_capacity(frames as usize);
    let mut center = 0usize;
    let mut remainder = 0;
    for weights in kernels.iter().cycle().take(frames as usize) {
        let first = center.saturating_sub(23);
        let end = (center + 25).min(mono.len());
        let offset = 23usize.saturating_sub(center);
        let mut sum = 0.;
        let mut norm = 0.;
        for (&sample, &weight) in mono[first..end].iter().zip(&weights[offset..]) {
            sum += sample * weight;
            norm += weight;
        }
        output.push((sum / norm).clamp(-1., 1.));
        remainder += advance;
        center += remainder / phases;
        remainder %= phases;
    }
    Ok(output)
}

#[test]
fn phase_table_matches_direct_sinc() {
    for rate in [8000, 22050, 44100, 48000, 88200, 96000, 192000] {
        for len in [5, 2401] {
            let input: Vec<f64> = (0..len).map(|i| (i as f64 * 0.31).sin() * 0.8).collect();
            let output = resample(input.clone(), rate).unwrap();
            let ratio = rate as f64 / RATE as f64;
            assert_eq!(output.len(), (len as f64 / ratio).round() as usize);
            for (i, s) in output.into_iter().enumerate() {
                let t = i as f64 * ratio;
                let mut y = 0.;
                let mut total = 0.;
                for (j, x) in input
                    .iter()
                    .enumerate()
                    .take(t as usize + 25)
                    .skip((t as usize).saturating_sub(23))
                {
                    let d = std::f64::consts::PI * (j as f64 - t);
                    let u = d / ratio.max(1.);
                    let w = (1. + (d / 24.).cos()) * if u.abs() < 1e-9 { 1. } else { u.sin() / u };
                    y += x * w;
                    total += w;
                }
                assert!((s - (y / total).clamp(-1., 1.)).abs() < 1e-10);
            }
        }
    }
}
