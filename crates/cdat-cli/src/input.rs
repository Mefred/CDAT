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
    let ratio = rate as f64 / RATE as f64;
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
