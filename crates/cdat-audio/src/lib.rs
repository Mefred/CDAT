#![cfg(feature = "live")]
use cdat_core::*;
use cdat_runtime::Engine;
use cpal::{
    traits::{DeviceTrait, HostTrait, StreamTrait},
    BufferSize, Device, SampleFormat, SampleRate, StreamConfig,
};
use rtrb::RingBuffer;
use std::{
    sync::{
        atomic::{AtomicUsize, Ordering::Relaxed},
        Arc,
    },
    time::{Duration, Instant},
};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
pub fn devices() -> Result<()> {
    for d in cpal::default_host().devices()? {
        println!(
            "{}  input={} output={}",
            d.name()?,
            config(&d, true).is_ok(),
            config(&d, false).is_ok()
        );
    }
    Ok(())
}
fn config(d: &Device, input: bool) -> Result<StreamConfig> {
    let usable = |c: &cpal::SupportedStreamConfigRange| {
        c.sample_format() == SampleFormat::F32
            && c.min_sample_rate().0 <= RATE as u32
            && c.max_sample_rate().0 >= RATE as u32
            && c.channels() > 0
    };
    let range = if input {
        d.supported_input_configs()?.find(usable)
    } else {
        d.supported_output_configs()?.find(usable)
    }
    .ok_or("requires 48 kHz float audio")?;
    let mut cfg = range.with_sample_rate(SampleRate(RATE as u32)).config();
    if let cpal::SupportedBufferSize::Range { min, max } = range.buffer_size() {
        cfg.buffer_size = BufferSize::Fixed((HOP as u32).clamp(*min, *max));
    }
    Ok(cfg)
}
fn select(name: Option<&str>, input: bool) -> Result<Device> {
    let h = cpal::default_host();
    let device = if let Some(n) = name {
        h.devices()?
            .find(|d| d.name().is_ok_and(|v| v == n) && config(d, input).is_ok())
    } else if input {
        h.default_input_device()
    } else {
        h.default_output_device()
    };
    device.ok_or("audio device unavailable".into())
}
#[derive(Default)]
struct Stats {
    drops: AtomicUsize,
    empty: AtomicUsize,
    errors: AtomicUsize,
}
pub fn live(mut engine: Engine, input: Option<&str>, output: Option<&str>) -> Result<()> {
    let mic = select(input, true)?;
    let speaker = select(output, false)?;
    let ic = config(&mic, true)?;
    let oc = config(&speaker, false)?;
    eprintln!("input {ic:?}, output {oc:?}. Press Ctrl-C to stop.");
    let (mut tx, mut rx) = RingBuffer::new(HOP * 4);
    let (mut send, mut receive) = RingBuffer::new(HOP * 4);
    let stats = Arc::new(Stats::default());
    let incoming = stats.clone();
    let outgoing = stats.clone();
    let on_error = || {
        let s = stats.clone();
        move |_: cpal::StreamError| {
            s.errors.fetch_add(1, Relaxed);
        }
    };
    let capture = mic.build_input_stream(
        &ic,
        move |samples: &[f32], _| {
            for frame in samples.chunks_exact(ic.channels as usize) {
                if tx
                    .push(frame.iter().sum::<f32>() / ic.channels as f32)
                    .is_err()
                {
                    incoming.drops.fetch_add(1, Relaxed);
                }
            }
        },
        on_error(),
        None,
    )?;
    let playback = speaker.build_output_stream(
        &oc,
        move |samples: &mut [f32], _| {
            for frame in samples.chunks_exact_mut(oc.channels as usize) {
                frame.fill(receive.pop().unwrap_or_else(|_| {
                    outgoing.empty.fetch_add(1, Relaxed);
                    0.
                }));
            }
        },
        on_error(),
        None,
    )?;
    capture.play()?;
    playback.play()?;
    let mut last = Instant::now();
    let mut misses = 0;
    loop {
        if stats.errors.load(Relaxed) > 0 {
            return Err("audio stream error".into());
        }
        if rx.slots() >= HOP && send.slots() >= HOP {
            let x = std::array::from_fn(|_| rx.pop().unwrap_or_default());
            let t = Instant::now();
            let y = engine.process(&x);
            if t.elapsed() > Duration::from_micros(2500) {
                misses += 1
            }
            for s in y {
                let _ = send.push(s);
            }
        } else {
            std::thread::sleep(Duration::from_micros(100));
        }
        if last.elapsed().as_secs() >= 5 {
            eprintln!(
                "input drops {} output silent frames {} late hops {} limited samples {}",
                stats.drops.load(Relaxed),
                stats.empty.load(Relaxed),
                misses,
                engine.limited
            );
            last = Instant::now();
        }
    }
}
