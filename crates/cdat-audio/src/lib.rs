#![cfg(feature = "live")]
#[cfg(test)]
#[path = "../../../tests/allocation_counter.rs"]
mod allocation_counter;
mod bridge;
use bridge::{Capture, Playback, Stats};
use cdat_core::*;
use cdat_runtime::Engine;
use cpal::{
    traits::{DeviceTrait, HostTrait, StreamTrait},
    BufferSize, Device, FromSample, SampleFormat, SampleRate, SizedSample, Stream, StreamConfig,
};
use std::{
    sync::{
        atomic::{AtomicBool, Ordering::Relaxed},
        Arc,
    },
    time::{Duration, Instant},
};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

struct Endpoint {
    config: StreamConfig,
    format: SampleFormat,
}
impl Endpoint {
    fn describe(&self) -> String {
        format!(
            "{} Hz {:?} {}ch {:?}",
            self.config.sample_rate.0, self.format, self.config.channels, self.config.buffer_size
        )
    }
}
pub fn devices() -> Result<()> {
    let mut found = false;
    for d in cpal::default_host().devices()? {
        let desc = |input| {
            config(&d, input)
                .map(|v| v.describe())
                .unwrap_or_else(|_| "unavailable".into())
        };
        println!("{}  input={} output={}", d.name()?, desc(true), desc(false));
        found = true;
    }
    if !found {
        eprintln!("No audio devices enumerated. Check audio drivers and permissions.")
    }
    Ok(())
}
fn config(d: &Device, input: bool) -> Result<Endpoint> {
    let ranges: Vec<_> = if input {
        d.supported_input_configs()?.collect()
    } else {
        d.supported_output_configs()?.collect()
    };
    for rate in [RATE as u32, 44100] {
        for format in [
            SampleFormat::F32,
            SampleFormat::I16,
            SampleFormat::I32,
            SampleFormat::U16,
        ] {
            let range = ranges
                .iter()
                .filter(|c| {
                    c.sample_format() == format
                        && c.min_sample_rate().0 <= rate
                        && c.max_sample_rate().0 >= rate
                        && c.channels() > 0
                })
                .min_by_key(|c| c.channels());
            if let Some(range) = range {
                let mut cfg = (*range).with_sample_rate(SampleRate(rate)).config();
                if let cpal::SupportedBufferSize::Range { min, max } = range.buffer_size() {
                    cfg.buffer_size = BufferSize::Fixed((HOP as u32).clamp(*min, *max));
                }
                return Ok(Endpoint {
                    config: cfg,
                    format,
                });
            }
        }
    }
    Err("requires 48 or 44.1 kHz float32, int16, int32 or uint16 audio".into())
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
    device.ok_or("audio device unavailable, check cdat devices".into())
}
fn errors(stats: Arc<Stats>) -> impl FnMut(cpal::StreamError) {
    move |_| {
        stats.errors.fetch_add(1, Relaxed);
    }
}
fn input_stream<T: SizedSample>(
    d: &Device,
    cfg: &StreamConfig,
    mut capture: Capture,
    stats: Arc<Stats>,
) -> Result<Stream>
where
    f32: FromSample<T>,
{
    let channels = cfg.channels as usize;
    Ok(d.build_input_stream(
        cfg,
        move |data: &[T], _| capture.write(data, channels),
        errors(stats),
        None,
    )?)
}
fn output_stream<T: SizedSample + FromSample<f32>>(
    d: &Device,
    cfg: &StreamConfig,
    mut playback: Playback,
    stats: Arc<Stats>,
) -> Result<Stream> {
    let channels = cfg.channels as usize;
    Ok(d.build_output_stream(
        cfg,
        move |data: &mut [T], _| playback.read(data, channels),
        errors(stats),
        None,
    )?)
}
macro_rules! open_stream {
    ($open:ident,$device:expr,$endpoint:ident,$bridge:ident,$stats:ident) => {
        match $endpoint.format {
            SampleFormat::F32 => $open::<f32>($device, &$endpoint.config, $bridge, $stats.clone()),
            SampleFormat::I16 => $open::<i16>($device, &$endpoint.config, $bridge, $stats.clone()),
            SampleFormat::I32 => $open::<i32>($device, &$endpoint.config, $bridge, $stats.clone()),
            SampleFormat::U16 => $open::<u16>($device, &$endpoint.config, $bridge, $stats.clone()),
            _ => Err("unsupported sample format".into()),
        }
    };
}
pub const DEFAULT_PREFILL_HOPS: usize = 5;
pub fn live(engine: Engine, input: Option<&str>, output: Option<&str>) -> Result<()> {
    live_for(engine, input, output, None, DEFAULT_PREFILL_HOPS)
}
pub fn live_for(
    engine: Engine,
    input: Option<&str>,
    output: Option<&str>,
    duration: Option<Duration>,
    prefill_hops: usize,
) -> Result<()> {
    if !(2..=6).contains(&prefill_hops) {
        return Err("--prefill-hops must be between 2 and 6".into());
    }
    let mic = select(input, true)?;
    let speaker = select(output, false)?;
    let ic = config(&mic, true)?;
    let oc = config(&speaker, false)?;
    let (source, mut worker, mut sink, stats) = bridge::connect(
        engine,
        ic.config.sample_rate.0 as usize,
        oc.config.sample_rate.0 as usize,
    );
    sink.prefill = prefill_hops * HOP;
    let capture = open_stream!(input_stream, &mic, ic, source, stats)?;
    let playback = open_stream!(output_stream, &speaker, oc, sink, stats)?;
    eprintln!(
        "Input {}  {}\nOutput {}  {}\nPress Ctrl-C to stop.",
        mic.name()?,
        ic.describe(),
        speaker.name()?,
        oc.describe()
    );
    let stop = AtomicBool::new(false);
    std::thread::scope(|scope| -> Result<()> {
        capture.play()?;
        playback.play()?;
        let handle = scope.spawn(|| {
            while !stop.load(Relaxed) {
                if !worker.tick() {
                    std::thread::sleep(Duration::from_micros(100));
                }
            }
        });
        let start = Instant::now();
        let mut last = start;
        let mut counts = [0; 3];
        let result = loop {
            std::thread::sleep(Duration::from_millis(25));
            if stats.errors.load(Relaxed) > 0 || handle.is_finished() {
                break Err("audio stream or worker stopped".into());
            }
            let done = duration.is_some_and(|limit| start.elapsed() >= limit);
            if last.elapsed().as_secs() >= 2 || done {
                let current = [
                    stats.captured.load(Relaxed),
                    stats.played.load(Relaxed),
                    stats.hops.load(Relaxed),
                ];
                eprintln!(
                    "frames in={} out={} hops={} voiced={} shaped={} drops={} discarded={} underruns={} late={} held={} faded={} limited={} max_us={} bridged={}",
                    current[0], current[1], current[2],
                    stats.voiced.load(Relaxed),
                    stats.shaped.load(Relaxed),
                    stats.drops.load(Relaxed),
                    stats.discarded.load(Relaxed),
                    stats.starved.load(Relaxed),
                    stats.late.load(Relaxed),
                    stats.held.load(Relaxed),
                    stats.faded.load(Relaxed),
                    stats.limited.load(Relaxed),
                    stats.peak_us.load(Relaxed),
                    stats.bridged.load(Relaxed)
                );
                if last.elapsed().as_secs() >= 2 && current.iter().zip(counts).any(|(x, y)| *x == y)
                {
                    break Err("audio stopped advancing, check selected devices".into());
                }
                if done {
                    break Ok(());
                }
                counts = current;
                last = Instant::now();
            }
        };
        stop.store(true, Relaxed);
        result
    })
}
