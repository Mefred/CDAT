//! The CPAL callbacks own Capture and Playback. Only Worker runs acoustic DSP.
use cdat_core::*;
use cdat_runtime::{Budget, Engine};
use cpal::{FromSample, Sample};
use rtrb::{Consumer, Producer, RingBuffer};
use std::{
    sync::{
        atomic::{AtomicUsize, Ordering::Relaxed},
        Arc,
    },
    time::{Duration, Instant},
};

const CAPACITY: usize = 8 * HOP;
const DEADLINE: Duration = Duration::from_micros(2500);
#[derive(Default)]
pub struct Stats {
    pub drops: AtomicUsize,
    pub discarded: AtomicUsize,
    pub starved: AtomicUsize,
    pub errors: AtomicUsize,
    pub hops: AtomicUsize,
    pub late: AtomicUsize,
    pub held: AtomicUsize,
    pub faded: AtomicUsize,
    pub bridged: AtomicUsize,
    pub voiced: AtomicUsize,
    pub shaped: AtomicUsize,
    pub limited: AtomicUsize,
    pub peak_us: AtomicUsize,
    pub captured: AtomicUsize,
    pub played: AtomicUsize,
}
pub struct Capture {
    tx: Producer<f32>,
    stats: Arc<Stats>,
    rate: usize,
    phase: usize,
    last: f32,
}
pub struct Playback {
    rx: Consumer<f32>,
    stats: Arc<Stats>,
    ratio: f32,
    pub prefill: usize,
    seen_drops: usize,
    active: bool,
    phase: f32,
    left: f32,
    right: f32,
    level: f32,
    last: f32,
    drift: f32,
}
pub struct Worker {
    engine: Engine,
    rx: Consumer<f32>,
    tx: Producer<f32>,
    stats: Arc<Stats>,
    seen_drops: usize,
    hold: u8,
    emergency: u8,
}
pub fn connect(
    engine: Engine,
    input: usize,
    output: usize,
) -> (Capture, Worker, Playback, Arc<Stats>) {
    let stats = Arc::new(Stats::default());
    let (tx, rx) = RingBuffer::new(CAPACITY);
    let (send, receive) = RingBuffer::new(CAPACITY);
    (
        Capture {
            tx,
            rate: input,
            phase: 0,
            last: 0.,
            stats: stats.clone(),
        },
        Worker {
            engine,
            rx,
            tx: send,
            stats: stats.clone(),
            seen_drops: 0,
            hold: 0,
            emergency: 0,
        },
        Playback {
            rx: receive,
            ratio: RATE as f32 / output as f32,
            prefill: crate::DEFAULT_PREFILL_HOPS * HOP,
            seen_drops: 0,
            active: false,
            phase: 0.,
            left: 0.,
            right: 0.,
            last: 0.,
            level: 0.,
            drift: 0.,
            stats: stats.clone(),
        },
        stats,
    )
}
impl Capture {
    pub fn write<T: Sample>(&mut self, data: &[T], channels: usize)
    where
        f32: FromSample<T>,
    {
        let mut dropped = 0;
        for frame in data.chunks_exact(channels) {
            let x = frame.iter().map(|v| v.to_sample::<f32>()).sum::<f32>() / channels as f32;
            let x = if x.is_finite() { x.clamp(-1., 1.) } else { 0. };
            // At 44.1 kHz each input interval contains one or two internal samples.
            if self.rate == RATE {
                dropped += usize::from(self.tx.push(x).is_err());
            } else {
                for _ in 0..2 {
                    if self.phase >= RATE {
                        break;
                    }
                    let value = self.last + (x - self.last) * (self.phase as f32 / RATE as f32);
                    dropped += usize::from(self.tx.push(value).is_err());
                    self.phase += self.rate;
                }
                self.phase -= RATE;
                self.last = x;
            }
        }
        self.stats.drops.fetch_add(dropped, Relaxed);
        self.stats
            .captured
            .fetch_add(data.len() / channels, Relaxed);
    }
}
impl Playback {
    pub fn read<T: Sample + FromSample<f32>>(&mut self, data: &mut [T], channels: usize) {
        let frames = data.len() / channels;
        if discard_on_overflow(&mut self.rx, &self.stats, &mut self.seen_drops) {
            self.active = false;
            self.drift = 0.;
        }
        let available = self.rx.slots();
        let demand = (frames as f32 * self.ratio).ceil() as usize;
        // Retain one hop of slack even when the host callback is bigger than a hop.
        let target = (demand + HOP).clamp(self.prefill, CAPACITY);
        if !self.active && available >= target {
            self.active = true;
            self.phase = 0.;
            self.level = 0.;
            self.left = self.rx.pop().unwrap_or_default();
            self.right = self.rx.pop().unwrap_or_default();
        }
        // A small, low-pass filtered correction compensates independent device clocks.
        let error = if self.active {
            (available as f32 - target as f32) / HOP as f32
        } else {
            0.
        };
        let correction = error.signum() * (error.abs() - 0.6).max(0.) * 0.001;
        self.drift +=
            (correction.clamp(-0.002, 0.002) - self.drift) * (frames as f32 / 12000.).min(1.);
        let step = self.ratio * (1. + self.drift);
        let mut missing = 0;
        for frame in data.chunks_exact_mut(channels) {
            if self.active {
                self.level = (self.level + 1. / 64.).min(1.);
                self.last = (self.left + (self.right - self.left) * self.phase) * self.level;
                self.phase += step;
                // Max step is 48000/44100 * 1.002.
                for _ in 0..2 {
                    if self.phase < 1. {
                        break;
                    }
                    self.phase -= 1.;
                    self.left = self.right;
                    if let Ok(v) = self.rx.pop() {
                        self.right = v
                    } else {
                        self.active = false;
                        missing += 1;
                        break;
                    }
                }
            } else {
                self.last *= 0.90;
                if self.last.abs() < 1e-7 {
                    self.last = 0.;
                }
            }
            frame.fill(T::from_sample(self.last.clamp(-1., 1.)));
        }
        self.stats.starved.fetch_add(missing, Relaxed);
        self.stats.played.fetch_add(frames, Relaxed);
    }
}
// Snapshot and consume only the old prefix. Concurrent writes remain queued.
fn discard_on_overflow(queue: &mut Consumer<f32>, stats: &Stats, seen: &mut usize) -> bool {
    let dropped = stats.drops.load(Relaxed);
    if dropped == *seen {
        return false;
    }
    *seen = dropped;
    let count = queue.slots();
    if let Ok(chunk) = queue.read_chunk(count) {
        chunk.commit_all();
        stats.discarded.fetch_add(count, Relaxed);
    }
    true
}
impl Worker {
    fn budget(&mut self) -> Budget {
        if self.emergency > 0 {
            self.emergency -= 1;
            self.engine.emergency_budget()
        } else if self.hold > 0 {
            self.hold -= 1;
            Budget::HoldFilter
        } else {
            Budget::Full
        }
    }
    fn account(&mut self, elapsed: Duration, budget: Budget) {
        if elapsed > DEADLINE {
            self.stats.late.fetch_add(1, Relaxed);
            if budget != Budget::Full {
                self.emergency = 4;
            }
        }
        if elapsed >= Duration::from_micros(2000) {
            self.hold = 8;
        }
        self.stats
            .peak_us
            .fetch_max(elapsed.as_micros() as usize, Relaxed);
    }
    pub fn tick(&mut self) -> bool {
        if discard_on_overflow(&mut self.rx, &self.stats, &mut self.seen_drops) {
            self.engine.discontinuity();
            return false;
        }
        if self.rx.slots() < HOP || self.tx.slots() < HOP {
            return false;
        }
        let mut x = [0.; HOP];
        let _ = self.rx.pop_entire_slice(&mut x);
        let budget = self.budget();
        let t = Instant::now();
        let y = self.engine.process_with_budget(&x, budget);
        let _ = self.tx.push_entire_slice(&y);
        self.account(t.elapsed(), budget);
        self.stats.hops.fetch_add(1, Relaxed);
        self.stats
            .held
            .fetch_add(usize::from(budget == Budget::HoldFilter), Relaxed);
        self.stats
            .bridged
            .fetch_add(usize::from(budget == Budget::HoldTrack), Relaxed);
        self.stats
            .faded
            .fetch_add(usize::from(budget == Budget::FadeToDry), Relaxed);
        self.stats
            .voiced
            .store(self.engine.voiced as usize, Relaxed);
        self.stats
            .shaped
            .store(self.engine.shaped as usize, Relaxed);
        self.stats
            .limited
            .store(self.engine.limited as usize, Relaxed);
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn callback_path_has_fixed_delay_and_no_allocations() {
        use crate::allocation_counter::allocations;
        for hops in 2..=6 {
            let (mut capture, mut worker, mut playback, stats) =
                connect(Engine::default(), RATE, RATE);
            playback.prefill = hops * HOP;
            let before = allocations();
            for block in 0..20 {
                let mut input = [0i16; HOP];
                if block == 0 {
                    input[19] = 16384;
                }
                capture.write(&input, 1);
                assert!(worker.tick());
                let mut output = [0f32; HOP * 2];
                playback.read(&mut output, 2);
                for (i, pair) in output.as_chunks::<2>().0.iter().enumerate() {
                    let expected = if block * HOP + i == DELAY + (hops - 1) * HOP + 19 {
                        0.5
                    } else {
                        0.
                    };
                    assert!((pair[0] - expected).abs() < 2e-6);
                    assert_eq!(pair[0], pair[1]);
                }
            }
            assert_eq!(stats.starved.load(Relaxed), 0);
            assert_eq!(before, allocations());
        }
    }

    #[test]
    fn deadline_recovery() {
        let (_, mut w, _, stats) = connect(Engine::default(), RATE, RATE);
        w.account(Duration::from_micros(2100), Budget::Full);
        assert_eq!(w.budget(), Budget::HoldFilter);
        w.account(Duration::from_micros(2900), Budget::HoldFilter);
        for _ in 0..4 {
            assert_eq!(w.budget(), Budget::FadeToDry);
        }
        for _ in 0..8 {
            assert_eq!(w.budget(), Budget::HoldFilter);
        }
        assert_eq!(w.budget(), Budget::Full);
        assert_eq!(stats.late.load(Relaxed), 1);
    }
    #[test]
    fn priming_and_recovery() {
        for hops in [3, crate::DEFAULT_PREFILL_HOPS] {
            check_recovery(hops);
        }
    }
    fn check_recovery(hops: usize) {
        let (mut c, mut worker, mut p, stats) = connect(Engine::default(), RATE, RATE);
        p.prefill = hops * HOP;
        let mut y = [1f32; HOP];
        p.read(&mut y, 1);
        assert_eq!(y, [0.; HOP]);
        for _ in 0..18 {
            c.write(&[16384i16; 2 * HOP], 2);
            assert!(worker.tick());
            p.read(&mut y, 1);
        }
        assert!((y[0] - 0.5).abs() < 1e-6);
        // Drain the queued hops, then allow three callbacks to decay to zero.
        for _ in 0..hops + 3 {
            p.read(&mut y, 1);
        }
        assert_eq!(stats.starved.load(Relaxed), 1);
        assert_eq!(y, [0.; HOP]);
        for _ in 0..6 {
            c.write(&[0.5f32; HOP], 1);
            assert!(worker.tick());
            p.read(&mut y, 1);
        }
        assert!((y[119] - 0.5).abs() < 1e-6);
        c.write(&[1f32; CAPACITY + 1], 1);
        assert_eq!(stats.drops.load(Relaxed), 1);
        assert!(!worker.tick());
        p.read(&mut y, 1);
        assert!(stats.discarded.load(Relaxed) >= CAPACITY);
        assert!(!p.active);
        for _ in 0..16 {
            c.write(&[-0.25f32; HOP], 1);
            assert!(worker.tick());
            p.read(&mut y, 1);
        }
        assert!((y[119] + 0.25).abs() < 1e-5);
    }
    #[test]
    fn rate_conversion_and_stereo() {
        let (mut c, mut w, mut p, s) = connect(Engine::default(), 44100, 44100);
        let mut count = 0;
        for n in 0..200 {
            let len = [64, 128, 256, 133][n % 4];
            c.write(&[8192i16; 512][..len * 2], 2);
            while w.tick() {}
            let mut y = [0i16; 512];
            p.read(&mut y[..len * 2], 2);
            if n > 20 {
                for pair in y[..len * 2].as_chunks::<2>().0 {
                    assert_eq!(pair[0], pair[1]);
                    assert!((pair[0] - 8192).abs() <= 1);
                }
            }
            count += len;
        }
        assert_eq!(s.drops.load(Relaxed), 0);
        assert_eq!(s.starved.load(Relaxed), 0);
        assert_eq!(
            s.hops.load(Relaxed) * HOP + w.rx.slots(),
            (count * RATE).div_ceil(44100)
        );
    }
    #[test]
    fn independent_clocks() {
        for hops in [3, crate::DEFAULT_PREFILL_HOPS] {
            for fast in [false, true] {
                let (_, mut w, mut p, s) = connect(Engine::default(), RATE, RATE);
                p.prefill = hops * HOP;
                // 30 seconds of virtual time, one sample of drift every 20 hops (417 ppm).
                for i in 0..12000 {
                    w.tx.push_entire_slice(&[0.25; HOP]).unwrap();
                    let size = if i % 20 != 0 {
                        HOP
                    } else if fast {
                        HOP + 1
                    } else {
                        HOP - 1
                    };
                    p.read(&mut [0f32; HOP + 1][..size], 1);
                }
                assert_eq!(s.starved.load(Relaxed), 0);
                assert!(p.rx.slots() < p.prefill + 2 * HOP);
                assert_eq!(p.drift < 0., fast);
            }
        }
    }
}
