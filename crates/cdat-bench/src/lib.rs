pub mod eval;
use cdat_core::*;
use cdat_runtime::Engine;
use std::time::Instant;

pub fn process(engine: &mut Engine, input: &[f64], benchmark: bool) -> Vec<f32> {
    let delay = engine.delay_samples();
    let mut out = Vec::with_capacity(input.len() + delay + HOP);
    let mut times = Vec::with_capacity(input.len().div_ceil(HOP) + delay / HOP);
    let mut run = |x: &Block| {
        let t = Instant::now();
        let block = engine.process(x);
        if benchmark {
            times.push(t.elapsed().as_nanos());
        }
        out.extend(block);
    };
    for chunk in input.chunks(HOP) {
        let mut x = [0.; HOP];
        for (v, s) in x.iter_mut().zip(chunk) {
            *v = *s as f32
        }
        run(&x);
    }
    for _ in 0..delay / HOP {
        run(&[0.; HOP]);
    }
    if benchmark {
        let mean = times.iter().sum::<u128>() as f64 / times.len() as f64 / 1000.;
        println!(
            "mean {mean:.2} us/hop, processing RTF {:.4}, algorithmic delay {:.2} ms",
            mean * RATE as f64 / (HOP as f64 * 1e6),
            1000. * delay as f64 / RATE as f64
        );
        times.sort_unstable();
        let us = [500, 950, 990, 999, 1000]
            .map(|q| times[(q * times.len()).div_ceil(1000) - 1] as f64 / 1000.);
        println!(
            "{} hops, microseconds [median p95 p99 p99.9 max] {:?}, misses (>2500 us) {}",
            times.len(),
            us,
            times.iter().filter(|&&x| x > 2500000).count()
        );
    }
    out.copy_within(delay..delay + input.len(), 0);
    out.truncate(input.len());
    out
}
