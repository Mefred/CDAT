# Reproduction

Run `cargo test --release --locked -p cdat-cli --test flow -- --nocapture`. The test generates 48,037 samples at 48 kHz for each of two synthetic vowels (source 125 Hz, target 160 Hz), compiles twice and verifies byte equality, identity, repeatability, finite bounds, duration and dominance of the 480 Hz replacement component over 375 Hz. Peak identity error was 8.94e-8. No recordings are committed.

[Observed summaries](../benchmarks/synthetic.csv) came from a shared three-vCPU AMD EPYC 9V74 Linux environment using Rust 1.101.0 release builds. The first run preceded the live backend and history simplification. The second used all features. Each measures Engine processing only, including startup and seven flush hops, with nearest-rank percentiles and a 2500 µs deadline. These short runs cannot establish an optimization or sustained real-time reliability.

For authorized speech run `cdat benchmark --profile target.cdvp --input source.wav`. For physical latency use wired loopback with timestamped impulses and synchronized input/output capture. Include driver and device queues and report the distribution independently of processing time. The 25–40 ms goal and sub-50 ms ceiling remain unverified.
