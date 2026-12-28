# Reproduction

Run `cargo test --release --locked -p cdat-cli --test flow -- --nocapture`. The test generates 48,037 samples at 48 kHz for each of two synthetic vowels (source 125 Hz, target 160 Hz), compiles twice and verifies byte equality, identity, repeatability, finite bounds, duration and dominance of the 480 Hz replacement component over 375 Hz. Peak identity error was 8.94e-8. No recordings are committed.

[Observed summaries](../benchmarks/synthetic.csv) came from a shared three-vCPU AMD EPYC 9V74 Linux environment using Rust 1.101.0 release builds. The first run preceded the live backend and history simplification. The second used all features. Each measures Engine processing only, including startup and seven flush hops, with nearest-rank percentiles and a 2500 µs deadline. These short runs cannot establish an optimization or sustained real-time reliability.

For authorized speech run `cdat benchmark --profile target.cdvp --input source.wav`. For physical latency use wired loopback with timestamped impulses and synchronized input/output capture. Include driver and device queues and report the distribution independently of processing time. The 25–40 ms goal and sub-50 ms ceiling remain unverified.

## Virtual microphone to playback

On little-endian Linux with GCC, Python 3, ALSA development headers and pkg-config, run from the repository root

```sh
cargo build --locked --release -p cdat-cli --features live
python3 tests/live/check.py
```

The harness builds a test-only ALSA PCM plugin in a temporary directory. The child process uses a private ALSA configuration, independent timerfd clocks and mono 30-frame periods. It reads two seconds of generated source at 125 Hz F0 followed by broadband noise and records playback for three seconds. The standard CLI compiles the 160 Hz vowel and high-pass noise target before either live run. Each run must also report more than 50 frames of turbulence shaping. Tests check finite output, frame progress and the 480 Hz to 375 Hz magnitude ratio in five 200 ms windows from 1 to 2 seconds. Passing requires a ratio above two and mean target magnitude above 0.001. Scheduling counters are observations and do not gate shared CI.

[One earlier pair of vowel-only runs](../benchmarks/virtual-live.csv) measured first non-silent playback at output indices 1231 (25.65 ms at 48 kHz) and 1193 (27.05 ms at 44.1 kHz). These indices include startup silence and depend on the relative stream start times. They cannot establish physical microphone-to-headphone latency. Both runs had late hops and playback starvation. In separate stress runs an extra queued hop added roughly 2.5 ms and failed to eliminate gaps. One worker stall reached 77.9 ms.

The deterministic callback regression feeds a complete capture hop, runs one worker step and requests a matching playback hop. For the bypass engine at 48 kHz the expected impulse index is input index + 840 + 120 × (prefill hops − 1). It checks every supported prefill setting with stereo playback and counts heap allocations in application code on the test thread. The drift regression separately simulates 30 seconds with the output clock faster or slower by approximately 417 ppm.

## Lag, harmonic and FIR loop comparison

Compare the release binary at fca3072 with the loop optimization commit that introduced [these timings](../benchmarks/analysis-fir.csv). Run `python3 -B benchmarks/compare.py /path/to/before /path/to/optimized` from the repository root. The workload is a ten-second 125 Hz synthetic vowel with a 160 Hz target, 4,007 hops per run, full offline budgets. The old build runs first. On the shared Linux host, the median of three median hop times fell from 164.769 to 67.371 µs. Converted WAV bytes matched on this toolchain. Scheduling outliers remain visible in both builds.

Pitch correlation now iterates adjacent lag candidates together, and the eight harmonic oscillators share a windowed sample. FIR fitting accumulates each tap into a contiguous suffix of the error vector. The original reduction order within each output is preserved. These measurements isolate loop changes and do not cover later algorithm revisions.

## Mixed voiced and noise regression

The [first CDVP 1.1 virtual runs](../benchmarks/mixed-live.csv) exercised both branches on each device. The 48 kHz run dropped 30 capture samples and cleared 1,080 queued samples. Each run had one playback starvation event. These runs overlapped other work on the shared machine.

The offline CLI regression separately checks that oral-only conversion reproduces the synthetic noise to within 2e-6, and that a high-pass target increases normalized first-difference energy by more than 0.01 while retaining a waveform cosine similarity above 0.95. These are signal processing checks. Consonant intelligibility and speaker similarity need human speech evaluation.

## Private speech comparisons

Keep recordings, profiles, binaries, reports and renders outside the checkout. Freeze a baseline executable and use identical 48 kHz mono source WAVs for each version. Retain source, baseline, intermediate, full, 65%, 35% and pitch-disabled renders. Store raw outputs separately from PCM16 listening copies. Match integrated loudness across the set and reduce the common level if any sample peak would exceed −1 dBFS. Compare corresponding words at the same position, then rate transcription, naturalness and similarity separately. A reference excerpt drawn from the compilation corpus is an in-sample comparison.

Measure Praat autocorrelation pitch at 10 ms intervals over 60–500 Hz. Compare voicing decisions on aligned frames and report the fraction within one semitone of source among jointly voiced frames. This also counts intentional overlap. For voiced frames, sum Hann-windowed 40 ms powers in bands with edges 50, 150, 300, 600, 1200, 2400, 4800 and 9600 Hz. Normalize by total spectral power across voiced frames, convert to dB and compute RMS band error against the reference. For low-register residue use 80 ms Hann windows and compare summed bin powers at 62.5–100 Hz to 150–287.5 Hz in dB. These metrics depend on the utterance, pitch tracker, microphone and room. They cannot measure speaker identity.

Record CLI wall time divided by source duration separately from engine hop timings. For Linux memory measurements sample VmHWM after exec to avoid including the analysis parent's memory. Repeat virtual tests with recorded input and the compiled profile in a private temporary directory. Confirm zero drop, discard, starvation and late counters over the measured interval. Longer stress runs and wired loopback remain necessary.

### Resonance and listening checks

Use a second formant tracker independent of CDAT. For example, use Praat Burg analysis with a 5.5 kHz ceiling at 10 ms steps. Sample F2 and F3 on independently voiced frames. For each source and reference pair compare corresponding 10th, 25th, 50th, 75th and 90th percentiles via absolute 12 log₂ frequency ratios. Average over the two formants and quantiles, then over reference excerpts. Examine both medians and spreads. Keep settings fixed across builds. Background, vowels, mismatched words and tracker errors affect all these statistics.

For a listening comparison, randomize the assignment of the two builds for each matched phrase. Play a separate target excerpt and both level-matched versions without displaying filenames. Collect independent choices for identity, naturalness and clarity with a no-preference option for each. Reveal the assignment after all trials. Repeated excerpts from one person are correlated. Do not treat preference counts as a percentage of speaker identity.

## Acoustic comparisons

Run `cdat evaluate` for generated vowels. The pitch-only, formants-only and combined oracle rows substitute the known parameters in the generator with a shared excitation seed. These are reference bounds for the fixture. They do not measure human speech reconstruction. Log spectral distance pools squared errors over all complete nonoverlapping 20 ms frames. Harmonic correlation compares harmonics at the respective pitches in each frame, then averages correlations. These results are not interchangeable with the earlier single midpoint measurement.

Run `cdat compare --source source.wav --target reference.wav --output converted.wav` to **read** three local recordings and print acoustic distances. The descriptor uses offline frames with confidence at least 0.6, partitioned by F2/F1 at 2.5 and 4. For each group it estimates confidence-weighted means and covariance of F0, F1–F3, centroid, low/high tilt, power fraction above 3 kHz and H1 relative to H2–H4 in dB. Covariance is the weighted population estimate. Each pair uses 75% pooled covariance plus 25% diagonal prior variance with scales [30,120,250,350,500,6,0.1,6,9,9]. A Cholesky solve gives squared Mahalanobis distance per dimension. Average using the lesser group mass, skipping groups with mass below five, then take the square root. No shared support yields an unavailable result. The separate pooled distance uses all supported voiced frames without stratification for comparison of parallel material.

These distances are descriptive, content and microphone dependent. Different pairs may share different contexts. Larger output-to-source distance can reflect distortion. No score establishes identity, intelligibility or naturalness. Inspect the output and use blinded listening in addition to objective measurements. Benchmark timing includes engine processing and tail flush, excludes file I/O and device buffering, and reports the fixed WOLA delay separately.
