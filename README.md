# CDAT

Constrained Differential Acoustic Transport is an experimental deterministic voice conversion engine written in Rust. CDVP profiles store oral voiced observations and optional fricative envelopes. Live conversion requires no inference service or original recording.

Use only recordings you have permission to process. Treat profiles as sensitive voice data.

```sh
cargo build --release -p cdat-cli
target/release/cdat compile ./recordings --output target.cdvp
target/release/cdat inspect target.cdvp
target/release/cdat validate target.cdvp
cargo test --workspace
```

CDVP 1.7 adds [joint spectral statistics](docs/profile-format.md#cdvp-17-active-speech-statistics) for vowels and consonants. Recompile from clean, varied speech with at least 20 seconds of active material and 1.6 coverage. Pitch-enabled conversion with this profile takes 25 ms of algorithmic delay at positive strength. Older profiles retain 17.5 ms.

The compiler writes CDVP 1.6 with vowel spectral statistics when at least 1,000 vowel-like frames support the estimate and CDVP 1.5 coverage is met. CDVP 1.5 adds register-dependent harmonic balance at 2,000 accepted frames. It writes CDVP 1.4 with upper formant medians after 1,000 accepted oral frames with usable spectral energy. CDVP 1.3 adds the nine-band voiced spectrum at 500 frames. Recompile the original recording to use these features. Older CDVP 1.0–1.6 files still load. For shorter coverage it writes CDVP 1.0 for oral-only recordings and CDVP 1.1 when it detects sustained broadband turbulence. Use clean recordings with voiced speech and several sustained fricatives. A profile still requires at least one reliable voiced observation.

The compiler accepts a local WAV, an M4A (AAC-LC or ALAC), or a flat directory containing both formats. It averages channels and resamples to 48 kHz. M4A decoding runs locally in Rust. No external decoder is needed. It reports rejected files and missing coverage. See the [binary specification](docs/profile-format.md). Synthetic tests exercise numerical properties. Speaker similarity and naturalness remain unverified.

To compile a single M4A, run `target/release/cdat compile recording.m4a --output target.cdvp`. The same input formats work with `convert`, `benchmark` and `test-identity`. AAC encoder delay and padding can appear in the decoded timeline. Prefer lossless recordings for exact timing comparisons.

## Offline conversion

```sh
target/release/cdat convert source.wav --profile target.cdvp --output converted.wav
target/release/cdat test-identity --input source.wav
target/release/cdat benchmark --input source.wav --profile target.cdvp
```

Use `--strength 0.6` to reduce transport, `--no-pitch` to retain estimated source F0 or `--bypass` for delayed identity. Output is mono float WAV at 48 kHz with startup delay trimmed and tail flushed. Use distinct input and output paths.

## Live audio

Build with a current stable Rust toolchain and the platform's audio development libraries (on Debian install pkg-config and libasound2-dev). Start with headphones at low volume to prevent acoustic feedback.

```sh
cargo build --release -p cdat-cli --features live
target/release/cdat devices
target/release/cdat live --bypass --seconds 5
target/release/cdat live --profile target.cdvp
```

Select devices with `--input-device "name"` and `--output-device "name"`. The endpoints can use different rates (48 or 44.1 kHz) and formats (float32, int16, uint16 or int32). Press Ctrl-C to stop or use `--seconds 30` for a timed run.

Use `--strength 0.7` or `--no-pitch` to adjust conversion. If playback breaks up, try `--prefill-hops 6` instead of the default 5. Each extra hop adds about 2.5 ms. See [live diagnostics](docs/realtime.md) for the counters and fallback behavior. The original voice can pass through during overload or uncertain analysis. This is unsuitable for anonymization.

Read the [implementation status](docs/implementation-status.md) before evaluating this research prototype.

## Optional source calibration

With a separate recording of the person speaking into the microphone, CDAT can estimate their usual pitch range and spectral balance before the first word. Try 10–20 seconds of varied speech through the same microphone. Keep the target recording separate.

```sh
target/release/cdat live --profile target.cdvp --source-reference my-voice.wav
target/release/cdat convert input.wav --profile target.cdvp --source-reference my-voice.wav --output converted.wav
```

This also works with `benchmark`. Calibration takes place before playback or timing starts and requires positive strength, pitch conversion and at least 200 reliable pitch observations. CDAT keeps only running statistics for this session and continues adapting. Omit the option for the usual automatic adaptation. A mismatched source reference can pull the pitch or color in the wrong direction.

## Engineering notes

- [Architecture](docs/architecture.md), [DSP](docs/dsp.md) and [mathematics](docs/mathematics.md)
- [Recording protocol](docs/recording.md) and [reference profile encoder](fixtures/reference.py)
- [Real-time scheduling](docs/realtime.md), [benchmarks](docs/benchmarks.md), [limitations](docs/limitations.md) and [research plan](docs/research.md)
