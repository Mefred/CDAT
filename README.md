# CDAT

Constrained Differential Acoustic Transport is an experimental deterministic voice conversion engine written in Rust. The first CDVP profile stores oral voiced observations and requires no inference service or original recording at runtime.

Use only recordings you have permission to process. Treat profiles as sensitive voice data.

```sh
cargo build --release -p cdat-cli
target/release/cdat compile ./recordings --output target.cdvp
target/release/cdat inspect target.cdvp
target/release/cdat validate target.cdvp
cargo test --workspace
```

The compiler accepts a WAV or a flat directory of WAV files, averages channels and resamples to 48 kHz. It reports rejected files and missing coverage. See the [binary specification](docs/profile-format.md). Synthetic tests exercise numerical properties. Speaker similarity and naturalness remain unverified.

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
target/release/cdat live --profile target.cdvp
```

Select devices with `--input-device "name"` and `--output-device "name"`. Both must support 48 kHz float streams. Press Ctrl-C to end. Device latency and stability have yet to be measured.

Read the [implementation status](docs/implementation-status.md) before evaluating this research prototype.

## Engineering notes

- [Architecture](docs/architecture.md), [DSP](docs/dsp.md) and [mathematics](docs/mathematics.md)
- [Recording protocol](docs/recording.md) and [reference profile encoder](fixtures/reference.py)
- [Real-time scheduling](docs/realtime.md), [benchmarks](docs/benchmarks.md), [limitations](docs/limitations.md) and [research plan](docs/research.md)
