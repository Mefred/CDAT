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
