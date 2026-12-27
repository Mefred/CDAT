# First implementation

|Subsystem|Evidence and remaining work|
|---|---|
|CDVP|Tested CDVP 1.0 oral profiles, 1.1 turbulence envelopes, 1.2 voiced balance, 1.3 voiced spectra, 1.4 upper formant medians, corruption and malformed fields with recomputed checksums. Extended payloads and coverage for other charts remain specified.|
|Analysis|Tested synthetic pitch and coarse formants. Epochs, bandwidths, antiresonances, jitter, shimmer and irregularity detection remain specified.|
|Compiler|Tested reproducible synthetic WAV compilation, noise coverage gating and compatibility with oral-only profiles. Per-chart density, calibration and provenance beyond input fingerprint and counts remain open.|
|Streaming|Tested four-way complementary masks, WOLA reconstruction, timestamps and heap allocation counter. Physical loopback remains unverified.|
|Conversion|Tested synthetic third-harmonic transfer, gain constraint and exact file length. Initial log pitch baseline, oral correspondence, harmonic replacement and bounded turbulence shaping implemented. Synthetic spectral tilt and waveform correlation tested.|
|Live|Tested clocked virtual ALSA input and output, integer and float conversion, uneven callback sizes, simulated clock drift, overload tiers and recovery. Physical loopback and other operating systems remain unverified.|
|Research|The nasal, whisper, transient and irregular charts, full fricative dynamics, pulse templates, scattering, baseline comparisons and perceptual studies remain specified.|

The [loop benchmark](benchmarks.md) measures a processing cost reduction for a fixed synthetic workload. Perceptual validation and production readiness remain open.
