# First implementation

|Subsystem|Evidence and remaining work|
|---|---|
|CDVP|Tested canonical oral subset, corruption and malformed fields with recomputed checksums. Extended payloads and coverage for other charts remain specified.|
|Analysis|Tested synthetic pitch and coarse formants. Epochs, bandwidths, antiresonances, jitter, shimmer and irregularity detection remain specified.|
|Compiler|Tested reproducible synthetic WAV compilation. Per-chart density, calibration and provenance beyond input fingerprint and counts remain open.|
|Streaming|Tested four-way complementary masks, WOLA reconstruction, timestamps and heap allocation counter. No speech corpus or hardware validation.|
|Conversion|Tested synthetic third-harmonic transfer, gain constraint and exact file length. Initial log pitch baseline, oral correspondence and harmonic replacement implemented.|
|Live|Tested clocked virtual ALSA input and output, integer and float conversion, uneven callback sizes, simulated clock drift, overload tiers and recovery. Physical loopback and other operating systems remain unverified.|
|Research|Remaining five charts, pulse templates, scattering, baseline comparisons and perceptual studies remain specified.|

No subsystem is claimed perceptually validated, optimized or production-ready.
