# Data flow

Offline, the CLI reads normalized PCM with Hound and converts channel means to 48 kHz using a 48-point Hann-windowed sinc with cutoff min(1,48000/input rate). At boundaries, available weights are renormalized. The compiler scans sorted inputs independently in 10 ms steps. It retains reliable observations, sorts pitch and RMS for quantiles and selects up to 16 exemplars by confidence times nearest squared log-frequency distance. The initial distance is one and selection stops below 0.0004. First maximum wins. Cost for N observations is O(N log N + 16N), storage O(N) plus one decoded file. Analysis uses f64 and vertex payloads are quantized to f32 before selection.

At runtime, the profile reader validates before Engine construction. Engine owns analysis history, WOLA buffers, the previous correspondence and velocity, pitch estimates, oscillator phases, FIR state and diagnostics. The audio and benchmark crates feed the same 120-sample f32 interface. The compiler and original recordings are absent from this path.

The [DSP](dsp.md) supplies a delay-aligned dry waveform and acoustic evidence. The [solver and synthesis](mathematics.md) currently operate on harmonic estimates and a combined residual. Future work splits residual energy into complementary turbulence, transient and remaining masks, and adds chart-specific transport. See [limitations](limitations.md).
