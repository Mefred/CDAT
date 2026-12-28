# Live conversion

The CLI opens independent input and output endpoints. CPAL callbacks downmix and enqueue microphone samples or dequeue and duplicate converted mono audio. A dedicated worker polls the two fixed 960-sample SPSC queues and sleeps for 100 µs when blocked. Only the worker calls the engine. The monitor prints atomic counters every two seconds and checks for stream errors and stalled frame counters. No console, file or network operations run in the application callbacks. CPAL and driver internals are outside the allocation guarantee.

## Scheduling and clock recovery

Each 120-sample block covers 2.5 ms. The main bank delays the signal by 840 samples. CDVP 1.7 at positive strength with pitch enabled adds three blocks for joint spectral correction. The first aligned sample arrives at index 1,200 after collecting eleven blocks, or index 840 after eight blocks without this stage. Engine::delay_samples() reports the fixed delay for trimming offline output. The 40 ms analysis context includes past samples. FIR processing and clamping add no future lookahead.

CPAL requests 120 frames where a supported range is available, clamped to the device's limits. Device callbacks can differ in length from an engine block. Both endpoints prefer 48 kHz and support 44.1 kHz with streaming linear interpolation. This inexpensive method attenuates high frequencies and offers limited alias rejection. Playback follows the incoming clock via fractional interpolation. Its correction uses queue occupancy relative to the startup target with a 0.6-hop dead band, 0.001 per hop proportional gain, approximately 250 ms smoothing and ±0.2% limits.

Playback starts after five queued hops by default. At matched 120-frame callbacks, four queued hops plus engine delay total 35 ms with joint spectral correction and 27.5 ms otherwise, excluding capture, playback and OS scheduling. Use `--prefill-hops 2` through `--prefill-hops 6` to choose a different minimum at startup. Playback always reserves enough for the requested callback plus a hop, capped by queue capacity. No dynamic queue growth occurs. A large device block, high scheduling jitter or a sustained rate mismatch can defeat this policy. Choose smaller driver buffers if callbacks approach 20 ms. Hardware and driver buffering require separate measurement.

## Overload and monitoring

The engine uses fixed work budgets for offline conversion. In live operation a hop taking 2 ms or more triggers eight hops of FIR reuse. A missed 2.5 ms deadline during reduced processing triggers four hops without fresh analysis. When a reliable pitch track is available with no unresolved pitch jump, the worker advances the grain clock on fresh input using the last reliable pitch pair. This lasts at most four hops from the last reliable period, including previously missed observations. The pitch histogram and spectral statistics stay frozen. Otherwise the worker fades to dry, reducing synthesis weight by at most 0.25 per hop. Both paths preserve WOLA delay. **Conversion can expose the original voice**, including when coverage is poor.

An empty output queue causes exponential decay toward silence, followed by re-priming and a 64-frame fade-in. Input overflow discards queued samples on both sides of the worker and resets overlap, oscillator, filter, correspondence and analysis history. The pitch baseline and counters survive. This avoids replaying a backlog after a long interruption. A severe stall can still cause an audible gap.

|Counter|Meaning|
|---|---|
|in, out|Device frames, in each device's own sample rate|
|hops, voiced|Processed hops and successful voiced observations|
|shaped|Analysis frames with supported turbulence transport, including partial startup and flush frames|
|drops, discarded|Internal samples rejected on capture and queued samples cleared on recovery|
|underruns|Playback starvation events after startup|
|late, held|Late worker hops and FIR reuse hops|
|bridged, faded|Emergency hops carrying the last pitch pair and emergency hops fading toward the microphone signal|
|limited|Converted samples clipped at ±0.98|
|max_us|Maximum observed worker processing time in microseconds|

If voiced stays zero during normal speech, check input selection and recording level. A rising voiced count alone does not establish adequate target coverage. Compare with bypass and inspect the profile. For physical latency, use [wired loopback](benchmarks.md).
