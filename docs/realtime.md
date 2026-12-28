# Live conversion

The CLI opens independent input and output endpoints. CPAL callbacks downmix and enqueue microphone samples or dequeue and duplicate converted mono audio. A dedicated worker polls the two fixed 960-sample SPSC queues and sleeps for 100 µs when blocked. Only the worker calls the engine. The monitor prints atomic counters every two seconds and checks for stream errors and stalled frame counters. No console, file or network operations run in the application callbacks. CPAL and driver internals are outside the allocation guarantee.

## Scheduling and clock recovery

Each 120-sample block covers 2.5 ms. An impulse at sample zero appears at output index 840. Collecting eight blocks for the first valid output requires 960 samples (20 ms). The 40 ms analysis context includes past samples. FIR processing and clamping add no future lookahead.

CPAL requests 120 frames where a supported range is available, clamped to the device's limits. Device callbacks can differ in length from an engine block. Both endpoints prefer 48 kHz and support 44.1 kHz with streaming linear interpolation. This inexpensive method attenuates high frequencies and offers limited alias rejection. Playback follows the incoming clock via fractional interpolation. Its correction uses queue occupancy relative to the startup target with a 0.6-hop dead band, 0.001 per hop proportional gain, approximately 250 ms smoothing and ±0.2% limits.

Playback starts after five queued hops by default. At matched 120-frame callbacks, the fixed 840-sample engine delay plus four queued hops is 27.5 ms, excluding capture, playback and OS scheduling. Use `--prefill-hops 2` through `--prefill-hops 6` to choose a different minimum at startup. Playback always reserves enough for the requested callback plus a hop, capped by queue capacity. No dynamic queue growth occurs. A large device block, high scheduling jitter or a sustained rate mismatch can defeat this policy. Choose smaller driver buffers if callbacks approach 20 ms. Hardware and driver buffering require separate measurement.

## Overload and monitoring

The engine uses fixed work budgets for offline conversion. In live operation a hop taking 2 ms or more triggers eight hops of FIR reuse. A missed 2.5 ms deadline during reduced processing triggers four hops without fresh analysis. The synthesis weight ramps down by at most 0.25 per hop, preserving WOLA delay and letting the source through. **Conversion can expose the original voice**, including when coverage is poor.

An empty output queue causes exponential decay toward silence, followed by re-priming and a 64-frame fade-in. Input overflow discards queued samples on both sides of the worker and resets overlap, oscillator, filter, correspondence and analysis history. The pitch baseline and counters survive. This avoids replaying a backlog after a long interruption. A severe stall can still cause an audible gap.

|Counter|Meaning|
|---|---|
|in, out|Device frames, in each device's own sample rate|
|hops, voiced|Processed hops and successful voiced observations|
|shaped|Analysis frames with supported turbulence transport, including partial startup and flush frames|
|drops, discarded|Internal samples rejected on capture and queued samples cleared on recovery|
|underruns|Playback starvation events after startup|
|late, held, faded|Late worker hops, FIR reuse hops and emergency hops|
|limited|Converted samples clipped at ±0.98|
|max_us|Maximum observed worker processing time in microseconds|

If voiced stays zero during normal speech, check input selection and recording level. A rising voiced count alone does not establish adequate target coverage. Compare with bypass and inspect the profile. For physical latency, use [wired loopback](benchmarks.md).
