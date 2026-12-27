# Scheduling

Every 120 samples the engine emits one block. Input sample zero is delivered at output index 840, measured with impulses. Collecting the first eight blocks requires 960 samples (20 ms). Analysis reads 40 ms including past context. FIR processing and final clamping require no additional lookahead.

The live feature requests 120-frame buffers where supported. Each callback exchanges mono samples with a fixed 480-frame SPSC ring. Capture averages channels and drops incoming samples on overflow. Playback fans out to every channel and substitutes silence on underflow. The main thread polls every 100 µs when idle. It counts late hops and reports queue errors every five seconds. Stream errors stop the session. Console stalls on this worker may still cause underruns. Independent hardware clocks can drift. Driver buffering, scheduling and queue occupancy require physical measurement.

The processing path uses fixed work budgets independent of wall time. Reproducibility assumes identical numerical environments. Nonfinite input is silenced. Converted samples are hard-clamped to ±0.98 with counters. Bypass retains normalized peaks. The isolated allocation regression observes the engine from first hop through voiced processing and invalid samples.
