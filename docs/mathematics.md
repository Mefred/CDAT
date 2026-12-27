# Oral correspondence and synthesis

Subtract the mean of three log formants to remove uniform frequency scaling. For each adjacent pair a,b in this space, set q=a+t(b−a). Minimize squared distance to source plus 0.15 times squared distance to previous state and 0.05 times squared distance to predicted state. Projection of their weighted mean onto the segment gives a closed-form solution. Clamp t to [0,1], regularize the denominator by 1e-9 and skip interpolation for squared edge lengths above 0.12. Search at most 16 candidates, first tie wins. Blend synthesis values linearly. Confidence falls linearly to zero at squared mismatch 0.09. This chart cannot disambiguate all anatomies.

## Pitch-enabled conversion

Pitch evidence survives a failed oral fit. Each accepted hop (confidence ≥0.4) updates a 224-bin histogram indexed by floor(100 ln(F0/60)). Each bin holds confidence mass and weighted log pitch. Multiply both by 0.9995 before adding evidence. Use the mean log pitch within the bins containing the 10th, 50th and 90th percentiles. Silence leaves the distribution unchanged.

Shift the source median to the target median. After 400 accepted hops with a source log interdecile range of at least 0.08, scale deviations by the target/source range ratio clipped to 0.72–1.2. Clamp the log shift to ±1 and multiply by strength. While tracking, limit the change in that shift to 0.006 per hop relative to the last applied log ratio. This smooths abrupt median changes while allowing the source pitch to move. Clip the result to 60–500 Hz after exponentiation.

A jump outside 0.625–1.6 times the previous accepted pitch needs four successive reliable observations within 10% of each predecessor in the new range. While awaiting confirmation, withhold both the new pitch and the oral fit from the masks, the histogram and synthesis. A return to the previous range cancels the pending jump. Hold the last pair for up to three uncertain hops with declining weight. Overload skips the hold. Discontinuities discard the pair while retaining the histogram.

At the beginning of a voiced segment, find the largest absolute sample in one source cycle starting at the delayed output timestamp. Initialize the grain clock at the corresponding mark one period earlier and advance to the current target interval. This keeps a strong pulse away from the window zero even when the first hop begins halfway between pulses. The mark is a waveform peak estimate and may be affected by transients.

At each target period boundary, the next read offset is the previous offset minus the target period, wrapped to the nearest whole source cycle. This keeps both offsets within ±400 samples. Crossfade cubic reads with a half cosine over one target period. At equal fixed periods from reset, both offsets stay zero. Subtract the aligned input from this blend and ramp the correction gain by at most 0.25 per hop. This uses the existing 1920-sample analysis history with no additional buffering.

The correction is full-band. It can move consonants near voiced boundaries. Add it to the masked oral branch before filtering. Mix the differential FIR at 0.18 times strength times joint confidence. Add the resulting change to the main waveform. For each source and matched target, estimate the fraction of power in harmonics 1–4 among harmonics 1–8, with a floor of 1% of total power added to each group. Subtract the source fraction from the target fraction and multiply by 1.2 times the requested FIR mix. Clamp to ±0.22 and limit movement to 0.055 per hop. Interpolate per sample.

Add this signed amount of the all-pass response (z⁻¹ − 0.905)/(1 − 0.905z⁻¹) to the filtered branch. A positive amount increases low-frequency weight, a negative amount increases high-frequency weight. At a fixed setting, amplitude gain stays between 0.78 and 1.22. This compares harmonic groups before pitch modification. A large pitch change can redistribute their energy, so this adjustment cannot guarantee a match to the target spectrum.

## Fixed-pitch conversion

With `--no-pitch`, use source F0 for both oscillator banks. For weight w equal to strength times joint confidence, limited to 0.25 change per hop, subtract w times the eight source oscillators. Correct source phase along the shortest arc over one hop. Integrate target phase continuously, normalizing target amplitudes to the smaller of source harmonic norm and 1.414 times RMS. Filter residual r with (1−w)r + wD(r), then add w times target excitation. Missing evidence fades the last estimate to zero in at most 10 ms.

## Differential filter

D fits a causal 128-tap kernel. Model each response as a normalized sum of three cosines decaying by 0.975 per sample. Minimize squared mismatch of truncated source convolution to target plus Σ(0.01+0.0001k²)d[k]² and 0.1 times squared movement from the previous filter. Up to five projected half-gradient steps start at 0.04 and halve on rejection. Soft threshold by 20 bisections to enforce L1 ≤2. Reject nonfinite or increasing steps. Linear interpolation preserves this convex bound. Cost O(5 × 128² + 120 × 128). Tap support extends 127 samples into history with no future delay. Phase delay varies with frequency and can be large near zeros. The L1 bound applies to the filtered residual alone.
