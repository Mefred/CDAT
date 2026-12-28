# Framing and evidence

At frame start t, the 960 samples from t through t+959 receive the periodic square-root Hann sin(πn/960). RustFFT transforms 1024 samples with zero padding. After inverse transform, divide by 1024, multiply by the same window and sum. Divide by accumulated squared windows, whose steady-state sum is four. Startup uses seven hops of zero history and suppresses negative timestamps. Append seven zero hops at EOF and trim the equivalent prefix plus any final block padding. The identity regression requires absolute error below 2e-6 on normalized samples. FFT cost is O(F log F) with fixed scratch. Bypass uses the identity spectrum. Conversion uses the complementary masks below.

Analysis also reads 960 earlier samples. Four-sample means reduce the rate to 12 kHz. Scan lags 24–200 on 279 shared samples, scoring twice the dot product divided by summed energies plus a small floor. Select the earliest local maximum within 94% of the best and refine with a three-point parabola. Reject scores below 0.55 and map scores up to unity linearly to confidence.

Pre-emphasize at 0.96 and apply a Hann taper. Solve order-14 autocorrelation LPC by Levinson recursion with diagonal loading 0.01% plus 1e-12. Reject unstable steps. Use the first three admissible envelope peaks at 25 Hz spacing. These approximate resonances and have no separate bandwidth estimate. For the latest 960 samples, Hann-weighted complex projections of harmonics 1–8 supply amplitudes and phases relative to t. RMS below 1e-4, weak harmonic sum or missing evidence returns None. A valid observation shares one periodicity confidence and timestamp. Per-frame cost scales with lag count times history, LPC order times grid size and eight projections times window length.

## Complementary time-frequency masks

For each positive-frequency bin let A and B be current and previous magnitude. Use power P=A². Predict phase by rotating the previous complex bin by 2πkH/N. Coherence C is the real normalized dot product with that prediction clipped to [0,1]. Use 1e-12 in its denominator. Flatness F is the geometric/arithmetic mean ratio of P+1e-12 in each consecutive group of 16 bins. Include the final Nyquist bin on its own.

Use sat for clipping to [0,1]. The frame onset score is the larger of 0.72 times its previous value and sat(3 × (Σ max(A−B,0)² / (Σ P + 1e-8) − 0.04)). Let d be frequency offset from the closest positive harmonic divided by 0.3 F0 clipped to 35–90 Hz. Periodic evidence Q equals pitch confidence times (0.6 + 0.4 C)/(1+d⁴), or zero without evidence. Per-bin weights are

- Transient T = onset × (0.5 + 0.5 sat(1 − B/(A + 1e-9))) × (1 − 0.5 Q)
- Harmonic H = (1 − T) Q
- Turbulence Bn = (1 − T)(1 − Q) sat(F(1.5 − 0.5 C))
- Residual R = (1 − T)(1 − Q)(1 − sat(F(1.5 − 0.5 C)))

Mirror real weights onto negative frequencies. H+Bn+T+R sums to one before processing. The engine shares the forward FFT across two normalized inverse transforms. The second reconstructs H+0.65 R. Only its change under oral synthesis is added to the main waveform. This keeps the complementary branch out of the oral FIR. The split uses O(N) extra storage and O(N log N) work, with no extra lookahead. Emergency fade skips new mask estimates. These are initial acoustic weights. They do not establish physical separation or post-conversion energy conservation.

## CDVP 1.1 fricative transport

Both paths use the first 256 nonnegative FFT bins. Sum squared magnitudes into eight 1.5 kHz bands. Let P be their summed power, H the power in bands 3–8, and G the sum of the six high-band geometric mean powers times 32 (floor offset 1e-12). Reject P below 0.25 or H/P below 0.45. Confidence is sat((G/H−0.18)/0.32) × sat((H/P−0.45)/0.25). The descriptor is the vector of power fractions. The window and FFT scaling here are fixed.

The offline compiler computes f64 spectra every 10 ms. It requires confidence at least 0.5, skips the first two consecutive accepted frames, then pools normalized powers in four 3 kHz centroid intervals. It stores the mean of each region with at least five retained observations. The cost is one additional FFT per candidate frame and fixed accumulator storage. Hiss, cymbals and other broadband signals can pass these gates. The regions describe acoustic similarity and do not identify phonemes.

For each runtime region q, compare observed fractions p using affinity A = Σ√(pᵢqᵢ). Weight the region by sat(4(A−0.75))² × sat(observations/20). Use the weighted mean envelope and the maximum weight as coverage. Unsupported observations receive no spectral adjustment. For each supported band the amplitude gain is √((target+0.01)/(source+0.01)) clamped to 0.71–1.41. Smooth gain offsets with a 0.25 update per hop, interpolate linearly between band centers and taper to unity above 11.25 kHz by 12 kHz. Keep the first band center at unity. Multiply offsets by the turbulence mask, source confidence, coverage, conversion strength and one minus voicing confidence. Apply symmetrically to the original complex bins, retaining phase. This costs O(256 + 8 × regions) and adds no forward transform or future samples. Offline and live conversion use the same implementation.

## Voiced balance in CDVP 1.2

For pitch-enabled conversion, measure the same [high-pass power fraction](profile-format.md) on the final mixed waveform before limiting or balance adjustment. Run the crossover continuously, keeping eight hops of energy. Train only with pitch confidence at least 0.4 and total energy above 1e-5. Initialize from the first such window and integrate 2.5% of each difference clipped to ±0.04. This bounded update approximates a typical value and avoids following each vowel.

For target T and running estimate S, clamp √((T+0.025)/(S+0.025))−1 to [−0.5,0.35]. Multiply by strength and accepted pitch confidence, otherwise use zero. Limit movement to 0.125 per hop and interpolate per sample. Add this amount of a single 600 Hz high-pass section to the signal. The estimator sees no feedback from its own adjustment. State resets on discontinuity. Cost is fixed per sample with no new lookahead. The descriptor includes microphone coloration and phonetic content. A single shelf cannot move individual formants or distinguish aspiration from recording noise.

### Low-frequency residue on large upward shifts

For pitch-enabled 1.2 profiles, follow the applied output/input pitch ratio. A second-order Butterworth high-pass at min(160 Hz, 0.72 × target P10) runs in parallel after the shelf. Blend from dry at ratios up to 1.7 to fully filtered at 2.1 and above. Smooth by at most 0.025 per hop with sample interpolation. Hold the goal through gaps shorter than 400 ms so briefly missed voicing still receives attenuation. Longer gaps release the blend. Emergency fade releases by 0.25 per hop. Discontinuities clear the filter.

This can attenuate genuine low notes, plosives and room noise during gaps. The parallel blend can introduce phase cancellation. Check the lower register, upper pitch quantiles and voiced decisions alongside residue measurements. No extra future samples are needed.

## Nine-band correction in CDVP 1.3

Pitch-enabled conversion uses a cascade of bells in place of the single voiced shelf. First blend the same second-order high-pass at min(160 Hz, 0.9 × target P10) at requested strength, independent of transposition. This reduces residual energy below the target register. It can also reduce genuine bass and affects unvoiced material.

Every fourth hop with full budget and pitch confidence at least 0.4, analyze the last 960 output samples before the bells. Reuse the WOLA FFT plan and scratch without advancing its timeline. Apply the [profile window and band definitions](profile-format.md), ignore energy below 1e-4 and update each running sum with 0.99 times its old value plus the new power divided by √E. Before weighting, cap each band contribution at E × (15T + 0.001), where E is the original total power and T is the target band fraction. This limits the impact of brief noisy peaks in weak bands. This estimates the shifted spectrum without feedback from the correction.

For normalized target and running powers T and S, use center gain ((T+0.0002)/(S+0.0002))^a limited to 0.18–1.95. Use a = 0.54 for boosts and 0.72 for cuts. Ramp the departure from unity over the first 45 updates. Limit each gain change to 0.012 per hop with linear sample interpolation. Each stage adds gain minus one times a unity-peak state-variable bandpass, with damping 0.48 and geometric band center. The fixed poles avoid coefficient changes as the speaker moves. Adjacent stages overlap, so the per-stage bounds do not limit total gain. The final limiter remains active.

Blend the cascade toward requested strength by up to 0.1 per hop. After 400 ms without evidence, release by 0.025 per hop. Emergency fade releases by 0.25 per hop and reduced budgets suspend learning. Discontinuities reset tracking. The filter runs through short gaps to avoid modulating syllables and may color consonants. The processing adds no future samples. Long-term spectral matching includes the microphone and room and does not align individual vowels or recover missing harmonics.

## Upper resonance correction in CDVP 1.4

For pitch-enabled conversion with full analysis budget, accumulate separate F2 and F3 histograms of reliable oral frames on the existing 25 Hz grid. Add one count to the observed bin then multiply each count by 0.999. Select the first bin reaching half the mass. Initialize each source center to this median and limit subsequent movement to 4 Hz per accepted hop. F1 is excluded because it varies strongly with vowel openness.

After the nine-band correction, cascade one pair of state-variable filters per resonance. At the source center use pole damping 0.40 and zero damping 0.18. At the corresponding target median reverse these values. Equal centers give inverse responses. The filters reshape long-term spectral peaks without retiming pulses. Fade in proportionally to the first 240 accepted observations and requested strength, increasing by at most 0.02 per hop. Release by 0.025 per hop after 400 ms of missing observations or by 0.25 under emergency fade. Discontinuities clear filters and histograms. The two 201-bin scans and four filter stages use fixed storage and no lookahead.

LPC can confuse strong harmonics with resonances. Phonetic coverage and channel differences bias the medians. A sustained correction can color consonants and the added peaks may ring or increase limiter use. Check individual vowel trajectories, intelligibility and naturalness before interpreting a closer distribution as a perceptual benefit.

### Steeper rejection for large shifts

With CDVP 1.3 or 1.4, use the applied output/input pitch ratio to control the slope of the high-pass preceding spectral estimation. Map ratios 1.7–2.1 linearly to depth 0–1 with saturation. Hold the last depth goal through missing pitch and slew depth by at most 0.0125 per hop. At zero depth the first section has damping √2 and the second runs with zero mix. Interpolate the first damping toward 1.847759 and multiply the second section's mix by depth. Its damping is 0.76536685. At full strength and depth these are the two quadratic factors of a fourth-order Butterworth response. Both sections interpolate mix across the hop and release during overload. This reduces residual low fundamentals during large upward transpositions but may also attenuate genuine low notes. CDVP 1.2 retains the single section.


## Peak headroom for pitch-enabled CDVP 1.3 and later

Use the peak magnitude in the existing 960-sample input window to reserve gain before a loud syllable. Above 0.78, request a reduction of (peak − 0.78) × strength. Limit the increase in reduction to 0.055 per hop and release by 0.004 per hop. Interpolate per sample after the resonance filters. Emergency fade releases by 0.06 per hop. This adds no buffering. Filter overshoot can still engage the final limiter.

## Register-dependent harmonic balance

The pitch-enabled path measures the rendered waveform after tract filtering. A pre-shift branch gain can color the residual without correcting the shifted harmonics. Only fixed-pitch synthesis uses that branch gain now, with source amplitudes normalized to the same sum as the target and decreasing extrapolation beyond the eighth harmonic.

Every 10 ms at full budget, check that eight consecutive rendered pitch estimates lie within 10% of the center estimate. Project four-sample means over the preceding 20 ms onto H1–H4 with a Hann window. Skip very weak frames and frames lacking a clear fundamental. Compare the three amplitude ratios in dB with the target profile. For each register, interpolate its estimate away from the global level with weight n/(n+250). Interpolate linearly across relative pitch anchors 0.82, 1 and 1.30, clamping outside them. Update 7.5% of each discrepancy with the innovation limited to ±4 dB. This retains fast fluctuations within syllables. The historical estimate resets at a discontinuity.

Apply three phase-continuous state-variable bell filters centered at 2–4 times rendered pitch. Slew the tracked fundamental by at most 6 Hz per hop while engaged. Damping is 0.24. For each partial, fit the remaining register trend by regressing the desired minus measured dB level on pitch in semitones relative to the target median. Clip pitch position to ±6 semitones and error innovations to ±14 dB. Update centered covariance and variance using a running average followed by exponential weighting at 1/200 per supported observation. Add 2 semitones squared to the variance, limit the slope to ±1.8 dB per semitone and taper in the centered trend over 65 observations. This makes the correction vanish at steady pitch. Add up to ±6 dB of trend to 1.05 times the slow error estimate. Limit the total to −16 through +5 dB and linear gain changes to 0.06 per hop. Ramp the blend toward requested strength by up to 0.15 per hop and release by 0.25 when evidence disappears. The extra analysis consumes history only. The measured ratios include tract and recording effects and do not isolate glottal flow.

For all pitch-enabled profiles, taper the requested log shift to zero between magnitudes 0.015 and 0.005 before slew limiting. This avoids slow interpolation drift on already matched, sustained vowels.

## Persistent fricative balance

The frame-local fricative match can prefer the nearest dark region for every fricative of a dark source speaker. Estimate a second, slower error in the fraction of 3–7.5 kHz energy above 4.5 kHz, using observation-weighted target powers. Update by 0.025 per active frame when noise confidence exceeds 0.5, at least 50 target observations exist, and this passband accounts for over half the input energy and over 20% of the target energy. Exclude higher bands from this estimate to reduce sensitivity to codec bandwidth.

Ignore discrepancies up to 0.18 and ramp linearly to full correction at 0.35. Scale the signed correction with a frequency ramp centered at 4.875 kHz, tapering to zero below 2.25 and above 9 kHz. Combine it with the local adjustment using the turbulence mask, capped by the available non-harmonic, non-transient share. Bound this gain stage to 0.35–2.5. The observed statistics depend on the recording chain and which consonants occur.

For sustained brightness deficits above 0.26 and at least 200 target observations, redistribute a fraction of the turbulent energy before the gain stage. Require more than half of current energy in the common band and a current deficit above 0.15. Pair bins 64–95 with bins 128–159. An orthogonal rotation of each complex pair conserves their summed power. For a shift of 64 bins, the frame-to-frame advance is 7.5 cycles. Alternate the sine sign using the absolute frame timestamp so overlapping translations add coherently. Bound its magnitude to 0.92, taper across four bins at the edges and restrict it by both bins' turbulence, harmonic and transient masks. Reduce the receiving band's tilt boost in proportion to the requested transfer. This targets diffuse sibilants. The following gain stage can still change power.

## Register mapping and local grain alignment

The confidence-weighted log pitch histogram provides P10, P50 and P90. Center the output at the target median. Below the source median scale the log interval by the ratio of target to source P10–P50 spans. Above it use the P50–P90 spans. Bound each slope to 0.58–1.32, blending from unity over 160–640 accepted hops and independently over a log span of 0.04–0.10. Unobserved registers retain the original intervals. Keep the existing transposition limits and slew.

For pitch ratios more than 0.08 away from unity, refine the source cycle jump at a synthesis mark using a local normalized correlation. Compare 64 samples spaced three samples apart around each of the two marks. Search every other sample within 5% of the nominal lag, capped at ±24 samples. Refine with neighboring scores. Skip unsupported history, near-perfect matches, weak correlations and improvements below 0.025. This only changes the next read offset, bounded to ±400 samples. The grain clock, output timing and lookahead are unchanged.

## Syllable dynamics

For pitch-enabled CDVP 1.6, compare the time-aligned input and output energies over six trailing hops after the vowel adjustment. During voiced support with both energies above 0.001, track the log input/output RMS ratio clipped to [−0.7, 0.9]. Subtract its running average to retain the overall level change while correcting unintended fluctuations. After 260 observations, use an exponential update of 1/260. Limit deviations to ±0.45 and multiply by 0.82 before exponentiating. Taper positive adjustments to zero for input peaks from 0.5 to 0.8 in existing lookahead. Interpolate linear gain changes with a 0.06 limit per hop. Release at 0.25 per hop on emergency bypass. The final headroom and safety stages remain active.

## Joint speech spectrum correction

At positive strength with pitch enabled, CDVP 1.7 measures the [active speech envelope](profile-format.md#cdvp-17-active-speech-statistics) after dynamics processing and before limiting, every 120 samples. This is an experimental way to address remaining voice color, including relationships between low and high bands during consonants. It can also transfer microphone coloration. It assumes similar phonetic coverage on both sides.

Update mean and covariance above −40 dB relative to a running power peak decaying by 0.998 per measurable frame. Use equal weights up to 1,200 observations, then a 1/1,200 exponential update. Refresh the lower Cholesky factor every eight accepted hops. Both factors include 9 dB² diagonal regularization. Solve L_live z = x − μ_live in ascending frequency order, clipping each component to ±4 as it is solved. Request μ_target + L_target z − x, bounded to ±12 dB. This ordering lets low bands influence high bands and keeps the reverse influence out of the solve.

Ramp support between 80 and 480 observations and attenuate weak frames. Interpolate dB corrections across bins, taper near DC and normalize the requested gains to preserve power in bins 1–85 before bounding gains to 0.25–4. Return to unity by 9 kHz. Positive real gains preserve each bin's phase. Synthesize with the same periodic Hann and divide by the four-way squared overlap of 1.5. Window overlap, clipping and gain limits allow some changes in output level. No additional pitch or time remapping occurs here. Overload can freeze adaptation or skip correction while retaining the three-hop delay.

## Optional startup calibration

Run the supplied source clip through a separate engine with the chosen profile and strength. Flush the tail and require at least 200 confident pitch hops. Seed the live engine with the log pitch histogram and, where available, resonance histograms and centers, broad spectral powers and gain goals, harmonic errors and register fits, vowel means and variances, the mean loudness correction and joint spectral moments. Start the activity peak from zero so the recording level cannot set the live threshold. Transfer no audio buffers, filter integrators, oscillators, pitch track, grain marks or playback counters. The usual online updates continue on microphone input. These estimates depend on the microphone, the speaking style and the source material. This procedure requires no aligned utterances.
