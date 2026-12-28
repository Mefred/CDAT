# CDVP 1.0 through 1.7

## CDVP 1.0 oral layout

Little endian. All offsets are bytes. The reader accepts only this canonical layout, at most 4096 bytes. Changes to payload semantics require a version bump. All unspecified bytes are zero.

The 64-byte HEAD starts with ASCII CDVP at 0, u16 major 1 and minor 0 at 4 and 6, u32 header size 64, flags 0, rate 48000 and directory count 12 at 8,12,16,20. At 24 and 32 are u64 directory offset 64 and exact file length. At 40 are 16 identifier bytes. No HEAD directory entry.

Each 64-byte entry stores ASCII tag at 0, u32 flags 0 at 4, u64 absolute offset, length and count at 8,16,24, u32 stride and schema 1 at 32,36. Length equals count times stride. Payloads start at 832 and follow in table order at the next multiple of 64 (inclusive). Empty ranges consume no space. No trailing padding.

|Tag|Count × stride|Packed fields in order|
|---|---|---|
|META|1 × 24|identifier copy, u32 recording count and accepted frame count|
|BASE|1 × 16|f32 pitch p10, median, p90 in Hz and median linear RMS|
|CHRT|1 × 8|u32 oral chart 1 and dimension 3, unit log-coordinate scales|
|VERT|n × 4|f32 joint confidence [0,1], n from 1 to 16|
|SIMP|n−1 × 8|u32 pair i, i+1 for adjacent vertices|
|INDX|n × 4|u32 indices 0 through n−1 in ascending F1 order|
|RSNS|n × 12|three f32 formant frequencies in Hz|
|GLOT|n × 32|eight f32 nonnegative harmonic proportions summing to one within 1e-5|
|NOIS, TRAN|each 0 × 4|unavailable|
|SAFE|1 × 8|f32 FIR L1 ceiling 2 and output peak 0.98|
|HASH|1 × 32|SHA-256 of entire file with these 32 bytes zeroed|

Pitch must be ordered in 60–500 Hz, RMS in 1e-5–1, recordings positive and frames at least n. F1–3 ranges are 150–1200, 500–3500 and 1300–5000 Hz with gaps ≥100 Hz. No raw filters or stored interpolation weights are accepted. The decoder validates values then compares the entire canonical encoding including fixed safety limits. Cost is linear in file size. The digest detects corruption and provides no authentication or proof of consent. No calibration, pulse phase, scattering certificates or non-oral observations are implied.

## Reference vector

Run `python fixtures/reference.py` from the repository root to regenerate the synthetic [two-vertex fixture](../fixtures/reference.cdvp) with Python's struct and hashlib. The Rust compatibility test decodes and re-encodes it byte for byte. The compiler identifier is the first 16 bytes of SHA-256 over sorted recording inputs, each represented by a little-endian u64 mono sample count and that many little-endian f64 samples after resampling. Files with no accepted frames still contribute to this fingerprint if successfully decoded.

## CDVP 1.1 extension for sustained turbulence

Profiles without reliable turbulence coverage retain the exact v1.0 layout. Version 1.1 changes the u16 minor at byte 6 to 1. It requires both the oral data and the following extensions. Offsets and the total size follow the same alignment rules. Directory schema versions remain 1.

- CHRT now contains two 8-byte records. The new record is u32 chart 3 and u32 dimension 8.
- NOIS contains one to four 36-byte records. Each starts with u32 observation count (at least five) followed by eight f32 normalized power fractions spanning 0 to 12 kHz in ascending 1.5 kHz bands. Fractions are finite in [0,1] and sum to one within 1e-5. The last six bands together must contain at least 0.44999. Sort records by strictly increasing power-weighted centroid using band midpoints.
- META retains the accepted oral frame count. NOIS counts refer to separate overlapping 20 ms observations at 10 ms steps. The input identifier retains its v1.0 meaning.

The reader rejects unknown versions, noncanonical section counts, unnormalized powers and unordered regions even if the checksum is valid. Readers restricted to v1.0 must reject the new minor version. No waveform data is stored.

## CDVP 1.2 voiced balance

Minor 2 extends BASE to one 20-byte record. The appended f32 at byte 16 is a finite voiced high-pass power fraction in [0,1]. META must report at least 500 accepted oral frames. The same directory, schema numbers, alignment, canonical checks and checksum apply. With zero noise regions use the 1.0 CHRT and NOIS layout. With one to four regions use the 1.1 layout. Earlier readers reject the new minor. Recompile the original recording to obtain the descriptor.

Each accepted 40 ms window starts two cascaded 600 Hz high-pass sections at zero. In each section compute d = input − state, then add 2gd to state and emit (1−g)d, with g = tan(π/80)/(1+tan(π/80)). Divide output energy by input energy over the final 20 ms, flooring the denominator at 1e-12 and capping the fraction at one. Sort the f64 fractions and store element floor(N/2) as f32. The threshold corresponds to about five seconds of overlapping voiced evidence. It does not establish phonetic diversity.

## CDVP 1.3 voiced spectrum

Minor 3 extends BASE to one 56-byte record. Bytes 0–19 retain the 1.2 fields. Bytes 20–55 contain nine f32 voiced power fractions in ascending frequency order. Each must be finite in [0,1] and their sum must be within 1e-5 of one. All 1.2 coverage and optional noise rules apply. The extra fields fit in the previous alignment gap. The canonical reader verifies stride, length, padding and digest. Older readers reject minor 3.

Use the final 960 samples of each accepted oral window at the compiler's 10 ms cadence. Multiply by sin²(πi/960), zero pad to 1024, then sum squared complex magnitudes over half-open bands with FFT bin edges 3, 6, 10, 15, 23, 35, 52, 78, 116, 176. Each bin spans 46.875 Hz. If summed band energy E exceeds 1e-12, add each band power divided by √E to its accumulator. This weights normalized frames by amplitude and limits the influence of loud outliers compared with power weighting. Normalize the pooled f64 powers to unit sum before casting to f32. Without usable band energy, retain version 1.2 for recordings meeting the 500-frame threshold.

## CDVP 1.4 upper formants

Minor 4 extends BASE to one 64-byte record. Bytes 0–55 retain all 1.3 fields. The two appended little-endian f32 values at offsets 56 and 60 are the independent upper medians of the second and third LPC peaks in Hz. Select element floor(N/2) in each sorted coordinate over all accepted oral observations, including repeated points. Rare extreme vertices would bias these estimates if used in place of the whole corpus.

Require at least 1,000 accepted frames, finite F2 in 500–3500 Hz and F3 in 1300–5000 Hz with a gap of at least 100 Hz. Keep the 1.3 spectrum and coverage checks. The fields occupy the remaining alignment gap. Older readers reject this version. Neither a phonetic label nor a measured vocal tract length can be inferred from these statistics alone.

## CDVP 1.5 conditional harmonic balance

Minor 5 requires the 1.4 fields and 2,000 or more accepted oral frames. BASE grows to 124 bytes. Offsets 64, 76, 88 and 100 hold three little-endian f32 levels each. Each triple gives H2, H3 and H4 relative to H1 in dB, first globally, then for low, middle and high register. The register boundaries are 0.90 and 1.15 times the target median pitch. Equality belongs to the middle. Each ratio uses the frame's normalized harmonic proportions with H1 floored at 1e-6. Take the upper median of each ratio independently, convert with 20 log10 and clamp to −60 through +30 dB. For empty groups copy the global estimate. The last three u32 values (112, 116 and 120) are group counts, which must sum to the total accepted count. All levels must be finite and in range.

The reader preserves older canonical encodings. Recompile recordings to enable this feature. Previous readers will reject the new minor version.

## CDVP 1.6 vowel spectral statistics

Minor 6 requires all 1.5 fields. BASE occupies 288 bytes. At offset 124 a little-endian u32 gives the number of supported frames (1,000 through the META frame count). At offsets 128 and 208 respectively, 20 little-endian f32 values give per-band means (−80 to 0 dB) and population standard deviations (0 to 40 dB). Both arrays must be finite. Older versions leave these statistics absent and skip the additional filter stage.

Use the 1.3 Hann-windowed power bins on accepted oral frames. Sum bins 3 through 175 inclusive. Keep frames with total power at least 1e−6 and at least 60% of it in bins 3 through 17. This favors vowel-like spectra without classifying phonemes. Each triangular band peaks at bin 8j for j = 1 through 20, falling linearly to zero eight bins to either side. Exclude bins below 3. Divide each weighted sum by total power, floor at 1e−8 and take 10 log10. Accumulate each coordinate with Welford's update over all supported frames.

The live matcher estimates the same statistics after pitch, tract and harmonic changes. It updates every 5 ms during voiced support with a running mean and variance, then exponentially discounts history after 300 observations. It regularizes both variances by 9 dB², bounds the standard deviation ratio to 0.70–1.55, and ramps in the correction over 150 observations. Overlapping filters approximate a partial shift in mean and contrast with per-band requests limited to −7 to +4 dB. The trailing 20 ms window requires no future samples. This is a causal approximation to marginal distribution matching. Cross-band dependencies and phoneme correspondence remain unmodeled.

## CDVP 1.7 active speech statistics

Minor 7 requires all 1.6 fields. BASE occupies 1,212 bytes. After the first 288 bytes, offset 288 holds the active window count (little-endian u32, at least 2,000). This includes unvoiced sounds and is independent of the oral frame count. Offset 292 holds 20 means in [−80, 0] dB. Offset 372 holds the 210 lower triangular population covariances in dB² at index i(i+1)/2 + j for zero-based i ≥ j. All values in both arrays are finite little-endian f32. Magnitudes of covariance entries cannot exceed 1,600. Diagonal entries must be nonnegative and the matrix must admit a Cholesky factor after adding 0.01 to its diagonal.

Take non-overlapping 480-sample periodic Hann windows per recording. Zero pad to 512 and sum squared FFT magnitudes over bins 1–85. Discard totals below 1e−5. Retain totals at least 0.0004 times the recording's remaining 90th percentile (lower order statistic). Triangles centered at bins 4, 8, …, 80 fall linearly to zero four bins away. Divide each weighted sum by the total, floor at 1e−8 and take 10 log10. Pool with a multivariate Welford update in double precision and divide by the population count. The compiler falls back to 1.6 when coverage is insufficient or the covariance trace falls below 80 dB².
