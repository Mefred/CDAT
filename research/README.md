# Parallel spectral calibration experiment

Install NumPy and SciPy in a local Python environment. Use short, parallel WAV utterances with the same words in the same order. A separate test recording can contain new words from the source speaker. Keep recordings and derived files private.

```sh
python research/test_sparse.py
python research/test_recovery.py speech.wav
python research/spectral_fit.py --source paired-source.wav --target paired-target.wav --test unseen.wav --output transformed.wav
```

The standalone experiment follows [Structured Sparse Spectral Transforms, sections II and IV](https://pmc.ncbi.nlm.nih.gov/articles/PMC6980218/). It implements the nonnegative KL multiplicative update with L1 penalty 0.2 (equation 3), cube-root magnitude compression, a bilinear single-path search from 0.8 to 1.2 in steps of 0.04, and a narrow support spanning adjacent warps. A single supported coefficient per row reaches its optimum after one update. Only the final narrow operator runs 20 iterations. The output file is mono float WAV at 16 kHz. Parallel alignment uses DTW on centered mel cepstra and their first and second differences at a 4 ms hop. The training matrix is limited to ten million alignment cells. Only use short utterances.

This reproduces the core fitting equations independently. The frontend and synthesis are CDAT experiments. They use smoothed 1024-point STFT magnitudes, one global operator, energy gating, bounded gain interpolation and source phase. The paper uses TANDEM-STRAIGHT, voicing labels, HTK and mixture-specific operators. The experiment does not implement their full corpus protocol or change pitch. It is separate from the real-time path.

The recovery test applies a known low-pass tilt to the first and last two seconds, fits on the first pair and scores the last pair. It reports RMS log-magnitude error in bins above a relative reference floor. This isolates a known spectral perturbation. Speaker conversion requires separate evaluation.

## Blind comparison export

```sh
python research/listen.py --reference target.wav --trial Speaker source.wav previous.wav current.wav --seed 402 --credits "Local speech test" --output comparison.html
```

Repeat `--trial` for each aligned set. Use lossless WAVs with identical duration. The exporter matches levels within a trial, shuffles the two conversions reproducibly with the supplied seed, and embeds mono 16 kHz clips. Open the file locally to switch at the current timestamp or reveal the labels. It includes the recordings and the answer key. Treat it as private listening material.
