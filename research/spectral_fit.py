"""Offline parallel calibration experiment. Requires NumPy and SciPy."""
import argparse
from math import gcd

import numpy as np
from scipy import fft, signal, sparse
from scipy.io import wavfile
from scipy.ndimage import gaussian_filter1d
from scipy.spatial.distance import cdist

RATE, FFT, HOP = 16000, 1024, 64
BINS = FFT // 2 + 1
GRID = np.linspace(0.8, 1.2, 11)


def read(path):
    rate, x = wavfile.read(path)
    if x.dtype.kind == "u":
        x = (x.astype(float) - 128) / 128
    elif x.dtype.kind == "i":
        x = x / float(2 ** (8 * x.dtype.itemsize - 1))
    if x.ndim == 2:
        x = x.mean(axis=1)
    if not np.isfinite(x).all() or len(x) < rate // 10 or not x.any():
        raise ValueError("need at least 100 ms of finite, non-silent audio")
    d = gcd(rate, RATE)
    return signal.resample_poly(x.astype(float), RATE // d, rate // d)


def analyze(x):
    _, _, z = signal.stft(x, RATE, nperseg=FFT, noverlap=FFT-HOP)
    # Smoothed STFT magnitude proxy, not a STRAIGHT vocoder.
    mag = gaussian_filter1d(abs(z), 5, axis=0) * FFT
    return z, np.cbrt(np.maximum(mag, 1e-9))


def features(mag):
    hz = np.linspace(0, RATE/2, BINS)
    knots = 700 * np.expm1(np.linspace(0, np.log1p(hz[-1]/700), 28))
    mel = np.array([np.maximum(0, np.minimum((hz-a)/(b-a), (c-hz)/(c-b)))
                    for a, b, c in zip(knots, knots[1:], knots[2:])])
    cep = fft.dct(np.log(mel @ (mag**6) + 1e-9), axis=0, norm="ortho")[:13]
    cep -= cep.mean(axis=1, keepdims=True)
    delta = np.gradient(cep, axis=1)
    return np.vstack((cep, delta, np.gradient(delta, axis=1))).T


def align(a, b):
    """DTW with a fixed memory ceiling for short parallel utterances."""
    n, m = a.shape[1], b.shape[1]
    if n*m > 10_000_000:
        raise ValueError("split calibration into shorter utterances")
    cost = cdist(features(a), features(b))
    cost[0] = cost[0].cumsum()
    cost[:, 0] = cost[:, 0].cumsum()
    for i in range(1, n):
        # Collapse the horizontal recurrence into a prefix minimum.
        row = cost[i, 1:].cumsum()
        prev = np.minimum(cost[i-1, :-1], cost[i-1, 1:])
        cost[i, 1:] = row + np.minimum.accumulate(np.minimum(
            cost[i, 0], prev - np.r_[0., row[:-1]]))
    i, j = n-1, m-1
    path = [(i, j)]
    while i or j:
        _, i, j = min((cost[u, v], u, v) for u, v in
                      [(i-1, j-1), (i-1, j), (i, j-1)] if u >= 0 and v >= 0)
        path.append((i, j))
    ia, ib = np.array(path[::-1]).T
    return a[:, ia], b[:, ib]


def support(lo, hi):
    # Invert each bilinear warp to cover every target row, even near DC.
    w = np.linspace(0., np.pi, BINS)
    def inverse(alpha):
        phi = w + 2*np.arctan2((1-alpha)*np.sin(w), 1-(1-alpha)*np.cos(w))
        return np.interp(w, phi, np.arange(BINS))
    left, right = np.rint(inverse(lo)), np.rint(inverse(hi))
    k = np.arange(BINS)
    return (left[:, None] <= k) & (k <= right[:, None])


def fit(a, b, mask, steps=20, penalty=0.2):
    """KL + L1 multiplicative updates on the initialized support only."""
    rows, cols = np.nonzero(mask)
    weights = np.ones(len(rows))
    denom = a.sum(axis=1)[cols] + penalty
    transform = sparse.csr_matrix((weights, (rows, cols)), shape=mask.shape)
    for _ in range(steps):
        ratio = b / np.maximum(transform @ a, 1e-12)
        # Multiplication by A.T in blocks avoids a dense d x d x K tensor.
        for start in range(0, len(rows), 256):
            s = slice(start, start+256)
            numer = np.einsum("ij,ij->i", ratio[rows[s]], a[cols[s]])
            transform.data[s] *= numer / denom[s]
    return transform


def calibrate(a, b):
    a, b = align(a, b)
    energy = np.minimum((a**6).sum(axis=0), (b**6).sum(axis=0))
    keep = energy > energy.max() * 1e-5
    a, b = a[:, keep], b[:, keep]
    if a.shape[1] < 10:
        raise ValueError("insufficient shared audio")
    errors = []
    for alpha in GRID:
        model = fit(a, b, support(alpha, alpha), steps=1)
        errors.append(np.linalg.norm(b - model @ a))
    best = int(np.argmin(errors))
    return GRID[best], fit(a, b, support(GRID[max(0, best-1)], GRID[min(10, best+1)]))


def apply(model, x):
    z, mag = analyze(x)
    gain = ((model @ mag)/mag)**3
    # Local synthesis extension: keep complex phase and smooth in time.
    gain = gaussian_filter1d(np.clip(gain, 0.4, 2.5), 2, axis=1)
    _, y = signal.istft(gain*z, RATE, nperseg=FFT, noverlap=FFT-HOP)
    return y[:len(x)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "target", "test", "output"):
        parser.add_argument("--"+key, required=True)
    args = parser.parse_args()
    alpha, model = calibrate(analyze(read(args.source))[1], analyze(read(args.target))[1])
    y = apply(model, read(args.test))
    with open(args.output, "xb") as out:
        wavfile.write(out, RATE, (y / max(1., abs(y).max())).astype("float32"))
    print(f"alpha={alpha:.2f} support={model.nnz}/{BINS**2}")
