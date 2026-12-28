"""Measure a controlled tilt inversion on two disjoint sections of speech."""
import sys
import numpy as np
from scipy.signal import lfilter
from spectral_fit import RATE, analyze, apply, calibrate, read


def distortion(a, b):
    x, y = (analyze(z)[1] for z in (a, b))
    active = y > y.max() * 0.05
    return np.sqrt(np.mean((60*np.log10(x[active]/y[active]))**2))


def trial(x):
    if len(x) < 4 * RATE:
        raise ValueError("use at least four seconds of speech")
    train = x[:2*RATE]
    test = x[-2*RATE:]
    def tilt(a):
        return lfilter([0.6], [1, -0.4], a)
    alpha, w = calibrate(analyze(tilt(train))[1], analyze(train)[1])
    print(f"alpha={alpha:.2f} before={distortion(tilt(test),test):.3f} dB "
          f"after={distortion(apply(w,tilt(test)),test):.3f} dB")


if __name__ == "__main__":
    trial(read(sys.argv[1]))
