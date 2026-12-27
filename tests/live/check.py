"""Exercise the release CLI, CPAL, and ALSA using synthetic, clocked devices."""
from array import array
import cmath
import math
import os
import random
import re
from pathlib import Path
import subprocess
import tempfile
import wave

HERE = Path(__file__).resolve().parent
CDAT = HERE.parents[1] / "target/release/cdat"


def vowel(rate, pitch):
    gains = [
        sum(1 / (1 + ((h * pitch - center) / 90) ** 2)
            for center in (500, 1500, 2500))
        for h in range(1, 31)
    ]
    period = rate // math.gcd(rate, pitch)
    return [
        sum(g * math.sin(math.tau * pitch * h * i / rate)
            for h, g in enumerate(gains, 1)) * 0.09
        for i in range(period)
    ] * (rate // period)


def magnitude(samples, hz, rate):
    return abs(sum(v * cmath.exp(1j * math.tau * hz * i / rate)
                   for i, v in enumerate(samples))) / len(samples)


def check(directory, rate):
    kind = "f" if rate == 48000 else "h"
    scale = 1 if kind == "f" else 32768
    flags = [] if kind == "f" else ["-DINTEGER_DEVICE"]
    subprocess.run(["cc", "-DPIC", "-shared", "-fPIC", "-O2", *flags, HERE / "clock.c",
                    "-lasound", "-o", "libasound_module_pcm_cdatclock.so"],
                   cwd=directory, check=True)
    rng = random.Random(411)
    values = vowel(rate, 125) * 2 + [rng.uniform(-0.1, 0.1) for _ in range(rate * 3)]
    raw = array(kind, values if kind == "f" else (int(x * scale) for x in values))
    (directory / "input.raw").write_bytes(raw.tobytes())
    config = directory / "alsa.conf"
    config.write_text('pcm.!default { type cdatclock }\n')
    env = dict(os.environ, ALSA_CONFIG_PATH=str(config), ALSA_PLUGIN_DIR=str(directory))
    session = subprocess.run([CDAT, "live", "--profile", "voice.cdvp", "--seconds", "3"],
                   cwd=directory, env=env, check=False, timeout=10,
                             stderr=subprocess.PIPE, text=True)
    print(session.stderr)
    session.check_returncode()
    assert int(re.findall(r"shaped=(\d+)", session.stderr)[-1]) > 50
    samples = [x / scale for x in array(kind, (directory / "output.raw").read_bytes())]
    assert len(samples) > rate * 2
    assert all(math.isfinite(x) and abs(x) <= 1 for x in samples)
    # Short windows avoid requiring phase lock between independent timers.
    chunks = [samples[i:i + rate // 5] for i in range(rate, 2 * rate, rate // 5)]
    target, source = (sum(magnitude(c, f, rate) for c in chunks) / len(chunks)
                      for f in (480, 375))
    onset = next(i for i, v in enumerate(samples) if abs(v) > 1e-4)
    print(f"{rate} Hz, first signal at frame {onset}, 480 Hz {target:.5f}, 375 Hz {source:.5f}")
    assert target > max(0.001, 2 * source)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        with wave.open(str(folder / "target.wav"), "wb") as target:
            target.setparams((1, 2, 48000, 0, "NONE", ""))
            target.writeframes(array("h", (int(v * 32768) for v in vowel(48000, 160))).tobytes())
            rng = random.Random(113)
            noise = [rng.uniform(-0.1, 0.1) for _ in range(24001)]
            target.writeframes(array("h", (int((v - u) * 32768)
                                           for u, v in zip(noise, noise[1:]))).tobytes())
        subprocess.run([CDAT, "compile", "target.wav", "--output", "voice.cdvp"],
                       cwd=folder, check=True)
        for sample_rate in (48000, 44100):
            check(folder, sample_rate)
