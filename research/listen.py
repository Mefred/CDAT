"""Export a private, standalone, level-matched blind comparison."""
import argparse
import base64
import html
from io import BytesIO
import json
from pathlib import Path
import random

import numpy as np
from scipy.io import wavfile
from spectral_fit import RATE, read


def encode(x, gain):
    buffer = BytesIO()
    wavfile.write(buffer, RATE, np.rint(x*gain*32767).astype("<i2"))
    return base64.b64encode(buffer.getvalue()).decode("ascii")


def render(reference, trials, seed, credits):
    rng = random.Random(seed)
    ref = read(reference)
    clips = {"ref": encode(ref, min(0.06 / np.sqrt(np.mean(ref*ref)), 0.95 / abs(ref).max()))}
    labels, answers = [], []
    for i, (name, source, old, new) in enumerate(trials):
        labels.append(f'<option value="{i}">{html.escape(name)}</option>')
        variants = [(old, "Previous"), (new, "New")]
        rng.shuffle(variants)
        answers.append([label for _, label in variants])
        samples = [read(p) for p in (source, *(path for path, _ in variants))]
        if len({len(x) for x in samples}) != 1:
            raise ValueError(f"unaligned lengths for {name}")
        normalized = [x / np.sqrt(np.mean(x*x)) for x in samples]
        gain = min(0.06, 0.95 / max(abs(x).max() for x in normalized))
        for key, x in zip("SAB", normalized):
            clips[str(i)+key] = encode(x, gain)
    page = Path(__file__).with_name("listen.html").read_text()
    return (page.replace("CLIPS_JSON", json.dumps(clips))
            .replace("ANSWERS_JSON", json.dumps(answers))
            .replace("OPTIONS_HTML", "".join(labels))
            .replace("CREDITS_TEXT", html.escape(credits)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--trial", action="append", nargs=4, required=True,
                        metavar=("NAME", "SOURCE", "PREVIOUS", "NEW"))
    parser.add_argument("--credits", default="")
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    data = render(args.reference, args.trial, args.seed, args.credits)
    with open(args.output, "x", encoding="utf-8") as handle:
        handle.write(data)
