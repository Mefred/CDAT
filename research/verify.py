"""Compare private WAVs locally with an optional external WeSpeaker evaluator."""
import argparse
import csv
import sys

import numpy as np
from spectral_fit import RATE, read


def verifier(path):
    import kaldi_native_fbank as kaldi
    import onnxruntime as ort

    options = ort.SessionOptions()
    options.intra_op_num_threads = 1
    model = ort.InferenceSession(path, options, providers=["CPUExecutionProvider"])
    opts = kaldi.FbankOptions()
    opts.frame_opts.dither = 0
    opts.mel_opts.num_bins = 80

    def encode(x):
        bank = kaldi.OnlineFbank(opts)
        bank.accept_waveform(RATE, (x * 32768).tolist())
        features = np.stack([bank.get_frame(i) for i in range(bank.num_frames_ready)])
        features -= features.mean(axis=0)
        return model.run(None, {"feats": features[None]})[0].ravel()

    return encode


def unit(x):
    norm = np.linalg.norm(x)
    if not np.isfinite(norm) or norm < 1e-10:
        raise ValueError("invalid speaker vector")
    return x / norm


def segments(samples, encode):
    if len(samples) < 4 * RATE:
        raise ValueError("need at least four seconds of speech")
    chunks = np.array_split(samples, len(samples) // (4 * RATE))
    if any(np.std(x) < 1e-6 for x in chunks):
        raise ValueError("remove silent segments before scoring")
    return np.stack([unit(encode(x)) for x in chunks])


def center(vectors):
    return unit(vectors.mean(axis=0))


def control(vectors):
    if len(vectors) < 2:
        return ""
    return float(center(vectors[::2]) @ center(vectors[1::2]))


def score(reference, trials, encode, output, enroll=()):
    passages = dict(enroll)
    if len(passages) != len(enroll):
        raise ValueError("duplicate enrollment name")
    if passages and set(passages) != {trial[0] for trial in trials}:
        raise ValueError("provide one enrollment per reader")
    extra = ["cos_source_other_text"] if passages else []
    writer = csv.writer(output)
    writer.writerow(["reader", "version", "segments", "cos_target", "cos_source",
                     "cos_odd_even"] + extra)
    ref = segments(read(reference), encode)
    target = center(ref)
    writer.writerow(["", "target", len(ref), "", "", control(ref)] + [""] * len(extra))
    for label, original, previous, current in trials:
        samples = [read(path) for path in (original, previous, current)]
        if len({len(x) for x in samples}) != 1:
            raise ValueError(f"unaligned lengths for {label}")
        source = segments(samples[0], encode)
        reader = center(source)
        other = center(segments(read(passages[label]), encode)) if passages else None

        def cross_text(voice):
            return [] if other is None else [float(voice @ other)]

        writer.writerow([label, "source", len(source), float(reader @ target),
                         "", control(source)] + cross_text(reader))
        for name, x in zip(("previous", "current"), samples[1:]):
            vectors = segments(x, encode)
            voice = center(vectors)
            writer.writerow([label, name, len(vectors), float(voice @ target),
                             float(voice @ reader), control(vectors)] + cross_text(voice))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", required=True)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--trial", action="append", nargs=4, required=True,
                        metavar=("NAME", "SOURCE", "PREVIOUS", "NEW"))
    parser.add_argument("--enroll", action="append", nargs=2, default=[],
                        metavar=("NAME", "OTHER_PASSAGE"),
                        help="separate speech by the same reader for cross-text comparison")
    args = parser.parse_args()
    score(args.reference, args.trial, verifier(args.model), sys.stdout, args.enroll)
