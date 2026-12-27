"""Generate temporary AAC and ALAC fixtures and verify native M4A import."""
from array import array
from pathlib import Path
import subprocess
import tempfile
import wave

from live.check import CDAT, vowel


def run(folder, *args):
    subprocess.run([CDAT, *args], cwd=folder, check=True)


with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    corpus = root / "corpus"
    corpus.mkdir()
    with wave.open(str(root / "input.wav"), "wb") as target:
        target.setparams((1, 2, 48000, 0, "NONE", ""))
        samples = array("h", (int(v * 32768) for v in vowel(48000, 160)))
        target.writeframes(samples.tobytes())
    for codec in ("aac", "alac"):
        path = corpus / f"{codec}.M4A"
        subprocess.run(["ffmpeg", "-v", "error", "-i", "input.wav", "-ac", "2",
                        "-ar", "44100", "-c:a", codec, path], cwd=root, check=True)
        run(root, "compile", path, "--output", "target.cdvp")
        run(root, "validate", "target.cdvp")
        run(root, "test-identity", "--input", path)
        run(root, "convert", path, "--profile", "target.cdvp", "--output", "converted.wav")
        assert (root / "converted.wav").stat().st_size > 48000 * 3
    run(root, "compile", corpus, "--output", "both.cdvp")
    report = subprocess.check_output([CDAT, "inspect", "both.cdvp"], cwd=root, text=True)
    assert "2 recordings" in report
    (root / "invalid.m4a").write_bytes(b"invalid audio")
    failed = subprocess.run([CDAT, "compile", "invalid.m4a", "--output", "bad.cdvp"], cwd=root)
    assert failed.returncode == 1 and not (root / "bad.cdvp").exists()
