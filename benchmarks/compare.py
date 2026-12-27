"""Compare release CLI builds with the same profile and synthetic input."""
from array import array
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import wave

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests/live"))
from check import vowel


def generate(path, pitch, seconds):
    with wave.open(str(path), "wb") as f:
        f.setparams((1, 2, 48000, 0, "NONE", ""))
        samples = array("h", (int(v * 32768) for v in vowel(48000, pitch)))
        f.writeframes(samples.tobytes() * seconds)


def run(folder, before, after):
    generate(folder / "target.wav", 160, 1)
    generate(folder / "source.wav", 125, 10)
    subprocess.run([before, "compile", "target.wav", "--output", "voice.cdvp"],
                   cwd=folder, check=True)
    for binary, name in [(before, "before.wav"), (after, "after.wav")]:
        print(binary, flush=True)
        subprocess.run([binary, "convert", "source.wav", "--output", name,
                        "--profile", "voice.cdvp"], cwd=folder, check=True)
        for _ in range(3):
            subprocess.run([binary, "benchmark", "--input", "source.wav",
                            "--profile", "voice.cdvp"], cwd=folder, check=True)
    if (folder / "before.wav").read_bytes() != (folder / "after.wav").read_bytes():
        raise SystemExit("Converted audio differs")


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        run(Path(tmp), *(Path(arg).resolve() for arg in sys.argv[1:]))
