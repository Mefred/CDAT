import tempfile
from pathlib import Path
import unittest

from scipy.io import wavfile
import numpy as np
from listen import render


class Listening(unittest.TestCase):
    def test_reproducible_and_rejects_unaligned_trials(self):
        with tempfile.TemporaryDirectory() as folder:
            a, b = Path(folder)/"a.wav", Path(folder)/"b.wav"
            x = np.random.default_rng(42).normal(size=8000)
            wavfile.write(a, 16000, x)
            wavfile.write(b, 16000, -x)
            trial = [("A & B", a, b, a)]
            page = render(a, trial, 1, "<test>")
            self.assertEqual(page, render(a, trial, 1, "<test>"))
            self.assertIn("A &amp; B", page)
            self.assertIn("&lt;test&gt;", page)
            wavfile.write(b, 16000, x[:-1])
            with self.assertRaises(ValueError):
                render(a, trial, 1, "")


if __name__ == "__main__":
    unittest.main()
