import csv
from io import StringIO
import unittest
from unittest.mock import patch

import numpy as np

from verify import RATE, score, segments


class Verification(unittest.TestCase):
    def test_odd_even_and_direction(self):
        a = np.tile([0.1, -0.1], 4 * RATE)
        b = np.tile([0.2, -0.2], 4 * RATE)

        def encode(x):
            return np.array([3., 0.]) if x.max() < 0.15 else np.array([0., 2.])

        csv_file = StringIO()
        with patch("verify.read", side_effect=[a, b, b, a]):
            score("ref", [("R", "src", "old", "new")], encode, csv_file)
        ref, src, old, new = list(csv.DictReader(csv_file.getvalue().splitlines()))
        self.assertEqual(ref["cos_odd_even"], "1.0")
        self.assertEqual(src["cos_target"], "0.0")
        self.assertEqual(old["cos_source"], "1.0")
        self.assertEqual(new["cos_target"], "1.0")
        self.assertEqual(new["cos_source"], "0.0")

    def test_other_passage_is_scored_independently(self):
        a = np.tile([0.1, -0.1], 2 * RATE)
        b = np.tile([0.2, -0.2], 2 * RATE)

        def encode(x):
            return np.array([1., 0.]) if x.max() < 0.15 else np.array([0., 1.])

        trial = [("R", "src", "old", "new")]
        csv_file = StringIO()
        with patch("verify.read", side_effect=[a, b, b, a, a]):
            score("ref", trial, encode, csv_file, [("R", "other")])
        _, src, old, new = list(csv.DictReader(csv_file.getvalue().splitlines()))
        self.assertEqual(src["cos_source_other_text"], "0.0")
        self.assertEqual(old["cos_source"], "1.0")
        self.assertEqual(old["cos_source_other_text"], "0.0")
        self.assertEqual(new["cos_source_other_text"], "1.0")
        for invalid in [[("X", "other")], [("R", "one"), ("R", "two")]]:
            with self.assertRaises(ValueError):
                score("ref", trial, encode, csv_file, invalid)

    def test_no_undefined_scores(self):
        for x in [np.ones(RATE), np.zeros(4 * RATE), np.arange(5 * RATE)]:
            with self.assertRaises(ValueError):
                segments(x, lambda _: np.zeros(2))


if __name__ == "__main__":
    unittest.main()
