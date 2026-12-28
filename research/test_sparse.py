import unittest
import numpy as np
from spectral_fit import align, analyze, apply, fit, support, BINS, RATE


class Calibration(unittest.TestCase):
    def test_support_and_recovery(self):
        a = np.random.default_rng(2).uniform(0.1, 1, size=(BINS, 40))
        scale = np.linspace(0.8, 1.2, BINS)[:, None]
        w = fit(a, a*scale, support(1, 1), steps=2, penalty=0)
        np.testing.assert_allclose(w @ a, a*scale)
        self.assertEqual(w.nnz, BINS)
        mask = support(0.96, 1.04)
        self.assertTrue(mask.any(axis=1).all())
        self.assertLess(mask.mean(), 0.1)
        w = fit(a, a*scale, mask, steps=4)
        self.assertTrue((w.data >= 0).all())
        self.assertFalse(w.toarray()[~mask].any())

    def test_identity_and_alignment(self):
        x = np.random.default_rng(1).normal(size=RATE)
        a = analyze(x)[1]
        left, right = align(a, a)
        np.testing.assert_array_equal(left, right)
        w = fit(a, a, support(1, 1), steps=1, penalty=0)
        np.testing.assert_allclose(apply(w,x), x, atol=1e-10)


if __name__ == "__main__":
    unittest.main()
