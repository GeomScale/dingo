import unittest
import numpy as np
from dingo.utils import compute_copula


class TestCopula(unittest.TestCase):
    def test_copula_non_multiple_sample_count(self):
        rng = np.random.default_rng(0)
        for N in (1000, 1009, 15):
            x = rng.normal(size=N)
            c = compute_copula(x, -x, 10)
            self.assertAlmostEqual(c.sum(), 1.0, places=6)
            anti_diag = np.fliplr(c).trace()
            self.assertGreater(anti_diag, 0.65)
            self.assertLess(c[0, 0], 0.01)

    def test_copula_positive_correlation_non_multiple(self):
        x = np.arange(17, dtype=float)
        c = compute_copula(x, x, 5)
        self.assertAlmostEqual(c.sum(), 1.0, places=6)
        self.assertAlmostEqual(np.trace(c), 1.0, places=6)


if __name__ == "__main__":
    unittest.main()
