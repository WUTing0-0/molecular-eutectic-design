import unittest
import numpy as np
from equilibrium import (
    intervals,
    saturation,
    saturation_range,
    stable_spans,
    sle_intervals,
)


class TestThermo(unittest.TestCase):
    def test_cap(self):
        self.assertEqual(saturation(330, 300, 14000), 1.0)
        lo, hi = saturation_range(280, 300, 14000)
        self.assertLess(lo, saturation(280, 300, 14000))
        self.assertGreater(hi, saturation(280, 300, 14000))

    def test_crossings(self):
        np.testing.assert_allclose(
            intervals([0, 1, 2, 3], [-1, 1, 1, -1]), [[0, 0.5], [2.5, 3]]
        )

    def test_sle(self):
        x = np.linspace(0.0001, 0.9999, 2001)
        np.testing.assert_allclose(
            sle_intervals(x, np.zeros((len(x), 2)), np.log([0.75, 0.6])),
            [[0.4, 0.75]],
            atol=1e-6,
        )

    def test_hull(self):
        x = np.linspace(0, 1, 101)
        g = np.zeros_like(x)
        y = x[1:-1]
        g[1:-1] = y * np.log(y) + (1 - y) * np.log1p(-y)
        self.assertEqual(stable_spans(x, g, [0.0, 0.0]), [(0.0, 1.0)])
        self.assertEqual(len(stable_spans(x, g + 3 * x * (1 - x), [0.0, 0.0])), 2)
        self.assertEqual(stable_spans(x, g, [-5.0, -5.0]), [])


if __name__ == "__main__":
    unittest.main()
