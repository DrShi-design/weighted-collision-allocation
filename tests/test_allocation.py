"""Exhaustive small-budget comparison independent of the priority queue."""
import itertools
import math
import unittest

from allocation import allocate, bound, certificate, coefficients, fixed_budget


class AllocationTests(unittest.TestCase):
    def test_small_budgets(self):
        for b in ([0.08, 0.22, 0.0], [0.13, 0.08, 0.10], [0.35, 0.07, 0.03]):
            for tol in (.10, .14, .22):
                r = allocate(b, tol)
                final, before = certificate(b, r, tol)
                for total, expected in ((sum(r), final), (sum(r) - 1, before)):
                    if total < 3:
                        continue
                    candidates = ((i, j, total - i - j)
                                  for i, j in itertools.product(range(1, total), repeat=2)
                                  if i + j < total)
                    best = min(math.fsum(x / n for x, n in zip(b, v)) for v in candidates)
                    self.assertAlmostEqual(expected, best, places=14)

    def test_tie(self):
        self.assertEqual(allocate([1., 1.], 1.5), [2, 1])

    def test_fixed_budget(self):
        self.assertEqual(fixed_budget([0., 1., 1.], 6), [1, 3, 2])
        with self.assertRaises(ValueError):
            fixed_budget([1., 2.], 1)

    def test_no_split(self):
        self.assertEqual(allocate([0., 0.], .01), [1, 1])
        self.assertEqual(certificate([0., 0.], [1, 1], .01), (0., None))

    def test_absolute_defect(self):
        self.assertEqual(coefficients([3., -1.], [-.5, .125]), [.25, .0625])

    def test_invalid_cases(self):
        for args in [([], .1), ([-1], .2), ([.1], 0), ([.1], math.nan),
                     ([math.inf], .1), ([1.], .3, [0.])]:
            with self.assertRaises(ValueError):
                allocate(*args)
        with self.assertRaises(ValueError):
            coefficients([1., -1.], [.1, .2])
        with self.assertRaises(ValueError):
            certificate([1., 1.], [3, 2], 1.)
        with self.assertRaises(ValueError):
            bound([.5], [0])


if __name__ == "__main__":
    unittest.main()

