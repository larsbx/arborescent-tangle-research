import unittest
from fractions import Fraction

from arborescent.ring_geodesics import (
    asep_detailed_balance, blocking_measure, gaussian_ring_polynomial,
    inversions, slide_words, slides,
)

SIZES = [(o, r) for o in range(6) for r in range(6)]
QS = (Fraction(1, 3), Fraction(1), Fraction(5, 2))


class AsepBlockingMeasure(unittest.TestCase):
    def test_inversion_enumerator_is_gaussian(self):
        for o, r in SIZES:
            coeffs = [0] * (o * r + 1)
            for w in slide_words(o, r):
                coeffs[inversions(w)] += 1
            self.assertEqual(tuple(coeffs), gaussian_ring_polynomial(o, r))

    def test_each_slide_lowers_inversions_by_one(self):  # Lean: inv_slide
        for o, r in SIZES:
            for w in slide_words(o, r):
                for v in slides(w):
                    self.assertEqual(inversions(v), inversions(w) - 1)

    def test_detailed_balance_and_normalization(self):
        for o, r in SIZES:
            for q in QS:
                self.assertTrue(asep_detailed_balance(o, r, q))
                self.assertEqual(sum(blocking_measure(o, r, q).values()), 1)

    def test_q_one_is_uniform_with_mean_or_over_two(self):
        for o, r in SIZES:
            mu = blocking_measure(o, r, Fraction(1))
            mean = sum(p * inversions(w) for w, p in mu.items())
            self.assertEqual(mean, Fraction(o * r, 2))

    def test_small_q_concentrates_on_sorted_form(self):
        mu = blocking_measure(3, 3, Fraction(1, 1000))
        self.assertGreater(mu["OOORRR"], Fraction(99, 100))

    def test_guards(self):
        with self.assertRaises(ValueError):
            blocking_measure(2, 2, Fraction(0))
        with self.assertRaises(ValueError):
            inversions("ORX")


if __name__ == "__main__":
    unittest.main()
