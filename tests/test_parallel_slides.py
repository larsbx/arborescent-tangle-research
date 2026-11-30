import unittest
from itertools import product

from arborescent.ring_geodesics import (
    inversions, parallel_slide, parallel_sort_time, parallel_sort_time_formula, slides,
)

WORDS = ["".join(w) for n in range(13) for w in product("OR", repeat=n)]


class ParallelSlides(unittest.TestCase):
    def test_parallel_step_fires_exactly_the_RO_pairs(self):
        for w in WORDS:
            v = parallel_slide(w)
            fired = w.count("RO")
            self.assertEqual(inversions(v), inversions(w) - fired)
            self.assertEqual(sorted(v), sorted(w))
            if fired == 1:
                self.assertIn(v, slides(w))

    def test_closed_form_equals_simulation(self):  # A4.10.5, all words n <= 12
        for w in WORDS:
            self.assertEqual(parallel_sort_time(w), parallel_sort_time_formula(w), w)

    def test_bounds_between_max_displacement_and_sequential_distance(self):
        for w in WORDS:
            t, n = parallel_sort_time(w), len(w)
            rings = [i for i, c in enumerate(w) if c == "R"][::-1]
            d = [n - k - p for k, p in enumerate(rings, 1)]
            self.assertLessEqual(max(d, default=0), t)
            self.assertLessEqual(t, inversions(w))

    def test_extremes(self):
        # Fully reversed R^r O^o: every ring travels o, the last one waits r-1 rounds.
        for o in range(1, 7):
            for r in range(1, 7):
                self.assertEqual(parallel_sort_time("R" * r + "O" * o), o + r - 1)
        self.assertEqual(parallel_sort_time("OORR"), 0)

    def test_guards(self):
        with self.assertRaises(ValueError):
            parallel_slide("RX")


if __name__ == "__main__":
    unittest.main()
