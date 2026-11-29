"""The Lean definitions (formal/lean) agree with the Python implementations.

formal/vectors/conformance.json is emitted by `lake exe conformance`;
tools/verify.sh fails if it is stale. This test needs no Lean.
"""
import json
import unittest
from math import comb
from pathlib import Path

from arborescent.flips import burnside_flip_counts
from arborescent.ring_geodesics import gaussian_ring_polynomial, path_rank_polynomial
from arborescent.weighted_trees import syntax_count_closed, syntax_counts

VECTORS = json.loads(
    (Path(__file__).parents[1] / "formal/vectors/conformance.json").read_text())


class FormalVectors(unittest.TestCase):
    def test_schema(self):
        self.assertEqual(VECTORS["schema"], "arborescent.formal.vectors.v1")

    def test_gaussian_first_vs_last_symbol_recurrence(self):
        for o, r, coeffs in VECTORS["gauss"]:
            self.assertEqual(tuple(coeffs), gaussian_ring_polynomial(o, r), (o, r))
        self.assertEqual(len(VECTORS["gauss"]), 49)

    def test_word_counts(self):
        for o, r, n in VECTORS["words"]:
            self.assertEqual(n, comb(o + r, r))

    def test_path_polynomials(self):
        for k, coeffs in VECTORS["path"]:
            self.assertEqual(tuple(coeffs), path_rank_polynomial(k))

    def test_syntax_counts_and_closed_form(self):
        for m, recurrence, closed in VECTORS["syntax"]:
            self.assertEqual(tuple(recurrence), syntax_counts(8, m))
            self.assertEqual(closed, [syntax_count_closed(n, m) for n in range(9)])

    def test_burnside_tables(self):
        for m, rows in VECTORS["burnside"]:
            self.assertEqual([tuple(r) for r in rows], list(burnside_flip_counts(7, m)))


if __name__ == "__main__":
    unittest.main()
