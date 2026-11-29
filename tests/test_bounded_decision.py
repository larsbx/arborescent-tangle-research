import unittest

from arborescent.bounded_decision import Outcome, Search, decide_bounded


class BoundedDecision(unittest.TestCase):
    def test_invariant_is_checked_before_any_search(self):
        def never():
            raise AssertionError("searched despite unequal invariants")
        d = decide_bounded("a", "b", never)
        self.assertEqual((d.outcome, d.examined, d.complete, d.witness),
                         (Outcome.EXCLUDED_BY_INVARIANT, 0, False, None))

    def test_four_outcomes(self):
        cases = {
            Outcome.REACHED: Search("trace", 5, False),
            Outcome.ABSENT_FROM_COMPLETE: Search(None, 7, True),
            Outcome.UNRESOLVED: Search(None, 9, False),
        }
        for outcome, found in cases.items():
            d = decide_bounded("k", "k", lambda f=found: f)
            self.assertEqual(d.outcome, outcome)
            self.assertEqual((d.examined, d.complete, d.witness),
                             (found.examined, found.complete, found.witness))

    def test_a_cutoff_is_never_negative(self):
        d = decide_bounded(1, 1, lambda: Search(None, 4096, False))
        self.assertIs(d.outcome, Outcome.UNRESOLVED)


if __name__ == "__main__":
    unittest.main()
