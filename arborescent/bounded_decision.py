"""Shared kernel for sound, incomplete reachability decisions.

Every bounded search in this package answers "is the target reachable
under the *coded* moves?" with exactly one of four outcomes. The Lean
soundness theorems are in formal/lean/Arborescent/Certificate.lean:

    REACHED                 replayable trace              replays_sound
    EXCLUDED_BY_INVARIANT   preserved invariant differs   invariant_excludes
    ABSENT_FROM_COMPLETE    closed exploration, no target list_closed_excludes
    UNRESOLVED              cutoff                        (licenses nothing)

The order is fixed: the invariant is compared BEFORE any search, and a
truncated search is never reported as a negative answer. Each caller
maps outcomes onto its own scoped status labels.
"""
from __future__ import annotations

from collections.abc import Callable, Hashable
from dataclasses import dataclass
from enum import Enum
from typing import Generic, TypeVar

W = TypeVar("W")


class Outcome(Enum):
    REACHED = "reached"
    EXCLUDED_BY_INVARIANT = "excluded_by_invariant"
    ABSENT_FROM_COMPLETE = "absent_from_complete_graph"
    UNRESOLVED = "unresolved"


@dataclass(frozen=True)
class Search(Generic[W]):
    """What a bounded exploration returns to the kernel."""
    witness: W | None
    examined: int
    complete: bool


@dataclass(frozen=True)
class BoundedDecision(Generic[W]):
    outcome: Outcome
    start_invariant: Hashable
    target_invariant: Hashable
    examined: int
    complete: bool
    witness: W | None


def decide_bounded(
    start_invariant: Hashable, target_invariant: Hashable,
    search: Callable[[], Search[W]],
) -> BoundedDecision[W]:
    """Invariant first; then search; a cutoff stays UNRESOLVED."""
    if start_invariant != target_invariant:
        return BoundedDecision(Outcome.EXCLUDED_BY_INVARIANT,
                               start_invariant, target_invariant, 0, False, None)
    found = search()
    outcome = (Outcome.REACHED if found.witness is not None
               else Outcome.ABSENT_FROM_COMPLETE if found.complete
               else Outcome.UNRESOLVED)
    return BoundedDecision(outcome, start_invariant, target_invariant,
                           found.examined, found.complete, found.witness)
