/-!
# Three-valued reachability certificates

The bounded searches (`partial_moves`, `mixed_invariants`,
`presentation_class_bfs`; Python `arborescent.bounded_decision`) give one of
four outcomes for "is `t` reachable from `s` under the coded moves?":

| outcome | evidence | meaning |
|---|---|---|
| reached | a trace that replays | `Reach s t` (`replays_sound`) |
| excluded by invariant | `f s ≠ f t`, `f` preserved by every move | `¬ Reach s t` (`invariant_excludes`) |
| absent from a complete graph | a successor-closed set containing `s`, not `t` | `¬ Reach s t` (`closed_excludes`) |
| unresolved | a cutoff | nothing |

This is generic in the state type and step relation. Nothing here depends on
tangles, so the same theorems apply verbatim to traffic's absorption cutoffs
and isnad's refutation and abstention rules.
-/

namespace Arborescent.Certificate

variable {α β : Type}

/-- Reflexive–transitive closure of a step relation. -/
inductive Reach (step : α → α → Prop) : α → α → Prop
  | refl (a : α) : Reach step a a
  | tail {a b c : α} : Reach step a b → step b c → Reach step a c

theorem Reach.head {step : α → α → Prop} {a b c : α}
    (h : step a b) (r : Reach step b c) : Reach step a c := by
  induction r with
  | refl => exact .tail (.refl a) h
  | tail _ hs ih => exact .tail ih hs

/-- A trace (the states after `s`, in order) replays when each step is accepted
and it ends at `t`. -/
def Replays [DecidableEq α] (ok : α → α → Bool) : α → List α → α → Bool
  | s, [], t => decide (s = t)
  | s, x :: rest, t => ok s x && Replays ok x rest t

/-- **Positive certificates are sound** for any checker that accepts only steps. -/
theorem replays_sound [DecidableEq α] {step : α → α → Prop} {ok : α → α → Bool}
    (hok : ∀ a b, ok a b = true → step a b) :
    ∀ {s t : α} (l : List α), Replays ok s l t = true → Reach step s t
  | s, t, [], h => by
      simp only [Replays, decide_eq_true_eq] at h; subst h; exact .refl s
  | s, t, x :: rest, h => by
      simp only [Replays, Bool.and_eq_true] at h
      exact .head (hok s x h.1) (replays_sound hok rest h.2)

/-- An invariant is constant along every reachable pair. -/
theorem invariant_reach {step : α → α → Prop} (f : α → β)
    (hpres : ∀ a b, step a b → f a = f b) {s t : α} (r : Reach step s t) : f s = f t := by
  induction r with
  | refl => rfl
  | tail _ hs ih => exact ih.trans (hpres _ _ hs)

/-- **Necessary invariants refute.** Unequal fingerprints exclude reachability.
Equal fingerprints prove nothing. -/
theorem invariant_excludes {step : α → α → Prop} (f : α → β)
    (hpres : ∀ a b, step a b → f a = f b) {s t : α} (h : f s ≠ f t) :
    ¬ Reach step s t :=
  fun r => h (invariant_reach f hpres r)

/-- Every state reachable from a member of a successor-closed set is a member. -/
theorem closed_reach {step : α → α → Prop} (S : α → Prop)
    (hclosed : ∀ a b, S a → step a b → S b) {s t : α} (hs : S s)
    (r : Reach step s t) : S t := by
  induction r with
  | refl => exact hs
  | tail _ hst ih => exact hclosed _ _ ih hst

/-- **A complete exploration refutes**: a successor-closed set containing `s`
but not `t`. A cutoff is not closed, so it refutes nothing. -/
theorem closed_excludes {step : α → α → Prop} (S : α → Prop)
    (hclosed : ∀ a b, S a → step a b → S b) {s t : α} (hs : S s) (ht : ¬ S t) :
    ¬ Reach step s t :=
  fun r => ht (closed_reach S hclosed hs r)

/-- An explicit finite list is closed when it holds every accepted successor
of each of its members, as a complete BFS guarantees. -/
theorem list_closed_excludes [DecidableEq α] {step : α → α → Prop}
    (succ : α → List α) (hsucc : ∀ a b, step a b → b ∈ succ a)
    (seen : List α) (hcl : ∀ a ∈ seen, ∀ b ∈ succ a, b ∈ seen)
    {s t : α} (hs : s ∈ seen) (ht : t ∉ seen) : ¬ Reach step s t :=
  closed_excludes (· ∈ seen) (fun a b ha hab => hcl a ha b (hsucc a b hab)) hs ht

/-- The four outcomes, in the order of the table above. -/
inductive Outcome where
  | reached | excludedByInvariant | absentFromCompleteGraph | unresolved
  deriving DecidableEq, Repr

end Arborescent.Certificate
