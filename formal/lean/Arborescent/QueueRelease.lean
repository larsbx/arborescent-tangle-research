import Lean

/-! General residual queue kernel for A4.10.5, indexed front first.
The word-to-index and fuel refinements are separate obligations. -/
namespace Arborescent.QueueRelease

def ahead (u : Nat → Nat) : Nat → Nat
  | 0 => 0
  | k + 1 => u k

def tick (u : Nat → Nat) (k : Nat) : Nat :=
  if ahead u k < u k then u k - 1 else u k

def remaining (d : Nat → Nat) : Nat → Nat → Nat
  | 0 => d
  | t + 1 => tick (remaining d t)

def deadline (d : Nat → Nat) : Nat → Nat
  | 0 => d 0
  | k + 1 => if d (k + 1) = 0 then 0 else max (d (k + 1)) (deadline d k + 1)

theorem tick_bounds (u : Nat → Nat) (k : Nat) :
    tick u k ≤ u k ∧ u k ≤ tick u k + 1 := by
  unfold tick
  split <;> omega

theorem tick_ordered (u : Nat → Nat) (h : ∀ k, u k ≤ u (k + 1)) :
    ∀ k, tick u k ≤ tick u (k + 1) := by
  intro k
  have hk := h k
  by_cases ha : ahead u k < u k <;>
    by_cases hb : u k < u (k + 1) <;>
    simp only [tick, ahead, ha, hb, if_true, if_false] <;> omega

theorem remaining_ordered (d : Nat → Nat) (h : ∀ k, d k ≤ d (k + 1)) (t : Nat) :
    ∀ k, remaining d t k ≤ remaining d t (k + 1) := by
  induction t with
  | zero => exact h
  | succ t ih => exact tick_ordered (remaining d t) ih

theorem remaining_bounds (d : Nat → Nat) (t k : Nat) :
    remaining d t k ≤ d k ∧ d k ≤ remaining d t k + t := by
  induction t with
  | zero => simp [remaining]
  | succ t ih =>
    have hb := tick_bounds (remaining d t) k
    change tick (remaining d t) k ≤ d k ∧ d k ≤ tick (remaining d t) k + (t + 1)
    omega

theorem deadline_ge (d : Nat → Nat) (k : Nat) : d k ≤ deadline d k := by
  cases k with
  | zero => exact Nat.le_refl _
  | succ k =>
    by_cases h : d (k + 1) = 0
    · simp [deadline, h]
    · simpa [deadline, h] using Nat.le_max_left (d (k + 1)) (deadline d k + 1)

theorem deadline_zero (d : Nat → Nat) (k : Nat) (h : d k = 0) :
    deadline d k = 0 := by
  cases k <;> simp [deadline, h]

theorem envelope (d : Nat → Nat) (t : Nat) :
    ∀ k, remaining d t k ≤ deadline d k - t := by
  induction t with
  | zero =>
    intro k
    simpa [remaining] using deadline_ge d k
  | succ t ih =>
    intro k
    cases k with
    | zero =>
      have h := ih 0
      change tick (remaining d t) 0 ≤ d 0 - (t + 1)
      change remaining d t 0 ≤ d 0 - t at h
      by_cases hm : 0 < remaining d t 0
      · simp only [tick, ahead, hm, if_true]
        omega
      · simp only [tick, ahead, hm, if_false]
        omega
    | succ k =>
      by_cases hz : d (k + 1) = 0
      · have h := (remaining_bounds d (t + 1) (k + 1)).1
        simp only [deadline, hz, if_true, Nat.zero_sub]
        omega
      · have hp := ih k
        have hc := ih (k + 1)
        have hr : deadline d k + 1 ≤ deadline d (k + 1) := by
          simpa [deadline, hz] using Nat.le_max_right (d (k + 1)) (deadline d k + 1)
        change tick (remaining d t) (k + 1) ≤ deadline d (k + 1) - (t + 1)
        by_cases hm : remaining d t k < remaining d t (k + 1)
        · simp only [tick, ahead, hm, if_true]
          omega
        · simp only [tick, ahead, hm, if_false]
          omega

theorem predecessor_zero (d : Nat → Nat) (ho : ∀ k, d k ≤ d (k + 1))
    (t k : Nat) (hz : remaining d (t + 1) (k + 1) = 0) :
    remaining d t k = 0 := by
  have h := remaining_ordered d ho t k
  change tick (remaining d t) (k + 1) = 0 at hz
  by_cases hm : remaining d t k < remaining d t (k + 1)
  · simp only [tick, ahead, hm, if_true] at hz
    omega
  · simp only [tick, ahead, hm, if_false] at hz
    omega

theorem deadline_le_of_zero (d : Nat → Nat) (ho : ∀ k, d k ≤ d (k + 1))
    (k t : Nat) (hz : remaining d t k = 0) : deadline d k ≤ t := by
  induction k generalizing t with
  | zero =>
    have h := (remaining_bounds d t 0).2
    change d 0 ≤ t
    omega
  | succ k ih =>
    by_cases hd : d (k + 1) = 0
    · simp [deadline, hd]
    · cases t with
      | zero =>
        change d (k + 1) = 0 at hz
        exact False.elim (hd hz)
      | succ t =>
        have hp := predecessor_zero d ho t k hz
        have hl := ih t hp
        have hs := (remaining_bounds d (t + 1) (k + 1)).2
        simp only [deadline, hd, if_false]
        omega

theorem completion_iff (d : Nat → Nat) (ho : ∀ k, d k ≤ d (k + 1))
    (k t : Nat) : remaining d t k = 0 ↔ deadline d k ≤ t := by
  constructor
  · exact deadline_le_of_zero d ho k t
  · intro h
    have he := envelope d t k
    omega

def serviceDeadline (b : Nat → Nat) : Nat → Nat
  | 0 => b 0
  | k + 1 => serviceDeadline b k + b (k + 1)

theorem release_bounds (a b : Nat → Nat)
    (hfront : 1 ≤ a 0 ∧ a 0 ≤ b 0)
    (hfollow : ∀ k, a k + 1 ≤ a (k + 1) ∧ a (k + 1) ≤ a k + b (k + 1)) :
    ∀ k, k + 1 ≤ a k ∧ a k ≤ serviceDeadline b k := by
  intro k
  induction k with
  | zero => simpa [serviceDeadline] using hfront
  | succ k ih =>
    have h := hfollow k
    change k + 1 + 1 ≤ a (k + 1) ∧ a (k + 1) ≤ serviceDeadline b k + b (k + 1)
    omega

end Arborescent.QueueRelease
