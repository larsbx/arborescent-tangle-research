import Arborescent.Gaussian

/-!
# A4.10.5: parallel slides (rule 184), finite kernel check

`pstep` fires every `RO → OR` at once. `sortTime` iterates it to the sorted word.
`formula` is `max_{d_k > 0} (d_k + r − k)`, with the rings numbered from the right
(`docs/formal-ring-geodesics-a4-10.md`). The general proof is in prose; here the kernel
checks agreement on every word of length ≤ 8 (`decide`, no native code).
-/

namespace Arborescent.Parallel

open Arborescent

/-- One parallel round: an `R` with `O` ahead moves, and the `O` takes its place. -/
def pstep : List Sym → List Sym
  | .r :: .o :: w => .o :: .r :: pstep w
  | x :: w => x :: pstep w
  | [] => []

def sorted (w : List Sym) : List Sym :=
  List.replicate (w.count .o) .o ++ List.replicate (w.count .r) .r

/-- Rounds until sorted, with fuel `w.length ^ 2 + 1` (more than enough). -/
def sortTimeFuel : Nat → List Sym → Nat
  | 0, _ => 0
  | f + 1, w => if w = sorted w then 0 else sortTimeFuel f (pstep w) + 1

def sortTime (w : List Sym) : Nat := sortTimeFuel (w.length ^ 2 + 1) w

/-- `max_{d_k > 0} (d_k + r − k)`: ring positions read right to left. -/
def formula (w : List Sym) : Nat :=
  let n := w.length
  let rings := ((List.range n).filter (fun i => w.getD i .o == .r)).reverse
  let r := rings.length
  (List.range r).foldl (fun acc k =>
    let d := n - (k + 1) - rings.getD k 0
    if d > 0 then max acc (d + r - (k + 1)) else acc) 0

def words : Nat → List (List Sym)
  | 0 => [[]]
  | n + 1 => (words n).flatMap fun w => [.o :: w, .r :: w]

/-- The check as one Boolean, so the kernel evaluates it directly. -/
def agreeUpTo (m : Nat) : Bool :=
  (List.range (m + 1)).all fun n => (words n).all fun w => sortTime w == formula w

set_option maxRecDepth 100000 in
theorem agree_upTo_eight : agreeUpTo 8 = true := by decide

theorem formula_eq_sortTime {n : Nat} (hn : n ≤ 8) {w : List Sym} (hw : w ∈ words n) :
    sortTime w = formula w := by
  have h := agree_upTo_eight
  simp only [agreeUpTo, List.all_eq_true, List.mem_range, beq_iff_eq] at h
  exact h n (by omega) w hw

theorem reversed_time : sortTime [.r, .r, .r, .o, .o, .o, .o] = 6 := by decide

end Arborescent.Parallel
