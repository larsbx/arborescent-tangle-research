import Arborescent.Parallel

/-! One-step word refinement; the list-to-index and fuel/formula links remain open. -/
namespace Arborescent.Parallel
open Arborescent

private def holes : List Sym → Nat
  | [] => 0
  | .o :: w => holes w + 1
  | .r :: w => holes w

def rearResiduals : List Sym → List Nat
  | [] => []
  | .o :: w => rearResiduals w
  | .r :: w => holes w :: rearResiduals w

def firstResidual : List Nat → Nat
  | [] => 0
  | x :: _ => x

def rearTick : List Nat → List Nat
  | [] => []
  | x :: xs => (if firstResidual xs < x then x - 1 else x) :: rearTick xs

private theorem firstResidual_le_holes : ∀ w : List Sym,
    firstResidual (rearResiduals w) ≤ holes w
  | [] => by decide
  | .o :: w => by
      have h := firstResidual_le_holes w
      simp only [rearResiduals, holes]
      omega
  | .r :: w => by simp [rearResiduals, firstResidual, holes]

private theorem holes_pstep : ∀ w : List Sym, holes (pstep w) = holes w
  | [] => rfl
  | [.r] => rfl
  | .o :: w => by simp [pstep, holes, holes_pstep w]
  | .r :: .o :: w => by simp [pstep, holes, holes_pstep w]
  | .r :: .r :: w => by
      change holes (pstep (.r :: w)) = holes (.r :: w)
      exact holes_pstep (.r :: w)

theorem rearResiduals_pstep : ∀ w : List Sym,
    rearResiduals (pstep w) = rearTick (rearResiduals w)
  | [] => rfl
  | [.r] => rfl
  | .o :: w => by
      simpa only [pstep, rearResiduals] using rearResiduals_pstep w
  | .r :: .o :: w => by
      have h := firstResidual_le_holes w
      have ht : firstResidual (rearResiduals w) < holes w + 1 := by omega
      simp [pstep, rearResiduals, holes, rearTick, ht, holes_pstep w,
        rearResiduals_pstep w]
  | .r :: .r :: w => by
      have hh := holes_pstep (.r :: w)
      have hr := rearResiduals_pstep (.r :: w)
      change holes (pstep (.r :: w)) :: rearResiduals (pstep (.r :: w)) =
        rearTick (rearResiduals (.r :: .r :: w))
      rw [hh, hr]
      simp [rearResiduals, holes, rearTick, firstResidual]

end Arborescent.Parallel
