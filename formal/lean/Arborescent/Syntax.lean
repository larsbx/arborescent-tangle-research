/-!
# A1 and A2.1 counts: recurrences and finite kernel checks

* `syntaxCounts m n`: the coefficients `a_0 … a_n` of `F = m + x(F² + F³)`
  (`weighted_trees.syntax_counts`).
* `closedCount n m = Σ_j (2n+j)! / ((n−j)! j! (n+j+1)!) · m^(n+j+1)`
  (`weighted_trees.syntax_count_closed`, the cycle lemma).
* `burnside m n`: the F1/F2 Burnside table
  `(raw, Fix even, Fix odd, Fix both, orbits)` (`flips.burnside_flip_counts`).

The general identity `syntaxCounts = closedCount` is Lagrange inversion; that
is *not* proved here. What is kernel-checked (`decide`, no native code) is
agreement for `n ≤ 6`, `m ≤ 3`, and the published values for `m = 2`.
-/

namespace Arborescent.Syntax

def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

/-- `Σ_{i<n} f i`. -/
def sumBelow (n : Nat) (f : Nat → Nat) : Nat := (List.range n).foldl (· + f ·) 0

/-- `[xⁿ] P²` and `[xⁿ] P³` from a coefficient list. -/
def sq (a : List Nat) (n : Nat) : Nat :=
  sumBelow (n + 1) fun i => a.getD i 0 * a.getD (n - i) 0
def cube (a : List Nat) (n : Nat) : Nat :=
  sumBelow (n + 1) fun i => sumBelow (n + 1 - i) fun j =>
    a.getD i 0 * a.getD j 0 * a.getD (n - i - j) 0

def syntaxCounts (m : Nat) : Nat → List Nat
  | 0 => [m]
  | n + 1 => let a := syntaxCounts m n; a ++ [sq a n + cube a n]

def countByArity (n j m : Nat) : Nat :=
  fact (2 * n + j) / (fact (n - j) * fact j * fact (n + j + 1)) * m ^ (n + j + 1)

def closedCount (n m : Nat) : Nat := sumBelow (n + 1) fun j => countByArity n j m

/-- The three fixed-point series E, O, G of A2.1, as coefficient lists. -/
def fixed (m : Nat) : Nat → List Nat × List Nat × List Nat
  | 0 => ([m], [m], [m])
  | n + 1 =>
      let (e, o, g) := fixed m n
      let raw := syntaxCounts m n
      let s := fun k => if k % 2 = 0 then raw.getD (k / 2) 0 else 0
      let conv := fun (l : List Nat) => sumBelow (n + 1) fun i => s i * l.getD (n - i) 0
      (e ++ [s n + conv o], o ++ [sq e n + cube e n], g ++ [s n + conv g])

/-- Rows `(raw, even, odd, both, orbits)` for sizes `0 … n`. -/
def burnside (m n : Nat) : List (Nat × Nat × Nat × Nat × Nat) :=
  let raw := syntaxCounts m n
  let (e, o, g) := fixed m n
  (List.range (n + 1)).map fun k =>
    let t := raw.getD k 0 + e.getD k 0 + o.getD k 0 + g.getD k 0
    (raw.getD k 0, e.getD k 0, o.getD k 0, g.getD k 0, t / 4)

/-! ## Kernel checks -/

theorem a1_values : syntaxCounts 2 4 = [2, 12, 192, 4080, 99264] := by decide

theorem a1_closed_agrees :
    ∀ m < 4, ∀ n < 7, (syntaxCounts m 6).getD n 0 = closedCount n m := by decide

theorem a21_orbits :
    (burnside 2 5).map (·.2.2.2.2) = [2, 9, 81, 1251, 26688, 669420] := by decide

theorem burnside_integral :
    ∀ m < 4, ∀ r ∈ burnside m 6, (r.1 + r.2.1 + r.2.2.1 + r.2.2.2.1) % 4 = 0 := by decide

end Arborescent.Syntax
