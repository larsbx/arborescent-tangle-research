/-!
# A4.10 in Lean: inversions of ring-slide words and the Gaussian binomial

A base with `o` ordinary bonds `O` and `r` ring stems `R` is a word over
`{O, R}`. The only moves are the adjacent swaps `RO ↔ OR`. The statistic
`inv w = #{i < j | wᵢ = R, wⱼ = O}` is the distance to the sorted form
`Oᵒ Rʳ`. This file proves:

* `inv_slide`: one slide `RO → OR` lowers `inv` by exactly one. So the
  bubble sort is a geodesic (`docs/formal-ring-geodesics-a4-10.md`). It is
  also the detailed-balance identity behind the ASEP blocking measure
  `μ(w) ∝ qᶦⁿᵛ⁽ʷ⁾`.
* `countP_words_inv`: the number of words with `inv w = k` is the
  coefficient `gc o r k`. `gc` is defined by the first-symbol Gaussian
  recurrence `G(o,r) = qᵒ G(o,r−1) + G(o−1,r)`.
* `length_words`: there are `choose (o + r) r` words, so `q = 1` gives the
  ordinary orbit count.

The Python module uses the other, last-symbol recurrence. The two are tied
together on a finite range by `formal/vectors/conformance.json`.
-/

namespace Arborescent

inductive Sym where
  | o | r
  deriving DecidableEq, Repr

/-- R-before-O inversions. -/
def inv : List Sym → Nat
  | [] => 0
  | .r :: w => inv w + w.count .o
  | .o :: w => inv w

/-- Every word with exactly `o` letters `O` and `r` letters `R`, by first letter. -/
def words : Nat → Nat → List (List Sym)
  | 0, 0 => [[]]
  | o + 1, 0 => (words o 0).map (.o :: ·)
  | 0, r + 1 => (words 0 r).map (.r :: ·)
  | o + 1, r + 1 => (words (o + 1) r).map (.r :: ·) ++ (words o (r + 1)).map (.o :: ·)
termination_by o r => o + r

/-- `[qᵏ]` of the Gaussian binomial `[o+r choose r]_q`, first-symbol recurrence. -/
def gc : Nat → Nat → Nat → Nat
  | 0, 0, k => if k = 0 then 1 else 0
  | o + 1, 0, k => gc o 0 k
  | 0, r + 1, k => gc 0 r k
  | o + 1, r + 1, k =>
      (if o + 1 ≤ k then gc (o + 1) r (k - (o + 1)) else 0) + gc o (r + 1) k
termination_by o r => o + r

/-- The coefficient list of `[o+r choose r]_q`, degree `o·r`. -/
def gaussPoly (o r : Nat) : List Nat := (List.range (o * r + 1)).map (gc o r)

/-! ## One slide moves the statistic by exactly one -/

theorem count_o_swap (pre post : List Sym) :
    (pre ++ .r :: .o :: post).count .o = (pre ++ .o :: .r :: post).count .o := by
  simp [List.count_append]

theorem inv_slide (pre post : List Sym) :
    inv (pre ++ .r :: .o :: post) = inv (pre ++ .o :: .r :: post) + 1 := by
  induction pre with
  | nil => simp [inv]; omega
  | cons x pre ih =>
      cases x
      · simp only [List.cons_append, inv]; exact ih
      · simp only [List.cons_append, inv]
        have := count_o_swap pre post
        omega

/-! ## Membership: letter counts -/

theorem count_o_of_mem : ∀ {o r : Nat} {w : List Sym}, w ∈ words o r → w.count .o = o
  | 0, 0, w, h => by simp [words] at h; subst h; rfl
  | o + 1, 0, w, h => by
      simp only [words, List.mem_map] at h
      obtain ⟨v, hv, rfl⟩ := h
      simp [count_o_of_mem hv]
  | 0, r + 1, w, h => by
      simp only [words, List.mem_map] at h
      obtain ⟨v, hv, rfl⟩ := h
      simp [count_o_of_mem hv]
  | o + 1, r + 1, w, h => by
      simp only [words, List.mem_append, List.mem_map] at h
      rcases h with ⟨v, hv, rfl⟩ | ⟨v, hv, rfl⟩
      · simp [count_o_of_mem hv]
      · simp [count_o_of_mem hv]
termination_by o r => o + r

/-! ## The enumerator -/

private theorem countP_r (l : List (List Sym)) (c k : Nat)
    (hc : ∀ w ∈ l, w.count .o = c) (f : Nat → Nat)
    (ih : l.countP (fun w => decide (inv w = k - c)) = f (k - c)) :
    (l.map (Sym.r :: ·)).countP (fun w => decide (inv w = k)) =
      if c ≤ k then f (k - c) else 0 := by
  rw [List.countP_map]
  split
  · rw [← ih]
    apply List.countP_congr
    intro w hw
    simp only [Function.comp, inv, hc w hw, decide_eq_true_eq]
    omega
  · rw [List.countP_eq_zero]
    intro w hw
    simp only [Function.comp, inv, hc w hw, decide_eq_true_eq]
    omega

private theorem countP_o (l : List (List Sym)) (k : Nat) :
    (l.map (Sym.o :: ·)).countP (fun w => decide (inv w = k)) =
      l.countP (fun w => decide (inv w = k)) := by
  rw [List.countP_map]; rfl

theorem countP_words_inv : ∀ (o r k : Nat),
    (words o r).countP (fun w => decide (inv w = k)) = gc o r k
  | 0, 0, k => by
      cases k <;> simp [words, gc, inv]
  | o + 1, 0, k => by
      rw [words, gc, countP_o]; exact countP_words_inv o 0 k
  | 0, r + 1, k => by
      rw [words, gc]
      have := countP_r (words 0 r) 0 k (fun w hw => count_o_of_mem hw) (gc 0 r)
        (countP_words_inv 0 r (k - 0))
      simpa using this
  | o + 1, r + 1, k => by
      rw [words, gc, List.countP_append, countP_o, countP_words_inv o (r + 1) k]
      rw [countP_r (words (o + 1) r) (o + 1) k (fun w hw => count_o_of_mem hw)
        (gc (o + 1) r) (countP_words_inv (o + 1) r (k - (o + 1)))]
termination_by o r => o + r

/-! ## q = 1 -/

def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

theorem choose_eq_zero_of_lt : ∀ {n k : Nat}, n < k → choose n k = 0
  | 0, _ + 1, _ => rfl
  | n + 1, k + 1, h => by
      simp only [choose, choose_eq_zero_of_lt (Nat.lt_of_succ_lt_succ h),
        choose_eq_zero_of_lt (Nat.lt_succ_of_lt (Nat.lt_of_succ_lt_succ h))]

theorem length_words : ∀ (o r : Nat), (words o r).length = choose (o + r) r
  | 0, 0 => by simp [words, choose]
  | o + 1, 0 => by simp [words, choose, length_words o 0]
  | 0, r + 1 => by
      rw [words, List.length_map, length_words 0 r]
      simp only [Nat.zero_add]
      rw [choose, choose_eq_zero_of_lt (Nat.lt_succ_self r), Nat.add_zero]
  | o + 1, r + 1 => by
      simp only [words, List.length_append, List.length_map, length_words (o + 1) r,
        length_words o (r + 1)]
      have h1 : o + 1 + (r + 1) = (o + 1 + r) + 1 := by omega
      have h2 : o + (r + 1) = o + 1 + r := by omega
      rw [h1, choose, h2, Nat.add_comm]
termination_by o r => o + r

end Arborescent
