# A4.10 — Gaussian-binomial rank and exact geodesics in the formal ring-slide graph

**Status:** an exact enumerative and algorithmic theorem on the
**restricted A4.1 formal ring-position calculus**, not an isotopy theorem,
a general R± implementation, or a quotient of the full tangle category.

## Motivation and scope

The corrected Bonahon–Siebenmann source (§12.4, printed p.155)
**relocates** a signed ±2—±1—±2 ring subtree; §12.5, printed
pp.157–158, separately introduces the **lossy** ring-numbered
abbreviated representation. Our A4.1 model conservatively formalizes
only adjacent swaps of a strict ring cap stem R and an ordinary
nonanchor bond O at the same zero-sector base.

Primary source:
https://dornsife.usc.edu/francis-bonahon/wp-content/uploads/sites/205/2023/06/BonSieb-compressed.pdf

A4.2/A4.3 established a terminating normal form for this **formal**
rewrite, and A4.6 combined it with the source F1/F2 V4 action.
A4.7/A4.9 extended **partial** formal search to strict F3′
without a complete normal form. A4.10 returns to the precise A4.1
subsystem and derives the **entire shortest-path and distance-rank
distribution**, rather than only its orbit cardinality.

## Theorem A4.10.1 — Gaussian-binomial inversion enumerator

Fix a rooted zero-sector base with `o≥0` ordered ordinary
attachments O and `r≥0` indistinguishable strictly recognized
ring cap stems R (both sequences internally ordered as stored).
The rooted cyclic anchor is fixed, and only adjacent
`RO ↔ OR` interchanges are allowed; `RR` and `OO` are not moves.

For each interleaving word `w`, define

```text
I(w) = # {(i,j) : i<j, w_i=R, w_j=O}.
```

This is exactly its A4.2 shortest distance **to the sorted stable
normal form `O^o R^r`**. The exact rank-generating polynomial is

```text
G_(o,r)(q) = sum_interleavings q^I(w)
           = [o+r choose r]_q.
```

Here the right-hand side is the **Gaussian binomial polynomial**,
not the ordinary binomial count. It obeys the exact recurrence

```text
G_(o,0)=G_(0,r)=1
G_(o,r)=G_(o,r-1) + q^r G_(o-1,r)
```

for positive o and r.

**Proof.** Every legal adjacent `RO→OR` step removes exactly one
R-before-O inversion, so the A4.2 bubble sort realizes a path of
length `I(w)`. Any path to the sorted form must change the
inversion count by `I(w)), with each step changing it by at most
one; hence the distance is minimal.

To enumerate the words, partition them according to their last
symbol. A word ending R contributes the same inversion count as
its prefix of o O's and r−1 R's, giving `G(o,r−1)`. A word
ending O has exactly r inversions contributed by that final
ordinary bond after all r rings; its prefix contains o−1 O's and
r R's, giving `q^r G(o−1,r)`. This proves the recurrence. □

At q=1 the polynomial specializes to the ordinary orbit
cardinality `binom(o+r,r)`. Its degree is or, and its coefficients
are symmetric: reversing a binary word while exchanging the
initial/final sorted positions sends `I → or−I`. In particular
the maximum normal-form distance is or.

## Theorem A4.10.2 — bounded-valence path rank distribution

Consider A3.2/A4.1's k-base path with k≥2. The rooted cyclic
attachments at either endpoint admit one ordinary nonanchor
bond and one ring cap, giving `G_(1,1)=1+q`.
Each interior degree-four base has two ordinary nonanchor bonds
and one cap, giving `G_(2,1)=1+q+q²`.

The attachment bases are independent under the strict *formal*
slides (no cap moves between bases). Thus the full distance
distribution to the common formal stable-normal representative is

```text
H_k(q) = (1+q)^2 (1+q+q²)^(k-2).
```

**Proof.** The global inversion statistic is the sum of each
base's local inversion counts, and every permitted move acts at
exactly one base. Therefore the generating polynomial factors
as the product of local `G(o,r)` polynomials. □

At q=1,

```text
H_k(1) = 4*3^(k-2),
```

recovering (and refining) the A4.1 full formal-orbit count.
The polynomial is palindromic of degree `2k-2` and gives
**the number of formal presentations at every exact distance**
to the common stable normal form. For example,

```text
H_2(q) = 1+2q+q²
H_3(q) = 1+3q+4q²+3q³+q⁴
```

These are formal presentation counts, *not isotopy strata*.

## Theorem A4.10.3 — shortest path between arbitrary supported states

Let U and V be two **same-index, same-bond, same-V4-label**
rooted presentations with identical cap stems and their order,
identical ordinary bond subsequences at every affected base,
identical entire nonbase vertices, and identical zero angular
sectors at every affected base. They may differ only in the
**interleaving** of R and O incident bonds. Both are cyclically
aligned toward the same marked free root before comparison.

For ring stem `R_j` in its fixed order at a base, let
`b_U(j)` and `b_V(j)` denote the number of ordinary bonds
preceding it in U and V respectively. Then

```text
d_formal(U,V) = sum_bases sum_j |b_U(j)-b_V(j)|.
```

**Proof (lower bound).** An allowed adjacent interchange moves
one indexed ring stem past exactly one ordinary bond. It changes
exactly one integer `b(j)` by ±1. Hence at least the displayed
L¹ distance many steps are required.

**Proof (construction).** Scan each target anchored local list
from left to right. If the next stored bond differs from the
target bond, find that target bond farther right and successively
move it left through the intervening bonds. Preservation of
both relative subsequences ensures every crossed bond is of
the opposite R/O type, so every interchange is legal.
After each settled prefix, continue to the next target slot.
All bases can be treated independently because the moves
preserve the underlying incidence tree. No ring/ordinary pair
crosses more than necessary, so the constructed path performs
exactly the displayed L¹ distance. □

Implementation `formal_slide_geodesic` returns a
`FormalSlideGeodesic` certificate containing the source and
target rooted cyclic alignments (presentation-isomorphism steps,
**not** slides), the exact integer minimal distance, and a
replayable sequence of typed A4.1 `RingSlide` moves. Its verifier
checks both alignments, replays every formal step, and recomputes
the independent L¹ lower bound.

Inputs that differ by vertex indices, internal bond names,
nonbase weights, boundary V4 labels, ring sign/multiplicities
or ordinary branch order **fail closed**, since this theorem
concerns the explicit fixed-index strict ring-slide graph.
A4.9 separately treats **presentation-isomorphism classes**
and does not silently conflate them with typed ring slides.

## A4.10.4 — the slide graph is a two-species exclusion process (prior art)

Read R as a particle and O as a hole. Then one base's formal slide graph
is the state space of the **asymmetric simple exclusion process (ASEP)**
on `o+r` sites with closed ends and `r` particles. The sorting slide
`RO → OR` is a particle hop to the right; its inverse is a hop to the left.

**Proposition.** Fix `q > 0`. Let R hop right across an O at rate 1 and
left at rate q. Then

```text
mu_q(w) = q^I(w) / [o+r choose r]_q
```

is reversible. The slide graph is connected (A4.2), so `mu_q` is the
unique stationary law.

**Proof.** Each slide `w → w'` lowers `I` by exactly one (Lean:
`Arborescent.inv_slide`). Hence `mu_q(w)·1 = mu_q(w')·q`, which is detailed
balance. The normalizer is `Σ_w q^I(w)`, which equals the Gaussian binomial
by A4.10.1 (Lean: `Arborescent.countP_words_inv`). □

`mu_q` is the finite form of the ASEP **blocking measure**. For `q < 1`
it concentrates on the sorted normal form `O^o R^r`, and at `q = 1` it is
uniform with mean distance `or/2`.

**Novelty: none for the identity.** The q-binomial as the inversion
enumerator of a two-letter multiset is classical (MacMahon; Stanley,
*EC1*, Prop. 1.7.1). Its role as the reversible-measure normalizer of
closed-boundary ASEP is also classical (blocking measures: Liggett 1976;
the finite segment and its `U_q(sl_2)` symmetry: Sandow–Schütz 1994). The
contribution here is only the *identification*: the A4.1 formal ring-slide
calculus at one base is exactly this process. Bibliographic details have
not been re-checked against the originals in this session.

**Bridge to `larsbx/traffic-theory-research`.** Firing every RO pair at
once is well defined, because two RO pairs cannot overlap. That parallel
update is elementary CA rule 184, i.e. one lane of CLASSIC BML with closed
ends instead of a cycle. The traffic repository's single-lane queue-release
results (e.g. the protected-queue note and `Delay.lean`) are therefore
candidate bounds on the **parallel** sorting time. A4.10.3 gives only the
**sequential** distance. Transferring them needs a closed-ends variant;
this is open.

Executable check: `arborescent.ring_geodesics.blocking_measure` and
`asep_detailed_balance` (exact rationals); `tests/test_asep_blocking.py`.

## A4.10.5 — parallel slides (rule 184): exact sorting time

Fire **every** `RO → OR` pair in the same round. This is well defined because two RO
pairs never overlap, and it is elementary CA rule 184 on a segment with closed ends.
Number the rings `k = 1..r` from the right. Ring k must end at position `f_k = n − k`
(0-based) and starts at `p_k`, so its displacement is `d_k = f_k − p_k ≥ 0`. The
sequential distance is `I(w) = Σ_k d_k` (A4.10.1).

**Theorem A4.10.5.** The number of parallel rounds to the sorted form is

```text
T(w) = max { d_k + r − k : d_k > 0 }      (T = 0 if w is sorted).
```

Equivalently, `τ_k = max(d_k, τ_{k−1} + 1)` for displaced rings and `T = τ_r`: each ring
arrives one round after the ring in front, or as soon as its own distance allows. In
particular `max_k d_k ≤ T(w) ≤ I(w)`, and `T(R^r O^o) = o + r − 1`.

**Proof.** Rings keep their order. A ring that is home (`d_k = 0`) never moves, and then
so are all rings to its right, so the home rings are exactly `k = 1..z` for some z. Put
`τ_k = 0` for `k ≤ z`, and `τ_k = max(d_k, τ_{k−1} + 1)` for `k > z` (with `τ_z = 0`, or
`−∞` when z = 0). Unrolled, `τ_r = max_{k>z} (d_k + r − k)`.

*Lower bound: ring k makes its last move at time `t_k ≥ τ_k`.* A ring moves at most one
cell per round, so `t_k ≥ d_k`. Let `k > z+1`, so ring k−1 is displaced. Ring k−1's last
move goes from `f_{k−1} − 1 = f_k` into `f_{k−1}` in round `t_{k−1}`. So cell `f_k` is
occupied at time `t_{k−1} − 1`, and ring k (which stays left of ring k−1) can enter it no
earlier than round `t_{k−1} + 1`. Induction gives `t_k ≥ τ_k`.

*Upper bound: envelope.* Write `x_k(s)` for ring k's position after s rounds. We show
`x_k(s) ≥ f_k − max(0, τ_k − s)` by induction on k, and for each k on s. At s = 0 it holds
because `τ_k ≥ d_k`. Suppose it holds at s with `x_k(s) < f_k`.
- If the inequality is strict, then `x_k(s+1) ≥ x_k(s)` keeps it.
- If it is an equality, ring k must move. The cell ahead, `x_k(s) + 1 ≤ f_k`, lies inside
  the segment, and only ring k−1 could occupy it.
- For k = 1 there is no such ring.
- Otherwise the envelope for k−1 and `τ_{k−1} ≤ τ_k − 1` give
  `x_{k−1}(s) ≥ f_{k−1} − (τ_k − s − 1) = x_k(s) + 2`.
- So the cell is empty, ring k moves, and the bound holds at s+1. □

Hence every ring is home by round `τ_r`, and the lower bound shows that no earlier round
works. The mechanism is the queue release of `larsbx/traffic-theory-research`: once the
queue is jammed, each car starts one round after the car in front.

**Checks.** `parallel_sort_time` (simulation) equals `parallel_sort_time_formula` on every
word with n ≤ 12 (`tests/test_parallel_slides.py`), and on every word with n ≤ 16 (131,071
words) in a one-off run. **Lean:** `Arborescent.Parallel.formula_eq_sortTime` kernel-checks
the formula against the executable `pstep` on every word with n ≤ 8 (`decide`). The general
Lean proof of the envelope argument is open.

## Independent exhaustive verification

The standard-library implementation
`arborescent/ring_geodesics.py` computes Gaussian-binomial
coefficients by the displayed exact integer recurrence.

`tests/test_ring_geodesics.py` compares:

1. The Gaussian polynomial coefficients to exhaustive concrete
   A3.2 corolla interleavings, computing the **actual**
   A4.2 inversion count at each presentation;
2. The complete A4.1 BFS orbit on bounded-valence k-paths
   (k=2..6, both signs) to the entire coefficient vector
   of `(1+q)^2(1+q+q²)^(k−2)`;
3. The returned geodesic's length to the **independent shortest
   distance computed by A4.1 BFS** for multiple corolla and
   bounded-valence path families, and all ordered pairs of
   4-free-leg/two-cap presentations;
4. Rooted cyclic slot rotations at source/target (zero-cost
   presentation isomorphism, not a ring move); and
5. Strict invalid-input guards, including changed ring sign,
   cap count, bond naming, sector data and integer arguments.

Reproduce:

```sh
python -m unittest discover -s tests -v
```

## Topological boundary

A4.10 is a precise metric theorem for a **restricted formal
presentation calculus**. It does not independently establish
that its adjacent ring slides are actual source-valid R± tangle
isotopies. It adds no general F3′, exceptional adjacent-ring
normalization, true W/S/P/N canonicality or independent
three-dimensional Conway/plumbing proof. Therefore neither its
Gaussian-binomial coefficients nor geodesics enumerate or
certify ambient-isotopy classes of tangles. The full
topological acceptance remains open in issue #16.
