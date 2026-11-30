# Formal layer

Lean 4.34.1, core only (no Mathlib), pinned by sha256 in
[`toolchain.toml`](toolchain.toml), the same pin as `larsbx/isnad-graph-lab`.
Run the whole gate with `tools/verify.sh`. It installs Lean, builds, audits
axioms, checks that the vectors are fresh, and runs the Python conformance test.

| file | what is proved | scope |
|---|---|---|
| [`Arborescent/Gaussian.lean`](lean/Arborescent/Gaussian.lean) | `inv_slide`: one RO→OR slide lowers the inversion count by exactly one; `countP_words_inv`: words with `I = k` are counted by the Gaussian coefficient; `length_words`: `choose (o+r) r` words | general `o, r, k` (A4.10.1, A4.10.4) |
| [`Arborescent/Certificate.lean`](lean/Arborescent/Certificate.lean) | `replays_sound`, `invariant_excludes`, `closed_excludes`, `list_closed_excludes` | any state type and step relation; the soundness of `arborescent.bounded_decision` |
| [`Arborescent/Syntax.lean`](lean/Arborescent/Syntax.lean) | A1 recurrence = closed form, A1 values 12, 192, 4080, 99264; A2.1 orbits 9, 81, 1251, 26688, 669420; Burnside integrality | **finite**, by `decide` in the kernel: `n ≤ 6`, `m ≤ 3`; Lagrange inversion is not proved |
| [`Arborescent/Parallel.lean`](lean/Arborescent/Parallel.lean) | A4.10.5: the parallel (rule 184) sorting time equals `max_{d_k>0}(d_k + r − k)` | **finite**, by `decide`: every word with n ≤ 8; the general proof is prose |
| [`Audit.lean`](lean/Audit.lean) | every `Arborescent.*` theorem uses only `propext`, `Classical.choice`, `Quot.sound` (no `sorryAx`, no `native_decide`) | |
| [`Conformance.lean`](lean/Conformance.lean) | emits [`vectors/conformance.json`](vectors/conformance.json) from the Lean definitions | checked against Python by `tests/test_formal_vectors.py` |

The Lean `gc` uses the first-symbol recurrence
`G(o,r) = q^o G(o,r−1) + G(o−1,r)`. Python uses the last-symbol one
`G(o,r) = G(o,r−1) + q^r G(o−1,r)`. The vectors tie the two together for
`o, r ≤ 6`.

Nothing here is a topological statement; the scope notes of each A-series
document apply unchanged.
