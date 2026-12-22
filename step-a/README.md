# Lean files for the lattice half

All files: Lean 4.33.1 with Mathlib; axioms `propext`, `Classical.choice`, `Quot.sound` only; no `sorry`. The definitions were compared with the Wilson measure of the construction by an internal referee (`referee-definitions/REPORT.md`).

| Folder or file | What it proves |
|---|---|
| `YMBox.lean` | Abstract doubling: if 16 log Z(L) - log Z(2L) <= 1/4096 for one cube, the test improves doubly exponentially along 2^k L |
| `transfer/` | For the Wilson action of any compact second countable group and any sides, Z is the sum of n-th powers of one nonnegative summable family, n = side in the chosen direction. Then `wilson_gap`: the theorem above for the Wilson theory |
| `threshold/` | Threshold 1/46 for an abstract family of boxes; the constant 4 in its key step is sharp |
| `weak-test/` | A test that allows q near-degenerate low levels, any q >= 1, abstract family. Its constants are much smaller than in the paper proof, so at the same size it is not weaker than the 1/46 test (q = 2: shapes up to 28, not 16) |

What the Wilson theorem says: at one fixed coupling, on the cubic tori of side 2^k L the ratio of the second to the first transfer weight per lattice step is at most 2^(-1/L), uniformly in k.
What it does not say: nothing about other box shapes, an infinite-volume Hamiltonian, different couplings or the continuum; and not that any box passes the test at weak coupling (it does pass at very strong coupling).
The one-box test is not new: see OpenAI's paper on the two-dimensional O(4) model, and Bhattacharjee et al., preprints.org 202611.1282 v4 (8 December 2026, not peer reviewed), which has it in four dimensions on the same pair of tori with threshold 1/4097.
