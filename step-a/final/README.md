# One-box criteria for a transfer-matrix gap in 4D Wilson lattice gauge theory, in Lean 4

`YMFinal.lean` states and proves the theorems for the Wilson theory itself. The partition function is written there as an integral over link variables, and no structural hypothesis is left. An outside reader should use `../release/`: it holds the same files as a Lake project that builds from a fresh clone, with a stricter check.

The command for this folder is

    LEAN_PROJECT=/path/to/project ./check_all.sh

where the project is a Lake project with Lean 4.33.1 and Mathlib v4.33.1 already built. It is only read. (The script that reads `LEAN_PROJECT` is `referee1/check_all_proposed.sh`; copy it over `check_all.sh` first. The older `check_all.sh` looks for the project in one fixed place.) It compiles eleven files in order into a new temporary folder, checks the axioms of the final theorems, prints a RESULT line and keeps a copy in `check_all.log`. Files that do not import each other are compiled side by side (`JOBS=1` runs one at a time).

- Lean 4.33.1, Mathlib v4.33.1.
- Axioms: `propext`, `Classical.choice`, `Quot.sound`. No `sorry`, no `native_decide`.

## Setting

- G is a compact second countable topological group, dU its Haar probability measure, rho : G -> U(N) a continuous unitary representation, and beta >= 0.
- Z(n0,n1,n2,n3) is the integral over all link variables of the periodic box of exp(-beta sum_p (1 - Re tr rho(U_p)/N)). There is one term for each plaquette. Any sides are allowed, including 1 and odd sides.
- **Weights.** For transverse sides w there is exactly one decreasing sequence x_1 >= x_2 >= ... >= 0 with finite sum and Z(T,w) = sum_i x_i^T for every T >= 1 (`weights_exist`, `weights_unique`). In Lean the numbering starts at 0.
- The nonzero x_i are the nonzero eigenvalues, with multiplicity, of the gauge-invariant transfer matrix. That identification is a short argument on paper (`../referee-definitions/REPORT.md`, M3). The Lean statements define x by the trace formula and do not name the operator.

**Prior art.** The one-box test is not new. Bhattacharjee et al., preprints.org 202611.1282 v4 (8 December 2026, not peer reviewed), Theorems 11 and 12, have it in four dimensions with threshold 1/4097; OpenAI's paper on the two-dimensional O(4) model has the method. We make no claim of novelty.

## Theorems

**The test at L:** 2 log Z(L,2L,2L,2L) - log Z(2L,2L,2L,2L) <= 1/46, at one integer L >= 1.

1. **Cubes** (`gap_of_one_box`, `tail_of_one_box`). The test at L gives, for every k and transverse sides (2^(k+1) L)^3:
   - x_i <= exp(-0.0109/L) x_1 for all i >= 2;
   - the sum over i >= 2 of (x_i/x_1)^T is at most 0.9891^(2^k)/90 for every T >= 2^k L.
2. **Other shapes** (`gap_all_shapes`, `tail_all_shapes`). The test at L gives:
   - the same ratio bound for all transverse sides that are at least 2L and within a factor 2 of each other;
   - for sides between 2^(k+1) L and 2^(k+3) L and T >= 2^(k+1) L, the sum over i >= 2 of (x_i/x_1)^T is at most 0.9891^(2^(k+1)).
3. **Test on two cubes** (`gap_of_two_cubes`). 16 log Z(L,L,L,L) - log Z(2L,2L,2L,2L) <= 1/46 implies the test at L (this step is inside the proof), so it gives all of the above. The Lean statement is the ratio bound on cubes.
4. **A different test, with q levels** (`gap_of_weak_test`). It allows up to q weights of nearly the same size. For q = 1 it implies the test at L = m; for q >= 2 neither test implies the other at the same size. Take q, m >= 1, B >= q + (q+1)^(q+1) - 1, A = (2q)^(q+1) 3 9^B (q+1)^(q+2) and A^6 eta < 1.
   - Test: for all w in {1,...,B}^3, e_(q+1) <= (2q)^(-(q+1)) eta Z(m,wm)^(q+1). Here e_(q+1) is the elementary symmetric function computed by Newton's recursion from Z(cm,wm), c = 1,...,q+1.
   - Conclusion: on transverse sides 2^k w m, for every k, x_i <= (A^6 eta)^(1/(qm)) x_1 for all i >= q+1. So at most q weights lie above that bound.
   - The constants are not those of the paper version (`../../cover-groups/COVER.md`, Theorem 3). For q = 2, B must be at least 28 and e_3/Z^3 below about 10^-187 (paper: 16 and 10^-116). For q = 1, at least 4 and 10^-35 (paper: 8 and 10^-56). A has an extra factor q+1 at equal B.
   - Only the ratio bound is stated in `YMFinal.lean`. The bound on the sum over i >= q+1, which the paper uses, is `tail_of_weak_test` in `../release/LatticeGap/Consequences.lean`.
5. **SU(N) and SU(2)** (`gap_SU`, `gap_SU2`). SU(N) with its defining representation and Haar measure satisfies every hypothesis, so the theorems apply to it.
6. **The hypothesis can hold** (`small_beta_gap`). For 0 <= beta <= 1/8832 the ratio bound with L = 1 holds on all cubes of side 2^(k+1), for every G and rho; the proof checks the test at L = 1. This is a tiny part of the strong coupling region, where a gap is classical.

## Not proved

- That the test holds, at any L, for any beta above 1/8832. For SU(2) at large beta this is the open problem.
- Anything about the continuum limit, or about changing beta with the size. Every statement is at one fixed beta, the same in all boxes.
- Transverse boxes whose sides differ by more than a factor 2, apart from those with all sides in one window [2^(k+1) L, 2^(k+3) L]. (There the ratio bound follows from the sum with T = 2^(k+1) L.) Sides below 2L are not covered either.
- An infinite-volume state, its uniqueness, or decay of correlations.
- That the test is necessary for a gap. For some groups it can fail although a gap is expected.

## Files

| File | Content |
|---|---|
| `YMFinal.lean` | definitions, weights, the join, final theorems |
| `Reorder.lean` | decreasing rearrangement of a summable sequence; uniqueness from power sums |
| `Shapes.lean` | from cubes to other shapes, for the abstract family |
| `SUN.lean` | SU(N) is a compact second countable group; its Haar measure |
| `../YMBox.lean`, `../transfer/` | trace formula for the Wilson action (`wilson_rect`) |
| `../threshold/YMThreshold.lean` | threshold 1/46 for the abstract family |
| `../weak-test/YMWeakBox.lean` | the test with q levels for the abstract family |
