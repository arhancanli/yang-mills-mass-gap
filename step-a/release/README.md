# One-box criteria for a transfer-matrix gap in 4D Wilson lattice gauge theory, in Lean 4

This is a Lean 4 library about Wilson's lattice gauge theory on finite periodic boxes in four dimensions, for any compact second countable group, with SU(2) and SU(N) as special cases. It proves:

- **One box controls all larger boxes.** If a number computed from two partition functions is at most 1/46, then the transfer matrix has a gap on every larger box obtained by doubling. The bound is the same for all of these boxes.
- **A conditional ladder.** If doubling a box extends the range of couplings where the test passes by a fixed amount, then there is a gap at every coupling, with an explicit lower bound.

It does not show that the test passes at weak coupling, and it does not prove the assumption of the ladder. For SU(2) both are open. Nothing here is about the continuum. See "What is not proved".

## How to check it

Install [elan](https://github.com/leanprover/elan), then run in this folder:

    ./check.sh

| Step | What it does |
|---|---|
| words | the source files contain no `sorry`, `axiom`, `native_decide` or metaprogramming words |
| cache | `lake exe cache get` downloads the compiled Mathlib for the pinned revision |
| build | `lake build` compiles all files; an unfinished proof is an error |
| axioms | `scripts/CheckAxioms.lean` reads the compiled files. Every main theorem must be there, and every declaration must rest on `propext`, `Classical.choice` and `Quot.sound` only |
| kernel | `leanchecker`, which is part of Lean, sends every declaration of this library through the kernel again |
| planted | Lean must reject both false variants in `test/Planted.lean`, because the proof fails and not because of a misspelt name or a syntax error |

The last line is `RESULT OK` or `RESULT FAIL`, and the exit code is 0 only for OK. The full output is in `check.log`.

- **Versions.** Lean 4.33.1 and Mathlib v4.33.1. `lake-manifest.json` pins the revision of every dependency.
- **Disk.** About 8 GB for Mathlib and its cache, and 2.7 GB for Lean itself.
- **Time.** 2 h 48 min in our last run, without the download: 88 minutes for the build, 16 for the axioms, 53 for the kernel, 9 for the planted variants. An earlier run, with one file less, took 36 minutes. Both ran with two threads at low priority on a computer busy with other work, much busier the second time. We have not timed it on an idle one.
- **Memory.** Each file imports all of Mathlib, and one process can show up to 4.5 GB, most of it Mathlib files mapped from disk. If memory is short, set `LEAN_NUM_THREADS=2`; at most two files are then compiled at once.
- `./check.sh --no-cache` skips the download if the compiled Mathlib is already in `.lake/packages`.
- `test/test_check.sh` tests the check itself. It plants one defect at a time in a tiny project (a `sorry` in several disguises, a new axiom, a lost theorem, forged output lines, a proof hidden from the kernel, and others) and runs the same script. It needs only Lean.

**What the check cannot tell you.** `leanchecker` uses Lean's own kernel, so it is not an independent implementation. It detects declarations that reached the compiled files without passing the kernel. No program can check that the definitions mean what the text says: for that, read the next section.

### What we tested

On one computer (macOS, Apple silicon), 22 and 23 December 2026:

- **The whole check, from an empty build folder: `RESULT OK`** (`logs/full-check.log`). The compiled Mathlib of the pinned revision was already unpacked. The cache tool found it up to date.
- **The download, in an empty folder.** Lake cloned all dependencies at the pinned revisions, and the cache tool downloaded Mathlib's files (0.4 GB). One file failed on the first try and came on the second, so `check.sh` tries up to three times. Only a small part was unpacked there, 70 modules.
- **The planted defects: 38 runs, all as expected** (`logs/planted-defects.log`).

Not tested: unpacking all of Mathlib in a fresh clone and building on it there, Linux, Windows, and any other computer.

## Definitions to read

The statements rest on these definitions. All but the last three are in `LatticeGap/YMFinal.lean`, sections 1 and 2.

| Name | Meaning |
|---|---|
| `Site`, `next`, `Links` | sites of the periodic box with sides n0, ..., n3; the neighbour in direction mu, modulo the side; one group element for each site and direction |
| `plaquette` | U(x,mu) U(x+mu,nu) U(x+nu,mu)^-1 U(x,nu)^-1 |
| `wilsonAction` | beta times the sum over all sites and all pairs mu < nu of 1 - Re tr rho(U_p)/N |
| `Z` | the integral of exp(-action) over all links, with the product of the measure dU |
| `IsTransferWeights` | a decreasing sequence x_i >= 0 with finite sum such that Z(T,w) = sum_i x_i^T for every T >= 1. The indices start at 0 |
| `newton` | Newton's recursion for the elementary symmetric functions from power sums |
| `SU`, `SU.incl`, `SU.haar` (`SUN.lean`) | SU(N), its inclusion in U(N), its Haar measure with total mass 1 |
| `boxNumber`, `SU2Transport` (`YMLadder.lean`) | the number that is tested; the open assumption for SU(2) |
| `RangeTransport`, `Transport`, `OrbitTransport`, `boxSize` (`Ladder.lean`) | three forms of the assumption; the box used at a given coupling |

**Setting.** G is a compact second countable topological group with its Borel sets, dU a left invariant probability measure (so it is Haar measure), rho : G -> U(N) a continuous homomorphism, and beta >= 0. There is one term for each plaquette. The normalisation gives beta = 4/g^2 for SU(2) with its defining representation. Any sides are allowed, including 1 and odd sides. On a side of length 1 a link is a loop.

### The operator

Lean does not name the transfer operator. It defines the weights x_i by the trace formula and proves that there is exactly one such sequence for each transverse box (`weights_exist`, `weights_unique`). The link to the operator is the following argument on paper, which is not checked by Lean.

1. Let S be the action of one time slice. Take the kernel K(x,y) = e^(-S(x)/2) k(x,y) e^(-S(y)/2) on slice configurations, where k(x,y) is the integral over the time-like links between the two slices. K is continuous, symmetric and of positive type, and it does not change under gauge transformations of x or of y.
2. So its nonzero eigenvalues are those of the transfer operator on gauge-invariant functions, and the trace of its T-th power is Z(T,w) for every T >= 1 (Mercer's theorem gives the case T = 1).
3. By uniqueness, the nonzero x_i are these eigenvalues, with multiplicity.

## What is proved

**The test at L** is 2 log Z(L,2L,2L,2L) - log Z(2L,2L,2L,2L) <= 1/46, at one integer L >= 1. Below, x_1 >= x_2 >= ... are the weights; in Lean the first one is `x 0`.

1. **Cubes** (`gap_of_one_box`, `tail_of_one_box`). The test at L gives, for every k and transverse sides (2^(k+1) L)^3:
   - x_i <= exp(-0.0109/L) x_1 for all i >= 2;
   - the sum over i >= 2 of (x_i/x_1)^T is at most 0.9891^(2^k)/90 for every T >= 2^k L.
2. **Other shapes** (`gap_all_shapes`, `tail_all_shapes`, `gap_window`). The test at L gives:
   - the same ratio bound for all transverse sides that are at least 2L and within a factor 2 of each other, and for all sides between 2^(k+1) L and 2^(k+3) L;
   - for sides between 2^(k+1) L and 2^(k+3) L and T >= 2^(k+1) L, the sum over i >= 2 of (x_i/x_1)^T is at most 0.9891^(2^(k+1)).
3. **Test on two cubes** (`gap_of_two_cubes`, `test_of_two_cubes`). 16 log Z(L,L,L,L) - log Z(2L,2L,2L,2L) <= 1/46 implies the test at L, so it gives all of the above.
4. **A different test, with q levels** (`gap_of_weak_test`, `tail_of_weak_test`). It allows up to q weights of nearly the same size. For q = 1 it implies the test at L = m; for q >= 2 neither test implies the other at the same size. (These comparisons are on paper.) Take q, m >= 1, B >= q + (q+1)^(q+1) - 1, A = (2q)^(q+1) 3 9^B (q+1)^(q+2) and A^6 eta < 1.
   - Test: for all w in {1,...,B}^3, e_(q+1) <= (2q)^(-(q+1)) eta Z(m,wm)^(q+1). Here e_(q+1) is the elementary symmetric function computed by Newton's recursion from Z(cm,wm), c = 1,...,q+1.
   - Conclusion on transverse sides 2^k w m, for every k: x_i <= (A^6 eta)^(1/(qm)) x_1 for all i >= q+1, and the sum over i >= q+1 of (x_i/x_1)^(2^k m b) is at most (A^6 eta)^(2^k)/A^6 for every b >= q.
   - The constants are extreme. For q = 2, B must be at least 28 and e_3/Z^3 below about 10^-187; for q = 1, at least 4 and 10^-35. It is a theoretical criterion, not one for simulations.
5. **SU(N) and SU(2)** (`gap_SU`, `gap_SU2`). SU(N) with its defining representation and Haar measure satisfies every hypothesis, so the theorems apply to it.
6. **The hypothesis can hold** (`small_beta_gap`, `small_beta_test`, `weak_test_at_zero`). For 0 <= beta <= 1/8832 the test at L = 1 holds and the ratio bound with L = 1 holds on all cubes of side 2^(k+1), for every G and rho. This is a tiny part of the strong coupling region, where a gap is classical.

### The ladder: one assumption gives a gap at every coupling

Write b for beta and P(T;b) for the number tested at L = T (`boxNumber`). The box T *passes* at b if P(T;b) <= 1/46. Let d = kappa log 2.

**The assumption, range transport** (`RangeTransport`; `SU2Transport kappa T0` for SU(2), written out in `SU2Transport_iff`). For T = 2^j T0 and b >= 1/(8832 T0^4): if T passes at every coupling in [0,b], then 2T passes at every coupling in (b, b+d]. For SU(2) this is open for 0 < kappa <= 0.3715 and false for larger kappa (relative to the construction). For Z_2 and U(1) it is false for every kappa > 0, and there the theorem below says nothing.

"The construction" is OpenAI, "Continuum Yang-Mills theory" (15 November 2026, not peer reviewed as far as we know). That argument is on paper (`LADDER.md`, Corollary 2, in the project this folder comes from), and the statement on Z_2 and U(1) is quoted from the literature. Neither is part of this library. For SU(N), N >= 5, the assumption is expected to be false for every kappa > 0, because simulations see a first-order transition of the Wilson action (arXiv:2311.10243).

7. **Main theorem** (`gap_of_transport`, `tail_of_transport`; for SU(2) `SU2_gap_of_transport`, which states the size and the ratio bound for some T; the rest is the general theorem with G = SU(2)). Range transport with some kappa > 0 gives, for every b >= 0, the box T(b) = 2^ceil(b/d) T0:
   - T(b) <= 2 T0 exp(b/kappa), and T(b) passes at b;
   - x_i <= exp(-(0.0109/(2 T0)) exp(-b/kappa)) x_1 for i >= 2, on all transverse sides that are at least 2 T(b) and within a factor 2 of each other;
   - on cubes of side 2^(k+1) T(b), the sum over i >= 2 of (x_i/x_1)^S is at most 0.9891^(2^k)/90 for S >= 2^k T(b).
8. **Two parts of it are proved.** P(T;b) <= 192 b T^4, so T passes for 0 <= b <= 1/(8832 T^4) (`boxNumber_le`, `boxNumber_small`). If T passes at b, so does 2T at the same b (`boxNumber_double`), so the pointwise form below holds with kappa = 0 (`transport_zero`).
9. **Weaker and stronger forms.** The pointwise form (T passes at b implies 2T passes at b + d) reaches from the proved base range only the couplings c + n d with 0 <= c <= 1/(8832 T0^4) (`gap_on_orbits`). With a second assumption, a base box that passes on [0,B] with B >= d, it reaches all couplings up to a chosen bound (`gap_of_orbit_transport`, `orbit_transport_iff_ranges`). See also `window_too_short`, `gap_of_chains`, `chain_iff_box`.
10. **The assumption can hold and it can fail**, for abstract families of boxes, not for the Wilson theory (`run_rangeTransport`, `run_not_rangeTransport`, `point_base_insufficient` in `LadderBox.lean`). So it is neither contradictory nor automatic.

### Ten remarks on the assumption (`LadderRemarks.lean`)

These small theorems were written by the AI referee of the ladder. The first eight are about an arbitrary function P(T;b) and are in the namespace `QV.Ladder.Referee`; the last two are about the Wilson theory and are in `QV.LatticeGauge.Referee`. *Free doubling* means that a box that passes at b still passes at b after doubling. The start b0 is any number >= 0.

- `range_iff`: with free doubling, range transport says that if 2^j T0 passes on [0,b], b >= b0, then 2^(j+1) T0 passes on [0, b+d]. So the range on which the box passes grows by at least d at every doubling.
- `range_anti`, `range_vacuous`: range transport for a rate kappa implies it for every smaller rate; for kappa <= 0 it says nothing.
- `rate_lt_of_fail`: assume free doubling, a base box that passes on [0,b0], and range transport with kappa >= 0. If 2^n T0 fails at a coupling b1 >= 0, then b0 + n d < b1.
- `not_range_of_no_box`: with free doubling and the same base, if there is a coupling where no box 2^n T0 passes, range transport is false for every kappa > 0.
- `conclusion_without_range`: the converse of the main theorem is false for abstract functions P. There is a P with free doubling whose boxes 2^n pass on [0,n], for which range transport fails for every kappa > 0, every b0 and every T0.
- `orbit_of_range`: with free doubling and a base box that passes on [0,B], B >= d and B >= b0, range transport implies transport on the orbits (`OrbitTransport`) up to every M.
- `orbit_of_strict`: for transport on the orbits it is enough to ask, at the size 2^j T0, the couplings B + (j-1) d < b <= B + j d.
- `range_trivial`: for the trivial representation P = 0, so range transport holds for every kappa.
- `variant_of_form3`: for SU(2), d = 0.172 and T0 = 1012, range transport and a base box 1012 that passes on [0, 1/3] give the pointwise form for 1/3 - 0.172 < b <= min(1/3 + 0.172 j, M - 0.172). The base box is a hypothesis of this theorem and is not proved here.

## What is not proved

- **The test at larger coupling.** That the test holds, at any L, for any beta above 1/8832. For SU(2) at large beta this is the open problem.
- **The transport statement**, for SU(2) with any kappa > 0, or for any other group where P is not identically zero. The ladder theorems are conditional on it.
- **Anything about the continuum**: no continuum limit, and no statement in which beta changes with the size of the box. In the one-box theorems beta is the same in all boxes.
- An infinite-volume state, its uniqueness, or decay of correlations.
- Transverse boxes whose sides differ by more than a factor 2, apart from those with all sides in one window [2^(k+1) L, 2^(k+3) L]. Sides below 2L are not covered either.
- That the test is necessary for a gap. For some groups it can fail although a gap is expected.
- That the weights are the eigenvalues of the transfer operator. This is the paper argument above.

## Prior art

**The one-box test is not new, and we make no claim of novelty.**

- D. Bhattacharjee, U. Bhattacharya, J. M. Lockwood, T. Romanov, I. J. Sessford, S. Singha Roy, "Proof of the Yang-Mills Mass Gap from a Finite-Volume Bound", preprints.org 202611.1282 v4 (8 December 2026, not peer reviewed), Theorems 11 and 12, have it in four dimensions, on the same pair of boxes, with threshold 1/4097.
- The ladder is not new either: Definition 19 of the same preprint asks for the full one-loop rise at every doubling, Definition 21 allows a bounded total lag.
- The doubling mechanism (positivity and the free choice of the time axis carry the dominance of one state from one box to all larger ones) is in OpenAI's manuscript on sharp mass bounds for the two-dimensional O(4) model.

## Who has checked what

- Lean's kernel has checked every proof.
- The definitions, and the statements in `YMFinal.lean` and `SUN.lean`, were compared with this text by AI referees. They found no false or empty statement. Their corrections to the wording, and the theorems in `Consequences.lean`, are included here.
- The statements of the ladder (`Ladder.lean`, `LadderBox.lean`, `YMLadder.lean`) were compared with their description by one AI referee, who found no false, vacuous or mis-indexed statement. The corrections to the wording are included here. `LadderRemarks.lean` was written by that referee; no one else has read it.
- No human expert has checked that the definitions are the right ones.

## Files

| File in `LatticeGap/` | Content |
|---|---|
| `YMFinal.lean` | the Wilson theory: definitions, weights, one-box theorems, SU(N) |
| `Consequences.lean` | consequences written out: `tail_of_weak_test`, `test_of_two_cubes`, `small_beta_test`, `gap_window`, `weak_test_at_zero` |
| `YMLadder.lean` | the ladder for the Wilson theory |
| `Ladder.lean`, `LadderBox.lean` | the ladder for an arbitrary function P(T;b); doubling for box families; examples |
| `LadderRemarks.lean` | ten small theorems about the assumption of the ladder |
| `Trace.lean`, `Fock.lean`, `Lattice.lean`, `Wilson.lean` | the trace formula for the Wilson action (`wilson_rect`) |
| `YMThreshold.lean` | the threshold 1/46 for an abstract family of boxes |
| `YMWeakBox.lean` | the test with q levels for an abstract family |
| `Shapes.lean` | from cubes to other shapes |
| `Reorder.lean` | decreasing order of a summable sequence; uniqueness from power sums |
| `SUN.lean` | SU(N) is a compact second countable group; its Haar measure |
| `YMBox.lean` | an earlier version of the criterion, with threshold 1/4096; `Wilson.lean` uses it |

`scripts/CheckAxioms.lean` and `test/` belong to the check, `logs/` holds the output of our runs.
