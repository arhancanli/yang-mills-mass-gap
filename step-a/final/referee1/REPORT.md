# Referee 1: do the Lean statements in final/ say what the prose says? (22 Dec 2026)

Scope: the statements and definitions in `YMFinal.lean`, `SUN.lean`, `Reorder.lean`, `Shapes.lean`, the abstract statements they call, `check_all.sh`, `README.md`. Proofs are left to the kernel. The hashes in `check_all.log` are those of the present files. I did not rebuild the eleven files; I imported compiled copies with the same source hashes.

## Verdict

**No false, vacuous or mis-indexed statement was found.** The partition function is the Wilson one, the hypothesis is the P of PAPER.md, the weights are pinned down with multiplicity, SU(N) is the real one, and nothing enters silently. What needs changing is wording, one missing conclusion, and the script. Most serious first:

1. **The "weaker test with q levels" is not weaker, and its conclusion is shorter than the one the paper uses.** For q = 1 it implies the 1/46 test at L = m. For q >= 2 neither implies the other at the same size (two equal leading weights pass T_2 and fail 1/46; a box that just passes 1/46 has e_3/Z^3 far above the bound of T_2), and the number to be small is far smaller (10^-187 for q = 2). For q >= 2 only the ratio bound is stated for Wilson. The bound on the sum over i >= q+1, which COVER.md 5.5(b) and hypothesis (b) of PAPER.md use, is not. It follows from the files: `tail_of_weak_test` in `extra.lean` compiles. (R1, L1)
2. **A reader of the published copy cannot run `check_all.sh`.** The Lean project is a fixed private folder; in the public copy that path is replaced by the bare word LEAN_PROJECT, so the script stops with "Lean project not found". (S1)
3. **The script can print RESULT OK in cases it should refuse**: a `sorry` on a line that also contains `#print`, or an axiom added by metaprogramming, when the final theorems do not use them; a final theorem without its `#print axioms` line; forged output lines. **None of these occurs in the present files** (searched). (S2)
4. README items 3 and 6 speak of facts that are inside proofs but in no statement: "implies the test at L", "it holds at L = 1". (R2, R3, L1)
5. The title "mass gap" and the comment that the x i "are the nonzero eigenvalues ... because" say more than Lean does. (Y1, Y2)
6. The README gives no prior art, although PAPER.md and `../README.md` do. (R6)

## 1. Definitions

Full types: `types.lean`, output `types.log`.

| Point | Finding |
|---|---|
| Sites, neighbour | x in prod Fin(n i); coordinate mu goes to (x mu + 1) mod n mu. Right |
| Plaquette | U(x,mu) U(x+mu,nu) U(x+nu,mu)^-1 U(x,nu)^-1. Right |
| One term each | all sites, `nu > mu`: six per site. Right |
| Normalisation | exp(-beta sum_p (1 - Re tr rho(U_p)/N)). Identical to exp(-b sum_p s(U_p)) of PAPER.md with d_rho = N, so **beta = b, and b = 4/g^2 for SU(2)**. Check: 1 - (1/2) Re tr e^{iX} = tr X^2/4 + ..., so the action tends to (b/8) int tr F_{mu nu}F_{mu nu} = (1/2g^2) int tr F_{mu nu}F_{mu nu} |
| Measure | product of dU over (site, direction); dU a left invariant Borel probability measure, which is Haar |
| Side 1 | `next mu x = x`: the link is a loop, and the plaquette is U V U'^-1 V^-1 with U = U(x,mu), U' the same loop at x+nu. This is the ordinary torus. Z(1,1,1,1) = 1 for abelian G, as it must be |
| Side 2 | two different links between neighbours and two different plaquettes. Right |
| Side 0 | allowed, Z = 1. Harmless: T >= 1 and L, m >= 1 are required |
| N = 0 | Lean sets x/0 = 0; the action is a constant. Harmless |
| Hidden arguments | none. `include hρ hβ` adds exactly `Continuous rho` and `0 <= beta`; the instances are the seven named in the comment, plus `IsProbabilityMeasure dU` and `IsMulLeftInvariant dU`. `weights_unique` needs none of them |

I agree with `../referee-definitions/REPORT.md`. Its M1 (join to Wilson), M2 (tail, other shapes) and the SU(2) corollary are now done in Lean.

## 2. The weights

- `IsTransferWeights`: nonnegative, decreasing, summable, Z(T,w) = sum x_i^T for every T >= 1. By `weights_exist` and `weights_unique` there is exactly one such x. A value of multiplicity r occurs r times, so the spectrum away from 0 is fixed with multiplicity. Whether 0 is an eigenvalue is not visible.
- M3 is correct. (a) sum x_i delta_{x_i} is a finite measure on a bounded interval with moments Z(1), Z(2), .... (b) The kernel K = e^{-S/2} (average over temporal links) e^{-S/2} is continuous, symmetric, of positive type, and invariant under gauge transformations of x and of y separately; so its nonzero eigenvalues are those of the transfer operator on gauge-invariant functions, and Z(n) = Tr K^n. For n = 1 this is Mercer's theorem, which M3 uses without saying so.
- `weights` is defined with `Classical.epsilon` and does not occur in a final statement.

## 3. The theorems

Index: `x 0` is the first weight. `1 <= i` in Lean is i >= 2 in the README, `q <= i` is i >= q+1, `x (i+1)` in the sums starts at the second weight. All agree.

| Theorem | Finding |
|---|---|
| `gap_of_one_box`, `tail_of_one_box` | Hypothesis is P(L) <= 1/46 with P of PAPER.md, time side first. All k >= 0; T >= 2^k L. README exact |
| `gap_all_shapes`, `tail_all_shapes` | README exact. The two shape conditions differ (factor 2; window [2^(k+1)L, 2^(k+3)L]); the module comment merges them (Y3). The ratio bound holds on the windows too (`gap_window` in `extra.lean`) |
| `gap_of_two_cubes` | Hypothesis is D(L) <= 1/46. README right |
| `gap_of_weak_test` | Test has the form of (b) in PAPER.md, with other B and A |
| `small_beta_gap` | 192 beta <= 1/46 is beta <= 1/8832. States the gap, not the test |
| `gap_SU`, `gap_SU2` | cubes for SU(N), factor-2 shapes for SU(2). "exists x" is not weaker than "for all x", by uniqueness |

**Can the hypotheses hold?** Tests 1 and 2: yes, for beta <= 1/8832 (`small_beta_test` in `extra.lean`; the same bound serves test 2, since log Z(1,1,1,1) <= 0). q-level test: at beta = 0 the left side is 0 (`weak_test_at_zero`, q = 1; for any q the weights are 1,0,0,...). It is a continuous function of beta on finitely many boxes, so for each q, B, m the test holds for small beta > 0 (hand argument). The hypothesis matters: for Z_2 at beta = 0.05 the test fails at L = 1 and the sum at T = 1 is 0.031, above the bound 0.011.

**q-level test against COVER.md.** Same shape: r = e_(q+1)/Z^(q+1) must be below tau = (2q)^-(q+1) A^-6 on all w in {1,...,B}^3.

| q | paper: B, tau, boxes up to order | Lean: B, tau, boxes up to order |
|---|---|---|
| 1 | 8, 10^-56, 120 | 4, 10^-35, 20 |
| 2 | 16, 10^-116, 816 | 28, 10^-187, 4060 |
| 3 | 53, 10^-343, 26235 | 258, 10^-1520, 2895620 |

- q = 1: the Lean version asks for less than the paper version, but far more than 1/46. (At w = (2,2,2) it gives Z(2m)/Z(m)^2 >= 1 - eta/2.)
- q >= 2: the Lean version asks for more. So **Lean does not prove the doubling step with the constants of (b) in PAPER.md**; the README says so.
- In kind the two agree. For q = 2, if the paper test holds at m with ratio theta = r/tau < 1, COVER 5.3 and 5.4 give R_2 <= A^-3 theta^(2^k) on shapes up to 32 at size 2^k m, and the Lean test holds there once 2^k log(1/theta) >= 296: nine doublings for theta = 1/2.
- With thresholds like these, no simulation can decide the test for q >= 2. It is a theoretical criterion.

## 4. SUN.lean

Checked in Lean (`types.lean`, all accepted): membership is A A* = 1 and det A = 1; `incl` does not change the matrix; the topology is the one induced by the entries; the measurable sets are the Borel sets; the measure is Haar with mass 1, and every left invariant probability measure on SU(N) equals it. N = 0 and N = 1 give the trivial group.

## 5. check_all.sh

`test_script.sh` runs an unmodified copy on eleven tiny files with the same names and import order, with planted defects (`test_script.log`).

| Planted defect | Wanted | Delivered script |
|---|---|---|
| none | OK | OK |
| wrong theorem in an imported file; in the last file; a file missing | FAIL | FAIL, FAIL, FAIL |
| `sorry`; `axiom`; `native_decide` | FAIL | FAIL, FAIL, FAIL |
| `sorry` on a line with `#print`, used by the final theorems | FAIL | FAIL (axiom lines) |
| axiom added with `addDecl`, used by the final theorems | FAIL | FAIL (axiom lines) |
| `sorry` on a line with `#print`, in a theorem that is not used | FAIL | **OK** |
| all together: a used `sorry` hidden by forged output lines, an unused added axiom, no `#print axioms` line for `gap_SU2` | FAIL | **OK**, "the 10 theorems use ... only" |

So it does fail on a file that fails, on a plain `axiom` and on a plain `sorry`. The last two rows need intent, except for the lost `#print axioms` line, which can happen by accident and shows only as 10 in place of 11.

No module of the project hides one of these files: none of the ten imported names exists elsewhere on the search path. The word test and a separate search for metaprogramming find nothing in the present files. The corrected script (`check_all_proposed.sh`) refuses all of these and passes the clean tree. It was run on the tiny files only, not on the real ones.

## 6. Numbers without Lean (`numeric.py`, `numeric.log`, 34 s, all as expected)

- Section 1 transcribed and summed over all configurations. S_3 (N = 2) and Z_3 on (1,1,1,1), (2,1,1,1), (1,2,1,1); Z_2 on (2,2,1,1), (1,2,2,1). Equal to sum x_i^T of a separately written transfer matrix, to 1e-14. U(1) on (1,1,1,1) and (2,1,1,1): closed formulas agree.
- Z_2 transfer matrix in closed flux loops: weights >= 0; Z(2;2,2,1) = Z(1;2,2,2), Z(3;2,2,1) = Z(2;3,2,1), Z(3;2,1,1) = Z(1;3,2,1); Newton's recursion gives e_2 and e_3 of the weights.
- The implication, Z_2, L = 1. The test holds up to beta = 0.03001. There sum_{i>=2} x_i/x_1 = 0.01093 on transverse sides 2, against the bound 0.9891/90 = 0.01099: true and nearly sharp. On sides (3,2,2) at beta = 0.03: x_2/x_1 <= 0.0111, bound 0.989.
- Not tested: transverse sides 4 or more, the conclusion of the q-level theorem, SU(2) by numbers.

## 7. Replacement text

**README.md**

R1. Item 4, first line and last bullet:
> 4. **A different test, with q levels** (`gap_of_weak_test`). It allows up to q weights of nearly the same size. For q = 1 it implies the test at L = m; for q >= 2 neither test implies the other at the same size. Take q, m >= 1, B >= q + (q+1)^(q+1) - 1, A = (2q)^(q+1) 3 9^B (q+1)^(q+2) and A^6 eta < 1.

> - The constants are not those of the paper version (`../../cover-groups/COVER.md`, Theorem 3). For q = 2, B must be at least 28 and e_3/Z^3 below about 10^-187 (paper: 16 and 10^-116). For q = 1, at least 4 and 10^-35 (paper: 8 and 10^-56). A has an extra factor q+1 at equal B.
> - Only the ratio bound is stated here. The bound on the sum over i >= q+1, which the paper uses, is not.

(Drop the last bullet if `tail_of_weak_test` is added.)

R2. Item 3: replace "implies the test at L, so it gives all of the above. Lean states the ratio bound on cubes." by
> implies the test at L (this step is inside the proof), so it gives all of the above. The Lean statement is the ratio bound on cubes.

R3. Item 6:
> 6. **The hypothesis can hold** (`small_beta_gap`). For 0 <= beta <= 1/8832 the ratio bound with L = 1 holds on all cubes of side 2^(k+1), for every G and rho; the proof checks the test at L = 1. This is a tiny part of the strong coupling region, where a gap is classical.

R4. "Not proved", first and third bullet:
> - That the test holds, at any L, for any beta above 1/8832. For SU(2) at large beta this is the open problem.

> - Transverse boxes whose sides differ by more than a factor 2, apart from those with all sides in one window [2^(k+1) L, 2^(k+3) L]. (There the ratio bound follows from the sum with T = 2^(k+1) L.) Sides below 2L are not covered either.

R5. The command line and the bullet "Lean 4.33.1 ...":
> `LEAN_PROJECT=/path/to/project ./check_all.sh`, where the project is a Lake project with Lean 4.33.1 and Mathlib v4.33.1 already built. It is only read.

> - Lean 4.33.1, Mathlib v4.33.1.

R6. Add after "Setting":
> **Prior art.** The one-box test is not new. Bhattacharjee et al., preprints.org 202611.1282 v4 (8 December 2026, not peer reviewed), Theorems 11 and 12, have it in four dimensions with threshold 1/4097; OpenAI's paper on the two-dimensional O(4) model has the method. We make no claim of novelty.

**YMFinal.lean, comments**

Y1. Title:
> # One-box criteria for a transfer-matrix gap of four-dimensional Wilson lattice gauge theory on finite boxes

Y2. In `IsTransferWeights`, last sentence:
> The operator is not named in Lean. On paper (`../referee-definitions/REPORT.md`, M3): the nonzero `x i` are the nonzero eigenvalues, with multiplicity, of the transfer operator on gauge-invariant functions.

Y3. In the module comment replace "`gap_all_shapes` and `tail_all_shapes` replace the cubes by ..." by
> `gap_all_shapes` replaces the cubes by all transverse boxes with sides at least `2L` and within a factor two of each other, `tail_all_shapes` by those with all sides between `2^(k+1) L` and `2^(k+3) L`.

Y4. Heading of `gap_of_weak_test`: **Theorem 3 (a test that allows `q` leading levels).** The same word "weaker" is in the module comment ("the weak test"), in `../README.md` and in the main README, row "Weaker test with finitely many low levels".

**L1. Lean, optional.** `extra.lean` imports `YMFinal` and compiles (exit 0, the three standard axioms, `extra.log`): `test_of_two_cubes`, `small_beta_test`, `gap_window`, `tail_of_weak_test`, `weak_test_at_zero`. It can be added as a twelfth file, or its theorems can be moved into section 5; then the abstract lemma `weak_tail` has to stand before the line `include hρ hβ`. (I compiled it only as a separate file.) Then R2, R3, the bracket in R4 and the last bullet of R1 can name theorems.

**check_all.sh**

S1. Replace the `cd` line by
```
[ -d "$LEAN_PROJECT" ] && cd "$LEAN_PROJECT" ||
  finish "RESULT FAIL: set LEAN_PROJECT to a Lake project with Lean 4.33.1 and Mathlib v4.33.1 built" 1
```
and the comment "Needs ..." by
```
# Needs a Lake project with Lean 4.33.1 and Mathlib v4.33.1 already built; it is only read.
# Give its folder in the variable LEAN_PROJECT.
```

S2. Drop `| grep -v '#print'` (it is not needed: `-w axiom` does not match `axioms`), add `sorryAx|axiomDecl|addDecl|run_cmd|run_elab|run_meta|#eval|macro|elab` to the words, refuse a file whose log contains `declaration uses`, and ask for each of the eleven names instead of counting lines:
```
NAMES=(weights_exist weights_unique gap_of_one_box tail_of_one_box gap_all_shapes tail_all_shapes
  gap_of_two_cubes gap_of_weak_test small_beta_gap gap_SU gap_SU2)
for t in $NAMES; do
  grep -q "^'QV.LatticeGauge.$t' depends on axioms: \[propext, Classical.choice, Quot.sound\]\$" $OUT/YMFinal.log ||
    finish "RESULT FAIL: axioms of $t" 1
done
```
The full corrected script is `check_all_proposed.sh`.

## What this report does not cover

The proofs beyond the kernel; the paper half; the continuum. That Lean's statement is the "right" lattice theory rests on two AI referees reading the definitions and on the small numerical cases above. No human has checked it.
