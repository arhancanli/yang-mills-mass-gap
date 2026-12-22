# Referee 1: do the Lean statements in ladder/ say what the prose says? (22 Dec 2026, 22:3x, +04)

Scope: the definitions and statements in `Ladder.lean`, `LadderBox.lean`, `YMLadder.lean`; `Planted.lean`, `README.md`, `check.sh`, `check.log`; LADDER.md Revision 1; PAPER.md 6.2 and 7. The statements of `../final/` were refereed before and are not repeated. The proofs are left to the kernel. The hashes in `check.log` are those of the 14 present files, and none is marked "reused".

d = kappa log 2 throughout. b*(T) = the largest b such that the box T passes on all of [0,b].

## Verdict

**No false, vacuous or mis-indexed Lean statement was found, and no hidden hypothesis.** `RangeTransport` for SU(2) is form 3 of PAPER.md 7.1 word for word, without the condition kappa > 2/(3 C_0). The constants 0.0109/(2 T0), 2 T0 exp(b/kappa), 8832 and 1/90 are right. What is wrong is in the prose. Most serious first:

1. **"Open for every kappa > 0" is false, and the texts do not say where the hypothesis fails.** For SU(2) it is false for kappa > 1/C_0 = 0.3715 by the project's own LADDER Corollary 2. For Z_2 and U(1) it is false for every kappa > 0 (PAPER 7.3). For SU(N), N >= 5, simulations say that it is false for every kappa > 0, because of a first-order transition. For the trivial representation it is true for every kappa. The main theorem is stated for all compact G; where the hypothesis is false it says nothing. (R1, R2, Y1, P3, P5, M1)
2. **PAPER.md 7.2 is wrong on the finite variant.** It says that the variant "is not a special case of form 3". With the quoted base (1012 passes on [0,1/3]) it is a consequence of form 3 with T_0 = 1012 and d = 0.172. Proved here: `variant_of_form3` in `extra.lean`. (P1)
3. **The main README states the wrong form.** Its status row describes the pointwise form ("a passing box stays passing when the box doubles and the coupling rises by a fixed amount") and concludes a gap at every coupling. Lean gives every coupling only from the range form. `gap_on_orbits` and `point_base_insufficient` are in the folder to make exactly this distinction. (M1)
4. **The ladder README does not say that the hypothesis is stronger than the conclusion.** It asks for a rise of d at every single doubling. `conclusion_without_range` in `extra.lean`: a P with free doubling that has the length bound at every b >= 0, for which range transport fails for every kappa > 0 and every T0. (R3)
5. Three docstrings are wrong (Y2 to Y4), and "a larger T0 asks for fewer boxes" is true only for multiples 2^m T0 (R2).
6. `check.sh` fails on every ordinary defect tried, but prints RESULT OK in three cases that it should refuse. None occurs in the present files. It also looks for the Lean project in one fixed place. (S1, S2)
7. The README names no prior art, although PAPER.md does: the ladder is the preprint's. (R7)

## 1. Definitions

Full types: `types.lean`, output `types.log`.

| Definition | Finding |
|---|---|
| `boxNumber` | 2 log Z(T,2T,2T,2T) - log Z(2T,2T,2T,2T), time side first. This is P of PAPER.md |
| `Transport` | for all j and all b >= b0. As described |
| `RangeTransport` | hypothesis on the closed [0,b], conclusion on the half-open (b, b+d]. The missing point b costs nothing (free doubling). For kappa <= 0 it is empty (`range_vacuous`), so kappa > 0 in the theorems is needed, and is there |
| start b0 = 1/(8832 T0^4) | fixed at T0, it does not move with j. The box 2^j T0 always passes up to b0, so the premise holds at b = b0 for every j |
| `OrbitTransport` | B - d < b <= B + j d and b + d <= M at the size 2^j T0. This is a wider band than the orbits that start in (B-d, B]; the strict orbits are enough (`orbit_of_strict`). The header comment describes the strict ones (Y4) |
| `Chain` | first coupling in [0,b0], last one b, single steps free. Only at most b/d + c steps are allowed, c a natural number |
| `FreeDoubling` | T >= 1, b >= 0. Proved for Wilson |
| `boxSize` | 2^ceil(b/d) T0. The factor 2 in the size bound is needed; the planted variant without it is false |

**What range transport says** (`range_iff`): b*(2^(j+1) T0) >= b*(2^j T0) + d **for every j**, as long as b*(2^j T0) is finite. It gets weaker when kappa decreases (`range_anti`). Its first instance, j = 0 and b = b0, has no condition left: it says that 2 T0 passes on [0, b0 + d].

## 2. Can the hypothesis hold for the Wilson theory?

**Not false for a trivial reason, for SU(2).** The increments of b*(T) computed from EVIDENCE.md (floating point; not refereed; `numeric.log`, C):

| T0 | increments of b* | smallest | kappa allowed up to about |
|---|---|---|---|
| 1 | 1.16, 0.80, 0.29, 0.226 (8 -> 16), 0.240 | 0.226 | 0.33 |
| 3 | 0.36, 0.249, 0.223 (12 -> 24) | 0.223 | 0.32 |
| 5 | 0.27, 0.220 (10 -> 20) | 0.220 | 0.32 |

- Form 3 needs d > 0.1717, so T0 = 1 is not excluded by these data. Separate check at T = 1: by a hand count the leading term of P(1;b) is 24 u^2, u = I_2(b)/I_1(b); it reaches 1/46 at b = 0.1205, EVIDENCE has 0.119. The first rung needs 2 to pass up to 0.119 + 0.172 = 0.29; EVIDENCE has b*(2) = 1.28.
- These data stop at T = 32. A larger T0 removes the slow region T = 8 to 24.

**Where it fails.** `not_range_of_no_box`: if at one coupling no box 2^n T0 passes, range transport is false for every kappa > 0. `rate_lt_of_fail`: if 2^n T0 fails at b1, then b0 + n d < b1.

| Case | Range transport | Reason, status |
|---|---|---|
| trivial representation | true for every kappa | Lean, `range_trivial`. So the hypothesis is not contradictory in the class of Wilson theories |
| SU(2), kappa > 0.3715 | false | LADDER Corollary 2 gives limsup (log l(b))/b >= C_0 = 2.692, and transport gives l(b) <= 128 T0 exp(b/kappa). Relative to the text |
| SU(2), fixed T0, very large kappa | false | P(2 T0;b) grows like (3/2) log b (BOXNUMBER Theorem 3), so b*(2 T0) is finite |
| Z_2 | false for every kappa > 0 | as b -> infinity P(T;b) -> 3 log 2 at every T (flat fields, hand count; the exact sum over 2^24 fields at T = 1 gives 2.0794 at b = 4). Uniformity in T: low-temperature expansion, quoted |
| U(1) | false for every kappa > 0 | massless phase, quoted as in PAPER 7.3 |
| SU(N), N >= 5 | expected false for every kappa > 0 | simulations of the Wilson action see a first-order transition: weak for N = 5, at b = 2N/g^2 = 16.655, clear for N >= 6; a crossover for N = 2, 3, 4 (arXiv:2311.10243). Where two phases have equal weight in the box, P = log 2 at every large size (two-phase model, `numeric.log`, E). So no box passes on a range that contains the transition |

The last row concerns form 3 only. Forms 1 and 2 ask nothing at intermediate couplings. For such groups only the version with a later start can hold: `Ladder.passes_of_transport` with b0 above the transition, which needs a base box on the window [b0, b0 + d].

## 3. The theorems

`x 0` in Lean is x_1 in the README. All types were printed. The only instances are those of `../final/` (compact, second countable, Borel, probability, left invariant); `chain_iff_box` and `boxNumber_small` do without left invariance, as `omit` and the order of `variable` intend.

| Theorem | Finding |
|---|---|
| `gap_of_transport` | README item 1 exact. Rate 0.0109/T with T <= 2 T0 exp(b/kappa) gives (0.0109/(2 T0)) exp(-b/kappa). Every b >= 0; sides at least 2T(b), within a factor 2 |
| `tail_of_transport` | exact: cubes 2^(k+1) T(b), S >= 2^k T(b), 0.9891^(2^k)/90 |
| `SU2_gap_of_transport` | says less than README item 1: some T in place of T(b), no test, no sum. The rest follows from the general theorems with G = SU(2) (R4) |
| `gap_on_orbits` | exact. Its constants, not in the README, are better by a factor 2 |
| `gap_of_orbit_transport` | exact. Two hypotheses, 0 <= b <= M |
| `orbit_transport_iff_ranges` | exact: kappa >= 0, B >= d, base on [0,B], ranges [0, min(B + j d, M)]. LADDER Revision 1, item 4 is this theorem, if "(Tr) on all orbits" means the couplings b' <= 1/3 + 0.172 j at the size S_j. Without that upper limit the right side does not give the left side |
| `gap_of_chains`, `chain_iff_box` | exact. The README should say where a chain starts (R5) |
| `transport_zero` | the pointwise form with d = 0, that is, free doubling. The range form with d = 0 is empty, so "transport with d = 0 is proved" in PAPER 7.1 fits only the pointwise form (P2) |
| `boxNumber_small`, `boxNumber_le` | exact: 192 x 46 = 8832 |
| `window_too_short` | exact: 0.17 < 0.17200 |

## 4. The abstract examples

- `run kappa'`: P = f(exp(-8 T^4 e^(-4b/kappa'))), so the needed size is exactly proportional to exp(b/kappa'). Transport holds for kappa <= kappa' and fails for kappa > kappa', from every start. README right. The level's energy grows with the transverse volume, so this is a test of the logic, not a picture of a particle.
- `point_base_insufficient`: right. Pointwise transport **holds** in these families; what fails is the conclusion. The module comment counts them as families "where it fails" (Y3). The families jump in b, the Wilson P does not. The jump is not what does the work: one level with a mass that is continuous, periodic in b with period d and zero at one point outside [0, eps] behaves in the same way (hand argument).
- Neither example shows anything about the Wilson theory. README right.

## 5. Relation to forms 1, 2, 3 of the paper

- *Form 3* = `SU2Transport kappa T0` for some T0 >= 1 and some kappa > 2/(3 C_0). The Lean theorem is true for every kappa > 0, also where form 3 is not met.
- *3 implies 2*: the machine-checked part is as described. The step from T(b) to the trace bound is on paper, and the paper says so.
- *Finite variant*: it is `OrbitTransport` with T0 = 1012, B = 1/3, M = b_K, d = 0.172. By `orbit_transport_iff_ranges` it says that S_j passes on [0, min(1/3 + 0.172 j, b_K)] for every j. Form 3 with the same T0 and d gives [0, 1/3 + 0.172 j] by `passes_range`, hence the variant. The premise "at every coupling in [0,b]" against "at one coupling" makes no difference, since the induction always supplies the whole range. So the variant asks *less* than form 3 at T_0 = 1012; it stops at b_K.
- *Second hypothesis of README item 5*: for SU(2) it is available on paper. CERTIFICATE.md gives the box 65536 on [0, 0.515], and 0.515 > d for every rate up to 1/C_0. The README lists it only under "Not proved" (R6).

## 6. check.sh

`test_script.sh` runs an unmodified copy on fifteen tiny files with the same names and import order; output `test_script.log`.

| Planted defect | Wanted | Delivered script |
|---|---|---|
| none | OK | OK |
| `planted_rate` true; `planted_size` true; an error before them | FAIL | FAIL, FAIL, FAIL |
| wrong theorem in a new file; in an older file; a file missing; `sorry` | FAIL | FAIL, FAIL, FAIL, FAIL |
| `sorry` on a line with `#print`, in a theorem that is not used | FAIL | **OK** |
| `gap_of_transport` loses its `#print axioms` line | FAIL | **OK**, "28 theorems" |
| `planted_rate` true, but its proof has a typing error | FAIL | **OK**, "both planted variants rejected" |

- In the real run the planted theorems fail for the right reasons: `linarith` cannot get b + d <= b0 + n d, and the step from "+1" to "+0" does not type-check. Both planted statements are false.
- `REUSE` trusts text files in the given folder. The log marks such lines "reused"; the present log has none.
- The corrected script `check_proposed.sh` refuses the three cases, and still refuses a true `planted_rate` and a wrong theorem in a new file; it passes the clean tree. It was run on the tiny files only. Its longer list of words finds nothing in the 14 present files.

## 7. Replacement text

### ladder/README.md

**R1.** First paragraph, from "**The transport statement" to the end:
> **The transport statement is the only hypothesis. For SU(2) it is open for 0 < kappa <= 0.3715, and it is false for larger kappa** (`../../ladder/LADDER.md`, Corollary 2, relative to the construction). For some groups it is false for every kappa > 0 (next section); there the theorem says nothing. No gap at large b is proved here.

**R2.** Replace "`SU2Transport_iff` writes it out ... A larger T0 asks for fewer boxes." by
> `SU2Transport_iff` writes it out in terms of Z. T0 >= 1 and kappa > 0 are free parameters. A smaller kappa asks for less, and 2^m T0 in place of T0 asks for fewer boxes. In other words: the range [0,b] on which the box passes grows by at least d at every doubling.
>
> **Where it can hold.**
> - SU(2): the continuum step needs kappa > 0.2477; kappa > 0.3715 is impossible. Published lattice data (`../../evidence/EVIDENCE.md`, evidence only) show increments of at least 0.220 for T up to 32, against d = 0.1717 at kappa = 0.2477.
> - Z_2 and U(1): false for every kappa > 0, because at large b no box passes (quoted: low-temperature expansion; massless phase).
> - SU(N), N >= 5: expected to be false for every kappa > 0. Simulations see a first-order transition of the Wilson action (arXiv:2311.10243), and at such a point P is about log 2 at every large size.
> - Trivial representation: true for every kappa, because P = 0.

**R3.** Add after item 1 of "Theorems":
> The converse is false for abstract functions P: range transport asks for a rise at every single doubling, the conclusion only for a bound on the size (`referee1/extra.lean`, `conclusion_without_range`).

**R4.** Item 1, first line: replace "for SU(2) `SU2_gap_of_transport`" by
> for SU(2) `SU2_gap_of_transport`, which states the size and the ratio bound for some T; the rest is the general theorem with G = SU(2)

**R5.** Item 7, first sentence:
> It is enough that every b >= 0 is the end of a chain of at most b/d + c comparisons that starts in the proved base range [0, 1/(8832 T0^4)], c a fixed natural number, with no condition on single steps.

Last line of the section on the pointwise form:
> Pointwise transport from b0 >= 0 implies range transport from b0 + d (`rangeTransport_of_transport`). That is a later start than the main theorem allows, so it does not replace the base window of item 5.

**R6.** "Not proved", first two bullets:
> - Transport for SU(2) with any kappa > 0, or for any other group where P is not identically zero.
> - In Lean: a base box that passes on a window of length d for the rates of interest. For SU(2) there is a paper proof with two programs (`../../certificate/CERTIFICATE.md`: T = 65536 on [0, 0.515]). The main theorem does not need it; the pointwise form does.

**R7.** Add after "Setting":
> **Prior art.** The ladder is not new. Bhattacharjee et al., preprints.org 202611.1282 v4 (8 December 2026, not peer reviewed), Definition 19 asks for the full one-loop rise at every doubling, Definition 21 allows a bounded total lag. We make no claim of novelty.

### Lean comments (the same comments are in the release copies)

**Y1.** `YMLadder.lean`, module comment, last sentence of the third paragraph:
> For `SU(2)` the transport statement is not proved for any `κ > 0`, and it is false for `κ > 0.3715` relative to the construction (`LADDER.md`, Corollary 2). For `Z_2` and `U(1)` it is false for every `κ > 0`, and there the theorem says nothing.

**Y2.** `Ladder.lean`, module comment, end of the first paragraph:
> The Wilson theory is put in in `YMLadder.lean`, where `P` is computed from the partition function and `FreeDoubling` and the base range `[0, 1/(8832 T0⁴)]` are proved. The transport statements, the chains and the base windows of length `κ log 2` in section 3 remain hypotheses.

In the same comment, "all couplings `b ≥ b0` only if the base box passes on a window": replace "only if" by "if", and add "A shorter window is not enough in general (`LadderBox.point_base_insufficient`)."

**Y3.** `LadderBox.lean`, title:
> # Transport for abstract box families: free doubling, a family where it holds or fails according to the rate, and families where pointwise transport holds but some coupling has no passing box

**Y4.** `Ladder.lean`, module comment, `OrbitTransport`:
> * `OrbitTransport P κ B M T0`: the pointwise form at the size `2^j T0` for `B - κ log 2 < b ≤ B + j κ log 2`, and only up to the coupling `M`. This contains the orbits that start in the last window `(B - κ log 2, B]` of a base range `[0, B]`.

### paper/PAPER.md

**P1.** 7.2, third bullet, replace the sentence "It is not a special case of form 3: ... here a pass at one coupling." by
> With the base quoted below it follows from form 3 with T_0 = 1012 and d = 0.172 (step-a/ladder/referee1/extra.lean, `variant_of_form3`), and it asks for less, because it stops at b_K: by `orbit_transport_iff_ranges` it says that S_j passes on [0, min(1/3 + 0.172 j, b_K)] for every j.

**P2.** 7.1, last sentence:
> No start is assumed: that T_0 passes for b <= 1/(8832 T_0^4) is proved (in Lean), and so is that a box that passes at b still passes at b after doubling.

**P3.** 6.2, "Its hypothesis is open.":
> For SU(2) its hypothesis is open for d <= 0.2575 and false for larger d (section 8, lower bound on the length).

**P4.** 7.2, last bullet: replace "transport along chains is equivalent to the statement that the box 2^j T_0 passes on the whole interval up to j d above the base" by
> pointwise transport on the orbits of a base interval [0,B], B >= d, up to M is equivalent to the statement that 2^j T_0 passes on [0, min(B + j d, M)] for every j

("Chain" is the name of a different definition in Lean.) Add at the end of the bullet:
> Form 3 is stronger than its own conclusion: it asks for a rise at every doubling.

**P5.** 7.3, new bullet:
> - *No first-order transition at any coupling (form 3 only).* Form 3 asks for passing boxes on all of [0,b]. At a coupling where two phases coexist P is about log 2 at every large size. For the Wilson action simulations see such a transition for SU(N), N >= 5, and a crossover for N <= 4 (arXiv:2311.10243). So for N >= 5 form 3 should be asked only from a coupling above the transition on, with a base window there. Forms 1 and 2 are not affected.

### README.md of the project, status row on the ladder

**M1.**
> | One transport statement (if a box passes at every coupling in [0,b], the box of twice the size passes up to b + d, with one fixed d > 0) gives a lattice gap with a rate at every coupling | The implication is proved in Lean for the Wilson action. **For SU(2) the transport statement is OPEN** for 0 < d <= 0.2575; for larger d, and for groups such as Z_2 and U(1) for every d > 0, it is false | `step-a/ladder/` |

The README of `step-a/release/` has the sentence "**This is open for every kappa > 0.**". Replace it by
> For SU(2) this is open for 0 < kappa <= 0.3715 and false for larger kappa (relative to the construction). For Z_2 and U(1) it is false for every kappa > 0, and there the theorem below says nothing.

### check.sh

**S1.** Replace the `cd` line and the comment "Needs ..." by
```
# Needs a Lake project with Lean 4.33.1 and Mathlib v4.33.1 already built; it is only read.
# Give its folder in the variable LEAN_PROJECT.
[ -d "$LEAN_PROJECT" ] && cd "$LEAN_PROJECT" ||
  finish "RESULT FAIL: set LEAN_PROJECT to a Lake project with Lean 4.33.1 and Mathlib v4.33.1 built" 1
```
**S2.** Drop `| grep -v '#print'` and lengthen the list of words; refuse a file whose log contains `declaration uses`; ask for the 29 theorems by name; refuse `Planted.lean` if its log contains `unknown` or `unexpected token`. All of this is in `check_proposed.sh`, which can replace `check.sh`. In the README the command becomes `LEAN_PROJECT=/path/to/project ./check.sh`.

## 8. Files and what is not covered

- `extra.lean`, `extra.log`: ten small theorems, exit 0, the three standard axioms. The three ladder files were compiled from the present sources for this; the older parts were compiled copies of the same day.
- `types.lean`, `types.log`; `numeric.py`, `numeric.log` (99 s); `test_script.sh`, `test_script.log`; `check_proposed.sh`.
- Not covered: the Lean proofs beyond the kernel; LADDER Corollary 2, CERTIFICATE and EVIDENCE, which are used as they stand; the continuum. The table for SU(N), N >= 5, rests on simulations of others and a two-phase model, not on a proof. The release folder was compared only for differences: the ladder files there differ in imports and comments.
