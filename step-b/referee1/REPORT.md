# Referee report on step-b, 23 December 2026

Internal AI referee, fresh reading, adversarial. Question: do the statements and the assumptions say what the prose claims, and is anything false, vacuous or misleading? The proofs were not re-read line by line; Lean accepted them (check.log, sources with the hashes listed there).

## Verdict

**No false field was found in `Construction`, `TimeOrdered` or `SlabPicture`, and no error in the statement of `mass_gap_of_test`.** The theorem is a correct implication with the assumptions listed. The needed changes are in the README and in check.sh. In order of weight:

1. **check.sh can print RESULT OK although the main theorem is not proved** (planted and reproduced, section 7). It counts the `#print axioms` lines but does not ask for names. The present files are not affected: Lean prints the three standard axioms for `mass_gap_of_test` (Types.log). Change 1.
2. **README, "Nobody has derived them in Lean from the released code" cannot be claimed**, and it conflicts with the README's own paragraph on da Silva Junior. Change 2.
3. **The test is needed along a sequence of periods for which the limit already exists.** The README does not say in which order the periods are chosen. Change 3.
4. **Nothing in Lean says that `W` contains gauge fields, or that the Hilbert space is larger than the vacuum line.** For every compact group and every table of nonnegative couplings the constant functions alone form a `Construction` (AnyGroup.lean, accepted by Lean). The README says half of this. Changes 4 and 5.
5. **`SlabFormula` asks for slightly more than the note proves:** side 1 and `T = 1`; the note has all sides at least 2. True, but the text needs one more sentence. The README also leaves out the formula `Z = Tr T^T`. Change 6.
6. Smaller points: changes 7 to 12.

## 1. `Construction`, field by field, against the pages

Read: pages 14 to 19, 22, 23, 36, 224, 225, 240, 247, 248, 260, 265, 266, 270, 352, 377, and the public files of the October release (PublicWilson, ChallengeSpec, Source/Construction, Extraction/Pairs). The time axis of the paper is x_4, the one of Lean is direction 0; the action and the lattice are symmetric, so this is a renaming.

| Field | Verdict |
|---|---|
| `n`, `n_pos`, `n_dvd`, `n_large` | True [14]: a_0 = 1, a_m = a_(m-1)/L_m, L_m odd and at least 3 |
| `R`, `R_large` | True for the **selected** sequence of Theorem 4.2(2) [22], see 3 above |
| `β`, `β_nonneg` | True [22, (4.1) with m = N], even with one threshold for N, uniform in R. The second argument is the period, not its index, and `BoxTest` uses it in the same way |
| `fn` | The paper defines the fields of a given weight only for sufficiently fine cutoffs [18, 22]. `fn` is defined for all N. Harmless: for the other N take a constant; every condition on `fn` except continuity and `fn_one` is for large N |
| `fn_cont` | True, but not on the pages cited. The fields are finite combinations of clover curvatures k(U) and their covariant differences [224-225], and k(U) = proj (U - U^†)/2 [36] is a polynomial on the whole group. The October release states it: `continuous`, ChallengeSpec.lean:15. Change 7 |
| `fn_one` | True, `one` is the formal constant, not the smeared unit label (whose Riemann sum is only approximately an integral) |
| `fn_slab` | True. The stencil is fixed in lattice units [16; 224], the support of the test has times in [ε, d-ε'], so for large N the links have times strictly between 0 and d n_N. The order "exists d_0, for all d ≥ d_0, for large j, for large N" is what the text gives. Spatial wrapping does not matter |
| `fn_move` | True as an **exact** identity. All anchors use translates of one cylinder with fixed coefficients [18; 247]. The test is evaluated in one period cell that contains its support [18]; for large j the cell contains the support and its translate, so no wrap-around term appears. The shift i/n_m is a lattice shift for N ≥ m |
| `fn_pair` | True as an exact identity, for `F`, `H` in `pos`. U_θ O(v;x) = O(ρ(θ)v; θx) and conj O(v;x) = O(conj v; x) [247-248], for the site reflection that fixes the origin. The action on links uses the inverse for reversed links [224]; `flipLinks` does the same. The representatives are averaged over all signed permutations [224], so there is no shift by one lattice step. The label of F^θ is ρ(θ) conj v [18, 377]. A product of finite sums is the finite sum for the product test |
| `lim_cutoff`, `lim_period` | True [18, (3.6); 22, Theorem 4.2(2)], for finite linear combinations by linearity. "For each A, for large j" is the right order, because the support must fit into the period cell |
| `S` linear | True (multilinear in labels, linear in tests) |
| `cont_move` | True, even constant, since S is translation invariant [19, 270] |
| `cont_pair` | True on the closed half line t ≥ 0. F^θ has times ≤ -ε and τ_t H has times ≥ ε, so the two clusters never touch, also not at t = 0; inside each cluster the points are distinct by the support condition. So the kernel is smooth on a compact set of configurations. For t < 0 the clusters can touch; the field does not claim anything there |

So no field is false for the construction as published, and none makes the theorem empty.

## 2. `TimeOrdered`

The intended model satisfies all rules. W is the formal space C·1 ⊕ (labels ⊗ tests with compact support at n distinct points, n ≥ 1), with labels in the reference spaces, **not** in the quotients W_{≤d} of page 19 (`fn` does not pass to that quotient). `pos` is C·1 plus the tests supported at times > 0.

- `one_prod`, `τ_*`, `one_mem`, `τ_mem`: immediate.
- `prod_τ`: (τ_t F)^θ = τ_{-t} F^θ, so both sides are τ_{-t} F^θ · H. Also right for constants.
- `dur`: if F has times in (0, d_0), then τ_d F^θ has times in (d - d_0, d) and τ_d H has times > d. One d_0 serves all H. Right.
- `prod` is a sesquilinear map on all of W, while F^θ H is a legal function only if the points stay distinct. On `pos` they do. Outside, choose a linear projection of W onto `pos` and define `prod` through it. All rules use `prod` on `pos` only, so this is legitimate. Nobody has written this down in the folder; change 8.
- The domain `pos` is right: positive times, as in the definition of positive-time words [19]. With times ≥ 0 allowed, F^θ H would have coinciding points and the rules would fail.

## 3. `SlabFormula`, `SlabPicture`, `BoxTest`

- `Z`, `wilsonAction`, `plaquette` are the ones of step-a and agree with (3.1) [14]: each plaquette once, weight exp(-β Σ (1 - Re tr/K)), probability Haar measure. `BoxTest` is letter for letter the hypothesis of `gap_all_shapes` and `tail_all_shapes`, and equals P_b(R_0/a_N) ≤ 1/46 of the note.
- `state`, `pair`, `hs` are right for slab functions that are **not** gauge invariant, since the operators act on the full L^2 of a slice and the basis contains the eigenvalue zero (at s = 0 the sum runs over the whole basis, as it must). Convention: rows belong to the earlier slice.
- Independent check (slab_check.py): exact sums for the non-abelian group S3, one site in space, one or two space directions, 3 or 4 time steps, random complex F and H that are not gauge invariant, with `moveLinks`, `flipLinks`, `osPair` written from the definitions. Agreement to 4e-15. Two planted errors (no inverse on reflected time links; one extra power of T) are seen at once.
- **Gap in the text, not in the truth.** The structure asks for `trace` at every T ≥ 1 and for every M ≥ 1. Section 3.1 of the note has all sides ≥ 2. The cases with a side 1 are true: the proof is the same, and for one time step Tr T = ∫ k(Q,Q) dQ by Mercer's theorem. Step-a has these traces in Lean (`weights_exist`, all sides, all T ≥ 1). Change 6.

## 4. What the conclusion says

It is a mass gap in the usual sense for the Hamiltonian in one time direction: a strongly continuous semigroup of self-adjoint contractions E_t on the reflection-positive space, norm ≤ exp(-m t) on the complement of Ω, only Ω invariant. By the spectral theorem spec H ⊂ {0} ∪ [m, ∞) and ker H = CΩ. m = 0.0109/R_0 in the unit a_0 = 1. The space `Hil` is the completion of the functions at positive times modulo null vectors with (F,H) = S(F^θ H), that is, the space H_0 of page 377, if W is the space described above.

Not said, and rightly listed by the README: clustering in all directions, joint spectrum, one phase. Not said and only half visible in the README: that there is any state besides the vacuum. In the case Hil = CΩ all four conclusions hold trivially. For the published construction this case is excluded by other facts (C6), not in Lean here. Also not said: Lorentz covariance, the Wightman axioms, states that the fields do not generate from the vacuum. Changes 4 and 5.

## 5. Are the assumptions consistent?

`Trivial.lean` speaks about the trivial group only. It gives no information about SU(2).
AnyGroup.lean (Lean accepts it, three standard axioms) shows more: for every compact group, every continuous representation and every table of nonnegative couplings, the constants form a `Construction`; at coupling 0 the test holds at every size. So the fields and the test do not contradict each other for any group, SU(2) included, given the slab formula.
That is still an example with the vacuum only. For a theory with excited states there is no example in Lean. I looked for a contradiction between fields and found none; section 1 shows that all fields are true for the published construction, so a contradiction would contradict the source paper.
The model with an excited level (`Model.lean`) concerns the limit theorem, not `Construction`. The README says this correctly.

## 6. README and docstrings, exact changes

**Change 2.** Replace "Assumptions 2 and 3 were formulated by us from the paper. Nobody has derived them in Lean from the released code of the construction." by:
> Assumptions 2 and 3 were formulated by us from the paper. We have not derived them in Lean from the released code of the construction. The project of da Silva Junior (below) works with that code directly.

**Change 3.** In the table, replace the text of the row `R`, `R_large`, `β`, `β_nonneg` by:
> a sequence of integer periods, tending to infinity, along which the continuum limit exists; the bare coupling is not negative for large `N`

and add after the table:
> The order matters. The source shows that every unbounded set of admitted periods contains a sequence `R_j` with a limit (Theorem 4.2(2)). So one first fixes a set of periods for which the test holds and then selects `R_j` inside it. Different sequences may give different limits; each limit has the gap.

**Change 4.** In "What is not covered", add as first item:
> - That there is anything besides the vacuum. The theorem also holds if the Hilbert space is one-dimensional, and then it says nothing. In Lean, `W` is any space with the rules of `TimeOrdered`; that it contains the gauge fields is an identification made in words. For every compact group the constant functions alone satisfy all fields of `Construction` (`referee1/AnyGroup.lean`).

and replace the last item but one ("Clustering in all directions ...") by:
> - Clustering in all directions of space-time, the joint spectrum, Lorentz covariance, the statement that the construction gives one phase, and that the mass is finite. In the note these use further facts (C3 to C6). Nothing is said about states that the fields do not generate from the vacuum.

**Change 5.** Replace the row `Trivial.lean` by:
> | `Trivial.lean` | All hypotheses of `mass_gap_of_test` hold together for the trivial group. That example has the vacuum and nothing else, and it says nothing about other groups. For every compact group the fields of `Construction` and the test hold together for constants at coupling 0 (`referee1/AnyGroup.lean`); this is again an example with the vacuum only. |

**Change 6.** Replace item 2 of "What is assumed" by:
> 2. **The slab formula** (`SlabFormula`). It is a statement about finite integrals, for every coupling `β ≥ 0` and every periodic cube of side `M ≥ 1`. There is a positive operator `T` with an orthonormal basis of eigenvectors such that `Z(t,M,M,M) = Tr T^t` for all `t ≥ 1`. A continuous function `F` of a time slab of length `k` has a Hilbert-Schmidt operator `X_F` with `Z ω(F) = Tr(X_F T^(M-k))`, and the operator of `F^θ τ_s H` is `X_F* T^s X_H`. It is standard and is proved on paper for sides at least 2 (section 3.1 of the note). For a side 1 the proof is the same; for `t = 1` the trace is the integral of the kernel over the diagonal, by Mercer's theorem. It says nothing about the continuum theory.

**Change 7.** In the row `fn`, `fn_cont`, `fn_one`, `fn_slab` replace the pages "16; 18" by "16; 18; continuity: 36, 224-225". In `Join.lean`, docstring of `fn_cont`, replace "C2 [p.16, p.18]" by "C2 [p.36, p.224-225]". Add after the table:
> For small `N`, where the paper does not define the fields, `fn` may be any constant; the conditions speak about large `N`.

**Change 8.** Replace item 4 of "What is assumed" by:
> 4. **The space of functions** (structure `TimeOrdered` in `Limit.lean`). `W` stands for the formal finite combinations of field monomials, with labels in the reference spaces of the paper, smeared with test functions supported at distinct points, and of constants. `pos` consists of those at times `> 0`. Lean knows only the operations and rules listed there: positive times, translation, `F^θ H`. The product `F^θ H` has distinct points if `F` and `H` are in `pos`; elsewhere `prod` is extended by a linear projection onto `pos`, and no rule uses these values. That the space satisfies the rules is an elementary check, made on paper (`referee1/REPORT.md`, section 2).

**Change 9.** In the row `Limit.lean` replace "Lattice states converge to `S`, first in the cutoff, then in the period." by:
> `S` is a normalised, hermitian, reflection positive, time-invariant state with continuous correlations. Lattice states converge to `S`, first in the cutoff, then in the period.

In the row `Hilbert.lean` replace "From a reflection positive state:" by:
> From a reflection positive state on which translation in time is a contraction (this follows from the decay above):

In the row `Join.lean` replace "with `m = 0.0109/R0`" by "with `m = 0.0109/R0` in the unit of length `a_0 = 1`".

**Change 10.** Replace "- The test for any coupling above 1/8832." by:
> - The test at the couplings that matter, which grow without bound with the cutoff. In Lean, step-a has it only for `L = 1` and couplings from 0 to 1/8832.

**Change 11.** In "Prior work", replace the sentences from "This came first and proves more." to "the threshold is 1/46." by:
> This came first. By the statements we read (its folder `bridge/`), it is a Lean proof over the November construction itself, for every gauge group in it: a passing box of bounded physical size, at the couplings of infinitely many periods and at all large cutoffs, gives a gap and one phase for a suitable refinement. The threshold 0.058 for `L ≥ 256` used there is a theorem of SYLforge, proved in Lean in the same project. That is much more than this folder, where the construction is a list of assumptions and the threshold is 1/46. Here infinitely many cutoffs at each late period are enough.

(Checked in a copy of that project: `RelaxedSeedData`, `seedG_of_relaxed`, `singlePhase_of_SeedG`. The one-phase statement with 0.058 is the composition of the last two; it is not written out there as one theorem. I did not build the project.)

The paragraph on Bhattacharjee et al. is correct: Lemmas 12 and 14, Theorems 14 and 15 of version 4 were opened and are the ones used.

**Change 12.** `Planted.lean`, header: `Model.model_sharp` is a counterexample to `planted_rate` only after one value is changed, since the model has κ 0 = 2 and the planted hypothesis asks for κ j ≤ 1/(j+1) for all j. Replace "`Model.lean` are counterexamples." by:
> `Model.lean` are counterexamples (for the second one put `κ 0 = 1`; `bound` speaks only about large `j`).

In the README row `Planted.lean` replace "Lean must reject both." by "Lean must reject the old proof for both; that they are false is shown in `Model.lean`."

**Last section of the README.** Replace "No independent referee and no human expert has read this folder yet." by:
> One internal AI referee has compared the statements and the assumptions with the paper and found no false assumption (`referee1/REPORT.md`). No human expert has read this folder yet.

Every other sentence of the README was compared with the Lean statements and is right; in particular "The mass gap is not proved here", the paragraph on `H`, and the list of what is proved from 2 and 3.

## 7. check.sh

Run on tiny copies (check_sh_test.sh, log beside it). It rejects: `sorry`; `sorryAx` in a printed theorem; a new axiom that evades the word filter; a compile error; a changed source of step-a; a broken control; a planted variant that is true; a planted variant that fails for another reason. It accepts a clean copy.
**It wrongly accepts** a `Join.lean` whose main theorem is `sorryAx _ false` and whose `#print axioms` line is missing.

**Change 1.** In the line `bad=...` add `sorryAx|` in front of `sorry|`, and after the line `say "axioms   OK ($want theorems)"` insert:

    for t in Construction.mass_gap_of_test Construction.osState TimeOrdered.decay_of_torus_bounds \
      TimeOrdered.gap TimeOrdered.vacuum_unique TimeOrdered.spectrum_E TimeOrdered.energy_ge \
      Model.model_sharp Model.two_phases Trivial.hypotheses_consistent; do
      cat $OUT/*.log | grep -qxF "'QV.Continuum.$t' depends on axioms: [propext, Classical.choice, Quot.sound]" ||
        finish "RESULT FAIL: no axioms line for $t" 1
    done
    say "names    OK"

(The loop was tried on logs of a real build, with and without the line of the main theorem; all ten names are in the present check.log.)

Two more remarks, no error. (a) With `STEPA` set, the script checks the sources of step-a and not that the compiled files come from them. The README says so. The run on record is of this kind; a run without `STEPA` would be the end-to-end check and is not on record. (b) The default of `LEAN_PROJECT` is a folder on our computer. Better: `P=${LEAN_PROJECT:?set LEAN_PROJECT, see README.md}`.

## 8. Files and scope

| File | Content |
|---|---|
| Types.lean, Types.log | full types of the structures and of the main theorems, printed by Lean |
| AnyGroup.lean | constants as a `Construction` for every group; exit 0, standard axioms |
| slab_check.py, slab_check.log | exact check of the slab formula with planted errors |
| check_sh_test.sh, check_sh_test.log | ten tests of check.sh |

The Lean tests used compiled files of step-a and step-b from an earlier run, newer than the sources; the sources have the hashes of check.log. They need the same search path as check.sh.

Not checked: the proofs in the source paper; the proofs of step-a; a full rebuild; the project of da Silva Junior beyond the statements named; whether code was copied; sources outside the files named above; the folder `slab/`, which appeared while this report was written.
