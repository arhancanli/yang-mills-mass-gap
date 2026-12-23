# Referee report: continuum side of the release and README.md

23 December 2026, internal AI referee, fresh reading. Files read in full: SlabOp, SlabSpec, SlabGeom, SlabFeature, SlabKer, SlabWilson, SlabGap, Gap58, AnyGroup, Trivial, Box, Join, Limit, README.md (version of 07:32, md5 a9a55c33). In part: Torus, Hilbert, Model, LargeBox. Line numbers refer to these versions.

## Verdict

**The Lean statements say what their descriptions say.** `slabFormula_wilson` proves exactly the statement that was assumed before: `SlabFormula` is unchanged, only comments differ (diff of step-b/Box.lean and release/ContinuumGap/Box.lean). The formula is right, including the order of the factors, the conjugate and the inverse on time links (own program, 7 cases, errors below 1e-11). `mass_gap_of_test_058` has the right box, coupling, order of limits and units; "infinitely many cutoffs at each large period" is enough, and the proof needs nothing more. No hidden, false or empty hypothesis was found. **README.md is honest on the main points but not ready:** three sentences are false (none of them helps the theorem), and the closest earlier work, SYLforge's own passage to the continuum, is not credited. 3 ERROR, 14 WORDING, 6 REMARK.

## The five questions

**1. The slab formula** (Box.lean:176-201, SlabWilson.lean:304). G is compact and second countable, dU its invariant probability measure, rho continuous and unitary. For every beta >= 0 and M >= 1 there are numbers l_i >= 0 and matrices X(k,F) with
- Z(T;M,M,M) = sum_i l_i^T for every T >= 1;
- for 1 <= k <= M-1 and F continuous, depending only on the spatial links at times 0..k and the time links from 0..k-1: X(k,F) is square summable and Z <F> = sum_i l_i^(M-k) X(k,F)_ii;
- for k >= 1, 2k+s <= M-1 and F, H as above: the matrix of F^θ τ_s H, moved up by k, is X(k,F)^* diag(l^s) X(k,H).

F need not be gauge invariant. In the proof (not in the statement, see R1) the l_i are the eigenvalues, zero included, of the operator on the full L^2 of the 3M^3 spatial links of one slice, with the kernel of one time step (half the weight of each slice, integrated over the time links). X(k,F) is the matrix of the operator with kernel (a,b) -> integral of F times the weight of k steps, slice 0 = a, slice k = b.
*Check:* slab_check.py, written from the definitions. Brute-force sums over all links for S3 (non-abelian), Z3 (g differs from its inverse) and Z2; one or two space directions, one or two sites; M = 3, 4, 5; k = 1, 2; s = 0, 1; random complex F, H. Both sides agree to 4e-12, also as an identity of kernels. Five planted errors (no inverse, no conjugate, factors swapped, one power of T too many, transpose for adjoint) are each seen.

**2. The final theorem** (Gap58.lean:269). Fix an integer R0 >= 1. Suppose there is j0 such that for each j >= j0 there are infinitely many N with P_L(beta(N,R_j)) <= 0.058, L = R0 n_N. Here P_L(b) = 2 log Z(L;(2L)^3) - log Z(2L;(2L)^3) at the coupling b, and beta(N,R_j) is the coupling of the period R_j. Then the four conclusions hold with the rate 0.07/R0.
- *Order of the limits.* `gapAt_of_test_058` (210): for all large j, then all large N, the test implies the gap and the weight bound; so both hold for infinitely many N. `bound_of_gapAt` (58): its thresholds in j and N depend on F, H and t, but d does not depend on j or N, and the error exp(-0.07 R_j/R0) does not depend on N. `decay_of_torus_bounds` (Limit.lean:111) uses the filter "N first, then j", restricted to good N. It is not trivial because every large j has good N (131-135). The limits along good N are the full limits because `lim_cutoff` is assumed along **all** N. That is where "infinitely many" suffices.
- *Uses of the test:* n_N >= 10^6 (so L >= 10^6), R_j >= 25 R0; time side = transverse sides = R_j n_N, so the condition "sides in [2L,2T]" holds.
- *Units.* The rate per lattice step is 0.07/(R0 n_N); the time t = i/n_m is i n_N/n_m steps; the product is 0.07 t/R0 (Gap58.lean:160-174, 223-231). Right.

**3. Against the theorem with 1/46** (SlabGap.lean:46). Same hypotheses on C, rho, R0, same quantifiers, same four conclusions. The new hypothesis is weaker and the new conclusion stronger, so **the old theorem follows from the new one** (`old_from_new`, lean_checks.lean, compiled). Otherwise only the proof differs: the weight bound is exp(-0.07 R_j/R0) instead of 0.9891^(2^floor(log2(R_j/R0))), the box must be large (L >= 10^6, R_j >= 25 R0 instead of L >= 1, R_j >= 2 R0), and the step to the continuum now has the general input `GapAt`.

**4. AnyGroup.lean** proves what README says: constants form a `Construction` for every compact second countable group, every continuous unitary representation and every table of nonnegative couplings; the test holds at coupling 0 at every L. I also compiled: the hypotheses of the **final** theorem hold there (`any_group_058`), and the Hilbert space is then exactly the vacuum line (`constants_vacuum_only`). So `Construction` alone does not know that W contains gauge fields, nor which couplings are used. README says the first (167, 242) and not the second. With E1, W2 and W3 below it is honest enough.

**5. README:** the findings below.

## ERROR

**E1. README.md:241.** "No example with a gauge field is known to satisfy all hypotheses, since that is the open problem." False as stated. Take beta(N,R) = 0 for all N, R and the intended W, with the field O_N(x) = Re tr rho(U_p)/K, p the spatial plaquette at x in the plane 1,2. Links are independent. For N large, plaquettes at the points of a test function share no link, so the expectation is c^n times a Riemann sum and all limits exist. `fn_slab`, `fn_move`, `fn_pair` hold as in the real construction (reflection maps these plaquettes to each other), and the test is 0 <= 0.058. All hypotheses hold with a gauge field. The limit is S(F^θ H) = conj S(F) S(H), so again only the vacuum. (Argument on paper, not in Lean.) Replace by:
> **Is the statement empty?** No example with a state besides the vacuum is known to satisfy all hypotheses. (With all couplings zero the hypotheses hold also for true gauge fields, but the limit is trivial.) That the test holds at the couplings of the construction is the open problem. In Lean:

**E2. README.md:166.** "In this package it is proved only for L = 1 and couplings from 0 to 1/8832". False: YMLadder.lean:76 (`boxNumber_small`) has every L >= 1 for 0 <= beta <= 1/(8832 L^4), YMLadder.lean:87 (`boxNumber_double`) then gives L = 2^k up to 1/8832, and AnyGroup.lean:77 has coupling 0 at every L, as README:242 itself says. Replace the second sentence by:
> In this package it is proved only for tiny couplings, with the threshold 1/46: at every L for couplings from 0 to 1/(8832 L^4) (`boxNumber_small`), and by doubling (`boxNumber_double`) at L = 1, 2, 4, 8, ... for couplings from 0 to 1/8832.

**E3. README.md:271.** "For gauge theories it is in ... T. Grover, in every dimension". Wrong credit: Grover's paper is about quantum lattice models. Its abstract does not mention gauge theories, and in the saved copy the word "gauge" occurs only for a change of signs in a fermion model (p. 32). Replace the bullet by:
> - **The one-box test** goes back to OpenAI's work on the Haldane gap (September 2026). T. Grover extended it to quantum lattice systems in every dimension (arXiv:2611.07400, 5 November 2026). For gauge theories it is in E. Sussman and L. Alpoege, in three dimensions, with the passage to the continuum (manuscript YM3_II, 1 November 2026). On our pair of boxes in four dimensions it is in D. Bhattacharjee, U. Bhattacharya, J. M. Lockwood, T. Romanov, I. J. Sessford, S. Singha Roy, "Proof of the Yang-Mills Mass Gap from a Finite-Volume Bound" (preprints.org 202611.1282; first version 12 November 2026; we read version 4 of 8 December, where the threshold is 1/4097), and in M. Maloney (Zenodo 24628312, 28 November 2026), who has 1 - exp(-P) <= 1/48 for SU(3), nearly the same as our older threshold 1/46. K. Remondiere (Zenodo 24287758, 16 November; its abstract also names Lean files) and rStation, note 4 (2 December), have the test on cubes. We have read only the web pages of the last three.

## WORDING

**W1. README.md:272-274, a missing credit; the most important of this list.** SYLforge has the whole implication on paper, not only the threshold: "Exterior powers and gaps above a finite band" (13 December), Section 10, theorem on the relativistic limit, and Section 6 ("Refinement") of the information test. A box of bounded physical size that passes "at arbitrarily large periods and arbitrarily fine resolutions", limits taken first in the cutoff and then in the period, gives a gap at least 0.01/A_0 in every phase, under a list of reconstruction assumptions. These are the quantifiers of our theorem, and also our "general form" (gap plus total weight). So "Here infinitely many cutoffs at each late period are enough" must not read as new. Our own prior-art/overlap/OVERLAP.md, Revision 1, item 4, asks for this credit. After README:273 insert:
> - **The same implication on paper.** SYLforge, "Exterior powers and gaps above a finite band" (13 December 2026), Section 10, and Section 6 of the draft above: a box of bounded physical size that passes at arbitrarily large periods and arbitrarily fine lattices gives a gap in every phase, under a list of assumptions on the limit. Our theorem has the same order of limits and the same quantifiers.

and in line 274 replace "Here infinitely many cutoffs at each late period are enough." by "Here infinitely many cutoffs at each late period are enough, as in SYLforge's draft."

**W2. README.md:5 and :10.** "Everything between the test and the gap is proved in Lean" claims too much: the existence of the limits and the properties of the lattice fields are assumed (line 7). In line 5 replace "Then the continuum theory, the limit of the lattice theories, has" by "Assume also the facts about the construction of the limit that are listed below. Then the continuum theory, the limit of the lattice theories, has". In line 10 replace the bold words by "**All other steps between the test and the gap are proved in Lean**" and "the passage to the limit" by "the passage of the decay to the limit (that the limit exists is assumed)".

**W3. README.md:164-172, "What is not proved" is not complete.** Add as second item:
> - **The construction.** Every field of `Construction` is assumed, first of all that the limits exist. Lean does not know which fields or which couplings are meant: `β` may be any table that is nonnegative for large N.

and at the end:
> - **The operator H** is not constructed in Lean, and no value of R0 is known for which the test holds.

**W4. README.md:236.** The conditions are missing. Replace the second and third sentence by:
> For a continuous function F of the links between the times 0 and k, 1 <= k <= M-1, the expectation is a trace: Z times the expectation of F is Tr(X_F T^(M-k)). The operator of F^θ τ_s H, moved up by k so that it lives between the times 0 and 2k+s <= M-1, is X_F* T^s X_H. This holds on every periodic cube with side M, for every beta >= 0, also for functions that are not gauge invariant.

**W5. README.md:237.** "the square root of kappa times the second moment" can be read in two ways. Replace by "differs from the vacuum value of F by at most the square root of (kappa times the expectation of F^θ F)". The same ambiguity is in Torus.lean:232: write "the square root of (`κ` times the variance)".

**W6. README.md:57.** Add: "The older theorem is now a corollary: its hypothesis is stronger and its rate smaller. It is kept because its proof is different."

**W7. README.md:58.** The theorem also has `SlabFormula` as a hypothesis (Gap58.lean:188), and the meaning of "total weight" is left open. Replace by:
> - **A general form.** `Construction.mass_gap_of_gapAt` does not mention a test. Suppose that at each large period R_j there are infinitely many cutoffs where the transfer matrix on the box with period R_j has a gap μ in physical units, and where the sum of (x_i/x_1)^(R_j/a_N) over i >= 2 is at most w_j, with one μ > 0 and with w_j -> 0. Then the continuum theory has the mass gap μ. (It takes the slab formula as a hypothesis; `Slab.slabFormula_wilson` proves it.)

**W8. README.md:9 and :235.** Coupling and sizes are missing, and P(L) is used in 235 without a definition. Replace line 9 by:
> - **The test at L**, at the coupling beta, is P(L) = 2 log Z(L,2L,2L,2L) - log Z(2L,2L,2L,2L) <= 0.058, where Z is Wilson's partition function of the periodic box with the given sides. With L = R0/a the two boxes have the physical sides R0 and 2 R0.

**W9. README.md:62 and the code block.** "C0", "C1", "C2" are not explained. Add after "(not peer reviewed, as far as we know).": "The labels are ours: C0 = spacings, periods and couplings; C1 = existence and smoothness of the limits; C2 = the lattice fields."

**W10. README.md:159 and :160.** `fn` cannot be any constant for the function 1 (`fn_one`), and `pos` contains the constants (`one_mem`). Write "`fn` may be any constant, 1 for the constant function 1." and "`pos` consists of the constants and of those at times > 0."

**W11. README.md:54.** Lean does not ask for n 0 = 1. Write: "**The unit of length** is that of the periods R_j and of n N = 1/a_N. In the construction it is a_0 = 1, the coarsest lattice spacing."

**W12. README.md:215-229.** `moveLinks` and `flipLinks` are defined through `later` and `flip` (Box.lean:37, 43), which are missing in the table. Row 224: write "`later`, `flip`, `InSlab`, `moveLinks`, `flipLinks`, `osPair`" and begin the text with "a site moved up in time; a site reflected in time;". Line 56: write "is contained in the union of {0} and [0.07/R0, oo)".

**W13. References to texts that are not in the release.** Box.lean:171 "The slab formula (3.1)": delete "(3.1)"; in this package (3.1) means the paper's formula for the action (Join.lean:49). Limit.lean:70: delete ", inequality (5.2)". Torus.lean:7: "Two bounds for a trace state (Lemmas A and B), in diagonal form". YMFinal.lean:85: README.md has no section "The operator"; delete the bracket. YMLadder.lean:25: `LADDER.md` is not included; replace the bracket by "(not proved here)". AnyGroup.lean:4: "# A `Construction` with constants only exists for every group and every nonnegative coupling"; the namespace `RefereeTest` could be `AnyGroup`.

**W14. README.md:282-283.** After this report write: "A second internal AI referee read `Slab*.lean`, `Gap58.lean`, `AnyGroup.lean` and this README, and checked the slab formula by exact sums over small finite groups. It found no error in the Lean statements; its corrections to this text are included." For `LargeBox.lean` use the other referee's result.

## REMARK

**R1.** `slabFormula_wilson` states the existence of numbers l_i and matrices X(k,F). It does not say that they come from operators, or that F -> X(k,F) is linear; the comment at Box.lean:171-175 does. The l_i are fixed by the traces, apart from zeros. Nothing more is used later, so nothing is lost. One more sentence at Box.lean:175 would help: "The statement only says that such numbers and matrices exist; the operators are in the proof."

**R2.** The test is needed only at **infinitely many** periods R_j: a subsequence of the periods gives a `Construction` with the same S. Proved in lean_checks.lean (`sub`, `gap_of_frequent_periods`). It would remove most of the explanation at README:158 and match the "infinitely many periods" of da Silva Junior. Worth adding to the package.

**R3.** da Silva Junior (274): the description agrees with the saved source (`RelaxedSeedData`, `bridge_of_relaxed`, `singlePhase_of_SeedG`). One phase with 0.058 is the composition of two of its theorems, not one theorem there. The Zenodo page shows one version, dated 22 December; the date 16 December is that of the repository.

**R4.** README:275, "standard": give references, for example M. Luscher, Commun. Math. Phys. 54 (1977) 283, and K. Osterwalder, E. Seiler, Ann. Phys. 110 (1978) 440 (cited from memory; check before use).

**R5.** The release folder has no LICENSE file. Without one, others may read the code but not reuse it.

**R6.** Checked and right: 115 theorem names, 11 planted variants, 49 runs, all times (sum of the steps 2 h 48 min), the four code blocks letter for letter, beta = 4/g^2, "seven times", the description of `Model.lean`, Lemmas 14 and 12 and Theorems 14 and 15 as recorded in COMPARISON.md.

## Not checked

- Proofs were followed in the Slab files, Gap58 and Limit; elsewhere only statements. The proof of `large_box_058` was not read, and the LatticeGap folder only where cited.
- The fields of `Construction` against the source paper: taken from ../referee1/REPORT.md.
- Version 1 of Bhattacharjee et al. (whether it already has 1/4097 on this pair of boxes), the YM3_II manuscript, Maloney, Remondiere, rStation: taken from our prior-art files, not opened. SYLforge's proofs: statements read only.
- check.sh was not run and the package was not rebuilt. The numerical check covers finite groups in two and three dimensions, not four.
- E1 is an argument on paper, not refereed.

Files: slab_check.py, slab_check.log (RESULT OK); lean_checks.lean, lean_checks.log (exit 0, the three standard axioms).
