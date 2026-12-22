# Referee report on UNEQUAL.md (boxes with unequal sides, one inequality for (T_q))

Referee 1, 22 Dec 2026 13:46 (+0400). Adversarial reading against cym.txt (page numbers as in the file). The document was not edited; check_unequal.py was not opened (check.log was read).

## Verdict

**No false step found.** Lemmas 1.1, 1.3, 2.1, Props. 2.2, 3.1, 3.3, Theorems U, V, W and Corollary U' hold relative to the text (its Theorems 7.1, 8.1, 9.1, 17.4, 19.1, Props. 18.2, 34.1 and its one-step estimates), to
ML1 with its section 12, to B_PROOF P1, P2 and to COVER Theorems 3, 4. Read-off 4 is certified for the pages listed in "Scope". Two places are not fully written; both repairs are proved below (R1, R2). R3-R5 are omissions or wording.
The final inequality (*_q) is open, as the document says.

## Repairs, most serious first

**R1 (sections 2, 5: the class on which the step maps of the box R act).** Theorem V uses Cauchy estimates on disks and balls, density of finite lists (Lemma 18.4) and "put zero at level m+k". For this the maps F_m, e_m on **R** must be defined on a whole ball of a
Banach space. The space is not named. It cannot be all translation covariant families: if the D-part of x is not H-covariant, sum_i B_i need not be scalar and the output is not of the form (7.4). C3 is stated only for the outputs of a trajectory.
*Repair, proved.* Let X_m be the closed linear space of families on **R** with C1, E_i(1) = 0, zero affine Hessian on nonwrapping labels, and D_m-part H-covariant on lifts (complex coefficients allowed).
 (i) For x in the unit ball of X_m, x^D put on cube(l) is a family y in the text's class with ||y|| <= ||x|| (Lemma 1.3). So 3.1 applies to EVERY (z,x) in disk times ball, not only on trajectories. Hence sum_i B_i is scalar and e_m^{**R**}(z,x) = e_m^{cube(l)}(z,y): holomorphic and
 <= aa_m, because x -> y is linear of norm <= 1. (ii) By 3.1(a) the output D-part is the one of cube(l), so it is H-covariant, and the output is in X_{m-1}. The startup family is in X_N. (iii) 0 is in X_m. Finite lists made of whole H-orbits of D-classes and whole translation classes of the
 other labels are in X_m and dense in the sense of [p.207]. (iv) The remaining bounds use no H-covariance of the input (list below). So the Lipschitz constants (1/3, 1/(4r_m)), Lemma 18.4 and (c') hold on X_m. QED

**R2 (section 5, "Interactions", and section 7 item 3).** The bound ||x_m(b) - x_m(b')|| <= C|b - b'| starts from x_N as a function of the bare coupling, on **R**. That is the DISK form of the startup (holomorphic, norm <= 1/4) of [p.341], not Lemma 16.1 alone. Read-off 4 lists only Lemma 16.1.
*Repair.* Add [p.341] to Read-off 4(b). It holds on **R**: the startup "assembles without any integration" [p.341]; the row identity (16.2) is on label lifts [p.191]; long terms and flag groups are bounded by rooted sums; the short difference is a cover object as in section 15. Then Cauchy.

**R3 (section 2, table: missing entries; all harmless).**
 - [p.50-51] Lemma 8.2 (periodisation) is stated for Gamma_in = n_in Z^4. It is used by every "identity on every admitted torus". *Proof for Gamma = prod n_i Z:* the proof uses only that Gamma_out is a group of coarse translations, Gamma_in = L Gamma_out, that each cover point is
   uniquely (representative) + (element of Gamma), and absolute summability. No equality of the n_i is used. The symbol identities hold for all real p, so also on the mesh prod(2 pi/n_i)Z.
 - [p.97-98] mesh sums with R^4 and RZ^4, [p.110] "R coarse sites per side", [p.193] v_N = -log Z_W/|Lambda_N| (not used here): see the list below.

**R4 (table row "Inherited contraction": the threshold, made explicit).** Claim: every label with d_{M_f}(X) < L^{1/3} is nonwrapping at the shortest side, so (13.13) applies to it. *Proof.* If X is not nonwrapping, some point is at distance >= l/(10 a_m) from its anchor o in X,
 so d_{M_f}(X) >= l/(30 M_f a_m). The threshold 20(2C_L r_{m-1}+1) <= l/a_{m-1} gives l/a_m >= 40 L C_L r, and M_f <= 2r. So d_{M_f}(X) >= (2/3) C_L L > L^{1/3} for C_L >= 2. QED. So a non-subtracted, possibly anisotropic Hessian sits only in labels treated by (13.5) with spare weight.

**R5 (wording).** (i) "covariant under translations and H is false on **R**": only permutations that exchange unequal sides fail; reflections in the axes still act. (ii) Row "r_2', alpha": [p.99] proves the axis symmetry on finite CUBIC meshes and passes to the limit. "Not on a box" should read "on cubes only,
 to define the limit". (iii) Proof of Theorem W: (2q)^{-(q+1)} eta < 2^{-q}/(q+1)! needs no property of A, since (q+1)! 2^q <= (2q)^{q+1} and eta < 1.

## Attack 1: every use of the period or of the cube on pp. 110-193

| Kind | Where | Verdict on unequal sides |
|---|---|---|
| Patches and hulls must lift | 111-114, 117 (patches, axial gauge), 123 (gap, from 73-74), 133, 141-144, 162-166, 169, 181-185, 192 | shortest side only |
| Torus distance, windows, seeds, halos | 111, 115-116, 119, 124, 137, 142, 145, 157 | product metric; windows r/20 and halos up to 620r fit in the shortest side |
| Counting of positions | 118, 121, 125, 128, 149, 151, 154, 157 (12.10), 158 | always an upper bound by a full ball or by lifted length; true on every torus |
| Winding paths and chains | 111, 149, 162, 165, 170, 188 | per-root sums over lifts; "torus distance can only lower the weight cost" [p.165] |
| Identities including harmonic modes | 117 (10.13), 129, 150 (10.28), 171 | R3; no field is assumed flat or periodic in a special way |
| Colour invariance (kills linear and first-order terms) | 151, 165, 169, 171-173 | no axis enters |
| Finite volume sums | 136 (N_nt, |E'|), 159, 189-190 | finite on a fixed box; per cell 4 and 3L^4+1 |
| Volume R^4 | 174 (n_c), 179 (martingale over n_c blocks), 180 (R^{4(n-1)} modes) | only in the proof of Lemma 14.1. The array it bounds is one Laurent polynomial on the cover, the same at every period with l/a > 2R_rel, so the bound is inherited from cube(l). (The proof also runs directly with n_c = prod n_i) |
| Affine test | 165-166 (contraction), 186-187 | R4; "No periodic affine field is needed on the whole torus" [p.187]; the constant field is a gradient of a site function cut off outside the lift [p.165] |
| Signed permutations: averages | 41, 110-111, 121-122, 141-143, 181-184, 186, 188 | each is an average of additive identities; each member sigma R sigma^{-1} is a local rule and exact by itself. S_H is what the text does |
| Signed permutations: a conclusion drawn from symmetry | 184 (null tensor, n = 2), 187 (eps_kin) | 184: a cover tensor, and reflections alone suffice [p.41]. **187 is the only place where symmetry of the family on one torus is used**; repaired by 3.1 |
| Divisibility by four | 196 (reflection arguments only) | not used in the step. Boxes with sides in R_0 Z have all sides divisible by four in lattice units |
| Longest side | none | a longest side would enter only through finite-volume domination [p.159, 190, 209-210, 216], at one fixed box |

pp. 144-161 and 167-178 contain nothing beyond this table. Also checked: 194-197 (thresholds; partition bound counts sites, so n_m = prod R_i/a_m), 200-201, 207-217.

## Attack 2: exact equality of the couplings

- **It is the text's rule, not a change.** "less than one tenth of the shortest period" is literal on [p.16] and [p.44]; [p.187]: "For each nonwrapping label subtract (15.8)", "Labels already wrapping are unchanged", test "based on the max-norm box about the tagged root". For cubes "shortest" is empty, so the
  extension to boxes is a reading, but it is the literal one. The test box is H-invariant.
- **Same index set, same terms.** A nonwrapping label has diameter < l/(5a), so it is in D (also at m = 0, where kappa' = 1/5). Its constituents are in D by 1.2(iii) (rechecked with the L-1 term). Its coefficient reads only links on its support and collar [p.146-147, 154], with overlaps, windows, tags and Ursell weights
  read on the lift. Bijection of labels at a root: same lift, same l. So the two sums agree term by term. Labels in D that the text calls wrapping (between l/10 and l/5 from the anchor) keep their Hessian on both boxes, consistently.
- **Enlargement by the clover.** B_i belongs to the label before enlargement; it is counted even if the enlarged label is wrapping [p.187]. Same on both boxes.
- **No anisotropic counterterm is dropped.** All Hessians that are not subtracted stay in E'. Their rooted sum is <= C_J aa_m e^{-a_out l/(30 r a)} [p.187 with diam >= l/(10a)], and by R4 they contract by weight. (7.4) needs no second coupling. alpha and r_2' are cover data, isotropic by [p.99].
- 3.2, 3.3, 3.4: correct. In 3.4 the planted per-axis rule does produce different eps_ij (test C).

## Attack 3: scalar and convergence

| Step | Verdict |
|---|---|
| (1.1) on **R** | correct: [p.136], [p.169], [p.186] with n_c = prod R_i/a_{m-1}; sum_i F_i(1)/n_c is the sum at one anchor |
| 2.1 | correct. Same symbol, same limit; aliasing over (k_i R_i/a), k != 0, is <= C e^{-nu l/a}. The tree may be fixed since det does not depend on it [p.136] |
| U(iii), 4.2 | correct; rooted sums, so uniform in the longer sides. Sum <= theta_m(l) because ML1 has exponent 1/60 and constants 2C_L, 4M_m |
| U(iv), Lambda_1 <= Lambda/2 | correct, since W_m >= 1; v_0 = sum a_{m-1}^{-4} w_m, v_N = 0 |
| U' | correct: 1/2 + 1 = 3/2; P1 is applied with the smaller period R_0 |
| V, couplings | correct. l(**R**) = jR_0 needs cube(jR_0) started at beta_N(R_0;b): P1 gives the trajectory and P2(ii) with the roles exchanged gives convergence (two limits differ by d_m -> 0, then d = 0 by the one-period constants) |
| V, interactions | correct with R1, R2 |
| V, scalars | correct: term m is bounded by theta-type terms, summable against a_{m-1}^{-4}, uniformly in N, b; one-period clause (c') of ML1 section 12 is used, as it must be |
| V, integrals; (5.1), (5.2) | correct: |Lambda_0| = prod R_i; |sigma| <= 3/2 + 1/2 = 2 times Lambda(R_0); lower bound of [p.197] counts sites and is uniform in N and in the band |

## Attack 4: the final inequality

- Formula: e_{q+1} through permutations, prod_c Z(|c|;w)/Z(1;w)^{q+1} = prod_c rho(|c|) as the cycle lengths add to q+1. Correct, also q = 2: (1 - 3rho(2) + 2rho(3))/6. The bulk factor cancels.
- Shapes: time side up to q+1 <= 8q <= B, so all boxes have sides in R_0{1..B}. (T_q) is asked at time 1 only, and COVER's Theorem 3 needs nothing else.
- Threshold: X < tau_q lets one choose (2q)^{q+1} X < eta < A^{-6}; then r_q < (2q)^{-(q+1)} eta gives R_q <= eta by (L3). The gap log(tau_q/X)/(qR_0) follows by letting eta decrease; the hierarchy does not depend on eta.
- **One N_0, one eta.** beta_N(2^k R_0; beta-bar) is a bare coupling whose run at period R_0 ends at b_{k,N} with |b_{k,N} - beta-bar| <= eps(R_0): P1 with the pair (R_0, 2^k R_0), and eps depends on the smaller period only. By uniqueness [p.340] it equals beta_N(R_0; b_{k,N}). All b_{k,N} are in I, for all k and
  N. Theorem V is uniform on I and there are finitely many w. So N_0 and eta do not depend on k. Correct. It needs the supremum over I; the document has it.
- 6.1(a)-(d) correct. 7.7 is labelled not proved and not used. 6.2: [p.36, 71, 89] treat G with several components explicitly, and "simply connected" does not occur on pp. 14-420; accepted as a statement relative to the text.

## Attack 5: earlier corrections

ML1 section 12: (c') used; S' in the schedule; nonwrapping index set used (this is what makes 3.1 exact); the unusable R_0^4 Lambda -> 0 is not used. COVER section 7: one eta for all periods; range B; q fixed. B_PROOF section 10: strict eps(R_0) < r_b/2, supremum form, 2.62 U_m. No conflict found.

## Numerical test (ref_unequal.py, ref_unequal.log; 9 s, one process, own code)

A. Lemma 1.1 with balls of radius 1 on 9x15, 15x9, 8x21, exact cover numbers: 135 cases, 0 mismatches; planted long arcs: 14 of 40. B. Class D in exact rationals, 20,000 histories: 0 failures; planted constant 1/20 misses nonwrapping labels.
C. Kinetic extraction from closed-walk labels in 3D: boxes (8,12,24), (12,16,36) equal their cubes to rounding (4e-12 on 1e-3) in all three planes; planted per-axis rule: relative anisotropy 1.1e-1, 1.4e-2.
D. 4D product meshes, gapped anisotropic symbol: errors at n = 4, 8, 12 of size 1e-3, 1e-6, 8e-9, never larger for longer sides; planted gapless symbol: slow decay. E. Permutation formula, (L3): 0 failures in 400 exact spectra; planted (no signs; smaller constant): 400 and 389 failures. K, B, tau_q reproduced.
F. Toy recursion: max over 8 doublings of |b_{k,N} - target| = 0.253 at N = 3, 6, 12, 24, inside the bound; planted period-dependent error that does not decay in R/a: 0.15, 0.30, 0.60, 1.19, grows with N.
These are illustrations. The gas part was checked by reading only.

## Scope

Read in full: UNEQUAL.md, ML1_PROOF.md, both earlier referee reports, COVER.md, B_PROOF sections 1, 5, 10; text p.14-16, 36-48, 73-75, 98-99, 110-128, 133-205, 207-211, 214-217, 340-342 (first half of 342). In part: 50-51, 97, 129, 206, 212, 213. Word scan (period, torus, volume, symmetry, harmonic, mesh): 49-132.
Not covered: the truth of the text's estimates; p.52-72, 76-96, 100-109, 130-132 beyond the scan; Parts II, III; the paper's Theorem 4.2; ML1, P1, P2 and COVER Theorem 4 beyond consistency of use; novelty; whether (*_q) is true.
