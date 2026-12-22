# Referee 1 on PAPER.md (22 Dec 2026)

Internal adversarial referee (AI), not an outside expert. PAPER.md was edited twice while I read it (18:36, 18:46). Line numbers are those of the 18:46 version, sha256 5d9a340ec4eb. The mathematics did not change between versions; only line 9 did.
Scope: the deduction RELATIVE to the 15 Nov text ([p.N]) and to the component documents with their Revisions. The text's own estimates were not checked.
Source pages opened for this report: 14, 15, 22, 39-41, 48, 53-61, 77-79, 83-100, 104-109, 186-189, 194-217 (201 and 215 in part), 247-248, 262, 340-342, 400-402. Preprint 202611.1282 v4: PDF pp. 2-6, 9-11 and the statements (not all proofs) of Theorems 11, 12, 14, 15, 42, 43.
Own checks: check_ref1.py, check_ref1.log (one floating-point program, planted wrong cases, not proofs).

## Verdict

**No false step found in the main theorem, in Lemma 3.1 or in Section 5's conclusion.** There is one schedule and one trajectory, after two repairs in the proof of Proposition 2.1. The errors found are in the bookkeeping that the paper exists to do:

| # | Where | Problem | Repair |
|---|---|---|---|
| 1 | Prop. 2.1, line 94 and steps 8, 9 | The proof does not cover the source conditions: S'' cannot be "absorbed in K_d", and "source hulls small" is imposed (step 8) before the family is chosen (step 9) | choose the reference level m_d for it; proof in section 2 |
| 2 | Table 2.1, lines 50, 58, 60, 66 | r_m still has two meanings. With the r_m of rows S' and Per, condition S34 (sum aa_i/r_i < 10^-3) can never hold: the sum diverges | second letter for the disk radius; section 2 |
| 3 | 6.4 and line 252 | The prose-only list is not complete: three items missing | list them; the limsup form of (a) and (b) removes two of them (section 5) |
| 4 | Lemma 5.1 (ii), line 176 | "All are even" and "the relative error is ..." are false as written, harmless | three lines, section 3 |
| 5 | 6.1, 6.2, 8 | graph and grades inaccurate or out of date | section 6 |
| 6 | line 9 and twelve other places | prior art understated, or credited for results the paper does not contain | section 7 |

## 1. Lemma 3.1 and the gap constant: CERTIFIED

Recomputed: s = 0.01098990, 90 s = 0.98909106 <= e^-0.01095 = 0.98910973. The base shape L; (2L)^3 is the same in TARGET Theorem 2, in P, and in Prop. A(i), where p(r;2r,2r,2r) = P(r). P(L_k) <= 1/108 from k = 7 (k = 6 fails: 0.01103), so D(L_k) is bounded from k = 8.
k = 10 is the first k below 2^-13 and 1/6912 (k = 9: 4.4e-3). 2000 * 2431/2025 = 2401. I redid (2.1), A(i), A(iii) and steps (1)-(4) of TARGET 2.1 by hand; all correct. Threshold 1/45 does not close (s = 0.011237 > 1/90).

*The coupling window.* The repair in 2.3(1) is right. Under (a) the test holds at side R_0/a_N at the coupling beta_N(R;bbar) for every admitted R >= R_0 and N >= N_0 (P1 with R_0 the smaller period). Lemma 3.1 works at that one coupling. So no window at 2^10 R_0 is needed. In ML2 Theorem 3 the condition (6.1) is used only in its
step 0, to obtain D <= eta < 2^-13 at the couplings beta_N(R;bbar). Steps 1-5 then use base 2^10 R_0 in the sums d_j, and R_1 in {2^k R_0}, k large. Nothing else changes.

*Which periods.* The bound with constant gamma/R_0 - log(2401)/(2^k R_0) holds for admitted R >= 2^11 R_0 (then some k >= 10 has 2^k R_0 in [R/4, R/2]). Line 104, "extends the constant to every period", should say so. Only R -> infinity is used, so m >= 0.01095/R_0 >= 0.0109/R_0 is correct for all continuum limits.
Remark: the sharp rate is -log(90 s) = 0.0109689 > gamma, so from k = 19 the term log(2401)/L_k is absorbed and the ratio bound is e^(-gamma/L) with no correction.

## 2. Schedule: one trajectory exists, after two repairs

I compared every row of 2.1 with ML1 (1, 12), UNEQUAL (1, 2, 4, 7, Rev. 1), ML2 (1-3, 8), DERIVATIVE (2), TWO_CUTOFFS (1, Rev. 1, referee1 section 5), B_PROOF (5.2, 10) and p.194-196, 211-212, 215, 340-342, 400-402. No other condition of these documents is missing.
The upper bounds on L_m are as listed (a_m >= c a_(m-1)^2 and log L_m = o(s_(m-1)): p.22); all are delays, and p.402 says itself that expressions in s_0 = 0 are finite-constant checks. (s2) with eta_j -> 0 is a lower bound on L(j) by constants fixed before L (p.90, p.189, p.195). (s5): exponent 45 = 8 + 36 + 1, from d^8 B^4 log h with d ~ log h, B ~ d^9.
Point inversion is central in H. No circularity in steps 1-7.

**2.1 Families (first unjustified step of the paper).** Line 94: S' and S'' depend on the weight d; "only finitely many levels have J_m < d; they are absorbed in K_d". This is correct for S' (inequalities with a constant). It is not for S'', which says that the step hypotheses HOLD with reserves: where they fail there is no bound to absorb.
Also the row Per contains "source hulls small". This depends on the family (hull radius C_d r_(m-1), stencil Y_d), but R_* is fixed in step 8 and the family only in step 9.
*Repair.* Drop "source hulls small" from Per. In step 9, given d, let m_d be a level such that for all m > m_d: (i) J_(m-1) >= d + 3 and the lists for weight d are in force; (ii) (C_d r_(m-1) + diam Y_d) a_(m-1) <= R_*/80.
It exists: J_m is nondecreasing and tends to infinity, and by S' and bh_m <= 2 bh_(m-1) the left side of (ii) is at most K_d bh_(m-1)^2 e^(-s_(m-1)) plus a multiple of e^(-s_(m-1)), which tends to 0. By (ii) the canonical hulls and the stencil are R-small in the sense of ML1 2.3 (kappa >= 1/20) for every admitted R >= R_*.
The source recursion is used only at the steps m = m_d + 1, ..., N (ML2 (1.4), (4.1)), so S'' is needed only there, where (i) gives it. The text has the same rule: include weight d "once J >= d + 3" and "choose its reference level m_d once" [p.400]. So "all weights <= j" on line 94 should read "all weights <= j - 3". QED
Nothing in the gap statement depends on this; only step 5 does.

**2.2 The letter r.** Line 50 says double letters have been separated. In rows S' ("radius r_m") and Per, and in step 2, r_m is the localisation length (log bh_m)^2 [p.195]. In row S34, r_i is the coupling-disk radius c_* bh_i^(1-eps) [p.217, 341]. Since aa_i = bh_i^(-1/10+nu) and bh_i grows linearly in log(1/a_i),
sum aa_i/(log bh_i)^2 diverges, while sum aa_i bh_i^(-1+eps) converges (exponent 11/10 - eps - nu > 1) and is small for large bbar. *Repair:* write rho_i for the disk radius in S34. (Harmless double letters: K = depth, constant, K(q); S = condition and tail; P = box number and Taylor order.)

## 3. Section 5: conclusion CERTIFIED, three lines missing in Lemma 5.1

**Lemma 5.1.** (i), (iii), (iv) correct; the bounds quoted are on p.54, 56-57, 107 with constants fixed before L and uniform in the depth. In (iv) also s_m depends on the depth; its relative change at the alias k_l is O(x_m^2 |k_l|^2), so (8.14) keeps the factor e_m. In (ii):
- *Phase.* The line filter is T_M(u/M) = M e^(i(M-1)u/(2M)) B_M(u/M) [p.198]. Its phase depends on the depth through e^(-iu/(2M)): this is LINEAR in u x_m, not even. It is harmless because the covariance is diagonal and contains only f_i f_i^* (17.1), where the phase cancels, also after continuation. Say this.
  Test: the metric changes by a factor 9.0 per level; with the adjoint left out (planted) only by 3.0.
- *Missing factors.* Depth N also has denominators sinc(u/(2M_N))^(J_N), J_N <= J_m + N - m, and both depths have the lattice Laplacian M^2 Delta(u/M). They are 1 + O((J_m + N - m)|u|^2/M_N^2) and 1 + O(|u|^2/M^2). Since M_N >= 3^(N-K)/x_m, the first is O((J_m + K - m)|u|^2 x_m^2).
- *Range.* The relative error is C_J(1+K-m)|u|^2 x_m^2 only while this number is <= 1. For larger |u|, still below 1/x_m, the power sinc(u x_m/2)^-(J_m+K-m) is not close to 1. Repair: by p.199 every term at either depth is <= C_J omega(l)^2/(1+|l|^2), so the terms with |u|^2 > 1/((1+K-m)x_m^2) sum to at most
  C_J (1+K-m) x_m^2 sum_l |l|^2 omega(l)^2/(1+|l|^2) <= C_J (1+K-m) x_m^2 (J_m >= 4). Same bound e_m. QED

**Proposition 5.2.** Checked against (9.22) [p.86], the tables on p.87-88, p.89-90, (9.25), (9.36), (9.47), p.107-109, Assumption 18.1(2) and p.205-206.
- The list of depth-dependent inputs (ell at two levels, A_0, r_3, r_4) is complete. The predictor and frame depend on L and J only [p.108, 205]; L_0 in Q_0 is pure gauge data (9.9).
- Every factor enters the sums of p.86-88 through its own norm, including the fine differences of A_0 that Lemma 5.1 provides. The output r'_3 enters r'_4 linearly. The width eta(J,J') is chosen without the input decay rates [p.90 (1)], so no width is lost from level to level.
- The loop part is C_L times differences: (9.36) with Q of (9.26) and G_U, at the common gap (9.20). The kinetic jet alpha K' is a second derivative of the same symbol. Correct.
- Solving: V(m-1) <= D_J L^-eta V(m) + D_J L^(2-eta) e_m x_m^-(2-eta) is right. Powers of bh_K: at most 1/16 for u_3 and u_4, 1/8 for u_2, plus at most about six stage constants nu <= 1/100: below 1/4. The loop bound Y_m = 2 varpi^(c_loop) must be counted among the "stage constants <= bh^nu" of (s3); it can be [p.195].
- Test: the recursion with equality stays bounded over 300 levels for D_J = L^(eta/2) and blows up for the planted D_J = L^(2 eta).
- Use in TWO_CUTOFFS Lemma 2: bh_K^(1/4 - 4 + 2 eta) <= bh_K^(-3.25) for eta <= 1/4. Correct. The closing remark on weaker rates is also correct.

So read-off 2 of TWO_CUTOFFS (Revision 1, item 6) is closed by Prop. 5.2, relative to the displayed formulas. The statement that EVERY step map is given by them is a reading of p.86-109, not one displayed sentence. "Last undisplayed input" would be wrong: read-off 4 and the mirror average (section 5) remain.

## 4. Main theorem

- **(a).** The hypothesis is well posed: both boxes at beta_N(R_0;b), closed window, strict inequality, limit uniform and continuous (UNEQUAL V). P <= D: P is the last term of the telescoping. e^(-1/46) = 0.97850. Step 3 is correct, with one N_0. Steps 4, 5 as in section 1.
- **(b).** Agrees with COVER 5.1-5.5 and UNEQUAL Theorem W: B(q), A(q), K(q) = 2, 10, 51, tau_q, at most q^2 phases, the bound log(tau_q/X_q)/(q R_0). log10 tau_1 = -56.5, log10 tau_2 = -115.7.
- **(c).** D = 8 + 4 + 2 + 1 = 15 terms p <= 2S gives the factor 30. Order of choices correct: M = a_K^-z, z < d/4 < 1/2, lattice side a_K^-(1+z), and b_K = b_1 s_K(1+o(1)) is displayed [p.197]. D_N(M;b) <= 2^-14 for all N >= K on the window gives D < 2^-13 and (a) at R_0 = M. The printed contraction gives 5/4.
- **Exponent.** From p.14: -tr_ad(XY) = (h/T) d_rho <X,Y>, so C_A = h d_rho/T, b = d_rho/(T g^2), C_0 b = 24 pi^2/(11 h g^2), equal to 1/(2 b_0 g^2) with b_0 = 11 h/(48 pi^2). All rows of the table are correct. SU(2): C_A = 8, C_0 = 2.6917, (3/2) C_0 = 36 pi^2/88 = 4.0376.
- **(c) needs the trace, not only lambda_2/lambda_1: correct, and more can be said.** *Example (T >= 0, Z symmetric in the sides).* Sides in multiples n_i of X lattice units, r = e^-1, g = floor(e^(b X^3)), log Z = sum_i (n_1 n_2 n_3 n_4/n_i) log(1 + g r^(n_i)). In each direction Z is the trace of a power of a positive operator:
  a constant times the tensor product over the cross-section of copies of diag(1, r, ..., r) (g times r). So lambda_2/lambda_1 = e^(-1/X) per lattice unit on EVERY box, and the crude bound S(X;w) <= e^(C b |w|) holds too. But D >= 32 n^3 log(1 + g r^n) >= 32 n^3 log 2 for all n <= log g, that is up to fine side about b X^4.
  So in this class (sides in multiples of X) a uniform ratio bound with length X gives no trace bound below side b X^4: up to a factor 4 in the exponent, against the 3/2 allowed. It is not a statement about the Wilson theory. The paper's wording ("by the arguments given here") is right; the example may be cited.

**Repair that shortens the list of inputs.** Replace "lim_N" in (a) by: limsup_N sup_b P_N(R_0;b) < 1/46 on the window; in (b) by limsup_N of the same maximum X_q^N < tau_q. The proofs of steps 3-6 use only "the lattice test holds for all b in the window and all N >= N_0". This follows directly.
So under (a) and (b) the existence of the limits, the scalar clauses ML1(c),(c'), and the blocking step on unequal boxes are not needed; only ML1(a),(b),(d) and the sums U_m, through P1 and P2, on cubes. The limits are needed only to call the hypothesis one inequality in the continuum.
Under (c) the limsup form comes directly from Theorem A (D_N <= 2^-14 for all N >= K). There the scalar BOUNDS ML1(c),(c') stay, through (5.1) of TWO_CUTOFFS, but not its convergence.

## 5. Prose-only inputs (6.4): three are missing

8. **Convergence of the scalar.** B2 and Theorem V use that w_m^(N,R) converges on fixed inputs as N -> infinity. The text states Lemma 18.4 only for F_m and e_m, and excludes the scalar from its statements [p.210, 212]. The argument is in the prose: componentwise convergence and "constant extractions" [p.209], one majorant "including the translation sums" [p.210],
   "scalar and kinetic terms" [p.216]. Used for the existence of the limits in (a), (b). Not used in the limsup form or for (c).
9. **Startup on the coupling disk, on unequal boxes** [p.341]. Named in UNEQUAL Revision 1 (R2) as an addition to its Read-off 4. Used for continuity in b in Theorem V.
10. **The averaged rules (Mirror, S_H).** That Theorem 7.1 and the contraction survive when each family is replaced by its average over inversion is read-off 6 of TWO_CUTOFFS. Item 7 covers the schedule, not this. The averages themselves are used by the text [p.143, 186, 190]. Used for exponent 3/2; without it 5/4.

Consequences. Line 252, "items 1, 2, 3 and 7 are the whole list" for the cubic form of (a): true for the limsup form, false for "lim_N D" (add 8). Line 248 (item 5): "used only for the existence of the limits of ratios". Line 232: uniqueness uses items 1, 2, 3, 6, 7, not only 6. Line 233: Theorem A uses 1-4, 7, 10.
The last sentence of 6.4 (nothing prose-only if the test is proved directly at beta_N(R;bbar)) is correct: B1 uses F1-F7 only.

## 6. Dependency graph and grades

- 6.1: missing arrows: Lemma 3.1 (test at every period) --> one limit for all periods; P1 --> Theorem A; text (reflection positivity p.260-261, block kernel p.340) --> Theorem A; the q-level test --> step 4 directly, not through Lemma 3.1.
- 6.2 and line 218 are behind the repository. A folder step-a/final now states the 1/46 test, the test on two cubes and the q-level test for the Wilson integral itself (gap_of_one_box, gap_of_two_cubes, gap_of_weak_test), and tails for sides in one window of ratio 4 (tail_all_shapes).
  I did not compile it, and it contained no log when I read it. If it compiles, "the join is not yet one Lean theorem" (lines 224, 262) and "abstract family" (225) are out of date, and the shape part of Lemma 3.1 is covered.
- Lines 218 and 268, definitions "not read by a second person", "Lean files none": the definitions were read by an internal AI referee (step-a/referee-definitions). Say "no human".
- Line 7 refers to "section 6 says none"; the entries are in sections 6 and 8.

## 7. Prior art: sentences of PAPER.md that must change

From the preprint itself (PDF pages): its datum is 2 log Z((2T)^3 x T) - log Z((2T)^4) <= 1/4097 (p.3), which is P(T) <= 1/4097, the same quantity as in (a). Theorem 12 (p.81): then a gap log(63/32)/T = 0.677/T on every spatial cube of side >= 2T and on every box with all sides in one interval [2^(i+1) T, 2^(i+2) T), and a trace bound.
Theorem 14 (p.84): one phase, unique vacuum, spectrum in {0} u [m, infinity) for the continuum, if the test holds at every large period at the coupling used there. Theorem 15 (p.87): the same for every limit along subsequences, for a compact simple group. Theorem 43 (p.194): zero-free regions imply this for every compact simple group. The repository's prior-art/COMPARISON.md says the same.

| Line | Now | Must say |
|---|---|---|
| 9 | "one-box reduction for SU(2)" | the main theorem is stated for SU(2), but the test and its passage to the continuum hold there for every compact simple group (Theorems 14, 15, 43) |
| 9 | "the same pair of tori" | "the same quantity P as in our hypothesis (a)"; also that unique vacuum, one phase and the spectral statement are there |
| 9 | "the implication from zero-free regions to the gap ... The 45 degree limit ... The lattice gap at a fixed twisted torus is in T. Misumi" as parts "not new here" | none of these is in PAPER.md. Say "results elsewhere in this repository", or delete |
| 7 | "Section 5 and Lemma 3.1 are new in this paper" | "were written for this paper". The kind of statement in Lemma 3.1 (one box controls all larger boxes and nearby shapes, explicit rate) is Theorem 12 of the preprint at threshold 1/4097 |
| 15 | "If one state dominates that trace on one box, positivity and the freedom to choose the time axis force ..." | add: this mechanism is in the 2D O(4) paper and, in four dimensions, in the preprint (Theorems 11, 12) |
| 17-19 | item 3, "The lattice gap must pass to the unbounded renormalised fields" | add: done in the preprint under an existence hypothesis; here for the fields of the text, by its slab bounds |
| 21 | "These parts were proved in separate documents" | add: the lattice step and part 3 are earlier in the preprint |
| 113-117 | hypothesis (a), no source | add: with 1/4097 in place of 1/46 this is the "one-cube datum" of the preprint; it is asked here at one period on a window, there at every large period |
| 131-134 | Main Theorem under (a) | add: gap, unique vacuum and one phase, given the test at every large period, are Theorems 14, 15 of the preprint. Different here: 1/46, one period on a window, convergence along all periods |
| 143 | "new here, no referee" | "written for this paper", and "one internal referee" |
| 151, 157 | steps 1 and 4 without a source | cite Theorems 11, 12 at step 1 and 14, 15 at step 4. "One box controls all larger boxes" is the title of their Theorem 11 |
| 167 | step 7: every G through the cover | add: the preprint applies its test to every compact simple group directly |
| 222-226 | "own Lean", "paper" | add: "own" means our proof files, not a new theorem |
| 256 | (a), (b), (c) "are open for every G" | add: the preprint also leaves its inequality open at weak coupling |
| 268, 270 | table rows for steps 1, 3, 4 | add the reference |

I found no counterpart of the following in the parts of the preprint I read: comparison of two periods, the q-level test, two cutoffs, section 5. This is not a novelty statement.

## 8. Not covered

The estimates of the text; proofs of the component documents beyond the uses above; compilation of any Lean file; the preprint's proofs; the objection NIETOA-3. Nothing here bears on whether (a), (b) or (c) holds.
