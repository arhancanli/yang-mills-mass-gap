# Referee 5 on PAPER.md, version 8, with APPENDIX.md and SUMMARY.md

23 December 2026. Internal AI referee, not an outside expert. I read PAPER, APPENDIX and SUMMARY completely and redid the proofs before opening referee4. I opened no page of OpenAI's text ("the text") and built no Lean file.

## 1. Verdict

**I found no error in the Main Theorem, in its constants, or in any proof that is complete in the paper** (Propositions 2.1 and 5.2, Theorem 3.0, Lemma 3.1, Appendix H). The implications between (a), (b), (c) and the three forms are as claimed, relative to the text and to the component files. The paper does not claim the mass gap and a careful reader cannot think so. What is wrong is in statements *about* the results: three sentences are false as printed (all harmless, two of them understate what is known), and two leave out a condition. One correction of referee4 was carried out in version 7 and undone in version 8. The step made in this version, the gap 0.0123 up to b = 0.91, is right.

Counts: ERROR 3, GAP 2, WORDING 9, REMARK 5.

## 2. Findings

**1. ERROR. PAPER line 96 (Theorem 3.0, smaller boxes); CHANGES.md, version 8, "Corrected", first item.** "For L = 17, 18, 19 the constant 0.01 rests on one program" is false. Three programs have it: prior-art/overlap/referee1 (E8), referee4 (check_ref4.log: "0.058 with gap 0.01/L closes for L = 17..400") and mine (allsizes5.log: every L from 17 to 256; it does not close at L = 16). Referee4, R12, asked for "(two programs)"; version 8 went back to the older report and called that a correction. Replace the sentence by:
> For L = 17, 18, 19 the constant 0.01 is checked by three programs and not in Lean, which has 0.001 there.

In CHANGES.md mark the item as withdrawn.

**2. ERROR. PAPER line 198 ("Not covered").** "and with 1/46 also boxes with very unequal sides" is false since the 0.058 files exist. The theorem `gap_of_one_box_030` (Wilson58.lean, line 125) holds for every L >= 1 and every shape with sides at least 2L, and 1/46 < 0.030. Replace "boxes with sides below 2L, and with 1/46 also boxes with very unequal sides;" by:
> boxes with sides below 2L;

and at the end of line 195 add:
> Since 1/46 < 0.030, the theorem with 0.030 in the next item gives more: x_i <= e^(-0.03/L) x_1 on every transverse box with sides at least 2L, of any shape.

**3. ERROR. PAPER line 206.** "All 42 files ... passed a second time through Lean's kernel." Both logs say "leanchecker on 40 compiled files". The other two files contain only imports, so nothing is missing, but the number is wrong. Replace the first sentence by:
> All 42 files compiled from an empty folder, with the three axioms, and the 40 of them that contain proofs (the other two only import these) passed a second time through Lean's kernel.

**4. GAP. PAPER line 200.** "For SU(2) its hypothesis is open for d <= 0.2575 and false for larger d." The second half uses LADDER, Corollary 2, which is proved only relative to the text. In a paragraph headed "machine-checked" it reads as unconditional. Replace by:
> For SU(2) its hypothesis is open for d <= 0.2575. For larger d it is false, relative to the text (section 8, lower bound on the length); this is a paper argument, not in Lean.

**5. GAP. PAPER lines 271 and 275.** "A computer-assisted proof with two programs" does not say on what the proof rests, nor what the two programs share. INTERVAL.md, 2.8, 3 and 7, and its referee do. After "confirms the sums." add:
> The rounding bound assumes standard floating-point arithmetic of the processor, the compiler and the linear algebra library. The programs share the formulas of SEEDS3.md, the tables of shell sums for the states of higher energy, the cut-offs and the list of cells, so an error there would be in both.

**6. WORDING. PAPER line 235.** "The word keeps the older threshold 1/46, which is enough at every size T >= 1" is no reason: 0.030 is enough at every size too (Theorem 3.0). The real difference is doubling. My recursion bounds P(2T) by 0.0199 if P(T) <= 1/46 at T = 1, and by 0.0428 if P(T) <= 0.030. Replace by:
> The word keeps the older threshold 1/46. It is enough at every size T >= 1, and at every size a box that passes still passes after doubling. (0.030 is enough at every size as well, but for T = 1 our bound for the doubled box is then 0.043.)

**7. WORDING. SUMMARY line 17.** "the corrected version of the second was not read again" suggests that the first corrected version was. SEEDS2.md says the referee has not seen the revised text, and PAPER line 271 says it of all. Replace by:
> (two programs, one internal AI referee for each part; no referee has read the corrected versions)

**8. WORDING. PAPER line 300, last sentence.** The arithmetic is right ((0.91 - 0.3626)/0.1717 = 3.2). But the sentence puts tests on boxes of side 2, 65536 and 4 x 10^7 and statements in infinite volume on one scale, just after the paper says they are different statements, and it can be read as "four doublings are missing". Replace by:
> All the ranges named above end between b = 0.3626 and b = 0.91. In form 3 one doubling has to raise b by more than 0.1717, so this whole interval is worth about three doublings, while the chain of 7.2 needs at least about 10^(2.5 x 10^9) of them (constants put to one).

**9. WORDING (credit). PAPER lines 96 and 275.** SYLforge's table already has rows for L = 1, 2, 3, 4 (0.030, 0.044, 0.049, 0.052) and L >= 64 (OVERLAP 1.3). The paper credits only the case L >= 256. In line 96 add at the end:
> SYLforge's own table has the thresholds 0.030, 0.044, 0.049, 0.052 at L = 1, 2, 3, 4 and 0.055 for L >= 64; the statement for every size in between is ours.

In line 275, after "0.0445 is a sufficient threshold (SEEDS, section 2; 0.04445 in Lean, 6.2", add "; 0.044 in SYLforge's table".

**10. WORDING. PAPER line 202.** "This is proved in Lean" follows a heading that ends in "the gap of the limit theory". Replace by:
> This implication is proved in Lean; the test and the facts on the construction are its assumptions. The statements are being read by a referee.

**11. WORDING. PAPER lines 183 and 184.** "one, with his own program" is out of date for the paper proof of Theorem 3.0 and for 0.035, 1.30, 6.70: overlap/referee1 and referee4 both derived them again, and so did I. Lemma 3.1 with 0.058 and Remark 3.3 were also checked by all three. In both rows replace "one, with his own program" by "three, with their own programs (overlap/referee1, referee4, referee5)".

**12. WORDING. PAPER line 9.** "1 - e^(-P) <= 1/48, that is P <= 0.0210": -log(47/48) = 0.02105. Write "P <= 0.02105", as in OVERLAP.

**13. WORDING. APPENDIX line 97.** Delta(Q_0^-1) = -Q_0^-1 (Delta K_kin) Q_0^-1 is not an identity when both inverses have the same depth. The argument is right. Add after the formula:
> (one inverse at depth N, the other at depth K; both obey (9.21))

**14. WORDING. The letter b.** It is a bare coupling in D_b(n), X(b), P(T;b), Theorem 3.0 and form 3, a coupling at unit scale in beta_N(R;b), P_N(R_0;b), D_K(M;b) and in both windows, and a small number in C(b) of Appendix H. Step 6 (line 144) uses the first two meanings in one paragraph. This is not among the "harmless double uses" of APPENDIX line 13. At the end of "Box numbers" (after line 42) add:
> *Two meanings of b.* In D_b(n), S, X(b), P(T;b) and Theorem 3.0, b is the bare coupling. In beta_N(R;b), P_N(R;b), D_N(R;b) and wherever |b - bbar| occurs, b is the running coupling at unit scale; the bare coupling is then beta_N(R;b).

In Appendix H write C(h) and h for the auxiliary number.

**15. REMARK. The rate 0.07 can be proved on paper in four lines** (PAPER line 84; APPENDIX line 232). My program gives 0.0733 for the seven sizes, at L = 10^6 and in the limit (stages5.log, extra5.log). Text for Appendix H, end of step 8, in place of "*A better number, only in Lean*":
> *A better number.* Step 6 can start at any size tL with z = z_(tL), c = 3C(e^-z) and slope (z - c)/(tL), up to terms that vanish as L -> infinity. At the next size t'L this gives z' >= (z - c) t'/t + c, with a smaller c from there on. From z = 3.5104 at t = 1 the sizes t = 2, 3, 5, 8, 14, 25 give z >= 3.545, 3.588, 3.683, 3.848, 4.217, 4.970 and the final slope (4.970 - 3.137)/25 = 0.0733. So m >= 0.07/R_0 at the threshold 0.058. The Lean files have the same number for L >= 10^6. With infinitely many steps the method gives about 0.096.

Then "proved only in Lean" can be deleted in PAPER line 84 and SUMMARY line 15. The new text needs a second reader first.

**16. REMARK. The step from 0.85 to 0.91 (line 275) is right.** The corollary uses only P(2;b) <= 0.0444 at the coupling in question, and nothing on the range of b. The bounds are 0.04439 and 0.04424. My recursion, for boxes of any shape with sides at least 4, gives 0.01233 from 0.0444 and 0.518 from 0.02171; gap2.log has 0.01231, and 0.5171 from 0.0218.

**17. REMARK. Line 241.** kappa > 0.247674 gives d > 0.171675, not d > 0.1717. Write "(so d > 0.1717, rounded up)" or "about 0.1717".

**18. REMARK. Line 247.** With `gap_of_one_box_030` the lattice gap after the induction holds on every shape, with 0.03 in place of 0.0109. It would be a short addition in Lean.

**19. REMARK. Lines 63 to 80: conditions that are stated, but far from the place where they are used.** (a) needs R_0/a_N even for Remark 3.3; it is, because R_0 is a multiple of 4. The form at the end of 6.1 needs R_0 to be an integer only, not an admitted period. One clause at each place would do.

## 3. What was checked, and how

**Proofs line by line.**
- *Theorem 3.0, Appendix H, steps 1 to 9.* Every inequality derived again by hand: the derivative of e, convexity, Jensen, monotonicity in p; monotonicity of E; the two brackets of step 4; three sides, then time; the closing induction (also that z_s - c/s increases, so the bound b is not reached). Correct.
- *Lemma 3.1.* Both parts correct. I also derived Proposition A (i), (iii) of B_PROOF again: 2.6 x 935 = 2431, 27 x 64 = 1728, 1.137 x 1728 < 2000. TRANSFER, Proposition 1: 0.02272, 0.04750, 0.10402, then 87.7 <= 90. Correct.
- *Proposition 2.1.* The order of choice has no circle: every line uses earlier lines only, and every upper bound on L_m is a delay. Correct as an argument on the conditions listed; that the list is complete is a claim about the text.
- *Lemma 5.1, Proposition 5.2.* Recursions, telescoping and count of powers correct (1/8 plus small powers, below 1/4; 1/4 - 4 + 2 eta <= -3). Relative to the displayed formulas, which I did not open.

**Numbers (check5.py, recursion5.py, extra5.py, allsizes5.py).**

| Paper | Found |
|---|---|
| 0.035, 1.30, 6.70 | F = 0.03535, 1.3084, 6.7019 |
| end point 0.0594 | 0.059426 |
| 4.037, 4.0376; d > 0.1717; 0.2575 | 4.037565; 0.171675; 0.257512 |
| 0.19 and 4.9 per cent | 0.190; 4.85 |
| 453 L | 2e^-4.53 = 0.02156 <= 1/46; 452 fails |
| "within four doublings" | 3.19 |
| k >= 7, 8, 10; 1.7e-5; 1250 L | right |
| K(q) = 2, 10, 51; tau about 10^-22, 10^-87 | right |
| L >= 256; L >= 17; 0.030 at every L; 0.0445 at L = 2 | close; L = 16 does not |

**Logical chain.**
- *Step 3* uses Proposition 4.1 with R = R_0 and the target bbar at the later period. The window is that of the period R_0, and N_0 does not depend on R. Right.
- *Step 4* needs only the bound on lambda_2/lambda_1 and a tail that is uniform in N, at R >= 2R_0. Right.
- *Step 5* needs D < 2^-13 at beta_N(R;bbar); Lemma 3.1 gives it from 1250 R_0 on. Right.
- *Step 6* first fixes K, then N -> infinity. (c) is used at one K, for M/a_K = a_K^-(1+z), z < 1/2. Right.
- *(b) with q = 1 gives (a).* Right. *Form 3 gives 2, 2 gives 1.* Right. *The finite variant gives 1:* M/a_K >= 2^11 S_n gives D_K <= 1.3e-5, enough for Theorem A.
- I found no hypothesis of the Main Theorem that is used silently.

**Outlines against files.** Step 2 agrees with ML1 (Theorem ML1, Proposition 3.1, Revision 1) and B_PROOF 5.2, with the constants 1/3, 1/(4 zeta), 4aa/3 and 20/17. Step 3 agrees with P1. Step 4 agrees with TRANSFER, Lemmas A, B, Proposition 3 and Theorems 1, 2. Steps 5 and 6 agree with the statements and revisions of ML2 and TWO_CUTOFFS. The items of 6.4 match the read-offs named there. Nothing that is only outlined, computed or assumed is called proved, apart from findings 4 and 5.

**Sections 6.2 and 8 against sources.** All numbers for b <= 0.91 agree (21, 24, 1200 and 600 cells; 0.04412, 0.04439, 0.02171, 0.04424, 0.04397, 0.064). The same holds for 0.515, 65536, 2.7 x 10^-4, 0.685, 131072, 1.21, the weak-coupling table, the numbers of section 9 on the two ends, and the Lean statements quoted, except findings 1 to 3.

**Referee4.** carried5.py compares every replacement text with the files. R1 to R6, R8, R9 and R13 are in, word for word up to small additions. R7, R10, R11, R14 and R15 are in with later facts, which is right. **R12 is in for lines 66 and 235, but its third part was undone (finding 1).**

## 4. Ten places where a first reader gets lost

1. **Status, before the first bullet.** The reader meets names before the claim. Add:
> *In one paragraph.* Take one periodic box of fixed physical size. Suppose one quantum state dominates it, in the sense that one ratio of partition functions is close to 1, on all fine lattices and in a small window of couplings. Then one state dominates every larger box, and the continuum theory built from these lattices has a mass gap. We prove this "if ... then". Nobody knows how to prove the "if".

2. **Line 9.** The test is defined inside the history. After "Z is the partition function of the periodic box with the given time side and transverse sides" add:
> P(L) is never negative, and it is zero exactly when a single state carries the whole partition function.

3. **Line 48, theta_m and aa_m** come before the proposition that defines them. Begin the paragraph with:
> A larger period changes each blocking step a little. theta_m(R) bounds this change at level m, and eps(R) below bounds the total effect on the coupling at unit scale. (Precise form: Proposition 4.1.)

4. **Lines 62 to 66, which coupling?** After the display add:
> Here b runs over couplings at unit scale; the lattice partition functions are taken at the bare coupling beta_N(R_0;b). The window is there because the same bare coupling, used at a larger period, ends at a slightly different b.

5. **Lines 68 to 73.** After "at most q transfer levels matter on these boxes" add:
> (If t_1, t_2, ... are the shares of the levels in Z(R_0;wR_0), the signed sum is the elementary symmetric function e_(q+1)(t), which vanishes when only q shares are nonzero.)

6. **Lines 185, 202, 176: "the test in the form at the end of 6.1"** is used as a hypothesis but has no name. After (a) in section 3 add, and then refer to (a'):
> **(a') The same test at the later couplings.** For one integer R_0, for unboundedly many periods R and for infinitely many N at each of them, P(R_0/a_N) <= 0.058 at the bare coupling beta_N(R;bbar). By step 3, (a) implies (a'). (a') alone gives the gap, one vacuum and one phase along these periods, but not independence of the periods.

7. **Line 116, step 1.** Replace the third to fifth sentences by:
> Let S be the sum of (lambda_i/lambda_1)^L over all levels but the first. Making the three transverse sides twice as long multiplies S by about 2^3 = 8 (by at most 9.4 when S <= 1/90). Doubling the time side then squares it, which gives at most 90 S^2. This is below S when S < 1/90, and P <= 1/46 gives S <= 0.01099 < 1/90. Growing the box by about one site at a time wastes less and allows 0.058 (SYLforge).

(The present "cost, about 4^3" is the factor after squaring, 8^2 = 64. The text does not say so.)

8. **Line 144, step 6.** Before "Now let X(b)" add:
> There are two demands on the box side M. It must be long compared with X, so that D_K is small, and short compared with a_K^(-1/2), so that Theorem A carries this to finer lattices. Both are possible when X is shorter, by a power of a_K, than a_K^(-3/2) lattice steps. This is where 3/2 comes from.

9. **Line 249, the finite variant.** The statement comes after its conditions. Begin with:
> *Idea.* Form 3 is needed only up to the bare couplings of one fine lattice. Start from a box that is known to pass for b <= 1/3, double it n times, gain 0.172 in b each time, and stop at the largest bare coupling b_K = max beta_K(M;b) of the window at depth K.

10. **Lines 180 to 209: "item" and "step".** Items 1 to 3 of 6.2, items 1 to 7c of 6.4 and steps 1 to 7 run side by side. Call the paragraphs of 6.2 L1, L2, L3, and add under the table:
> L1 to L3 are the three Lean results described below. "Prose items" are those of 6.4. "Steps" are those of section 4.

## 5. Not checked

- My finite recursion uses double precision with small safety margins, not interval arithmetic. It confirms; it is not a certificate.
- The text: no page opened, so neither its estimates nor the page numbers cited.
- The proofs of ML1, ML2, DERIVATIVE, UNEQUAL, TWO_CUTOFFS, LADDER, COVER, CERTIFICATE, the seeds and explicit-step beyond statements, revisions and the parts named above. The certificate programs were not run again.
- Lean: statements and logs only. Nothing built, no proof read. step-b/release-referee-* not opened, as instructed.
- Works of others: compared with our notes only. In particular 1/12 (Shen, Zhu, Zhu), 1/6 (Cao, Nissim, Sheffield), and all classical references.
- Section 9 apart from the two-ends and EVIDENCE numbers; Appendix E; in Appendix G the simulations at b = 12 and 14.
