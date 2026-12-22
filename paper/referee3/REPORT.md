# Referee 3 on PAPER.md, version 4, and SUMMARY.md (22 Dec 2026)

Internal adversarial referee (AI), not an outside expert. Read first as an outside reader would, then against the sources. "The text" = OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026, cited [p.N]; its estimates are taken as given.
Text pages opened: 44, 145, 146, 180, 187, 188, 195, 196, 201, 212, 215, 216, 340 to 342. Component documents: ML1_PROOF and TRANSFER in full with their revisions; B_PROOF section 5 and Revision 1; COVER section 5 and Revision 1; LADDER, CERTIFICATE, STEP in full; the statements, revisions and referee verdicts of the others that the paper cites; the Lean statements of step-a/ladder.
Own program: check_ref3.py, check_ref3.log (floating point and exact fractions, 3 planted wrong statements caught, RESULT OK). It checks constants. It proves nothing.

## 1. Verdict

**No false step found in the Main Theorem, in Proposition 4.1, or in the chain form 3 => form 2 => form 1 => gap.** What is wrong is around them. Most serious first:

| # | Where | Problem | Change |
|---|---|---|---|
| 1 | Section 2, hypothesis (a) | The window eps(R_0) stands inside the open inequality and is never defined: U_0 is only bounded, not defined | R1 |
| 2 | 7.2, third bullet | "A finite part of 3" is not a part of form 3. It has another hypothesis (a pass at one coupling, not on all of [0,b]), and the set of pairs (size, coupling) is not stated | R2 |
| 3 | Section 9, energy shifts | "Cannot be raised from the properties that Theorem A uses" is false as worded; 5/3 and 2 are not available for the densities of the text; the status is out of date | R3 |
| 4 | 7.3, theta | "Reflection positivity does not see theta" is withdrawn in the source (CORE, Revision 1, item 2) | R4 |
| 5 | Section 8, weak coupling | Status of stage 2 out of date; "all these statements hold for U(1) too" is false with these numbers; what is missing for a step is incomplete | R5 |
| 6 | Proposition 4.1 | True, but not readable: "small support" and "normalised" are undefined since the glossary was cut; the reason given ("massive, so ... the same function") is not the reason | R6 |
| 7 | Whole paper | Two proofs are quoted from a superseded version. Not acceptable for a paper that is to stand alone | R7 |
| 8 | Section 3 (c), 7.1, SUMMARY | sigma < 4.038 is offered as sufficient. The bar is 4.03757, so the rounding goes the wrong way | R8 |
| 9 | 6.1, last lines | "Step 4 alone" needs step 1 and one fixed size R_0 for all periods | R9 |
| 10 | Section 8, small boxes; 6.4 item 1; step 2; 7.3 | Small inaccuracies | R10 |
| 11 | Title, Status, references | Tone | R11 |
| 12 | SUMMARY.md | Notation undefined or wrong for a reader without the paper; questions 1 and 2 not well posed | R12 |

**Where an outside reader stops, in order.** (i) Title: "the constructed theory", as if the construction were established. (ii) Section 2: eps(R) = (20/17) U_0(R) with U_0 undefined. (iii) Section 2, "rules": ties, hulls and projections are not explained. (iv) Step 2: "small support". (v) Section 5: ell, the stationary column and the arrays appear without a definition. (vi) 7.2, third bullet. Sections 3 and 7.1 are clear.

## 2. The theorem and the open problem

### 2.1 Which form implies which, and where it is proved

| Implication | Proved in | Referee | Schedule and couplings |
|---|---|---|---|
| Form 3 (every T = 2^j T_0, every b >= 1/(8832 T_0^4)) => T(b) = 2^ceil(b/d) T_0 passes at every b >= 0; lattice gap with a rate | Lean, `gap_of_transport`, `tail_of_transport` | none before. The statement in Lean (`RangeTransport`, `SU2Transport_iff`) is the one of 7.1, word for word. I redid the induction by hand: correct | no schedule, no continuum |
| T(b) passes at every b => form 2 with exponent 1/kappa | text after Lemma 3.1 | redone here: correct. For n <= 2^10 L one has exp(-gamma n/(2L)) >= e^-5.7, so 192 b n^4 is covered by the polynomial factor | fixed coupling |
| Form 2 => form 1 | step 6; TWO_CUTOFFS, Theorem A and Corollary B with Revision 1 | one | schedule of Proposition 2.1. Form 2 is used only on one short interval of couplings, at one depth K |
| Finite variant => form 1 | LADDER, Revision 1, item 3; its referee report, 7.1 | one | the same schedule; one K; couplings up to b_K |
| Form 1 => gap, one vacuum, one phase | steps 3, 1, 4 | one each | the schedule, all N >= N_0, all admitted R >= R_0 |
| Form 1 => one limit for all periods | Lemma 3.1, step 5 | one each | the same |

*Not proved:* form 1 => form 2; form 2 => form 3; a continuum gap => form 1. The paper says the first two and should say the third.

**The finite form, the form at every large b, and the Lean form are three different statements.**
- *Lean, main theorem:* range form. The hypothesis is a pass on all of [0,b]. It starts at 1/(8832 T_0^4), so no base box is quoted.
- *Finite variant:* pointwise form on the orbits of a base interval, up to b_K. It needs a base interval of length at least the drop, which is quoted ([0,1/3] at side 1012). On these orbits it is equivalent to "the side 1012 * 2^j passes on all of [0, min(1/3 + 0.172 j, b_K)]" (`orbit_transport_iff_ranges` with B = 1/3).
- *Every large b:* form 2. It follows from the Lean form, not from the finite variant, which stops at b_K.

### 2.2 Constants, all recomputed

| Constant | Result |
|---|---|
| 1/46 | P = 1/46 gives 90 s = 0.989091, rate 0.01097. Correct (>= 0.0109). 1/45 does not work |
| 2^-13 -> 5.2/R_0 | 90 s = 0.005493, rate 5.2042. Correct |
| Lemma 3.1 | k = 10 gives 1.62e-5 < 2^-13; k = 7 is the first k with P <= 1/108. Correct |
| 2^11 in the finite form | needed: 30 * 2401 * exp(-gamma 2^k) is 0.97 at k = 10 and 1.3e-5 at k = 11 |
| C_0 for SU(2), (3/2) C_0 | 2.69171; 4.037565. So 4.038 is rounded up (R8) |
| 0.2477, 0.1717, 0.2575 | 0.247674, 0.171675, 0.257512. Correct, and the first two are rounded to the safe side |
| 0.19 and 4.9 per cent | 0.190 and 4.85. Correct |

### 2.3 The two sets of constants of the q-level test

K(q) = 2, 10, 51 (and 164560 for q = 8) is right. The proof was redone line by line.
- **TRANSFER is right: B(q) = q + K(q) - 1 = 2, 11, 53.** The Step Lemma needs the power sums c = 1, ..., q+1 and K consecutive nodes that start at q or later. So B >= max(q + K - 1, q + 1), and the second number is never larger. The extrapolation constant is at most 9^B: the largest values on (B, 2B] are 5, 6.2e7 and 5.8e44 for q = 1, 2, 3, against 81, 3.1e10 and 3.8e50.
- **COVER is not wrong, only stronger than needed: B = max(q + K - 1, 8q) = 8, 16, 53.** Its 8q is used in one place, Theorem 4(b), to fit the cube of side R into the listed shapes when side ratios are integers. TRANSFER allows real side ratios and does not need it.
- log10 tau_q = -22.1, -87.1, -342.6 with TRANSFER; -56.5, -115.7, -342.6 with COVER. The formula m >= log(tau_q/X_q)/(q R_0) is right, since eta = (2q)^(q+1) X_q.
- Version 4 is therefore right on this point. Only the reference in step 1 should say that the constants of (b) are those of TRANSFER.

## 3. Proposition 4.1

Compared with ML1 (a), (b), (d), section 12, and B_PROOF, Lemma P1.
- The two recursions, d_N = Delta_N = 0, the window r_b/2 and the conclusion d_m <= eps(R) agree with the sources. The summation was redone: Delta_m <= (3/8) max d_j/zeta_(m+1) + T_m, then d_m <= 0.15 max d_j + U_m, hence the factor 20/17.
- Exponents against the text: disks of radius c_* bh^(1-e), e <= 1/50 [p.212, 341]; kinetic bound bh^(-1/10+nu), nu = 1/50 [p.215]; Lipschitz constants (1/3, 1/(4r)), (4a/3, a/r) [p.201]; sum below 1/10 [p.201]. The exponent of the sum is then 1.06 > 1. Correct.
- The sum that gives eps_kin runs over labels that are nonwrapping at the given period [p.187]. ML1, section 12, item 3 treats this. Correct.
- The quotations from p.180 in 6.4, item 7a are exact. They concern the short formulas of section 14 of the text, as the paper says.
- Item 1 of 6.4 is wider than needed: the bound on the constants F_i(1) enters only the constant per site (ML1, clause (c)). It is not used for the gap under (a) or (b). See R10.

## 4. Facts, labels, sections 8 and 9

- **C0 to C6:** pages and use agree with TRANSFER 2.1. "The gap, the unique vacuum and decay in time use only C0, C1 and C2" is right.
- **Labels.** Two are out of date: SHIFT.md and STAGE2.md now have one internal referee each (R3, R5). Still without a referee, as the paper says: WEIGHTS, MATRIX, EVIDENCE and the Lean files of step-a/ladder (only their statements were compared, here). All other labels agree with the folders.
- **Strong coupling.** Theorem 1 and the corollary are quoted correctly (2 x 10^-8; 2.7 x 10^-4; limit 10^-3). "Fails from b = 1.21 on" is the corrected form. The range b < 1/12 agrees with the condition |beta| < 1/(16(d-1)) of Shen, Zhu and Zhu as I remember it. I could not open the statement behind b < 1/6: not checked.
- **Weak coupling, first stage.** 2 + 0.454 b, m(W) < 2, b >= 26, m(W) <= 1/2, 0.004: correct.
- **Section 9.** Curvature, one-link properties, the O(4) model and the numerical evidence agree with the revised sources.

## 5. Can version 4 stand alone?

**No, not as it is.** A paper may not rest on a superseded version of itself: PAPER_v3.md also contains hypothesis (b) with other constants, labels that are out of date, and a chain with errors that was withdrawn. The two proofs are short (about 9 and 8 kB) and are needed: Proposition 2.1 for everything, Proposition 5.2 for (c). I read both again and found no false step. They should be an appendix (R7). The glossary of version 3 should come back with them, since the appendix and step 2 use its words.

## 6. SUMMARY.md, sentence by sentence

True as written: the first line; the prior-art paragraph; both Lean bullets; "nothing about the continuum is in Lean"; the list of what only AI referees have read.
Needs a change: "does not depend on the sequence of periods" (only for one fixed schedule and one bbar); the displayed inequality (Z is defined with sides in lattice units and then used with physical sides; a_N, N, bbar and eps are not defined); 4.038; the transport statement (it must hold for all sizes T_0 2^j with one d).
Questions: 1 is not answerable without the paper. 2 has a trivial positive answer as worded, because "larger" may mean larger by an amount that vanishes with the size. 3 is well posed. Replacements in R12.

## 7. Replacement text

**R1.** Section 2, replace "One quantity enters the statements. Let eps(R) = ... with K' fixed by the schedule. It decreases, exponentially in R, and bounds" by:

> One quantity enters the statements. Let theta_m(R), m >= 1, be the error terms of Proposition 4.1. They are explicit sums of exponentials that decrease in R, fixed by the schedule, and theta_m(R) <= K' bh_m exp(-R e^(s_(m-1))/(K' bh_m)). With aa_m as in Proposition 4.1 put Theta_m(R) = sum_{j > m} theta_j(R) and
>
>     U_0(R) = Theta_0(R) + (4/3) sum_{j >= 1} aa_j Theta_j(R)  <=  3 sum_{j >= 1} j theta_j(R),        eps(R) = (20/17) U_0(R).
>
> So eps(R) decreases, exponentially in R. It bounds

(This is the definition of B_PROOF 5.1 and 5.2 with Theta in place of T; the bound by 3 sum j theta_j is ML1, section 8. No use of eps changes.)

**R2.** 7.2, replace the whole third bullet ("**A finite part of 3 implies 1 directly** ... 4.9 per cent.") by:

> - **A finite, pointwise variant of 3 implies 1 directly** (ladder/LADDER.md with Revision 1, one internal referee, relative to the text). It is not a special case of form 3: there the hypothesis is a pass at every coupling in [0,b], here a pass at one coupling. Take K and M as in step 6, let b_K be the largest coupling of the window at depth K, put S_j = 1012 * 2^j, and let n be the least j with 1/3 + 0.172 j >= b_K. K and M must also satisfy M/a_K >= 2^11 S_n. Such K exist, because (log 2)/0.172 = 4.030 is below (3/2) C_0 and alpha in Theorem A may be any number below 2; the room is only 0.19 per cent (4.9 per cent with 0.18 in place of 0.172). *Statement:* for every j >= 0 and every b' with 1/3 - 0.172 < b' <= min(1/3 + 0.172 j, b_K - 0.172), if S_j passes at b', then S_(j+1) passes at b' + 0.172. The base is quoted: S_0 = 1012 passes for every b <= 1/3 (preprint, Theorem 57). Because it stops at b_K, this statement does not give form 2.

In the next bullet replace "**Converses are not known.**" by "**Converses are not known.** It is also not known that a gap of the continuum theory implies form 1."

**R3.** Section 9, replace the whole bullet "**Comparing two spacings by energy shifts** ..." by:

> - **Comparing two spacings by energy shifts** (two-cutoffs/energy-shift/SHIFT.md, Revision 1; one internal referee). There are local models with positive, reflection-positive and lattice-symmetric unit-scale densities that differ by O(a^2) per cell between two spacings, that satisfy the length bound with exactly 3/2 and have two vacua in the limit. So a proof that uses only these properties cannot reach beyond 3/2. Theorem A uses more, a finite coupling and the gauge field, and arguments that use the gauge field itself are not excluded. For smooth densities a spectral-gap bound at one spacing would replace 3/2 by 5/3 or 2. For the densities of the text this is not shown: three hypotheses on the comparison of the large-field sums ((G1) to (G3) there) are missing, and the gradients are not bounded, because the terms carry sharp good-set indicators.

**R4.** 7.3, replace the bullet "*The value of theta.* ..." by:

> - *The value of theta.* At theta = pi, with a charge defined cell by cell, the SU(2) box has D >= 4 log(4/3) at every even size and every coupling where the partition function is not zero. Perturbation theory and reflection positivity in planes through sites do not see theta (same source, Revision 1). So a proof of (a) in its D form that uses only these two would also apply at theta = pi, where it is false. For q >= 2 no such obstruction is known.

**R5a.** Section 8, replace the paragraph "*Not refereed* (explicit-step/stage2/STAGE2.md): ... for b >= 889." by:

> *The second stage* (explicit-step/stage2/STAGE2.md with Revision 1; one internal referee, who repaired one proof).
> - The first stage alone holds from b = 13 on for walls with m(W) <= 1: conditioned on {cell action <= 4} the constant is at least 2 + 0.48 b, and the excluded probability is below 0.004.
> - Take a torus with even sides, each at least 4, and freeze any set of bad cells. On the region where a local action per cell is at most 0.22, if it has positive measure, the joint law of the links of the two stages has constant at least 2 + 2.06 b, in every volume, for functions invariant under the gauge transformations at the centres.
> - For b >= 889 and sides 2^k >= 8, the probability that all cells of a set Y are bad is at most 0.004^|Y|.
>
> So the two stages together are controlled only from b = 889 on, and only outside bad cells. Nothing is said about the links inside bad cells.

**R5b.** Section 8, replace the paragraph "*What this does not give.* ..." by:

> *What this does not give.* A complete block step. Five pieces are missing: the partition function of the second stage as a function of the remaining links, bad cells included; the tail of the third stage; decay of covariances with a rate; an averaged kernel with a class of actions that the step reproduces; and the inequality between the two boxes of P, to which nothing here contributes. For that inequality a bound with an error per cell is not enough, because the errors must cancel between the two boxes. All these statements have analogues for U(1), with other constants, so they do not contain the mechanism of the gap.

**R5c.** Section 8, replace "For the others only two-sided bounds on the partition function are proved." by:

> For the others no bound on the excluded probability is given at b = 26; two-sided bounds on the partition function hold in every cell.

**R6a.** Section 4, step 2, replace the first two sentences of Proposition 4.1 (up to "the terms of the effective action with small support.") by:

> **Proposition 4.1** (relative to the text and to items 1, 2, 3, 7 and 7a of 6.4). Fix the schedule of Proposition 2.1. Let R <= R' be admitted periods, R with condition Win. Run both periods from one bare coupling at the same depth N, and let one of the two trajectories reach unit scale with end point within r_b/2 of bbar. At level m call a support *small* if its diameter is less than kappa_m R/a_m lattice steps, kappa_m = 1/20 + (a_0 + ... + a_(m-1))/R, which lies in [1/20, 1/10); the same bound is used at both periods. Let d_m be the absolute difference of the two running couplings at level m. Let Delta_m be the norm of the text [p.44-45], divided by its caps, of the difference of the two families of terms with small support.

**R6b.** Same step, replace "*Reason.* One blocking step integrates only massive fluctuations, so a term whose support has small diameter is the same function at every period (6.4, item 7a). Only a few quantities per step are sums over all translates: the shift" by:

> *Reason.* One blocking step cuts its kernels at a finite range and computes each term from data on its own support, by rules fixed once on Z^4. So a term whose support has small diameter is the same function at every period (6.4, item 7a). The fluctuations that a step integrates are massive, which makes the terms with long supports exponentially small. Only a few quantities per step are sums over all translates in which long supports occur: the shift

**R7.** New file paper/APPENDIX.md, or sections A to C of the paper, with this text of version 3. Changes to it: eps as in R1, and cross-references to sections of version 3:

> **A. The schedule.** Version 3, section 2.1 (the table of conditions and the paragraphs after it) and section 2.2 (Proposition 2.1 with proof).
> **B. The rate for the prescribed arrays.** Version 3, section 5, from "Let N >= K >= m" to the end of the paragraph "Use".
> **C. Words of the text.** Version 3, section 1, "The construction in brief" and "Words of the text", without the paragraph "Documents".
> **D. Prose items used only for Remark 3.2.** Version 3, section 6.4, items 8 to 10.

Then, in the line under the title of PAPER.md, replace "Version 3 is kept as PAPER_v3.md and contains two proofs that are only quoted here (Proposition 2.1 and section 5)." by "Version 3 is kept as PAPER_v3.md for the record. Two proofs (Proposition 2.1 and section 5) and a list of words are in APPENDIX.md."; in the paragraph after Proposition 2.1 replace "are in version 3, sections 2.1 and 2.2; the referee of version 2 certified the proof" by "are in Appendix A; two internal referees read the proof"; in section 5 replace "Full proof: version 3, section 5." by "Full proof: Appendix B."; in the first row of section 10 replace "paper/PAPER_v3.md, sections 2 and 5 | one or two" by "paper/APPENDIX.md, A and B | two". Replace "They are items 8 to 10 of version 3." at the end of 6.4 by "They are items 8 to 10 of Appendix D."

**R8.** Section 3 (c), replace "with sigma < 4.038; asymptotic freedom predicts 2.692" by "with sigma <= 4.037 (the exact bar is 18 pi^2/44 = 4.0376); asymptotic freedom predicts 2.692". Form 2 in 7.1: replace "(3/2) C_0 = 4.038" by "(3/2) C_0 = 4.0376". The rounded entry of the table may stay.

**R9.** 6.1, replace "If the lattice test is proved directly at the couplings beta_N(R;bbar), for unboundedly many R and for infinitely many N at each of them, then step 4 alone gives the gap, and none of the items of 6.4 is used." by:

> Suppose instead that, for one fixed physical side R_0, the box R_0/a_N is proved to pass at the couplings beta_N(R;bbar), for unboundedly many R and for infinitely many N at each of them. Then steps 1 and 4 alone give the gap (TRANSFER, Theorem 1), and none of the items of 6.4 is used.

**R10a.** Section 8, "A lower bound on the length": replace "On boxes that are small in physical units the comparison of form 3 is proved with D in place of P, at a fixed reference coupling only for finitely many spacings;" by:

> On boxes that are small in physical units a comparison like form 3 is proved, with D in place of P, with the odd block ratio L_m in place of the factor 2 and a drop of at most 0.29 log L_m, and at a fixed reference coupling only for finitely many spacings;

**R10b.** 6.4, item 1, replace "Used in step 2, hence in (a), (b), (c)." by "The disk is used in step 2, hence in (a), (b), (c). The bound on F_i(1) enters only the constant per site, hence only (c) and Remark 3.2."

**R10c.** 7.3, first bullet, replace the second sentence by "Forms 2 and 3 fail at large b for Z_2 (low-temperature expansion) and for U(1) (massless phase: Guth; Froehlich and Spencer), for every exponent; both are quoted, not proved here." Add the two references to the list.

**R10d.** Section 3 (b), after "neither (a) nor (b) implies the other at the same size." add: "For q = 1, (b) implies (a) at the same R_0, because the sum at w = (2,2,2) is (1 - e^(-P))/2; then all conclusions under (a) hold."

**R10e.** Section 4, step 1, after "(TARGET 2.1; COVER 5.1-5.4; TRANSFER section 3)" add: "; the constants of (b) are those of TRANSFER, 3.4. COVER asks for more shapes and a smaller threshold than needed".

**R11a.** Title: "A box criterion for a mass gap in a construction of four-dimensional Yang-Mills theory".

**R11b.** Status, third bullet, first sentence:

> Everything about the continuum is relative to OpenAI, "Continuum Yang-Mills theory", 15 November 2026 ("the text", cited [p.N]), which is not peer reviewed, as far as we know.

**R11c.** Status, second bullet, last sentence, after the changes of this report are made:

> Versions 1, 2 and 4 were each read by one such referee (referee1, referee2, referee3); the changes made after the third report have not been read again.

**R11d.** Section 10: row "Section 8", referee column "one; one; one"; in the row "Section 7" replace "none; one; is itself a referee report" by "statements compared with the prose in referee3; one; is itself a referee report". 6.2, second Lean paragraph, title: replace "read by the coordinator of this project only, not refereed" by "one internal referee compared the statements with this paper and redid the induction by hand; the Lean proofs were not read".

**R12.** SUMMARY.md. Replace the paragraph "**The implication.** ..." by:

> **The implication.** OpenAI, "Continuum Yang-Mills theory" (15 November 2026, not peer reviewed as far as we know) constructs a four-dimensional Yang-Mills theory from lattices of spacing a_N -> 0 on periodic boxes. We take its estimates as given and did not check them. Suppose that a periodic box of one fixed physical size R_0 passes a test on its partition functions, on all fine enough lattices and for all couplings in a small window. Then the continuum theory has a mass gap of at least 0.0109/R_0, one vacuum and one phase, and, for one fixed choice of the renormalisation schedule, it does not depend on the sequence of periods used in the construction. This holds for every compact connected simple gauge group; the box is always that of the simply connected cover.

Replace the paragraph "**The open inequality.** ..." and the display by:

> **The open inequality.** Z(n;w) is the Wilson partition function on the periodic lattice box with time side n and transverse sides w, counted in lattice steps. beta_N(R_0;b) is the bare coupling at spacing a_N and period R_0 whose running coupling at unit scale is b; bbar is the value that the construction uses; eps(R_0) is a number that falls exponentially in R_0 (PAPER.md, section 2). With n = R_0/a_N and bare coupling beta_N(R_0;b):
>
>     limsup_{N -> infinity}  max_{|b - bbar| <= eps(R_0)}  [ 2 log Z(n;(2n)^3) - log Z(2n;(2n)^3) ]  <  1/46.

Replace "Two stronger statements also suffice for SU(2): ... (one-loop value 0.2575)." by:

> Two stronger statements also suffice for SU(2), with b = 4/g^2. *Length bound:* the traces on lattice tori decay on a length of at most C exp(sigma b), for all large b, with sigma <= 4.037; asymptotic freedom predicts 2.692. *Transport:* say that the box T passes at b if the bracket with n = T is at most 1/46. There are one starting size T_0 and one d > 0.1717 such that, for every T = 2^j T_0 and every b >= 1/(8832 T_0^4), if the box T passes at every coupling up to b, the box 2T passes at every coupling up to b + d. One-loop running predicts d = 0.2575.

In the second Lean bullet replace "This part has had no referee." by "One internal AI referee compared the statement with the paper; the Lean proof was not read." In the first bullet write "transverse sides" for "sides".
Replace questions 1 and 2 by:

> 1. In the construction, is each term of the effective action whose support is small compared with the period given by the same function of the fields at every period? Proposition 4.1 of PAPER.md rests on this. It says that one bare coupling, run at two periods R <= R', gives running couplings that differ at every scale by at most a number exponentially small in R.
> 2. For SU(2) lattice gauge theory with the uniform Wilson action, is there an inequality that controls the box 2T at coupling b + d by the box T at couplings up to b, with one d > 0 for all sizes T, or a reason why none can hold? For d = 0 it is a theorem. Any d > 0 would give a lattice gap at every coupling; the continuum needs d > 0.1717.

## 8. Not covered

The estimates of the text. Of the component proofs, only ML1, B_PROOF 5.2, COVER 5.1 to 5.4 and TRANSFER sections 1 to 6 were followed line by line; steps 5 and 6, UNEQUAL, STAGE2, SHIFT and the documents of section 9 only through statements, revisions and referee verdicts. The certificate programs were not run again. The preprint was opened only at Theorem 57, the rate 0.677 and Definitions 19 and 21. The Lean files were not recompiled. Nothing here bears on whether (a), (b), (c) or the transport statement holds.
