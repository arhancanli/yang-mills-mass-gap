# Referee 4 on PAPER.md, version 6, with APPENDIX.md and SUMMARY.md (23 December 2026)

Internal referee (AI), not an outside expert. PAPER, SUMMARY and APPENDIX were read first, then the sources. "The text" = OpenAI, "Continuum Yang-Mills theory", 15 November 2026; its estimates are taken as given.
Own program: check_ref4.py, check_ref4.log (standard library, double precision with slack, planted wrong values refused, RESULT OK). It checks numbers and proves nothing.

## 1. Verdict

**No error found in the Main Theorem with the threshold 0.058,** in its constants 0.035/R_0, 1.30/R_0, 6.70/R_0 and 6.70/M, in Theorem 3.0, Lemma 3.1, steps 1, 3, 4, 5, 6 as adapted to 0.058, in Remark 3.3, or in the implications between the three forms (all relative to the text and to the component proofs named there). What is wrong is around the theorem. Most serious first:

| # | Where | Problem | Change |
|---|---|---|---|
| 1 | Section 9, first item; section 8, last paragraph | The two-ended plan is presented as open. Its decisive measurement was made and the plan fails in the stated form | R1 |
| 2 | Section 8, table and the lines around it; G.5, G.6 | Three statements are stronger than what is proved: "in any volume" (the rows on two and three steps need very long tori), "explicit decaying derivatives" (the proof as written has a gap), "not a convergent sum" / "growing like j/b" (not proved). The status labels are out of date | R2 to R5 |
| 3 | SUMMARY, question 1; step 2; 6.4, item 7a | "The same function of the fields at every period" is false as worded: the running couplings of two periods differ (this is what d_m and Delta_m measure). What is used is that the *step* is the same function of the coupling and of the small terms. As asked, the correct answer to question 1 is "no" | R6 |
| 4 | Status, SUMMARY, Appendix F | Credit. Grover (5 November) is named as the one who extended the test to higher dimensions; Sussman and Alpoege's three-dimensional text is of 1 November. A. R. Cohen (27 November) on "one phase" is missing. No classical source is named at all: finite-size criteria, positivity of the transfer matrix, block averaging | R7 |
| 5 | Theorem 3.0 | The central lattice step has no proof in the paper; the reader is sent to another folder. The proof is one page | R8 |
| 6 | 6.1, last paragraph | P <= 0.058 is quoted with "TRANSFER, Theorem 1", which has 1/46 | R9 |
| 7 | Section 8, small box; section 10; SUMMARY | "Not refereed" is out of date for seeds | R10 |
| 8 | SUMMARY, question 3 | It asks for 2 x 4^3 up to b = 1.9; the test on that box is itself false above about 1.3 to 1.4 | R11 |
| 9 | 7.1; section 3 (a) | Two thresholds (0.058 in form 1, 1/46 in "passes") without a word on how they are related; the role of "17 steps" is unclear | R12 |
| 10 | SUMMARY, "The implication" | The condition on R_0 is missing | R13 |
| 11 | 6.2, Lean | State of the two new folders: section 4 | R14 |
| 12 | Status; first lines of the appendix | Which version was read by whom | R15 |

**Where an outside reader stops, in order.** (i) Status, fourth item: twenty names and numbers before the statement is known; four sentences there and Appendix F for the rest would do. (ii) Section 2: theta_m is "fixed by the schedule" and K' has no value, so the window of (a) cannot be computed; the paper says so, but only at the end of section 3. (iii) Theorem 3.0 without proof. (iv) Step 2: "the same function at every period". (v) Section 8: b from 665 to 2.7 million next to 0.77, without the remark that the way between them was tried and failed.

## 2. The theorem with 0.058

**Theorem 3.0.** All six steps of OVERLAP, section 1, were derived again: two-level parameter; the time step by convexity, Jensen and monotonicity at fixed purity; the loss (E increasing for r <= 1/4, since (1-r^2) log(1/r) >= 1.2996); one longer side; induction; closing. No gap, with the two additions of overlap/referee1 (p_1 > 1/2, continuity in v). Statement and quantifiers in PAPER are right: one b, one L, all s >= L, all integer w in [2L,2s]^3; then every transverse box with sides >= 2L, by s -> infinity at a fixed section.

**"At least 17 lattice steps".** Right as a statement on lambda_2/lambda_1. My program closes at every L = 17,...,400 with the constant 0.01/L and not at L = 16. So the constant 0.01 for 17 <= L <= 255 now has two programs (the other one has outward rounding, mine has not). 17 is not what the Main Theorem uses: it uses only R_0/a_N -> infinity.

**Continuum constants.** F(r) is the closing condition with s_0 = R_0/a_N -> infinity. Values: 0.03534 at 0.058; 1.3084 at 1/46; 6.7019 at 2^-13; end of the method 0.05942. Planted 0.036 and 0.0595 are refused.

**6.70/M under (c), not seen by any referee before.** Correct. Step 6 gives D_N(M;b) <= 2^-14 for all N >= K on the whole window (TWO_CUTOFFS, proof of Corollary B, with its Revision), and P <= D. So the left side of (a) at R_0 = M is at most 2^-14, below 2^-13, and the line for 2^-13 applies (at 2^-14 the same formula gives 7.39). M is an admitted period, and it satisfies Win because M -> infinity with K. The old 5.2/M came from TRANSFER, Proposition 1, and is contained in it.

**Step 3 to step 5.** (a) gives P_N <= p' < 0.058 at beta_N(R;bbar) for all N >= N_0 and all admitted R >= R_0. The second part of Lemma 3.1 gives D < 2^-13 from 1250 R_0 on, hence at 2^11 R_0, at the same couplings. This is the input of ML2 (its "Test", (6.1)); nothing else in ML2 uses the threshold.

**Step 4** uses only the input (I_1) of TRANSFER, 3.5: lambda_2/lambda_1 <= e^(-m a_N), and a tail bound that does not depend on N and tends to 0 with R. Both follow for R >= 2R_0 from Theorem 3.0 on the box s = R/a_N, w = (s,s,s).

**Which proofs still use 1/46.** TARGET 2.1; TRANSFER, Proposition 1 and Theorem 1 as printed; the first part of Lemma 3.1; "passes" in forms 2 and 3, LADDER and TWO_ENDS (Theorem J); all checked Lean files (step-a/final, step-a/ladder) and step-b. None of them is needed for the Main Theorem under (a). ML2 and TWO_CUTOFFS use 2^-13 and 2^-14.

**(b).** For q = 1 it implies P far below 0.058; log10 of tau_1, tau_2 is -22.1, -87.1. Right.

**The three forms.** 3 implies 2 (Lean for the lattice gap, first part of Lemma 3.1 on paper): unchanged by the new threshold. 2 implies 1: step 6 gives far less than 0.058. 1 implies the gap: Main Theorem. The finite variant of 3 gives P <= 1/46 at S_n on the whole window at depth K, then D small at M/a_K >= 2^11 S_n, then Theorem A: consistent. 0.2477, 0.1717, 0.2575, 0.19 and 4.9 per cent, 1/8832: confirmed.

**theta = pi, position-dependent couplings (7.3).** Consistent with 0.058: Proposition H for even L >= 512; the pattern of CORE, Theorem A has D >= 0.35 n^2 at every even n, so the test with 0.058 cannot hold there in every time direction, because Theorem 3.0 would give D -> 0.

## 3. Replacement texts

**R1.** *PAPER, section 9, replace the item "Joining the two ends" by:*

> - **Joining the two ends: tried, and it fails in the form stated** (two-ends/TWO_ENDS.md, Revisions 1 and 2). *The theorem* (one internal referee): suppose that exact block steps lead, on both boxes of P, from every large b to reference actions with the same local terms and the same constant per site, up to a remainder that is small on all allowed fields, that the box number of the reference action is below 1/46 with a margin, and that b falls by more than 0.1717 per step on average. Then form 2 holds. The error allowed per block site is about 10^-5 to 10^-6 for boxes with T = 2 to 4. *The measurement* (two-ends/remainder/REMAINDER.md; numerical evidence by one author, not refereed): at b = 2.3, after one sub-step, the remainder per block site is at least 0.18 for every choice of coefficients in a list of 43 local terms. It is too large on typical fields as well: moving one block link changes it by 0.26, where 0.011 is allowed for the whole box. A second program confirms the size of the typical-field number for lists of 2 and 4 terms; the values for 43 terms were not measured again. No b up to 40 was found where the hypotheses hold. So a blocked action is not a short list of local terms plus a remainder that is small on all fields. What this does not exclude: the box number itself may be much less sensitive than this norm, but no method to use that is known to us.

*Section 8, last paragraph, first sentence:*

> **Between the two ends no method is known,** to us, for any of the three forms; the plan we tried is in section 9, first item.

**R2.** *PAPER, section 8, replace "What is proved concerns pieces of a step that starts from the Wilson measure, in any volume and, apart from the first line below, at couplings from hundreds to millions:" by:*

> What is proved concerns pieces of a step that starts from the Wilson measure. The constants do not depend on the volume, but some lines need a torus of a minimal size, stated there. Apart from the first line the couplings go from hundreds to millions:

*and the last two rows of the table by:*

> | The same at angle 0.06 after one, two, three steps, in the limit of tori long in all directions (as proved, sides far above 6 x 10^5, 10^7, 5 x 10^8) (frames) | 12000; 145000; 2.7 million | one internal referee, who repeated the sums with his own program; sums in double precision |
> | Action after the first sub-step, at block fields with all plaquettes below 0.005 and block sides above 24: b times the classical minimum plus a rest of order b^0 with explicit bounds on its first and second derivatives (effective-action). Their decay with the distance rests on a repair by the referee that has had no second reader | 50000 | one internal referee |

**R3.** *PAPER, section 8, "Missing for a step that can be repeated", replace "the tail for all later steps, where frames that do not commute cost a relative amount growing like j/b with the number j of steps;" by:*

> the tail for all later steps, where the open term is the commutator of two electric fluxes at different times on every scale (computed values of its second-order size, times b^2, grow from 0.84 to 1.42 over five steps; whether they converge is not known);

**R4.** *APPENDIX, replace G.5 by:*

> **G.5 Moving frames** (explicit-step/frames/FRAMES.md, Revision 1; one internal referee, report in explicit-step/effective-action/referee1). In the Wilson measure on long tori the moving frames of a block flux add no term to the exponential moment that grows with the number of frame links; where the electric angles are at most 0.3 they appear as a factor 1 - 2.04/b per link of the path. With this a block plaquette has an angle of at least 0.06 with probability at most 4 x 10^-4 after one, two and three complete steps from b = 12000, 145000 and 2700000, in the limit of tori long in all four directions (sums in double precision). For a set Y of blocks, each with at least one bad plaquette among its six, the bound 0.01^abs(Y) holds from about 78000, 590000 and 1.2 x 10^7. *Computed only:* b^2 times the mean square of the part not covered is 0.84, 0.95, 1.10, 1.22, 1.42 after one to five steps; the first four values were confirmed by a second program. This does not decide between linear growth and slow convergence. What is open for all j is a bound on time-ordered commutators of electric fluxes on every scale.

**R5.** *APPENDIX, G.6, first three sentences, replace by:*

> **G.6 The action after the first sub-step** (explicit-step/effective-action/EFFECTIVE.md, Revision 1; one internal referee). If every block plaquette satisfies abs(1 - V_p) <= 0.005, the block sides are above 24 and the fluctuation is integrated over angles up to 0.04, then for b >= 50000 the action is a constant per link plus b times the minimum over the fluctuation plus a rest of order b^0, with explicit bounds on the first and second derivatives of the rest. A decay e^(-0.2 d) of the second derivatives is stated in the file; its proof there has a gap at large distance, and the referee's repair, which keeps all numbers, has had no second reader. At b = 10^5 the bound on the second derivatives without the decay factor is about 1 per cent of the action for two links in the directions not blocked and 3 per cent for two links in the blocked direction (5 and 27 per cent for the constants in front of e^(-0.2 d)). These bounds are 2000 to 20000 times larger than the one-loop terms.

*and after "for all six orientations of a plaquette" insert:* "(confirmed by the referee with another method, for the first complete step)".

**R6.** *SUMMARY, question 1:*

> 1. In one renormalisation step of the construction, is the coefficient of an output term whose support is small compared with the period given, at every period, by the same function of the input coupling and of those input terms whose supports are small, apart from the shift of the coupling and the constant per site? (The coefficients themselves may differ between two periods, because the running couplings differ slightly.) Our comparison of two periods (PAPER.md, Proposition 4.1) rests on this.

*PAPER, step 2, "So a term whose support has small diameter is the same function at every period (6.4, item 7a).":*

> So the coefficient of an output term with small support is the same function, at every period, of the running coupling, of the input terms with small support and of the shift of the coupling (6.4, item 7a); the values may differ, by what d_m and Delta_m measure.

*PAPER, 6.4, item 7a, first sentence:*

> The coefficient of a term with a small support is computed inside that support by rules fixed once on Z^4, so as a function of the coupling, of the input terms with small support and of the shift of the coupling it is the same at every period.

*PAPER, 7.2 and Appendix need no change.* (Source: ML1, Proposition 3.1: "Phi(z, x^s) + eps Psi(z) ... where Phi, Psi are the same functions for every admitted period".)

**R7.** *PAPER, Status, "Prior art", replace the second sentence ("The one-box test goes back ... 5 November).") by:*

> The idea of a condition on one finite box that forces a gap on all larger ones is classical (Knabe; Dobrushin and Shlosman; Martinelli and Olivieri), and so is the use of ratios of torus partition functions as a sign of a gap ('t Hooft; Tomboulis and Yaffe). The form used here, a purity test read off from two partition functions, goes back to OpenAI's manuscript on the Haldane gap (September 2026; known to us through later authors). E. Sussman and L. Alpoege have it for SU(2) in three dimensions (1 November), T. Grover in every dimension (arXiv:2611.07400, 5 November).

*PAPER, section 1, after the first sentence:* "Block averaging for lattice gauge fields in this sense goes back to T. Balaban (1984 to 1989)." *After "the trace of a power of a positive transfer operator":* "(Luescher; Osterwalder and Seiler)".

*PAPER, References, add:*

> Classical sources, quoted and not opened by us for this paper: M. Luescher, Commun. Math. Phys. 54 (1977) 283; K. Osterwalder, E. Seiler, Ann. Phys. 110 (1978) 440; G. 't Hooft, Nucl. Phys. B 138 (1978) 1; E. T. Tomboulis, L. G. Yaffe, Commun. Math. Phys. 100 (1985) 313; R. L. Dobrushin, S. B. Shlosman, J. Stat. Phys. 46 (1987) 983; S. Knabe, J. Stat. Phys. 52 (1988) 627; F. Martinelli, E. Olivieri, Commun. Math. Phys. 161 (1994) 447 and 487; T. Balaban, papers on renormalisation of lattice gauge theories, Commun. Math. Phys., 1984 to 1989.

(The references to Dobrushin and Shlosman, Knabe, Martinelli and Olivieri, 't Hooft, Tomboulis and Yaffe agree with the related-work page of da Silva Junior. The other three are from my memory: check volume and page before use.)

*APPENDIX F, first table, add a row after 16 Nov:*

> | 27 Nov | A. R. Cohen, Zenodo 24614275 | Lean, over the October release of the construction: one phase if and only if the lattice limit clusters. Our "one phase" step (section 4, step 4) uses the same mechanism | Second-hand |

*In the row of Bhattacharjee et al., first column:* "12 Nov to 21 Dec (public repository since 17 Oct)". *In the row of A. Ursachi:* "20 or 21 Oct". *In "Related", add:*

> Fedotkin, Zenodo 25166286 (13 Dec): a conditional criterion with 1/220 (abstract). Peev and Dogra, github.com/MathePhysics/4D_Wilson_Loop_RG (21 Dec): a third programme in four dimensions, with a lattice gap for b <= 0.35 (README). Y. Meurice, arXiv:2612.06189 (3 Dec): a programme for the gap by tensor renormalisation; the rigorous bound on the truncation error is named there as missing (read).

(First names of Fedotkin, Peev and Dogra: take them from the records before use.)

*SUMMARY, "Prior art", replace "The one-box test comes from ... among others." by:*

> The one-box test comes from OpenAI's work on the Haldane gap (September 2026), where, as later authors describe it, the initial inequality is proved; for Yang-Mills theory it is open at weak coupling. The test is in Sussman and Alpoege in three dimensions (1 November), in T. Grover in every dimension (arXiv:2611.07400, 5 November) and, on our box in four dimensions, in Bhattacharjee et al. (preprints.org 202611.1282, 12 November), Maloney (28 November, 1/48) and SYLforge (13 December, 0.058, which we use), among others.

*Everything else in the credit paragraphs agrees with WATCH, OVERLAP (Revision 1) and COMPARISON (Revision 2); no claim of novelty is left.* One correction outside the paper, because Appendix F names the file as a source: COMPARISON.md, Revision 2, item 5, still says that the overlap form was not found elsewhere. overlap/referee1 (E2, 4.9) showed that it is in SYLforge's proof. Item 1 there ("1/46 stays for hermitian transfer operators") is superseded too (0.058 for even L >= 512).

**R8.** *New section H of APPENDIX.md; in PAPER, Theorem 3.0, replace "proof in our notation: prior-art/overlap/OVERLAP.md, section 1" by "proof in our notation: APPENDIX.md, H". Steps 1 to 6 and 8 were derived again for this report.*

> ## H. Proof of Theorem 3.0 and of the constants in the continuum
>
> The theorem and the method are SYLforge's (13 December 2026). *Setting:* Z > 0 depends only on the set of the four sides, and Z(n;w) = sum_i lambda_i(w)^n with lambda_i >= 0 for all integers n >= L.
>
> *1. One parameter.* Let p_i = lambda_i^n/Z, decreasing, and e = sum p_i^2 = e^(-P), P < log 2. Define r in [0,1) by P = phi(r), phi(r) = 2 log(1+r) - log(1+r^2); this is the ratio of two levels with the same P. Then p_1 >= e > 1/2, and e <= p_1^2 + (1-p_1)^2 gives p_1 >= 1/(1+r). So S(n;w) <= r.
>
> *2. Time.* r(un) <= r(n)^u for real u >= 1. One has de/d(log n) = 2 sum_{i<j} p_i p_j (p_i - p_j) log(p_i/p_j). Keep i = 1; x -> (p-x) log(p/x) is convex, so with p = p_1 Jensen gives de/d(log n) >= 2p(p-e) log[p(1-p)/(e-p^2)]. For fixed e this increases in p, because p >= e and the derivative of the argument of the logarithm has the numerator (p-e)^2 + e(1-e) > 0. Its value at p = 1/(1+r) is that of two levels, where d(log r)/d(log n) = log r. Hence d(log r)/d(log n) <= log r always, and (log r)/n does not increase.
>
> *3. Loss.* If r(n) <= 1/4 and v >= 1, then v log Z(2n;w) - log Z(2vn;w) <= v log(1+r^2) - log(1+r^(2v)). Put x_i = (lambda_i/lambda_1)^n, i >= 2, so sum x_i <= r, and S_b = sum x_i^b. The left side is v log(1+S_2) - log(1+S_2v), with derivative 2v E(x_i) in x_i, E(x) = x/(1+S_2) - x^(2v-1)/(1+S_2v). E increases on [0,r], because (2v-1) r^(2v-2) <= exp((2v-2)(1+log r)) <= exp((2v-2) r^2 log r) <= (1+S_2v)/(1+S_2): the second step is (1-r^2) log(1/r) >= 1, true for r <= 1/4; the third is Jensen with the weights 1 and x_i^2, and x log(1/x) increasing below 1/e. So neither moving mass to the larger coordinate nor adding mass lowers the left side, and the maximum is one coordinate equal to r. For infinitely many levels truncate.
>
> *4. One longer side.* Write Z(s,t) for two of the sides, the others being fixed. Let 1 <= v <= u = 1 + 1/s with 2vs an integer. Since a sum of v-th powers is at most the v-th power of the sum, log Z(s,2vs) <= v log Z(s,2s), so
>
>     2 log Z(s,2vs) - log Z(2s,2vs) <= v [2 log Z(s,2s) - log Z(2s,2s)] + [v log Z(2s,2s) - log Z(2s,2vs)].
>
> The first bracket is phi(r), r the parameter at time s of the section with the side 2s. The second is step 3 for the direction that is lengthened, at time s, with the same r because the directions are equivalent. So the new parameter is at most U_v(r) = phi^(-1)(2v log(1+r) - log(1+r^(2v))), which increases in v and r.
>
> *5. Induction.* Let r_s be the largest parameter at time s over integer w in [2L,2s]^3. Sides up to 2s+2 come from sides up to 2s by at most three steps 4, one for each direction; then step 2 gives time s+1. So r_(s+1) <= (U_u(U_u(U_u(r_s))))^u, and r_L = phi^(-1)(P(L)), because for s = L there is only the cube (2L)^3.
>
> *6. Closing.* Let C(b) = ((1+b)/(1-b)) [(1+b^2) log(1+b)/b - b log b], which increases for b <= 1/4. The derivative of log U_v in v is a quotient whose numerator 2 log(1+r) + 2 r^(2v) log(1/r)/(1+r^(2v)) falls with v and whose denominator w phi'(w), w = U_v, rises for w <= 1/4; at v = 1 it equals C(r). So U_v(r) <= r exp((v-1) C(b)) as long as the output is at most b, and by continuity in v it stays below b if r exp((u-1) C(b)) < b. Put c = 3 C(b) and z_s = -log r_s. Then z_(s+1) >= (1+1/s)(z_s - c/s). If z_L >= mL + c(1+1/L) with m > 0 and r_L e^(c/L) < b, then z_s >= ms + c(1+1/s) for all s >= L by induction, z_s increases, and b is never reached. So S(s;w) <= r_s <= e^(-ms) for w in [2L,2s]^3. For a fixed w let s -> infinity: lambda_2/lambda_1 <= e^(-m).
>
> *7. Numbers.* For P(L) <= 0.058 and L >= 256 take r_L <= 0.0299, b = 0.0305, c = 3.486, m = 0.01/L; the two conditions hold at L = 256 and become weaker as L grows. For 17 <= L <= 255 the recursion of step 5 is run first (finite computation).
>
> *8. The continuum.* Let p be the left side of (a), p < p' < 0.0594, R' = phi^(-1)(p'), and b slightly above R' with mu = -log R' - 3 C(b) > 0. The side s_0 = R_0/a_N tends to infinity, so for large N, uniformly on the window, r_(s_0) <= R' and R' e^(c/s_0) < b, and step 6 holds with m s_0 = mu - c/s_0. By step 3 of section 4 this is true at beta_N(R;bbar) for every admitted R >= R_0. For R >= 2R_0 the box with s = R/a_N and w = (s,s,s) lies in the range, so lambda_2/lambda_1 <= e^(-m) and S(s;w) <= exp(-(mu - c/s_0) R/R_0). With p' -> p and b -> R' the gap is at least F(r)/R_0, F(r) = -log r - 3 C(r), r = phi^(-1)(p).

**R9.** *PAPER, 6.1, replace "Then steps 1 and 4 alone give the gap (TRANSFER, Theorem 1)," by:*

> Then steps 1 and 4 alone give a gap of at least 0.035/R_0, one vacuum and one phase for every limit along these periods (TRANSFER, Theorem 1, which is printed with 1/46, with the lattice input (I_1) taken from Theorem 3.0),

**R10.** *PAPER, section 8, replace "(seeds/SEEDS.md; paper proof with ball arithmetic and a second program; **not refereed**)" by:*

> (seeds/SEEDS.md, Revision 1; paper proof with ball arithmetic and a second program; one internal referee, who supplied two missing arguments, used a third program and compared the bounds with simulations)

*"At this size 0.0445 is a sufficient threshold (same file; the refereed table in OVERLAP 1.3 has 0.044)." becomes* "At this size 0.0445 is a sufficient threshold (same file; OVERLAP 1.3 has 0.044)." *Section 10, row "Section 8, strong coupling": "one each". Row "Section 8, weak coupling": "one each". SUMMARY, "The two ends", replace "and on 2 x 4^3 for b <= 0.77 (not refereed)" by* "and, with the threshold 0.0445 that is enough at this size, on 2 x 4^3 for b <= 0.77 (one internal AI referee)". *Replace "a lattice gap for b <= 0.8138" by* "a lattice gap, for the state with free boundaries, for b <= 0.8138". *After "no repeated step exists." add* "A plan to join the two ends by block steps failed a numerical test in the form we tried."

The folder seeds/v2 has logs of two programs for b <= 0.85 on the same box (P <= 0.0441), but no text and no referee. Do not quote it yet.

**R11.** *SUMMARY, question 3:*

> 3. Is there a method with rigorous error bounds for ratios of SU(2) partition functions on small four-dimensional boxes: 2 x 4^3 for b between 0.8 and about 1.3, or 3 x 6^3 up to about 1.9? (Beyond these values simulations and estimates say that the test on these boxes is itself false.) In three dimensions Francescato certifies such boxes up to b = 2, because there the time slices are exactly solvable. Tensor renormalisation has been proposed for this kind of computation (Meurice, arXiv:2612.06189), without error bounds so far. An answer would extend the lattice gap, not prove the continuum gap.

*Are the questions already answered?* Question 1: not in our notes; as worded now, the answer is "no" for a trivial reason (R6). Question 2: no; the watch report has the three-dimensional counter-model and nothing in four dimensions. Question 3: no; the only rigorous computation of this kind found is three-dimensional. Our own estimate (SEEDS, section 0, item 4) is 1.0 to 1.1 for the present method on 2 x 4^3 with 10^2 to 10^3 core hours.

**R12.** *PAPER, section 3 (a), replace "It needs a box with sides R_0/a_N of at least 17 lattice steps (Theorem 3.0); for a box of fixed physical size this holds on all fine lattices, so it costs nothing here." by:*

> On the lattice it needs a box whose short side R_0/a_N has at least 17 steps, and 256 for the bound on all higher levels together (Theorem 3.0). Here R_0/a_N tends to infinity with N, so this costs nothing.

*PAPER, 7.1, after "<= 1/46 at bare coupling b." add:*

> The word keeps the older threshold 1/46 because our checked Lean files have it. The two thresholds differ only by a fixed factor in the size: if P(L;b) <= 0.058 and L >= 256, then P(n;b) <= 2 e^(-0.01 n/L), so every box n >= 453 L passes at b.

*PAPER, Theorem 3.0, "Smaller boxes": "(two programs for the threshold, one for the constant 0.01)" becomes* "(two programs)".

**R13.** *SUMMARY, "The implication", replace "Suppose that a periodic box of one fixed physical size R_0 passes a test on its partition functions, on all fine enough lattices and for all couplings in a small window." by:*

> Let R_0 be one of the periods of the construction, large enough (a condition without numerical value: PAPER.md, section 2). Suppose that the periodic box of physical size R_0 passes a test on its partition functions, on all fine enough lattices and for all couplings in a small window.

*"for one fixed renormalisation schedule" becomes* "for one fixed renormalisation schedule and one fixed coupling at unit scale".

**R15.** *PAPER, Status, second item, last two sentences:*

> A fourth read the threshold 0.058 and our account of earlier work (prior-art/overlap/referee1). A fifth read version 6 as a whole, with the summary and the appendix (referee4). The present version applies that report and has not been read again.

*APPENDIX, first lines, replace "F and G are new in version 6 and were not read by a referee as texts" by* "F and G were read once, in version 6 (referee4)".

## 4. The two new Lean folders (state of the logs when this report was finished)

Read on 23 December 2026, 01:16 (+04). **Neither log has a RESULT line, so nothing from either folder may be quoted as checked.** Both runs were still going.
- step-a/threshold-058/check.log: the older files and three of the seven new ones (Purity, Growth, Rows) have exit=0. RowsData, OneBox, Wilson58 and Ladder58 are missing, and with them every theorem on the Wilson theory, the axiom check and the rejection of the planted variants. What has compiled so far are the abstract steps on sequences and the program that reads the table.
- step-b/check.log: Torus, Limit, Hilbert, Model and Box have exit=0. Join (the final theorem), Trivial, the axiom check and the planted variants are missing. What has compiled so far are the two lemmas for one torus, the limit theorem, the Hilbert space with its semigroup, the model and the Wilson box.

So the sentences on both folders in PAPER, 6.2, and in SUMMARY are true as printed at this time.

**step-a/threshold-058, what its theorems say** (statements read by me, proofs not read). For a compact second countable group, a continuous unitary representation, b >= 0 and the weights of 6.2 (numbered from 0 in these files, so x_0 is the largest), with P(L) as in the paper:
- P(L) <= 0.058 gives x_i <= e^(-0.01/L) x_0 for i >= 1 at every L >= 20, and with 0.001 in place of 0.01 at L >= 17, on **every** box with transverse sides at least 2L (no "factor two").
- For L >= 256, T >= L and sides between 2L and 2T: the sum over i >= 1 of (x_i/x_0)^T is at most e^(-0.01 T/L)/30. So Theorem 3.0 for L >= 256 is contained in it. For L = 17, 18, 19 the constant 0.01 is not.
- 0.055 from L = 64, 0.052 from L = 4, 0.049 from L = 3, 0.04445 at L = 2, 0.030 at every L >= 1, with their own gap constants. P(L) <= 0.058 implies P(2L) <= 0.058 for L >= 256. SU(N) and SU(2) are instances.
- Transport with 0.058 in place of 1/46, from T_0 >= 256, gives a lattice gap at every coupling. The transport statement is a hypothesis.
- *Not in it:* Lemma 3.1 (bounds on D), the constants 0.035, 1.30, 6.70, any infinite volume or continuum statement, the test at any weak coupling. An earlier Lean proof of the theorem is da Silva Junior's (21 December).

**step-b, what its theorem says** (statements read by me, proofs not read). An abstract implication. *Hypotheses:* a structure that lists convergence of the correlations (first the cutoff, then the periods), continuity in the time separation, exact lattice translations and time reflection of the lattice fields, and finite range; a "slab formula" (the transfer-operator formula for expectations on finite cubes: standard, proved on paper, not in Lean); and the test with **1/46** at L = R_0/a_N, at the coupling of the period R_j, for infinitely many N at every large j. *Conclusion:* on the Hilbert space built from the limit, e^(-tH) has norm at most e^(-0.0109 t/R_0) off the vacuum, the vacuum is unique, the spectrum of e^(-tH) lies in {1} and the disc of that radius, and <v,Hv> >= (0.0109/R_0) |v|^2 off the vacuum.
- Nobody has derived the hypotheses in Lean from the released code of the construction. The files show that they hold together for the trivial group, which only excludes a contradiction.
- *Not in it:* the threshold 0.058, one phase, clustering in all directions, the joint spectrum, finite mass, the comparison of two periods, uniqueness across periods, the test itself. H is not constructed as an operator. No referee has read the folder.

**R14.** *PAPER, 6.2, paragraph "What is not in our Lean files". Use the text that fits the last line of each check.log.*

If step-a/threshold-058/check.log ends with RESULT OK, replace the first two sentences by:

> **What is machine-checked, 3: the threshold 0.058 (step-a/threshold-058; compiled by us, statements read by one internal referee, proofs not read).** In the setting of the first paragraph: P(L) <= 0.058 at one L >= 20 gives x_i <= e^(-0.01/L) x_1 for all i >= 2 on every box with transverse sides at least 2L (from L = 17 on with 0.001 in place of 0.01), and for L >= 256 the tail bound of Theorem 3.0. P(L) <= 0.030 is enough at every L >= 1. The theorem is SYLforge's, and da Silva Junior had a Lean proof before us. In our run most of the older files were taken over from earlier compilations; for five of them that compilation recorded no checksum.

and in table 6.2 split the row "Theorem 3.0 with 0.058; ..." into "Theorem 3.0 for L >= 256, and for 20 <= L <= 255 without the bound on the sum | machine-checked (6.2) | one, statements" and "the constant 0.01 at L = 17, 18, 19; the constants 0.035, 1.30, 6.70 under (a); Lemma 3.1 with 0.058; Remark 3.3 | paper; the arithmetic by two or three programs | one, with his own program".

If step-b/check.log ends with RESULT OK, write in place of "files for an abstract form of step 4 are written (step-b), with no completed check either":

> An abstract form of part of step 4 is checked (step-b; compiled by us, no referee has read the proofs): if a list of facts about the construction (convergence, continuity, exact lattice symmetries, finite range) and the transfer-operator formula for slabs are given as hypotheses, then the test with 1/46 at the couplings of all large periods gives a gap of 0.0109/R_0 and a unique vacuum for the limit. The facts are assumptions there and were not derived in Lean from the released code. One phase, decay in all directions and the joint spectrum are not covered.

and in SUMMARY replace "The threshold 0.058 and everything about the continuum are not proved in our Lean files so far." by the matching parts of: "The threshold 0.058 is checked too (after da Silva Junior). For the continuum only an abstract implication is checked, with the facts about the construction as hypotheses."

As long as a log has no RESULT line, the present text stands. The first sentence of step-a/threshold-058/README.md ("This folder proves in Lean 4 ...") and the statement in step-b/README.md that check.log is the output of the last run need that line too.

## 5. Status labels, against the folders

Right as printed: step-a/final, step-a/ladder, the grades in 6.2 for steps 2, 4, 5, 6, 7 and Proposition 5.2, certificate (one), certificate/v2 (not refereed), independence-bound, log-time, energy-shift, wilson-form, O(4) model, curvature (one each), WEIGHTS, MATRIX and EVIDENCE (none), stage2, kernel, energy-bound (one each). To be changed: seeds (R10), frames and effective-action (R2, R4, R5), two-ends (R1), the Lean folders (R14).

## 6. Can the paper stand alone

As a statement: yes. All cited files exist, and none is in a folder that is left out of the published copy. As a proof: no, and it says so (section 10). Steps 2, 4, 5, 6, 7 are outlines of files elsewhere, which is acceptable for a paper of this length if the reader is told early. *PAPER, section 1, reading guide, add:* "Complete proofs in this paper and its appendix: Propositions 2.1 and 5.2, Theorem 3.0 with the constants of the Main Theorem, and Lemma 3.1 from Theorem 3.0. The other steps are outlines; their proofs are in the files of section 10." With R8 this is true, apart from Proposition A of B_PROOF, which Lemma 3.1 quotes.

## 7. Scope

*Read in full:* PAPER, APPENDIX, SUMMARY, OVERLAP with Revision 1 and its referee report, TRANSFER, TWO_CUTOFFS with its Revision, WATCH, COMPARISON. *Read in the parts named:* ML1 section 3 (first half), ML2 (hypothesis, revision), CORE 2.3, LADDER (Corollary 2, Revision), SEEDS (answers, sections 3 and 4 by keyword, Revision, referee verdict), FRAMES, EFFECTIVE, KERNEL, ENERGY, STAGE2, STEP, TWO_ENDS, REMAINDER, RECHECK, INFORMATION, INDEPENDENCE, LOGTIME (answers, revisions, verdicts); Lean statements of step-a/threshold-058 and step-b. *Outside sources:* the related-work page and status page of da Silva Junior, and the public repository record of Bhattacharjee et al. (created 17 October; a commit message of 10 November names the "one-cube reduction of the continuum gap"; read through a web tool that returns summaries, first pages only).
*Not checked:* the text itself (no page opened by me); the proofs of ML1, ML2, DERIVATIVE, UNEQUAL, B_PROOF, COVER and TWO_CUTOFFS beyond their use here; the Lean proofs; the preprint, Grover, Maloney, Remondiere, rStation, Yan, Rajabu, SYLforge's drafts and Sussman and Alpoege (compared only through our notes); simulations.
