# Referee 1 on INDEPENDENCE.md (22 Dec 2026)

Internal AI referee, adversarial brief, own programs (ref_groups.py, ref_su2.py; logs beside them; no import from check.py). The document was not edited.
Label CHECKED = floating point or 30-digit arithmetic without error enclosure; "by hand" = proof re-derived.

## 1. Verdict

**No error found in any proof**: Theorem 1, Corollaries 1 and 2, the sharp-constant statement, Proposition 2, Theorem 3 with step 2, Corollary 4, Theorem 3', the finite-group remark, Proposition 5.
**Wrong or unjustified as printed, in order of weight:**

| | Where | Problem | Repair |
|---|---|---|---|
| 1 | Section 0 row 2 ("uniformly in the volume") | False without a lower limit on n. For fixed n, b s-bar -> 3/4 - 1/(4 n^4) (BOXNUMBER Theorem 3: log Z = 6Vb - ((9V-3)/2) log b + log log b + O(1)); at n = 2, b = 10^21 the claimed error 0.0127 is below the true deviation 1/64. Theorem 3 itself has the condition and is right. | R1 |
| 2 | Credit, section 4 | Chatterjee's theorem covers **every d >= 2** (not d = 3, 4 only). By convexity it already gives, for U(N), b s-bar -> D/d and **J = o(1/b)**. So "the bound was 5/(4b)" is only the lab's own earlier bound, and Theorem 3' for U(N) without the rate is not new. | R2 |
| 3 | Table of section 4 | Called CERTIFIED, but the rows 10^9 and 10^10 are rounded inwards: b J <= 0.37 is printed, the certified value is 0.3723; 1.217 and 1.961 are printed for 1.21676 and 1.96129. The size of torus for which the rows hold is not stated. "From b = 10^8" is claimed for all larger b but only five values were computed (true, one sentence is missing). | R3 |
| 4 | Section 0 row 1, section 3 (c), section 5 (a) | "Two exact reasons": the second one uses n >= e^(2.69 b), the one-loop relation between b and the lattice spacing. That is an estimate. In 5 (a) an upper bound that is too weak is used as if it showed that the event is absent; for thresholds below 1.79 this can be proved. | R4, R5 |
| 5 | Section 4, (K); section 5 (d) | "Compatible with everything here" shows only that the printed inequalities do not exclude a jump. Corollary 4 is not available at the unit scale, by the document's own (b). | R6, R7 |
| 6 | Section 5, T = 2 | The threshold is b < 0.0213, not 0.022: 48 b^2 = 0.0232 at 0.022, above 1/46 = 0.0217. | R8 |
| 7 | Section 6 | The table mixes proofs, single examples and "the proof stops here". | R9 |

## 2. Theorem 3 (first priority)

**Step 1. Certified.** The comb is a spanning tree (M^4 - 1 links); N = 3M^4 - 4M^3 + 1. In this gauge a link of direction mu is the product of the holonomies of at most three rectangles 1 x |x_i|, i > mu, up to conjugation; so q_l <= sum |1 - W_i|, and (1) follows by Minkowski. CHECKED link by link on 4^4, 5^4, 6^4 (ratio <= 1).
W(k) = sum of c_ij lambda_i^(n-k) lambda_j^k with c_ij >= 0, i gauge invariant, j in the sector with two charges, both from the same positive operator: needs K >= 0 only. Convexity with W(0) = 1 gives 1 - W(k) <= k (1 - W(1)) for 1 <= k <= n; the heights used are <= m < n/2. CHECKED on S3 by exact transfer matrices, n = 8.
**Step 2. Certified, by hand and by finite differences.** The field U -> U Vec(U) moves the angle with speed sin(theta); div = (sin^3)'/sin^2 = 3 cos(theta). For U_p = U_1 U_2 U_3^-1 U_4^-1:  Sig_p = a_1 + Ad(U_1) a_2 - Ad(U_4) a_3 - a_4, X s_p = Sig_p . F_p.
With U_p = (U_1 U_2 U_1^-1) U_1 U_4^-1 (U_4 U_3^-1 U_4^-1) the four factors have exactly these vector parts, and induction over the factors gives |F_p - Sig_p| <= e_2(q). Tree links have a_l = 0.
*Which plaquettes:* on 4^4 (n = 2m+2, the smallest allowed), 5^4 and 6^4 every plaquette is either inside (4 links, number 6M^2(M-1)^2) or contains exactly one link of the box or none. For n = 2m+1 the count changes (planted, refused); so n >= 2m+2 is needed and enough. Derivative of each plaquette against Sig_p . F_p: 6 x 10^-10. Planted wrong sign of the third link: defect 2.0.
**Step 3. Certified.** (i) 36 and 3, (ii) 86 = 37+22+9+13+4+1 and 14.4, (iv) 5.3 follow from |x_i| <= m alone. 24 x 2^(-1/2) (2e/3)^(3/2) = 41.40. (iii) from e^y - 1 - y >= y^2/2. 3N/N_p - 3/2 = (2M+1)/(2M^2) <= 1/(2m). All signs in the division by Y are right.
**Closed form. Certified:** the error divided by (log b/b)^(1/6) is a sum of non-increasing terms for b >= 10^12; I find 16.8 at 10^12 (the text's cruder combination gives 19.93), limit 16.1. At b = 10^9 the constant 21 fails with this choice of m (24.5).
**Jump. Certified:** limits of convex functions; f'(b-) and f'(b+) are limits of torus means at points of differentiability, and both lie in one interval. This covers all translation-invariant states.
**Table (second program):** lattice sums by plain enumeration at 10^8 and 10^9 and by one-dimensional means, agreement to 7 digits. 10^8: b J <= 0.9861; 10^9: 0.5793; 10^10: 0.3723; 10^12: 0.1685; 10^14: 0.0788.
*Free gain (CHECKED):* the true lattice sums are 7/3, 6.7, 1.7 in place of 3, 14.4, 5.3 for large m. The constant 21 would become about 11.
**Free energy:** the document states no bound on the free energy itself, only its use through convexity.
**Corollary 4. Certified.** With D = del - eta take x = D/(3/2 + 2 eta) above and x = 2D/3 below; both are <= 1/2 and both exponents are >= V D^2, the first because 3 + 4 eta <= 6. eta(2 x 10^12) = 0.365, so the range is not empty.
**Theorem 3'. The list of changes is correct;** I went through each one. The limit is D/d since d(d-1)/2 plaquettes carry D(d-1) variables per site. It needs phi real. The word PROVED is acceptable with "short form"; constants are absent.

## 3. Theorem 1 and its corollaries

**Certified.** Hoelder needs: K >= 0 trace class (Mercer, kappa(1) finite); |K_t| <= C_t K, since all convolutions by class functions are diagonal together; M_t >= 0; everything commutes with Pi. Sides 1 and 2 cause no problem. After d - 1 directions (d for bonds) each C_p has power n x 1/n. No pointwise kernel bound enters.
Exact test, different method (sum over all link configurations, histogram of plaquette classes): S3, Q8, S4, A5 on nine tori with 3 to 12 plaquettes, 60 random arrays each: largest quotient 0.905; Corollary 1 never violated. Planted: ratio at the trivial representation (146 violations); weight not of positive type (cutting multiplies Z by 46.9, exact fractions).
**Largest ratio at the trivial representation:** the criterion (w^(r)/w^(1) increases with b) is right. Product formula for phi_P re-derived, also for real m; Potts and abelian cases right; SU(3) is only CHECKED, as the document says.
**Corollary 2.** Convex function below the multilinear interpolation of its vertex values: right.
**Proposition 2 and the by-product P <= 48 T^3 log(1/zeta(b)). Certified** (4-dimensional factor 3|w|, |w| = 8T^3, p <= 2h). 16 exact cases on S3: largest quotient of logarithms 0.78. log(1/zeta(1)) = 0.878 <= 1 and zeta(x) x^(3/2) increases.

## 4. The negative statements: proof or estimate?

| Statement | Status |
|---|---|
| (E), reason (a) | **A proof about a class of arguments**, given quoted facts: Ising in d >= 5 satisfies all hypotheses of Theorem 1 and P is unbounded there. I re-read BOXNUMBER Proposition 6: the argument is sound; it uses couplings K(N) -> K_c, so what is excluded is a bound **uniform in the coupling**. The wrong sign in two dimensions is numerical input. The Potts gauge transition is quoted from memory (I did not open the paper); it excludes (K) for the class |
| (E), reason (b) | Correct. The cost T^3 log b is real, not only an upper bound: for fixed T and b -> infinity the count of Gaussian variables gives 3|w| log b (bound: (9/2)|w| log b) |
| (E), reason (c), e^(-10.7 b) | **Estimate** (one-loop scaling, 4 x 2.6917 = 10.767, powers of b dropped). It says that the present bound misses (E), not that no refinement can work |
| (K) | Remains open; no proof that the tool cannot work. See R6 |
| (G1)-(G3), e^(-2b) | e^(-2b) is the best value of the **bound** (s_p <= 2). As printed an estimate; R5 makes it a proof for thresholds below 1.79, given the size of the box. (c) signs: a correct observation. (d): see R7 |
| Certificate | Correct: Corollary 1 gives only 1 - Z(cut)/Z >= 0. Numbers 4.09, 2.02, 57 per cent, 4.0, 16.7, 37.6 reproduced. Proposition 5 certified by hand |

## 5. Section 6, line by line

Row 1: non-integer P: **provable** for small B (first order in B: the coefficient at 2j = ceil(P)+1 has exactly one negative factor); value -3.9 x 10^-5 at P = 3/2, B = 0.05 confirmed. Negative adjoint coupling: confirmed at (b, b_A) = (2, -0.1), first negative at dimension 5, and (8, -0.5), at dimension 8 (CHECKED). Staggered signs: immediate. That the *conclusion* fails is shown for S3 only.
Row 2: correct, structural. Row 3: provable, and more is true, see R9. Row 4: example, confirmed on other groups. Row 5: I searched for a counterexample (linear programming over all admissible weights, nine tori, S3, Q8, S4, A5): none; OPEN is the right word. Row 6: provable (a jump gives power decay, the Wilson coefficients fall faster than any exponential).

## 6. Credit

Opened: abstract pages of 2005.00899 (v1), 2205.07376 (v2), 1602.01222 (v6), 2511.07297; pages 1 to 4 of 2511.07297v2. Not opened: full texts of the first three.
- **Faria da Veiga, O'Carroll (abstracts):** U(N), d = 2, 3, 4, Wilson action, free and periodic boundary conditions; stability bounds on Z with constants independent of lattice size, spacing and coupling; a bound of the generating function of plaquette fields by the multi-reflection method, factorised into one-bond, one-plaquette quantities; a quadratic upper bound of the action. By convexity this gives b s-bar = O(1), not its limit (my inference). I could not check the exponent 2^d (d-1)/r nor the remark on complex sources.
- **Chatterjee, Theorem 2.1, as restated by Brennecke (Theorem 1 of 2511.07297v2):** G = U(N), every N >= 1, d >= 2, cube {0..n}^d with free boundary, weight exp(-S/g^2), S = sum Re tr(1 - U_p): free energy per site = (|E_n^1|/(2 n^d)) N^2 log g^2 + explicit constant + N^2 K_d + o(1), where o(1) -> 0 as n -> infinity and g -> 0 independently. No rate in the statement. Brennecke computes K_d.
- **Rates.** A free-energy error eps(b) gives by convexity an error of order eps^(1/2) for b s-bar. The cited theorem gives o(1). Theorem 3 gives (log b/b)^(1/6), for SU(2), on tori, with constants. Two searches found no earlier explicit rate; that is not a statement that none exists.
- A search summary of hep-lat/0508003 mentions an older rigorous bound, uniform in the volume, on the probability of a large plaquette. It should be looked up before the tail part of Corollary 2 is described as new anywhere.

## 7. Exact replacement texts

**R1.** Section 0, row 2, replace "uniformly in the volume, so" by "**on every torus n^4 with n >= (b/log b)^(1/3) and in infinite volume, so**". Add after the closed form in Theorem 3: "The condition on n is needed: for fixed n, b s-bar -> 3/4 - 1/(4n^4) (BOXNUMBER, Theorem 3)."

**R2.** Section 0, row 2, replace "the bound was 5/(4b)" by "our earlier bound was 5/(4b); for U(N), J = o(1/b) follows from Chatterjee 2016". Replace the last paragraph of "Prior art" by:
"S. Chatterjee, arXiv 1602.01222, Theorem 2.1 (read as restated in C. Brennecke, arXiv 2511.07297v2, Theorem 1): for U(N), every N >= 1 and d >= 2, on a cube with free boundary, the free energy per site is its leading logarithm plus an explicit constant plus o(1), as n -> infinity and g -> 0 independently. By convexity this gives b s-bar -> D/d with D = N^2, and J = o(1/b), for U(N). So Theorem 3' for U(N) without the rate is his. Theorem 3 adds SU(2), an explicit rate, finite tori and numbers, by another route. No rate appears in the statement as restated. Brennecke computes the constant K_d."

**R3.** Table, columns 10^9 and 10^10: "2 b s-bar between: 1.121, 2.283 | 1.216, 1.962"; "b J(b) <=: **0.581** | **0.373**". (Other columns are rounded correctly.) Add below: "Half-sides of the boxes: (1320,46,33,33), (2720,95,68,68), (5760,201,144,144), (25440,890,636,636), (115200,4031,2880,2880); the row for 2 b s-bar holds on n^4 with n >= 2m_1 + 2, that is n >= 2642, 5442, 11522, 50882, 230402. Each bound on b J holds for all larger b: keep the box and put x = x_0 + 0.6 log(b/b_0); then x/b, 1/b and b^(1/2)(x+1)e^(-x) all decrease (x_0 >= 5)."

**R4.** Section 0, row 1, replace "for two exact reasons (section 3): the tool holds word for word in models where P is unbounded, and its error ... that is e^(-10.7 b)" by "for one exact reason and one estimate (section 3): the tool holds word for word in models where P is not bounded uniformly in the coupling; and its error is a fixed fraction of 1/b per plaquette, while (E) needs n^(-4), about e^(-10.77 b) if the lattice spacing follows the one-loop formula (ESTIMATE)". In 3 (a), replace "a bounded P, or (K)" by "a bound on P uniform in the coupling, or (K)". In 3 (c), after "is needed" insert "(ESTIMATE: one-loop spacing, powers of b dropped)".

**R5.** Section 5 (a), replace "So 'no large field in the box' is not available, for any threshold." by:
"So the union bound gives nothing, for any threshold. For s_0 < 1.79 the event 'no plaquette of the box has s_p >= s_0' in fact has probability tending to 0 when n >= e^(2.69 b). Proof. Fix all links but one. Its weight is e^(b Re(U S)), S a sum of six unit quaternions. Starting from the best U, a rotation by at most arccos(1 - s_0) reaches s_p >= s_0 for a chosen plaquette p, and costs at most |S| s_0 <= 6 s_0. Hence P(s_p >= s_0 | all other links) >= c(eps) e^(-(6 s_0 + eps) b), for every surrounding. On n^4/16 links without common plaquettes (n even) these are independent trials, so the probability of no success is at most exp(-c(eps) (n^4/16) e^(-(6 s_0 + eps) b)), which tends to 0 if 6 s_0 + eps < 10.76. QED (That n >= e^(2.69 b) is the relevant size is the one-loop ESTIMATE.)"
Section 0, row 3: append "(ESTIMATE for the size of the box)".

**R6.** Section 4, (K), replace "is compatible with everything here" by "is not excluded by the inequalities proved here. This is not a proof that the method cannot be improved. Bounds of this type alone cannot give (K) at every b: Theorem 3' also holds for SU(2) in d = 5 and for phi_P with large P, where transitions are seen numerically at moderate b".

**R7.** Section 5 (d), replace "With Corollary 4 (uniform sums only) it is C eta delta M^4, still first order in delta." by "A two-sided bound like Corollary 4 at the unit scale, which is not available by (b), would give C eta delta M^4, still first order in delta."

**R8.** Section 5, replace "passes the box test only for b < 0.022 (it is of second order in b" by "passes the box test P <= 1/46 only for b < 0.0213 (it is 48 b^2 at leading order".

**R9.** Section 6, add a line under the table: "Status. Proved: non-integer P for small B, staggered signs, raising, indicator functions, and the structural remark on 2 x 1 loops. Checked at examples: P = 3/2 at B = 0.05; negative adjoint coupling at two points. In rows 1 and 4 the failure of the conclusion, not only of the proof, is shown for finite groups only." Row "Raising couplings", append: "The bound with the constant zeta(b+nu)/zeta(b) is false: it is reversed for uniform nu, because d/db log(Z/zeta^(6V)) = 6V (s-bar of a free plaquette - s-bar) >= 0."

## 8. Programs

ref_groups.py (59 s, RESULT OK): exact Theorem 1 on S3, Q8, S4, A5; Corollary 1; Proposition 2; rectangles; search for row 5. Planted and refused: trivial-representation constant; no positive type; raised coupling; 1 - W(3) <= 1.2 (1 - W(1)).
ref_su2.py (28 s, RESULT OK): geometry of step 2 on three tori; lattice sums; table; closed form; tail; Corollary 4; section 6 coefficients; R5. Planted and refused: sign in Sig_p; n = 2m+1; divergence 2 cos; constant 21 at b = 10^9.
Not covered: check.py line by line; the text of Balaban-type results behind (E) and (G); the quoted theorems (Ginibre, Laanait-Messager-Ruiz, infrared bounds); SU(3) beyond the author's check.
