# Referee 1 on FLOW.md (22 Dec 2026, 14:35 +0400)

Read: FLOW.md, its logs and check_rp.py; OBSERVABLE.md with Revision 1 and its referee report; TOOLS.md with Revision 1 and section 4 of its referee report. Nothing in the document was edited.
Own program: ref_flow.py, log ref_flow.log (one process, 67 s, about 450 MB, floating point and 80 digits, 0 failures). First run: ref_flow_run1.log (kept; it has n = 12 in section 2).

## 0. Verdict
Certified as proofs, given what they quote: 2.1-2.6, (G), Theorems 1 and 2, Lemma 3, Theorem 4, corollaries (a)-(d), (e), (f), the inequality in (g), the Lee-Yang gap, physical scaling (i)-(iii). They hold with the precisions listed below.
False or not justified:

| # | Place | Problem | Repair |
|---|---|---|---|
| 1 | 4(g), last sentences; next attack 2 | The "missing" estimate Var_n(S) <= Var_2n(S_B) + K_2/16 is FALSE at every coupling with bounded slice specific heat, not only "at critical points". The half-weight block loses a term of order n^3. So (g) cannot feed (e) | drop S_B; compare the two tori directly (section 1.4) |
| 2 | 5.6 | "No bound -(log m)' <= Phi(r) can improve r", marked PROVED, is FALSE. The argument gives only Phi(r_inf) >= 1/b_1 | section 5 |
| 3 | 4(e), (E) | The quantifiers carry the content. Finite K_2 or C at each fixed b is NOT enough; it must be uniform on a window that moves with n. 2D Ising satisfies the pointwise form of (e) at EVERY K, K_c included | sections 1.2, 3 |
| 4 | 5.5 | "which is (E) again": contradicts section 4, which says that dominance and the pointwise flow do not imply each other | delete the clause |
| 5 | 5.1 | The counterexample is two-dimensional, the claim is about 4D | use 4D Ising (nu = 1/2, K_n ~ n^2 up to logs, QUOTED); the conclusion stands |

## 1. Section 4 (e) and (g)

### 1.1 (e): certified
With h = sqrt(2D/K_2): 0 <= D(b-h) <= D - hD' + K_2 h^2/2 = 2D - hD', so D' <= sqrt(2 D K_2). Correct.
*Start.* No strong-coupling expansion is needed. For b < h: at sides >= 2, D(0) = D'(0) = 0, so D'(b) <= K_2 b <= sqrt(2 D K_2). (For even n also D(-b) = D(b), by the usual sign change of links.) b*(n_0) > 0 by continuity.
*Theorem 5 of OBSERVABLE* is used correctly: it needs D' only for b <= b*(n), where D <= eta. The part of 4.1 that its referee left unproved (the converse) is not used.

### 1.2 Exact minimal hypothesis
n_k = 2^k n_0 (n_0 >= 2), b_k = b*(n_k) = first b >= 0 with D_b(n_k) = eta, d_k = D_{b_{k-1}}(n_k) <= C_0 eta^2 = 0.297 eta. For each k (from some k_0 on):
   **16 Var_{b,n_k}(S) - Var_{b,2n_k}(S) <= K_k   for all b in I_k = [max(0, b_{k-1} - sqrt(2 d_k/K_k)), b_k],   sum_k K_k^(-1/2) = infinity.**
Then b_k - b_{k-1} >= (1 - sqrt(d_k/eta)) sqrt(2 eta/K_k) >= 0.643 sqrt(eta/K_k) (the route through Theorem 5 gives 0.497). Proof: at b_{k-1} use (e); from there D <= (sqrt d_k + sqrt(K_k/2) (b - b_{k-1}))^2.
Only dyadic n, only b up to the border, nothing above it. K_k may depend on b if it is bounded on compact b-intervals, uniformly in n apart from the growth allowed by the sum.

**Warning (new, tested).** The place of failure is not the critical point. In 2D Ising AT K_c: D''/n^2 -> -(32/pi) log 2 = -7.060 (found -7.067 at n = 256), so the one-sided condition HOLDS there. For fixed K other than K_c, D'' -> 0. So sup_n D''(K,n) is finite at every fixed K,
and the gap still closes. The violation lives in I_k, just below the border: sup D'' = 1.85e-3 n^2 at n = 256 (ratio 14.6 from n = 64 to 256). At n <= 32 it is still below (log n)^2, so small-box data on SU(2) cannot decide the condition, and a test at a critical coupling alone would pass wrongly.

### 1.3 (g), the inequality Var_2n(S) >= 16 Var_2n(S_B): certified, shorter proof
Cut by the planes x_1 = 0 and x_1 = n. Given the links in these planes, S_1 and its mirror image S_2 are independent with the same conditional mean, so **Cov(S_1,S_2) = Var(E[S_1 | links in the two planes]) >= 0**, and Var(S) = 2 Var(S_1) + 2 Cov >= 2 Var(S_1).
Next direction: S_1 = S_11 + S_12, again mirror images, same uniform measure. The weights of S_1 in x_1 do not matter, so no patterned transfer operator is needed. The document's trace proof is also right: self-adjointness is enough, and the pattern does not depend on the new time direction.
Gauge fields: the links in the planes are the conditioning variables, links across are integrated; no gauge fixing. Valid for every real b.
*Half weights.* They must multiply: a 4D plaquette has two transverse directions, so its weight is 1, 1/2 or **1/4** (lying in two planes). With 1/2 there the 16 blocks do not add up to S. The text says only "half weight".
Tests: 2D Ising by determinants (= enumeration on 4x4), 21 points; Z_2 gauge theory on a 4x2x2 torus with exact gauge average, 6 couplings. No violation.

### 1.4 What (g) cannot do
Exactly, at b = 0 in 4D SU(2): Var_n(S) - Var_2n(S_B) = **1.5 n^3 - 0.375 n^2**, while D'' = 0.
At every b, with F = sum of the 48 n^3 plaquettes in the two planes: Cov(S_1,F) = Cov(S,F)/2 = 24 n^3 u'_{2n}(b). By Cauchy-Schwarz in the identity of 1.3
   **16 [Var_n(S) - Var_2n(S_B)] >= D'' + 1152 n^6 u'_{2n}(b)^2 / Var_2n(F)** (equality at b = 0: 6 n^3 for the first cut).
If the specific heat of a slice is bounded, Var(F) <= C n^3 and the right side is >= D'' + c(b) n^3 with c(b) > 0. The best this route gives is K_2 ~ n^3, D' ~ n^(3/2), and sum n^(-3/2) converges.
2D Ising, all covariances >= 0 (Griffiths): Var_n - Var_2n(S_B) >= D''/4 + n(1-u^2) at EVERY K. At K = 0.1, n = 12: 13.4 against D'' = 4.5e-6.
Repair: 16 Var_n(S) - Var_2n(S) = 96 n^4 (chi_n - chi_2n), chi = sum over q of Cov(s_p,s_q). The condition is chi_n - chi_2n <= K_2/(96 n^4). An interpolation must join the two periodic tori without free or weighted faces, or keep the covariances between blocks. Reflection positivity gives neither.

## 2. Lemma 3, Theorem 4, corollaries: certified
- *(b) => (a)*: |Z/lambda_1^m - 1| <= q^(m-1) |T|_1/|lambda_1| on K. *(a) => (b)*: Re f_m <= 6|w||Re z| and f_m(0) = 0 give a normal family; the limit is fixed by the real axis. No cancellation in limsup |Tr T^m|^(1/m), because multiplicities are positive. Then e^g is an eigenvalue
  through the Fredholm determinant. Second branch: mu/e^g is constant on the uniformised disc; it continues as a zero of det(1 - c^-1 e^-g T), and for c = 1 as a double zero. Real axis: contradiction. "All large m" is needed; dyadic m would not do.
- For discs (c) the lemma is stated only for regions containing 0. The proof works for any region meeting [0,infinity) (normalise at a real point). One line should say so.
- *Superharmonicity.* P is analytic, T(1-P)/lambda_1 is an analytic family of compact operators, log of the spectral radius is subharmonic (Vesentini, QUOTED) and continuous. Correct, with value +infinity allowed.
- *Pole.* R(e^{-zV} 1) = 0, so |R 1| <= C|z| |R|; hence |mu| >= 2|R| forces |mu - <g,1>| <= C|z|, one simple zero. The text needs this line, since |R| may be smaller than z^4.
- *Four links.* Yes: links with spin > 0 form a graph without end points, so it contains a cycle; with all sides >= 4 every cycle has >= 4 links, including loops around the torus. Spin 1/2 costs z (I_2/I_1 ~ z/4).
  Side 3 gives order 3, side 2 order 2. Test (3D Z_2 gauge theory, exact loop basis): order 2.002 (2x2, 2x4), 2.998 (3x3, 3x4), 3.998 (4x4, dimension 131072). Verdict item 4 should repeat "sides >= 4".
- *Uniformity in w.* C_w enters only near 0, where M - (4-eps)G -> +infinity. The bound is 4 G_Omega with no w. If the region is reached only for w >= w(K), the statement is about the liminf, as written. Same for c in (b).
- Test on the 4x4 gauge slice: dominated on a grid for |z| <= 0.40; m/(4 log(0.40/K)) = 1.21 to 4.20.
- (a) constants 4 and 8 right. (b) right (Hopf in the half-disc). (c) 0.21635 right, 3.07 covers 3.062 plus one constant factor; the discs b_j - rho_j stay inside known ground because rho is nonincreasing. (d) needs rho nondecreasing in mu. Harnack 2/rho right.
- Lee-Yang gap >= 2h: right, sharp as K_t -> infinity (400 random cases, least ratio 1.02).

## 3. (G), Theorems 1 and 2, estimate (E)
- **(G) certified.** The constraint drops out since the integral of J f is 0; the change of the marginal of J is inside Q. Own test: 3-state Potts, slice 3, action inserted along a cylinder of 120 steps: 2.7425389 on both sides. "Action of the two slices only" gives 1.899 and is rejected.
- **Theorem 1 certified.** "Large w" must be uniform on [b_0,B]. omega = m log(1/m) is not nondecreasing on (1/e,1] and vanishes at 1: use m(1 + log(1/m)).
- **Theorem 2 certified.** The proof works at one n at a time. l >= c_0 n at b_0 holds for large n (or by (P1)), not for all n.
- **(E)**: equivalent to the flow for small m, sufficient in general. It must say: for every B there is w_0(B) such that the bound holds for ALL b in [b_0,B] and w >= w_0(B). With w_0 depending on b it proves nothing: let log m_w fall by w on (b', b'+1/w); for each fixed b the bound holds for large w, yet m_w -> 0 beyond b'.
- 2.2, 2.3, 2.5, 2.6 certified (2.6 as a form on finite combinations of eigenvectors; for unbounded H the eigenvectors must lie in the domain of A).

## 4. Physical scaling: certified
- 51/121 = b1/(2 b0^2) for SU(2), sign right for b = 4/g^2: -(log a)' = 1/b_1 - (51/121)/b + O(1/b^2). With C = 1/b_1 the bound loses b^0.42, so without a comparison of cutoffs the two-loop term is needed. a must be the same function as in C2.
- (iii) is right with the precise (C_D) of tools/referee1 section 4.1. "ONE large B" means: K large enough depending on eps, D, the constants of (C_D), c_0, I and the unquantified o(s_K) of the text; B = max over the window of b_K(h); M_K ~ a_K^(-z), max(0, D/4 - eps) < z < D/4; C >= 0. So B cannot be made explicit from the text alone.
- Improvement: in (iii) the flow is needed at ONE size, n = M_K/a_K, not at all dyadic n.
- Verdict 2 ("must be C(b) = ...") should add "unless (C_D) holds".

## 5. Section 5
- **5.6 is wrong as stated.** For r = a/m the flow is (log r)' = -(log m)' + (log a)' <= Phi(r) - 1/b_1 + O(1/b). A scaling limit r_inf forces Phi(r_inf) >= 1/b_1 and nothing at other r. If Phi(r) <= 1/b_1 - delta for r >= r_*, then r is driven below r_* and the argument closes.
  Example: Phi(r) = 1/b_1 + (1-r)/2 is continuous, satisfied by exact scaling with r_inf = 1, and drives r = 5 to 1.000000. "Every value of r is a fixed line" is true only if the bound is an equality with Phi constant.
  What does follow: Phi cannot be < 1/b_1 at a value of r that some theory covered by the same proof has as its limit. So a restoring bound must use something that singles out the theory. This is a restriction, not an obstruction; the class of ideas is open.
- 5.1: the bound 4 n^2 sqrt(2 eta chi) agrees with (f). 5.2: the link identity and the sum 12 E[S] are right; the statements on the nonlocal X are MODEL and not checked. 5.3: identity and count (+ twice, - twice) right; the reading "b_1 is exactly the failure" is interpretation. 5.4 right. 5.5 is an honest report of a missing bound.

## 6. Planted wrong statements, all rejected
K_2 <= C (log n)^2 for 2D Ising; Var_n - Var_2n(S_B) <= C (log n)^2 off criticality; factor 4 on a slice of side 3; factor 5 on 4x4; (G) with the action of two slices only; pointwise slope <= 1/rho; field gap >= 2.1 h; claim 5.6.
Corrections to my own program: the first plant had a badly chosen threshold and only n <= 64 (one FAIL in ref_flow_run1.log), extended to n = 256. A second run failed twice: 40 digits gave rounding noise where D < 1e-60 (no violation at 80 digits), and the factor-5 plant needs K < 0.01.

## 7. Not checked
Vesentini, Lee-Yang, Kosterlitz-Thouless exponents and Penrose-Lebowitz (quoted, not opened); (P1)-(P3), (C_D), C2, B2; the 2D O(4), Theorem A and sector rows of the table; any 4D non-abelian numerics. Whether (E) or the variance condition holds for SU(2): nothing here bears on it.
