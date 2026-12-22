# Referee 1 on TOOLS.md, sections 2, 3, 4 (22 Dec 2026, 14:0x +0400)

Scope: Lemma Z, its strip form, input (S), Lemma T, the table, section 4, and the listed checks. Read as context: REDUCTION.md, B_PROOF.md, COVER.md 5, CORE.md 2, 3, 9.
Not refereed: sections 1 and 5, the facts quoted from the 15 Nov text, "First step of a proof" in 2 and 3 (one remark in 4.3 below).
PROVED = proof here. READ = opened by me. MEMORY = from memory, not opened. Program: ref_check.py, ref_check.log (58 s, all tests pass, both planted errors caught).

## 0. Verdict
No error that breaks Lemma Z, Lemma T or section 4. Each implication is correct with the repairs below. In order of seriousness:
1. **(Z_w) as displayed is contradicted by the numerics TOOLS.md cites for it.** READ arXiv 1112.2734, Fig. 3 (same b): the lowest SU(2) zeros are at about 2.197 + 0.151i (4^4) and 2.314 + 0.123i (6^4), i.e. C_0 Im b = 23 and 19 degrees.
   Section 4 needs 72 or 60 degrees (w > 0.467 or 0.389). The authors read their data as zeros that STABILISE at a distance from the axis. If so, no straight strip of the needed width exists for any large n.
   Only a version with variable width (1.3) survives. TOOLS.md omits the number; "(Z_w) separates the two theories" is not supported at the needed width. Numerical evidence, not a proof.
2. **Strip form: a factor log b is missing** in "n >= C(w) b exp(pi b/(2w))" as derived. The statement is true after a repair (1.2). Section 4 is unaffected.
3. **(Z_w) and (C_D) are not stated precisely enough**: m must grow with K (1.4); (C_D) must name the period, the blocks L_m and the scalar (4.1).
4. **Checks, Theorems A' and H: "kappa -> 0 starts at Haar measure" is wrong** (section 5). Scaling all couplings together repairs it; the conclusion stands.
5. **Prior art**: Penrose-Lebowitz 1974 very probably contains the mechanism of Lemma Z (section 6). No novelty claim before it is opened.
(S) is PROVED below with constants: b_0 = 1/500, c_1 = 1, C_1 = 96.

## 1. Lemma Z
### 1.1 Step by step: correct
- Z_n is entire, |Z_n| <= exp(6 n^4 |Re b|). On Omega (simply connected, zero-free, contains 0) take log Z_n(0) = 0; it is real on [0,b] since Z_n > 0 there.
- (i) Borel-Caratheodory with g(0) = 0, sup Re g <= 6n^4 R: |g| <= 2(6n^4R) r/(1-r). For 2n: 192 n^4 R r/(1-r). Sum 16*12 + 192 = 384. With r = (1+u)/2, r/(1-r) = (1+u)/(1-u) <= 2/(1-u), giving 768. Correct.
- (ii) Schwarz for psi^-1/R. Correct. It also gives u >= b/R > rho, which (iii) needs and the text does not say.
- (iii) om = log(r/u)/log(r/rho) is the weight of the inner circle; log(r/rho) <= log(R/b_0); log(1+x) >= x/(1+x) with x = (1-u)/(2u) gives (1-u)/(1+u). Correct.
  The two factors combine to at most A n^4 e^(-c_1 om n). Correct.
- Only Z_n and Z_2n for the ONE n used need be zero-free. Positivity of the measure is not used.

### 1.2 Strip form. PROVED, with a repair
Rectangle -w < Re z < b+w, |Im z| < w. Let g(t) = -log tanh(pi t/(4w)) = 2 sum_{j odd} e^(-j pi t/(2w))/j, the Green function of the strip on its axis. Images in the two ends, l = b+2w, s_k = (2k+1)l:
  -log u = G = sum_{k>=0} [g(s_k - 2w) - 2 g(s_k) + g(s_k + 2w)].
All brackets are >= 0 (g convex). The k = 0 bracket is 2 sum_{j odd} (1/j) E^j (1-e^(-j pi))^2 >= 1.830 E, E = e^(-pi b/(2w)). As 1 - e^(-x) is concave,
  **1 - u >= 0.839 e^(-pi b/(2w)) for all b, w > 0**, and (1-u)/E -> 2(1-e^-pi)^2 = 1.8309 as b/w -> infinity. So c(w) is a pure number. CHECKED against the Jacobi sn map, relative difference 4e-12.
*The missing factor.* omega = (1-u)/(2 log(R/b_0)) and R ~ b, so the lemma as printed gives only n >= C(w) b log b e^(pi b/(2w)).
CHECKED: (least n)/(b e^(pi b/2w)) for w = 0.467 grows 202, 206, 242, 284, 326, 368 at b = 10, ..., 10^6.
*Repair.* Replace (ii) by Koebe: F = psi^-1 is univalent, |F'(0)| <= 4 dist(0, boundary) = 4w, |F(z)| <= 4w|z|/(1-|z|)^2. So rho = b_0/(4w+2b_0) works, because (1-rho)^2 >= 1-2rho = 4w/(4w+2b_0).
Then **omega = (1-u)/(2 log(4w/b_0 + 2))**, free of b, and the printed claim holds for b >= b_0 (same ratios: 161, 130, 126, 126, 126, 126).
*Interface with (X_D).* With X = 1/(c_1 omega): if n >= X then A <= C(1+b)n, and if n < X use |D| <= 192 n^4 b. So Lemma Z gives (X_D) with p = 5. The printed text leaves this out.

### 1.3 Variable width: the exact minimal hypothesis
Only the hyperbolic distance d_Omega(0,b) matters: u = tanh(d/2), so 1-u = 2/(e^d + 1) >= e^(-d).
**Lemma V. PROVED.** (a) Let Omega contain {|y| < W(x), -w < x < b+w}, W >= w outside one interval of length l, W >= w_1 on it (w_1 <= w). Then
  1-u >= 0.17 exp(-2(l+2w)/w_1) e^(-pi b/(2w)).
Proof. Outside, up to distance w from the interval, use 1.2: d <= pi x/(2w) + 0.87 for each piece. On the interval enlarged by w on both sides a disc of radius w_1 about each real point lies in Omega, so the density is <= 2/w_1. Add. QED
(b) In general let s(x) be the largest s with [x-Ms, x+Ms] x (-s,s) in Omega. Then d <= coth^2(pi M/2) int_0^b pi dx/(2 s(x)).
Proof. The conformal radius of that rectangle at its centre is (4s/pi) exp(2 sum_{k>=1} (-1)^k g(2Msk)) >= (4s/pi) tanh^2(pi M/2), and the density is 2/radius. QED (M = 1: 1.19; M = 3: 1.0003.)
So the claim "a bounded stretch only changes C" is **correct if the width there has a lower bound w_1 > 0 independent of n and the length l is bounded**.
In general the exponent pi b/(2w) becomes **int_0^b pi dx/(2w(x))** (slowly varying w): the harmonic mean of w counts. Ahlfors' distortion theorem (quoted) gives d >= int pi dx/(2w) - const, so the method cannot do better.
CHECKED by finite differences: neck of half-width 0.3: slope 1.570 = pi/2, constant smaller by 5.5e-3. Half of [0,b] with w = 1, half with 0.5: slope 2.353, predicted 3 pi/4 = 2.356.
- Region really needed: a zero-free set {0 <= Re z <= b + delta, |Im z| < w(Re z)}, any fixed delta > 0. The disc |z| <= b_0 is free by (S). For even n, Z_n(-b) = Z_n(b) (centre signs eta_mu(x) make every plaquette -1), so nothing is needed on the left.
- One pair of zeros at distance delta_n from the axis, the rest outside the strip, costs a factor of order (delta_n/w)^2 (slit plane z = delta sinh(zeta): distance 2 arsinh(w/delta); not written out for the strip). At fixed b the decay then survives
  whenever n delta_n^2/log n -> infinity. A failing test thus requires pinching about as fast as n^(-1/2). Consistent: 2D Ising n^-1, U(1) data n^-3.07.

### 1.4 What (Z_w) should say
For a fixed m the lemma gives nothing: n = m L^K = exp(C_0 b_K + O(1)), while w < pi/(2C_0). Correct form, enough for section 4:
**(Z')** there are z < D/4 and infinitely many K with: for M_K ~ a_K^(-z), n = M_K/a_K, Z_n and Z_2n have no zero in {0 <= Re b <= b_K^max + delta, |Im b| < w_K(Re b)}, b_K^max = the largest b_K(h) in the window of (*), and
  limsup (1/b_K) d_K(0,b_K) < (1+z) C_0. For w_K = w constant this is C_0 w > (pi/2)/(1+z); by Lemma V a neck of fixed positive width costs nothing in the limit.
Relation to the data. If the zeros stabilise near Re b = 2.2..2.3 at |Im b| of order 0.1, they form a neck: (Z') can survive, (Z_w) cannot. If instead the lowest zero runs to the right (from 4^4 to 6^4 by 0.117, scaling predicts log(1.5)/C_0 = 0.151), it must stay to the right of
b_K, which is possible as n = exp((1+z)C_0 b_K), and no zeros may remain behind it. Two small lattices decide neither. Test (a) of TOOLS.md is the right test; it should report the zeros behind the lowest one, against 0.389 and 0.467.

## 2. The input (S). PROVED (only the Kotecky-Preiss theorem is quoted)
G compact, s a continuous real function, |s| <= 1, weight prod_p exp(b s(U_p)), torus of side n, d = 4, P = 6n^4 plaquettes. For SU(2), s = tr/2; for a general bound sup|s| = S replace b by bS.
*Polymers.* f_p = e^(b s(U_p)) - 1, |f_p| <= t := e^|b| - 1. Expand prod(1+f_p) over sets X of plaquettes and split X into components, connected through shared links. Different components have disjoint link sets, so by product Haar measure
Z = sum over families of pairwise compatible (no common link) polymers of prod phi(gamma), phi(gamma) = int prod_{p in gamma} f_p, |phi(gamma)| <= t^|gamma|.
*Counting.* A plaquette shares a link with at most 4*5 = 20 others. The number of connected k-sets containing a given plaquette is at most the number of k-vertex rooted subtrees of the 20-ary tree, C(20k,k-1)/k <= (20e)^(k-1). [Enumerated: 1, 20, 458 for k = 1, 2, 3.]
A polymer incompatible with gamma_0 contains one of at most 21|gamma_0| plaquettes.
*Kotecky-Preiss (QUOTED)* with a = alpha|gamma| and extra weight e^(c|gamma|): with x = t e^(alpha+c),
  sum over gamma incompatible with gamma_0 of |phi| e^((alpha+c)|gamma|) <= 21|gamma_0| x/(1-20e x) <= alpha|gamma_0|   iff   **(e^b_0 - 1) e^(alpha+c_1) (21 + 20 e alpha) <= alpha.**   (2.1)
Under (2.1), for all complex |b| <= b_0: Z_n(b) is not 0, log Z = sum_C phi^T(C) absolutely, and sum over clusters C containing p of |phi^T(C)| e^(c_1|C|) <= alpha (|C| = number of plaquettes with multiplicity). By uniform convergence log Z is analytic, 0 at b = 0.
*Cancellation.* Let |C| <= n-1. The support is connected through common vertices, so its projection to each coordinate circle Z/n is connected and covers at most n-1 of the n edges. So it lies in a box with n sites per side and no wrapping link, and lifts to Z^4 uniquely up to
translation, with the same links, incidences and phi^T. No non-zero translation maps a proper arc to itself, so each Z^4 translation class with |C| <= n-1 has exactly n^4 copies on the torus n and, by the same argument, 16n^4 on the torus 2n. All these terms
cancel in 16 log Z_n - log Z_2n.
*Remainder.* The clusters left (all wrapping ones, and non-wrapping ones with |C| >= n) have |C| >= n. Their sums are at most 16*6n^4*alpha e^(-c_1 n) and 96n^4*alpha e^(-c_1 n). Hence
  **|D_b(n)| <= 192 alpha n^4 e^(-c_1 n) for all n >= 1, |b| <= b_0, under (2.1).** Example: alpha = 1/2, **c_1 = 1, b_0 = 1/500, C_1 = 96** (21x/(1-20ex) = 0.368 <= 0.5). For c_1 = 1, alpha = 1/2 the largest b_0 is 0.0023.
The proof needs translation invariance (period 2 is enough for even n) and bounded range, so it covers U(1), the patterns of CORE.md and the actions of A', H when ALL couplings are small. It fails with e^(i pi Q), which is not close to 1.
Wording: "all clusters that do not wrap cancel" is not exact: on the torus 2n some non-wrapping clusters are too long for the torus n. They are in the remainder.
CHECKED for d = 2, SU(2), b_0 = 0.0106, n = 2, 3, 4: ratio to the bound at most 1e-10. The d = 4 bound was not tested by direct computation.

## 3. The weaker test (T_q): q = 1 is forced
- *Directly on r_q = e_{q+1}/Z^(q+1): no.* It is analytic where Z(1;w) has no zero, but |1/Z| is bounded only by exp(C n^4 R/(1-u)), and e_{q+1} may vanish, so there is no logarithm to take. Three circles give (1-om) C n^4 - om c_1 n: no decay. The lemma works
  for D because D is a combination of LOGARITHMS, of size n^4 and not e^(n^4).
- *Rigidity. PROVED.* If Z(j;w), 1 <= j <= q+1, have no zero in Omega, then P_j = j log Z(1;w) - log Z(j;w) is analytic there and O(n^4 R/(1-u)). Lemma Z applied to P_j - (j-1) log q' shows: if on a base disc P_j -> (j-1) log q' at rate n^4 e^(-cn) (q' equal levels), the same
  holds at b with rate c omega. (All P_j = (j-1) log q' means sum t_i^j = q'^(1-j), so e_{q'+1}(t) = 0 by Newton's identities.) So the number of vacua is constant along a zero-free region.
- From Haar measure q' = 1. So a zero-free neighbourhood gives the ORIGINAL test, and at larger boxes (T_q) for every q. An action that passes (T_q), q >= 2, but fails q = 1 for all large n must have zeros pinching [0,b]. T1 is therefore not a route to a statement weaker than (T).
  Another q needs another base point (e.g. a low-temperature expansion). CHECKED: 2D Ising, K = 0.6: D -> 3 log 2, nearest zero 0.4344 + 0.0261i at n = 32, n Im = 0.80, 0.82, 0.83, 0.84 for n = 4, 8, 16, 32.

## 4. Lemma T, table, section 4
### 4.1 The exact (C_D)
"b_N(h)" hides three things: the calibrated bare coupling depends on the period (B_PROOF F2), here M; the blocks are L_m, not one L (the schedule lets them grow), so L^(-DK) must be a_K^D; and D contains the scalar of B_PROOF (4.2), with the SAME bare coupling on both tori.
**(C_D), precise.** There are D > 0, C, K_1 such that for all K >= K_1, all N >= K, every admitted period M (4 | M, M >= R_adm, eps(M) < r_b/2) with C M^4 a_K^D <= 1, and all |h - beta-bar| <= eps(M):
  |D_N(M;h) - D_K(M;h)| <= C M^4 a_K^D,  D_N(M;h) = 16 log Z_beta(M/a_N) - log Z_beta(2M/a_N) at beta = beta_N(M;h), scalars included. C does not depend on N, K, M, h.
### 4.2 Lemma T: correct with this
M_K = the multiple of 4 nearest a_K^(-z), max(0, D/4 - eta) < z < D/4 (z > 0 is needed so that M grows). It is admitted for large K. Side M_K/a_K = exp((1+z)C_0 b_K + o(b_K)), uniformly for h in the window. The text quotes only an o(s_m) error (F2), not O(log b_K); the margin eta absorbs it.
So D_K(M_K;h) <= e^(O(b_K) - exp(delta b_K)) -> 0 uniformly in h. Fix one K with both terms < 2^-15. Then D_N(M_K;h) < 2^-14 for ALL N >= K and all h in the window, and by Theorem 1 sup_h D_infinity(M_K;h) <= 2^-14 < 2^-13. That is the hypothesis of Theorem 2 with R_0 = M_K.
All large periods R: beta_N(R;beta-bar) = beta_N(M_K;phi) with |phi - beta-bar| <= eps(M_K) (B_PROOF P2, 5.4), so the sup over the window is exactly what is needed. One K suffices.
### 4.3 Table and section 4
- Table correct: 72.00 and 60.00 degrees, w > 0.4669, 0.3890, exponents 3.3646, 4.0376. In 2D 1 + D/2 is correct.
- "D = 1" is a supremum: C_J/L per step gives a_K^(1-o(1)) only if L_m -> infinity; for constant L it is D = 1 - log C_J/log L, and the angle needed is above 72 degrees. The strict inequality covers the first case.
- Section 4 is correct with (Z') for (Z_w): n omega >= exp(((1+z)C_0 - pi/(2w) - o(1)) b_K) -> infinity. The missing log b is harmless.
- The plan for (C_D) compares densities only. The scalar bracket of (4.2) has weights a_{m-1}^(-4) and needs its own estimate (as ML1(c) does for two periods). TOOLS.md does not mention it.
- C_0 = 3 pi^2/11 for b = 4/g^2 is correct at one loop. beta-bar and h must be in the same units before section 4 is quoted.

## 5. The checks
- **4D U(1): consistent.** Reason better than "D does not tend to 0": if D(n) <= 2^-13 at one n, Proposition A gives a gap, against the massless phase (quoted). So for every large n, Z_n or Z_2n has a zero in any fixed neighbourhood of [0,b].
- **theta = pi: consistent.** At fixed theta = pi, (S) fails at b = 0. But by TOOLS.md's own remark other paths may be used, and the path theta: 0 -> pi at b = 0 does start at Haar measure. There the lemma FORCES zeros to pinch at theta = pi.
  CHECKED, 2D U(1): D = 2.1377, 2.0794, 2.0794 at theta = pi and the nearest zero is pi + i pi^2/(2A), A = n^2. So "no starting point" is not the full reason, and "this is where positivity enters" is too strong: the lemma uses no positivity; all content is in the zero-free hypothesis.
- **Theorem A: consistent** (even n, strengths s times the pattern). **A' and H: conclusion right, path wrong.** At kappa = 0 with b (and lambda) kept, H is a gauge theory at large b times a site law, not Haar measure; so is A' unless b = 0.
  Use s(kappa,b), s(lambda,kappa,b), s in [0,1]: (S) holds for small |s| by section 2, and zeros must pinch in s. It excludes only proofs that work for the whole class, as the text says.
- **1D Ising: consistent.** Sharp: least n * e^(-2b) = 4.85 at b = 2, 4, 8, 12 against pi/(2w) = 2.
- **Bound w <= pi/(2C_0) = 0.584**: correct for a straight strip with all large n, under scaling (MODEL, as stated).

## 6. Literature (two searches in standard mode)
- READ (text): Denbleyker et al., arXiv 1112.2734 (Fisher zeros of SU(2) and U(1); "stabilization ... away from the real axis can be used as a signature for a confining theory"). READ (abstract): arXiv 1005.1993 (SU(2) zeros stabilise farther than 0.15; "implications for proofs of confinement").
  So for lattice gauge theory the implication is in print as a heuristic. I found no theorem and no rate.
- FOUND, NOT OPENED (two downloads failed): Penrose-Lebowitz, "On the exponential decay of correlation functions", Commun. Math. Phys. 39 (1974) 165-184. The search excerpts confirm periodicity box, transfer matrix gap, subharmonic functions. MEMORY: its first theorem gives a transfer-matrix gap for
  finite-range lattice systems at fugacities in a region containing the origin and free of zeros of the PERIODIC partition function. That is the mechanism of Lemma Z in another variable. It must be read and cited; what may remain is b in place of the fugacity, explicit constants, and the test D.
- MEMORY: Dobrushin-Shlosman complete analyticity (zero-freeness for all shapes and boundary conditions gives decay) is related, with stronger hypotheses.

## 7. Own test (ref_check.py)
1D Ising: 525 cases, 0 violations. 2D SU(2) by characters: 20 cases, zeros located, zero-free rectangles certified by winding number (floating point), 0 violations. 2D Ising by Kaufman's formula for complex K (agrees with enumeration on 4x4 to 4e-15): 9 cases below K_c, 0 violations.
Planted: exponent pi b/(4w) in place of pi b/(2w): caught (151 of 525). Strip 1.5 times too wide, containing zeros: caught (139 of 525). The first run had one failure in my own zero search at n = 32 (it found the second zero); starting points changed, no test loosened.
