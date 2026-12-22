# TARGET: what a proof of (T_q) for 4D SU(2) must use

Lane weak-target, 22 Dec 2026, 13:50 +04. Paper proofs, NOT REFEREED. PROVED = proof written here (relative to CORE.md, COVER.md and their referee reports). QUOTED = theorem of others, from memory.
CHECKED = floating point, one program. MODEL = expected, not proved. No novelty claimed, no literature search made.
Notation of COVER.md section 5: Z(a;w) = sum_i x_i(w)^a, time side aL, transverse sides w_i L; R_q = e_{q+1}(x^a)/x_1^{a(q+1)}; E_i = energies above the lowest level.
t(a;w) = sum_{i>=2} (x_i/x_1)^a, h = log(1+t), p(a;w) = 2 log Z(a;w) - log Z(2a;w), F(a,b) = log Z with those two sides, the others fixed.
P(L) := p(L; 2L,2L,2L) = 2 log Z(L,2L,2L,2L) - log Z((2L)^4). It is one of the terms of D: D(L) >= P(L) >= 0. e^{P(L)} is the effective number of levels.

## 0. Answers

1. **Theta = pi.** Whether pure 4D SU(2) at theta = pi passes (T_q), q >= 2, stays OPEN (MODEL: yes, q = 2). Nothing in the proof of CORE Theorem 2 prevents it: an explicit SU(2) lattice gauge theory with adjoint
   matter satisfies all hypotheses of that theorem at theta = pi and passes (T_8) at every size (Theorem 1, PROVED). For q >= 2 the theta filter eliminates nothing. Filters left: Theorem A (2^(n^2/4) low levels), and a new one,
   filter C, the critical 4D Ising model inside the positive-loop class. Each excludes every fixed q. Theorem A' excludes only q = 1, Theorem H only q <= 7. Table in 1.4.
2. **Threshold.** q = 1: P(L) <= 1/46 at one size already gives the gap (Theorem 2; the present text needs D <= 2^-13). No threshold for P can exceed 2.66 in 4D or 0.71 in 2D, because massless theories have these values.
   The 4D constant is within a factor 122 of the best possible; the same argument in 2D closes at P = 0.231, within a factor 3.1. q >= 2: Theorem 3 lowers the required E_{q+1} M (M = longest side) from 4196 to 530 for q = 2; massless theories force at least 5.44.
3. **Reformulation.** Five statements with a sign or a monotonicity are eliminated, each by a massless or a gapped example. One survives, (S_q): a uniform decrease under doubling, that is, no fixed point above the threshold. It is
   false in every massless theory, its sign near weak coupling is the sign of asymptotic freedom (MODEL), and it is equivalent to (T_q) from some size on (Theorem 4). It is therefore a restatement with a sign, not an easier problem.

## 1. Theta = pi and q >= 2

### 1.1 Intuition
Theorem 2 of CORE forbids ONE low level: the anomaly makes the twisted sector even-dimensional. Two vacua exchanged by reflection satisfy it. The numbers Z_z = 1 + (-1)^(z01z23+z02z13+z03z12) are the traces of two levels on which
the centre flips act by 1 and by (-1)^(e.m). All 64 agree (CHECKED), T = 1 is hermitian in all four directions, odd twists give 0, D = 15 log 2. So the data used in that proof are consistent with exactly two levels.
A gauge theory with this pattern: 2D U(1) at theta = pi (cover-groups/referee1, section D).

### 1.2 Theorem 1. PROVED
**Take the action of CORE Theorem H (fields h_x, k_x, U_e in SU(2), positive loop couplings lambda, kappa, b) times e^(i pi Q), Q the one-cell charge of core/referee1 1.3 for the links U_e. There are b, kappa, lambda such that this theory
satisfies (Q1)-(Q3), has hermitian transfer operators in all four directions, and passes (T_8) at sizes 2^k for all k >= 1 (coarse units). It has D >= 1.15 at every even size, as CORE Theorem 2 demands, and P(Q odd) at theta = 0 is as small as we like
at any given size. For each given size and couplings large enough for it, (T_q) fails for all q <= 7.**
Proof. (i) Fix finitely many untwisted boxes. Let lambda -> infinity: the site law tends to the uniform law on the orbit O, (h,k) = g(i,j)g^-1. Then kappa -> infinity: each normalised link factor puts mass 1/2 on each of U_e = +-g_x g_y^-1.
What is left is exactly Z_2 gauge theory of the signs with weight 2b sigma_P. Then b -> infinity: flat signs, 2^(V-1) 2^4 configurations. So Z(box)/c^V -> 8 for every box, with one constant c = c(lambda,kappa,b) for all boxes.
(ii) In these limits every plaquette of U tends to 1 in probability, and abs(q_c) <= C eps^2 when all plaquettes of c are within eps of 1 (referee2, 2.1). Q is an integer without twist, so Q = 0 with probability -> 1, and Z(pi)/Z(0) -> 1.
(iii) By (5.1) of COVER, R_8 is a continuous function of finitely many box numbers, and at Z = 8c^V it is 0; for q <= 7 the limit is R_q = binom(8,q+1) >= 1. So (T_8) at size 2 holds for suitable finite couplings.
(iv) COVER Theorem 3 uses only x_i >= 0 and that Z depends on the set of sides. At theta = pi, T is hermitian, so x_i = lambda_i^2 >= 0; exchanging two axes sends Q to -Q and Z(pi) is real. So it applies: (T_8) at all sizes 2^k. QED
**Openness principle** (used again below): (T_q) at one size is an open condition on finitely many box numbers and it propagates. So a limiting theory that passes makes all nearby finite couplings pass, at all sizes 2^k L.
What theta = pi still forces. PROVED: P(L) > 1/46 at every even L (else D -> 0 by Theorem 2). So if (T_q) holds there, then for all large k, x_2+...+x_q >= 0.01 x_1 on (2^k L; (2^(k+1) L)^3): at least two and at most q levels have E L bounded, at all sizes.

### 1.3 Filter C: critical Ising with positive loops. PROVED from two QUOTED facts
Action: lambda sum tr h_x^2 + kappa sum tr(h_x U_e h_y^-1 U_e^-1) + b sum tr U_P on the coarse lattice, all couplings >= 0, isotropic and homogeneous. As lambda -> infinity, h_x = +-1 with equal weight, and the theory becomes
(4D Ising model at K = 2 kappa) x (SU(2) Wilson theory at b). Take b = 0. Then all 64 twist ratios are exactly 1.
- kappa large: R_2 -> 0 at one size, so (T_2) holds at all sizes 2^k and (T_1) fails: two levels. By openness also for large finite lambda and small b > 0.
- 2 kappa = K_c: (T_q) fails for every q at every size. QUOTED: the inverse correlation length m(K) is positive and tends to 0 as K increases to K_c. Suppose (T_q) holds at K_c at size L. By openness it holds near K_c with one rate m_0 > 0:
  at most q levels below m_0 on all large cubes 2^k L. Take K < K_c with m(K) < m_0/4. For small momenta k the function G(t,k) = sum_x e^(ikx) <s_0 s_(t,x)> is continuous in k, so at one large t it exceeds G(0,k) e^(-m_0 t) for all k in a
  neighbourhood of 0. For large cubes this neighbourhood contains more than q lattice momenta, each with a level below m_0 of its own momentum: contradiction.
- finite lambda: for given q and a given finite list of sizes, (T_q) at 2 kappa = K_c fails for lambda >= lambda(q, list), by continuity.
So "positive loop couplings, homogeneous, isotropic" does not imply (T_q) for any fixed q.

### 1.4 Number of low levels (E n bounded) and what each example still excludes
| Example | Low levels on transverse n^3 | (T_q) excluded for |
|---|---|---|
| Theorem A (strengths 0, b; b >= b_0) | n^2/4 independent tubes, two levels each: 2^(n^2/4) in directions 1, 2. In directions 3, 4 the operator over one period has rank 1. PROVED: e^p >= 1.193^(n^2/4). CHECKED, b = 12: E_2 n of one tube = 0.039, 0.0064, 0.0010 at n = 2, 3, 4, and E_3 n = 2.3, 4.2, 6.0 | every fixed q at even n >= 8 |
| Theorem A' (h -> -h) | at least 2. With an added lambda tr h^2, lambda large, b small: exactly 2 (1.3) | q = 1 |
| Theorem H (SU(2) -> Z_2) | 8 = number of flat Z_2 fields on T^3, independent of n (at the couplings of Theorem 1) | q <= 7 |
| Filter C at K_c | unbounded: more than any q below any fixed energy | every q |
| 4D U(1), Coulomb phase (QUOTED) | independent of n, unbounded in the energy cut: about C^3 w1w2w3/(3 pi^2) one-photon levels with E L <= C, and flux levels g^2/2 e^2, 2 pi^2/g^2 m^2 on a cube | every q |
| 4D SU(2), theta = pi | 2 (MODEL) | q = 1 (PROVED, CORE Theorem 2) |

| Strategy (CORE section 4) | For (T_q), q >= 2 |
|---|---|
| 1 Positive loop couplings | **stays excluded for every q**: A, C. (With m independent copies of h the class also contains 2^m equal vacua) |
| 2 Bounded response to boundary holonomy | **allowed again**: theta no longer excludes it; the U(1) filter does not touch an SU(2)-only statement (referee1 of core) |
| 3 Centre-flux duality | **stays excluded for every q**: A; and in isotropic models C at b = 0 (all 64 ratios 1, massless) |
| 4 Reflection-positivity inequalities between twisted and untwisted boxes | theta and H drop out (H for q >= 8); **stays excluded** by A and C |
| 5 Monotonicity of D in the size | **stays excluded**: A; also D increases in the ordered 2D Ising model (section 3) |
| 6 Thin-torus twist ratio | true but no input, as before |
| 7 Convexity in the coupling | **stays excluded**: U(1) |
| Sector test on the twisted corridor | theta-blindness is no longer an objection. The other one stays: a massless theory with twist mass c/l passes at every l (MODEL) |
| Odd-flux growth; odd charge has weight >= 0.34 in a passing box | **no longer necessary**: Theorem 1 passes (T_8) with P(Q odd) near 0. Arguments in which odd charge is rare are allowed again |
| "True to all orders, or by site reflection positivity, or by symmetry, hence cannot suffice" (CORE section 3, (1)-(4)) | void for q >= 2 as far as theta is concerned |
A theta-blind proof of (T_q) must be compatible with two vacua. It cannot give one vacuum. For a gap in every phase it need not.

## 2. The threshold

### 2.1 Theorem 2 (q = 1, one shape). PROVED for Z = Tr T^a with T >= 0 (or T hermitian and L even), Z a function of the set of sides, d = 4
**If t(L;(2L)^3) = s <= 1/90, in particular if P(L) <= 1/46, then t(2^k L;(2^(k+1)L)^3) <= (90 s)^(2^k)/90 for all k >= 0.** So lambda_2/lambda_1 <= (90 s)^(1/L) on all cubes 2^(k+1)L.
Proof. (1) One side, 2 -> 4, unit L, other sides fixed. With e(b) = log x_1 for transverse side b: F(1,2) = 2e(1) + h(2;1) = e(2) + h(1;2). Reading F(1,4) and F(2,4) with the side 4 as time,
 2F(1,4) - F(2,4) = 4[2e(1) - e(2)] + 2h(4;1) - h(4;2) = 4h(1;2) - 4h(2;1) + 2h(4;1) - h(4;2) <= 4h(1;2), as h(4;1) <= h(2;1). So **p(1;4,w') <= 4h(1;2,w').**
(2) Let u = t(1;2,w') <= 0.06, t = t(1;4,w'). Then 1/(1+t) >= sum of squares of x_i/sum x = e^-p >= (1+u)^-4 > 1/2, so t < 1. And (1+t)^2/(1+t^2) <= e^p <= (1+u)^4. The left side increases on [0,1], so t <= 2u(1+2u): put t = 2u+4u^2;
 2t(1+t^2)^-1 >= (1+u)^4 - 1 reduces to 2u^2-4u^3-u^4 >= (2u+4u^2)^2(4u+6u^2+4u^3+u^4), true at u = 0.06 (0.00632 > 0.00475) and after division by u^2 the left side falls and the right side grows with u.
(3) Three sides: for s <= 1/90 the bounds are 0.02272, 0.04750, 0.10402, so t(1;4,4,4) <= 9.3614 s. Doubling the time squares: t(2;4,4,4) <= 87.7 s^2 <= 90 s^2. This is the same shape at 2L. Iterate.
(4) P <= 1/46: 1/(1+t) >= e^-P > 1/2, so t < 1, and 2t/(1+t^2) <= e^P - 1 gives t <= 0.01099 < 1/90. QED
The identity in (1) is B_PROOF section 2 (f); the gain is only in the bookkeeping (closing constant 90 for s, 46 for P, in place of 2431 for D).
**Use in the chain. PROVED.** If D(L) <= 1/46 then P(L) <= 1/46 and the same steps for all shapes give D(2^9 L) <= 1.1e-4 < 2^-13 at the same bare coupling (check_constants.log). So **(*) of REDUCTION.md may be replaced by D_infinity(R_0;b) < 1/46**, with the
conclusion at 2^9 R_0. The test P alone needs the continuum limit for the unequal box (R_0,2R_0,2R_0,2R_0) (lane two-periods/unequal).
Must-fail cases: critical 2D Ising never gets below P = 0.785; constant 3 in place of 4 in (1) is violated by 2D Ising in 7 of 14 cases; ratio of the two sides up to 0.9999 for a 4D massive scalar, so 4 is sharp (CHECKED).
Exact fixed points of the recursion s -> tau^(d-1)(s)^2, tau from (2) (CHECKED): s = 0.1320, 0.0394, 0.01175 and P = 0.2306, 0.0758, 0.0232 for d = 2, 3, 4. Limit of the method (MODEL): scaling by kappa in place of 2 gives s < kappa^(-3 kappa/(kappa-1)), at best e^-3. In a dilute gas log t moves by 3 - mL per unit of log L: decrease means mL > 3.

### 2.2 Massless theories: what no threshold can exceed
**Corollary (PROVED).** A family without a uniform gap has P(L) > 1/46 at every L, and max over the listed w of R_q(c;w) >= A^-6 at every L for every q (A from Theorem 3). For a scale-invariant spectrum E_i(w) = eps_i(w)/L these numbers do not depend on L.
| Massless family | P | D | first level on the cube, E_2 M |
|---|---|---|---|
| 4D Weyl fermion, antiperiodic in all directions | 2.657 | 6.931 = 10 log 2 | pi sqrt 3 = 5.441, 16 states |
| 4D photons with electric and magnetic fluxes, coupling g^2 | 5.53 at g^2 = 12, 5.65 at 2 pi, 7.82 at 0.5 | 32.98 at g^2 = 2 pi | min(g^2/2, 2 pi^2/g^2, 2 pi) <= pi |
| 2D critical Ising | 0.785 | 1.920 | pi/4 |
| 2D Majorana, antiperiodic | 0.708 | 1.040 = (3/2) log 2 | pi |
CHECKED: Z is unchanged when time and space are exchanged, to 10 digits, for Weyl and photons; Weyl on the unit cube gives log Z = (2/3) log 2.
- Photons on a box with longest side w_max L: four one-photon states at 2 pi n/(w_max L) for each n >= 1, so E_{q+1} w_max L <= 2 pi ceil(q/4). On cubes with g^2 = 2 pi: E_{q+1} M = pi for q <= 12, 2 pi for q = 13..24, 8.89 at q = 100, 12.57 at q = 1000 (CHECKED).
  For large q, E_{q+1} M ~ (3/4)^(4/3) (30/(pi^2 n_*))^(1/3) (log q)^(4/3) with n_* = 2 (entropy of the photon gas; n_* = degrees of freedom).
- So a rule "E_{q+1} M >= C(q) on the cube of side M implies a gap" needs C(q) > 5.44 for q <= 16 in 4D, and growth at least of order (log q)^(4/3). In 2D it needs C(1) > 4 pi: the state made by the stress tensor gives E_2 M <= 4 pi in every unitary conformal
  theory, with equality for the monster theory (QUOTED). Energy alone never suffices without the number of states: the proofs need the sum t. The step from one to the other: t(L) <= e^(-E_2 L/2) t(L/2).

### 2.3 Extrapolation lemma. PROVED
**Let 0 <= s_1 < ... < s_K < m, z_1..z_K in (0,1] distinct, and z_k^m = sum_j lambda_j z_k^(s_j) for all k. Then abs(lambda_j) <= abs(l_j(m)), l_j(m) = prod_{i != j} (m-s_i)/(s_j-s_i).** So sums of K exponentials with bases in [0,1] extrapolate no worse than polynomials of degree K-1.
Proof. z_k = e^(-mu_k), 0 <= mu_1 < ... < mu_K. psi(mu) = e^(-m mu) - sum lambda_j e^(-s_j mu) has K+1 terms and the K zeros mu_k, the maximum by Descartes' rule. So the zeros are simple, the coefficients alternate, sign psi'(mu_k) = (-1)^k and lambda_K > 0.
chi = d psi/d mu_k (derivative with respect to the parameter) = -sum (d lambda_j/d mu_k) e^(-s_j mu) has K terms and the K-1 zeros mu_i, i != k, so its coefficients alternate too and none vanishes. chi(mu_k) = -psi'(mu_k) has sign (-1)^(k+1); k-1 zeros lie to the left, so chi > 0 near
-infinity and d lambda_K/d mu_k < 0. By alternation every abs(lambda_j) decreases in every mu_k. Scale mu by eps -> 0: abs(lambda_j) increases to its confluent limit abs(l_j(m)). QED CHECKED: 400 random cases, largest ratio 0.75.

### 2.4 Theorem 3 (q >= 2, better constant). PROVED
Unit length u, integer c, K = K(q). Let B = (q+1)c, N a set of K-1 integers in [qc,B] with max N = B, Lambda = sum over s in N of abs(l_s(2B)) for the nodes N and 0. W = {c,2c,...,(q+1)c} and N. A = (2q(q+1))^(q+1) (2 Lambda + 1).
**If R_q(c;w) <= sigma for all w in W^3 with A^6 sigma < 1, then R_q(2^k c; 2^k w) <= A^-6 (A^6 sigma)^(2^k) for all k and w in W^3**, and COVER Theorem 4 follows.
Proof. The Step Lemma of COVER 5.3 with three changes. (a) Test and tail are taken at time c: (L1) holds for real powers a >= 1, so R_q(a;.) <= sigma^(a/c) for a >= c, and (L2) with exponent q gives sum_{j>q} y_j(kc)^b <= sigma y_1(kc)^b for b >= qc, k <= q+1. (b) F(b) = polynomial (5.1) in
g(kc,b) = sum_{j<=q} y_j(kc)^b, k <= q+1, vanishes at b = 0, because then all q+1 power sums equal q and e_{q+1} of q ones is 0. So 0 is a free node, and K-1 others suffice. On N: 0 <= E <= (q+1)^(q+1) sigma Y^b, abs(E-F) <= (q+1)^(q+1) sigma Y^b.
(c) Lemma 2.3 replaces (L4): an m in 2W is in W or satisfies B < m <= 2B, and in the second case abs(F(m)) <= 2 Lambda (q+1)^(q+1) sigma Y^m. Then E(m) <= (2 Lambda+1)(q+1)^(q+1) sigma f(c,m)^(q+1), and (L3). Three sides, then time doubling, as in COVER 5.4. Theorem 4 needs cubes of side >= 4qc: finitely many
further Step Lemmas at fixed k, while the bound tends to 0. QED
| q | K | log10 A new | needed E_{q+1} M, M = longest listed side, up to log of the multiplicity: new | old |
|---|---|---|---|---|
| 2 | 10 | 12.8 (c = 40, N = 80, 82, 86, 92, 100, 108, 114, 118, 120) | 530 | 4196 |
| 3 | 51 | 67 | 3720 | 41424 |
In general old = 6 log(9) B^2 with B about K(q), new = O(q K(q)). The best C(q) lies between c (log q)^(4/3) and O(q K(q)); K(q) (number of monomials of q levels) is the loss. For q = 1 the special argument 2.1 costs a factor 2 per side, not A.
Attempts to repair q >= 2 to the quality of q = 1: (i) scaling factors 1.5 to 5 in place of 2: about 480 at best (hand estimate); (ii) the logarithmic identity of 2.1 with q equal levels gives p(1;4) <= log q + small, but p <= log q does not bound the number of levels
(many small ones can imitate it), so e_{q+1} cannot be dropped; (iii) next: levels labelled by centre flux, one test per flux sector, no K(q). Not done.

## 3. Reformulations with a sign

### 3.1 The weak-coupling side
MODEL: on a fixed box Z(n^4;beta) e^(-6 n^4 beta) beta^(9 n^4/2) ~ beta^(3/2) (log beta + const): the flat fields have 4 parameters and a U(1) stabiliser, and the logarithm comes from the 16 central points. U(1): beta^(3/2) exactly to leading order. So P(L) ~ (3/2) log beta(L):
the effective number of levels goes to infinity at weak coupling, and (T_q) fails there for every q. CHECKED on one site: beta<S> = 2.82, 2.89, 2.92, 2.94 at beta = 10, 10^2, 10^3, 10^4 (limit 3 predicted, 4.5 without zero modes; the size of the logarithm is not confirmed).
With beta(2L) = beta(L) - 8 b_0 log 2, b_0 = 11/(24 pi^2): P(2L) - P(L) ~ -0.386/beta(L). Negative, and zero in U(1). On the twisted corridor the first correction has the opposite sign (one-loop/ONE_LOOP.md), so the untwisted torus is the right box.

### 3.2 Eliminated
| Statement | True in part | Eliminated by |
|---|---|---|
| (a) Finite-box plaquette mean exceeds the infinite-volume mean (in a scaling theory: the excess free energy G falls with L). G(L) = sum_k D(2^k L)/16^(k+1) >= 0 always | weak coupling: dG/dbeta = 3/(2 beta) > 0 | **massless**: the same holds in 4D U(1), leading order |
| (b) Levels E_i(n,beta) fall as beta grows at fixed n (Griffiths type) | 2D models, Ising | **massless**: holds in 4D U(1) in both phases (Ginibre inequality, QUOTED), E = g^2/2L |
| (c) P(L) does not increase with L; or P strictly decreases with L | all 2D gauge theories: P strictly decreasing in the area (PROVED: dp/da = 2<log x>_a - 2<log x>_2a < 0) | **massless**: P is constant for photons. Strict version: multiply a massless theory by one with Z = 1 + e^(-delta V): P strictly decreasing, still massless. Also CHECKED for critical x massive 2D Ising: 1.763, 1.617, ..., 0.890, 0.790 -> 0.785 |
| (d) D decreases with L | disordered phases | gapped example against it: 2D Ising at 1.005 K_c, D = 1.946, 1.960, 1.991, 2.035, 2.072 -> 3 log 2. And Theorem A |
| (e) E_{q+1} L increases with L | 2D gauge theory, massive phases | **massless**: product example of (c) |

### 3.3 What survives
**(S_q).** u_k = max over w in W^3 of R_q(2^k c; 2^k w). There is a continuous phi > 0 on (0,infinity) with u_{k+1} <= u_k - phi(u_k) for all k >= k_0. For q = 1 one may take u_k = P(2^k L).
**Theorem 4. PROVED.** (i) (S_q) for some k_0 holds if and only if (T_q) holds at some size 2^k (with the threshold of Theorem 3, for q = 1 of Theorem 2). (ii) So (S_q) is false in every theory without a uniform gap. (iii) q = 1. Suppose P is continuous in L > 0, P -> infinity as L -> 0, P(2L) = Sigma(P(L)) with
Sigma continuous (one coupling), and Sigma(u) < u for large u (the weak-coupling sign). Then (T) holds at some size if and only if Sigma(u) != u for all u >= 1/46.
Proof. (i) If (S_q) holds, u decreases, and while u >= u_* each step loses at least min phi on [u_*, u_(k_0)]: finitely many steps. Conversely after passing u_{k+1} <= A^6 u_k^2 (q = 1: s_{k+1} <= 90 s_k^2), so phi(u) = (1 - A^6 u_(k_0)) u works on the values taken. (ii) from Theorems 2, 3 and COVER Theorem 4.
(iii) Let Sigma(u0) = u0 >= 1/46 and suppose the test holds at
some size. Then P(L) -> 0 as L -> infinity through all L (B_PROOF, Prop. A (iii)), so P takes the value u0 at some L_0, and P(2^k L_0) = u0 for all k: contradiction. If there is no zero, Sigma(u) < u on [1/46, infinity) by continuity, the sequence P(2^k L)
decreases, and its limit would be a zero unless it falls below 1/46. QED
For q = 1 after passing: P(2L) <= 47 P(L)^2 up to higher order, so (i) holds with u = P from the first k_0 with P < 1/94 on.

Tests:
| Theory | (S_q) | Source |
|---|---|---|
| free photons; 4D U(1) at weak coupling | false for every q: u constant; u tends to a positive constant (QUOTED massless phase) | 2.2 |
| 2D SU(2), 2D U(1) | true, q = 1, at every size: P = 1.65, 0.89, 0.17, 1.4e-4 and 1.72, 1.03, 0.15, 1.1e-5 for areas 0.2, 0.8, 3.2, 12.8 | PROVED monotone, CHECKED |
| 2D U(1), theta = pi | q = 1 false (P -> log 2), q = 2 true: tail 2.2, 0.42, 3e-3, 2e-11 | CHECKED |
| 2D Ising, 0.97 K_c | true, q = 1: P = 0.881, 0.803, 0.753, 0.657, 0.409, 0.105, 0.0047; R_2 also falls | CHECKED |
| 2D Ising, K_c | false: P -> 0.785, R_2 -> 0.0846 | CHECKED |
| 2D Ising, 1.03 K_c | q = 1 false (P -> log 2), q = 2 true: R_2 = 0.169, 0.108, 0.086, 0.064, 0.025, 1.9e-3, 4.8e-6 | CHECKED |
| 3D Z_2 gauge theory, confined, beta = 0.3, 0.5 | q = 1: P = 0.77 -> 0.0025, 1.69 -> 0.18 for L = 1 -> 2 | CHECKED |
| same, deconfined, beta = 0.95, 1.2 | q = 1 false (P -> log 4), q = 4: tail 0.47 -> 0.28, 0.19 -> 0.035 | CHECKED |
| same, beta = 0.7 (confined, critical 0.761) | P rises first, 1.85 -> 2.10: the decrease need not start at the smallest lattice size. Hence "k >= k_0" | CHECKED |
4D Z_2 gauge theory: q = 1 at small beta, q = 8 at large beta, by the convergent expansions (QUOTED); no numerics here.

### 3.4 What it says about a proof
The weak-coupling side supplies only the sign near u = infinity. What is missing is a lower bound for phi on the compact interval [1/46, P_0]: no fixed point at intermediate coupling. MODEL warning: SU(2) with enough massless fermions has the same sign at weak coupling
and a positive measure, and flows to a massless fixed point. So positivity, reflection positivity and the sign of the first coefficient cannot suffice; the field content must enter at intermediate coupling. Together with filters A and C: the uniform Wilson coupling must enter too.

## 4. Self-review
- Weakest points for a referee: 1.2 (i) order of limits and "one constant c for all boxes"; 1.3 the momentum argument at K_c; 2.4 (a), tails at transverse side kc and times b >= qc; Theorem 4 (iii), hypotheses are for a one-parameter theory and not verified for 4D SU(2).
- 2.2 compares with families that satisfy the hypotheses of Theorem 2 (positive levels, Z symmetric in the sides); the Weyl family is not a bosonic lattice model. Among gauge-type examples the smallest P found is about 5.5 (photons).
- Tests use one program each. The 2D Ising values use the free-fermion solution, compared with direct diagonalisation at L = 1, 2 (P = 0.8465, 0.8820 both ways).
Next, in order: (1) referee for 2.1, since it changes (*); (2) flux-sector version of 2.1, to replace K(q) for the eight electric flux levels; (3) the function P(L) for 4D SU(2) between weak coupling and 1/46 as a numerical experiment, to see whether the decrease is uniform.

## 5. Files
check_threshold.py/.log (2.1, 2.2), check_levels.py/.log (2.3, constants, photon levels, tube of Theorem A, Ising, 2D gauge), check_flows.py/.log (R_2 and D flows, 3D Z_2 gauge, one-site SU(2), integer nodes; ignore its line c = 12, where nodes coincide),
check_constants.py/.log (constants of 2.1, two-level family of 1.1). Run: python3 -I FILE; each under one minute. No jobs running. Not committed.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)
Referee 1: no error in Theorem 2 (section 2.1), its use in the chain, Lemma 2.3, Theorems 1, 3, 4. Corrections:
1. 2.4, end: the constant is O(q K log q), not O(q K); with B = 2qc the stated order holds (proof in the report). The numbers 530 and 3720 stand.
2. The ceilings 2.66, 0.71, 5.44 limit only theorems that assume nothing beyond T >= 0 and symmetry in the sides (the Weyl example is not a gauge theory). For pure gauge examples only P = 5.53 is shown.
3. (S_q) is equivalent to (T_q) from some size on at ONE coupling. The continuum version needs phi, the starting size and the bound independent of the cutoff.
4. 3.2(e): the strict form is eliminated for q <= 16 only. Photon levels at 2 pi: q = 13..84. Theorem 1 passes (T_8) at sizes 2^k only.
5. In the chain: keep "for all |b - beta-bar| <= eps(R_0)". The gap is then >= (log 2)/(2^9 R_0) by quoting B1, or >= 0.0109/R_0 from the same proof. Stronger form by UNEQUAL Theorem V: rho_oo(2;(2,2,2);b) > e^(-1/46) for those b.
6. (22 Dec, from step-a/threshold) In the class "T >= 0, symmetric sides" the ceiling for q = 1 is at most log 2 = 0.693 (two equal vacua), not 2.66; Lean refutes every threshold >= 0.7. 1/46 is proved in Lean.
