# FLOW: a differential inequality in the coupling that keeps the lattice gap open

Lane gap-flow, 22 Dec 2026. Status words: PROVED = full proof here, NOT REFEREED. QUOTED = theorem or fact of others. CHECKED = exact models in floating point (check_flow.log, check_rp.log), never evidence of proof.
MODEL = not proved. OPEN. No novelty is claimed. Conventions as in one-observable/OBSERVABLE.md: weight exp(b sum s_p), s_p = (1/2) tr U_p, Haar mass 1; Z(m;w) = Tr T_w^m; |w| = w1 w2 w3; b = 4/g^2;
eta = 2^-13; b_1 = 0.3715; u = mean plaquette; ' = d/db. m_w = log(lambda_1/lambda_2) on the slice w.

## 0. Verdict

1. **The inequality.** For the lowest excited level on every large slice w:   - d log m_w / db <= C(b),  C locally integrable, independent of w.   It gives a gap at every b. Only this side is needed, not |d log m/db| <= C.
   One-observable form, wherever D_b(n) <= eta:   **96 n^4 [u_b(n) - u_b(2n)] <= C(b) D_b(n) log(1/D_b(n)).**   (F)
2. **Weakest form (PROVED).** C m may be replaced by C omega(m) exactly when int_0 dm/omega(m) = infinity. So C(b) m log(1/m) is still enough and m log(1/m)^(1+eps) is not. For physical scaling the constant
   must be C(b) = 1/b_1 - (51/121)/b + (integrable). C = 1/b_1 + o(1), or even 1/b_1 exactly, is NOT enough: the two-loop term matters.
3. **Smallness can be divided out exactly (PROVED).** With delta = 1 - lambda_2/lambda_1:   - d log delta/db = E_sq[S] - E_grad[S],   the difference of the mean total action in two probability measures (section 2.4). No small quantity is left.
4. **Zeros imply the integrated flow, with a sharp constant (PROVED, method of Penrose-Lebowitz 1974).** If Z(m;w;b) loses its zeros in a region Omega containing 0 as m -> infinity at fixed w, then m_w(b) >= 4 G_Omega(b,0), G = Green function.
   No power of n is lost, no strong-coupling expansion is used. For 1D Ising the same statement is an EQUALITY.
5. **SU(2) in 4D: not proved.** Five attempts, each with the reason it stops (section 5). The missing estimate is (E) in section 7. I do not know that it is true.
6. No exact lattice identity replaces the trace identity: the exact identities available are blind to b_1 (5.3), or hold only where the gap has already been carried to (5.4).

## 1. Intuition

b is a logarithm of length. If nothing happens except a change of units, m(b) = const a(b) and -d log m/db = 1/b_1. A gap closes at finite b only if a small change of b changes the length scale by an unbounded factor.
Units: S is a number; m is per lattice step; d log m/db is a number. Extremal example: 2D Ising, -d log m/dK = 4/m(K) -> infinity. Which hypothesis does the work: that b multiplies an operator of dimension exactly 4 (marginal).
Any relevant direction (nu < infinity) breaks it. Limit of the method: the flow only TRANSPORTS a gap. It needs a start (strong coupling) and it never repairs a bad start (5.6).
Toolbox: Feynman-Hellmann, Gronwall-Osgood, reflection positivity, link integration by parts, subharmonic functions.

## 2. Exact identities on finite tori

**2.1 Set-up.** T_w(b) = Gamma e^{bV/2} K_b e^{bV/2} on L^2(SU(2)^{3|w|}): V = spatial plaquettes, K_b = temporal plaquettes, Gamma = gauge average. It is entire in b in trace norm. For real b >= 0 it is >= 0 with a strictly positive
continuous kernel, so lambda_1 is simple and strictly dominant.

**2.2 Levels. PROVED.** For a normalised eigenvector on an analytic branch (Rellich): (log lambda_i)' = e_i := <psi_i, T' psi_i>/lambda_i = mean total action per time step in the state i. So **m_i' = e_1 - e_i.**
Crossings: near any b finitely many analytic branches carry the low levels, so m_w = min of finitely many analytic functions: locally Lipschitz, and its right derivative is the least m_i' among the branches that attain the minimum.
A differential inequality for m_w therefore means: it holds for every branch at the points where that branch is lowest. The same is true for m_{q+1} = log(lambda_1/lambda_{q+1}), the ordered level above q vacua.

**2.3 Test quantities. PROVED (from (1.1) of OBSERVABLE).** V_0 = number of sites of the box.
- p' = 12 V_0 [u(box) - u(box doubled in that direction)];  D' = 96 n^4 [u(n) - u(2n)];  D' is the sum of the 15 derivatives p' in D = 8P_0 + 4P_1 + 2P_2 + P_3.
- r_q(L) = e_{q+1}(lambda^L)/Z^{q+1}:  (log r_q)' = L [ <sum_{i in I} e_i>_I - (q+1) <e>_1 ],  I a (q+1)-subset with weight prod_{i in I} lambda_i^L, <.>_1 with weight lambda_i^L. Crossings play no role: all are traces, hence analytic in b.

**2.4 Ratio formula. PROVED.** J(x,y) = psi_1(x) T(x,y) psi_1(y)/lambda_1 is the joint law of two neighbouring slices in the vacuum of the infinite cylinder. Let f = psi_i/psi_1, normalised by int J f(x)^2 = 1, and delta_i = 1 - lambda_i/lambda_1.
  dP_sq = f(x_0)^2 dP,   dP_grad = (f(x_0) - f(x_1))^2/(2 delta_i) dP   are probability measures, and
  **-(log delta_i)' = E_sq[S] - E_grad[S],   S = total action of the cylinder (relative to the vacuum mean).**   (G)
Proof. delta_i = (1/2) int J (f(x)-f(y))^2 / int J f^2 is a generalised eigenvalue, stationary in f; the constraint int J f = 0 does not contribute because the variance is stationary under constants. So only J is differentiated:
(log delta_i)' = E_grad[Q] - E_sq[Q], Q = (log J)'. J is a marginal of exp(bS), so Q(x,y) = E[S | x,y] - E[S] (finite cylinder, then length -> infinity). QED   CHECKED: 2D Ising, w = 4, 6, 8, at K_c: 6 digits.
Also delta <= m, and -(log delta)' = -m'/(e^m - 1). So a bound C on the right side of (G) gives m(b) >= delta(b) >= delta(b_0) exp(-int C).

**2.5 Continuous time. PROVED.** H(b) = K/b + bV with K the electric and V >= 0 the magnetic part. ex(X) = mean of X in the excited state minus its vacuum mean. Then m = ex(K)/b + b ex(V) and b m' = b ex(V) - ex(K)/b, so
  **-(log m)' <= C   if and only if   ex(K)/b <= (1 + C b)/2 times m,   if and only if   b ex(V) >= -((C b - 1)/2) m.**
With C = 1/b_1 the two parts are +-(b/2b_1) m to leading order: each is larger than m by a factor ~ b and they cancel. That cancellation is the whole statement. CHECKED on 2D O(4), 2 sites.

**2.6 Local certificate. PROVED (linear algebra; H with simple ground state, discrete spectrum).** m_i' >= -C m_i for all levels if and only if there is an operator A with H' - E_0' + C(H - E_0) + [H,A] >= 0 as a form, A antisymmetric.
(If: take expectations in eigenvectors. Only if: A_ij = -H'_ij/(E_i - E_j) off the eigenspaces.) At equality in the ground state, A must remove the pair creation H' Omega. With no bound on the range of A this is a restatement;
the content would be an A that is a sum of local terms.

## 3. Weakest inequalities

**Theorem 1 (levels). PROVED.** Let omega > 0 be nondecreasing and continuous on (0,1], constant beyond 1, C >= 0 locally integrable, m_w(b_0) >= mu_0 for all large w, and for all large w and b >= b_0
   m_w' >= - C(b) omega(m_w) - eps_w(b),   int_{b_0}^B eps_w -> 0 as w -> infinity for each B   (right derivative).
If int_0 dm/omega(m) = infinity, then inf over large w of m_w(b) is > 0 for every b. With omega(m) = m:  liminf m_w(b) >= mu_0 exp(-int C).
Conversely, if int_0 dm/omega < infinity, there is a path satisfying the inequality with C = 1 that reaches 0 at finite b.
Proof. F(m) = int_m^{mu_0} ds/omega(s) (0 for m >= mu_0). Choose mu_1 with F(mu_1) = 1 + int_{b_0}^B C. While m_w >= mu_1: F(m_w)' <= C + eps_w/omega(mu_1), so F(m_w) <= int C + 1/2 < F(mu_1) once int eps_w <= omega(mu_1)/2.
By continuity mu_1 is never reached on [b_0,B]. Converse: m' = -omega(m). QED
The same for the (q+1)-th level: this survives crossings of at most q vacua.

**Which transitions sit where.** Put omega(m) = m K(1/m). Critical exponent nu: K(n) = n^{1/nu}. First order in d dimensions: n^d. Kosterlitz-Thouless: (log n)^3 (QUOTED exponents). **Border of Theorem 1: log n.** Asymptotic freedom: 1/b_1.
OBSERVABLE Theorem 5 (sum over k of 1/K_{2^k} = infinity) is the same criterion read on doubling sizes, with K_n = sup of D_b'(n) up to the border. So "K_n <= C log n at the border" suffices, not only K_n bounded.

**Theorem 2 (one observable). PROVED.** Let l = log(1/D_b(n)), phi >= 0 with I = int^inf phi(l) dl/l < infinity. Suppose for all b >= b_0, all dyadic n, wherever D_b(n) <= eta:
   D_b'(n) <= C(b) D l (1 + phi(l)),   C >= 0,   and l >= c_0 n at b_0 (strong coupling, TOOLS (S)).                                              (F)
Then D_b(n) < eta whenever n > log(1/eta) e^I c_0^{-1} exp(int_{b_0}^b C). So there is a gap at every b.
Proof. Psi(l) = int dl/(l(1+phi)) satisfies Psi' >= -C along b, and log l - I <= Psi <= log l. So l_b >= e^{-I} l_{b_0} exp(-int C) up to the first b with D = eta; this contradicts the condition on n there. QED
phi is needed: with momenta D ~ (nm)^{3/2} e^{-nm}, which costs phi ~ log l/l, integrable (MODEL). Fixed prefactors cost phi ~ 1/l (seen in the tests: factor 1.15 to 1.26).

**Physical scaling. PROVED given its hypotheses.** a(b) = b^{51/121} exp(-b/b_1) (two-loop, QUOTED). If (F) holds with **C(b) = -(log a)'(b) + eps(b) = 1/b_1 - (51/121)/b + eps(b), int^inf eps < infinity**, then the test passes for n a(b) >= R_0, one R_0 for all b;
with C2 of OBSERVABLE this gives (*). For the gap alone the exact condition is: B -> int^B [-(log m)' + (log a)'] bounded above. Three remarks.
(i) C = 1/b_1 without the two-loop term gives only m >= c b^{-0.42} a(b): the lower bound on the physical gap tends to 0. (ii) C2 is not implied by a flow in b; it says where the trajectory runs. Both together are one trajectory inequality:
int from beta_N to beta_{N+1} of -(log m)' db <= log L + eps_N, sum eps_N < infinity. (iii) If the comparison (C_D) of TOOLS holds, no sharp constant is needed: (F) on [b_0,B] for ONE large B with
int C <= (1 + D/4 - eps) B/b_1 is enough (their Lemma T). Then the flow is needed on a bounded interval of couplings only.

## 4. Relation to zeros and to second moments

**Lemma 3 (zeros in the tube limit = dominance). PROVED.** Fix w. Omega: simply connected, symmetric under conjugation, containing [0,B]. Equivalent: (a) for every compact K in Omega, Z(m;w;z) has no zero on K for all large m;
(b) for all z in Omega, T_w(z) has one simple eigenvalue lambda_1(z) of largest modulus, strictly.
Proof. (b)=>(a): Z = lambda_1^m (1 + o(1)) on K. (a)=>(b): f_m = (1/m) log Z is analytic, Re f_m <= 6|w| |Re z|, f_m(0) = 0: a normal family, converging on the real axis to log lambda_1, hence locally uniformly to an analytic g.
limsup |Tr T^m|^{1/m} = spectral radius (poles of sum_m zeta^m Tr T^m), so Re g = log spr T. det(1 - e^{-g} T) vanishes on the real axis, so on Omega: e^g is an eigenvalue of largest modulus. If another branch mu has |mu| = |e^g| at one point,
mu/e^g is constant by the maximum principle (Puiseux branches); continued to the real axis this contradicts strict dominance and simplicity there. QED

**Theorem 4 (gap >= Green function). PROVED.** SU(2), d = 4, all w_i >= 4. If (a) holds on Omega, then **m_w(b) >= 4 G_Omega(b,0)** for real b in Omega, G_Omega = Green function with pole at 0. If (a) holds on each compact part of Omega for all w >= w(K), then liminf_w m_w(b) >= 4 G_Omega(b,0).
Proof. M(z) = -log spr[T(1-P)/lambda_1], P the spectral projection of lambda_1, is superharmonic (Vesentini, QUOTED), continuous with values in (0,inf], and M = m_w on the real axis.
Pole at 0: T has the same nonzero spectrum as Gamma K_z e^{zV}. K_z is diagonal in spins, with factor 2 I_{2j+1}(z)/z = O(z^{2j}) relative to spin 0 on each link. A gauge-invariant state other than the constant carries spin >= 1/2 on a closed loop, at least 4 links.
So T/kappa = |1><g| + R, |R| <= C z^4, R 1 = O(z^5). An eigenvalue with |mu| >= 2|R| obeys |mu - <g,1>| <= C|z|, and there is one such (Rouche). So M >= 4 log(1/|z|) - C_w. On a smooth Omega_j inside Omega, M - (4-eps) G_{Omega_j} is superharmonic off 0,
tends to +inf at 0 and is >= 0 at the boundary, hence >= 0. Let eps -> 0, Omega_j -> Omega. QED
Credit: subharmonic decay rates in a zero-free region are due to Penrose and Lebowitz, Commun. Math. Phys. 39 (1974) 165 (seen in a search summary, paper not opened by me). The constant-free form with the pole is my wording; it may be there too.

**Corollaries. PROVED.**
(a) Strip |Im z| < h: m >= 4 log coth(pi b/(4h)), about 8 exp(-pi b/(2h)). (b) If a conformal a(b) maps part of Omega onto a half-disc {Re a > 0, |a| < r}, then m_w(b) >= c a(b), c independent of w: no factor n^s as in Theorem 6(i) of OBSERVABLE.
(c) **Discs give the integrated flow.** If dominance holds for |z-b| < rho and m_w >= mu on [b-rho,b], then m_w >= mu [1 - (4/pi) arctan sqrt x] on [b, b + x rho] (harmonic measure of a radius, map sqrt z). x = 1/2: factor 0.2163.
    So radius rho(b) (nonincreasing) gives m(b) >= c exp(-3.07 int db/rho): the integral of a flow with C = 3.07/rho. Pointwise -(log m)' <= 2/rho holds when lambda_2 is an analytic nonvanishing branch in the disc (Harnack), not in general.
(d) If the radius is allowed to depend on the gap already reached, rho(mu), the gap survives at every b as soon as sum_j rho(mu_0 0.2163^j) = infinity. rho = c/log(1/mu) is enough. Same border as Theorem 1.

**Second moments. PROVED.** (e) If D'' = 16 Var_n(S) - Var_2n(S) <= K_2 on [b-h,b], h = sqrt(2D/K_2), then D' <= sqrt(2 D K_2) (from D(b-h) >= 0). So a ONE-SIDED bound Var_2n(S) >= 16 Var_n(S) - K_2(n) gives a gap at every b if sum_k K_2(2^k)^{-1/2} = infinity, e.g. K_2 <= C (log n)^2.
(f) Bounded specific heat alone gives K_2 = 16 chi n^4 and D' <= C n^2, far from log n.
(g) Reflection positivity gives **Var_2n(S) >= 16 Var_2n(S_B)**, S_B = action of one block of side n inside the torus 2n (faces with half weight). Proof. Tr A^n B^n <= (Tr A^{2n} Tr B^{2n})^{1/2} with couplings b+eps, b-eps on the two halves: to order eps^2,
Var(S_1 - S_2) <= Var(S_1 + S_2), so Cov(S_1,S_2) >= 0 and Var(S) >= 2 Var(S_1). Repeat in the other directions with patterned transfer operators. QED CHECKED by enumeration (2D Ising 4x4, five couplings).
Hence D'' <= 16 [Var_n(S) - Var_2n(S_B)]. Missing: that the action of a torus fluctuates no more than the same block inside a larger torus, up to K_2. False at critical points.

**Which implies which.**
zero-free region in the tube limit <=> dominance => integrated flow (c) => gap at every b.  Pointwise flow with an Osgood modulus => gap.  One-sided variance bound => D' bound at the border => gap.  (F) with -(log a)' + integrable, plus C2 => (*).
Not reversible: a uniform gap does not give the flow or discs. Example (diagonal family): m_w = mu + |w| (b - b')^2: gap mu for all w, but -(log m)' up to sqrt(|w|/mu), and dominance is lost at distance sqrt(mu/|w|) from the real axis.
Dominance does not give the pointwise flow either (a zero of lambda_2 at distance t gives slope 1/(t log(1/t)) relative).
Zeros for cubes n, 2n (OBSERVABLE Theorems 5', 6) and zeros in the tube limit are different hypotheses; I have no implication between them.

**The mechanism does prove gaps where zeros are controlled. PROVED (Lee-Yang QUOTED).** Ising model, any dimension, any K >= 0, any slice w, field h > 0: gap >= 2h. Proof. All zeros lie on Re h = 0, so dominance holds for Re h > 0. M is superharmonic, periodic in Im h, and M >= 2 Re h - C_w for large Re h;
compare with (2-eps) Re h on 0 < Re h < X. QED  CHECKED. For the coupling b of SU(2) there is no such circle theorem: published zeros sit near 2.31 + 0.12i (6^4, QUOTED from TOOLS Revision 1).

## 5. Attempts at SU(2) in four dimensions

**5.1 Convexity in b and positivity in four directions. Fails.** They give D' <= 4 n^2 sqrt(2 eta chi) and the doubling dichotomy. Counterexample to any improvement from these inputs alone: 2D Ising satisfies all of them, and there D' = 4.84e-4 n at the border (OBSERVABLE), the size n^{d/2} of the bound up to a log.
Inside the class of SU(2) plaquette actions: CORE Theorem A. So an argument must use a quantity that is different for the uniform SU(2) coupling.

**5.2 Link integration by parts.** Exact in every eigenstate and in the measures of (G) away from the slices 0, 1: 3 sum_{p on l} s_p = b |grad_l S|^2 in the mean (Laplacian -3 on S^3). Summed over links: 12 E[S] = b E[sum_l |grad_l S|^2] + (terms at the insertion).
It trades one extensive sum with a cancellation for another one: |grad S|^2 contains S again with the same leading coefficient (equipartition). Taken alone it does not close. The nonlocal choice X = (-D^2 + lambda^2)^{-1} grad S has X(S) = 2S to leading order and its divergence
gives the one-loop coefficient times log(1/lambda) (MODEL); at lambda ~ m the correction is as large as the main term, because log(1/m) ~ b/b_1. So it stops at effective coupling of order 1.

**5.3 Coupling against box sides.** Exact for a continuous direction 4, six couplings: n_4 d/dn_4 F = sum_{i<j} b_ij dF/db_ij - sum_i b_i4 dF/db_i4 (scale H; up to the field-independent normalisation of the kinetic term). If all four directions had this identity, each pair would appear twice with + and twice with -, so sum_mu n_mu dF/dn_mu = 0: no b derivative and no b_1.
So b_1 is exactly the failure of a hypercubic regulator to have four continuous directions; the exact identity cannot contain it.
Candidate "the vacuum has the least magnetic energy", ex(V) >= 0: by 2.5 it would give C = 1/b, i.e. b m(b) nondecreasing. FALSE in general: ex(V) < 0 at every b tested, 2D O(4) with 2 sites (CHECKED), and it contradicts asymptotic freedom (MODEL).

**5.4 The exact trace identity on the trajectory.** D depends only on (bare coupling, number of sites), so D_N(LR;b) = D_{N+1}(R;b') when beta_{N+1}(R;b') = beta_N(LR;b). In the limit a change of size IS a change of coupling. True, but it lives on couplings the gap must first be brought to; it says nothing between strong coupling and there.

**5.5 Dominance at complex b. Fails.** |lambda_i(b+iy)| <= lambda_1(b), but the only lower bound I have on |lambda_1(b+iy)| loses exp(-c y^2 |w|): radius shrinking with w. Reflection positivity is lost for complex weights. Missing: cancellation of the extensive part between lambda_1(z) and lambda_2(z), which is (E) again.

**5.6 The flow is neutral. PROVED (trivial), but it kills a class of ideas.** Let r = 1/(m xi_p), xi_p the perturbative length. No bound of the form -(log m)' <= Phi(r) with Phi continuous can improve r: if scaling holds with limit r_inf then Phi(r_inf) >= 1/b_1. Every value of r is a fixed line, as in exact scaling.
So bootstrap from "the gap is not too small in perturbative units" cannot close by itself; the exact constant or (C_D) is needed.

## 6. Tests (CHECKED unless said otherwise)

| Case | Flow constant C | (F), sup of ratio | Zeros / dominance, Theorem 4 | Verdict |
|---|---|---|---|---|
| 1D Ising | 2/(sinh 2K log coth K), -> 2 | n/a | strip half-width pi/4, pole order 1: gap = G to 2e-16 | holds, sharp |
| 2D Ising, K < K_c | (K_c - K) C = 1.14 ... 1.02 for K = .30 ... .415 | 1.16 to 1.21 times C | dominated for abs(sinh 2z) < 0.85 (w=4), 0.90 (w=6,8); gap/bound >= 1.24 | C not integrable |
| 2D Ising at K_c | C_w = 9.9, 15.1, 20.2 = 2.5 w (w = 4, 6, 8); m' = -2.000 | K_n ~ n | boundary reaches the real axis as w grows | **fails, as it must** |
| 2D SU(2) / U(1) | b C -> 1 (1.005 at b = 100) | b times sup = 1.15 / 1.23 at b = 256 | strip 2.60 / 1.40, plus sectors 88 deg beyond abs(z) = 120 / 135: Green exponent 1.02, true 1 | holds, C -> 0 |
| 2D O(4), 1 and 2 sites | b C = 1.031 / 1.033 at b = 16, max 1.07 / 1.24 | not computed | 2 sites (2 sectors): dominated for abs(z) < 1.4 | holds on these boxes; says nothing on large ones |
| Massive free field in M^2 | -1/(2 M^2) in size | | | fails at M = 0 (exact) |
| Free photons | levels independent of b: C = 0 | premise D <= eta never holds (D >= 32.98) | | flow true, no start: no false gap |
| 4D U(1) | must break at or before the transition (massless phase QUOTED) | | zeros pinch near 1.01 (QUOTED in TOOLS) | consistent |
| CORE Theorem A | at b = 12: 0.64, 1.02, 1.39 for 2, 3, 4 squares; m = 2.0e-2, 2.2e-3, 2.6e-4 | | crosses an ordering transition | **C grows like w: fails, as it must** |
| Ising in a field | gap/(2h) >= 1.44 on the grid | | Lee-Yang | proved bound holds |
Theorem A was tested on its exact 2D reduction with 14 to 20 angles per site.

## 7. What is missing

**(E), OPEN, SU(2), d = 4, Wilson action.** For all b >= b_0 and all large cubic w, with f the lowest nonconstant level:   **E_sq[S] - E_grad[S] <= C(b)**, C locally bounded and independent of w (C(b) log(1/delta) is still enough).
In words: weighting the vacuum by f(x_0)^2 or by the squared time difference (f(x_0) - f(x_1))^2 gives total actions that differ by O(1), although each differs from the vacuum by a sum over a region of size (1/m)^4.
(E) is exactly the flow inequality (2.4) and gives the lattice gap at every b. With C = 1/b_1 - (51/121)/b + integrable it gives m >= c a(b). It fails for a relevant operator: at the 2D Ising point the difference is 8.9, 14.1, 19.3 for w = 4, 6, 8.
It needs the renormalised statement that the action density is marginal at the scale 1/m, i.e. at effective coupling of order 1; weak-coupling control stops just before (5.2).

Next attacks, in order:
1. (E) for a simplified vacuum: hierarchical or one-block model at effective coupling of order 1, to see which property of the last integral gives E_sq - E_grad = O(1).
2. The one-sided variance bound (e),(g): compare the block in the torus 2n with the torus n by a boundary-condition interpolation. It is real and one-sided, so it avoids complex b.
3. Item (iii) of section 3 with (C_D): the flow is needed only up to one B, with a margin 1 + D/4 in the constant. Make B explicit.

## 8. Self-review
- Theorem 4 uses Vesentini and, through Lemma 3, positivity of the kernel at real b >= 0. The Rouche step at z = 0 is for fixed w; no uniformity in w is used or needed.
- Theorem 1 needs the inequality for the lowest branch only. Theorem 2 needs (F) at all n above the border, not only at the border; for the gap alone the border suffices (OBSERVABLE Theorem 5).
- A lattice gap m >= c a(b) uniform in w is weaker than (*): the box test also counts levels. Theorem 2 gives the test, Theorem 4 only the gap.
- (G) is first-order perturbation theory in ratio form. It moves the difficulty, it does not reduce it.
- Not checked: any 4D non-abelian case. QUOTED from memory, not opened: Kosterlitz-Thouless and critical exponents, Vesentini, Lee-Yang, two-loop coefficient 51/121.
Files: check_flow.py/.log (115 s, 9 sections), check_rp.py/.log.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)
Certified: Lemma 3, Theorem 4 with (a)-(d), the field gap, (G), Theorems 1 and 2, the two-loop term, 3(iii) (quoted theorems taken as given). Corrections:
1. **4(g), last lines, and next attack 2 are withdrawn.** "Var_n(S) <= Var_2n(S_B) + K_2/16" is false: order n^3 is lost (exactly 1.5n^3 - 0.375n^2 at b = 0). The inequality Var_2n(S) >= 16 Var_2n(S_B) itself is correct; it cannot feed (e).
2. **(e), exact hypothesis:** dyadic n_k, b in [b*(n_{k-1}) - sqrt(2d_k/K_k), b*(n_k)] cut at 0, d_k = D(n_k) at b*(n_{k-1}), sum K_k^(-1/2) = infinity. A bound at each fixed b is not enough: in 2D Ising (V) holds at K_c and fails just below the border.
3. **5.6 is false as stated:** scaling forces only Phi(r_inf) >= 1/b_1, so that class of ideas is not excluded.
4. Plaquettes in two faces carry weight 1/4 in (g). 5.5 "(E) again" is withdrawn; in 5.1 use 4D Ising as the example; read m log(1/m) as m(1 + log(1/m)). In 3(iii) the coupling B is not explicit.
