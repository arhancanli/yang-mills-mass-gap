# INFORMATION: the one-torus test in the continuum, what trial laws can give, and contraction

Lane information, 22 Dec 2026 18:28 (+04). PROVED = full proof here, NOT REFEREED. QUOTED = theorem of others. CHECKED = floating point (check_information.py). MODEL = not proved. OPEN.
"Relative to the construction" = uses Theorem V of two-periods/unequal/UNEQUAL.md, hence the text of 15 Nov 2026. No novelty is claimed.
Notation of variance/VARIANCE.md 3.3: circumference n even, slice w, T >= 0, l_i = lambda_i/lambda_1, psi > 0 the vacuum, K = T^(n/2), J = K^2/Z the law of the slices 0 and n/2 on the torus, nu its marginal,
t(n;w) = sum_{i>=2} l_i^n. Target (TARGET.md 2.1): t(n;(2n)^3) = s <= 1/90 gives t(2^k n;(2^(k+1)n)^3) <= (90 s)^(2^k)/90. It assumes that Z depends only on the set of sides (isotropic action).
BC(P,Q) = int sqrt(PQ), TV = half the L^1 distance, H(q) = -2 log BC(J, q x q) (Renyi divergence of order 1/2).

## 0. Verdict

1. **The right information is of order 1/2, not Shannon's I.** min over q of H(q) = log(1 + t) EXACTLY, and log(1+t) <= H(nu) <= 3 log(1+t). No volume factor, no coupling, no cutoff in either direction (Theorem 1). The Shannon version has the factor b|w| in its converse.
2. **Continuum: it converges.** log(1+t_N(R;wR)) has a finite limit, continuous in b, as the cutoff is removed (Theorem 3, relative to the construction). Short-distance fields on a slice do no harm; no slab is needed. For Shannon's I a bound uniform in the cutoff is proved only for free fields.
   With block fields the test still forces the gap under one explicit locality hypothesis (FL) on the fluctuation integrals (Theorem 4). (FL) is not displayed in the text.
3. **Trial laws J~ on pairs collapse.** I(J~) + KL(J~||J) >= H(marginal of J~) >= log(1+t). So a trial pair law is a trial vacuum, and the inequality is Rayleigh-Ritz. The best form in free energies is the cylinder test (2.1). It beats the known two-tori test by a factor of at most 2 (Theorem 2).
4. **Contraction.** The averaged coefficient of a layer IS the gap (equal to (*)). The uniform one is harder than (*) and equals 1 for a massive free field. Sums over pairs of blocks are useless: they tend to 0 for a massless field while I stays 0.50 (section 4).
5. **Nothing here makes (*) easier.** Theorems 1, 5 and the test (K) of section 6 are EQUIVALENCES, up to constants. What is gained: the test is one bounded number with a continuum limit, and any coupling of two fields bounds it from above.

## 1. Intuition

J = K^2/Z has square root K/sqrt Z, a matrix whose largest singular value is (1+t)^(-1/2). The overlap of sqrt J with a product sqrt q x sqrt q is a quadratic form of that matrix. So "how far are two slices from independent", measured by overlap, is a statement about
the top eigenvalue only, and the ultraviolet cannot enter. Shannon's I measures the same thing with a logarithm that can see rare large values of K/(psi psi). In physical terms log(1+t) is the thermal free energy above the vacuum: pressure times volume. The test
says: at temperature 1/R the pressure is below R^(-4)/728 (MODEL reading, volume 8R^3); the free SU(2) gluon gas has 0.66 R^(-4).
Extremal examples: two degenerate vacua (t = 1), massless gas (t independent of n). Which hypothesis does the work: positivity of K, once. Units: t, H, beta are numbers. Limit: nothing in this section knows about asymptotic freedom.
Toolbox: Rayleigh-Ritz, Hellinger distance, data processing, relative entropy, couplings.

## 2. The test of order 1/2, and trial laws

**Theorem 1. PROVED.** (a) For every probability density q on slices log(1+t) <= H(q), with equality at q = psi^2.   (b) log(1+t) <= H(nu) <= 3 log(1+t), and H(nu) <= I.
(c) Let beta = TV(J, nu x nu) (the mixing coefficient of two opposite slices). Then 1 - (1+t)^(-1/2) <= beta <= (3 log(1+t))^(1/2). In particular **beta <= 1/200 at one size n x (2n)^3 gives t <= 0.01008 < 1/90, hence a gap.** The first inequality holds with any q x q in place of nu x nu.
Proof. (a) sqrt J = K/sqrt Z, so BC = <sqrt q, K sqrt q>/sqrt Z <= lambda_1^(n/2)/sqrt Z = (1+t)^(-1/2); sqrt q = psi gives equality. (b) nu(x) = T^n(x,x)/Z >= lambda_1^n psi^2/Z = psi^2/(1+t), so <sqrt nu, psi>^2 >= 1/(1+t). As K >= 0,
<sqrt nu, K sqrt nu> >= lambda_1^(n/2) <sqrt nu, psi>^2 >= lambda_1^(n/2)/(1+t). Hence H(nu) <= 3 log(1+t). H(nu) <= KL(J||nu x nu) = I by Jensen. (c) BC >= int min(P,Q) = 1 - TV, and TV^2 <= 1 - BC^2 <= 1 - (1+t)^(-3) <= 3 log(1+t). QED
Compare VARIANCE 3.3(c): I <= 2[r + 72 b|w| r^2], which diverges when the cutoff is removed at fixed r.

**Theorem 2 (what trial laws can give). PROVED.**
(a) For every symmetric law J~ with marginal nu~:  I(J~) + KL(J~||J) = H(nu~) + 2 KL(J~||M), M = sqrt(J (nu~ x nu~))/norm.  So >= H(nu~) >= log(1+t): only the marginal matters, and the best J~ for it is M.
(b) *Cylinder test.* For every operator A >= 0 (A not orthogonal to psi) put s_A(m) = Tr(A T^m). For every a >= 0:
      **log(1+t(n;w)) <= S_A(n,a) := log Z(n;w) + log s_A(a) - log s_A(a+n),**      (2.1)
 decreasing in a, with loss exactly -log sum_i p_i l_i^n, p_i proportional to A_ii l_i^a, so (1-p_1)(1-l_2^n) <= 1 - e^(-loss) <= 1 - p_1.
(c) The two-tori number p = 2F(n) - F(2n) is the case A = 1, a = n, and log(1+t) <= p <= 2 log(1+t). So no choice of A, q or J~ improves the known test by more than a factor 2.
(d) A trial slice law passes (H(q) <= 0.011) only if its fidelity f = <sqrt q, psi>^2 with the WHOLE vacuum slice exceeds 0.993.
Proof. (a) I(J~) = KL(J~||nu~ x nu~), and KL(R||P) + KL(R||Q) = 2 KL(R||M) - 2 log BC(P,Q) for every R. (b) s_A(a+n)/s_A(a) = lambda_1^n sum p_i l_i^n <= lambda_1^n; and Z = lambda_1^n (1+t). Log-convexity of s_A gives the monotonicity. (c) p = 2 log(1+t(n)) - log(1+t(2n)), 0 <= t(2n) <= t(n).
(d) <sqrt q,K sqrt q> <= lambda_1^(n/2)(f + (1-f) l_2^(n/2)) and l_2^(n/2) <= sqrt t <= 0.106. QED

**What this means for the choices in the brief.**
| Trial | Computable by | Worth |
|---|---|---|
| A = |Phi><Phi| (free ends: Phi = 1; any wall) | cylinder partition functions, lengths a and a+n | bulk and surface cancel identically in (2.1); direct bounds of KL(J~||J) leave a surface term of order R^3 |
| A = one layer with coupling b' in [0,b] on its time-like plaquettes (T' >= 0) | **free energies with changed couplings on tori: F(n) + F^(b')(a+1) - F^(b')(a+n+1) <= 0.011** | the best explicit condition in free energies only; b' = b is the two-tori test |
| product of box measures, q = product over M blocks | one-block integrals | fails by (d) as soon as M times the infidelity per block exceeds about 0.007 (MODEL: independent blocks), so for every fixed block and R large. Use it as Phi with a > 0: T^a repairs the ends |
| conditioning on block fields | Theorem 4 | needs (FL) |
CHECKED (2D Ising, n x 2n, n = 4, K = 0.35): log(1+t) = 0.2644; free ends a = 0, n, 2n: 0.679, 0.266, 0.264; two-tori 0.486.

**Counterexamples.** By (2.1) the condition fails wherever t > 1/90. The proof uses T hermitian (n, a even if T is not >= 0), not positivity of the weight, so it also covers theta = pi.
| Case | Value on n x (2n)^3 |
|---|---|
| 4D free photons, non-zero modes only | log(1+t) = 1.10, 1.01, 0.99 at n = 8, 16, 32 (CHECKED); needs 0.011 |
| critical Ising | 2D: 0.5816 at every size (CHECKED to 256). 4D: t > 1/90 at every n, otherwise TARGET 2.1 gives a gap (PROVED given the QUOTED facts in TARGET 1.3) |
| patterned action (CORE Theorem A) | t >= 0.19 in directions 1, 2 (CORE 2.3 (v), proved there on cubes). In directions 3, 4 T has rank 1 and t = 0: **on anisotropic actions one direction is not enough** |
| theta = pi | t > 1/90 at every even n (CORE Theorem 2 with TARGET 2.1 for hermitian T); no law J exists, only (2.1) makes sense |

## 3. The continuum form

**Theorem 3 (limit). PROVED relative to the construction.** Let R_0, I, beta_N(R_0;b) be as in UNEQUAL.md section 5, w in N^3, g_N(b) = log(1 + t_N(R_0;wR_0)). Then g_N converges uniformly on I to a finite continuous function Theta(R_0;w;b), and
   (1 - 1/j) Theta <= -(1/j) log rho_oo(j;w;b) <= Theta   for every j >= 2.
Hence, uniformly in the cutoff up to o(1): H_N(nu) lies in [Theta, 3 Theta] and beta_N in [1 - e^(-Theta/2), (3 Theta)^(1/2)].
Proof. rho_N(j) = Z(jR_0)/Z(R_0)^j = (1+t_N(jR_0))/(1+t_N(R_0))^j, so c_(j,N) := -(1/j) log rho_N(j) = g_N - (1/j) log(1+t_N(jR_0)), and 0 <= log(1+t_N(jR_0)) <= g_N. With j = 2: g_N <= 2 c_(2,N), bounded by Theorem V. So |g_N - c_(j,N)| <= 2 c_(2,N)/j.
For each j, c_(j,N) converges uniformly on I (Theorem V). Let N, then j go to infinity. QED
So Theta(R_0;(2,2,2);b) < log(1+1/90) on |b - beta-bar| <= eps(R_0) is again a form of (**) (EQUIVALENT up to a factor 2).
**Shannon's I.** Free fields: I = sum_k log coth(omega_k n/2) = log(1+t) + sum_k log(1+e^(-omega_k n)) <= 2 log(1+t): finite limit, PROVED. In the construction: I_N >= g_N always; an upper bound uniform in N is OPEN (it follows from (FL), end of this section).

**Block fields.** Y^m = field at level m, Y^N the bare links, Y^(m-1) made from Y^m by the local Markov kernel [p.36-38]. A_m, A'_m = slabs of half-width h_m around the slices 0 and R/2, h_N = 0, h_(m-1) = h_m + d_m.
**(FL), hypothesis, OPEN.** For each m there are Markov kernels G_m, G'_m (translates of each other) with
   E || Law(Y^m on A_m, Y^m on A'_m | Y^(m-1)) - G_m( . | Y^(m-1) on A_(m-1)) x G'_m( . | Y^(m-1) on A'_(m-1)) ||_TV <= eps_m.
In words: one fluctuation integral at coupling b_m, given the block field, forgets the block field at distance d_m, on average. Expected eps_m <= (R/a_m)^C exp(-c d_m/(r_m a_(m-1))). With d_m = C' r_m a_(m-1) log(R/a_(m-1)) the sum of the eps_m is <= R^(-p) and h_0 = O(log R) (MODEL).
Status: the text represents densities (Theorem 7.1, p.46) and transfers one fixed local polynomial source (Theorem 21.2, p.229). It has no statement for bounded functions of a whole slab, nor for two slabs. (FL) concerns massive one-step integrals only, no unit-scale dynamics.

**Theorem 4. PROVED.** Let beta_0 = TV between the joint law of the unit-lattice fields on A_0, A'_0 and the product of its marginals.
(a) Under (FL):  **log(1 + t_N(R;w)) <= -2 log(1 - beta_0 - sum eps_m).**  So beta_0 + sum eps_m <= 1/200 on R x (2R)^3 still forces the gap.
(b) Without (FL):  beta_0 <= 3 (sqrt tau + tau), tau = t_N(R - 4h_0 - c; w). No cutoff and no volume factor.
Proof. (a) Let J_m be the joint law on A_m, A'_m. By convexity TV(J_m, J_(m-1)(G_m x G'_m)) <= eps_m; TV decreases under kernels, so TV(J_N, J_0 G) <= sum eps_m, G the composition. Put q = nu_0 G_N...G_1, the same for both slabs by translation. TV(J_N, q x q) <= sum eps_m + beta_0. Theorem 1 with this q: log(1+t) <= -2 log BC <= -2 log(1 - TV).
(b) Fine slabs of half-width h: relative to the product of vacuum slab laws the density of the torus law is rho(x_+,y_-) rho(y_+,x_-)/(1+t), rho = 1 + g, and the two g have L^2 norm sqrt tau in independent psi^2-variables. So TV <= sqrt tau + tau. Own marginals cost a factor 3, block fields are functions of slightly larger slabs. QED
(a) and (b) together: up to R -> R - O(log R) the block test is EQUIVALENT to the lattice test, given (FL). For a block map that ignores part of the field (a) is false, so (FL) cannot be dropped.
*Shannon from (FL).* Densities at level m lie within exp(+-C b_m (R/a_m)^4) [positivity of the kernel], and KL <= sup|log ratio| times the L^1 distance. Chain rule: I(Y^m on A_m; Y^m on A'_m) <= I(Y^(m-1) on A_(m-1); same on A'_(m-1)) + 2 e_1 + e_2, e_1 = I(Y^m on A_m; Y^(m-1) outside | Y^(m-1) on A_(m-1)), e_2 = the information
between the two fine slabs given all of Y^(m-1); each is <= C b_m (R/a_m)^4 eps_m. So sup_N I_N < infinity if that is summable.
CHECKED, free scalar in 2D, blocks of M = 1, 3, 5, 9, 15 fine sites: I_fine = 0.000915, 0.000835, 0.000829, 0.000826, 0.000826 (converges); e_1 at slab half-width 0, 1, 2, 3 blocks: 1.5e-2, 1.4e-4, 2.5e-6, 4.6e-8, stable in M; e_2 < 1e-13; the chain-rule inequality holds in all 20 cases.

## 4. Contraction

**Theorem 5. PROVED ((b): lower bound QUOTED).** Vacuum chain X_0 -> X_s with stationary law psi^2.
(a) The best constant for chi^2-information, reference psi^2, is l_2^(2s): the gap itself. (Maximal correlation of X_0, X_s is l_2^s.)   (b) The constant for Shannon information, reference psi^2, is >= l_2^(2s); equality for Gaussian fields.
(c) On the torus t(n;w) <= kappa t(n/2;w), kappa = l_2(w)^(n/2). So one layer of thickness R/2 on the slice (2R)^3 suffices if kappa t(R/2;2R) <= 1/90, and kappa^2 <= 1/90 is necessary.
(d) The uniform (Dobrushin) coefficient sup_{x,x'} TV(P_s(x,.),P_s(x',.)) is 1 at every distance s for the free massive lattice scalar, although it has a gap: the means differ by e^(-omega s)(x - x'), which is unbounded.
Proof. (a),(c) spectral theorem: l_i^n <= kappa l_i^(n/2). (d) as said. QED
| Version | Against (*) |
|---|---|
| averaged, whole slice, one block layer at one physical size | EQUAL if the number of low levels is bounded: t(R/2;2R) has a cutoff-free limit (Theorem 3), but it is large (free gluons: log(1+t(R/2;2R)) = 37.5, CHECKED), so kappa would have to be below e^(-42). kappa alone says nothing about multiplicity |
| averaged, uniformly in the slice size | EQUAL: it is the gap |
| kappa^2 <= 1/90 at one size, nothing else | not known to suffice. Massless photons have kappa^2 = 0.043, only 4 times too large |
| uniform in the boundary field, local block, influence sum < 1 (Dobrushin-Shlosman) | HARDER: threshold 1 and local, but (d). For SU(2) a boundary field of large constant strength in one Cartan direction leaves a nearly free photon inside the block (MODEL), so uniform contraction at a fixed physical size is expected to be FALSE. A usable version must ask for contraction on typical boundary fields and rarity of the others (Dobrushin-Pechersky type) |
| two-block averages: sum over pairs of blocks of their mutual information | **FALSE as a criterion.** Massless 4D scalar, field d_1 phi: pair sum 1.57, 0.295, 0.069, 0.017 at n = 4, 8, 16, 32 (it falls like n^(-2), correlations n^(-4)), total I = 0.97, 0.58, 0.52, 0.50 (CHECKED). The information sits in collective modes |
| layers of the renormalisation group instead of time | information decreases under each block step (data processing), by at most 2 e_1 + e_2 until the block size is near R: no contraction to exploit |

## 5. Flow in the coupling (an equivalence)

**Theorem 6. PROVED.** g_n(b) = log(1 + t_b(n;(2n)^3)), isotropic Wilson action. dg_n/db = E_n(b) := <S>_(torus) - n <S per layer>_(vacuum on (2n)^3) = 48 n^4 [ <s_p> on n x (2n)^3 - <s_p> on infinity x (2n)^3 ], s_p averaged over the 6 plaquette directions.
**The lattice gap holds at every b if and only if for every B there is C(B) with E_n(b) <= C(B) log n, all b <= B, dyadic n.** EQUIVALENT to (M) and (V) of VARIANCE.md; the gain is that Cov(H,i) is replaced by a difference of two plaquette expectations.
Proof. The formula: derivative of log Z and of n log lambda_1. "If": g_n(0) = 0. Let b_g(n) = first b with g_n = 1/100. For b <= b_g(n_0), 90 t(n_0;(2n_0)^3) <= 0.905, so g_n <= n^(-2) for n = 2^j n_0, 2^j >= A log n, and b_g(n) - b_g(n_0) >= c/log n or b_g(n) > B. The chain k -> k + log_2 k + A gives a divergent sum.
"Only if": g <= n^(-p) on a slightly larger interval for n large; F_n and log lambda_1 are convex in b and (log lambda_1)'' <= C n^7 when l_2^n <= 1/90, so g'(b) <= [g(b+h) - g(b)]/h + C n^8 h with h = n^(-p/2). QED
MODEL: E_n is the trace anomaly at temperature 1/n in lattice units. In the scaling region it is the response to a dilation, which convexity in n bounds by a constant; no log is needed there.

## 6. The single missing estimate

**(K), OPEN. SU(2), Wilson action, d = 4. At one sufficiently large b (uniformly over the terminal window of Theorem 7) and one admissible n <= e^(sigma b), sigma < 4.03: beta_b(n) <= 1/200 on the torus n x (2n)^3.**
Equivalently in words: draw the slice 0 twice, independently; the two conditional laws of the opposite slice can be coupled so that the slices agree with probability >= 199/200 (sufficient; the test implies it with 99/100).
By Theorem 1, TARGET 2.1 and Corollary B of TWO_CUTOFFS.md it gives (*) and the gap of the continuum theory (admissible: n = M/(2^k a_K)). By Theorem 1 (c) it is EQUIVALENT, up to constants, to the length bound asked for in Theorem 7. It is not a weaker statement. Reasons to prefer the form:
(i) one finite lattice, one bounded number; no difference of large free energies, no bulk, no surface; (ii) every coupling gives an upper bound, while p, D, I need two-sided control; (iii) the size may exceed the expected one, e^(2.69 b), by the power 1/2; (iv) nothing is lost when the cutoff is removed.
What it needs and nobody has: a mechanism that decorrelates the collective modes with momentum near 1/n at a scale where the coupling is of order 1. Sections 2 to 5 show that no choice of trial law, block variable or contraction constant supplies it.

**Sanity test (CHECKED).** Least n with t(n;2n) <= 1/90 (4D: slice (2n)^3), and slope E_n at the border:
| Model | passes at | slope at the border | verdict |
|---|---|---|---|
| 2D SU(2) | n = 1.22 sqrt b, every b | 4.6e-3 ... 7e-5, falls like n^(-2) | holds |
| 2D U(1) | n = 2.28 sqrt b, every b | 1.9e-2 ... 2.9e-4 | holds |
| 2D Ising, K < K_c | n = 1.29/(K_c - K) | 0.041 n | holds, size diverges; the bound C log n fails, as it must |
| 2D Ising, K = K_c and 0.5 | never: log(1+t) = 0.582; 0.683 (n = 4) | | fails, as it must |
| 4D free scalar, mass M | n = 7.0/M | 6e-4 n^2 (in -M^2) | holds for M > 0; slope bound fails, as it must |
| 4D free photons | never (0.99) | 0 | fails, as it must: a bounded slope without a starting point is worth nothing |
*Explicit couplings, Ising cylinders of width 4 to 8.* Site-by-site maximal coupling loses nothing in the rate (rate/gap 1.00 at widths 4, 6, K = 0.2 to K_c). Coupling whole layers degrades with the width (0.975, 0.906, 0.832 at K = 0.2). The first is explained by monotonicity of the ferromagnet, which SU(2) does not have.

Next attacks, in order:
1. (FL) for one block step: insert a bounded function of a slab as one large label in Theorem 7.1 and use the integrated comparison of signed gases (Proposition 8 of TWO_CUTOFFS.md). It makes the unit-lattice test rigorous; it does not touch (K).
2. Non-monotone models as a trial of the coupling idea: 2D O(3) or 2D SU(2) x SU(2) at small coupling, block-by-block coupling of the renormalised field, on typical boundary fields (Dobrushin-Pechersky). If it fails there, this road to (K) is closed.
3. kappa^2 against multiplicity: is there an isotropic massless family with l_2(2R)^R < 1/90? If none, the test needs one level only.

## 7. Self-review
- Corrected on the way: the planted statement "I_fine <= I_block with zero margin" is true for M >= 3 (thick slabs are closer) and is tested at M = 1; "the patterned action fails the one-torus test" is true in two of four directions only.
- First points for a referee: Theorem 1(b) (needs K >= 0 as an operator, true for Wilson); Theorem 2(b) at a = 0 (A trace class or s_A finite); Theorem 3, that Theorem V is uniform in b for each fixed j; Theorem 4(a), that slice laws are taken on gauge-invariant functions; Theorem 6, the start of the chain and l_2 < 1 on finite slices.
- VARIANCE.md Theorem 3 is used only for comparison (its referee is not back). Theorems 1, 2, 4 are self-contained.
- (FL) is not proved for the construction; the Gaussian check is in 2D with one blocking step of size M, not the text's kernel.
- MODEL statements: pressure reading, product trial laws, the abelian boundary field, dilation remark.
Files: check_information.py, .log (54 s, 7 sections, 7 planted wrong statements, all caught; the slogdet warnings at M = 15 are harmless, values finite). No jobs running, nothing committed.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)
Referee 1: no error in the proofs of Theorems 1 to 5 or in the formula and the "if" part of Theorem 6. Total variation <= 1/200 between the joint law of two opposite slices of n x (2n)^3 and the product of its marginals forces the gap. Corrections:
1. Theorem 6 "only if" and verdict 4 "equal to (*)" assume that the box test has passed. "Spectral gap => test" is unproved.
2. (K) is equivalent to the length bound of Theorem 7 only in the form of a bound on D. For a correlation length or a spectral gap only (K) => bound is proved.
3. "Any coupling of two fields" is false as worded. Valid: two torus fields with slice 0 fixed to independent values x, x', each keeping its own conditional law. Couplings of vacuum chains do not bound beta.
4. Theorem 2 (a): "the best J~ is M" is false (M has another marginal); repaired in the report. The reduction to trial vacua stands.
5. (FL) stays a hypothesis; "Shannon from (FL)" is not certified. 6. Window uniformity in (K) is automatic for M >= C' s_K, so one coupling on the S* trajectory is enough: (K') in the report.

## Revision 2 (23 Dec 2026, coordinator, after ../prior-art/overlap/referee1/REPORT.md)
The remark that no bound uniform in the cutoff is proved for the information between two slices is wrong: SYLforge ("An information test on one Wilson torus", 13 Dec 2026, Lemma 5) gives I <= entropy of the transfer weights <= 2 log Z(L/2;w) - log Z(L;w). Their threshold for the mutual information is 0.029; the total-variation threshold improves from 1/200 to 1/70 (../prior-art/overlap/OVERLAP.md, Theorem 4).
