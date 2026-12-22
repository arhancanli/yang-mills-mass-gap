# TWO_CUTOFFS: the comparison of two lattice spacings at one physical box, (C_D), in 4D

Lane two-cutoffs, 22 Dec 2026 14:3x (+04). Status: PAPER PROOF, NOT REFEREED, RELATIVE to OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026
(cym.txt, cited [p.N]): its theorems and one-step estimates are taken as given; we did not check them. No novelty claim. The two-end recursion and the
integrated comparison of signed large-field gases (sections 4, 6) are the method of OpenAI's 2D O(4) and O(3) papers (sharp4/trajectories.tex, comparison.tex;
cont/comparison.tex); new here are the gauge versions, the scalar, the common-rule trick and the exponent. Notation of ../two-periods/ML1_PROOF.md and
../continuum-transfer/B_PROOF.md: a_0 = 1, a_{m-1} = L_m a_m, s_m = log(1/a_m), bh_m = beta-bar + b_1 s_m, b_1 = 11 C_A/(24 pi^2), C_0 = 1/b_1 (SU(2), b = 4/g^2: 2.692),
r, t, varpi, w, delta the radii, thresholds, caps of [p.38, 195]. G compact, simple, SIMPLY CONNECTED (used in Lemma 6).

## 0. Result

D_N(M;h) = 16 log Z_beta(side M/a_N) - log Z_beta(side 2M/a_N) at beta = beta_N(M;h), the bare coupling whose period-M trajectory ends at h. Scalars included.

**Theorem A.** Use a schedule S* (section 1). For every D < 2 there are C, K_1 and an odd integer B, depending on h's window but not on N, K, M, h, such that for all N >= K >= K_1,
all |h - beta-bar| <= eps(M), and all M in 4B*N with M >= C s_K and C M^4 a_K^D <= 1:   **|D_N(M;h) - D_K(M;h)| <= C M^4 a_K^D.**
With the contraction exactly as printed (Lemma 13.1 [p.161]) the same holds for every D < 1; D < 2 uses Lemma 4 below, our sharpening by inversion symmetry.

**Corollary B (what a lattice length bound must achieve).** Suppose for the Wilson action at every b >= b_* and all n:  D_b(n) <= C (1+b)^p n^p exp(-n/X(b)), with
   **limsup_{b -> infinity} log X(b) / (C_0 b)  <  3/2**      (5/4 if only the printed contraction is used).
Then (*) of REDUCTION.md holds at one R_0 = M, so every infinite-volume continuum theory of the construction has gap >= (log 2)/M, a unique vacuum, one phase.
The true value of the limsup is expected to be 1. SU(2): any X(b) <= C e^{sigma b} with sigma < 4.038 (printed contraction: 3.365). SU(N): sigma < 36 pi^2/(11 C_A) in the units of [p.36].
It is enough to bound the torus transfer operators: D_b(n) <= 30 sup S(n;w) over w in {n,2n}^3 (B_PROOF section 2, (b) and (g)).

**Answers to the four questions of the brief.**
1. *Schedule.* L^(-DK) must read a_K^D. The published conditions alone do not give any D > 0: they ask only for a one-step contraction below 1/8 [p.195], while L(j) grows. One more lower bound
   on L(j), allowed at the place where L(j) is chosen [p.194-195], repairs this: (s2) in section 1.
2. *Power of the scale or power of 1/K?* A power of the scale. The remainder of the coupling recursion is only a power of the running coupling, but it is the SAME function of the data for both depths.
   Both chains end at the same h, so only differences of data enter, and those shrink by a power of L_m per step. A power of 1/K appears only if the couplings are matched at the bare end by an asymptotic formula.
3. *Large fields.* The loss is linear in the volume (Proposition 8). A pointwise comparison would lose more; the integrated one does not. Positivity and reflection positivity of ONE of the two chains are used.
4. *One trajectory for all later periods.* Theorem A is uniform for |h - beta-bar| <= eps(M), which is the window that the periods R >= M need (B_PROOF 5.4).

**Why it is true.** At fixed coupling at the unit scale the lattice spacing enters the effective action only through irrelevant terms. The first ones are odd under inversion about a point and cancel, the next have
dimension 6: relative size a_K^2. A box of side M has M^4 unit cells, each contributes O(a_K^2). So the box may be as large as a_K^(-1/2), and a length bound may be wrong by that factor, i.e. by the power 1/2 of the true length.

## 1. The schedule S*

S and S' of ML1_PROOF.md (sections 1, 12), and at each smoothing index j, for a fixed small eta > 0 (all in the order of choices of [p.194-196]):
- (s2) Let C*_j be the constant, fixed before L, in front of the inherited contraction after the reset [p.189, 215], and C_step the constants of the classical and loop recursions [p.204]. Require C*_j, C_step(j) <= L(j)^(eta/2).
- (s3) Delays: with sigma = 1 or 2 the contraction order used, each post-L error of one step, eps_L(g), poly * bh^(-2/5), e^{-c_L varpi^2}/w', is <= L_m^(-sigma) [each tends to 0 at fixed L, p.39, 47, 166, 189]; L_m^4 <= bh_m^(1/8);
  aa_m <= 1/20 (aa_m = bh_m^(-1/10+nu) is the kinetic bound [p.215]); all stage constants <= bh_m^nu, nu <= 1/100.
- (s4) a_in >= 4. For sigma = 2 also J_0 >= 5, P >= 3, and mirror pairs of labels are merged (Lemma 4).
- (s5) beta-bar so large that varpi_0^2 exceeds the power of log beta-bar fixed in section 6 (true for large beta-bar, varpi = exp((log log)^2)).

## 2. Kernels of two depths

**Lemma 1.** Let H^N_m, r^N_{q,m} (q = 2,3,4) be the prescribed metric and arrays at level m in depth N [p.42-43, 198]. For N >= K >= m, in the exponentially weighted norms (smaller fixed rate),
 |H^N_m - H^K_m| <= C_m (1+K) (a_K/a_m)^2,   |r^N_{q,m} - r^K_{q,m}| <= bh_K^(2 nu) (1+K) (a_K/a_m)^(2-eta).
Proof. Metric. In (17.1) the noise terms r < K are the same; each r >= K is <= C_m M_{m,r}^(-2) [p.199]. In the first sum fix an alias l, u = p + 2 pi l, M' = 1/a_K * a_m. Depths K and N differ by: the numerator filters with P_{j-1} >= M', each 1 + O(|u|^2/P_{j-1}^2);
the denominators sinc(u/2M')^(-(J_K+1)), 1 + O((1+K)|u|^2/M'^2); M'^2 Delta(u/M') = |u|^2 (1 + O(|u|^2/M'^2)). Every error is even, hence quadratic. The alias weight omega(l)^2/(1+|l|^2), omega = prod (1+|l_i|)^(-J_m-1), J_m >= 4, sums |l|^2 and gives the
tail |l| > M'/2. So the regular parts, a_i and s_m differ by C_m(1+K)M'^(-2) on the complex strip; H and its inverse are bounded functions of them with the common lower bounds of [p.200]; shift the contour.
Arrays. r_3' is affine in r_3 with norm C_step L^-2, r_4' affine in r_4 with C_step L^-4 and quadratic in r_3, r_2' linear in r_2 with C_J L^-2 [p.204, 206]; at level K both depths are inside the caps. The dependence of one step on the linear kernels is
Lipschitz with a stage constant (Read-off 2). Iterate from K with (s2). QED   (Check T1: the difference of the metrics falls by 9.00 per level for L = 3.)

**Lemma 2 (one set of rules for both chains).** Let m_1 be the largest level with a_{m_1} >= bh_K^2 a_K; then a_{m_1} <= bh_K^3 a_K. For K large the depth-K density at level m_1 can be written exactly in the class (7.4) with the kernels of depth N, the same coupling
and scalar, and normalised data of norm <= 1/4.
Proof. The direct clipped term and the masks do not depend on the history. The row terms differ by atoms gamma with coefficients <= kappa e^{-cl}, kappa = bh^(-3+3nu). Treat them, and the differences of the C_3, C_4, C_2 terms, as the reset treats eps_kin A'_base [p.187-189]: common indicator
containing all mask tests, discrepancies attached to the forced gas, clover subtraction label by label. Both metrics are the identity at zero momentum and the loop array has its momentum jet removed [p.40, 206], so the subtracted clovers add up to ZERO and the coupling does not move; there is no constant.
Regular cost <= poly(r) kappa bh t^2 <= bh^(-3+4nu) << bg^(11/5); forced hits <= poly(r) kappa bh, merged into a gas of size e^{-c_L varpi^2} << w. QED

Below m_1 both chains are now run with the SAME step maps F_m, e_m (those of depth N). Write z~, x~ for the depth-K chain in this form. No Lipschitz bound of the nonlinear step in the kernels is needed: this is the point of Lemma 2.

**Lemma 3 (two readings of one density).** Run the depth-K chain at one bare coupling with its own rules and with the rules of Lemma 2. At period R the two terminal couplings differ by at most e(R) = 6 U_0(R) <= C_h e^{-c_h R}.
Proof. At equal bare coupling go to periods R' = kR, k -> infinity. Each reading converges and is within (20/17)U_0(R) of its limit (B_PROOF P1, ML1). Both describe the same function -log rho near V = 1, where no flag occurs. Take its second derivative on a transverse plane wave of the smallest
momentum p. The base gives z|p|^2(1+O(p^2)). A nonwrapping regular label kills affine pairs and constants against anything [p.44, 165], so all regular labels give O(|p|^3) per site, wrapping ones e^{-cR'}, the loop array O(|p|^3). Let p -> 0: the limits coincide. The same at every level m <= m_1. QED

## 3. The contraction, and its sharpening

**One step, difference form.** On the 1/4-ball, at one coupling, |F_m(z,x) - F_m(z,x')| <= q_m |x - x'| with q_m <= L_m^(-sigma+eta), sigma = 1.
Proof. E'(E,K) = E'(0,0) + [E'(0,K) - E'(0,0)] + [E'(E,K) - E'(0,K)]. The last bracket is (13.1) after localisation and reset: <= C*_J(1/L + eps_L) delta on the complex unit ball [p.161, 189, 215]. The middle one is <= twice the E-free part of (15.6), poly * g^3 [p.185], against delta' of order g^(11/5).
K' <= e^{-c_L varpi^2} [p.189]. Cauchy from radius 1 to 1/4 gives Lipschitz constants 4/3 times these sups; use (s2), (s3). In z the constant is 1/(4 r_m), r_m = c bh_m^(1-eps); for e_m the constants are (4aa_m/3, aa_m/r_m) [p.201, 217]. QED (Read-off 3)

**Lemma 4 (sigma = 2).** Under (s4) the small-support bound (13.13) improves to C_J L^-6 + C_L r^C(t + varpi^-2) per mirror pair of labels, and (13.1) to (C_J/L^2 + eps_L) delta.
Proof. The family is covariant under translations and signed coordinate permutations [p.38, 44], so with a label i at anchor o it contains i*, its image under inversion theta about o. In link-midpoint coordinates (theta u)_mu(y) = -u_mu(-y). Refine (13.10): T y = const + lin + quad + rem, polynomials of degree
0, 1, 2 in the midpoint coordinate at o. The column A_0 has row bounds C_J L^(-1-v) for v <= J_m - 2 fine differences [Theorem 8.1, p.48], so v = 3 is allowed for J_m >= 5 and the four parts have norms C_J L^-1, L^-2, L^-3, L^-4 (the last grows like the cube of the distance: P >= 3). Give them weights 1, 2, 3, 4.
The identities of [p.165-166] (Hessian zero on affine pairs and on constants against anything; (13.12)) kill every term of total weight <= 4. The terms of weight 5 are lin.quad; const.const.quad, const.lin.lin; const^3.lin; const^5. Under theta a part of weight 1, 2, 3 gets the sign (-1)^weight, so each weight-5 term
changes sign, and i + i* cancels it. All other terms have weight >= 6: >= 6 factors, or a rem factor. Derivatives of order up to k >= 6 are available, so the same count holds for the tested derivatives. Fluctuation and response errors are the post-L errors of (13.7), unchanged. Put i and i* on the union of
their output supports (same output anchor, cover number bounded before L; indicators aligned by [p.160]). There are L^4 anchors. For supports of cover number >= L^(1/3) the spare exponential pays L^-6 instead of L^-5 in (13.5). QED
(With the printed count, 5 powers of 1/L survive and sigma = 1.)  Below D = sigma - 2 eta.

## 4. Two ends

**Lemma 5.** Let two chains with the common rules have |x_{m_1} - x~_{m_1}| <= 1/2 and |z_0 - z~_0| = e. Then for all m <= m_1:  |x_m - x~_m| + |z_m - z~_m| <= (a_{m_1}/a_m)^D + 2e.
Proof. With X_m, d_m the differences: X_{m-1} <= q_m X_m + d_m/(4r_m), d_m <= d_{m-1} + (4aa_m/3)X_m + (aa_m/r_m)d_m, d_0 = e. Take e = 0. Put om_m = (a_{m_1}/a_m)^D, A = max X_m/om_m, B = max d_m/om_m. Iterating down from m_1, A <= 1/2 + B sum_j L_j^D 3^(-eta(j-m-1))/(4r_j) <= 1/2 + B/100 by (s3).
Iterating up from 0, sum_{j<=m} om_j/om_m <= 1/(1-3^(-D)) <= 2.4 for D >= 1/2, so B <= 2.4(A/15 + B/100). Hence A + B <= 1. With e > 0 the system is linear: add the solution with X_{m_1} = 0, d_0 = e. The bands and the existence of the chain that ends at h follow from the barrier argument of Lemma 16.2 [p.196], which uses only
(16.8) at each step. QED (Check T2, sigma = 1 and 2: largest ratio 0.54.)

So at level 0 the data of the two chains, at period M or 2M, differ by  delta_K := (bh_K^3 a_K)^D + C e(M). For the depth-K chain calibrated by its own rules z~_0 - h = O(e(M)) (Lemma 3); at period 2M and the bare coupling fixed at period M both end points are h + O(e(M)) (B_PROOF P1). For M >= C s_K, e(M) <= a_K^4.

## 5. The scalar

Z = exp(R^4 v_0(R)) Z^(R) (B_PROOF (4.1)). At one bare coupling |16 M^4 (v_0(M) - v_0(2M))| <= 16 M^4 Lambda(M) <= e^{-cM} for M >= C_h, by ML1 (c),(c'),(e), for each chain and also for the rules of Lemma 2 (their start at level m_1 is labelwise, so ML1 (d) holds up to theta_{m_1}).
The scalars of the two DEPTHS are never compared; they cancel inside each D separately. Therefore
 |D_N - D_K| <= 16 |log Z^_N(M)/Z^_K(M)| + |log Z^_N(2M)/Z^_K(2M)| + 2e^{-cM}.                                                                        (5.1)

## 6. The unit-scale integrals: loss linear in the volume

Level 0, coupling near h, v = R^4 sites, R = M or 2M. rho = e^X Xi, X = -h A_base - sum 1_G I, Xi = sum over admissible families of prod K_alpha: supports pairwise disjoint, inventories D_alpha partition the flagged sites [p.45]. rho >= 0 but the K_alpha have signs and Xi may be 0. This is why e^{o(1) M^4} is easy and M^4 delta_K is not.
Constants: D_1 = C log h (radius of the masks and of the cut rows), d = C D_1, a = eps t with eps small depending on G.

**Lemma 6 (filling a gauge field).** There are eps_0, C_G depending only on G (simply connected). Let f(x) = max of r(V_p) over plaquettes at x, a <= eps_0, period >= C a^(-1/2). Let U be the union of all boxes of radius <= period/4 (radius 0 included) on which the average of f exceeds a.
Then there is a field V^ext, chosen measurably, equal to V on every link with both ends outside U, with r(V^ext_p) <= C_G a for ALL plaquettes.
Proof. (i) *Cones.* By the triangle inequality r(holonomy of a loop) <= sum of r(V_p) over any lattice disc spanning it. Join x to z by a lattice path following the straight segment. For y put g_rho(y) = sum over p in B_{C rho}(y) of r(V_p)(1+|p-y|)^(-3). For random z, z' in a ball of radius rho containing y, the triangle y,z,z' hits a plaquette at distance s
with probability <= C(1+s)^(-2) <= C rho (1+s)^(-3), so its expected cost is <= C rho g_rho(y). If y is outside U, summing over dyadic shells gives g_rho(y) <= C a rho for every rho; in a cube of side rho at distance about rho from U^c the average of g_rho is <= C a rho, so it contains a point with this bound. Call these points good.
(ii) *Transports.* Decompose U into Whitney cubes of side rho comparable with the distance to U^c, but stop at rho_0 = (c/a)^(1/2) and use a mesh of side rho_0 further in. Assign to each vertex a good point at distance <= C rho (itself, outside U). For neighbouring vertices let T(y,y') be the transport of V along y -> z -> y', z chosen so that 90% of the z' give the same
transport up to C a rho^2; between lattice neighbours outside U take T = V. For the vertices of one cell a common z' shows that the holonomy of T around each 2-face is within C a rho^2 of 1. On the mesh rho_0 inside, choose T = 1 at undetermined edges; there the defect is O(1).
(iii) *Cells.* Extend to a connection, skeleton by skeleton: rescale a cell to unit size; given a connection on the boundary of a k-cell with curvature <= u, there is an extension with curvature <= C_G u if u <= c, and <= C_G if u = O(1). k = 2: G is connected. k = 3: the bundle over the 2-sphere is trivial because pi_1(G) = 0;
k = 4: pi_2(G) = 0. In both cases there is a gauge with |A| <= C u (small u) or |A| <= C (compactness), and A(r,omega) = chi(r)A(omega) extends it. Curvature <= C(a rho^2)/rho^2 = C a, or C/rho_0^2 = C a. Read off V^ext as parallel transports along lattice links; r(V^ext_p) is at most the integral of the curvature over p.
Finite nets make all choices measurable. QED   For G = SO(3) step k = 3 fails, as it must (monopole cubes).

Mark U as in Lemma 6, dilate by d, and keep the connected components E_C that contain a flagged site. Flagged sites have f > t > a, so they lie deep inside.

**Lemma 7.** (i) Replace the links that meet a region E_C by V^ext times independent Haar elements of the ball of radius c t. All flags of E_C disappear, none is created, any subset of regions may be replaced; the density of the sample w.r.t. Haar is <= e^{C n log h}, n = |E| sites replaced.
(ii) Write the kinetic exponent as sum of Y_p >= 0 (direct clipped term plus half the square of the row cut at D_1). With I_E the rows within C D_1 of E, |I_E| <= C d^4 n:  sum over I_E of Y_p(V) >= c varpi^2 n/d^4,  and Y_p(V') <= C varpi^2 after replacement.
(iii) X = -sum Y_p + X_rem, |X_rem| <= C v, X_rem changes by <= C n when n sites change; Z^ >= e^{-C v log h}, |Xi| <= e^v.
(iv) Let R be a multiple of 4B, B odd, B >= C d^9. For every set I of rows, E exp(theta sum_I Y_p) <= exp(C |I| B^4 log h), theta = 1 - C(D_1 + J_0)/B.
Proof. (i) C_G eps + 8c <= 1/2; links near the edge of E are unchanged because the collar is outside U. (ii) On a marked box B' the average of f exceeds a: either flagged plaquettes supply half of it and the linear branch gives energy c h t a |B'|, or Cauchy-Schwarz in the quadratic branch gives c h a^2|B'|, both >= c varpi^2|B'|. Choose disjoint boxes whose
fivefold enlargements cover the generating ones; dilation costs d^4. After replacement every plaquette read by I_E is <= t. (iii) Per site the regular terms are O(poly(r)(varpi^3 h^(-1/2) + Upsilon t^2 + delta)), cut tails h e^{-cD_1}, all <= 1; restrict all links to a ball h^(-1/2) for the lower bound [as p.197].
(iv) *Reflection positivity.* The unit-scale marginal need not be reflection positive, because the block averages overlap. Use the bare Wilson law instead [p.260-261]. A level-0 link in a region A is a function of bare links and independent tags and noises within distance sum_m (J_m+4)a_{m-1} <= 2J_0 + 12 of A [p.37]. Tile by cubes of side B (link seams, odd side;
R/B even). Let f_c be functions of the level-0 field in the cores of the tiles, at distance > 2J_0+12 from the seams. Given the bare field they are independent, so E prod f_c = omega(prod phi_c), phi_c = E[f_c | bare field in tile c], 0 <= phi_c bounded, gauge invariant, and reflection covariant because the kernel is [p.38]. The chessboard bound (23.10) [p.261]
applies to phi_c. The fully copied test exp(sum_J Y_p) has expectation (1/Z^) int exp(-sum_{not J} Y_p + X_rem) Xi <= e^{C v log h} by (iii), i.e. e^{C B^4 log h} per occupied tile. Average over the B^4 translates of the tiling (Hoelder, Y_p >= 0). QED

**Proposition 8 (integrated comparison).** Let rho = e^X Xi be the unit-scale density of ONE Wilson chain, Xi~ a second gas of the same class on the same labels, d_alpha = sup|K~_alpha - K_alpha|, s_alpha = d_r(X_alpha). Then
   (1/Z^) int e^X |Xi~ - Xi| dV <= exp( sum over alpha of d_alpha e^{2 s_alpha} ) - 1.
Proof (method of the O(3) paper, in our class). Fix V and its regions. V(I) is V with the regions outside I replaced; then the flagged set of V(I) is the union of the inventories of I. A coefficient reads its support plus a one-plaquette collar [p.44]; call X^+ the support with its collar. Join labels of a family whose X^+ meet the same active region;
the groups are macrolabels P with weight w(P) and consumed regions. P *hits* a selected family if a support of P meets one of its supports or an X^+ of P meets one of its regions. Selecting a compatible family A and removing its regions changes no other coefficient, so (exact finite identities)
 Xi(I;A_0) = sum_A (-1)^|A| prod w(P) Xi(I minus A; A)  over compatible A all of whose members hit A_0,                                                      (6.2)
 Xi~(I) - Xi(I) = sum_{A nonempty} prod (w~(P) - w(P)) Xi(I minus A; A).                                                                              (6.3)
(Check T3: 297 random cases on a ring, defect 5e-15; with the collars ignored the identities fail, as they must.) Iterate (6.2) inside (6.3) until every term ends in a COMPLETE sum Xi(V') >= 0. Each generation consumes a region, so this stops. No restricted signed sum is ever divided by.
*Gain.* For consumed regions with union E, n = |E|, integrate over V and the samples: by Lemma 7 X(V) - X(V') <= C n - c varpi^2 n/d^4 + sum_{I_E} Y_p(V'); replace the last coefficient 1 by theta (cost <= c varpi^2 n/(4d^4), since B >= C d^9), bound the sample density by e^{Cn log h}, drop the restrictions on V (all integrands are now >= 0), integrate the old links to 1,
and use (iv): (1/Z^) int e^{X(V)} Xi(V') <= exp(-c varpi^2 n/d^4 + C d^4 B^4 n log h + C n log h) <= exp(-c' varpi^2 n/d^4) by (s5).
*Sum.* Encode each term by a forest whose nodes are labels and regions, one marked label (weight d_alpha) at each root. No node repeats: a region is consumed once, and a label's nonempty inventory is gone after its use. Region nodes weigh e^{-c' varpi^2|E_C|/d^4}, and there are <= C^n connected sets of n sites at a point; label nodes satisfy sum_{alpha at x}|K_alpha|e^{4 s_alpha} <= 2w [p.45, (s4)];
a node of size u has at most C(1+r)^4 u sites. So the sum over children of a node, with an allowance e^{size} for descendants, is <= size/4, the trees below a root alpha sum to <= e^{s_alpha}, and unordered nonempty sets of roots give the right side. QED

**Proposition 9.** If the level-0 data of the two chains (common rules) differ by delta_K in the normalised norms and C_h v delta_K <= 1, then |log Z^_N(R) - log Z^_K(R)| <= C_h v delta_K, v = R^4.
Proof. The kernels are common, so |X_N - X_K| <= C_h v delta_K everywhere (A_base is bounded per site). The sum in Proposition 8 is <= C(1+r)^4 w v delta_K. Since Xi_N >= 0, int e^{X_N}Xi_N and int e^{X_K}Xi_N differ by the factor e^{+-C_h v delta_K}, and int e^{X_K}|Xi_N - Xi_K| <= (e^{C_h v delta_K} - 1) Z^_K. QED

## 7. Proof of Theorem A and Corollary B

**A.** (5.1), section 4 and Proposition 9 at R = M and 2M give |D_N - D_K| <= C_h M^4 [(bh_K^3 a_K)^(sigma-2eta) + e(M)] + 2e^{-cM}. bh_K is linear in s_K, so the first term is <= C M^4 a_K^(sigma-3eta). For M >= C s_K the others are smaller. Given D < sigma take eta = (sigma - D)/3. QED
**B.** Let sig < 3/2 bound log X/(C_0 b) for large b. Choose D < 2 and z with sig - 1 < z < D/4, z > 0, and M = M_K in 4B*N next to a_K^(-z). Then C M^4 a_K^D -> 0 and M >= C s_K. By [p.197] b_K(M;h) = b_1 s_K (1+o(1)), uniformly in h, so the side M/a_K = exp((1+z)C_0 b_K(1-o(1))) exceeds X(b_K) by a factor exp(c b_K), and D_K(M;h) -> 0 uniformly in h.
Fix one K with D_K(M;h) + C M^4 a_K^D <= 2^-14 on the window. Then D_N(M;h) <= 2^-14 for all N >= K, hence D_infinity(M;h) < 2^-13 on the window: (*) with R_0 = M. REDUCTION.md, Theorem 2. QED
A strip or a variable-width zero-free region (TOOLS.md, Revision 1) supplies such an X(b) if its half-width at large b stays above pi/(3 C_0) (angle 60 degrees; SU(2): 0.389). With the printed contraction: 72 degrees.

## 8. What is weaker, and what this does not do

- *M < C s_K.* There Theorem A is proved only with the extra error C M^4 e^{-c_h M} (Lemma 3 and the scalar see the box). Corollary B does not use this range.
- *Without section 6* the absolute bound gives only |log Z^_N/Z^_K| <= C v delta_K e^{C v}. Then M may grow only like s_K^(1/4), and X(b) may exceed e^{C_0 b} by less than b^(1/4) and known powers: no loss in the exponent. All of the gain comes from Proposition 8.
- *Without (s2)* the exponent is D = liminf log(1/q_m)/log L_m, which the published conditions allow to be 0.
- *Beyond 3/2.* The Wilson action has order a^2 errors, so D = 2 is the limit of this route for it (T1 shows the rate 2 in the metric). An improved bare action would move it; not studied.
- Nothing here bears on whether a length bound with limsup < 3/2 holds. That is the open core, now with a stated margin.
- *Checks against CORE.md.* 4D U(1): no such trajectory, and Lemma 6 fails (pi_1 is not 0). theta = pi: section 6 uses positivity and reflection positivity of one chain, so TOOLS.md's remark that (C_D) is blind to theta is not supported by this proof. Theorem A is about the uniform Wilson action only.

## 9. Read-offs and points for the referee, in order of weight

- **Read-off 1.** ML1 and P1 (refereed once), under S, S'. Used in Lemma 3 and section 5.
- **Read-off 2** (Lemma 1, arrays only). One classical or loop step is Lipschitz in the linear kernels with a stage constant. The text shows continuity through finitely many polynomial operations, inversions with a common gap and bounded lifts [p.205-206]; it states no Lipschitz bound.
- **Read-off 3** (section 3). (13.1), (15.6) and the K' bound hold on the complex unit ball with E or K set to zero separately, uniformly in the period [p.161, 185, 189, 212-217]. Displayed for the final families, prose for the split.
- **Read-off 4** (Lemma 2). The reset operations [p.187-189] with eps_kin A'_base replaced by a small quadratic perturbation vanishing at zero momentum.
- **Read-off 5** (Lemma 7 (iv)). Finite range, conditional independence and reflection covariance of the block law including shared tags [p.37-38].
- **Read-off 6** (Lemma 4). Merging i with i* at every step keeps Theorem 7.1. If this or the parity count is refused, everything stands with 5/4 instead of 3/2.
- Lemma 6 is our own; step (iii) quotes gauge fixing on S^2 and S^3 for bounded curvature (Uhlenbeck-type compactness, from memory). It is the place where a mistake would hurt most: if it failed, so would the exponent gain.
- Constants C_h, B, c_h are not explicit; K_1 is finite and not computed.

## 10. Checks run

check_two_cutoffs.py, log check_two_cutoffs.log (floating point, one program, not proofs). T1: (17.1)-(17.2) with L = 3, J = 4: |H^K - H^inf| = 3.5e-3, 3.1e-4, 3.4e-5, 3.7e-6, 4.1e-7, 4.6e-8 for K-m = 1..6. T2: 4000 systems of section 4. T3: identities (6.2), (6.3), with a planted failure. T4: exponents.
Not tested: Lemma 6, Lemma 4, the gain estimate.

## 11. Next three attacks

1. Fresh referee: Lemma 6, Lemma 7 (iv), Lemma 4, in that order.
2. Test Lemma 4 on one explicit even gauge-invariant term (a clover square with one covariant difference): the exponent of the projected coefficient at L = 3, 5, 7.
3. Feed the margin to the lanes that look for X(b): the target is now "any bound with limsup log X/(C_0 b) < 3/2", not the sharp law.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)
Referee 1: Theorem A and Corollary B hold, relative to the text and ML1/P1/B1/B2, with these repairs (proofs in the report):
1. Lemma 3: the two readings are not the same density below level m_1, because each block kernel uses its own current coupling [p.340]. The statement is true; proof by downward induction, which also gives existence of the depth-K chain in N-rules.
2. Schedule S*: take eta_j -> 0 to serve all D < 2 with one schedule. 3. Corollary B is for trajectories with schedule S* only. 4. Lemma 4: average over images. 5. Proposition 9 needs C_h v delta <= log(3/2).
6. REMAINING DEPENDENCE: read-off 2 (rate for the prescribed arrays) is not displayed in the text; any Hoelder rate suffices. Read-off 4 is prose. Values 3.365 and 4.038 confirmed.
