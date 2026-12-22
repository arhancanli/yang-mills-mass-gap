# STAGE2: sharper convexity, and the second stage of the block-2 step in any volume

Lane explicit-step, stage 2, 22 Dec 2026, 21:0x (+04). Continues ../STEP.md (with its Revision 1); same notation and units: Wilson action b S, S = sum over plaquettes of (1 - Re U_p), b = 4/g^2, SU(2) = unit sphere with Ricci curvature 2.
PROVED = full argument here, **NOT REFEREED**. CERTIFIED = proved, with a finite part done in ball arithmetic. CHECKED = floating point. ESTIMATE, OPEN as marked. No novelty is claimed.
**No mass gap, no complete step. Two of the three stages of the first step now have explicit constants. All theorems here hold for U(1) too, so they cannot contain the mechanism of the gap.**

## 0. Answers

1. **Task A (sharper Theorem 1): done for d = 4, 3, 2.** Stage 1 is convex up to cell action **h = 17/4** (before: 2.1), for all wall fields. Lambda_4(2) > 2.55 (before 0.454), Lambda_4(3) > 1.54, Lambda_4(4) > 0.48. Rooms at the later stages, cells taken alone: Lambda_3(1) > 1.90 (before 0.95), Lambda_2(1/2) > 0.71 (before 0.227).
   Stage 1 now holds from **b = 11, 12, 13** for walls of minimal action <= 1/2, 3/4, 1 (excluded probability < 0.004). At b = 13 none of 960 thermal walls was above 1 (CHECKED).
2. **Task B: the lemma as proposed is false beyond small walls, and is replaced by one that is proved.** At b = infinity the search finds walls with m(W) = 1/4 and Hess(-log Z_W)/b as low as -1.049 (-0.885 at 0.2, -1.86 at 0.5): eta_0 < 0.95 fails from about 0.22 on (CHECKED). What holds is a joint statement: the action of a 4-cell plus half of the action of its eight 3-cells is convex, G_c'' >= (Lambda/2)|Y|^2, with **Lambda = 2.06 where G_c <= 0.22** (CERTIFIED; free value 4).
3. **Task C: stage 2 in any volume.** The product over cells is replaced by a log-Sobolev inequality with constant **K = 2 + 2.06 b, independent of the volume**, on the region where all G_c <= 0.22. It stays true when any set of bad cells is frozen in any configuration, so it also speaks about large boxes. PROVED (certificate).
   Excluded probability: P(all cells of a set Y are bad) <= 0.004^|Y| for **b >= 889**, all volumes of side 2^k >= 8, in the full Wilson measure. The factors Z_W of neighbouring cells are included.
4. **Where the 889 comes from.** The region: 0.22 (searches allow about 1.1). The tail: a loss of e^85.6 per cell. The mean of G_c is about 54/b, so this design cannot work below b of about 50 (ESTIMATE).
5. **No threshold for a complete step is stated.** Open for it: the coupling lemma and the tail of stage 3, an averaged kernel, and the inequality of STEP.md, section 2.

## 1. Intuition

- *Why only the norms of the Y_i matter (Theorem A).* On one plaquette of action s the loss s|Y_i - Y_j|^2 + 2 sin(theta)|Y_i x Y_j| is at most s(|Y_i|^2+|Y_j|^2) + 2 sqrt(2s)|Y_i||Y_j|, whatever the directions. What is left is a concave problem in the 2d numbers |Y_i|^2.
- *Extremal configurations.* Action 2: one plaquette with U_p = -1, eigenvalue exactly 5 - sqrt 5 = 2.764. Action 4: two such plaquettes sharing a spoke, 4 - sqrt 10 = 0.838. Small action: spread evenly over all plaquettes, with Y_i not parallel (4.07 at h = 1).
- *Why the literal coupling lemma fails and the joint one holds.* A wall can carry its action on one plaquette, and then -log Z_W loses about 4 m(W) b. But the same links also carry S_3, which pays 4 b in flat space. Only the sum must be convex, and only on the region where the sum is small. The boundary terms of the Brascamp-Lieb route disappear, because the region is cut out by the same convex functions.
- *Why nothing is lost with the volume.* The total action of the stage is sum_c G_c. A local inequality for one closed cell adds up to a global lower bound of the Hessian, and Bakry-Emery does not see the dimension.
- *Which hypothesis does the work.* Reflections in the walls of the cells (for the tail) and small action per cell (for convexity).

## 2. Theorem A

K_d is the graph of the spokes: 2d vertices in d opposite pairs, all i, j not opposite joined. For x in R^(2d), x >= 0, let X_k be the sum of x over pair k and p_e = x_i + x_j for e = {i,j}. For 2(k-1) < h <= 2k put r = h - 2(k-1) and
   Phi_d(h) = max over x with sum x = 1 and distinct plaquettes e_1..e_k of  2 sum_pairs sqrt(x_i x_i') + 2(p_{e_1}+..+p_{e_{k-1}}) + r p_{e_k} + 2 sqrt( h (1 - sum X_k^2) ),
   **Lambda_d(h) = 2d - 1 - Phi_d(h).**

**Theorem A. PROVED.** (i) If S(U) <= h and sum Y_i = 0, then S'' >= Lambda_d(h) sum |Y_i|^2. (ii) If U is critical with S(U) <= h and Lambda_d(h) > 0, then S(U') - S(U) >= (1/2) Lambda_d(h) sum |z_i - mean z|^2 for U' = (z_i U_i); so U is the global minimum, unique up to the rotation of the centre, and {S <= h} is connected or empty.
Proof. Normalise sum|Y_i|^2 = 1, x_i = |Y_i|^2. *Flat part:* sum_e |Y_i - Y_j|^2 = 2d - |sum Y|^2 - sum_pairs |Y_i - Y_i'|^2 = 2d - 1 + 2 sum_pairs Y_i.Y_i' >= 2d - 1 - 2 sum_pairs sqrt(x_i x_i').
*Loss of one plaquette.* c = 1 - s, |v|^2 = s(2-s). With R = |Y_i||Y_j| and t = Y_i.Y_j: s|Y_i-Y_j|^2 + 2|v||Y_i x Y_j| = s p_e - 2 s t + 2 sqrt(s(2-s)) sqrt(R^2-t^2) <= s p_e + 2R sqrt(s^2 + s(2-s)) = s p_e + 2 sqrt(2s) R.
*Sum.* sum_e s_e p_e is linear in s on {0 <= s_e <= 2, sum s_e <= h}, so it is largest at a vertex: k-1 plaquettes with s = 2 and one with s = r. By Cauchy, sum_e 2 sqrt(2 s_e) R_e <= 2 sqrt(2h) (sum_e x_i x_j)^(1/2), and sum_e x_i x_j = (1 - sum X_k^2)/2. This is (i).
(ii) The form Q(z) of STEP.md, Theorem 2, has the same flat part and the loss s|z_i - z_j|^2 + 2|v||Im(conj(z_j) z_i)| with |Im|^2 = R^2 - t^2: the same bound. The rest is the proof given there. QED

*The number Phi (CERTIFIED).* The function of x is concave and homogeneous of degree 1 (geometric means, linear terms, square root of the hyperbolic form 2 sum_{k<l} X_k X_l). Hence for ANY x^0 > 0: maximum over the simplex <= max_i of the i-th partial derivative at x^0. convexity_certificate.py evaluates this at rational points in ball arithmetic, for all choices of e_1..e_k up to the symmetry of the graph (checked to be transitive on plaquettes; at most 29 cases).

| d | Lambda_d(h) > (certified) ; smallest value found by search |
|---|---|
| 4 | h=1: 3.87; 4.068. h=3/2: 3.20; 3.479. **h=2: 2.55; 2.764.** h=5/2: 2.05; 2.261. **h=3: 1.54; 1.807.** h=7/2: 1.02; 1.324. **h=4: 0.48; 0.838.** h=17/4: 0.15 |
| 3 | h=1/4: 3.09. h=1/2: 2.64; 2.691. h=3/4: 2.25. h=1: 1.90; 2.068. h=3/2: 1.22; 1.488. h=2: 0.56; 0.764. h=5/2: 0.06; 0.263 |
| 2 | h=1/4: 1.16; 1.179. h=1/2: 0.71; 0.782. h=3/4: 0.33; 0.459. h=9/10: 0.10 |

*How sharp.* The values 5 - sqrt 5 at (d,h) = (4,2) and 4 - sqrt 10 at (4,4) are attained (PROVED): one or two plaquettes at -1, all Y parallel, amplitudes 1, -1 and 2, -1, -1 on the spokes of these plaquettes and -1/L times that on the opposite spokes, where L - 1/L = 4 and 6; the eigenvalue is 7 - L. That they are the exact minima is supported by the search only. For very small h the bound of STEP.md is slightly better (sqrt(8h/3) against sqrt(3h)); use the larger of the two.

**Corollary A (stage 1 again). PROVED.** Theorem 2, Corollary 1 and Corollary 2 of STEP.md hold with Lambda_4(h): for m(W) < h <= 17/4 and every b > 0 the law of a cell on {S <= h} has log-Sobolev constant K = 2 + b Lambda_4(h) on invariant functions. The bound of Theorem 3 (with zeta kept exact in the numerator) gives, for all b at least the number shown (CERTIFIED):
| region | walls m(W) <= 1/2 | <= 3/4 | <= 1 | <= 3/2 |
|---|---|---|---|---|
| S <= 4, K = 2 + 0.48 b | **b >= 11**, excluded 6.4e-4 | **b >= 12**, 9.7e-4 | **b >= 13**, 2.2e-3 | b >= 17, 1.1e-3 |
| S <= 3, K = 2 + 1.54 b | b >= 15, 2.4e-3 | b >= 18, 8.0e-4 | b >= 20, 4.0e-3 | b >= 30, 1.9e-3 |
| S <= 2, K = 2 + 2.55 b | b >= 26, 2.6e-3 | b >= 33, 3.3e-3 | b >= 45, 2.0e-3 | b >= 107, 3.6e-3 |

CHECKED (heat bath on 4^4, 960 cells per b): P(m(W) > 1) = 0.016, 0, 0, 0 and P(m(W) > 3/4) = 0.35, 0.094, 0.023, 0.001 at b = 11, 13, 15, 17.
Cells of stages 2 and 3 taken alone (couplings left out): d = 3, S <= 2: b >= 15, 16, 20 for walls <= 1/8, 1/4, 1/2. d = 2, S <= 3/4: b >= 27, 31 for walls <= 1/16, 1/8.

## 3. The coupling of stage 2

A closed 4-cell c has 8 spokes U_i (class 4), and in each of its 8 faces i (3-cells) six links A_ij (class 3, j not i and not opposite), from the centre of the face. S_4(c) = sum over pairs of (1 - Re U_i A_ij A_ji^(-1) U_j^(-1)): the walls of STEP.md are W = A_ij A_ji^(-1), made of class-3 links only. S_3(f) involves the A of the face f and links of class 2. Put
   **G_c = S_4(c) + (1/2) sum over the 8 faces f of S_3(f).**   Every 3-cell lies in two 4-cells, so sum_c G_c = S_4 + S_3, the whole action of stages 1 and 2.
Tangent vectors: y_i on U_i, Y_ij on A_ij (rotated into the frame of the centre). Horizontal: sum_i y_i = 0, and sum_j Y_ij = 0 for each face i.

**The lemma of STEP.md, section 7, read literally.** For b to infinity, -log Z_W / b tends to m(W), and Hess m(W) is the minimum over y of the joint second derivative at the minimiser. Adversarial search (CHECKED; per cell, times 2 because each link lies in two cells): -0.344, -0.885, -1.049, -1.86, -3.67 at m(W) = 0.05, 0.2, 0.25, 0.5, 1. Reflecting such a cell in all its walls gives a field on the whole lattice with the same number. So eta_0 < 0.95 is not available for walls beyond about 0.22. The loss is about 4 m(W), not a small constant.

**Lemma B (joint convexity). PROVED (CERTIFIED).** For every field on the closed cell and all horizontal (y, Y):
   G_c <= 1/10:  G_c'' >= 1.445 |Y|^2 + |y|^2/200;   **G_c <= 0.22:  G_c'' >= 1.03 |Y|^2 + |y|^2/200;**   G_c <= 1/2:  G_c'' >= 0.095 |Y|^2 + |y|^2/200.
Summed over cells (each face twice): (S_4+S_3)'' >= Lambda |Y|^2 with Lambda = 2.89, 2.06, 0.19.
Proof. Let z = (y, Y), 56 vectors of R^3. For a plaquette with value c + v, second derivative c A(z) + v.B(z): S_3: A = |Y-Y'|^2, B = 2 Y x Y'. S_4: A = |y+Y-y'-Y'|^2, B = 2[(y-y') x (Y+Y') + y x y' + Y x Y'] (from d^2/ds^2 Re(e^(sy)e^(sY) q e^(-sY')e^(-sy')), with Re(abq) = -c a.b - v.(a x b)). Write e.B = sum K_ab e.(z_a x z_b), K a real antisymmetric matrix.
*One plaquette.* Let M, T, Gam be real symmetric matrices (T, Gam on the 4 or 2 variables of the plaquette) with M >= 0 and [[T, K+Gam],[(K+Gam)^T, 2(M-A)+T]] > 0. Then for every s in [0,2] and every direction of v: s A + sqrt(s(2-s))|B| <= s M + T. Indeed take e along B, u = e_1.z, w = e_2.z (e_1, e_2, e orthonormal), t = tan(theta/2), so s = 2t^2/(1+t^2) and sin(theta) = 2t/(1+t^2). Evaluate the block form at (u, -t w) and at (w, t u) and add: Gam cancels, and what remains is (1+t^2)(T + s(M-A))[u,w] >= 4t u.Kw = (1+t^2) sin(theta)|B|. The component along e is nonnegative because T >= 0 and T + 2(M-A) >= 0.
*Sum.* With weights w_p = 1 on S_4, 1/2 on S_3, and sum w_p s_p = G_c <= h: G_c'' >= sum_p w_p A_p - h M - sum_p w_p T_p. So one more matrix inequality, on the horizontal subspace, gives the claim. The matrices M (invariant under the 384 symmetries), T, Gam were proposed by a semidefinite program (lmi_solve.py), rounded to multiples of 2^(-24), and all inequalities (M, the sum, each of the 24 + 96 plaquettes) proved by LDL^T in ball arithmetic (coupling_certificate.py). QED
*How sharp.* Search over arbitrary plaquette values: Lambda = 3.53, 3.18, 2.42, 1.36, 0.56 at G_c = 0.1, 0.25, 0.5, 0.8, 1. So convexity should reach G_c of about 1.1, and the matrix method loses about half of the range. (The search ignores the Bianchi identities, so the true values are higher; ordinary, not adversarial, lattice fields give 3.2 or more at 0.5.)

## 4. Stage 2 in any volume

Fix all links w of class <= 2. Let X be any set of 4-cells; freeze all links of the closed cells of X in any configuration. Free links: the A of faces with no cell in X, and the U of cells outside X. Region:
   **R_h = { G_c <= h for all c not in X }**,   law mu = e^(-b sum_{c not in X} G_c) x Haar, restricted to R_h.
This is exactly the Wilson law of the free links, conditioned on: w, the set X of bad cells (G_c > h), and the configuration in them. Its marginal on the A is, for X empty, e^(-b S_3) prod_c Z_c(A) with Z_c(A) = int over {S_4 <= h - (1/2) sum S_3(f)} of e^(-b S_4): the law of the class-3 links with the stage-1 cells integrated out.

**Lemma C1 (connected). PROVED (constants CERTIFIED).** For h <= 0.22, any w, X and volume, R_h is connected or empty.
Proof. *Path.* Let x = (U, A) in R_h, and A^0 the minimiser of S_3 on each free face, m_f its action (<= 0.44). By STEP.md, Theorem 2 (d = 3), A_j = z_j A^0_j with sigma_f = sum_j |z_j - mean z|^2 <= 2(S_3(f) - m_f)/nu_3(m_f), nu_3(m) = 5 - m - sqrt(1+m^2) - sqrt(3m). This is <= 1.03 S_3(f)/2 (certified for S_3(f) <= 0.44).
Let k = mean z/|mean z|; then theta_f = sum_j |z_j - k|^2 = 2 sigma_f/(1+|mean z|) <= 1.0097 sigma_f <= 0.229. Keep U and move A_j along the normalised segment from A_j to k A^0_j. S_3(f) and S_4(c) are half the squared norms of vectors that are linear in the A's (differences of unit quaternions), and normalising vectors of length >= rho costs a factor 1/rho; here rho^2 >= 1 - 0.229/4.
Put H = S_4(c), x_f = S_3(f)/2, x = sum x_f, mu_f = m_f/S_3(f), so H + x <= h. At time s in [0,1]
   G_c <= rho^(-2) [ (sqrt H + s sqrt(sum theta_f))^2 + x - s sum x_f(1 - mu_f) ] <= rho^(-2) [ H + x + 2 sqrt(H sum tau_f x_f) + sum delta_f x_f ],
   tau_f = 4 x 1.0097 (1-mu_f)/nu_3(0.44 mu_f),  delta_f = max(0, tau_f - (1 - mu_f)).
Certified: lam^2 - lam delta - tau >= 0 for lam = 1.07 and every mu in [0,1]; the condition is linear in (tau, delta), so it holds for the mean over the faces, and then 2 sqrt(H tau x) + delta x <= lam (H + x). Hence G_c <= rho^(-2) h (1 + 1.07) <= 0.4831 on the whole path.
Then rotate k to 1 (a symmetry of the free centres). All points with A = A^0 are joined inside {G_c <= 0.4831}, because each {S_4(., A^0) <= level} is connected (Theorem A). So any two points of R_h are joined inside R_0.4831.
*No saddles.* Let V = sum_c e^(beta G_c), beta large. The path lies in a set {V <= v'} contained in R_{1/2}, where V'' >= sum beta e^(beta G_c) G_c'' > 0 on horizontal vectors (Lemma B). So every critical orbit there is a nondegenerate local minimum, each component of {V <= v'} contains exactly one, and lower sublevel sets inside a component are connected. Hence points of R_h are joined in {V <= N e^(beta h)}, which lies in R_{h + (log N)/beta}. Let beta to infinity: a decreasing intersection of compact connected sets is connected. QED

**Theorem C (stage 2). PROVED (constants CERTIFIED).** For every b > 0, every volume, every w, every X and every frozen configuration for which R_0.22 is not empty, and every function f of the free class-3 links that is invariant under the rotations at the centres of the 3-cells:
   **Ent_mu(f^2) <= (2/K) E_mu |grad_A f|^2,   K = 2 + 2.06 b.**   Hence Var f <= E|grad f|^2/K and P(|f - E f| >= r) <= 2 exp(-K r^2/(2 Lip^2)).
Proof. Work on (U, A) with the product metric |Y|^2 + tau|y|^2, tau small, on the domain Omega = {V <= v}, v close to N e^(beta h) and regular. Omega is compact, connected (Lemma C1), and R_h lies in Omega. V and the action are invariant under the connected group of rotations at the free centres of classes 4 and 3, so the semigroup with Neumann condition keeps f invariant and its gradient orthogonal to the orbits.
Orthogonality means sum_i y_i = 0 and sum_j Y_ij = tau (rotated y of the two adjacent spokes); so Y = Y^h + O(tau |y|) with Y^h horizontal in the sense of Lemma B.
*Interior.* Ricci is 2|Y|^2 + 2|y|^2 whatever tau is, and sum_c G_c'' >= 2.06|Y|^2 - O(tau)(|y|^2 + |Y||y|). So Ricci + b Hess >= (K - o(1))(|Y|^2 + tau|y|^2) as tau to 0.
*Boundary.* The second fundamental form is V''/|grad V|, and V'' >= sum_c beta e^(beta G_c) G_c''. The errors O(tau) of a cell involve y in neighbouring cells, whose weights differ at most by e^(beta h'); the terms |y|^2/200 of Lemma B absorb them once tau is small compared with e^(-beta h')/beta. So the boundary is convex in the directions that occur.
Bakry-Emery gives the inequality on Omega with K - o(1); for f = f(A) the gradient in this metric is grad_A f. Let tau to 0, then beta to infinity (Lemma B holds with a strict margin, so also slightly above 0.22). QED

*What replaces the product structure.* (a) The constant K does not depend on the volume or on the surroundings: global convexity instead of tensorisation. (b) The complete stage-2 law, given w, is a mixture, over the bad set X and the configuration in it, of laws that all satisfy Theorem C. (c) Sums over the volume: for f = sum_x f_x with gradients of bounded overlap n_0 and |grad f_x| <= 1, Var f <= n_0 N'/K with N' the number of terms (bounded susceptibility).
*Not proved:* pointwise exponential decay of covariances with an explicit rate. The usual argument weights the gradient by e^(mu distance); the weighted vector is no longer tangent to the boundary, and the convexity of the boundary cannot be used for it. OPEN.

## 5. The tail, with all neighbours included

**A bound for one cell, uniform in its surroundings, does not exist.** If w has a triple of plaquettes in a 3-cell whose product is forced to be -1, then S_3(f) >= 3(1 - cos(pi/3)) = 3/2 for every A, so R_0.22 is empty. Bad surroundings make bad cells. So the estimate is made in the full Wilson measure, w included.

**Theorem D (excluded probability). PROVED (numbers CERTIFIED).** Torus of side 2^k, k >= 3, N = 16^(k-1) cells, full Wilson measure. For every set Y of cells and b >= b_0 = 81/(2h):
   P(G_c > h for all c in Y) <= eps^|Y|,
   eps = e^(-(b-b_0)h) zeta(24 b_0/7)^7 zeta(12 b_0/5)^20 [ zeta(24Nb/(21N-3))^(21N-3) / zeta(6b)^(48N+1) ]^(1/N).
Proof. *Chessboard.* The planes x_mu = even pass through sites and contain walls of cells. Given the links inside two such planes at distance half the period, the two halves are independent and mirror images, so E[F theta F] >= 0. G_c depends on the links of the closed cell and is invariant under reflections. The chessboard estimate (Frohlich, Israel, Lieb, Simon; QUOTED) gives P(all c in Y) <= P(all N cells)^(|Y|/N).
*All cells bad.* Then S_4 + S_3 = sum_c G_c > hN, so the integral is at most e^(-(b-b_0)hN) int e^(-b_0(S_4+S_3) - b S_2). Integrate class 4, then class 3, with the tree bound of STEP.md, Theorem 3: zeta(24b_0/7)^7 per 4-cell, zeta(12b_0/5)^5 per 3-cell (4 per 4-cell), for all lower links.
Class 2 and 1 together: in a 2-cell any three of the four plaquettes are independent and Haar given the class-1 links; if the coarse plaquette around the 2-cell is itself Haar and independent of the others, all four are. On the coarse lattice there is a set of 3(N-1) independent Haar plaquettes, by induction over the scales: M_k = 45 x 16^(k-1) + M_(k-1), M_0 = 0. Averaging this choice over translations and axes, every class-2 plaquette is used with probability (21N-3)/(24N); Jensen gives the factor zeta(24Nb/(21N-3))^(21N-3).
*Below.* Z >= zeta(6b)^(48N+1): tree gauge, 64N - (16N-1) independent free links with density e^(6b Re k), each in 6 plaquettes (proof of STEP.md, Theorem 4). QED
For h = 0.22: **eps < 0.004 for all b >= 889 and all N >= 256** (eps decreases in b for b > 72.1/h, and in N because log zeta(y) - y zeta'(y)/zeta(y) <= 0); eps < 1e-6 from b = 936. With h = 1/2 the numbers would be 391 and 412, with h = 1: 196 and 206 (needs Lemma B and C1 there: OPEN).
*Given the lower links.* Outside a set of w of probability <= sqrt(eps), P(cell c bad | w) <= sqrt(eps). (Markov.)
*Where the loss sits.* For large N the bound is exp(-bh + 40.5 + 40.5 log(bh/40.5) + 85.6). The window 85.6 per cell is 5.9 (class 4: the e^5.88 of the referee's remark) + 27.5 (class 3) + 52.2 (classes 2 and 1). Without it b would be about 63/h.

## 6. What is and is not reached

| | region | constant | from b | status |
|---|---|---|---|---|
| Stage 1, cells exact product | S_4 <= 4 | 2 + 0.48 b | 13 (walls <= 1) | PROVED |
| Stage 2, any volume, bad cells frozen | G_c <= 0.22 | 2 + 2.06 b | 889 | PROVED |
| Stage 2 with the region the search allows | G_c <= 1 | about 2 + 0.5 b | about 200 | ESTIMATE; needs Lemmas B, C1 at h = 1 |
| Stage 3 (class 2 given class 1) | - | cells alone 2 + 0.71 b at S_2 <= 1/2 | - | OPEN: coupling lemma and tail |
| A step that can be repeated | - | - | - | OPEN |

*Typical size (CHECKED, 4^4):* mean G_c = 1.357, 0.904, 0.543, 0.214 at b = 40, 60, 100, 250, that is 54/b (72 plaquettes with weight, 0.75/b each). A region G_c <= h needs b well above 54/h, whatever the method: at least about 50 to 60 with h of about 1.1, and about 300 with h = 0.22 (ESTIMATE).
*What this does not change.* Log-concavity of the integrated-out links is not the inequality 2 e_1 - e_2 <= eps of STEP.md, section 2. The errors of the good cells are extensive, and the bulk constant is not controlled here.

## 7. Next attacks

1. **Raise h in Lemma B.** (a) Split into cases by the largest plaquette and treat it exactly (its loss is what the search finds; the matrix bound adds the losses of many plaquettes that cannot occur together). (b) S_3 by Theorem A and S_4 alone by the matrix method: first numbers reach G_c of about 0.6 (floating point only). h = 0.4 would give b of about 490, h = 1 about 200.
2. **The window 85.6.** A better lower bound for Z: 6b is used for each free link; in the free theory the effective number is about 3.8b (ESTIMATE). A trial measure that follows the three stages.
3. **Stage 3 in the same way.** G'_c = S_4(c) + (1/2) sum S_3(f) + (1/4) sum S_2(g) satisfies sum_c G'_c = S exactly, and Theorem D applies to it as it stands. Needed: the local inequality for one closed cell with 152 vectors, where the plaquettes of S_3 also turn the frames. Search first. The room of the 2-cells alone is 0.71 at S_2 <= 1/2.
4. Exponential decay of covariances under the restricted law (section 4).

## 8. Checks and self-review

| Check | Result |
|---|---|
| convexity_certificate.py (3 s): Theorem A for 19 values of (d, h), tails | RESULT OK. Planted and refused: Lambda_4(2) > 2.77, Lambda_4(4) > 0.84, Lambda_4(4.7) > 0, b = 9 for walls <= 1 |
| coupling_certificate.py (5 s): Lemma B, constants of C1, eps | RESULT OK. Planted and refused: 2.10 for 2.06, h = 0.55 for 1/2, cross term 5/4 too large, 1.02 for 1.03, 1.05 for 1.07, b = 600. Second method: smallest eigenvalues by numpy, all positive |
| stage2_check.py (2 min), 1: G_c'' against finite differences on a closed cell written in lattice coordinates | 4e-9 |
| 2: lattice fields scaled to G_c = 0.1, 0.22, 1/2 | smallest constants 3.79, 3.62, 3.22, above 2.89, 2.06, 0.19; planted 3.9 violated |
| 3: thermal lattices | numbers in sections 2 and 6 |
| stage2_search.py (75 s): adversarial searches | numbers in sections 2 and 3 |

Weak points, in order: (a) Theorem C uses Bakry-Emery on a domain with convex boundary with a degenerating metric; the order of limits (tau after beta) is essential and should be read by a referee. (b) Lemma C1: the Morse step uses that critical orbits are connected and nondegenerate transversally to the orbits of the free rotations. (c) The chessboard estimate is quoted; the planes through sites need closed cells that share their walls, which is allowed because everything is conditioned on the links in the planes. (d) The failure of the literal coupling lemma is numerical (two minimisers agree at m = 0.05), at b = infinity. (e) All programs have one author. (f) b = 889 is far above any value where simulation or the later flow is of interest; its use is that nothing in stage 2 is left as an estimate.

## 9. Files
convexity_certificate.py/.log, coupling_certificate.py/.log (reads lmi_solution.json), lmi_solve.py (proposes that file; needs cvxpy), stage2_check.py/.log, stage2_search.py/.log. Python with numpy, scipy, python-flint. Nothing running, nothing committed.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md). This replaces the earlier text where they differ.
Referee 1 (internal AI, three own programs): no false theorem. Part A (Theorem A, all 19 certified bounds, stage-1 table), Lemma B with its three constants, and Theorem D are correct; Lemma C1 and Theorem C are correct after the repairs below. Exact texts are in the report.
1. **Connectedness (R1).** The proof used, without proof, that the smoothed set {V <= v} is connected. Repair with the same constants: the sets C_beta = {V <= N e^(beta h)} decrease in beta to R_h, and the component containing R_h gives that R_h is connected; since all strict inequalities have a margin, the same argument for a slightly larger h_1 shows that {V <= v} itself is connected for beta large.
2. **Hypotheses (R2).** The box is a torus with even sides, each at least 4. (With an open boundary the constant is 2 + 1.03 b.) R_0.22 must have positive Haar measure.
3. **Scope.** Stage 1 alone holds from b = 13 for walls of minimal action <= 1. The rows b = 11 and 12 are for smaller walls, which most, respectively many, thermal walls exceed. **Stages 1 and 2 together hold from b = 889 on, and only outside bad cells**; nothing is said about links inside bad cells.
4. **The literal coupling lemma** of STEP.md is false at m(W) = 1/4 for b large (now PROVED for one certified wall; no finite b is given). The loss is of order sqrt(m(W)) for small walls, not 4 m(W). With the new room 1.90 it may still hold up to m(W) of about 1/2; it is not proved there and not needed.
5. **Missing for a complete step:** (a) the partition function of stage 2 as a function of the class-2 links, bad cells included; (b) the tail of stage 3; (c) decay of covariances with a rate; (d) an averaged kernel and a class of actions that the step reproduces; (e) the inequality of STEP.md, section 2, to which nothing here contributes yet. Theorem D is for the Wilson action only and does not carry over to a second step.
6. Numbers: 65.5/h in place of 63/h; search values 1.812 and 1.361 in place of 1.807 and 1.324. For U(1) the analogues have K = 2.06 b (no Ricci term) and other tail numbers.
