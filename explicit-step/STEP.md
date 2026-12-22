# STEP: one renormalisation step with explicit numbers, 4D SU(2), block factor 2

Lane explicit-step, 22 Dec 2026, 20:0x (+04). PROVED = full argument here, **NOT REFEREED**. CERTIFIED = ball or integer arithmetic (cell_certificate.py). CHECKED = floating point. ESTIMATE, MODEL = not proved. OPEN.
Units: Wilson action b S, S = sum over plaquettes of (1 - (1/2) tr U_p), b = 4/g^2. The unit sphere S^3 = SU(2) carries the angle as distance, so its Ricci curvature is 2. No novelty is claimed; tools are Bakry-Emery, the Gibbs variational principle, Jensen, spanning trees.
**The mass gap is not proved here, and neither is a full renormalisation step. One of its three stages is controlled, from b = 26 on.**

## 0. Answers

1. **Weakest one-step statement (section 2).** No control of the density is needed. In energies: after one doubling every excitation energy may be too low by a factor e^(-eta), with eta below (1/2) log 2 = 0.3466 on average: energies may come out up to 29 per cent too low (factor 2^(-1/2) in the geometric mean), and too high without limit. In partition functions: one number, 2 e_1 - e_2, bounded above.
   Two-sided bounds with an error per site do **not** suffice, however small the coupling: the errors must cancel between the two box shapes.
2. **Walls (section 5).** Not intrinsic: powers of g as caps, thresholds t = g x (slowly growing), gauge fixing, frozen halos, cluster expansion of the first stage. Intrinsic: a finite-probability defect of action O(1) per cell, a bulk constant that must cancel exactly, thin-line decimation cannot be iterated, and a flow to b of order one that no convexity argument sees.
3. **Explicit piece (sections 3, 4).** Fix all links on the walls of the 2^4 cells. The rest is an exact product over cells, in any volume. In each cell, for EVERY wall field and EVERY b > 0, the law restricted to {cell action <= 2} is strictly log-concave in all gauge-invariant directions (Bakry-Emery), log-Sobolev constant at least **2 + 0.454 b** (at {action <= 3/2}: 2 + 1.69 b). No gauge is fixed.
   For all **b >= 26** and all walls with minimal cell action <= 1/2 the excluded set has probability **< 0.004** (b >= 21 for walls <= 1/4). At b = 26 about 99.7 per cent of thermal walls are in the region (CHECKED).
   For the complete step: two-sided bounds on the partition function for every coarse field, every b and volume, constants in closed form (Theorem 4).
4. **Threshold (section 6).** For a complete step of this design, if one named coupling lemma holds: about 50 (ESTIMATE). Earlier estimates for the known architecture: exp(exp(16)) as printed, 10^80 re-tuned, 10^9 with every named loss removed. Not like for like: those are for a class that reproduces itself, ours is for the first step. From 50 down to 1/3 there remain about 190 to 290 doublings, and no finite computation of realistic size is known for the last part, b below about 15.

## 1. Intuition

- *Why convexity is cheap.* The Hessian of a plaquette term is c |sum Y|^2 + 2 v . (sum of Y x Y), where (c, v) is the plaquette itself. It contains only the plaquette angle: no gauge potential, no coupling. So the region where S is convex does not shrink with b. The published proof uses a region of size b^(-1/2 + o(1)) and pays for it.
- *Why no gauge fixing.* For a gauge-invariant function the gradient is orthogonal to the gauge orbits, so only orthogonal directions Y have to be convex. In one cell that turns the gap of the tree gauge (0.84) into 6.
- *Why there is a threshold at all.* The restricted law is log-concave for every b > 0. Only the probability of leaving the region depends on b: 21 modes need about b S = 10.5 of action per cell, plus 7.5 forced by the walls. A region of action h therefore needs b well above 18/h.
- *Which hypothesis does the work.* Block factor 2: the interior of a cell is one site with 8 links. *Extremal case.* One plaquette carries the whole action h <= 2: the smallest Hessian eigenvalue is then 7 - h - sqrt(1+h^2), and the numerical search finds nothing worse at h = 2 (2.764).
- *Limits.* U(1) has the same theorems (without the cross term), so nothing here can contain the mechanism of the gap.

## 2. What one step must guarantee

P(T;b) = 2 log Z((2T)^3 x T) - log Z((2T)^4). The target is (Tr) of ../ladder: P(T;b') <= 1/46 implies P(2T;b) <= 1/46, b = b' + 0.172.

**Proposition 1 (free-energy form). PROVED.** Let B_1 = (2n)^3 x n, B_2 = (2n)^4, v any real number, e_i = log Z_b(2B_i) - log Z_b'(B_i) - v |B_i|. Then P(2n;b) = P(n;b') + 2 e_1 - e_2.
So a step has to deliver one inequality: **2 e_1 - e_2 <= eps**, an upper bound on the half box and a lower bound on the full box, with a free bulk constant v; along the whole orbit sum eps <= 0.0217 (../ladder, Lemma 1). (Proof: 2|B_1| = |B_2|.)
*Consequence.* If each cell is only known to lie in a window of width w, the error is w |B_2|. Theorem 4 below has w = 74 per coarse cell, Theorem 3 has 5.9. Any chain of inequalities that is extensive has this defect, also bond moving of Migdal-Kadanoff type (Tomboulis tried to repair it by interpolation parameters; from memory, not opened). What is needed is that the *difference of the mean remainder per site in the two shapes* is small:
if the coarse density is e^(-S_b' - E), E = sum of translates E_x, and P_s belongs to S_b' + sE, then dP_s/ds = |B_2| [ <E_x>_(B_2) - <E_x>_(B_1) ]_s.

**Proposition 2 (energy form). PROVED, given the quoted base.** Let Delta_k(b;l) >= 0 be the excitation energies of the transfer matrix on the transverse torus l^3, t(T;b,l) = sum_{k>=1} e^(-T Delta_k), log(1+t) = X. Suppose
   (S_eta)  2 Delta_k(b;2l) >= e^(-eta) Delta_k(b';l)  for all k >= 1.   Then t(2 e^eta T; b,2l) <= t(T;b',l) for every T > 0.
Along b_0 < b_1 < ... < b_J with (S_eta_j) at step j:  log(length at b_J) <= J log 2 + sum eta_j + O(log J). If the steps drop b by the one-loop amount c_1 log 2 = 0.2575, the length bound that is enough for the continuum gap (limsup log X/b < 4.0376, TWO_CUTOFFS Corollary B) holds as soon as the mean of eta_j stays below **(1/2) log 2**.
Proof. Insert (S_eta) in the sum and iterate; T is arbitrary, so the factors multiply. The base at b_0 <= 1/3 is a box of time side T_0 and transverse side 2 e^(sum eta) T_0, so that the last box has shape (2T)^3 x T. Doubling a transverse side costs a bounded factor in X and X falls exponentially in T_0 (QUOTED: ../paper, Step 1 and Lemma 3.1), so T_0 = O(1 + sum eta) is enough, which costs O(log J). And (log 2 + eta)/(c_1 log 2) < (3/2)/c_1. QED
*Sufficient local form.* If H_s joins the two generators on one space and V_s = dH_s/ds satisfies <psi,V psi> - <0|V|0> >= -eta <psi,(H_s - E_0) psi> for psi orthogonal to the vacuum, then every Delta_k shrinks by at most e^(-eta) (derivatives of eigenvalues are eigenvalues of V on the eigenspace).
So the remainder may be **large** and of order one in the coupling; it must only not lower excited states relative to the vacuum by more than 29 per cent of their energy. This is where a cap g^(11/5) is far more than needed. It is also why the statement is hard: near b = 2 it is the gap itself.

## 3. The cell: exact structure

Sites with r odd coordinates, r = 0..4; a link has class k = the larger r of its ends; a coarse cell has 8, 24, 24, 8 links of class 4, 3, 2, 1. A plaquette with top corner r = k has two links of class k and two of class k-1.
Hence S = S_4 + S_3 + S_2 with 24 + 48 + 24 plaquettes per coarse cell (CHECKED), and **given all links of class < k, S_k is a sum over k-dimensional cells of copies of one function**: 2d "spokes" U_1..U_2d from the centre (d = k), and
   S(U) = sum over e = {i,j}, j not opposite to i, of (1 - Re q_e),   q_e = U_i W_e U_j^(-1),   E = 2d(d-1) plaquettes, W_e = product of two wall links, n = 2d-1 free group elements after the rotation U_i -> h U_i of the centre.
m(W) = min over U of S. mu_W = the law with density e^(-bS) relative to Haar measure.

**Hessian. PROVED.** Along U_i(s) = e^(s Y_i) U_i (geodesics), with q_e = c_e + v_e, |v_e| = sin(theta_e):   S'' = sum_e [ c_e |Y_i - Y_j|^2 + 2 v_e . (Y_i x Y_j) ].
Proof. d^2/ds^2 Re(e^(sY_i) q e^(-sY_j)) = -c(|Y_i|^2+|Y_j|^2) - 2 Re(Y_j Y_i q), and Re(Y_j Y_i q) = -c Y_i.Y_j + v.(Y_i x Y_j). QED

**Theorem 1 (convexity). PROVED.** Let lambda_d(h) = 2d - 1 - h - sqrt(1+h^2) - sqrt(8h/3). If S(U) <= h and sum Y_i = 0, then S'' >= lambda_d(h) sum |Y_i|^2.
Proof. Normalise sum |Y_i|^2 = 1, delta_e = Y_i - Y_j. Split Y = A + B into the part odd and even under exchange of opposite spokes, |A|^2 = alpha, |B|^2 = beta. The graph has Laplacian 2d-2 on A and 2d on B (sum B = 0), so sum |delta_e|^2 = 2d-2+2 beta.
(i) |delta_e| <= |A_i - A_j| + |B_i - B_j| <= sqrt(alpha) + sqrt(beta), because each value occurs twice. Since sum (1-c_e) <= h, sum (1-c_e)|delta_e|^2 <= h (1 + 2 sqrt(alpha beta)). And 2 beta - 2h sqrt(alpha beta) >= 1 - sqrt(1+h^2) as alpha + beta = 1.
(ii) sin^2(theta) <= 2(1-c), so sum 2|v_e||Y_i x Y_j| <= sqrt(2h) (4 sum_{i<j} |Y_i x Y_j|^2)^(1/2), and sum_{i<j} |Y_i x Y_j|^2 = (1/2)(1 - tr G^2) <= 1/3 with G = sum Y_i Y_i^T, a 3x3 matrix of trace 1. QED
Values (CERTIFIED): lambda_4(3/2) > 1.69, lambda_4(2) > 0.454, lambda_3(1) > 0.95, lambda_2(1/2) > 0.22.

**Theorem 2 (one valley). PROVED.** Let nu_d(h) = 2d - 1 - h - sqrt(1+h^2) - sqrt(3h). If U is critical and S(U) <= h with nu_d(h) > 0, then for all U' = (z_i U_i):  S(U') - S(U) >= (1/2) nu_d(h) sum |z_i - mean z|^2.
So U is the global minimum, unique up to the rotation of the centre, and {S <= h} is connected or empty. For d = 4 this holds up to h = 2.1, for all walls W.
Proof. Criticality says sum_j q_ij = a_i is real, a_i = sum_j c_ij. For quaternions z put Q(z) = sum a_i |z_i|^2 - 2 sum_e Re(z_i q_e conj(z_j)). For |z_i| = 1, S(U') - S(U) = Q(z)/2 exactly. Constants z_i = k lie in the kernel of Q, so Q(z) = Q(z - mean z).
Next Q(z) = sum_e [ c_e |z_i - z_j|^2 + 2 v_e . Im(conj(z_j) z_i) ], and the proof of Theorem 1 applies with |Im(conj(z_j) z_i)|^2 = |z_i|^2|z_j|^2 - (z_i.z_j)^2 and G of size 4, which gives 3/8 in place of 1/3.
Every component of {S <= h} contains a critical point (its minimum; at level h a non-critical minimum could be lowered inside the component), and all these are one orbit of a connected group. QED

**Corollary 1 (log-Sobolev). PROVED.** Let m(W) < h, lambda_d(h) > 0 and nu_d(h) > 0. For every b > 0 the law mu_W conditioned on {S <= h} satisfies Ent(f^2) <= (2/K) E|grad f|^2, hence Var f <= E|grad f|^2 / K, **K = 2 + b lambda_d(h)**, for all f invariant under the rotation of the centre.
Proof. {S = h} contains no critical point (Theorem 2), so the boundary is smooth, with second fundamental form S''/|grad S| >= 0 on horizontal tangent vectors. The Neumann semigroup commutes with the rotation, so gradients stay horizontal (sum Y_i = 0). There Ric + b S'' >= K, and the Bakry-Emery argument with convex boundary applies. QED

## 4. Partition functions and tails

zeta(x) = int e^(-x(1 - Re q)) dq = 2 e^(-x) I_1(x)/x = sqrt(2/pi) x^(-3/2) g(x), g(x) = (2/sqrt(pi)) int_0^(2x) e^(-t) sqrt(t) sqrt(1 - t/2x) dt, increasing to 1.

**Theorem 3. PROVED.** For every W, b > 0 and 0 <= b_0 <= b, with Z_W(b) = int e^(-bS):
   **e^(-b m(W)) zeta((2d-2) b)^n  <=  Z_W(b)  <=  e^(-(b-b_0) m(W)) zeta(E b_0/n)^n.**
If b h >= 3n/2, h > m >= m(W), D = 3n/2:   mu_W(S >= h) <= eps := e^(D - b(h-m)) ( (2d-1) b h/(d D) )^D g((2d-2)b)^(-n).
Proof. *Upper.* All plaquettes are equivalent under the symmetry of the graph, so each lies in a uniform spanning tree with probability n/E, and S = mean over trees of (E/n) sum_{e in tree} (1 - Re q_e). Jensen; on a tree the n variables q_e are independent and Haar, for any W. Use S >= m for the part b - b_0.
*Lower.* Gibbs: log Z >= -b E S - entropy. Take one spoke at the minimiser and the others k_i U_i, k_i independent with density prop. to e^(kappa Re k), E k = a. A plaquette costs at most (1 - c_e) + (number of moving spokes)(1-a); the total is m + (2d-2) n (1-a). The entropy is n(-kappa(1-a) - log zeta(kappa)). At kappa = (2d-2) b the terms with a cancel.
*Tail.* e^(-bS) <= e^(-(b-b_0)h) e^(-b_0 S) on {S >= h}; b_0 = D/h; zeta by g; (2d-2)n/E = (2d-1)/d. QED
The bound decreases in b once D/b < h - m. **CERTIFIED:**
| d (cells) | h | walls with m(W) <= | all b >= | excluded probability < | K |
|---|---|---|---|---|---|
| 4 | 2 | 1/4 | **21** | 0.004 | 2 + 0.454 b |
| 4 | 2 | 1/2 | **26** | 0.004 (value 0.0030) | 2 + 0.454 b |
| 4 | 2 | 3/4 | 32; 40 | 0.010; 5e-6 | 2 + 0.454 b |
| 4 | 3/2 | 1/4 | 30 | 0.003 | 2 + 1.69 b |
| 3 | 1 | 1/8 | 32 | 0.004 | 2 + 0.95 b |
| 2 | 1/2 | 1/16 | 48 | 0.001 | 2 + 0.22 b |
For the whole law, without restriction (f invariant): Var f <= E|grad f|^2/K + eps (max f - min f)^2, and P(|f - f_0| >= r) <= 2 exp(-K r^2/(2 Lip^2)) + eps, f_0 the restricted mean. A log-Sobolev constant proportional to b for the whole law is **not proved** (S has saddles; by Theorem 2 their action is above 2.1).

**Corollary 2 (first stage, any volume). PROVED.** Integrating the 8 spokes of all 4-cells gives exactly the wall density e^(-b S_walls) prod over cells Z_W(b). The new action has range one cell, for all wall fields, large ones included: -log Z_W = b m(W) + (21/2) log b + O(1) up to a window of width 5.88 + b m(W) if b m(W) <= 10.5, and (21/2)(1 + log(b m(W)/6)) beyond (b large; 5.88 = (21/2) log(7/4)). No expansion, no polymers, no frozen links. For walls with m(W) <= 1/2 and b >= 26, replacing Z_W by the log-concave part changes log Z_W by at most 0.0041 per cell.

**Theorem 4 (complete step, decimation). PROVED.** Coarse link V = product of its two halves. For every coarse field V, every b and every torus with even sides, N coarse cells:
   -b S_min(V) + 45 N log zeta(6b)  <=  log Z(V)  <=  N [ 7 log zeta(24b/7) + 20 log zeta(12b/5) + 18 log zeta(4b/3) ].
Proof. *Upper.* Integrate class 4, then 3, then 2: at each stage the bound of Theorem 3 with b_0 = b does not depend on the walls (4 three-cells with 5 and 6 two-cells with 3 free elements per coarse cell). *Lower.* Move the minimiser to a tree gauge with 45 N free links and take independent k_l there, kappa = 6b; each free link lies in 6 plaquettes. QED
Width 74 per coarse cell for large b at S_min = 0. This is a stability bound with all constants; by Proposition 1 it is not enough for box numbers.

**Three stages against one shot.** In the free theory (flat background) the gap of stage k, with the higher stages integrated out, is at least 2(k-1): 6, 4, 2. PROVED: integrating adds a Schur complement, which is >= 0, to the wall's own action, whose gap is that of Theorem 1 at h = 0. CHECKED by Fourier transform: 6.000, 4.000, 2.000.
Done in one shot, the gap of the whole fibre given V is 0.7085 for invariant functions and 0.1176 in the hierarchical tree gauge (CHECKED, momenta in multiples of pi/3).

## 5. The walls

| Loss | In the known architecture | Intrinsic? | Here |
|---|---|---|---|
| Caps g^(11/5), new terms g^3 | first number to give way, 10^9 at best | No. Section 2: energies may be 29% too low per step | numerical caps |
| Region t = g x (growing factor) | forces r t < 1, 10^5.5 and more | No. The convex region is fixed, action <= 2 per cell | h does not depend on b |
| Gauge fixing | rate and charts | No. Invariant functions see only horizontal directions; 0.12 -> 0.71 -> stages 6, 4, 2 | none in Theorems 1-3 |
| Frozen halos, r^4 L^4 log b per defect | 10^80 | No at stage 1: a bad cell costs one cell. Stages 2, 3: OPEN | exact independence of cells |
| Cluster expansion | needs 1/2 on tree sums | No at stage 1. Later: some decay estimate is needed, convexity supplies it where it holds | - |
| Interpolation in b | not used | Useful: d log Z/db = -E S; but the sign and the bulk constant still have to match in two shapes | - |
| Volume factors | cancelled by local expansions | **Yes** for every inequality that is extensive (Prop. 1) | not solved |
| Defects | - | **Yes.** Cells of action >= 2: 7.2%, 0.1%, none of 1920 at b = 12, 16, 21 (CHECKED, 4^4 lattice). With the numerically best h = 4.9, about b = 8 to 12 (ESTIMATE) | 26 |
| Convexity itself | - | **Yes.** Past h = 4.9 the Hessian has negative horizontal directions (CHECKED), and the Ricci term 2 rescues all configurations only for b < 1/6 | - |
| Large block factor | L >= e^16 | gap falls like L^-2, so L = 2 is best for convexity; contraction wants L large | L = 2 |
| Decimation | averaging with J >= 4 | **Yes for decimation:** after j steps the coarse link is a thin line of 2^j links whose fluctuation grows like 2^j/b, so it can be used about log_2 b times. An averaged block field is needed, and it couples neighbouring cells | one step only |

*Brascamp-Lieb.* It is available inside the region (K > 0), and pointwise it gives more than Corollary 1: Hess(-log Z_W) is bounded below by the mean Schur complement of b S'', up to boundary terms. That is the tool for the lemma in section 7.

## 6. Threshold, remaining range, cost (ESTIMATE unless marked)

- *Stage 1:* 26 (PROVED). *Stages 2 and 3 alone,* i.e. with the coupling through -log Z_W left out: 32 and 48 (PROVED for the isolated cells). *Complete first step* if that coupling costs less than half of the gaps 4 and 2: about 50. The best any design of this kind can do is about 8 to 12, set by the defect probability.
- *One shot* with gap 0.7085 and sup bounds on angles: 14.5 sin(theta) <= 0.71, theta <= 0.049, so b about 10/theta^2 = 4 x 10^3; in the tree gauge 1.5 x 10^5. The stages are what brings this to 50.
- *Iteration.* After one step the action is no longer Wilson's. A repeatable step needs an averaged block field and a class of actions with numerical caps. Not constructed. It can only raise the number 50.
- *Range left, 50 to 1/3:* 193 doublings at the one-loop drop 0.2575, 289 rungs at 0.172. The length at b = 50 is about e^(2.69 x 50) = 10^58 sites, so nothing there can be done on one box; it must be a flow.
- *Cost of computing steps.* The one-cell function Z_W depends on 24 group elements modulo 8 rotations, 48 real variables. A table with 10 points each has 10^48 entries: impossible. A polynomial of degree 4 in 72 variables has about 1.3 x 10^6 coefficients: possible, with a verified remainder, while the cell action is small. That covers b above roughly 15 to 20, by the numbers in section 5.
- *Below b of about 15* the small-field polynomial loses meaning, and above b of about 1/3 the strong-coupling expansion is not proved. The direct test at b = 2.5 would need a box of about 32^3 x 16 (MODEL), 6 x 10^6 variables; simulation is easy, no method for a rigorous integral is known to us. **So an explicit step shortens the range from double exponential to a few hundred doublings; it does not reduce the rest to a finite computation that anyone can run.**

## 7. What is missing, next attacks

1. **(Coupling lemma, OPEN)** On walls whose cells have action <= h: Hess(-log Z_W) >= -eta_0 b on directions of class 3 horizontal at the centres of 3-cells, with eta_0 < lambda_3(1) = 0.95. At flat walls in the free theory eta_0 = 0. Route: Brascamp-Lieb on {S <= h} jointly in (U, W), boundary terms by Theorem 3. This would give stage 2 in any volume.
2. Sharper Theorem 1. The numerical worst case is 2.76 at h = 2 (bound 0.454), 1.81 at h = 3, 0.84 at h = 4, -0.11 at h = 5. A proof up to h = 4 would bring stage 1 to b of about 13 for walls with m(W) <= 1.
3. An averaged block kernel with range one cell, and Theorem 1 for the kernel plus the action.
4. (S_eta) in a solvable case: 2D SU(2), where the exact blocking keeps heat-kernel form, and 2D O(4).

## 8. Checks and self-review

| Check | Result |
|---|---|
| cell_certificate.py: geometry, spectra for d = 2, 3, 4, tree weights 7/24, all constants and tails | RESULT OK; planted: graph gap 13/2, convexity at h = 9/4, b = 14 in place of 21, all refused |
| cell_check.py, 1: Hessian formula against finite differences | 1e-8 |
| 2: adversarial search over plaquettes and directions, h = 0.5 to 6 | bounds hold; planted 6 - h - sqrt(8h/3)/3 at h = 1 (4.456) beaten by 4.068 |
| 3: exact flat-wall Z by a Gaussian auxiliary field, b = 0.5 to 100 | inside the window, e.g. b = 30: -56.12 <= -54.27 <= -50.26; planted 36b/7 for 24b/7 violated at all b |
| 4: heat bath in one cell | mean S = m + 10.5/b to 0.005; no visit to S >= 2 in 80000 at b = 21 (bound 1.6e-5 flat walls, 9.9e-4 at m = 0.197); at b = 10 frequency 0.0075 |
| typical_mc.py: 4^4 lattice, 1920 cells per b | P(m(W) > 1/2) = 0.87, 0.40, 0.039, 0.0031, 0.0005 at b = 12, 16, 21, 26, 30; P(m(W) > 1/4) = 0.95 at b = 21, so the row "21" covers few thermal walls and **26 is the honest number** |
| full_step_check.py: Theorem 4 on one coarse cell, V = 1 and V random, b <= 0.3 | upper bound holds (-18.72 <= -18.06 at b = 0.2); planted 8b/3 in the last stage violated |

Weak points, in order: (a) Corollary 1 uses the log-Sobolev theorem on a manifold with convex boundary, only for functions invariant under a group; the reduction is two lines and should be read by a referee. (b) Theorem 1 is far from sharp. (c) "Region of block fields" here means the wall links (56 of 64 per cell), not a coarse lattice field; only Theorem 4 speaks about the latter, and it gives no convexity. (d) The estimate 50 rests on the coupling lemma. (e) Both checking programs have one author.
What changes for the 2D O(4) model: the cell of a block-2 decimation has one centre spin and edge spins; Theorems 1-3 with d = 2 are the 2D gauge version (4 spokes), gap 2 in place of 6.

## 9. Files
cell_certificate.py/.log (1 s), cell_check.py/.log (3 min), typical_mc.py/.log (3.5 min), stages.py/.log (5 s), full_step_check.py/.log (30 s). Python with numpy, scipy, python-flint. Nothing running, nothing committed.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md). This replaces the earlier text where they differ.
Referee 1 (internal AI, own program): no error in Proposition 1, the cell structure, the Hessian, Theorems 1 to 4, Corollaries 1 and 2, all seven table rows, the stage gaps 6, 4, 2. Corrections (exact texts in the report):
1. **"About 50" does not follow as printed (0.4, 6, 7.1, 8(d)).** Theorem 1 leaves a room of 0.95 b at stage 2 and 0.227 b at stage 3, not half of the gaps 4 and 2. The estimate 50 is only for log-concavity of all three stages outside rare cells, and needs TWO coupling lemmas (losses below 0.95 b and 0.227 b) and a tail estimate for coupled cells, all OPEN. If the coupling costs half of the free gaps, the tail bound alone asks for b >= 54 and 110. Even then the inequality of section 2 is not obtained.
2. **Scope of stage 1.** Controlled from b = 26 on in cells whose walls have m(W) <= 1/2 (about 99.7 per cent of cells, CHECKED). In a large box some cells are always outside; for them only the two-sided bounds of Theorem 3 hold.
3. **The range is not shortened yet.** A step that can be iterated, with threshold near 50, would leave a few hundred doublings; no such step exists here, and thin-line decimation cannot be iterated.
4. **The numbers 10^9, 10^80, exp(exp(16)) are not comparable with 26 or 50.** They belong to a complete step that reproduces its class (../weak-end/CONSTANTS.md); ours concern one part of one step.
5. **Proposition 2** needs (S_eta) for every even l (l_0 grows with J), the limsup of the mean of eta below (1/2) log 2, and the quoted base P(1012;b) <= 3.4e-5 for b <= 1/3 (../ladder Lemma 1). It holds for schedule S*. Full statement and proof: report, R2. (Tr) is meant in the form of ../ladder, Revision 1.
6. Section 1, extremal case: 7 - h - sqrt(1+h^2) is the lowest value found at h = 2 only; for h <= 1 the worst case found is the action spread evenly over the 24 plaquettes (4.07 at h = 1). Section 5: the Ricci term rescues all configurations for b < 1/6 (PROVED) and not beyond about 0.204 (CHECKED).
7. "Intrinsic": only the volume-factor item has a proof, and only for arguments that use a window per cell.
