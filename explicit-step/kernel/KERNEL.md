# KERNEL: a renormalisation step for 4D SU(2) whose block field can be used again

Lane explicit-step/kernel, 22 Dec 2026. Continues ../STEP.md and ../stage2/STAGE2.md (each with its Revision 1); same units: action b S, S = sum over plaquettes of (1 - Re U_p), b = 4/g^2, SU(2) = unit sphere S^3 with the angle as distance (Ricci curvature 2).
PROVED = full argument here, **NOT REFEREED**. CERTIFIED = finite part in ball arithmetic (certificate.py). CHECKED = floating point. ESTIMATE, OPEN as marked. No novelty is claimed.
**No mass gap, and no step that has been shown to reproduce its class of actions. What is new here: a block field that can be used repeatedly, an exact product structure of its fluctuations, and explicit convexity and decay for one of its four sub-steps.**

## 0. Answers

1. **Best candidate: nested midpoints.** One direction at a time, replace the two parallel transports between neighbouring block sites by the midpoint of the geodesic between them. Four such sub-steps make a factor 2. In the linearised theory this is the average over the 2^4 block. Given the block field, the fluctuations are a **product of independent group elements, one per block link, with an exact product measure and no gauge fixing** (Theorem 1).
2. **It can be repeated, in the linearised theory (PROVED):** the gap of the fluctuation form in the four sub-steps is at least **4, 2, 4, 8 (times b) after any number of steps**; numerically it rises to 6, 3, 6, 12 at the fixed point. The variance of the block plaquette stays below 1/(2b) per colour (PROVED; 0.156/b after three steps, CHECKED), while for thin-line decimation it grows by 2.2 per step.
3. **Building block (PROVED, constants CERTIFIED), first sub-step, any volume:** if the fine plaquettes containing a link have total action h < 0.38, the fluctuation measure is convex there with constant 4(1 - sqrt h - h) b + 4. On an explicit product region the measure given the block field has log-Sobolev constant 4 + 2.33 b (r = 0.03) and **covariances decay at the explicit rate 0.27 per block spacing**; the minimiser is unique and local. Probability of an irregular link below 0.01 from b = 9100 (r = 0.03) or 2290 (r = 0.06), Wilson action only.
4. **Complete factor-2 step in one shot:** convex near flat fields with half of the linear constant 8/9 (PROVED, size of the region not evaluated). At thermal fields on 4^4 the Hessian is positive from b = 12 on (CHECKED).
5. **Not obtained:** (a) a tail bound for the second and later steps, (b) the partition function of the fluctuation as a function of the block field, (c) convexity for the actions that occur after the first sub-step. These are three separate missing pieces (section 7). A log-Sobolev inequality for the conditional law gives none of them.
6. **Smallest coupling at which a class could close (ESTIMATE): 20 to 30 at the very best,** if all seven items of section 8 were proved; several hundred with convex regions of the present kind. **It then stops at b of about 12 to 25,** and nothing in it distinguishes a theory with a gap from U(1).

## 1. Intuition

- *Why an average is needed.* A thin line of 2^j links has fluctuations of order 2^j/b. An average over parallel lines is a flux through a thick tube; its variance is the same at every scale, because b is dimensionless in four dimensions.
- *Why midpoints.* The average of 16 group elements has to be projected back, and the fibre {U : average = V} is curved. For **two** elements P, P' the projected average is the geodesic midpoint V, and P = V u, P' = V u^(-1) with one free u. The plaquette between the two lines is u^2: the fluctuation variable is itself a plaquette, so the action holds it near 1. This is a mass term in every volume.
- *Which hypothesis does the work.* Block factor 2: the two lines bound a common plaquette. It gives the mass term 2|xi|^2 (u = e^xi), against losses s + sqrt(2s) from each of the 8 other plaquettes of action s on the link.
- *Extremal case.* The bound of Lemma 1 is attained; with plaquette axes chosen freely the search comes within 1 per cent of the loss used in Theorem 2 at angle 0.1 (3.167 against 3.160) and 2 per cent at 0.2. *Units.* s and D are per plaquette and link, b has no dimension.
- *Limits.* U(1) has the same theorems with K = b D. Block factor 2 only.

## 2. Candidates

Free theory, Wilson start, gaps in the fine-link metric (compare.py, linear.py; CHECKED). "Growth" = ratio of the block-plaquette variance from step 2 to step 3; above 1 the block field cannot be used repeatedly.

| Block field | covariance | range | block reflection positivity | fibre given V | growth | flat gap |
|---|---|---|---|---|---|---|
| thin-line decimation | yes | 1 block link | yes (planes through sites and between blocks) | exact product, three stages 6, 4, 2 (STEP.md) | **2.20** | 0.709 in one shot |
| projected average, 16 paths, hard | needs paths inside the block | 2 blocks | between blocks, only if the set of paths is symmetric under reflections up to a gauge transformation; fixed corner paths are not | curved constraint surface, no global coordinates; its curvature enters with weight b | 0.90 | 1.42 |
| same average, kernel exp(kappa Re tr) | same | same | same | flat product of all fine links, but the normaliser log N(kappa abs(Q)) couples 16 paths, enters with opposite sign, and local gauge orbits remain | 0.90, plus noise | 0.25, 0.50, 0.88, 1.19, 1.30 at kappa/b = 1, 2, 4, 8, 16 |
| smearing alpha, then decimation | yes | 1 more | **no** (uses links on both sides of the plane) | curved | 1.27 at 0.3; 0.94 at 0.6; 0.90 at 0.75 | 1.88 (0.6), 2.00 (0.75) |
| gradient flow time t, then decimation | yes | infinite, Gaussian tail | **no**; flow inside time slices keeps it in one direction only | non-local constraint | 1.02 at 0.1; 0.86 at 0.2 | 1.54 (0.1), 2.00 (0.2) |
| Balaban type: average of logarithms | small fields only | 2 blocks | as for the projected average | curved; published bounds without numbers | as average | 1.42 |
| **nested midpoints** | **yes, exact** | 2 blocks | **yes, between blocks, at every step** | **exact product, no gauge left** | 0.90 | stages 2, 1, 2, 4; one shot 0.764 |

The construction text (pp. 29-31, read) uses a weighted average of nearby transports when they agree, samples one of them otherwise, and then a normalised kernel around that value. Balaban's averaging paper (Commun. Math. Phys. 98, 1985) and the fixed-point action papers (hep-lat/9506030, 9506031) were seen in search results and abstracts only.
*Why the exponential kernel is simple for two paths only:* |P + P'|^2/4 = (1 + Re U_p)/2, so the normaliser is a function of one plaquette. With independent noise after the midpoint no normaliser is needed at all.

**Fixed point (CHECKED).** The covariance of the block field after infinitely many steps is C_mm(P) = sum over l in Z^4 of prod_r sinc^2(q_r/2) sinc^2(q_m/2)/|q|^2, q = P + 2 pi l; the action is its inverse on transverse fields.
| after each step | action / Wilson form | decay rate per spacing | gaps of the four sub-steps |
|---|---|---|---|
| nothing (hard midpoint) | between 1.01 and 12.4 | 1.25 | 6, 3, 6, 12 |
| independent noise 1/(kappa b), kappa/b = 16 | 0.81 to 1.50 | not computed | 3.2, 2.4, 4.8, 9.6 |
| kappa/b = 8 | 0.42 to 1.00 | 2.83 | 1.7, 2.0, 4.0, 8.0 |
| kappa/b = 4 | 0.21 to 0.98 | 2.10 | 0.9, 1.5, 3.0, 5.7 |
Noise makes the action short-ranged and close to Wilson's, and costs gap. A small amount (kappa/b of about 8 to 16) looks like the best compromise.

## 3. The midpoint step

Direction e, torus with even side in direction e. Pairs {x, x+e}, x_e even; block sites y are the pairs, based at x. Block links: V_e(y) = U_e(x) U_e(x+e). For m not e: P = U_m(x), P' = U_e(x) U_m(x+e) U_e(x+m)^(-1), **V_m(y) = (P + P')/|P + P'|**, u_m(y) = V_m(y)^(-1) P. (P' = -P has measure zero.)

**Theorem 1 (exact fibre). PROVED.** (i) P' = V u^(-1), Re u > 0, and Re u^2 = Re of the plaquette (e,m) at x. (ii) Under Haar measure of U, the V and the u are all independent, V is Haar and u has the law nu(du) = 8 (Re u)^2 du on the hemisphere Re u > 0. (iii) V is a gauge field on the block lattice, u_m(y) turns by the gauge rotation at the end point of its link. For gauge-invariant integrands the links U_e(x), x_e even, may be set to 1. So the block density is exactly
   **rho'(V) = integral prod nu(du_l) e^(-b S(V,u)),   integral rho' dV = Z**, with
   S = sum over y of { sum_m [ (1 - Re u_m(y)^2) + (1 - Re V_e(y) V_m(y+e) u_m(y+e) V_e(y+m)^(-1) u_m(y) V_m(y)^(-1)) ] + sum_{m<n} sum_{+-} (1 - Re (V u^{+-1})_mn(y)) }.
Proof. (P + P')^(-1) P is proportional to 1 + g with g = P'^(-1) P, and (1+g)/|1+g| = g^(1/2) = u; likewise V^(-1) P' = g^(-1/2). P and g are independent and Haar, so V = P g^(-1/2) is Haar for every fixed g. g = u^2 with angle 2t: (2/pi) sin^2(2t) 2 dt = 8 cos^2 t (2/pi) sin^2 t dt. A gauge rotation at x+e sets U_e(x) to 1; insert the links. QED
Names: *pin* (first term), *odd* (second), *copies* + and - (third). A link u_l lies in 1 pin, 2 odd plaquettes, 8 copies.

**Proposition 2 (what the exact step preserves). PROVED, given link reflection positivity of the Wilson action (quoted).**
(a) Z is preserved, so P(T;b) of STEP.md is carried without error: the box number of the block theory on B is that of the fine theory on 2B.
(b) If the fine measure is reflection positive for planes between sites in a direction (for direction e: between the pairs), for gauge-invariant functions, so is the block measure. By induction this holds in all four directions after any number of steps.
(c) For the reconstructed time evolution, a gauge-invariant block function F has <theta F, tau^n F>' = <theta F~, tau^(2n) F~>, F~(U) = F(V(U)): the block theory sees only energies that are exactly twice energies of the fine theory. **So the exact step has eta = 0; every loss in (S_eta) comes from replacing rho' by a simpler action.**
Proof. (b) A block link inside a half space is a function of fine links in the same half space. A reflection between the pairs exchanges the two members of a pair: P and P' change roles, which leaves the midpoint in place and changes the base point, that is, V by the gauge transformation h(y) = U_e(x); also V_e turns correctly: h(y)^(-1) V_e(y) h(y+e) = U_e(x+e) U_e(x+2e). Links crossing the plane are integrated over. For directions other than e the pairs lie inside the slices. (c) is (b) with translations. QED

## 4. Convexity of the first sub-step

**Lemma 1 (sharp loop bound). PROVED.** Let q = product of group elements, n of them moved along geodesics with velocities X_1..X_n (turned into the frame of the base point), q = cos(theta) + v. Then (1 - Re q)'' = cos(theta) |sum X_a|^2 + 2 v . sum_{a<b} X_a x X_b >= -omega_n(theta) sum |X_a|^2, omega_n(theta) = sin(theta) cot((pi-theta)/n), and this is attained.
With s = 1 - cos(theta):  **omega_2 = s,  omega_4 = s + sqrt(2s) = 1 - cos(theta) + 2 sin(theta/2) <= theta + theta^2/2**, increasing in theta.
Proof. The formula is Re(XYq) = -cos(theta) X.Y - v.(X x Y). In the plane orthogonal to v write the X_a as complex numbers z_a: the form is z* M z with M_ab = e^(+-i theta) for b > a (a > b), M_aa = cos(theta). The vectors z_a = w^a with w^n = e^(-2 i theta) (up to conjugation) are eigenvectors, eigenvalues sin(theta) cot((theta - pi m)/n), m = 0..n-1; the smallest is m = 1. Along v the form is the same M on real vectors. For n = 4 put x = (pi-theta)/4: sin(4x) cot x = 4 cos^2 x cos 2x = 1 + cos 4x + 2 cos 2x. QED

**Theorem 2. PROVED.** Metric sum |Y_l|^2, u_l(s) = e^(s Y_l) u_l. At every (V,u):   **S'' >= sum_l D_l |Y_l|^2,   D_l = 4(1 - s_pin) - sum over the 2 odd plaquettes of s - sum over the 8 copies of (s + sqrt(2s)).**
Together with the measure: Ricci + Hess(-log rho'(u|V)) >= K_l = 4 + b D_l. In particular D_l >= 4(1 - sqrt h - h) > 0 if the 11 fine plaquettes on l have total action h <= 0.38 (CERTIFIED: 2.34 at h = 0.1, 2.91 at 0.05).
For the weighted forms W_a = sum w_mn (1 - Re U_p) of section 6: D_l = w_em [4(1 - s_pin) - odd] - sum over copies of w_mn (s + sqrt(2s)).
Proof. u and u^(-1) both move on geodesics with speed |Y|. Pin: f = 1 - cos 2t has Hessian 4 cos 2t radially and 2 sin 2t cot t = 4 cos^2 t tangentially. Odd: Lemma 1, n = 2. Copies: n = 4. Measure: -2 log cos t has Hessian 2/cos^2 t radially and 2 tangentially, Ricci gives 2. Cauchy: the sum over 8 copies of sqrt(2s) is at most 4 sqrt h. QED

*Regions that are convex.* t_l = angle(u_l) is a convex function on the hemisphere. Let tau_p be the angles of the block plaquettes, x_p = tau_p + sum of the t of its links. Then on Omega_V = { Phi_l <= 4 - lambda for all l }, Phi_l = 2 sum over 4 block plaquettes (x_p + x_p^2/2) + sum over 2 odd x^2/2 + 8 t_l^2, one has D_l >= lambda, and Omega_V is geodesically convex (sums and increasing convex functions of convex functions).

**Regular links.** Fix r. Given V and u call l regular if t <= r for l and for all links sharing a plaquette with it, the copies' block plaquettes at l have angle <= tau(r), the odd ones <= 4r; cos tau = cos 2r - 2 r^2 omega_4(6r). For regular links D_l >= Lambda(r) = 4 - 8(X + X^2/2) - 36 r^2 - 8 r^2, X = tau + 4r.
**Theorem 3 (fluctuation measure given the block field, any volume). PROVED, constants CERTIFIED.** Condition on V, on the set of links with t > r, and on all u at links that are not regular, whatever they are. The law of the regular u is supported on a product of balls {t <= r}, and for every b > 0:
(i) Ent(f^2) <= (2/K) E|grad f|^2, K = 4 + b Lambda; hence Var f <= E|grad f|^2/K and Gaussian concentration.
(ii) **Decay:** if 26 (cosh m - 1) <= Lambda/2, then |Cov(f,g)| <= e^(-m d) ||grad f||_2 ||grad g||_2 / (4 + b Lambda/2), d = l1 distance between the supports in block units, ||.||_2 = L^2 norm under the law.
| r | tau | Lambda | rate m | b with P(link irregular) < 0.01, Wilson action |
|---|---|---|---|---|
| 0.03 | 0.066 | 2.33 | 0.27 | 9100 |
| 0.04 | 0.090 | 1.67 | 0.22 | 5150 |
| 0.05 | 0.116 | 0.96 | - | 3300 |
| 0.06 | 0.143 | 0.18 | - | 2290 |

Proof. The event fixes exactly t <= r for the regular links, so the law is the product region with density of Theorem 1. On it x_p <= X for copies and x <= 6r for odd plaquettes. Add to the potential eps sum 1/(r^2 - t^2): radial, convex, infinite at the boundary, so the diffusion never reaches it, all integrations by parts hold, and K does not fall. (i) is Bakry-Emery; let eps go to 0.
(ii) Let f_t = P_t f and d_l = e^(m rho(l)), rho = distance to the support of g. In a product of manifolds (1/2) L|grad_l f|^2 - grad_l f . grad_l Lf = |Hess part|^2 + Ric + (Hess Phi grad f)_l . grad_l f. The off-diagonal block of S'' between two links is at most 1 in norm per common plaquette, and a link has 8 x 3 + 2 = 26 such partners, all at distance <= 1. So the form weighted with d_l is at least 4 + b(Lambda - 26(cosh m - 1)) =: K_m, and ||d grad P_t g|| <= e^(-K_m t) ||d grad g||. Integrate Cov(f,g) = int_0^infinity E grad f . grad P_t g dt. The weights are allowed because the region is a product: the added potential is diagonal in the links. QED
*(In STAGE2.md the region was not a product and this argument was not available.)*

**Theorem 4 (minimiser). PROVED, constants CERTIFIED.** Let all block plaquettes satisfy the caps and let sigma bound sin(angle) of the block plaquettes (e,m). For r = 0.03, m = 0.27, C = 37: if C sigma < r there is exactly one critical point u* of S(V,.) in {t <= r}, it is the minimum there, and |angle u*_l| <= (2/Lambda_m) (sum over l' of e^(-2m|l-l'|) sin^2 tau_e(l'))^(1/2) <= C sigma. Its response to a change of the block link V_j is at most (19/Lambda_m) e^(-m d(l,j)). (Lambda_m = Lambda - 26(cosh m - 1) >= 1.38; C = 17 at r = 0.01.)
Proof. S is strictly convex on a convex compact set. At u = 1 the copies + and - pull in opposite directions and cancel, the pin has zero slope, each odd plaquette pulls with sin(tau_e). With u*(s) = exp(s xi) and h(s) = sum d_l^2 grad_l S . xi_l: h' >= Lambda_m |d xi|^2 and h(1) <= 0 link by link (product region), so |d xi| <= |d grad S(1)|/Lambda_m. The sum of e^(-2m rho) over links is at most 3 coth^4 m. Response: u* solves grad S = 0, the inverse Hessian decays in the same weights, and the mixed derivative with respect to one V_j has norm at most 8 x 2 + 2 sqrt 2 < 19. QED (The free value of C is 1/4; 37 is what weights lose.)
**Corollary (locality of the block action, second derivatives). PROVED.** For the partition function Z_reg(V) of the regular links on the fixed region: for block links j, j' that share no plaquette and no fluctuation link (d = distance between their sets of fluctuation links), |d_j d_j' log Z_reg| <= 361 b^2 e^(-m d)/(4 + b Lambda/2). This controls distant pairs only; see section 7.

**Tail, first step only. PROVED, numbers CERTIFIED.** Side 2^k >= 4, N sites, Wilson measure, Y a set of fine plaquettes of one orientation: P(angle >= 2r on all of Y) <= eps^|Y|, s_0 = 1 - cos 2r, b_0 = 3/(4 s_0), eps^N = e^(-(b-b_0) s_0 N) zeta(2 b_0 N/(N-1))^((N-1)/2) zeta(2bN/(N-1))^(5(N-1)/2) / zeta(6b)^(3N+1). A link is irregular only if one of 25 fine plaquettes near it exceeds 2r.
Proof. Chessboard estimate with planes through sites in the two directions of the plaquette and planes between sites in the other two: one plaquette per cell (QUOTED). Numerator: Holder over the trees of STAGE2.md, Theorem D, averaged over positions and axes, each plaquette with weight (N-1)/(2N). Denominator as there. eps decreases in b for b s_0 > 4.6 and in N. The caps on V follow from Lemma 1 along u^s, -1 <= s <= 1, and the triangle inequality. QED

## 5. The complete factor-2 step in one shot

Four sub-steps in directions 1, 2, 3, 4 give 24 + 12 + 6 + 3 = 45 variables per block, again an exact product. **Theorem 5. PROVED, r_0 not evaluated.** There is r_0 > 0 such that, in every volume, if all block plaquettes and all 45 angles per block are at most r_0, then S'' >= (4/9) |Y|^2, so the law on the product of balls has log-Sobolev constant 4 + (4/9) b.
Proof. By Lemma 1's formula S'' = sum_p |F_p|^2 + O(r)|Y|^2, F_p = sum of the transported velocities (at most 12 per plaquette). For one sub-step, with F' the same for the block plaquettes: F' = F_odd - Y - Y' + O(r), F_pin = Y + Ad(u) Y, F_+ + F_- = 2F' + O(r). These are the identities of the linear theory (section 6) with local errors, and the velocities of the links of every level are sums of at most three Y's near them. So the forms Q_k of the lattices satisfy Q_(k-1) >= (1-eta) Q_k + 4 eta sum w |Y_k|^2 - C r|Y|^2 for each eta in [0,1]. Q_4 = 0 as V is fixed. With gaps g_k = 4, 2, 4, 8 the best eta give 1/sum(1/g_k) = 8/9. Take C r_0 <= 4/9. QED
A crude count of the errors gives r_0 of about 10^(-3) or less, so b of 10^6 or more (ESTIMATE). In reality much more is true (cycle_check.py, 4^4, CHECKED): smallest eigenvalue 1.528 flat (one-shot), and at thermal fields -2.40, -0.86, **0.21**, 0.67, 0.93, 1.26 at b = 6, 8, **12**, 16, 24, 40. For the first sub-step alone it is 1.5 at b = 6 and 2.7 at b = 12 (flat 4).
How often the hypothesis of Theorem 2 holds (8^4, CHECKED): share of links with D_l <= 0: 0.21, 0.030, 0.0003, 0 at b = 12, 16, 24, 40; share outside the convex region Phi <= 4: 0.94, 0.14, 0 at b = 40, 80, 160.

## 6. Repeating the step

Phase a = (a_1..a_4), a_r = 2 for directions already doubled, else 1. Weighted Wilson form W_a with w_mn = a_1 a_2 a_3 a_4/(a_m a_n)^2; after four sub-steps W returns to Wilson's.
**Theorem 6 (linearised theory). PROVED.** Let S_n be the quadratic action after any number of sub-steps from Wilson's. Then S_n >= W_a (with constant 1), and the fluctuation form of the next sub-step is at least 4 min_m w_em |xi|^2, that is **4, 2, 4, 8** for the four directions, for every n and every volume. For n complete steps taken in one shot the gap is at least 8/(9n).
Proof. One sub-step: the block flux (e,m) is F_odd + (F_pin + F_pin')/2, so its square is at most 2(F_odd^2 + F_pin^2/2 + F_pin'^2/2), and the block flux (m,n) is the mean of the two copies. With the weights this says W_a(fine) >= W_a'(block). Minimising over the fine field preserves inequalities; induction. (S_n >= W also bounds the covariance of the block flux by Wilson's, 1/(2b).) At V = 0 the pins alone give (1/2) w_em |2 xi|^2. The one-shot constant is 1/sum(1/g_k). QED

**Proposition 7 (nonlinear, classical, uniform in the number of steps). PROVED, constants CERTIFIED.** If all plaquette angles of U are at most 4^(-n) delta, delta <= 1/100, then after n complete steps all block plaquettes are at most 2 delta and W(V) <= e^(98 delta) W(U). For one sub-step and **arbitrary** fields W_a'(V) <= 21.5 W_a(U).
Proof. (e,m): angle(V_p) <= angle(odd) + t + t' by the triangle inequality; sin(theta/2) is subadditive. (m,n): along u^s the action has second derivative >= -omega_4 sum t^2 (Lemma 1), so 2 s_V <= s_+ + s_- + omega sum t^2, and the pins pay for t^2. Angles grow at most by 2 for each doubled direction and by 1 + 2.2 theta otherwise; the corrections form a geometric series dominated by the last step. QED
Thermal test (8^4, CHECKED): b x mean block plaquette after 0, 1, 2 steps: midpoints 0.75, 0.36, 0.21; decimation 0.75, 2.0, 4.6 (b = 24; block lattices of side 8, 4, 2). It agrees with the free values 0.750, 0.352, 0.258 for midpoints up to finite size.

**The list that would be carried** (small-field part): b; the phase a; a lower bound c_- W_a and an upper bound c_+ W_a for the classical part; a range (rate mu); a cap E on the remainder of order b^0 with its rate; the density of irregular cells.
| Number | Linear theory plus one loop | Status |
|---|---|---|
| c_-, c_+ | 1.01, 12.4 (hard); 0.42, 1.00 (kappa/b = 8) | c_- >= 1 PROVED (linear), rest CHECKED |
| mu | 1.25 (hard), 2.8 (kappa/b = 8) | CHECKED |
| change of b, one sub-step | between +0.04 and -0.61, by orientation | CHECKED for sub-step 1; ESTIMATE for 2 to 4 (weighted Wilson form in place of the true action) |
| sum of the first complete step | -1.0; later steps tend to -0.2575 (one-loop coefficient, not reproduced here) | ESTIMATE |
| part that depends on momentum | up to 0.29, 0.43, 0.20, 0.09 in the four sub-steps | same |
| cap E | irrelevant terms shrink by 1/4 per step: E = (4/3) x 1.0 = **about 1.35 (in units where the action is b)** | ESTIMATE |
So one-loop caps are small, 5 per cent of the action at b = 25 and 11 per cent at b = 12. They are not what sets the threshold.

## 7. Three missing pieces

**7.1 Tail for the second and later steps. OPEN.** The tail above (and Theorem D of STAGE2.md) uses the Wilson action. What a later step needs is two properties of the measure rho_n:
 (R) *Reflection positivity between blocks.* It reduces every set of irregular cells to the single homogeneous event "all cells irregular", with cells of 2^4 block sites.
 (E) *An energy bound with a bulk constant that is sharp per block:* Prob(all cells irregular) <= e^(-(c b s_0 - C) x cells), c and C independent of the number of steps.
**Which candidates have (R):** nested midpoints and thin lines: yes, for the exact block measure at every step (Proposition 2). Symmetric averages with noise: yes, if the set of paths is reflection symmetric up to gauge transformations. Smearing and flow in all directions: no. (R) belongs to the exact measure; **a truncated action does not inherit it**, so the class must be used as bounds on the exact density, not in place of it.
**Which have (E):** none is proved. For midpoints, in the linear theory c = 1 and the variance bound 1/(2b) hold for all n (Theorem 6), and Proposition 7 gives the classical part for smooth fields. A step-by-step bound with a window w per site fails, because sites are 16 times more numerous one step earlier, and 16^n w appears. The direct route through the original plaquettes works only while b exceeds a constant times 16^n (ESTIMATE), so for about log_16 b steps. This is no better than decimation.
**7.2 The partition function of the fluctuation as a function of V. OPEN.** It is the new action: -log integral prod nu(du) e^(-b S(V,u)) = b min S + (one loop) + remainder. Theorem 3 gives, for the regular part only, second derivatives between b E S_VV - b^2 E|S_uV|^2/K and b E S_VV, a window of order b, and decay for distant pairs. Needed: the value to order b^0 with a remainder uniform in the volume, as a sum of local terms; the effect of the sharp cut t <= r; the irregular part; and the constant per site, which must cancel in 2 e_1 - e_2 (STEP.md, Proposition 1). Computed so far: the quadratic part of the one-loop term for abelian plane waves (oneloop.py).
**7.3 Convexity after the first sub-step. OPEN.** Theorem 2 is for plaquette actions with positive weights. It tolerates any remainder whose Hessian in u is >= -eps b with eps < Lambda. After one sub-step the classical action is not of plaquette type (c_+ = 12.4, range 1/1.25); only the lower bound W_a is known. Theorem 5 avoids the question within the first complete step.

## 8. Where a repeated step could close, and where it stops

**ESTIMATE: 20 to 30 at best.** Reasons: complete-step Hessian at thermal fields positive from 12, and 60 per cent of its flat value at 24; share of links violating Theorem 2 falls from 3 per cent (b = 16) to 0.03 per cent (b = 24); caps 5 per cent at 25. With the convex region Omega_V of Theorem 2 the typical field is inside from about 160 (CHECKED), so about 200 to 400; with the caps and tail proved here 2290 to 9100, for one sub-step.
Unproved ingredients, all needed: (1) tail (E); (2) the fluctuation partition function with remainder; (3) convexity for the later actions; (4) for every regular block field a smooth fine minimiser, uniformly in n; (5) irregular cells, their links are only integrated, nothing is said about them; (6) caps beyond one loop and beyond the quadratic part; (7) the inequality 2 e_1 - e_2 <= eps or (S_eta) from these data.
**Where it stops.**
- *Convexity:* at b of about 12 the complete-step Hessian at typical fields loses positivity on 4^4; larger lattices contain worse spots. Single sub-steps stay convex to b = 6 at least, but they need the action after the previous one.
- *Sparse irregular set:* needed for any expansion; at b = 12 one link in five violates Theorem 2.
- *Range left:* from b = 25 to 1/3 about 96 doublings at 0.2575 each, from 12 about 45. Below about 15 no finite computation of realistic size is known to us.
- *U(1):* all statements of sections 3 to 7 hold for U(1) (no Ricci and no measure term, K = b D, losses only from plaquettes with s > 1, other tail numbers). There the one-loop shift is zero and the step repeats for ever, as it should in a theory without gap at weak coupling. For SU(2) the only trace of the difference is the shift of b, which carries the flow down to where the step stops. **So a repeatable step is a way to reach b of about 12 to 25 with known error, not a source of the gap.**

## 9. Next attacks

1. (E) for midpoints: chessboard on 2^4 block cells plus induction on the constrained free energy, with the bulk constant carried exactly (difference of two homogeneous ensembles, so that 16^n w cancels). Test case: U(1), where only the periodicity is non-linear.
2. The one-loop term with remainder for one sub-step: interpolate b S(u*) + quadratic part to b S on the product region; Theorem 3(ii) gives the locality.
3. Constant r_0 in Theorem 5: a local matrix certificate as in STAGE2.md, Lemma B, for one block and its neighbours (45 variables per block).
4. Noise kappa/b = 8 to 16 after each complete step: Theorem 1 stays an exact product (one more variable per link with its own convexity kappa); repeat Theorems 2 and 3.

## 10. Checks and self-review

| Check | Result |
|---|---|
| certificate.py (1 s): Lemma 1 for n = 4, all constants of Theorems 2 to 4, tail, Proposition 7 | RESULT OK; planted and refused: h = 0.39, r = 0.063, b = 3000 at r = 0.05, rate 0.45, constant 90 for 98 |
| fibre_check.py (10 s): eigenvalues of Lemma 1, n = 2, 3, 4, 8; law of (V,u); action in the new variables; Hessian against differences | 9e-14; moments right; 6e-14; 3e-10; planted 0.97 omega_4 refused |
| same: S'' - diag(D) at random and thermal fields; adversarial axes | never negative; within 1 per cent of the loss at angle 0.1 |
| cycle_check.py (1.7 min): 45-variable action, Hessian; statistics; repeated blocking | action reproduced to 2e-13 (a first version with wrong frames was caught by this test) |
| linear.py (40 s), compare.py (8 s) | gaps 4, 2, 4, 8, rising to 6, 3, 6, 12; decimation 0.7085 as in STEP.md; planted 4.2 refused |
| oneloop.py (70 s) | the two momentum directions agree as p goes to 0 in four planes to 8e-4 (needs a transverse box of 10; with 6 the test fails) |

Weak points, in order: (a) Theorem 3(ii) uses gradient commutation with weights; the singular added potential should be read by a referee. (b) Proposition 2(b) in direction e: base point and gauge transformation. (c) Theorem 5 has no constant. (d) The order of the four directions breaks the symmetry between axes from second order in the fields on. (e) The one-loop caps of sub-steps 2 to 4 use a replacement action, and the coefficient -0.2575 is quoted, not reproduced. (f) Thermal tests are single configurations on small lattices. (g) All programs have one author. (h) The regions of Theorem 3 are far smaller than what the checks suggest.

## 11. Files
fibre.py (shared code), certificate.py/.log, fibre_check.py/.log, cycle_check.py/.log, linear.py/.log, compare.py/.log, oneloop.py/.log. Python with numpy, scipy, python-flint. Nothing running, nothing committed.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md). This replaces the earlier text where they differ.
Referee 1 (internal AI, own programs): no false theorem in Lemma 1, Theorems 1 to 6, the tail bound or Proposition 7. Certified: the exact product structure, Proposition 2 (b), Theorem 3 (ii) after a domain argument was supplied, the gaps 4, 2, 4, 8 over 12 sub-steps, the numbers 9100 and 2290. Exact texts R1 to R10 are in the report. Corrections:
1. **No threshold for a repeated step is stated.** "20 to 30 at the very best" and "stops at b of about 12 to 25" had no support and are withdrawn. On 4^4 the Hessian of the complete step is negative at 2 of 8 thermal fields at b = 12 and positive at 8 of 8 at b = 14 (CHECKED); that is no lower bound for other methods and does not show that a class closes at any b.
2. **Proposition 2 (c), last sentence.** The argument gave energies >= 2 Delta_k, the opposite of what (S_eta) needs. Correct: by (a) the block partition functions equal the fine ones, so energies *defined by the block partition functions* are exactly 2 E_k, and in this sense eta = 0; every loss comes from replacing the block density by a simpler action.
3. **An eighth missing ingredient: six couplings instead of one.** After a complete step the four directions are not equivalent (one-loop shifts of b between -0.91 and -1.06 by plane). A plaquette term that depends on its orientation is marginal: it does not shrink from step to step. The class must carry one coupling per orientation, or the order of the directions must be symmetrised.
4. **Scope of the building block.** The pointwise convexity holds for total action h < 2/3 at a link, with the better constant D = 4 - 4 sqrt h - h for h <= 4/9 (R6). The log-Sobolev inequality and the decay rate 0.27 are for the regular links given the block field AND the frozen irregular links; nothing is said about the law given the block field alone. The local response of the minimiser is proved only if sin(angle) < 0.0008 for all block plaquettes, which typical fields satisfy only from b of about 10^7.
5. Theorem 3: the domain argument (essential self-adjointness, weighted Bochner estimate) is supplied in R5. Decimation grows by 2.74, 2.38, 2.20, 2.11, 2.06 in steps 1 to 5, not by a constant 2.2. The tail argument needs shifted tilings and loses a factor up to 24 in the exponent (R8).

## Revision 2 (22 Dec 2026, coordinator, after ../effective-action/EFFECTIVE.md; that file is not refereed yet)
Item 3 of Revision 1 (six orientation-dependent couplings) rested on oneloop.log, which used a replacement action between the sub-steps. With all four sub-steps integrated exactly, the one-loop shift of b is -0.7071 for all six planes, spread below 10^-4 (CHECKED). So the splitting is an artefact of forgetting part of the classical action; a class of actions must keep that part exactly. Isotropy as a theorem, and beyond one loop, is OPEN.
