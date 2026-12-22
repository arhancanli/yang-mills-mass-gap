# WILSON_FORM: what exp(b s) for SU(2) has and its near relatives lack

Lane wilson-form, 22 Dec 2026, 19:5x (+04). PROVED = full argument here, NOT REFEREED. QUOTED = theorem or numerics of others. CHECKED = floating point, one program (check_form.log). EVIDENCE = Monte Carlo on tiny lattices (run_mc1.log, run_mc2.log). MODEL = expected. OPEN. No novelty claimed.
**No first-order transition is excluded here, and nothing here gives a gap or (Tr).** The result is a list of exact properties, the scale at which each one stops, a bound on the jump, and one missing inequality.
Notation: s = (1/2) tr U in [-1,1], u_n(b) = mean plaquette on the torus n^4, S = sum_p s_p, c_n = du_n/db = Var_n(S)/(6 n^4), J(b) = jump of the infinite-volume mean plaquette at b. r(x) = I_2(x)/I_1(x), w(x) = 2 I_1(x)/x = int e^(xs) dU.
**Relatives:** weight exp(B phi_P(s)), phi_P = ((1+s)/2)^P, naive coupling b = B P/2; P = 1 is Wilson. (The brief writes "weights ((1+s)/2)^P". The quoted theorem of van Enter and Shlosman has phi_P in the EXPONENT. phi_P itself as a weight is another family, with no such theorem.)
For a link with staples V_1..V_6 (unit quaternions): sum_i V_i = rho W, rho in [0,6], W in SU(2), and the Wilson conditional law is exp(b rho s(U W^-1)). Units: b, u, J, rho are numbers; n in lattice steps.

## 0. Answers

1. **One link.** Among real-analytic plaquette actions only the Wilson action (phi affine) gives a unimodal conditional law of a link for EVERY surrounding (Theorem 1). It also has a uniform relaxation rate: Poincare constant >= 3 for every b and every surrounding (Theorem 2). Every other phi has surroundings where it is exponentially small in b. For SU(N), N >= 3, even the Wilson action fails.
2. **Largest scale of this property: three links (Theorem 3).** A link with up to two neighbours is unimodal in every surrounding; with three neighbours there is a surrounding with exactly two maxima. For U(1) it already stops at two links.
3. **Jump. PROVED: r(b) <= u <= r(6b) for all b, so J(b) <= 3/(2b)**, and J(b) < 0.47 for all b (formula proved, number CHECKED). This separates P = 1 from large P (jump of phi_P near 1), but not from d = 5.
4. **New filter: d = 5.** All statements proved here hold for SU(2) Wilson in five dimensions as well (6 becomes 8). There 4^5 shows two long-lived states at b = 1.62 to 1.65 (EVIDENCE; transition QUOTED from Creutz 1979). So no combination of them can exclude a jump in d = 4. In d = 4 the two states appear between P = 4 and P = 5. d, N and P must enter through numbers.
5. **What does see the numbers: loop equations with positivity (Theorem 5, PROVED).** They close on polynomials for each phi_P, and their finite truncations give windows for u that shrink exactly to [u(b-), u(b+)]. So "no jump larger than eps on [0,B]" has a finite certificate if it is true. QUOTED: published windows for 4D SU(2) at b = 2.20, 2.30, 2.51.
6. **Missing inequality (K), section 7:** the variance of the one-link means may not grow like the side n. It gives J = 0, not the gap.

## 1. Intuition

A first-order transition needs a gain in energy that beats entropy all at once. phi_P with large P is a narrow well: nothing is gained until all plaquettes are in it. exp(b s) pulls with a constant force. "Constant force" is phi affine, and for SU(2), where a sum of group elements is a multiple of a group element, it is one force in one direction.
Why it is not enough: six (or eight) staples are themselves random. Axial mean field already turns the Wilson action into a first-order transition in every d >= 3. Extremal example: 5D SU(2), same weight, same link law. Hypothesis that does the work in sections 2, 3: S^3 inside R^4 and an action linear in each link. Limit: worst surroundings, not typical ones.
Toolbox: Bessel product formula, Barta's bound, planar topology, reflection positivity, Hoelder, loop equations, compactness.

## 2. One plaquette and one link

**Proposition 0 (one plaquette). PROVED.** (i) The Haar law of phi_P has a log-concave density if and only if P <= (7 + 2 sqrt 10)/9 = 1.4805. (ii) Let m(B) be the mean of phi_P under exp(B phi_P). (m(B) - m(0))/B is nonincreasing on B >= 0 for P = 1 and not for any P > 1.
Proof. (i) y = phi_P, a = 1/P, x = y^a: density y^(3a/2-1)(1-x)^(1/2), and -y^2 (log density)'' = 3a/2 - 1 + (a/2) x(x-1+a)/(1-x)^2, with minimum 3a/2 - 1 - (1-a)^2/8 for a < 1. This is >= 0 iff a >= 7 - 2 sqrt 10. For a >= 1 all terms are >= 0.
(ii) P = 1: m - m(0) = r(B/2)/2, and r(x)/x = sum_k 2/(j_k^2 + x^2) decreases (j_k = zeros of J_1). P > 1: the ratio B m'/(m - m(0)) = 1 + B kappa_3/(2 kappa_2) + O(B^2), and kappa_3 > 0 because phi_P is a convex increasing function of a symmetric variable (van Zwet, QUOTED). QED
CHECKED: sup of B m'/(m - m(0)) = 1.000, 1.076, 1.195, 1.440, 1.757, 2.395 for P = 1, 2, 3, 5, 8, 16.

**Theorem 1. PROVED.** phi continuous on [-1,1], F_V(U) = sum_(i=1..6) phi(s(U V_i^-1)). (U): for all V in SU(2)^6 and all levels c the set {F_V >= c} is connected.
(a) phi affine implies (U). (b) phi real-analytic and (U) imply phi affine. (c) For continuous phi, (U) for every number of staples implies phi affine. (d) For SU(N), N >= 3, and the Wilson action itself, (U) fails.
Proof. (a) F_V = const + k s(U W^-1): caps. (b) Write n in S^3 for U and psi(t) = phi(t) + phi(-t).
*Case 1, psi not constant.* Staples e,e,e,-e,-e,-e give 3 psi(n.e). Connected sets that contain n also contain -n here, hence a point with n.e = 0. So psi is nonincreasing in |t|; being analytic it equals psi(0) only at t = 0. Staples +-e_1, +-e_2, +-e_3 then give the maximal set {n_1 = n_2 = n_3 = 0} = {e_4, -e_4}: not connected.
*Case 2, psi constant.* Subtract phi(0); phi is odd. Take v_1, v_2, v_3 in a plane at 120 degrees, each twice. F depends on the projection x of n to that plane, F(x) = 2 sum_j phi(x.v_j), F(Rx) = F(x) for the rotation R by 120 degrees, F(-x) = -F(x), F(0) = 0. Suppose M = max F > 0. The projection K of the maximal set is compact and connected, RK = K, 0 not in K, and K does not meet -K (F = -M there).
0 lies in a bounded component Omega of the complement of K: otherwise arg has a continuous branch on K, arg(Rx) - arg(x) is a constant delta in 2 pi/3 + 2 pi Z, and R^3 = 1 forces 3 delta = 0. -K is connected, disjoint from K, and has the same maximal modulus as K, so by the maximum principle for |x| it is not inside a bounded component of the complement of K.
Hence Omega does not meet -K and lies in the component -Omega of the complement of -K that contains 0. By symmetry Omega = -Omega. So its nonempty boundary lies in K and in -K: contradiction. So F = 0: phi(a) + phi(b) + phi(c) = 0 for all a + b + c = 0 with a^2+b^2+c^2 <= 3/2. With phi odd this is additivity near 0, and phi(a) = 2 phi(a/2) for |a| <= 1. So phi is linear.
(c) Only case 1 changes: psi may be constant on [-t_0,t_0], t_0 < 1. Take +-v_i with v_i a finite net of S^2 orthogonal to e_4 so fine that max_i |x.v_i| > t_0 on S^2. The maximal set contains e_4 and -e_4 but no point with n_4 = 0.
(d) Three staples 1 and three staples z = exp(2 pi i/N) (one gauge choice): F(U) = (6 cos(pi/N)/N) Re(e^(i pi/N) tr U). At U = 1 and U = e^(-2 pi i/N) the values agree and the Hessian is -cos(pi/N) tr X^2 < 0 (tr X = 0 kills the first order): two isolated points of one level set {F >= c}. QED

**Theorem 2 (no trap at one link). PROVED.** (a) For every D >= 2 and k >= 0 the law on S^(D-1) with density proportional to e^(k x.e) has Poincare constant >= D - 1, with equality at k = 0. So for SU(2) Wilson: Var(f | surroundings) <= (1/3) E(|grad_l f|^2 | surroundings), for every b >= 0 and all surroundings.
(b) If phi is analytic and not affine (or SU(N), N >= 3, Wilson), there are surroundings and delta, C > 0 with Poincare constant <= C e^(-delta b). For phi_P with staples (1,1,1,-1,-1,-1) every rate delta < 3(1 - 2^(1-P)) per unit of B is reached.
Proof. (a) kap = D - 2, density sin^kap(th) e^(k cos th) in the angle; U' = -kap cot th + k sin th. *Functions of th:* h = f' solves -h'' + U'h' + U''h = lam h with Dirichlet ends. By Barta lam >= inf (left side)/h for any h > 0; h = sin th e^(g cos th), g = -2k/(kap+3), gives the constant D - 1 plus 2k^2 (kap+1)/(kap+3)^2 sin^2 th.
*Other harmonics:* the lowest has the term kap/sin^2 th instead of U''. h = sin th e^(g cos th), g = -k/(kap+3), gives D - 1 plus k^2 (kap+2)/(kap+3)^2 sin^2 th. Higher harmonics are larger.
(b) (U) fails: {F >= c} = A_1 u A_2, compact and disjoint. Take a neighbourhood N_1 of A_1 with F <= c' < c on its boundary, c' < c'' < c''' < c, and f = chi(F) in N_1 with chi = 0 below c' and 1 above c'', f = 0 outside N_1. Then E|grad f|^2 <= C e^(b c'')/Z, and Var f >= (1/2) min(P(f=1), P(f=0)) >= C^-1 e^(b c''')/Z. For phi_P the wells have height 3 and the pass 6/2^P. QED   CHECKED: gap 3.000, 3.13, 3.52, 5.75, 14.4, 40.5 at k = 0, 1, 2, 5, 13.8, 40; P = 2: 0.90, 2.1e-2, 1.6e-4, 7.9e-7 at B = 2, 6, 10, 14.

**One-link inequalities (all from the zeros of I_1). PROVED.** log w(x) = sum_k log(1 + x^2/j_k^2), so for every surrounding the one-link partition function w(b rho) has only imaginary zeros in b, the first at 3.83 i/rho. The mean of the link action is g_b(rho) = rho r(b rho). It increases in b and in rho, is concave in rho^2, g_b(rho)/b decreases in b, and
   **b Var(H_l | surroundings) <= E(H_l | surroundings)**, H_l = sum of s_p over the six plaquettes at l.                                    (L)
Proof. Each term x^2/(j^2+x^2) of x r(x)/2 is increasing and concave in x^2; r(x)/x decreases, so x r' <= r. QED   The imaginary zeros stop at two links: with fields 1 on both there are zeros at 0.715 + 2.115i, 0.867 + 3.639i (CHECKED).

## 3. The largest scale: stars

**Theorem 3. PROVED.** Star = link l and m links l_1..l_m, l and l_j in one plaquette, no plaquette with three of them, no l_j, l_k in one plaquette (for example l and its translates by e_2, -e_2, e_3). All other links are fixed.
SU(2): for m <= 2 all sets {F >= c} are connected for every surrounding. For m = 3 there is a surrounding with exactly two maxima. U(1): fails for m = 1. In general, unit vectors in R^D: true for m <= D - 2, false for m = D - 1.
Proof. F = h_0.x + sum_j (h_j + M_j x).n_j, M_j orthogonal. Maximising over n_j: G(x) = h_0.x + sum_j (1 + |h_j|^2 + 2 a_j.x)^(1/2), |a_j| = |h_j|, concave on the ball. Let A = span(a_j), dim A <= m, and split h_0 = h_A + h_perp.
If h_perp = 0, G depends on y = projection to A; {G > c} is the preimage of a convex set of the unit ball of A, with fibres spheres of dimension D - 1 - dim A >= 1: connected. If h_perp != 0, use y in A + R h_perp: G increases along h_perp, so the convex set {G > c} reaches the unit sphere, and the fibres (at least two points, one on the sphere) are joined there.
Over x the fibre {n : sum_j (h_j + M_j x).n_j > c - h_0.x} is path connected (turn each n_j towards its field). At the at most m points where a field vanishes, move x a little first. So {F > c} is connected, and {F >= c} is a decreasing intersection of compact connected sets.
m = D - 1: a_j orthogonal of length h, h_0 = -sum_j a_j/(1+h^2)^(1/2). G is strictly concave in y with maximum at y = 0, so the maxima are +-z, z orthogonal to all a_j. |h_0| < 3^(1/2) and h are sums of the available free staples. QED
Remark. In this example the barrier is small: about 0.2 b at most (second order in y, h^2 = 2). The point is not a real trap at b near 2 but that no induction over worst surroundings can start from Theorem 1.

**Dated negatives (22 Dec 2026).** (1) *Uniqueness of the maximiser of a variational problem* is false for Wilson itself: the axial mean-field functional 3b(M^2 + M^4) - 3 I(M) jumps at b = 1.685 from M = 0 to 0.71 (CHECKED). It predicts a transition where none is seen. (2) *Chessboard in reverse.* First-order proofs show that intermediate plaquette values cost free energy.
The reverse needs a lower bound on the density of intermediate values. The one-link law gives one, e^(-12b), and it holds in every phase and every d. It excludes nothing. (3) *Hypercube.* The law of the action of an open 2^4 has one maximum for P = 1 at all b tried, and also for P up to 12, where 4^4 already has two states; two maxima are seen at P = 20 (EVIDENCE). So the hypercube is too small to decide.

## 4. A bound on the jump

**Theorem 4. PROVED.** SU(2), Wilson, d = 4. (a) On every torus with even sides >= 4 (upper bound: all sides >= 3): r(b) <= mean plaquette <= r(6b). (b) Hence **J(b) <= r(6b) - r(b) <= 3/(2b)**. (c) With F(b) = lim n^-4 log Z:  6 log w(b) <= F(b) <= 3 log w(2b), and 6 u(b+) <= [F_up(b+h) - F_low(b)]/h for all h > 0. (d) In infinite volume 6u <= g_b((30 + 6u)^(1/2)).
Proof. (a) Upper: 6u = E g_b(rho), rho <= 6. Lower: let mu_0 be the measure without the factor e^(b s_p) of one plaquette p. Reflect in the plane that bisects two links of p and gauge all links that cross the two reflection planes to 1 (they are disjoint): U_p = A theta(A)^-1. mu_0 is still reflection positive, so g_j = E_0 chi_j(U_p) = sum_(kl) E_0[D_kl(A) conj(D_kl(theta A))] >= 0.
The law of U_p under mu_0 is the class function sum_j g_j chi_j, so u is a mixture with weights >= 0 of the ratios int s chi_j e^(bs)/int chi_j e^(bs). Each is >= r(b), because the mean of chi_j under e^(bs)/w is (2j+1) I_(2j+1)(b)/I_1(b), nondecreasing in b.
[q = I_(n+1)/I_n obeys q' = 1 - q^2 - (2n+1) q/x and q' > 0 near 0; at a first zero of q' one has q'' = (2n+1) q/x^2 > 0, impossible.] (b) r(x) >= 1 - 3/(2x), since the right side is a subsolution of r' = 1 - 3r/x - r^2.
(c) Lower bound: integrate (a). Upper: each plane contains two directions, so S = (1/2) sum_k S_k, S_k = plaquettes containing direction k; by Hoelder Z <= int e^(2b S_4), a product of chains, w(2b) per spatial link. The last claim is convexity.
(d) E rho^2 = 6 + 6 W_flat + 24 W_bent <= 30 + 6u, since the 2x1 loop is <= the 1x1 loop (transfer operator between 0 and 1); then Jensen in rho^2. The states at a jump are limits of torus states, so (d) applies to them. QED
**Numbers (CHECKED):** best bound on J: 0.43 at b = 1, 0.469 (maximum) at b = 1.5, 0.40 at 2.3, 0.27 at 4, 0.12 at 10. d = 5, same proof with 8: maximum 0.55, 0.51 at b = 1.63, where 4^5 shows 0.08 to 0.09.
Consequence for the box number: |dP(T;b)/db| = 96 T^4 |u_box - u_(2T)| <= 144 T^4/b. The power T^4 is the one of a first-order transition, so one-link information alone cannot improve it.

## 5. Loop equations: the property that sees d, N and P

**Theorem 5 (complete hierarchy). PROVED.** Any d, SU(2), phi a polynomial. Level L: linear functionals om on polynomials of degree <= L in the link matrices of a box of side L, gauge and translation invariant, om(1) = 1, om(f^2) >= 0 for deg f <= L/2, and om(Lap_l f + b grad_l S . grad_l f) = 0 for every link l and all f for which this makes sense. Window W_L(b) = set of values of om(mean plaquette over the planes) = [lo_L, up_L].
(a) W_L contains the mean plaquette of every translation-invariant Gibbs state and of every torus with sides >= 2L + 2. (b) The intersection of all W_L(b) is exactly [u(b-), u(b+)]. (c) If J < eps on [0,B], some single level L has width < eps on all of [0,B].
Proof. (a) Integration by parts is exact and local. (b) sum_i q_i^2 = 1 makes 1 - q_i^2 a sum of squares, so |om(monomial)| <= 1 once L is twice its degree. A diagonal limit om is positive on squares of all polynomials, and bounded, so it is a probability measure mu on the link configurations (GNS, commuting bounded operators).
Given l and a polynomial f, solve (Lap_l + b grad_l S . grad_l) h = f - pi_l f on S^3, pi_l = conditional mean of l under the Gibbs law; h is smooth in all variables involved, and polynomials approximate it in C^2. So mu(f) = mu(pi_l f) for each l: mu has the one-link conditional laws of the Gibbs specification, hence is Gibbs (positive densities).
Translation-invariant Gibbs measures are the tangents to the pressure, so 6 mu(s) lies in [F'(b-), F'(b+)], and both ends occur. (c) The sets {b in [0,B]: width_L >= eps} are compact (closed graph) and decrease with L to the empty set. QED
Reading. Each level is a semidefinite programme; a strict bound has a finite rational certificate. So "no jump larger than eps on [0,B]" can be proved by a finite computation whenever it is true, and never when it is false. For Wilson the equations close on loops of the lowest spin because phi is linear; for phi_P they contain powers up to P. The method is due to others (Anderson-Kruczenski; Kazakov-Zheng); (b) is a compactness argument and may be known.
**QUOTED numerics:** Kazakov-Zheng, arXiv 2404.16925v4 (read through a text extraction, not re-run): 4D SU(2), loops up to length 24, couplings lambda = 3.19, 3.48, 3.64, that is b = 8/lambda = 2.51, 2.30, 2.20; claimed precision 0.1%, with less numerical precision in the lower bounds; floating point, not certified. If right, a jump AT these couplings is of order 10^-3 at most, and, u being monotone, a jump between 2.20 and 2.51 is at most about 0.05.
**Link to the box number. PROVED.** For T >= 2L + 2:  P(T;b) <= 96 T^4 int_0^b width_L.  To pass the test this way the integrated width must be below 1/(4416 T^4). Present widths miss this by many orders of magnitude at intermediate b.

## 6. The jump and the specific heat

**Theorem 6. PROVED.** For even n >= 4 and cbar = max of c_n over |b - b_0| <= h, h = (8 b_0/(n cbar))^(1/2) <= b_0:   **J(b_0) <= 5.7 (b_0 cbar/n)^(1/2).** So for large n a jump forces c_n >= J^2 n/(32 b_0) somewhere near b_0. If D(m;b_0) <= K for all m = 2^i n, then J <= 0.3 (K cbar)^(1/2)/n^2 (step h = (K/(45 cbar))^(1/2)/n^2).
Proof. F_n = n^-4 log Z_n is convex with F_n'' = 6 c_n, F_n >= F (reflection positivity, D >= 0), and F_n - F <= 24 b/n (drop the at most 12 n^3 plaquettes per block that are not inside an open box of side n, once in Z_n and once in the large torus). Second difference at b_0 with step h: 6 J h <= 6 cbar h^2 + 48 b_0/n. Optimise. Second claim: F_n - F = sum_i D(2^i n)/(16^(i+1) n^4) <= K/(15 n^4). QED
**Theorem 7 (one exact integration step). PROVED.** There is a set M of links, one per site, period 2, that meets every plaquette of Z^4 exactly once (explicit list in check_form.log, H). For even n >= 4, with rho_l the staple length of l:
   **c_n(b) <= u_n(b)/b + R_n(b),   R_n(b) = (1/(6 n^4)) Var_n( sum_(l in M) rho_l r(b rho_l) ) <= c_n(b).**
Proof. S = sum_(l in M) H_l; given the other links the H_l are independent with means rho_l r(b rho_l). Law of total variance and (L). QED
So everything beyond u/b is the fluctuation of a function of the other links. In two dimensions b c/u = b r'/r <= 1. For phi_P the constant 1 in (L) is lost (Proposition 0 (ii)).
**Relation to (Tr). PROVED (from ../weak-target Theorem 2).** If P(T;b) <= 1/46 for one T, then J(b) = 0: P(2^k T;b) tends to 0, is < 1/46 near b for some k, and then F_n converges with all derivatives there (../variance Theorem 1). Every b lies on an orbit that starts at b <= 1/3, so (Tr) implies J = 0 everywhere below b_K. J = 0 does not imply (Tr).
What bounded b c/u would give for the border: D' <= n^2 (192 kap D/b)^(1/2) when b c <= kap u. (Tr) and the gap need order log n in place of n^2 (../gap-flow Theorem 1). So (K) below is the first of two missing steps.

## 7. The single missing inequality

**(K), OPEN. SU(2), d = 4, Wilson: for every B there are n -> infinity (n = 2^k) with  max_(b <= B) Var_n( sum_(l in M) rho_l r(b rho_l) ) / (6 n^4) = o(n).**
By Theorems 6 and 7 it gives J(b) = 0 for all b < B: no first-order transition. Expected strong form **(K*): b c_n(b) <= 2 u_n(b) for all n >= 3 and all b**, that is, d log u/d log b <= 2.
EVIDENCE, b c_n/u_n (statistical errors about 10%, one seed):
| b | 1.8 | 2.0 | 2.1 | 2.2 | 2.3 | 2.5 |
|---|---|---|---|---|---|---|
| n = 3 | 1.23 | 1.64 | 1.52 | 1.19 | 0.93 | 0.64 |
| n = 4 | 1.15 | 1.27 | 1.45 | 1.42 | 1.10 | 0.73 |
| n = 6 | 1.11 | 1.21 | 1.46 | 1.35 | 1.34 | 0.73 |
The value 1 is exceeded, so the one-link constant does not survive in the full system; no growth with n is visible on these sizes. Three sizes up to 6 say nothing about n -> infinity.

## 8. Tests

| Case | Unimodal, any surrounding | Bound on J | (K) | What is seen |
|---|---|---|---|---|
| SU(2), d = 4, P = 1 | 3 links | 0.47 | OPEN | 4^4: hot and cold starts agree |
| P = 2, 3, 4 | fails at 1 link | not computed | OPEN | agree on 4^4 (EVIDENCE) |
| P = 5, 6, 8, 16 | fails at 1 link | tends to 1 for large P (QUOTED theorem) | false for large P | differences in the mean of phi 0.23, 0.30, 0.40, 0.57 on 4^4 |
| SU(2), d = 5 | 3 links | 0.55 | must fail if the transition is first order | 4^5: difference 0.08 to 0.09 in s at b = 1.62 to 1.65 |
| SU(2), d = 2 | same | J = 0 | true, b c/u <= 1 | exact |
| U(1), d = 4 | 1 link | same proof | must fail at a first-order point | transition QUOTED. No statement here yields a gap, so none is claimed for U(1) |
| SU(N), N >= 5, d = 4 | fails at 1 link | not done | must fail | first-order bulk transition in Monte Carlo (QUOTED: Creutz 1981 for SU(5); arXiv 2306.14319: crossover for N <= 4, strong for N > 5) |
SU(3), SU(4) fail Theorem 1 although only a crossover is reported: unimodality of a link is not necessary for J = 0. SU(2), d = 5 has it and has two states: it is not sufficient.
PLANTED statements, all caught: log-concave up to P = 3/2; P = 2 unimodal in every surrounding; Poincare constant >= 3.2; stars with m = 3 unimodal; u <= r(3b/2); imaginary zeros for two links.

## 9. Self-review and next steps
- First points for a referee: Theorem 1, case 2 (planar argument); Theorem 3 at points where a field vanishes; Theorem 4 (a), reflection positivity after one factor is removed; Theorem 5 (b), smoothness of h in the surroundings and degree bookkeeping; Theorem 6, count 12 n^3.
- Quoted and not opened by me: van Enter-Shlosman (see the cautions in ../variance: their text sketches U(1), d = 3), van Zwet, Creutz 1979 and 1981 (abstracts and search summaries), Anderson-Kruczenski (from memory).
- Hot/cold differences on 4^4 and 4^5 with 500 to 1200 sweeps show slow mixing, not a proof of a transition. One seed.
- Withdrawn on the way: "c_n <= u_n/b" (false: 1.2 to 1.6 between b = 1.8 and 2.2); "character coefficients of Z are >= 0" as reason for u >= r(b) (not justified for spin networks; replaced by reflection positivity).
Next, in order: (1) (K*) on n = 8, 12 and the same ratio for d = 5 and P = 4, 5: does a bound such as 2 separate the cases. (2) (K) by a second exact step: after M is integrated the weight is the product of w(b rho_l), log w concave in rho^2; bound R_n by the variance of 2-plaquette loops. (3) A certified low level of Theorem 5 at one coupling, exact arithmetic, to replace 0.4 near b = 2.

## 10. Files
check_form.py/.log (sections A to H, 15 s), mc_form.c, run_mc.py, run_mc1.log (hot/cold, 69 s), run_mc2.log (hypercube and c_n, 68 s). Compile: cc -O3 -o mc_form mc_form.c -lm. Nothing running, nothing committed.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md). This replaces the earlier text where they differ.
Referee 1 (internal AI): Theorems 1, 2, 3 (sides >= 4), 4, 6, 7 correct in d = 4; Theorem 5 correct for the Wilson action. Exact replacement texts are in the report. Corrections:
1. **Section 0, item 4 was false for Theorem 7.** Theorems 1 to 6 hold in d = 5 (6 becomes 8 in Theorem 4), Theorem 7 does not: the set M of links that meets every plaquette exactly once exists only for d <= 4. (Links of M at one site lie on one axis, so M has at most one link per site, while d/4 are needed. In d = 4 it is a union of straight lines, one through each site.)
   "No combination of them can exclude a jump in d = 4" is not proved. What can be said: an argument that uses these statements only in a form valid in both dimensions cannot exclude a jump in d = 4, if the transition in d = 5 is real.
2. **Theorem 5** for non-affine phi: S = sum phi(s_p), and the window is for the mean of phi(s_p), not of s_p. Nothing changes for Wilson. For the Ising model the analogous convergence is due to M. Cho and X. Sun, arXiv 2309.01016; credit it there.
3. **Section 7.** The maximum over b of b c_n/u_n shows no growth for n = 3, 4, 6 (1.64, 1.45, 1.46), but at fixed b = 2.3 it rises: 0.93, 1.10, 1.34.
4. **(K) is equivalent to c_n = o(n)** (since R_n <= c_n <= 6 + R_n). Theorem 7 rewrites the condition; it does not weaken it.
5. **Relation to (Tr).** The form of (Tr) used was the withdrawn one; the corrected form is in ../ladder/LADDER.md, Revision 1. A pass P(T;b) <= 1/46 at one even T gives J(b) = 0 directly: D(2^k T;b) -> 0, then Theorem 6 with cbar <= 6 n^4. The start at b <= 1/3 is quoted, not proved here. No implication from J = 0 to (Tr) is known.
6. The bound on the slope reads |D'| <= n^2 (384 kap D/b)^(1/2) as long as D <= 24 kap b n^4. Theorem 3 treats stars only. In Theorem 6 h is the solution of h^2 cbar(h) = 8 b_0/n.
