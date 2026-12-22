# Referee 1 on core/CORE.md (22 Dec 2026)

Read: CORE.md in full, weak-end/CONSTANTS.md 6.1. The author's scripts were not opened. Own programs: ref_test.py (24 s, 0.9 GB), tube_check.py.
All proofs below were redone by hand. "Correct" = I re-derived it. Floating point is only a second check.

## Summary
No error that breaks Lemma 1, Theorem 2, its Corollary, Theorems A, A', H, Lemma 2 or Theorem T. In order of weight:
1. GAP, repaired here. (Q1) is quoted from Luescher, but his density q(n) is not a function of the links of one hypercube: it couples v_(n,mu) to v_(n-mu,nu) of the neighbouring
   cell. The hermiticity step needs one-cell locality. Section 1.3 constructs a charge that has everything the proof uses. It also works for the plain Wilson action, for almost
   every field, so the "Scope" restriction of section 3 can be dropped.
2. OVERSTATED. "Follows from reflection positivity ... is also true at theta = pi": proved for reflections in SITE planes only. Link reflection positivity (T >= 0) can fail at theta = pi.
3. FALSE AS WRITTEN, harmless. Theorem T (iii): Gamma(l,L) <= C(l) e^(-mL) is false for large L; the truth is C(l) L^(1/2) e^(-mL). Only Gamma -> 0 is used.
4. Elimination table: row 2 is not eliminated for SU(2)-only statements; rows 1 and 3 need a second example (A', supplied below) under the natural stronger reading.
5. Theorem 2 is about the box test, which also asks for ONE vacuum. It does not say that every proof of a mass gap must see the parity of the charge.

## 1. Theorem 2 and Corollary

### 1.1 Steps
| Step | Verdict |
|---|---|
| Telescoping D = 8P_0+4P_1+2P_2+P_3; P_k >= 0 for hermitian T, even n | correct |
| Lemma 1: max q >= sum q^2 = e^(-p); abs(sum c_k q_k) >= 2 max q - 1 | correct; T >= 0 is not needed |
| T hermitian with the charge phase | correct, given a charge that is a sum over single hypercubes and odd cell by cell: exchanging the two slices sends q to -q, which is complex conjugation of the phase. Not known to be positive |
| Z(pi) = Tr T^n > 0, n even, all four directions | correct if T is not zero. With a cut-off T is not zero (q is near 0 near the trivial field). In general: if T = 0 then Z_pi((2n)^4) = 0 as well (go through the boxes one side at a time), so P(Q odd) = 1/2 and the Corollary still holds |
| Odd z z sector: Q half-integer, phase +-i, reflection keeps the class of z mod 2 and flips Q, so Z_z(pi) = 0 | correct |
| Spatial twist (12), temporal twist (03): sum c_k q_k = 0, max q <= 1/2, p_m >= log 2 | correct; the flip of U_3 on one slice commutes with T_m, c_k = +-1 |
| Z_m <= Z on the cube; Z_m >= (2e^(-P_1)-1) Z on (2n,n,n,n) from Lemma 1 in direction 1 | correct; the order of doublings matches P_0, P_1. If 2e^(-P_1) <= 1 then P_1 >= log 2 and D is larger anyway |
| Minimum of 8P_0+4P_1 | correct: P_0 >= log(4e^(-P_1)-2); the value falls until P_1 = log(4/3), then rises. 4 log(4/3) = 1.150728 (grid check agrees) |
| Corollary | correct: R(2n) = 1-2P(odd) <= e^eta (3/4)^4; at eta = 2^-13 the constant is 0.3418 |
Isotropy is not used: hermiticity in directions 0 and 1 (and evenness) is enough. The number 1.15 is a lower bound, not sharp: the two-vacuum limit form Z_z = 1+(-1)^(z01z23+z02z13+z03z12)
has D = 15 log 2 with p_m = log 2 exactly.

### 1.2 What is needed from the charge
(a) q_c real, measurable, a function of (U restricted to c, z restricted to c) only, invariant under gauge transformations and under (U,z) -> (sU, z ds), s = +-1 on links. (b) q_(rc)(rU,rz) = -q_c(U,z) for lattice
reflections r. (c) sum q_c in Z + (z01z23+z02z13+z03z12)/2. "Insensitive to centre signs" in (Q1) must be read as (a), i.e. with the twist carried along: with no cut-off no charge is invariant under U -> sU at fixed z.
Status for the standard definition. Admissible twisted fields, integrality shift and Z_N one-form invariance: proved in Abe-Morikawa-Onoda-Suzuki-Tanizaki, arXiv 2303.10977, for ||1 - z_p U_p|| < 2/27
(ar5iv text read through a summary, one fetch; for N = 2 the shift is exactly (Q3)). Their formula has the neighbour coupling v_(n,mu), v_(n-mu,nu). Reflection oddness is not discussed there.
So reality, (Q3) and gauge invariance hold; one-cell locality fails as written; antisymmetrising a density that is not one-cell local does not repair it.

### 1.3 Repair: a charge with (a), (b), (c) for almost every field, any plaquette weight, plain Wilson included. PROVED
A framed connection on a closed face f is an SU(2) bundle with a continuous, piecewise smooth connection and a frame at each vertex, up to isomorphism; its edge transports are a lattice field on f.
1. Edges: unique. Squares with holonomy H != -1: the connection X (x dy - y dx)/2, centred, X = log H, moved by the gauge transformation. The centraliser of H fixes X, so this is gauge covariant; it is covariant under
   the 8 symmetries of the square (a reflection sends H to H^-1, X to -X, and x dy - y dx to minus itself).
2. Cubes f: the six squares give a connection on the boundary sphere; the bundle there is trivial (pi_1 SU(2) = 0), so it extends to f. For almost every U the stabiliser of U in (gauge group) x (48 isometries) is {1,-1}: a
   nontrivial isometry moves some square P, and tr U_P = tr U_(gP) is a null set (proper real-analytic). Choose the extension measurably on a transversal and transport it by the group; -1 acts trivially. Near the
   trivial field choose extensions with curvature bounded by a constant times the boundary curvature.
3. Hypercubes c: the boundary connection on S^3 extends (pi_2 SU(2) = 0); int_c c_2 mod 1 =: w_c(U) does not depend on the extension, is gauge invariant, and w_(gc)(gU) = det(g) w_c(U). Every integer shift is realised by
   an extension (pi_3 SU(2) = Z). As in 2, the 384 isometries act freely off a null set; choose a real lift q_c of w_c on a transversal and transport it with the sign det(g). Near the trivial field take the lift in (-1/2,1/2).
4. Twist: on c choose s_c = +-1 on links with ds_c = z, and put q_c(U,z) = q_c(s_c U). Two choices differ by a central gauge transformation (H^1(c;Z_2) = 0). Hence (a), and (b).
5. On a common cube of c and c', s_c and s_c' differ by a central gauge transformation unique up to a global sign, so the extensions with int = q_c glue to an SO(3) bundle E with -p_1(E)/4 = sum q_c. Over each square the lift has
   boundary holonomy z_P U_P, so w_2(E) on the (i,j) torus is z_ij. Since p_1 = P(w_2) mod 4 and P(w_2) = 2(z01z23 - z02z13 + z03z12), (c) follows. QED
Consequences. Theorem 2 (when Z_pi != 0) and the Corollary hold at every beta for the plain Wilson action, for EVERY charge with (a)-(c). The charge is not unique on rough fields, so for Wilson the statement "Q is odd
with probability >= 0.34" is about each such choice.
**What fails for Wilson without this**: for z_P U_P near -1 the continuum lift is ambiguous; Luescher's charge is then defined only off an exceptional set, its uniqueness (used for reflection oddness) is lost, and centre insensitivity
at fixed z is false. None of this is needed in the construction above.

### 1.4 Consequences drawn in section 3
- (1) must say "reflection positivity in site planes". Counterexample for link planes: 2D U(1), beta = 0, theta = pi, transfer eigenvalue int cos(3 phi/2) dphi/2pi = -2/(3 pi) < 0 (at beta = 0.5: -0.032). For cut-off 4D SU(2) at theta = pi,
  T >= 0 is neither proved nor refuted. Same action, same perturbation theory at fixed box (q = 0 near flat fields): correct.
- (2), (3): correct for the box test. A theory with two CP vacua and a gap above each also fails it, so a proof of "gap above possibly several vacua" is not touched by this filter.
- (4): MODEL, as marked.

## 2. Theorem A, twists, Theorem A'
| Step | Verdict |
|---|---|
| Decoupling into n^2/4 squares, two active plaquettes per x-link, K = sum u_j^4 chi_j chi_j, D = n^2(4 log Y_n - log Y_2n) >= 2n^2 p^Y(n) | correct; K checked by quadrature (1.0487622 both ways) and by integrating the four links (1.0485 +- 0.0012) |
| All bounds on F and K in (ii); int K(H,H) dH <= C b^(1/2) | correct |
| (iii) Tr K^n <= Tr K, cost C b^(1/4) per site; half of the column edges at a B site; exponent 1/4+1/4+3/4-3/2 = -1/4; the (+,-) pattern e^(-cb) | correct. When t is in [d,pi-d] and t' is near 0 or pi use the factor e^(-cb(1-cos(t-t'))) |
| Chessboard for all even n (site lines, nearest neighbour, product measure) | correct (quoted theorem applies) |
| (iv) Peierls, uniform in n (winding contours have >= n cells) | correct |
| (v) s_11 = 0, bound (2 sqrt r + r)/(1+r), r >= 0.1938, p >= log(1+r) = 0.177, 2 x 0.177 n^2 = 0.354 n^2 | correct |
| (vi) 64 twist ratios equal 1 | correct: the six generating cocycles sit on strength-0 plaquettes (enumerated, n = 2, 4), hence all products do |
| Theorem A': e^(24b), exponent 1/4 - 3/8, 8 log(1+r) = 1.41 | correct, for every b >= 0 including b = 0 |
Exact D(2) for Theorem A: 0.080, 2.44, 7.90, 10.48 at b = 2, 4, 6, 12 (bound 1.4). p^Y(4) = 0.0154, 0.3428, 0.6998 at b = 4, 6, 12, as in CORE. Verdict 2 of section 0 needs the words "for b >= b_0": at b = 2 the bound is false.
The pattern is not symmetric under reflections in site planes of directions 3, 4 (link planes are fine), and it is neither homogeneous nor isotropic.

## 3. Lemma 2 and Theorem T
- Lemma 2: correct. (0,3) and (1,3) plaquettes are unchanged, the couplings are at most beta l_0 l_1, the averaged ratio is (1-t)/(1+t). The lower bound 0 uses T >= 0, true for Wilson with a (0,1) twist.
- (i) correct. My derivation: with eps = r(L;2L), p(L;4L) <= 2p(L;2L) + 2 eps^2 from the exchange of the two directions, so D(2L) <= 4 eps^2 + 2 r(L;4L)^2 <= 4 D(L)^2 for D <= 1/88. The constant 44 is safe. Cross-section uniformity over 2^j L_1: correct.
- (ii) correct. Four nondegenerate orbits, equal weights by centre flips of U_2, U_3; det'(d_1^* d_1) = (det Delta)^3. The constant does cancel, but for a reason that should be written: 4 (orbits) x 1/2 (stabiliser {1,-1}) x 1/2 (sector projection) = 1.
  Without the projection it is 2, which gives the 3 log 2 of the unresolved test.
- (iii) **false as written**. Each of the four lowest modes (mass m, sinh m = effective mass) contributes winding terms ~ L^(1/2) e^(-mL), all of one sign: Gamma(l,L) e^(mL) / L^(1/2) -> 64 (sinh(m)/(2 pi))^(1/2).
  At l = 6 the limit is 18.67; computed 19.28, 19.14, 19.08 at L = 30, 36, 42, while Gamma e^(mL) grows 80 -> 124 from L = 12 to 42. Repair: C(l) L^(1/2) e^(-mL), or any m' < m. Choice of L_1 and the theorem are unaffected.
- (iv) correct: L_2 -> infinity at fixed cross-section gives the ratio of top eigenvalues, uniformly in L_3; e_0, e_1 fluxes are already inside the traces Z_e.
- Values Gamma(l,4l) = 2.91e-3, 6.24e-4, 3.89e-4, 3.42e-4 and Gamma(16,48) = 7.0e-3 reproduced.

## 4. Theorem H
Correct. (i) Orbits: 4 points, three kinds of 2-spheres, one free 3-dimensional orbit, normal Hessian nondegenerate in each case; mass away from O is lambda^(-1/2) (0.233, 0.238, 0.241 at lambda = 20, 80, 320).
(ii) Link term 4 kappa(w_0^2 - w_3^2): correct. (iii) The sign change moves the twist onto plaquettes ALL of whose cells are bad; for a 3-cube in a cell c every such plaquette lies in c, so each component is closed; if some coordinate layer is
missed in every direction the component lies in a ball and H^2(ball, boundary) = 0. So a nontrivial class needs >= n cells. (iv) Twisted chessboard: correct, because the signs s_c reflect to a consistent sign field on the whole torus, which is
removed by a change of variables, indicator included. (v) Densities 1/4, 1/8, 1/16 per site and the order b, kappa, lambda: correct; the bad-plaquette factor is even e^(-b(1-C eps)). D >= 8 log(4/3) = 2.301: correct.
The coarse model is homogeneous, isotropic, and reflection positive in site and link planes. Remarks (b), (c), (d) are marked MODEL or QUOTED and were not proved by me. Integrals (1), (2) of "Exact blocking": correct.

## 5. Elimination table
| Row | Verdict |
|---|---|
| 1 positive loops | H refutes "positive loops => composites go to +-1". For "positive loops AND composites at +-1" H is no counterexample; **A' is** (h = +-1, D >= 1.4). Add it. Not eliminated: composites go to +1 only |
| 2 response to boundary holonomy | **Only partly.** U(1) is a counterexample if the property is meant for all compact groups. For SU(2)-only versions the only entry is T, marked MODEL. The property is not defined in CORE.md. Status should be "not eliminated for SU(2)" |
| 3 flux ratios | A is a genuine counterexample, but inhomogeneous and anisotropic. Repair: **A' at b = 0** is homogeneous and isotropic, all 64 ratios are exactly 1 (no plaquette term) and D(n) >= 1.4 at every even n |
| 4 reflection positivity, twisted boxes | correct through H (site and link planes). T covers site planes only |
| 5 monotonicity of D | correct: refuted as a statement about the class. It is not a sufficient condition by itself in any case |
| 6 monotonicity of ratios | correct (Lemma 2 holds for U(1), Z_2) |
| 7 convexity | correct; sign change of D'' reproduced (+ at beta = 1..8, - at 16, 32, 64; 2D SU(2), n = 4) |
"No candidate survives" is a statement about this list only.

## 6. Own tests (ref_test.log: 20 of 20 as expected, 7 of them planted wrong statements, all refuted)
1. Theorem 2 on a solvable 4D lattice theory with (a)-(c): monopole-free Villain U(1) inside SU(2), Q = F cup F/(4 pi^2). Cell sums, antisymmetrised sums and half-integers exact to 1e-14; every inequality of the proof in 22 cases (n = 2, 4).
   Limit of this test: the model is massless, min D_pi = 38, so it tests the steps, not the size of the constant; there p_m(0) > log 2 too. My first planted statement (p_m >= log 2 also at theta = 0) was therefore not refuted
   by this model (min 1.69); it is refuted by the confining limit form p_m = 0. Planted "odd sector vanishes at theta = 2 pi": refuted.
2. Theorem A: exact D(2), p^Y(4). Planted "no condition on b": refuted (0.080 < 1.4). Planted "integer j only": refuted (0.103 < 0.176).
3. Lemma 2: exact enumeration in 4D, group Q8, boxes (1,1,2,1), (1,1,1,2), (2,1,1,1), five couplings, largest ratio to the bound 0.9999. Planted exponent L+2: refuted (11 of 15).
4. 2D U(1): D_0 = 0.0225, D_pi = 2.0795, P(odd) = 0.497, as in CORE.

## 7. Not covered
Chessboard theorem itself (quoted); masslessness of 4D U(1) (quoted); all MODEL remarks; section 5.3 (FL and its expected value) and 5.4 spin table; the 2D O(3) number; section 7 prior art beyond 2303.10977; values of b_0, kappa_0, lambda_0, beta_0.
Theorem 2 for the full SU(2) theory was checked by proof only, not numerically.
Source: https://ar5iv.labs.arxiv.org/html/2303.10977
