# Referee 2: the one-cell charge of referee1/REPORT.md 1.3 (22 Dec 2026)

Read: referee1/REPORT.md in full; CORE.md sections 0, 1, 3, 4, 6-9. Every step below was redone by hand. PROVED = proof written here, not refereed by a third party.
CHECKED = floating point (charge.c, charge.log). QUOTED = standard theorem.

## 0. Verdict
The construction is correct. No step fails, but two are asserted without the argument that carries them; both are closed in section 2.
**Theorem 2 (whenever Z(pi) != 0) and the Corollary hold for the plain Wilson action at every beta >= 0**, and for every plaquette weight that is a bounded, nonnegative class function (density with respect to Haar measure).
Weights that are not densities (finite subgroups, delta weights) are not covered: the null set of section 3 can then carry mass.
In order of weight:
1. GAP, closed (2.1, 2.2). "Choose the extension measurably on a transversal" has no proof in 1.3, and w_c, q_c and the operator all depend on it. An explicit measurable choice exists.
2. WORDING, harmless. The glued connection is not continuous: only its tangential parts agree across faces, the normal parts jump. The Chern-Weil step needs only the tangential parts (2.3).
3. INCOMPLETE CASE, closed (2.5). In Theorem 2 the sector number Z_m(pi) could vanish, and then p_m is undefined. The bound survives.
4. IMPROVED (2.6). "When Z(pi) != 0" can be dropped for Wilson except at finitely many beta for each box and charge; there P(Q odd) = 1/2 exactly.
5. "Almost every" cannot be improved to "every": 3.3 gives a two-line proof and an example with every plaquette trace positive.

## 1. Step by step
| Step of 1.3 | Verdict |
|---|---|
| 1. Canonical connection on squares | correct. In the centred gauge every edge carries e^(X/4), the four together e^X = H. Off H = -1, X is a smooth function of H and has the same centraliser, so the framed class is unique and gauge covariant. Rotations fix x dy - y dx, reflections change its sign, and log(H^-1) = -log H |
| Gluing on edges | correct. A framed connection on a connected set has no automorphism except 1, so all gluing maps are unique; the condition at a vertex is automatic |
| 2. Extension over cubes | correct; an extension exists because pi_1 SU(2) = 0. The cube shared by c and c' gets the same extension, because it uses only the 12 links of the cube, and the identification with a standard cube is immaterial by the 48-fold equivariance |
| Freeness | correct, on cubes and hypercubes (section 3). Symmetric fields are null |
| Transversal, measurability | true, not proved there; 2.1 and 2.2 |
| 3. w_c mod 1 | correct: two extensions glue to a bundle on S^4. w_(gc)(gU) = det(g) w_c(U) because the boundary connection is equivariant |
| Lift with sign det(g) | correct: a stabiliser {1,-1} has determinant 1, so there is no conflict. No transversal is needed for it (2.2) |
| Small-field clauses | correct and compatible with the equivariant choice: {all plaquettes of c within eps of 1} is invariant under the whole group |
| 4. Twist | correct. s_c exists because dz = 0 on c; two choices differ by a central gauge transformation. (a) for (U,z) -> (sU, z ds): take s_c s. (b): r carries s_c to a valid choice on rc |
| 5. Gluing to SO(3) | correct. The sign ambiguity on each common cube disappears in SO(3); framed SO(3) connections on connected faces have no automorphisms, so all cocycle conditions hold. Valid for n = 2 too: closed cells embed, and c and c+e_0 share two cubes that are treated separately |
| w_2(E) on the (i,j) torus | correct: prod_P z_P = z_ij, since the lift over P has boundary holonomy z_P U_P |
| p_1, w_2, twist | correct. For E = ad V, p_1 = -4 c_2, so sum q_c = -p_1(E)/4. Orientation enters only through the signs in 2(z01z23 - z02z13 + z03z12), which are irrelevant mod 4. Short proof of p_1 = P(w_2) mod 4 on T^4 in 2.4 |
| Hermitian T, every axis | correct (2.5), bounded, Hilbert-Schmidt |

## 2. The missing arguments. PROVED
**2.1 Cubes.** Let O be the open set in SU(2)^12 where no plaquette is -1. The six square connections, framed at one corner each, depend smoothly on U in O (X = log H is smooth there), and so do the unique gluing maps.
This is a bundle on S^2 x O. Over S^2 x W, W a small ball, it is trivial: trivialise over five squares, then extend a map S^1 x W -> SU(2) to D^2 x W. This gives connection forms A_U(x), smooth on each closed square and continuous in U.
Put E^W(U) = phi(r) A_U on the cone over the boundary, phi = 0 near the centre, phi = 1 at the boundary. This is an extension that is continuous in U. Countably many W_1, W_2, ... cover O.
Gauge equivariance: let H_1,...,H_5 be the loops of a spanning tree at one vertex. On the set [H_1,H_2] != 0 there is a gauge transformation k(U), unique up to the global sign, continuous up to that sign, with U = k(U) U_*,
where U_* has all tree links 1, H_1 = e^(i t sigma_3) with 0 < t < pi, and the off-diagonal part of H_2 along +sigma_1. Put E'(U) = k(U) E^(W_i)(U_*), i the first index with U_* in W_i. The sign acts trivially, and E'(gU) = g E'(U).
Isometries: on the set where the six numbers tr U_P differ, exactly one of the 48 isometries, sigma(U), makes the list (tr (sigma U)_P)_P lexicographically largest. Put E(U) = sigma^-1 E'(sigma U).
Since sigma(tau U) = sigma(U) tau^-1 and sigma(gU) = sigma(U), E is equivariant under both groups. On each of countably many Borel pieces, E is continuous in U.
Take W_1 = {all plaquettes within eps of 1}: tree links 1 make all links, gluing maps and A_U of size C eps, so the curvature of E is at most C eps.
**2.2 Hypercubes.** On each joint piece for the 8 cubes the boundary connection is continuous in U, hence w_c is a continuous map to R/Z there (extend over S^3 x W in the same way, pi_2 SU(2) = 0). So w_c is Borel.
Lift: q_c = the representative of w_c in (-1/2,1/2); if w_c = 1/2, q_c = (1/2) sign h(U), where h(U) = sum_g det(g) tr[(gU)_12(v)(gU)_34(v)], g over the 384 isometries, v a fixed corner. h is gauge invariant, h(gU) = det(g) h(U), real-analytic,
and not zero: constant abelian fluxes a, b in the planes (12), (34) give h = -256 sin a sin b (also summed by machine over the 384 elements). So {h = 0} is null; set q_c = 0 there and on the bad set. This q_c is Borel, bounded by 1/2, invariant and odd, with no transversal.
**2.3 Chern-Weil with jumps.** Let A be smooth on closed cells with equal tangential parts on common faces, and B a smooth connection on the same bundle. On each cell c_2(A) - c_2(B) = d CS(A,B), and the pullback of CS(A,B) to a face uses only the
tangential parts of A and B. The boundary terms cancel in pairs, so the integrals of c_2 (or p_1) agree.
**2.4 p_1 on T^4.** The bundle L + R (L a line bundle with c_1 = sum m_ij dx_i dx_j) has w_2 = m mod 2 and p_1 = c_1^2 = 2(m01m23 - m02m13 + m03m12). Two SO(3) bundles with equal w_2 agree on the 3-skeleton and differ on the 4-cell by
an element of pi_3 SO(3) = pi_3 SU(2) = Z, which changes p_1 by a multiple of 4. So -p_1/4 is in Z + (z01z23+z02z13+z03z12)/2.
**2.5 The operator.** For a slab in direction mu, K(U,U') = int dV w(U,V,U') e^(i pi sum q_c), w real, containing half of the slice plaquettes. The reflection in the MID-plane of the slab maps every hypercube of the slab to itself, exchanges U and U', sends V to V^-1
and has determinant -1. So sum q_c changes sign and K(U',U) = conj K(U,U'). This uses the one-cell property, and holds in all four directions with the same q_c. A static spatial twist is unchanged by the reflection, so T_m is hermitian as well.
q_c is defined off a null set of link fields, so by Fubini K is defined for almost every (U,U'), measurable, and bounded by (sup w)^(number of plaquettes). The slices have finite measure, so T is Hilbert-Schmidt and Tr T^n = int K...K for every n >= 2, which is all
the proof uses (n even). Nothing is evaluated on a null set. Reflection positivity in a SITE plane is Tr T^n = norm(T^(n/2))_HS^2; a field on the plane is an argument of both halves, cubes in the plane carry the same extension from both sides, and no hypercube crosses it.
Centre flips F of U_3 on one plane commute with T and T_m by (a), because ds = 1 on every plaquette of the slab; F inserted in the trace is the (03) twist, again by (a).
Vanishing cases of Theorem 2: Z_m is >= 0 (even n), <= Z, and Z_m >= (2e^(-P_1) - 1) Z in the doubled box. If T_m = 0 then 2e^(-P_1) <= 1, so P_1 >= log 2 and D >= 4 log 2 > 4 log(4/3).
**2.6 Z(pi) for Wilson.** Fix the box and a charge with abs(q_c) <= C eps^2 when all plaquettes of c are within eps of 1 (true for 2.1-2.2). For slices U, U' near 1 every maximiser of the weight over V has all plaquettes near 1, so the phase is near 1 there and
K_beta(U,U') != 0 for beta >= beta_1, uniformly near (1,1). For almost every (U,U'), K_beta(U,U') is entire in beta. If T_beta = 0 on a sequence with a finite limit point, then K_beta(U,U') = 0 for all beta, for almost every (U,U'): contradiction. So T_beta = 0
for at most finitely many beta. For those, all boxes built with this T have Z(pi) = 0, and going through the sides one at a time Z(pi) = 0 on the box (2n)^4, so P(Q odd) = 1/2 there.

## 3. Freeness and the singular set
**3.1** An isometry of a cube (hypercube) that maps every 2-face to itself is the identity. So a nontrivial isometry g moves some P, and a stabiliser containing g forces tr U_P = tr U_(gP), a proper real-analytic condition, hence null. This covers every symmetric field, whatever
gauge transformation accompanies g. Three classes of null sets are removed: a plaquette z_P U_P = -1; equal traces; commuting H_1, H_2.
**3.2** Stabilisers larger than the centre inside the gauge group occur only for reducible fields (all loops in one U(1)): codimension 8 in the 12 links of a cube, 32 in the 32 links of a hypercube.
**3.3 The singular set is not empty, and no charge with (a), (b), (c) exists for every field.** Take a static field, V = 1, any odd total twist with the temporal part in one slab. The reflection in the mid-plane of that slab fixes (U,z), so (b) gives Q = 0, while (c) gives
Q in Z + 1/2. (There z_P U_P = -U_P U_P^-1 = -1 on the twisted temporal plaquettes: the excluded set, as it must be.) A second example has no plaquette near -1: U = 1 on both slices of a slab, V_x = i xhat.sigma at the corners x of the cube.
The mid-plane reflection gives V -> -V, a central gauge transformation of one slice, so (a), (b) force q_c = 0 there. All plaquettes have tr U_P/2 >= 1/3. With the flat extension on the two spatial cubes and geodesic V (values in the equator of S^3) on the side cubes,
V fills half of S^3 and w_c = 1/2. So no odd lift of w_c exists at this field, and near it the lift takes values near +1/2 and near -1/2: q_c is discontinuous there. CHECKED: abs(q_c) = 0.400, 0.453, 0.473, 0.483 at N = 4, 6, 8, 10, about 1/2 - 1.7/N^2.
It is harmless for Theorem 2, which uses no continuity.

## 4. Numerical test of the full SU(2) construction (CHECKED)
charge.c, 2^4 torus, Haar random links (beta = 0, smallest tr z_P U_P/2 between -0.91 and -0.98). Each cell is refined N times: canonical connection on squares, on cubes the Yang-Mills minimiser with fixed boundary (an equivariant choice when it is unique; best of 3 random starts),
any cooled extension in hypercubes, one-cell curvature sums.
| Test | Result |
|---|---|
| (c), even twists 0, (03), (01)(02)(13)(23) | Q = -1.0135, -0.9999, 0.0000 after extrapolation from N = 5, 7, 9 |
| (c), odd twists (02)(13), (01)(23), all six | Q = 0.5000, -1.4999, 1.4999. Planted "Q integer": refuted |
| gauge invariance mod 1; w odd under reflections of axes 0 and 2 and under the swap of axes 1, 3 (each cell; swap untwisted only) | largest error 8e-5. Planted "w even": refuted (0.45, 0.49) |
| (U,z) -> (sU, z ds) | error below 1e-5. Planted "z not moved": refuted (0.46) |
| links outside the cell redrawn | w_c unchanged; the other cells move by 0.24 on average |
With a single random start for cubes and hypercubes some cells disagreed (up to 0.3 at N = 4). Those runs were not kept. I read them as other integer sectors with a coarse-grid error, and as other local minima on cubes; more starts removed them. This is the reason a rule for the choice
is needed. The value -1.0135 is the worst extrapolation; I did not trace its cause. The numerics test the steps, they are not part of the proof.
Re-run: clang -O3 -ffast-math -o charge charge.c -lm; R3=3 R4=8 ./charge 1 SEED 500 TWIST; R3=3 R4=8 ./charge 2 SEED 900 5 TWIST; ./charge 3 SEED 300 N EPS. TWIST = bits 01,02,03,12,13,23. One to two minutes each on the loaded machine.

## 5. What is not claimed
- The charge is not unique on rough fields. For Wilson "Q is odd with probability >= 0.341" is true for each charge with (a)-(c), and the event depends on the charge. "Same perturbation theory as theta = 0" needs the small-field clause of 2.1.
- Link-plane reflection positivity at theta = pi (T >= 0) is untouched: T is hermitian, not shown positive.
- I re-derived the use of the charge in Theorem 2 and the Corollary, including the constants 4 log(4/3) and 0.341. I did not re-check Theorems A, A', H, T or the elimination table, and I did not open Luescher 1982 or arXiv 2303.10977.
- Suggested wording for CORE.md section 9, item 1: "bounded nonnegative class-function weight, almost every field, measurable by referee2/REPORT.md 2.1-2.2".
