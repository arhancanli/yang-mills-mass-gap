# CURVATURE: the mass gap through the geometry of the space of gauge orbits

Lane orbit-curvature, 22 Dec 2026 (+04). PROVED = full argument here, NOT REFEREED. QUOTED = theorem of others. CHECKED = floating point (check_curvature.log). COMPUTED = formal one-loop perturbation theory. MODEL = not proved. OPEN.
No novelty claimed. **The mass gap is not proved here.** Everything concerns the Hamiltonian lattice theory (continuous time, spatial lattice of spacing 1); the step to the isotropic Wilson lattice of ../ladder is not made (section 7).

## 0. Verdict
1. **The curvature is known exactly and is pinched (Theorem 1, PROVED).** For SU(2) on a 3D lattice the curvature that enters the gap estimate is 1/2 + Q, with Q given by the covariant Green function and 0.2 <= Q (every irreducible field, links with free ends) and Q <= 0.678 (frozen boundary). U(1): both are 0.
2. **It has the wrong units to be the gap.** It is a number of order 1 in lattice units, so it adds about g^2/a to the mass, while the gap wanted is e^(-10.77/g^2)/a. So the vacuum must cancel it: in the lowest excited state -log psi_0^2 is concave on average, by at least 0.7 - 2 gap/g^2 (Theorem 2, PROVED).
3. **A pointwise Bakry-Emery bound is impossible at weak coupling**, uniformly in the volume (Theorem 3, PROVED, frozen boundary): the infimum tends to -infinity as g -> 0.
4. **Averaged criterion with one weight per link (Theorem 4, PROVED).** It works on one plaquette at every coupling tested, where the pointwise one fails (CHECKED).
5. **One loop (COMPUTED).** Q itself does not add up to a logarithm: scale l contributes 1/l. Weighted by the size of the vacuum fluctuations the orbit curvature gives +12 of the 11 = 12 - 1 of asymptotic freedom, with the right sign; the -1 comes from the moving zero-point frequencies. For O(4) spins the same formula gives the whole coefficient.
6. **Missing: inequality (K) of section 6**, a lower bound for the averaged Hessian of -log psi_0. It is equivalent to the gap. Curvature alone cannot give it, since Theorem 1 does not see the potential.

## 1. Intuition
A gauge-invariant function f has gradient X = grad f orthogonal to the orbits, but its Hessian still has components along the orbits, because the orbits turn. These forced components are the extra curvature. They are commutators [X,.] seen through (D*D)^(-1), so they vanish for U(1).
Extremal examples: the flat field maximises the bound for S; reducible fields make Q infinite; in 1+1 dimensions the Green function grows with the length and the curvature IS the string tension.
Which hypothesis does the work: non-commutativity for the curvature; the potential, only through psi_0, for everything else.
Units: a = 1, metric with -Lap = j(j+1) on each link, Q and Hess(-log psi_0^2) are numbers, gap(H) = (g^2/2) x (gap of the diffusion L). Limit: a constant that is the same for every potential cannot decide between a gap and no gap.
Toolbox: Bochner, O'Neill, diamagnetic inequality, maximum principle, ground-state transform.

## 2. Exact curvature
**Set-up.** M = SU(2)^E, links l = (x,y), U_l -> g_x U_l g_y^(-1). Tangent vectors X = (X_l), X_l in su(2), right-trivialised, orthonormal basis [T_a,T_b] = eps_abc T_c; each group is a 3-sphere of radius 2 with Ric = 1/2 (general group: C_A/4).
H = (g^2/2) sum_l (-Lap_l) + (2/g^2) sum_p h_p, h_p = 2 - tr U_p. psi_0 = e^(-phi) the vacuum, F = 2 phi, dnu = psi_0^2 dHaar, L = -Lap + grad F . grad = (2/g^2) psi_0^(-1)(H - E_0) psi_0. lambda_1 = (2/g^2) gap(H) on gauge-invariant functions.
R_l = Ad U_l. (D xi)_l = xi_x - R_l xi_y (infinitesimal gauge transformation); (M xi)_l = (xi_x + R_l xi_y)/2 (average). G = (D*D)^(-1), the covariant lattice Green function. Horizontal: D*X = 0. C(X,Y) = M*[X,Y], [X,Y]_l = [X_l,Y_l]. P_v = D G D*, P_h = 1 - P_v.
   S(X) = sum_e <C(X,e), G C(X,e)>  (e over an orthonormal basis of TM);   **Q(X) = 2 S(X) - sum_(e vertical) <C(X,e), G C(X,e)>.**

**Lemma 1. PROVED.** Let D have trivial kernel at A. (i) For gauge-invariant f and X = grad f: |P_v Hess f|^2 = S(X), and |Hess f|^2 - |P_h Hess f P_h|^2 = Q(X).
(ii) Weighted Ricci tensor of the orbit space, v = volume of the orbit: Ric_B - Hess log v = 1/2 |X|^2 + Q(X). This, not Ric_B, belongs to the kinetic operator on gauge-invariant functions.
(iii) Plain Ricci tensor: Ric_B(X,X) = (1/4) sum_(e horizontal) |[X,e]|^2 + 3 sum_(e horizontal) <C(X,e), G C(X,e)>.
Proof. xi* = D xi is a Killing field. From <X, xi*> = 0: Hess f(xi*,Y) = -<X, nabla_Y xi*>. On a group with bi-invariant metric nabla_Y(xi U) = +-(1/2)[xi,Y] and nabla_Y(U eta) = -+(1/2)[R eta,Y], so nabla_Y xi* = +-[M xi, Y] and |Hess f(xi*,Y)| = |<xi, C(X,Y)>|.
Take xi_j with <xi_j, D*D xi_k> = delta_jk and sum: sum_j <xi_j, C>^2 = <C, G C>. This gives (i). (ii): 2|A_X|^2 + |T X|^2 in O'Neill's notation is Q; Besse, Einstein Manifolds, (9.36c), and trace of the second fundamental form = -grad log v (QUOTED). (iii): O'Neill with |A_X Y|^2 = <C, G C> and sectional term (1/4)|[X,Y]|^2. QED
CHECKED: (i) by finite differences on two graphs; (ii), (iii) against the metric in the coordinates (tr U, tr V, tr UV), 1e-14; cycles against the exact 2/sin^2.

**Theorem 1 (pinching). PROVED.** SU(2), cubic lattice in d dimensions, period >= 3 if periodic.
(a) S(X) <= Q(X) <= 2 S(X), and S is a sum over links: S(X) = sum_l ( |X_l|^2 tr K_l - <X_l, K_l X_l> ), K_l = (M G M*)_ll, a 3x3 matrix.
(b) Lower bound, every field with D injective, X supported on links whose two ends are free: **S(X) >= |X|^2/(2d-1)**; d = 3: 0.2.
(c) Upper bound, gauge transformations frozen to 1 on the boundary of the box, d = 3: **S(X) <= (G_0(0) + G_0(1)) |X|^2 = 0.3388 |X|^2, so Q <= 0.6776 |X|^2**; G_0 = Green function of Z^3, G_0(0) = 0.252731, G_0(1) = G_0(0) - 1/6.
(d) Scales. G = int_0^infinity e^(-t D*D) dt. The part t >= l^2, l >= 1, of S is at most 0.12 |X|^2 / l, at every field (d = 3, frozen boundary).
Proof. (a) The subtracted sum lies between 0 and S; the trace over e on link l gives K_l. (b) For a unit u put v = M*(u delta_l): |v|^2 = 1/2. D v vanishes on l and has size 1/2 on the 2(2d-1) other links at its ends, so <v, D*D v> = (2d-1)/2. Cauchy-Schwarz: <v,Gv> >= |v|^4/<v,D*Dv> = 1/(2(2d-1)). The trace on u orthogonal to X_l doubles it.
(c) D*D = 6 - (orthogonal hopping), so |G v| <= G_0 |v| sitewise (diamagnetic inequality, Neumann series), Dirichlet <= Z^3; hence K_l <= (G_0(0) + G_0(1))/2. (d) Same with the heat kernel, p_t(0,0) <= 1.31 (4 pi t)^(-3/2) for t >= 1. QED
CHECKED on a 7^3 box: S per link in [0.218, 0.290]; 4^3 torus, all gauge transformations: Q in 0.46..0.63.

| Regime | Behaviour |
|---|---|
| flat field | S per link largest allowed; Q finite, 0.34 to 0.68 in the interior |
| near a reducible field (full gauge group) | Q grows like distance^(-2): 3.33, 11.8, 45.8 at 0.04, 0.02, 0.01 (CHECKED). Repulsive, helps the bound, but such fields are rare |
| ultraviolet | dominated by the lattice scale: a linear divergence, g^2/a in mass units |
| long distance | nothing piles up: (d) |
| d = 1 (a cycle of N links) | Q + 1/2 term = N/(2 sin^2 theta): grows like N; the bound gives N/2, with the dimension factor 3/2 exactly the true 3N/4 |
| d = 2 | K_l grows like (1/2 pi) log N at the flat field: (g^2/2) 2S = (g^2 C_A/2 pi) log N, the combination of Karabali-Nair times a logarithm (MODEL, not a derivation) |

**Comparison with the gap wanted.** (g^2/2)(1/2 + Q) is between 0.35 g^2 and 0.59 g^2 in units 1/a. Asymptotic freedom asks for e^(-10.77/g^2)/a.

**Theorem 2 (the vacuum must cancel the curvature). PROVED.** Torus, period >= 3, full gauge group, any smooth gauge-invariant potential. Let f = psi_1/psi_0, X = grad f. Then
   int Hess F(X,X) dnu <= (2 gap(H)/g^2 - 0.7) int |X|^2 dnu.
Proof. Bochner on M: int (Lf)^2 = int ( |Hess f|^2 + (1/2)|X|^2 + Hess F(X,X) ) dnu. The left side is lambda_1 int |X|^2; |Hess f|^2 >= Q(X) >= 0.2 |X|^2 off the reducible fields, a null set. QED
So whenever gap(H) < 0.35 g^2 the vacuum is not log-concave, and the curvature is cancelled, not used.

## 3. The Hessian of -log psi_0
| Regime | Status |
|---|---|
| any coupling, first derivative | **|grad_l phi| <= 4 sup|grad_l V|/g^2 <= 32/g^4, uniformly in the volume. PROVED**: at the maximum of w = |grad_l phi|^2 the equation for phi gives (g^2/2) w <= 2 |grad_l V| sqrt(w), the 1/2 being the Ricci curvature of the link |
| strong coupling | leading term phi = -(4/(3 g^4)) sum tr U_p, Hessian O(g^(-4)), so 1/2 + Q wins (MODEL here; for the Euclidean measure Shen-Zhu-Zhu, QUOTED) |
| free limit | Hess F = (2/g^2)|k| on transverse modes, no curvature: gap = lowest |k|, 0 in infinite volume |
| convexity by parabolic flow | d_t S = (g^2/2)[Lap_L S - 2 S^2 - 2 nabla_(grad phi) S - 2 R(., grad phi, grad phi, .)] + Hess V. Positive curvature enters with the BAD sign, and O'Neill enlarges R. At weak coupling this term is of order 1/g^2, against g^2 for the gain in Ricci |
| pointwise bound, weak coupling | impossible, Theorem 3 |

**Theorem 3. PROVED.** 3D box, open, any size >= 2, SU(2), H as above, gauge transformations frozen on the boundary. If 1/2|X|^2 + Q(X) + Hess F(X,X) >= -K |X|^2 at all fields and all horizontal X, then for g <= 1
   **K >= (1/79) [ log(1/g^2) - 93 - log(12 + 3 log(1/g^2)) ].**
Proof. (1) *A horizontal closed geodesic on four links.* Given A and a plaquette p, let X run around p, parallel transported, |X_l| = 1, along the axis n of the holonomy U_p. What flows in at a corner flows out, so D*X = 0. The curve U_l -> e^(tX_l) U_l is a horizontal geodesic, closed with period 4 pi, |X|^2 = 4, and the angle of U_p (tr U_p = 2 cos theta) moves as theta + 2t.
(2) Along it F'' = Hess F(X,X) >= -4(1.178 + K) by Theorem 1 (c). A function of period 4 pi with this bound oscillates by at most 4(1.178+K)(2 pi)^2/2 <= 93.1 + 79 K.
(3) On the double cover {(A,n)} the flow maps Haar measure to Haar measure times sin^2(theta - 2t)/sin^2(theta): the partial products W_k = U_1..U_k go to e^(ktn) W_k. So nu, conditioned on a flow line, has density psi_0^2 sin^2(theta) dt, and <h_p> >= 2 e^(-93.1 - 79K), as h = 2 - 2 cos theta has mean 2 under sin^2.
(4) Trial state exp(-(1/2g^2) sum h_p): kinetic part <= (3/4)|P| (Lap h_p = 3 tr U_p <= 6), potential part from convexity of log Z(beta), beta = 1/g^2, and Z(beta) >= e^(-4|P|)(0.0243 beta^(-3/2))^|E|, |E| <= 2|P|. So E_0 <= |P|(47 + 12 log(1/g^2)), and the mean of <h_p> is <= g^2 (24 + 6 log(1/g^2)). Combine. QED
CHECKED: (3) by Monte Carlo. One plaquette with one frozen site: infimum 1.92, 1.65, 0.46, -5.6, -33.5 at g^2 = 8, 4, 2, 1, 0.5.
Scope: with all gauge transformations allowed, Q can be large near reducible fields and step (2) needs a bound on G there; not done.

**Theorem 4 (averaged criterion). PROVED.** Let w_l > 0 (one per link) be smooth and gauge invariant. If at almost every field and for all horizontal X
   **1/2 |X|^2 + S(X) + Hess F(X,X) + sum_l (L w_l / w_l) |X_l|^2 >= mu |X|^2,**   (W)
then gap(H) >= (g^2/2) mu. In particular lambda_1 >= inf spec(L + kappa), kappa(A) = least value of 1/2 + S + Hess F on unit horizontal X. On the smooth quotient (frozen gauge) S may be replaced by Q in this last form.
Proof. X = grad f. By Lemma 1, |Hess f|^2 = S(X) + sum_(i horizontal) |nabla_i X|^2, and TM is the parallel sum of the TG_l, so the last sum splits over l. Put X_l = w_l Y_l. As grad w_l is horizontal,
   int sum_i |nabla_i X_l|^2 dnu >= int ( w_l grad w_l . grad |Y_l|^2 + |grad w_l|^2 |Y_l|^2 ) dnu = int ( L(w_l^2/2) + |grad w_l|^2 ) |Y_l|^2 dnu = int (L w_l/w_l) |X_l|^2 dnu,
because L(w^2/2) = w L w - |grad w|^2. Insert in Bochner: lambda_1 int |X|^2 >= mu int |X|^2. For the scalar form use |nabla X| >= |grad |X||. QED
The weights are the trial metric. On average they never help: int (Lw/w) dnu = -int |grad w|^2/w^2 dnu. They move curvature from common fields to rare ones. This is the device of weighted (intertwining) Brascamp-Lieb bounds (Arnaudon, Bonnefont, Joulin; from memory, not opened).
CHECKED, one plaquette: scalar form 2.00, 2.02, 2.22, 3.86, 7.95 against the true 3.00, 3.01, 3.18, 4.50, 8.33 at g^2 = 8, 4, 2, 1, 0.5. The one-parameter family w = exp(alpha h) is not enough below g^2 = 1.
In a large volume the scalar form is useless: kappa(A) is the worst value over all places, and a typical field has a bad place somewhere (MODEL). One weight per link avoids this.

## 4. Scale by scale, one loop
By Theorem 1 (d) the range l to 2l of the Green function contributes O(1/l) to Q. The sum over scales is a geometric series dominated by the lattice, not a logarithm. In mass units scale l gives at most 0.12 g^2/l, to be compared with a photon energy 2 pi/l: small until the coupling at scale l is of order 1.
**Where the logarithm sits (COMPUTED).** Slow motion along a horizontal geodesic with velocity X, fast transverse fluctuations y. In coordinates parallel along the geodesic (Fermi), g_XX = |X|^2 - R_B(X,y,y,X), and in the continuum R_B = 3 <C(X,y), G C(X,y)>. With <y y> = g^2/(2|q|), Green function 1/q^2 and polarisation average 2/3:
   change of 1/g^2 = -3 C_A (2/3) int d^3q/((2 pi)^3 2|q|^3) = **-12 x C_A/(24 pi^2) x log l.**
The fast frequencies |q - X| move with X; second-order response of an oscillator, (d omega)^2/(8 omega^3), two polarisations: **+1 x C_A/(24 pi^2) x log l.** Sum -11, the known coefficient (QUOTED; 12 - 1 is the usual split into Coulomb antiscreening and transverse gluons). I rely on that agreement for the completeness of the list of terms.
CHECKED by lattice momentum sums: 11.998, 1.0000, difference 10.998. Control: O(N) spins, y in the sphere, frequencies do not move: Ricci x <y y> = (N-2)/(2 pi) log l, all of asymptotic freedom (2.00000 for N = 4).
So the curvature does accumulate to the logarithm, with the right sign, but as the running of the kinetic metric. That tells at which scale the coupling becomes of order 1. It is not a mass, and a one-loop statement says nothing on whether there is a gap. A multiscale Bakry-Emery bound (Bauerschmidt-Bodineau-Dagallier, Theorem 3.6, read through a page tool) needs the Hessian bound at every scale for all fields; Theorem 3 shows the unblocked version of that hypothesis fails.

## 5. Filters
| Theory | What the statements above say |
|---|---|
| U(1) | Ric = Q = 0, C_A = 0. (W) reduces to the Hessian of the photon vacuum: no gap, as it must be |
| Any other potential, same kinetic term: patterned couplings (CORE Theorem A, spatial pattern), weight ((1+s)/2)^P | Theorems 1, 2, 4 and the gradient estimate hold word for word. **So no argument that uses only the curvature can be right.** Theorem 3 uses only that the potential forces small plaquette angles |
| Double well -lam (tr U)^2, one plaquette | curvature >= 2, gap 1.50, 0.21, 5.8e-4, 1.8e-7 at lam = 0, 2, 8, 20 (CHECKED): the bound without Hess F would be 1 |
| Adjoint Higgs (group-valued field on sites) | D gains rows, the lower constant for links drops from 0.2 to 1/9 and stays positive, while a massless Coulomb phase is possible (QUOTED/MODEL). (W) can fail only through Hess F |
| Large P, uniform from strong coupling | (W) is not claimed at any coupling from strong-coupling data; at a transition Hess F must violate it. Hamiltonian form of the transition: MODEL |
| theta = pi | not seen by curvature or by section 4 |
Planted wrong statements, all rejected: Ric_B in place of the weighted tensor; lower constant 0.4; upper constant 0.2; flow preserves Haar measure; pointwise bound >= 0 at all couplings; gap from curvature alone; factor 1/3 (normal instead of Fermi coordinates) in section 4.

## 6. The single missing inequality
**(K), OPEN.** There are c, C, g_1 > 0 such that for g <= g_1, all tori of period >= N(g), all gauge-invariant f, X = grad f:
   **int [ |P_h Hess f|^2 + S(X) + 1/2 |X|^2 + Hess(-log psi_0^2)(X,X) ] dnu >= (2c/g^2) e^(-C/g^2) int |X|^2 dnu.**
By Bochner and Lemma 1 the left side is int (Lf)^2, so (K) is EQUIVALENT to gap(H) >= c e^(-C/g^2) uniformly in the volume. Asymptotic freedom predicts C = 10.77. The first three terms are at least 0.7 int |X|^2; the whole content is that the vacuum's average concavity along gradient fields stops just short of eating them, with relative precision e^(-C/g^2).
**Sufficient and local: (W)** with weights w_l that depend on the field near l. It is stronger than the gap, not equivalent to it. Next attacks, in order:
1. (W) for 2 and 3 plaquettes, weights solved numerically: does the weight for link l stay local as plaquettes are added?
2. (W) after blocking to the scale where the coupling is of order 1, with kinetic metric renormalised by section 4. Only there are curvature and photon energy of the same size. What is needed is a Hessian bound for the blocked vacuum on typical fields.
3. Theorem 3 for the full gauge group: a bound on the average of G(x,x) over nu.

## 7. Self-review
- Theorem 1 (c), (d) and Theorem 3 need frozen gauge transformations on the boundary; Theorem 1 (b), 2 and 4 do not. Links with a frozen end have smaller lower constants.
- Section 4 is formal: the vanishing of other logarithms is inferred from the known total. Section 2, d = 2, is only a comparison of constants.
- (K) concerns the Hamiltonian lattice. The box test of ../paper needs traces on the isotropic lattice; a gap bound alone does not imply it (PAPER, remark "Length bound").
- The constant 93 makes Theorem 3 effective only for extremely small g; the one-plaquette numbers show the true onset near g^2 = 1.
- ../gap-routes 2.6 called the pointwise bound false at large beta (MODEL). Theorem 3 proves the Hamiltonian analogue, for the vacuum measure and frozen boundary.

## 8. Prior art
Opened, relevant passages read: Moncrief, Marini, Maitra, [arXiv:1809.06318](https://arxiv.org/abs/1809.06318): Bakry-Emery bound for the gap; the Hessian term is expected there to complement the positivity of the Ricci tensor, and "the actual form of such a regulated Ricci tensor seems still to be unknown". On the lattice Theorems 2 and 3 show that the Hessian term cancels it instead. Laufer, Orland, [arXiv:1203.5134](https://arxiv.org/abs/1203.5134): lattice SU(2) orbit metric and Laplacian, curvature "at least in principle". Nair, [arXiv:2608.10133](https://arxiv.org/abs/2608.10133): 2+1 dimensions, outline, lambda(lambda - m) >= 0 for the kinetic term; it says that regularisation prevents a general proof along the Ricci and Bakry-Emery lines. Bauerschmidt, Bodineau, Dagallier, [arXiv:2307.07619](https://arxiv.org/abs/2307.07619). Atanasov, [arXiv:2611.31309](https://arxiv.org/abs/2611.31309): related title, proves no gap by its own statement.
Search summaries only: Mondal, JHEP 12 (2023) 191; Orland, [hep-th/9607134](https://arxiv.org/abs/hep-th/9607134); Karabali, Kim, Nair, [hep-th/9804132](https://arxiv.org/abs/hep-th/9804132). Shen-Zhu-Zhu as in ../gap-routes 2.6. From memory: Singer; Babelon-Viallet; O'Neill; Besse; Lott.
A lattice formula like Lemma 1 may well be in the literature; one search did not find it.

## 9. Files
check_curvature.py, check_curvature.log (about 1 minute, one process). Nothing running, nothing committed.

## 10. Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md). This replaces the earlier text where they differ.
Referee 1 (internal AI): no false theorem. Lemma 1 and Theorems 1 to 4 certified with their constants, with these changes.
1. **Theorem 3, stronger and with a short proof (found by the referee, re-derived by hand by the coordinator).** Hypotheses as printed. Then for every g > 0, uniformly in the volume, **K >= 8/(3 g^4) - 1.178.**
   Proof. Let A* have links +-1 and U_p = -1 for every plaquette (signs 1, (-1)^(x_1), (-1)^(x_1+x_2)). Constant conjugations fix psi_0 and A*, so grad phi(A*) = 0. The equation (g^2/2)(Lap phi - |grad phi|^2) + V = E_0 gives trace Hess F = (4/g^2)(E_0 - V(A*)), with V(A*) = 8|P|/g^2 and, from the constant trial state, E_0 <= 4|P|/g^2.
   So the trace is <= -16|P|/g^4. At A* Hess F vanishes on vertical directions, and there are at most 3|E| <= 6|P| horizontal ones, so Hess F(X,X) <= -8/(3 g^4) for some unit horizontal X, while 1/2 + Q <= 1.178. QED
   This field is very rare: nothing is said about typical fields. In the older proof 93 should be 93.1 before the factor 2 lost in step (4) is recovered.
2. **Theorem 2** is for d = 2, 3 (the constant is 1/2 + 1/(2d-1)). The cancellation is proved **only where gap(H) < 0.35 g^2**; the title, section 0 item 2 and section 8 must be read with this condition.
3. **(K)** is equivalent to a gap of the lattice theory, on gauge-invariant functions and for period >= N(g), with *some* exponent C. For a mass gap in the continuum limit one needs C = 10.77 and the two-loop power of g.
4. **U(1) row of section 5:** "no gap, as it must be" is for weak coupling. At strong coupling the compact theory has a gap that (W) misses (at g = infinity (W) forces mu <= 0, while lambda_1 = 4). So (W) implies a gap but is not equivalent to one for U(1); no converse is known for SU(2).
5. A necessary condition for (W): for EVERY horizontal vector field X, int [1/2|X|^2 + S(X) + Hess F(X,X) + sum_l |grad |X_l||^2] dnu >= mu int |X|^2 dnu. One trial field can refute (W).
6. Row d = 1 after Theorem 1: every field is reducible there; G is the inverse of D*D on the complement of the kernel. Section 5: read "action ((1+s)/2)^P", not weight; the gradient estimate for other potentials is 4 sup|grad_l V|/g^2. Theorem 4, last sentence: S may be replaced by Q with or without frozen gauge. Section 4: that no other one-loop terms contribute is inferred from the known total.
