# CORE: step C, what can and cannot force the box test

Lane core, 22 Dec 2026. Status words: PROVED = full proof written here, NOT REFEREED. QUOTED = theorem of others, from memory unless a file is named.
CHECKED = floating point only. MODEL = not proved. No novelty is claimed; prior art in section 7.
Conventions: SU(2); weight exp((beta/2) sum tr U_p); tr is the trace in C^2; D(n) = 16 log Z(n^4) - log Z((2n)^4); p_i = 2 log Z - log Z(side i doubled);
Z_z = partition function with 't Hooft twist z in H^2(T^4;Z_2); boxes have even sides.

## 0. Verdict

1. The kappa -> infinity argument (generic class, U(1)) is wrong; the lemma of weak-end/CONSTANTS.md 6.1 is correct. But the action discussed there still
   fails the test at EVERY even size for kappa >= kappa_0(b): the global symmetry h -> -h breaks (Theorem A').
2. The uniform statement over plaquette-only actions with strengths in [0,b] is FALSE (Theorem A): a period-2 pattern with strengths 0 and b on Z^4.
3. Positive Wilson loops do NOT exclude Higgs phases (Theorem H): with positive loops only, SU(2) breaks to Z_2 and the test fails at every even
   coarse size. The cone of positive loop actions is also not preserved by exact blocking (section 2.4). So the proposed property P is eliminated.
4. A second, independent filter (Theorem 2): at theta = pi the homogeneous isotropic theory has the same perturbation theory, the same symmetries and
   reflection positivity, and D >= 4 log(4/3) = 1.15 at every even size and every coupling. Consequence at theta = 0: if D(n) <= 2^-13, then the
   topological charge is ODD with probability >= 0.34 in the box of side 2n.
5. No candidate property survives all four requirements. What survives is a first lemma: on a torus with one small twisted 2-torus the test, taken in each
   electric-flux sector, passes at weak coupling. Lattice version proved (Theorem T); continuum version = FIRST LEMMA (section 5.3).

## 1. Intuition

The test says "one state on the torus, all winding sectors included". Three things make it fail: a second vacuum, a topological sector whose flux costs a
fixed amount, a massless particle. Positive couplings only say that the trivial field maximises the weight. Entropy decides between the maxima, and entropy
can be programmed: a loop wound four times, tr h^4, has the maxima h = 1, -1 (points) and h^2 = -1 (a 2-sphere); the sphere wins. So positivity of
couplings is no protection. At weak coupling every local quantity is blind to theta, but the test is not: any proof must use positivity of the
measure in a way that sees the parity of the topological charge.

## 2. The obstacle

### 2.1 Referee note on the lemma of weak-end/CONSTANTS.md 6.1: correct
Upper bound: given h, the factors of different links are independent, n.R_U n' is uniform on [-1,1], and 2 kappa sin(theta) sin(theta') >= 2 kappa sin^2(eps), so each
link gives <= 1/(4 kappa sin^2 eps). Lower bound: volumes (c kappa^(-3/2))^V and (c b^(-3/2))^(4V), all deficits O(1). Ratio (C b^6 kappa^(-5/2))^V. No gap.
Two limits of the lemma: it treats the event that ALL sites are generic, so it does not bound one generic site; and it does not see that h -> -h is an exact
global symmetry of that action. The remark after it ("expected phase is SU(2) with a massive adjoint scalar") is incomplete: there are two such vacua.
The sentence "with all couplings positive, the U(1) example gives nothing" has to be replaced by Theorems A' and H.

### 2.2 Tools
**Lemma 1 (fluxes).** Let the transfer operator be hermitian and n even. D = 8 P_0 + 4 P_1 + 2 P_2 + P_3 with P_k = p at the box with k sides already doubled,
all P_k >= 0. For a twist z that contains one plane (i,j) only: |Z_z|/Z >= 2 e^(-p_i) - 1.
Proof. Telescoping. Z_z = Tr(C T_i^n), C unitary, commuting with T_i. Let q_k = |lambda_k|^n / Z. Then max q >= sum q^2 = e^(-p_i), and
|sum c_k q_k| >= 2 max q - 1. QED  So the test forces every single-plane flux ratio to 1. [For theta = 0 the ratio is also <= 1.]

**Chessboard (QUOTED, Froehlich-Israel-Lieb-Simon).** If all interactions sit inside unit cells and are reflection symmetric, then for cell functions f_c >= 0 on the torus of
even side: int prod_c f_c <= prod_c ( int prod_c' f_c^refl )^(1/|cells|). It needs only a product a priori measure. z(E) := (Z[E in all cells]/Z)^(1/|cells|)
is subadditive in E.

### 2.3 Theorem A (plaquette-only, strengths 0 and b). PROVED
Pattern: sites (x,u), x in Z^2, u in Z^2. A plaquette has strength b if it is (edge e in x-directions 1,2) x (edge f of a square w+{0,1}^2, w in 2Z^2, in
u-directions 3,4). All others have strength 0. Period 1 in directions 1,2 and 2 in directions 3,4.
**There is b_0 such that for b >= b_0 and every even n: D(n) >= 0.35 n^2; the plaquette traces at strength-0 plaquettes {x} x square have long-range order; and
Z_z = Z for ALL 64 twists z.**
Proof. (i) Different squares w decouple: Z(n^4) = Y_n^(n^2/4). Integrating the links of directions 1,2 (each lies in exactly two active plaquettes, on one tube)
gives a 2D model for the holonomies H_x of the squares, H_x Haar: Y_n = int prod dH_x prod_<xy> K(H_x,H_y), K = sum_j (u_j)^4 chi_j(H) chi_j(H'), u_j = I_{2j+1}(b)/I_1(b).
Hence D(n) = n^2 (4 log Y_n - log Y_2n) >= 2 n^2 p^Y(n).
(ii) K(H,H') = int dV F(H V H'^-1 V^-1), F the normalised 4-fold convolution, c b^(3/2) 1{angle <= C b^(-1/2)} <= F <= C b^(3/2) exp(-c b angle^2). As
(1/2) tr(H V H'^-1 V^-1) = cos(t-t') - sin t sin t' (1-v) with v uniform on [-1,1]:  K <= C b^(3/2) e^(-c b (1-cos(t-t'))) min(1, 1/(c b sin t sin t')).
Also K >= c b^(3/2) if t,t' <= b^(-1/2), int K dH' = 1, and int K(H,H) dH <= C b^(1/2).
(iii) Label a site + if t < d, - if t > pi-d, else B. Lower bound: Z >= (c b^3 b^(-3/2))^V. If a pattern has a B corner, use rows as a Markov chain (cost
(C b^(1/2))^(1/n) <= C b^(1/4) per site) and sup bounds on columns; half of the column edges touch a B site, where K <= C_d b^(1/2). So z <= C b^(1/4 + 3/4 + 1/4 - 3/2)
= C b^(-1/4). If it has + and - corners but no B, half of the edges of one direction carry e^(-cb). So z(bad cell) -> 0, uniformly in even n.
(iv) A + site and a - site are separated by a connected set of bad cells: Peierls gives <s_x s_y> >= 0.9, s = sign tr H, for b >= b_0, all x,y, all even n.
(v) s is odd and the top eigenvector is even under H -> -H on a row. With r = sum_{k>=2} (lambda_k/lambda_1)^n: <s_x s_y> at distance n/2 is <= (2 sqrt(r) + r)/(1+r), so
r >= 0.193 and p^Y >= log(1+r) >= 0.176. (vi) Twists can be placed on strength-0 plaquettes: (3,4) and (1,2) planes, and (i,3),(i,4) between squares. QED
CHECKED (check_obstacle.log A): p^Y(4) goes from 0.015 (b = 4) to 0.343 (b = 6) to 0.700 (b = 12), log 2 = 0.693.
This is the deconfinement mechanism of Borgs-Seiler (QUOTED) on loops of four links.

**Theorem A' (the action of CONSTANTS 6.1). PROVED.** For every b >= 0 there is kappa_0(b) such that for kappa >= kappa_0(b) and all even coarse n: <s_x s_y> >= 0.9 and D(n) >= 1.4.
Proof. The b-term changes z by at most e^(24 b). At b = 0 integrate U: edge kernel w(t,t') = int dU e^(kappa(tr(..)-2)), int w dh' ~ kappa^(-3/2), w <= C_d/kappa at a B site.
One direction as Markov chain, sup bounds on the other three, 3/8 of a B-edge per site: z <= C e^(24b) kappa^(1/4 - 3/8) -> 0. Then (iv), (v) and Lemma 1. QED

### 2.4 Theorem H (positive loops, Higgs phase SU(2) -> Z_2). PROVED
Coarse torus (Z/n)^4, h_x, k_x, U_e in SU(2) independent Haar (h_x, k_x: holonomies of two plaquettes at x in planes (1,2), (3,4), whose far links are free; U_e: coarse paths). Positive action
 lambda sum_x [tr h^4 + tr k^4 + tr (hk)^4] + kappa sum_e [tr(h_x U_e h_y^-1 U_e^-1) + tr(k_x U_e k_y^-1 U_e^-1)] + b sum_P tr U_P.
**There are b_0, kappa_0(b), lambda_0(kappa,b) such that for b >= b_0, kappa >= kappa_0, lambda >= lambda_0 and every even n: Z_(01)/Z <= 1/2, hence D(n) >= 8 log(4/3) = 2.30.**
Proof. (i) Entropy. The site term is maximal on closed disjoint sets given by the classes (0, pi/2 or pi) of h, k, hk. The set O: h^2 = k^2 = (hk)^2 = -1 is one free orbit of
SU(2)/{1,-1}, dimension 3, nondegenerate; all others have dimension <= 2 with quadratic growth of the deficit in >= 4 normal directions. So the normalised site law
gives mass <= C lambda^(-1/2) to the complement of a neighbourhood of O. (CHECKED: 1-P = 0.23..0.34 lambda^(-1/2).)
(ii) Links. On O, in the frame g_x with (h,k) = g(i,j)g^-1, the link term is 4 kappa (w_0^2 - w_3^2), w = g_x^-1 U_e g_y: maximal only at w = +-1, nondegenerate.
(iii) Cells. A cell is bad if it contains a site outside O_eps, a link with w not within eps of +-1, or a plaquette whose link signs multiply to -1 (to +1 where the twist acts).
Off the bad cells the twist is a coboundary. Extend the signs by +1: the twist is cohomologous to a cocycle supported in bad cells, and splits over their connected components.
A component contained in a box with sides < n carries the zero class. So a nontrivial twist forces a connected set of >= n (we use only >= n/2) bad cells.
(iv) Chessboard for the twisted weight: in one cell the twist is a coboundary, so the reflected cell function is the untwisted one after U -> +-U. Hence
Z_(01) <= Z sum_{N >= n/2} n^4 C^N z^N, which is <= Z/2 for all even n once z <= z_0.
(v) z -> 0. Normalise the site laws and int e^(link term). Sites outside O_(1/kappa) cost delta(lambda) e^(C kappa), summable for lambda >= lambda_0(kappa). Bad plaquette: a quarter of a plaquette
per site has tr <= -2+C eps, so z <= C e^(-b/2) (eps fixed small). Bad link: z <= C e^(C eps b) delta'(kappa)^(1/8). Bad site: z <= C(kappa,b) lambda^(-1/32). Choose b, then kappa, then lambda.
Lemma 1 gives 2 e^(-P_0) - 1 <= 1/2. QED
Remarks. (a) No symmetry is broken and no zero strength is essential inside the cells: bounded cell-local symmetric perturbations of size epsilon change z by e^(C epsilon), so the failure is open in the couplings.
(b) MODEL: with a coupling beta on every fine plaquette the count is unchanged (lambda >> e^(C beta)); a proof needs a reflection-symmetric placing of the small loops or a Pirogov-Sinai argument.
(c) MODEL: tr h^4 can be replaced by simple plaquettes only: a disc of plaquettes whose boundary runs four times around h. Sheets that cross at a point share no link. Embedding not drawn.
(d) Coulomb version: drop k. lambda, then kappa -> infinity gives exactly U(1) at coupling 2b, for each n. So for each N there are finite parameters failing for all n <= N (given the
QUOTED massless phase of 4D U(1), Guth, Froehlich-Spencer). Missing for all n at fixed parameters: stability of that phase under small quasi-local gauge-invariant periodic terms from
the massive W. Not needed: Theorem H already fails at all even sizes.

**Property P ("positive loop couplings, so composite adjoint fields go to +-1") is therefore eliminated.** It holds only for composites that enter through loops wound once.
Exact blocking does not preserve it either. (1) int tr(AUBU) dU = -(1/2) tr(AB^-1). (2) Integrating the common link of two plaquettes of the pure plaquette action gives
log(2 I_1(r)/r), r^2 = beta^2 (2 + tr AB): the coefficient of the doubly wound loop tr (AB)^2 is -beta^4/384 + ... < 0 (CHECKED also at beta = 2, 8).

## 3. The theta filter

**Theorem 2.** Let the lattice measure have a plaquette weight supported near 1 and a charge Q = sum_c q_c with (Q1) q_c real, gauge invariant, dependent on the links of the hypercube c,
insensitive to centre signs; (Q2) Q odd under reflections; (Q3) Q in Z + (z_01 z_23 + z_02 z_13 + z_03 z_12)/2. Put Z_z(pi) = int e^(i pi Q). Then for every even n and every coupling D_pi(n) >= 4 log(4/3) = 1.1507.
PROVED from (Q1)-(Q3). QUOTED: Luescher's charge (1982) has them for admissible fields; (Q3) is the standard relation of p_1 and w_2 for SO(3) bundles.
Proof. Antisymmetrise q_c over lattice reflections; the sum is still Q. No cell crosses a site hyperplane, so T with e^(i pi q) is hermitian, and Z(pi) = Tr T^n > 0 for even n. In all 4 directions.
If z_01 z_23 + ... is odd, Q is a half-integer, e^(i pi Q) is imaginary, and a reflection maps the sector to itself with Q -> -Q. So Z_z(pi) = 0 (the known anomaly at theta = pi).
Take spatial twist m = (12), time 0. The temporal twist (03) gives sum c_k q_k = 0 in this sector, so max q <= 1/2 and p_m >= log 2. On the other hand Z_m <= Z on the cube, and by
Lemma 1 in direction 1 on the box (2n,n,n,n), Z_m >= (2 e^(-P_1) - 1) Z there. So log 2 <= p_m <= P_0 - log(2 e^(-P_1) - 1).
Minimising 8 P_0 + 4 P_1 under this and P_0 >= 0 gives P_0 = 0, P_1 = log(4/3). QED

**Corollary (what a passing box must contain).** Same action, theta = 0. If D_0(n) <= eta, then P(Q odd in the box of side 2n) >= (1 - (3/4)^4 e^eta)/2, which is >= 0.341 at eta = 2^-13.
Proof. R(n) = Z_pi/Z_0 <= 1 and -log R(2n) = -16 log R(n) + D_pi(n) - D_0(n) >= 1.1507 - eta. QED
CHECKED in 2D U(1), exactly solvable: at theta = pi D tends to 2.0794 = 3 log 2 and never passes; when D_0 = 0.0225 (beta = 6, n = 8), P(Q odd, side 16) = 0.497.
In 2D O(3) at theta = pi the infrared theory SU(2)_1 has D = 2.0794 on the square torus (CHECKED).
Scope: the plaquette weight must be cut off near 1 (any coupling). The plain Wilson action, used on the trajectory of REDUCTION.md, is covered only if a charge with (Q1)-(Q3) exists for almost every field; not checked.
Consequences. (1) Everything that is true to all orders in perturbation theory, or follows from reflection positivity, gauge, lattice or duality symmetry, is also true at theta = pi, and cannot
force the test. (2) A proof of C must use positivity of the measure across topological sectors. (3) A proof that treats odd-charge fields as rare in the final box cannot work: they carry a third of the mass at side 2n.
(4) Bounds on |large-field terms| alone, as in the class (7.4), cannot suffice: the sign (-1)^Q respects such bounds (MODEL: whether theta = pi literally lies in (7.4)).

## 4. Candidates

Filters: U = 4D U(1) at weak coupling (massless, QUOTED). A = Theorem A. H = Theorem H. T = theta = pi.
| Candidate P | True part | Eliminated by |
|---|---|---|
| Positive loop couplings, composites go to +-1 | trivial field maximises the weight | H; not preserved by blocking (2.4) |
| Bounded scale-normalised response to boundary holonomy, no mass-type growth | excludes a Higgs mass for the pinned colours | U: with a commuting extension A of the boundary shift the second variation of -log Z is <= b sum abs(dA)^2, so its scale-normalised value is bounded ABOVE by C b at every size, yet the theory is massless. T: perturbation theory of the response is identical (MODEL). Needed at most as an ingredient |
| Electric against centre-flux free energies with exact 't Hooft duality | Lemma 1: the test forces all single-plane flux ratios to 1 | A: all 64 ratios are exactly 1 at every size and D >= 0.35 n^2. U, H, T satisfy the same exact duality |
| Reflection-positivity inequalities between twisted and untwisted boxes | Lemma 1; Z_z <= Z | T (homogeneous, isotropic, site reflection positive, D >= 1.15); A, H |
| Monotonicity of D in the size | p_i is nonincreasing in its own side n_i (sum q_k^2 increases), in every phase | A: D(n) >= 0.35 n^2 is unbounded, so D(2n) <= D(n) is false in the class. U satisfies whatever holds in all phases, and there D cannot tend to 0 |
| Monotonicity of twisted ratios | the (23)-ratio tends to 1 in any box with a thin (01)-torus, any coupling (Lemma 2) | true for U(1) and Z_2 too, so it is no input |
| Convexity in the coupling | log Z is convex in beta at theta = 0, in every phase | U. For D itself: exact 2D SU(2), n = 4: D'' > 0 at beta <= 8, D'' < 0 at beta >= 16 (CHECKED) |
Not eliminated because they are not soft: strict statements that use the size of the coupling. Two were formulated.
- **P_K(l), sector test on the twisted corridor** (section 5). Holds at weak coupling. Fails in a Coulomb phase at large l (MODEL). Not shown to be preserved under l -> 2l. Does not force C alone:
  it is blind to theta (each flux sector passes also at theta = pi, small l), and a massless scale-invariant theory with a twist mass c/l would pass it at every l (MODEL).
- **Odd-flux growth**: Z_(01)(23)/Z_(01) >= (1+delta) times its value at half the size until it is near 1. Semiclassically the factor is about 2^(11/3) per doubling (weight e^(-4 pi^2/g^2(l)), MODEL).
  It is 0 at theta = pi, constant in a Coulomb phase, identically 1 in A. No mechanism for preservation; close to a restatement of the flux half of C.

## 5. What survives: the twisted corridor

### 5.1 Set-up
Box (l,l,L,L), twist -1 in the l x l plane (0,1). Z^a, a = 0,1: extra twist a in the plane (2,3). Flux sectors Z_e = (Z^0 + (-1)^e Z^1)/2, e = 0,1.
D_e(l;L) = 4 log Z_e(l;L) - log Z_e(l;2L).
**Lemma 2 (centre flips). PROVED, any beta, any l, any twist in (0,1), any box (l_0,l_1,L_2,L_3): 0 <= Z_1/Z_0 <= tanh(beta l_0 l_1)^(L_2).**
Proof. Flip all U_3(x_0,x_1,x_2,x_3), all x_0,x_1, by eta(x_2,x_3) = +-1. Only (2,3)-plaquettes change, by eta(x_2,x_3) eta(x_2+1,x_3). Given all else the eta are independent periodic Ising
chains in direction 2 with couplings |K| <= beta l_0 l_1. The twist flips one K. So Z^1/Z^0 = E[(1-t)/(1+t)], t = product of tanh K along one chain, |t| <= tau = tanh(beta l_0 l_1)^(L_2).
So Z^1/Z^0 >= (1-tau)/(1+tau). QED  It uses positivity of the measure: at theta = pi the ratio Z_1/Z_0 is 1 (CHECKED in 2D U(1)), as Theorem 2 requires.

### 5.2 Theorem T (lattice). PROVED
**For every l >= 1 there are L_1(l) and beta_0(l) such that for all beta >= beta_0(l) SU(2) Wilson theory on the twisted (Z/l)^2 x Z^2 has a transfer-matrix gap, uniformly in the cross-section (l,l,2^j L_1),
at least min( (log 2)/L_1, -log tanh(beta l^2) ), and the full test 4 log Z^0(l;L) - log Z^0(l;2L) tends to 0 as L = 2^j L_1 -> infinity.**
Proof. (i) Z_e is the trace of T_2^L on the sector C_3 = (-1)^e, and equally with 2 and 3 exchanged; T_2, T_3 are positive. So the d = 2 doubling argument applies to each Z_e:
D_e(2L) <= 44 D_e(L)^2, and D_e(L_1) <= 1/88 gives gap >= (log 2)/L_1 inside sector e.
(ii) beta -> infinity at FIXED box. The maxima of the weight of Z^0 are the flat twisted fields: holonomies A_0 A_1 = -A_1 A_0, unique up to conjugation, A_2, A_3 = +-1. The adjoint bundle is a sum of
three nontrivial characters of Z^4, so H^0 = H^1 = 0: four nondegenerate gauge orbits, exchanged by centre flips, equal weight. Z^1 has no flat field, so Z^1/Z^0 -> 0 exponentially. Laplace's method,
with det'(d_1^* d_1) = (det Delta)^3 per colour, gives D_e(l;L) -> Gamma(l,L) = - sum over the 3 characters of [4 log det Delta_(l,L) - log det Delta_(l,2L)]: constants and bulk terms cancel.
(iii) Every colour has momentum >= pi/l in the small torus, so Gamma(l,L) <= C(l) e^(-m L), cosh m = 1 + 2 sin^2(pi/(2l)). Choose L_1 with Gamma < 1/100, then beta_0(l).
(iv) By Lemma 2, for every cross-section, lambda_1(e=1)/lambda_1(e=0) <= tanh(beta l^2); and the full test number is <= D_0 + 4 log(1 + Z_1/Z_0). QED
CHECKED (check_corridor.log, check_lemmas.log): zero modes of the Hessian = gauge modes on four small boxes, determinant identity to 1e-13, Gamma(l,4l) = 2.9e-3, 6.2e-4, 3.9e-4, 3.4e-4 for l = 2, 4, 8, 16
(target 1/88 = 1.1e-2), and Gamma(l,3l) = 7.0e-3 at l = 16.
Must-fail cases: no twist (a zero mode, Gamma = infinity; two or more vacua); U(1) (flat holonomies always form a torus, massless scalars); fixed L, beta -> infinity in the UNRESOLVED test (limit 3 log 2 + Gamma, two fluxes).
What it is not: the small torus is fixed in lattice units while beta -> infinity. It is a gap at weak coupling, not a gap on R^4, and beta_0(l) is not computed.

### 5.3 FIRST LEMMA (continuum; OPEN)
Notation of continuum-transfer/B_PROOF.md: unit length a_0 = 1, bhat = inverse coupling at unit length, bare couplings beta_N(bhat).
**FL. There are R and bhat_0 such that for all bhat >= bhat_0:  limsup_N max_e D_e( R/a_N ; 4R/a_N ) <= 1/88 at bare coupling beta_N(bhat), boxes with periods (R,R,4R,4R) and (R,R,8R,8R), twist -1 in the first plane.**
Expected value: Gamma_cont(4) + O(1/bhat), Gamma_cont(4) = 3.4e-4 (l = 16; CHECKED). Given FL, step (i) above gives, uniformly in the cutoff, a transfer-matrix gap >= (log 2)/(4R) for 4D SU(2) theory on R^2 x (twisted torus of
side R) in each flux sector.
Why it is within reach: a FIXED number of unit blocks and only weak coupling. Inputs: (a) the exact blocking on tori with unequal periods and a centre twist; (b) the scalar comparison of ML1 between the two boxes;
(c) at unit scale Laplace's method on a fixed compact manifold as bhat -> infinity: flagged terms vanish, the minimum is isolated modulo gauge because of the twist. (a) and (b) are not written.
It is the first requirement of the brief (P holds for the true theory where the inverse coupling is large) as one precise statement. It uses the twist: without it step (c) has zero modes and several vacua, and the argument breaks down.

### 5.4 Tests on solvable cases (CHECKED)
- 2D SU(2), 2D U(1): Lemma 2 holds in all 12 SU(2) cases; at theta = pi it fails, as it must.
- Spin analogue: circle of l sites with s(x+l) = R s(x), R = diag(1,-1,..,-1). Lemma 2 becomes lambda_odd/lambda_even <= tanh(beta l); it holds for O(2), l = 1..4, and O(4), l = 1, 2, beta = 1..3.
- Warning from the same table: even-sector gap times l at beta = 2 is 1.78, 2.59, 2.86, 2.97 for O(2) (l = 1..4; massless as l -> infinity, QUOTED) and 1.94, 2.86 for O(4) (l = 1, 2; massive, OpenAI). Passing at small l does not
  distinguish them. Everything non-abelian about C sits in l -> infinity.

## 6. What is left of C, stated exactly
C on the corridor splits into two halves with different inputs: a normalised gap inside each flux sector as l grows (blind to theta), and growth of the odd-flux weight until it is near 1 (zero at theta = pi, needs positivity).
Neither has a mechanism that carries it from l to 2l. No property found here does that.
Next attacks, in order:
1. FL: write inputs (a) and (b), i.e. ML1_PROOF.md for periods (R,R,4R,4R), (R,R,8R,8R) with a centre twist; then (c).
2. The sign of the order g^2 correction to D_e(R;4R), a finite one-loop sum on the twisted torus. Negative means that the sector test improves under l -> 2l at weak coupling: the first step of preservation. Positive eliminates P_K as an improving property.
3. A lower bound for the odd-flux weight in the box (2l;2L) by that in (l;L), using positivity by restriction to a subset of fields. It must give 0 >= 0 at theta = pi and must fail for U(1).

## 7. Prior art (one search each; abstracts and summaries only)
- Semiclassical confinement on R^2 x T^2 with 't Hooft flux: Tanizaki-Uensal arXiv 2201.06166 (continuity to R^4 is their conjecture); Guevendik-Schaefer-Uensal 2405.13696; Bergner-Gonzalez-Arroyo-Soler 2505.10396 (numerical). No rigorous proof found.
- theta = pi: Gaiotto-Kapustin-Komargodski-Seiberg 2017 (from memory). Theorem 2 is a finite-box lattice form; the constant and the corollary were not found elsewhere. All flux sectors at theta = 0 numerically: Morikawa-Suzuki 2501.07042.
- Deconfinement at high temperature: Borgs-Seiler 1983 (Nucl. Phys. B 215; CMP 91). No proof found of a Coulomb phase in SU(2) with adjoint Higgs.
Not opened: any of these papers in full; Luescher 1982.

## 8. Files
check_obstacle.py/.log, check_corridor.py/.log, check_lemmas.py/.log in this folder; one program each, floating point, under 10 s. No jobs running. Nothing committed.

## 9. Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)

Referee 1: no error that breaks Lemma 1, Theorem 2, its Corollary, Theorems A, A', H, Lemma 2 or Theorem T. These corrections replace the text above where they differ.
1. **Charge.** Luescher's density couples neighbouring hypercubes, so (Q1) must not be quoted from it. REPORT 1.3 constructs a charge local to one hypercube, real, reflection-odd, with the half-integer rule, for almost
   every field and any plaquette weight. So Theorem 2 (when Z(pi) != 0) and the Corollary hold for the plain Wilson action; the "Scope" restriction in section 3 is dropped. The construction is the referee's and has not itself been refereed.
2. **Section 3, consequence (1):** read "reflection positivity in SITE planes". Link-plane positivity can fail at theta = pi (2D U(1)); for 4D SU(2) it is neither proved nor refuted there.
3. **Section 3, consequence (2):** Theorem 2 constrains proofs of the BOX TEST, which asks for one vacuum and a gap. It does not show that every proof of a mass gap must see the parity of the charge.
4. **Theorem T (iii):** Gamma(l,L) <= C(l) L^(1/2) e^(-mL). Only Gamma -> 0 is used; the theorem stands.
5. **Table, section 4.** Row 2 (bounded response to boundary holonomy) is NOT eliminated for SU(2)-only statements. Row 1 in the reading "positive loops and composites at +-1", and row 3 for homogeneous actions, are
   eliminated by Theorem A' (at b = 0 all 64 ratios are 1 and D >= 1.4). Rows 4-7 stand. "No candidate survives" refers to this list only.
6. **Verdict 2** needs "for b >= b_0" (exact D(2) = 0.080 at b = 2).
7. **Charge, second check (referee2/REPORT.md, 22 Dec 13:1x):** the construction in referee1/REPORT.md 1.3 is correct. The unproved "measurable choice on a transversal" is replaced by an explicit choice (proof there, itself unrefereed).
   Theorem 2 (when Z(pi) != 0) and the Corollary hold for the plain Wilson action at every beta >= 0. "Almost every field" cannot be improved to "every field".
8. **Credit:** Theorem T (lattice gap at a fixed twisted torus) is contained in T. Misumi, arXiv:2612.00849 (1 December 2026), which is earlier and proves more. It is not claimed as new here.
