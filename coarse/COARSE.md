# COARSE: splitting the box number into a coarse number and a fine part

Lane coarse. First version 23 Dec 2026 08:13 (+04). This version 23 Dec 2026 08:23. PROVED = full proof here, NOT REFEREED. CHECKED = floating point. MODEL, QUOTED, OPEN as usual. No novelty is claimed.
Credit: the exact formula for P through a Gaussian channel is R. Gounder and S. Schmidt (Zenodo 25505276); the order-1/2 test and hypothesis (FL) are lane information; the Rayleigh-Ritz step is standard.

## 0. Verdict

1. **P splits exactly into a coarse number Dc and a fine part (Theorem A), and the fine part is at most -2 log(1 - a thermal mean of conditional variances) (Theorem B).** No volume factor, no positivity of the kernel entries. PROVED.
2. **All tests that should pass, pass; the one that must fail, fails.** Free fields: fine part about (l/L)^3 (scalar), 1.7 (l/L)^3 (photon), uniform in cutoff and volume (scalar bound PROVED). Critical Ising: 0.0463, 0.0063, 0.0007 at l/L = 1, 1/2, 1/4. Antiferromagnet with blocks blind to its order: the fine part is everything.
3. **Hypothesis (FG), the "fine gap", is what is needed for SU(2):** E Var(r | blocks) <= (l/kappa) <r,H r>. PROVED for free fields and for scalars with any convex interaction, uniformly in the cutoff. OPEN for SU(2).
4. **Accuracy.** For the law of the block links: one-slice errors are free, cross errors need about 0.2 in total mean square. For the block ACTION: nothing gained as a theorem.
5. **The open statement becomes EQUIVALENT to a statement on finitely many block links (form 4), not strictly easier.** Section 7.

*Intuition.* Low states look like (function of the block field) x (one fixed state of the fine field). If this were exact, P = Dc. The error is the part of a low state that the block picture does not see. *Hypothesis doing the work:* k >= 0 as an operator for the split; a gap 1/l of the fine field at fixed block field for the smallness. *Toolbox:* Hilbert-Schmidt norms, trial states, operator monotone roots, Brascamp-Lieb.

## 1. The split (Theorem A)

**Setting.** X = space of all spatial links of the slice w = (2L)^3, mu = product Haar measure, T = transfer operator, k = T^L with kernel k(x,y), continuous, hermitian, k >= 0 as an operator, trace class.
Z(L;w) = Tr k, Z(2L;w) = ||k||_2^2 (Hilbert-Schmidt norm squared), so **e^(P/2) = Tr k / ||k||_2.** Positivity of the numbers k(x,y) is NOT needed for Theorems A and B.
**Coarse variable.** A channel w(z|x) >= 0, integral dm(z) w(z|x) = 1: draw the coarse picture z from the slice x. A deterministic block map z = pi(x) is the special case where w is a delta function; then mu = integral dm(u) mu_u (disintegration) and
k_uv is the kernel k restricted to x in the fibre pi = u, y in the fibre pi = v. For a channel put k_zz' (x,y) = w(z|x)^(1/2) k(x,y) w(z'|y)^(1/2). Everything below holds for both.

**Definitions.**
- rho(z,z') = ||k_zz'||_2^2 / ||k||_2^2, a probability density for dm dm. It is the joint law of the coarse pictures of the two opposite slices 0 and L of the torus 2L x w (the two halves contribute k(x,y) and k(y,x), product |k(x,y)|^2).
- **Dc = 2 log integral dm(z) rho(z,z)^(1/2) = 2 log [ integral dm(z) ||k_zz||_2 / ||k||_2 ]**   (coarse number; it sees only rho).
- F(z) = Tr k_zz / ||k_zz||_2 >= 1. In words F^2 = Z(L; slice 0 pinned to z)^2 / Z(2L; slices 0 and L both pinned to z): the box number of the fine field when both slices show the same coarse picture. 1/F^2 is the purity Tr s^2 of the density matrix s = k_zz/Tr k_zz.
- q(z) = ||k_zz||_2 / integral ||k_zz||_2 dm;   p(z) = Tr k_zz / Tr k = law of the coarse picture of one slice on the SHORT torus L x w.

**Theorem A. PROVED.**
(i) *Exact form:*  **e^(P/2) = e^(Dc/2) x (mean of F over q),**  and equally  **P - Dc = -2 log (mean of 1/F over p).**
(ii) 0 <= Dc <= P <= Dc + 2 log sup F.
(iii) *Chain rule.* Let z_1, z_2, ..., z_J be coarser to finer pictures, each z_(j-1) produced from z_j by a further channel (for block maps: a function of z_j). Then 0 <= Dc_1 <= Dc_2 <= ... <= Dc_J <= P, and
   e^((Dc_j - Dc_(j-1))/2) = mean over q_(j-1)(z) of [ integral dm(z' | z) ||k_z'z'||_2 / ||k_zz||_2 ], every bracket >= 1 (formula for block maps, z' running over the finer pictures inside z).
(iv) *Gauge invariance.* k(gx,hy) = k(x,y) for all gauge transformations g, h of the slice. If the block map is covariant, pi(gx) = g~ pi(x), then ||k_uv||_2 depends only on the gauge orbits of u and v, and Dc, F, P - Dc are the same whether z is u or the orbit of u. No gauge fixing is needed.

*Proof.* (i) integral dm(z) Tr k_zz = integral dmu(x) k(x,x) integral dm(z) w(z|x) = Tr k. For block maps: k is a continuous positive definite kernel, so each restriction k_uu is one, and Tr k_uu = integral k(x,x) dmu_u (Mercer). Now Tr k = integral ||k_zz||_2 F(z) dm(z); divide by ||k||_2. The second form: ||k_zz||_2 = Tr k_zz / F(z).
(ii) *Lemma.* For A >= 0 in blocks, ||A_zz'||_2^2 <= ||A_zz||_2 ||A_z'z'||_2. Indeed A_zz' = A_zz^(1/2) C A_z'z'^(1/2) with ||C|| <= 1, so ||A_zz'||_2^2 = Tr(A_zz C A_z'z' C*) <= ||A_zz||_2 ||C A_z'z' C*||_2 <= ||A_zz||_2 ||A_z'z'||_2.
Integrate over z, z': integral integral ||k_zz'||_2^2 = ||k||_2^2 (because integral w dm = 1), so ||k||_2 <= integral ||k_zz||_2 dm, that is Dc >= 0. The operator with blocks k_zz' is V k V*, (V f)(z,x) = w(z|x)^(1/2) f(x), hence >= 0. F >= 1 because the 2-norm of a positive operator is at most its trace.
(iii) Apply the lemma inside one block: ||k_zz||_2 <= integral dm(z'|z) ||k_z'z'||_2. For a further channel the same with V. (iv) Unitary change of variables on each fibre; the orbit block is k_uu tensored with the projection on constants of the orbit, which has 2-norm and trace 1. QED

**Extremal examples.** Dc = P if and only if every k_zz has rank at most one (fine field in one definite state given z). Dc = 0, P = log N: k = projection on N orthogonal states with the same picture z.
**Units.** P, Dc, F are pure numbers. P and Dc are extensive in the slice volume at fixed L for a massless field.
**Limits.** The split is an identity. It holds also for theories without a gap and at theta = pi (T hermitian, L even), so it cannot produce a gap by itself.

## 2. The fine part is bounded by a conditional variance (Theorem B)

Let lambda_0 e^(-E_n L) be the eigenvalues of k, psi_n the eigenfunctions, psi_0 the vacuum, E_0 = 0. Let nu(dx) = psi_0^2 dmu be the vacuum law of one slice, r_n = psi_n/psi_0, and
   **delta_n = E_nu [ Var( r_n(x) | z ) ]**  in [0,1], delta_0 = 0: the part of the excited state n that the coarse picture does not see.
**Theorem B. PROVED.** For every L, slice, coupling, coarse channel:
   **0 <= P - Dc <= -2 log( 1 - <delta>_L ),   <delta>_L = sum_n e^(-E_n L) delta_n / sum_n e^(-E_n L).**
No positivity of k(x,y), no smallness, no volume factor.
*Proof.* ||k_zz||_2 >= <f,k_zz f> for every unit vector f. Take f_z = psi_0 w(z|.)^(1/2)/nu(z)^(1/2), nu(z) = integral psi_0^2 w(z|.). Then <f_z,k_zz f_z> = lambda_0 sum_n e^(-E_n L) nu(z) |E_nu[r_n|z]|^2. Integrate over z: integral ||k_zz||_2 dm >= lambda_0 sum_n e^(-E_n L) (1 - delta_n), and Tr k = lambda_0 sum_n e^(-E_n L). QED
(If psi_0 has zeros, read delta_n = 1 - integral dm(z) |<psi_0, w(z|.) psi_n>|^2/nu(z).)
Sharp to first order: k = |0><0| + e|1><1| with both states in one fibre and orthogonal: P - Dc = 2e + O(e^2), bound 2 log(1+e).

**Sufficient condition (FG), "fine gap".** With H = -log T + log lambda_0 (energy above the vacuum per time step), Pi = conditional expectation given z in L^2(nu), l = block size:
   **1 - Pi <= (l/kappa) H,   that is   E_nu Var(r|z) <= (l/kappa) <r, H r>  for all r in L^2(nu).**          (FG)
Then delta_n <= (l/kappa) E_n, and P - Dc <= -2 log(1 - (l/kappa) U), U = sum E_n e^(-E_n L)/sum e^(-E_n L) <= (2/L) log(1 + t(L/2;w)), t(s;w) = sum_(n>=1) e^(-E_n s) [convexity of log(1+t(s)) in s].
(FG) does not ask that the coarse field have a gap. It tensorises: for independent systems the constant is the worst one, not the sum.
The bound needs (l/kappa) U < 1. With a defect, E Var(r|z) <= (l/kappa) <r,H r> + eta ||r||^2, add eta inside the logarithm.

## 3. Where the fine gap (FG) is proved (Theorem C)

Continuous time, lattice spacing 1, block side M = l, any space dimension d, any slice whose sides are multiples of M. lambda_M = 4 sin^2(pi/2M), kappa_M = M lambda_M^(1/2): 2.83, 3.00, 3.06 for M = 2, 3, 4, limit pi.
**Theorem C. PROVED** ((c) uses the QUOTED theorems of Brascamp and Lieb 1976). (FG) holds, uniformly in the cutoff and in the volume, for
 (a) a free scalar field of mass m > 0, block averages, with kappa = kappa_M (for m = 0 the constant mode has no normalisable vacuum; it is a function of the block averages and is split off);
 (b) free photons, block link = average of the line integrals of A over all parallel shifts inside the block (gauge covariant), with kappa >= 1. constant modes split off as in (a). CHECKED: the best constant is again kappa_M at M = 2, 3, 4 (proved for scalars only);
 (c) interacting scalars H = sum pi_x^2/2 + (1/2) sum_bonds (phi_x - phi_y)^2 + sum v(phi_x), **v any convex function that grows at both ends, any strength,** with kappa = kappa_M.
*Proof.* (a) Let E be the block average, Q = 1 - E. Poincare on each block (drop the bonds between blocks): Q <= lambda_M^(-1)(-Delta). The square root is operator monotone and Q is a projection: Q <= lambda_M^(-1/2) Omega, Omega = (-Delta + m^2)^(1/2), so Q Omega Q >= (kappa_M/l) Q.   (3.1)
The vacuum is Gaussian with inverse covariance 2 Omega. On the fibre E phi = u the inverse covariance is 2 Q Omega Q, so Var(r|u) <= (l/2 kappa) E[ |grad r|^2 | u ], and <r,H r> = (1/2) E|grad r|^2 in L^2(nu). QED
(c) The ground state is exp(-<phi,Omega phi>/2) times a log-concave function [BL: Trotter product, and marginals of (Gaussian x log-concave) keep the form]. So nu = e^(-W), Hess W >= 2 Omega; on the fibre Hess >= 2 (kappa/l) by (3.1); the Brascamp-Lieb variance inequality gives the same bound for Var(r|u). QED
(b) For a transverse field f let beta_i(y) be its flux through the face between the blocks y and y+e_i. It is divergence-free on the block lattice, so b = Q^T beta is a coarse functional, and at position a = 0..M-1 along i, b_i = [(a+1) x mean of f_i on the far face + (M-1-a) x mean on the near face]/M.
Hence f_i - b_i = (f_i - its mean in the plane a) + (a sum of at most M differences of plane means): ||f - b||^2 <= max(lambda_M^(-1), M^2) ||grad f||^2 = M^2 ||grad f||^2. So the projection on the fine space is <= M^2 (-Delta), its root gives (3.1) with kappa = 1, and one goes on as in (a). QED

**Free fields, stronger.** Fine and coarse variances give exactly P - Dc = (1/2) log [ det(Q s coth(omega L/2) Q)/det(Q s tanh(omega L/2) Q) ] and Dc = (1/2) sum over block momenta q of log[Var_+(q)/Var_-(q)], the variances of the sum and the difference of the two coarse pictures. x^(1/2) tanh(c x^(1/2)) is operator monotone (sum of x/(x+c_j)), so with s = sinh omega, isotropic lattice in time too, c = 0.760 (d = 3):
   **P - Dc <= [lambda_M^(1/2) tanh(c lambda_M^(1/2) L/2)]^(-1) sum_p (s_p/sinh(omega_p L)) ||Q e_p||^2 = O((l/L)^3),** uniformly in the cutoff. PROVED (scalar; photons with lambda_M replaced by M^(-2)).

**Trivial case.** A lattice gap m_0 per time step gives (FG) with kappa = l m_0, because 1 - Pi <= 1 - |1><1| <= H/m_0. This includes small b. It is useless for l much smaller than the correlation length: there (FG) with kappa of order one is a real statement.

## 4. Kill tests (CHECKED)

| Test | Result | Verdict |
|---|---|---|
| (a) scalar, slice (2L)^3, l/L = 1/2, 1/4, 1/8, largest M = 12, 12, 8 | fine 0.145, 0.0174, 0.0020 of P = 0.98; between M = 6 and the largest M it moves by 10, 5, 2 per cent | uniform in the cutoff, falls like (l/L)^3 |
| (a) photons, same | fine 0.260, 0.0290, 0.0032 of P = 1.95 | same; Dc carries 87, 98.5, 99.8 per cent of P |
| (a) slices 2L, 4L, 8L at fixed L | scalar 0.01983, 0.01994, 0.01994 per volume (2L)^3; photons 0.0333, 0.0329, 0.0329 | extensive, like P; uniform per volume |
| PLANTED bad maps, l/L = 1/4, M = 2 to 12 | point values: fine share 0.49 to 0.98. **Straight single lines as block links: 0.33 to 0.84** | fail, as they must: no gap 1/l without averaging over a volume |
| (b) ordered Ising ring, 12 sites, K = 0.55, 0.8 | P = 0.7024, 0.6932; fine 0.0033 and below 0.0001 at l = L | passes: Dc = log 2, no false gap |
| (b) double well on two sites, mu = -4, -8, -12 | at L = 4: P = 0.216, 0.693, 0.693, fine 0.0006 and below 0.0001 twice; sup Var/<r,Hr> = 0.48, 0.29, 0.21 <= 0.5 | passes, although v is not convex |
| (c) critical Ising, l/L = 1, 1/2, 1/4 (16 sites) | P = 0.791; fine 0.0463, 0.0063, 0.0007 | passes in the MIDDLE |
| (c) cutoff at fixed l/L, critical Ising | l = L: 0.0823, 0.0582, 0.0517, 0.0487, 0.0463 at N = 4, 8, 10, 12, 16; l = L/2: 0.0096, 0.0068, 0.0063 at N = 8, 12, 16 | settles |
| (c) O(3) chains (12 and 6 directions), SU(2) x SU(2) chain (24 elements), 4 to 6 sites, small to large beta | middle (beta 0.8 to 1.5, l/L = 1/2 or 1/3): fine is 0.18 to 0.29 of P. Small beta: up to 0.48 of P, but then P <= 0.024. Smallest l E_n/delta_n = 2.6 to 6.0 (free field: 2.83 at M = 2; 2.6 occurs once, 6 directions, beta = 1.4, where the finite set orders) | fine and coarse are strongly coupled, no collapse, but the share is not small. Blocks of 2 or 3 sites only, so (l/L)^3 is not tested here |
| constant of (FG), Ising, sup over all functions | 3.08 to 14.8 for all K and M | never below the free value of the same M |
| (d) theta = pi: rotor with an oscillator, exact double levels | P >= log 2; fine at L = 4: 0.0000, 0.0017, 0.026 at coupling 0, 0.3, 1; Dc >= 0.685 | no false gap. The split needs k >= 0 as an operator only |
| (d) U(1) | free photons above, (FG) proved, Dc = P up to 1.5 per cent at l/L = 1/4 | the whole failure of U(1) sits in Dc. The compact theory was not computed: rotors of the constant modes and fluxes are functions of the block links (MODEL) |
| **MUST FAIL: order that the blocks cannot see.** Ising, antiferromagnetic in space, blocks of 2 sites, critical and K = 0.8 | P = 0.796, 0.693; Dc = 0.103, 0.0004; fine 0.693, 0.693 | fine part carries everything. So smallness of the fine part is NOT automatic; it is exactly (FG) |
| Theorems A, B, chain rule on 400 random kernels, D on 2000 | no violation; planted wrong versions caught in 301, 30, 304 and 623 cases | |

Theorem B is nearly an equality in the interacting models (critical Ising: fine 0.0463, 0.0063, 0.0007, bound 0.0486, 0.0067, 0.0007). The linear bound (FG) is much weaker: free gluons at l/L = 1/4: true 0.087, (l/kappa)U = 0.98.
*Chain over scales, free gluons (zero modes left out, 48^3 sites).* P = 5.90 = 1.91 (blocks of size L) + 3.20 (L to L/2) + 0.69 (L/2 to L/4) + 0.08 (L/4 to L/8) + 0.01 (rest). The number is made at l between L/4 and L.
*Block map in 4D.* A straight Wilson line is the bad map of the table. The map has to average over a volume of the slice, step by step (factor 2 each time), as a function of ONE slice. This is not the block map of the published text, which also averages in time.

## 5. What the split adds to the earlier lanes

- *information, Theorem 4:* already shows that a block test and the lattice test are equivalent, given (FL). (FL) speaks of two slabs, all block fields, total variation, and sums errors over the levels. New here: an identity instead of an inequality, one slice, no slab, and the loss is one conditional variance without a volume factor. (FG) and (FL) are different hypotheses; I have no implication in either direction.
- *Gounder and Schmidt:* their D(t) is Dc for Gaussian noise on the bare links, and Theorem A (ii), (iii) then is their monotonicity. Their remainder 48 beta N/t grows with the cutoff. Theorem B replaces it by a conditional variance, and volume averages make that uniform for free fields.
- *variance, "next attack 1"* asked for "the rest is conditionally independent given the averaged field". Theorem B is the precise form.
- (FG) is not local as it stands: it contains the vacuum of the whole slice. It tensorises, so a local criterion is conceivable; none is proved here. It can be computed on small slices only. For SU(2) at weak coupling it is OPEN (lane coarse-weak).

**Corollary 1. PROVED relative to the construction (information, Theorem 3) and to (FG)** with one kappa for all fine lattices and couplings of the window, l = R_0/m: the limit superior of P - Dc over the fine lattices is at most -2 log(1 - (2/(m kappa)) Theta(R_0/2;(4,4,4);b)), Theta finite. So it tends to 0 when m grows (periods as admitted there).

## 6. What it buys

**Form 4.** *There are R_0, m and e > 0, with P - Dc <= e for block size R_0/m, such that the block links of two opposite time slices of the torus of side 2R_0 have, on all fine lattices, a joint law rho with 2 log integral rho(u,u)^(1/2) du <= 0.058 - e.*
Given (FG), form 1 with a margin and form 4 are **equivalent**: Dc <= P <= Dc + e. Form 4 speaks of finitely many variables. Continuity of rho on the diagonal as the cutoff is removed is not proved here; a little noise on the block links (a channel) makes rho smooth and Theorem A still holds.

**A version that is stable in the usual norms. Theorem D. PROVED.** Torus n x w, k = T^(n/2)/lambda_0^(n/2) with k(x,y) >= 0, rho_c = law of the pictures u, v of the slices 0 and n/2, H* = min over q of -2 log BC(rho_c, q x q) = -2 log of the norm of the operator rho_c^(1/2), S = sum e^(-E_i n) delta_i. Then
   **(1 + t(n;w))^(1/2) <= e^(H*/2) (1 + (2S)^(1/2)).**  With w = (2n)^3, right side <= 1.0055 gives t <= 1/90 and hence the gap (TARGET 2.1). H* <= -2 log(1 - TV(rho_c, q x q)) for every q.
*Proof.* Let f_u be the normalised vacuum on the fibre u, k^c(u,v) = <f_u,k_uv f_v> >= 0, e_uv^2 = ||k_uv||^2 - k^c(u,v)^2. k^c is Pi k Pi, so its norm is 1 and ||k||^2 - ||k^c||^2 = Tr k^2 - Tr(Pi k Pi k) <= 2 Tr k^2 (1 - Pi) = 2S. ||k_uv|| <= k^c + e_uv, so the operator with kernel ||k_uv|| has norm <= 1 + (2S)^(1/2); divide by ||k||_2 = (1+t)^(1/2). QED

**Theorem E (which errors matter). PROVED.** Write rho_c^(1/2) = mu theta(u) theta(v) (1 + g(u,v)), theta > 0 normalised. Change the law by *any* one-slice error a and a cross error c: rho' proportional to rho_c e^(a(u)+a(v)+2c(u,v)). Then H*(rho') <= log(1 + Var X/(E X)^2), X = (1+g) e^c, mean over the product law with density proportional to theta^2 e^a in each variable.
*Proof.* Take q proportional to theta^2 e^a: BC(rho',q x q) = E X/(E X^2)^(1/2). QED
So the one-slice part of log rho needs no accuracy of its own, however large (it only moves the reference law). Of the cross part only the **total root mean square** matters: with g = 0 a cross error of rms h in log rho costs h^2/4; the test allows about 0.2 in total. It does not add up over blocks except as a variance.

**Numbers.** Ising ring of 12 sites at P = 0.058 (K = 0.2875), blocks of 3 and 2 sites: Dc = 0.0535, 0.0565.
| change of log rho_c | effect on Dc | effect on H* |
|---|---|---|
| one-slice error, a sum over pairs of blocks, total rms 0.3 / 1.4 to 1.6 / 4.0 | below 0.005 / 0.026 / 0.047 | below 0.0001 / 0.0003 / 0.0014 |
| random cross error, rms 0.1 / 0.5 | below 0.006 / 0.07 | 0.0025 / 0.062 (= h^2/4) |
| worst sign on the diagonal, 0.1 | **0.199** (= 2h) | 0.0001 |
Dc itself is a value on the diagonal: it is controlled by the sup norm only (|change| <= oscillation of the error). H* is the better number to estimate, Dc the better one for the identity.

**Against the old demand** (10^-5 to 10^-6 per block site, sup norm, sum over 16 T^4 sites):
- *for the law of the block links:* much weaker. One-slice errors are free, cross errors need 0.2 in total, not per block.
- *for the block ACTION:* **not weaker as a theorem.** The law of u and v is the path integral over all blocks between the two slices. An error e_x per block in the action enters rho_c through sum_x E[e_x | u,v]; the known bound for its cross part is Theorem 2 of TWO_ENDS (factor about 0.1 times the total sup norm), unchanged by the split.
- *in the exact examples* the box number is as tolerant as hoped: at P = 0.058 a bulk term may change by 0.036 (nearest neighbours), 0.049 (second neighbours), 0.078 (four spins) per site, the sup-norm theorem allows 0.0001: a factor 360 to 770. Free scalar on the 4D block box, term eta p^4: dP/d eta = -18.6, -7.7, -1.0, -0.2 at T = 2, 4, 8, 16, while the count 2|B_2| grows as 512, 8192, 131072, 2097152.
So the factor exists, and the missing theorem is still device 1 of TWO_ENDS (response proportional to the box number with a variance, not a volume).

## 7. Verdict

**The idea reduces form 1 to something EQUIVALENT, not to something strictly easier.**
1. What holds: the ultraviolet part of P can be split off exactly, and it is a conditional variance (Theorem B). For free fields and convex scalars it is small uniformly in cutoff and volume (Theorem C, with the bound on U). In all exact models whose order is visible to the blocks it is a minor part of P at middle and weak coupling and small in absolute size at strong coupling; that it falls like (l/L)^3 is seen for free fields and for the Ising ring only.
2. What it does not do: Dc carries nearly all of P in every failing case (photons, critical, two vacua, theta = pi). No inequality here separates SU(2) from U(1).
3. First step that is false if one wants more: *"Dc depends on finitely many variables, so the block action is needed less accurately."* The variables are few, but their law is the full strongly coupled path integral between the slices.
4. Second warning: "the fine part is always small" is false (antiferromagnet). For SU(2) it is the hypothesis (FG), an ultraviolet statement about scales below l. It is believed by asymptotic freedom (MODEL) and open.
5. What is worth keeping: (FG) as the exact ultraviolet hypothesis, free of volume factors; Theorem E, which says that only the cross part counts; and the scale table, which puts the open content at block sizes between R_0/4 and R_0.

**The exact remaining statement.** (FG) for SU(2) at scale l = R_0/m with one kappa for all fine lattices, AND form 4 (or: H* <= 0.011 minus the S term of Theorem D, on R_0 x (2R_0)^3) for the block links at that scale. The second half is the old problem.

**Next attacks, in order.** (1) (FG) for SU(2) in one block with its neighbours, large b, typical boundary fields (coarse-weak). (2) A response bound for the cross part only: bound the cross part of sum_x E[e_x|u,v] by (variance per block x number of blocks)^(1/2) x t^(1/2) under one mixing hypothesis at scale R_0, and test it on Ising and O(3). (3) A better rate than l/L in Theorem B from (FG) alone: free fields give (l/L)^3 because low states have small fine gradients.

## 8. Self-review

- Points for a referee: Lemma in A (ii) for channels; Theorem B, the choice of f_z and the zero set of psi_0; C (b), the weights (a+1)/M and (M-1-a)/M and that b is a coarse functional modulo gauge; C (c), the quoted ground-state theorem for the degenerate form Omega (constants: use mass e and let e to 0); D, that k(x,y) >= 0 is used for the norm of k^c.
- Theorem C is in continuous time. The Wilson lattice has discrete time; H = -log T is then used in (FG). The bound for free fields in section 3 is for the isotropic lattice; for (FG) itself in discrete time only the Ising values are given.
- In the O(3) and SU(2) x SU(2) chains only 60 to 200 levels were used (largest weight left out: 3e-3 per level at the shortest L, 1e-5 or less at the longer ones), the values are finite sets, and "l E_n/delta_n" is over eigenstates, not over all functions.
- The slices of the exact models are one-dimensional rings; no gauge model was computed. One-plaquette and 2D SU(2) have one invariant variable, so the split is trivial there (fine part 0).
- Corrected on the way: "at theta = pi rho is no law" is wrong. |k(x,y)|^2 >= 0 for hermitian k, so rho is the law of two opposite slices also there (L even).
- The sum over scales is exact for block maps nested inside each other.
Files: check_gauss.py/.log, check_exact.py with ex_RJ, ex_I, ex_O, ex_P, ex_S .log, check_rest.py/.log, check_more.py/.log; each 1 s to 2 min. No jobs running, nothing committed.

## Revision 1 (23 Dec 2026, coordinator, after referee1/REPORT.md and ../leads/referee_coarse/REPORT.md). It replaces the earlier text where they differ.

Referee 1 (internal AI): no error in the proofs of Theorems A to E and Corollary 1. Two readings were wrong, two statements were not proved. The exact replacement texts are in the report; in short:
1. **WITHDRAWN: "one-slice errors are free" (0.4, section 6, 7.5).** They enter through the reference law theta^2 e^a, and a large one can spoil the test. Two states: H* goes from 0.0099 to 0.57 with one error of log 10 (a second small example of the coordinator gives 0.69). Cross errors need a total root mean square of about 0.2 *under the tilted law*.
2. **Form 4 is restated** without the clause "P - Dc <= e" and with the window of couplings of form 1 (finding 2). Then: (FG) and form 4 give form 1; form 1 with a margin gives form 4. (FG) is not known to follow from form 1, so the pair is at least as strong as form 1.
3. **Convex scalars:** Theorem C gives the constant kappa, not smallness of the fine part. Smallness holds for v'' >= m^2 > 0 by Caffarelli's theorem (quoted from memory, not looked up), at fixed slice size. The fine part is proportional to the volume of the slice.
4. **"Typical boundary fields" do not give (FG).** Theorem B' of the report needs only a good set of coarse pictures plus the probability of its complement.
5. **The factor "360 to 770" compares with the weaker of two theorems.** 0.0001 comes from TWO_ENDS Theorem 1. Theorem 3 there allows 0.0008 for terms of short range, so the factor is **50 to 100** against the best theorem we have. 0.036 is a linear estimate; the true change is about 0.030.
6. Improved: for photons kappa = kappa_M is a theorem (finding 6). Theorem A has a shorter proof that settles the measure-zero questions (finding 11).
7. With the bound of Corollary 1, a fine part below 0.029 needs m >= 1632 for free gluons, about 10^11 block links; the true law would need m of about 6 (MODEL). So "finitely many" is a large number.
8. **The coarse variable must see lines that wind around the torus.** With loops that do not wind, the fine part is at least -log p0, up to log 8 (../leads/referee_coarse, Theorem 4, proof read by the coordinator). The block links of this text carry the winding lines.
9. (FG) would suffice for SU(2); it is not shown to be necessary. For Gaussian noise the exact identity for P - Dc is already in Gounder and Schmidt.

The verdict stands: this is not an easier form of the open statement.
