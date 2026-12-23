# VACUUM: can the flow of the gap be controlled from the vacuum law alone?

Lane vacuum-field, 23 Dec 2026, 09:18 (+04). PROVED = full argument here, NOT REFEREED. QUOTED = theorem of others. CHECKED = floating point (logs in this folder). MODEL = not proved. OPEN.
No novelty claimed: exact certificate from gap-flow/FLOW.md 2.6, Lemma T from response/RESPONSE.md (refereed, response/referee1), transport principle from E. Milman and Kim-Milman (section 8).

## 0. Verdict
1. **What Lemma T says.** A is a velocity field that carries the vacuum law along; S is its strain. A pointwise bound on S is an infinitesimal Lipschitz transport map from one vacuum law to the next (Theorem 1). It moves every level AND log-Sobolev and isoperimetric constants, so it is strictly stronger than the gap flow.
2. **Criterion for SU(2), Hamiltonian lattice:** -d log m/db <= 1/b + 2 c(b), c(b) = least sup of the largest eigenvalue of the horizontal strain. Needed in the mean at large b: **c(b) <= 2.0188 - 1/(2b).** The true average over the first level has to come out near 1.346.
3. **Dual solved (Theorem 2). The relaxation is not tight:** factor 2 for tunnelling, unbounded for rare fields.
4. **Rare fields.** The freedom in A lowers the cost from order -b^2 (curvature) to a number of order 1, but not to 0. On every fixed SU(2) lattice the pointwise constant has mean at least 8/3 at large b (Theorem 4), while the true C may tend to 0. With all surrounding fields allowed on a patch it is at least 32/3 > 4.0376. MODEL: midpoints of instantons give about 2 pi^2 = 19.7 on large lattices.
5. **So the pointwise inequality with the constant that form 2 needs is not available: excluded for patches with every surrounding field, excluded in the MODEL on large volumes, not excluded by proof on the torus.** A finite constant uniform in the volume is not excluded.
6. **Cure:** ask for S <= c + tau L_1 as a form on gradient fields (Proposition 6). Rare fields then cost nothing for tau of order 10/b^2 (CHECKED). What is left is a statement on typical fields at the scale 1/m, where the coupling is of order 1. There it is as hard as (E) of FLOW. **No progress on the core.**

## 1. Intuition
The vacuum law nu = psi_0^2 fixes H up to a constant, so the gap is a property of nu: the least Dirichlet energy. If nu is moved by a flow that never stretches distances faster than rate c, no level falls faster than rate 2c. Hypotheses that do the work: H real (a positive vacuum) and continuous time.
Extremal examples: a Gaussian that widens (sharp); a ring whose top is climbed from both sides (S large, spectrum indifferent).
Units: b, S_b, C, phi are numbers. m is per lattice step. Limits: a pointwise bound counts fields of probability e^(-19.7 b) like typical ones. Toolbox: Dirichlet forms, Lipschitz transport, convex duality, min-cuts, Agmon distance, Witten Laplacian on 1-forms.

## 2. Exact version for SU(2)
**Set-up** (as in orbit-curvature 2). M = SU(2)^E, each link a 3-sphere of radius 2, H(b) = (4/b)(-Lap/2) + b sum_p (1 - tr U_p/2), b = 4/g^2. nu_b = psi_0^2, W = -log nu_b, L_b = -(1/2) div_nu grad with gap e(b). **m(b) = (4/b) e(b).**
**Theorem 1. PROVED.** Let d nu_b/db + div(nu_b A_b) = 0, equivalently div_nu A = -d log nu_b/db = 2g. Then -d log m_k/db = 1/b + 2 E<grad r_k, S grad r_k>/E|grad r_k|^2 <= 1/b + 2 sup lambda_max(S), for every level k.
Proof. The flow Phi of A carries nu_b to nu_b'. So e_k(b') is the k-th eigenvalue of the form (1/2)E<grad f, G grad f> on L^2(nu_b), with G the inverse of the metric pulled back by Phi. At b' = b, dG/db = -2S. Feynman-Hellmann gives the equality. This is Lemma T with v = V, in the variable s = b^2/4, times b/2. QED
CHECKED: 4 digits on SU(2) class functions, k = 1 to 4, b = 1 to 16 (onevar.log), and on two coupled rotors (two_form.log).
**Gauge invariance. PROVED.** A may be averaged over the gauge group (S enters convexly). For X horizontal, vertical parts of A give <nabla_X A, X> = 0. So only P_h S P_h counts: transport on the space of gauge orbits.
**Bound needed.** C < 4.0376 in the mean means mean of c(b) + 1/(2b) below 2.0188.
**Not covered.** The isotropic Wilson lattice of paper/ has discrete time. There the gap depends on the joint law of two slices, (G) of FLOW, and there is no version with the one-slice law alone. The passage from the Hamiltonian lattice to form 2 is not made.
On R^N the lemma needs A of at most linear growth (referee1, E1); this fixes A uniquely on the line. Everything below is on compact manifolds except the double well.

## 3. Duality
**Theorem 2. PROVED (compact M).** min over A of sup lambda_max(S), subject to div_nu A = 2g, equals
   **max { 2 int phi g dnu : rho >= 0 a matrix-valued measure, int tr rho dnu = 1, div_nu rho = grad phi }.**
Proof. p(S) = sup lambda_max(S) is sublinear and continuous on symmetric fields. By Hahn-Banach the infimum over S_0 + {S(B): div_nu B = 0} is the maximum of l(S_0) over linear l <= p that vanish on that subspace. l <= p means l = int S:rho with rho >= 0 and trace mass 1. Vanishing on all S(B) means div_nu rho annihilates all div_nu-free fields, so it is a gradient (de Rham). Then int S:rho = -int <A, grad phi> = 2 int phi g. QED (In general the minimum over A is an infimum.)
**Feasible rho.** (i) grad r_k (x) grad r_k / 2E_k with phi = (|grad r_k|^2/2 - E_k r_k^2)/2E_k; value -E_k'/2E_k. (ii) Mixtures. (iii) grad f (x) grad f for ANY solution of L f = h(f), and (F'(|grad f|)/|grad f|) grad f (x) grad f for critical points of int F(|grad f|) - G(f). So extremals of the log-Sobolev and similar inequalities are feasible too. (iv) In one variable every rho >= 0.
**When tight for level k:** if and only if an optimal A has S grad r_k = c* grad r_k wherever grad r_k is not 0.
| Case | c* against the true value | Status |
|---|---|---|
| Gaussian, quadratic perturbation commuting with it | equal | PROVED |
| product of independent factors | c* = largest c* of a factor (embed rho_i in the dual) | PROVED; CHECKED 8.008 |
| symmetric double well, tunnelling e^(-2 b phi(0)) | C pointwise = 4 phi(0), true 2 phi(0): **factor 2** | MODEL (leading order) |
| one plaquette, b = 8 | C pointwise 2.48, true -0.013 | CHECKED |
| two coupled rotors (k = 0.5), b = 2, 3, 4 | C pointwise 8.3, 7.5, 7.1 (grids of 30 to 42), with canonical A = grad(phi) 12.8, 14.5, 15.5; true -0.044, -0.030, -0.016 | CHECKED |
Grid values for two rotors are too low by up to 10 per cent: b = 4 gives 6.9, 7.1, 7.35, 7.8 on 36, 42, 48, 60 points.

## 4. Rare fields
**Theorem 3 (trace). PROVED.** At a critical point x of W every admissible A has tr S(x) = 2g(x) = -d log nu_b(x)/db. Hence c* >= 2g(x)/N. If the symmetry group fixing x acts irreducibly on the tangent space and fixes no vector, the invariant A has S(x) = (2g(x)/N) 1. Proof: div_nu A = tr S - A.grad W. QED
So adding B with div_nu B = 0 cannot change the trace. Compare curvature: at the field A* with all U_p = -1, the trace of Hess W is at most -b^2 |P|. Here it is 2g, of order 1 per direction. The freedom in A cures the divergence, not the obstruction.
**Theorem 4 (cuts). PROVED, with the Agmon upper bound for psi_0 QUOTED.** Let R be a closed codimension-k cycle in M that is not homologous to 0. Then for every fixed lattice
   liminf (1/b) int^b c* >= (2/k) min_R phi,   phi(x) = Agmon distance = min over paths from {V = 0} of int sqrt(V/2)|dx|.
Proof. If |D Phi| <= l, a cycle R_1 and R_0 = Phi^(-1)(R_1) satisfy int_(R_1) nu_b' >= l^(-k) int_(R_0) nu_b, because det D Phi is at most its value along R_0 times l^k. The least value of int_R nu_b in a non-zero class at the starting b is positive. At the end it is at most Vol(R) e^(-2b(min_R phi - eps)). QED For gauge-invariant R the horizontal strain is enough: the normal directions of R are horizontal.
**SU(2), any lattice of period at least 2:** R = {U_p = -1}, k = 3 (non-zero class: move one link of p). |d theta_p| <= |dx| and V >= 2 sin^2(theta_p/2) give phi >= 2. So the mean of c* is at least 4/3 and **the pointwise C has mean at least 8/3 = 2.667.** True C at fixed lattice and large b need not be large (one plaquette: -0.003 at b = 16).
**Compact U(1):** k = 1, pointwise C at least 8, although photons need C = 0.
| Exact one-patch models (class functions of SU(2), A unique, S(-1) = -(1/3) d log nu(-1)/db) | b = 1 | 2 | 4 | 8 | limit |
|---|---|---|---|---|---|
| one plaquette, 4 links: pointwise C | 1.49 | 1.65 | 2.24 | 2.48 | 8/3 |
| **one free link, neighbours frozen to 1 (4 plaquettes): pointwise C** | 8.96 | 9.92 | 10.32 | 10.50 (exact S: 10.50) | **32/3** |
| the same, true C, k = 1 | -0.229 | -0.050 | -0.011 | -0.003 | 0 |
**Larger lattices, numerical paths (upper values of phi, L = 3, 4; agmon.py, dislocation.py):** min phi on U_p = -1: 2.71 to 2.76, so 4 phi/3 = 3.6 to 3.7 < 4.0376. All U_p = -1: 2 phi/N_h = 1.19 to 1.23. One link flipped: 6.40 to 6.43.
**Failed attempt, kept.** I wanted 2 x 2phi/3 = 8.6 from the flipped link as a critical point with 3 unstable directions. The test refutes this: on the ridge phi still falls by 1.0 within distance 0.5 (dislocation_ridge.log). Withdrawn.
**OPEN and cheap:** a better cut in the class of {U_p = -1}, {U_p = -exp(k B)} with B the flux of the neighbouring plaquettes. min phi > 3.03 on it would exclude C < 4.0376 on every fixed lattice. cut.py is written but gave no output, not even its gradient check. **Not computed:** the machine's load governor paused the job (load above 48); I did not resume or relaunch it, and ended it by PID.
**Instantons. MODEL.** For lattices much larger than sqrt(b): slice density of midpoints of size rho ~ rho^(10/3) exp(-2 pi^2 b (1 - kappa/rho^2)). It has a critical size of order sqrt(b); the unstable directions are the crossing direction and rho. So 2g = 2 pi^2 shared by at most 2 directions: c* >= pi^2, C >= 2 pi^2 = 19.7.
**How rare.** A slice of side 1/m has about e^(8.08 b) sites. U_p = -1 has weight e^(-2 phi b) with 2 phi between 4 and 5.5, so it occurs in a TYPICAL field of a physical volume; instanton midpoints at lattice scale (e^(-19.7 b)) do not (MODEL). A supremum over typical fields already sees the first kind.

## 5. Other kill tests
| Test | Result |
|---|---|
| **(a) Tilted double well** (line) | A is unique, so there is no better choice. 2 sup S = 5.35, 233, 340 (one-sided) against 0.149, 3.61, 4.00. With the opposite tilt 5.13, 201, 275, although the levels RISE (true -0.15, -3.6, -4.0) |
| (a), averaged form of section 7 | C(tau) at tau = 1/E_1: 0.82, 95, 143; at 10/E_1: 0.22, 17.6, 25.2. **Not cured by small tau:** near a level crossing the pointwise method is useless |
| **(b) Rare fields** | section 4: order 1 instead of order b^2, not 0 |
| **(c) Free photons, massive free fields** | nu_b = Gaussian of width b^(-1/2), A = -x/2b, S = -1/2b, **C = 0 exactly, every volume. PROVED.** Compact U(1): C pointwise >= 8 from rare fields |
| **(d) theta = pi** | Outside the hypotheses: H is not real. Ring with flux a: H = (p-a)^2/2, abs(psi_0)^2 = 1 for all a, but the gap 1/2 - a closes at a = 1/2. A = S = 0 would predict a constant gap. **PROVED: the vacuum law alone is not enough there; reality of H does the work** |
| **(e) Transition** | c* >= -E_1'/2E_1 always, so it blows up where the gap closes faster than exponentially in b; also seen in (a) |

## 6. Locality
**PROVED.** Independent factors: no growth. Free fields: S = -(1/4) D^(-1/2) D' D^(-1/2) for commuting D, D'. Mass term: |S| = 1/(4 m^2), kernel decaying like the propagator, no volume.
**CHECKED, ring of N rotors in a field (coupling 0.5), sup C:**
| b | canonical A, N = 1, 2, 3, 4 (5) | best A found, N = 2, 3, 4 | grid points per angle for best A |
|---|---|---|---|
| 1 | 6.3, 8.5, 11.3, 11.5 (11.5) | 7.8, 9.5, 9.3 | 16, 16, 10 |
| 2 | 8.0, 12.8, 20.5, 23.7 | 8.0, 8.2, 8.0 | 16, 16, 10 |
| 3 | 8.0, 14.5, 24.1, 31.4 | 7.7, 7.2 | 18, 18 |
The canonical A = grad(phi) grows with N at rare fields (all angles near pi), and there |S_1j| does not decay with distance. The best A does not grow for N <= 4. On typical fields (nu > e^(-4) of its maximum) C is -0.02 to -0.07 at b = 2, 3. Coarse grids, N <= 4: evidence only.
**Proposition 5 (local criterion). PROVED (geometric series).** Suppose there are R, s, q < 1 such that for every volume, block x and mean-zero source f on the ball B(x,R) with norm at most 1, some A_f moving only links of B(x,2R) has (1/2) div_nu A_f = f - sum_y f_y, with f_y a source at y, sup_x sum_y |f_y| <= q, sup_y sum_x |f_y| <= q, and row sums of S(A_f), summed over x, at most s. If also g = sum_x g_x with |g_x| <= G, then c* <= s G/(1-q) for every volume.
**Is it a statement on one patch? No.** W = -log psi_0^2 and g = L^(-1)(V - <V>) are not local. One needs in addition, for every volume, that grad W and g are sums of local terms with uniform tails. That is a mixing statement about the slice law, on a patch at least as large as 1/m.
"Every surrounding field" also costs the constant: one free link gives 32/3 (section 4). At best this route gives a finite C, a lattice gap at each b, not form 2.

## 7. The averaged version
**Proposition 6. PROVED.** L_1 = Laplacian on 1-forms, L_1 grad = grad L. If for some real c, some tau >= 0 and every f:  E<grad f, S grad f> <= c E|grad f|^2 + tau E<grad f, L_1 grad f>, then **-d log m/db <= 1/b + 2c + 2 tau e(b)**, e(b) = b m/4. Proof: put f = r_1, L_1 grad r_1 = e grad r_1. QED
- tau is a time: S is averaged along the vacuum diffusion for a time tau before the supremum is taken. The price is small as long as tau e << 1.
- CHECKED, tau = 10/b^2: one free link -0.05 instead of 9.9 (b = 2), -0.01 instead of 10.3 (b = 4); two rotors -0.030 instead of 14.5 (b = 3), canonical A. These use the lowest 12 to 70 levels, so they are lower estimates of the form bound.
- Fields with one unstable direction leave an almost-zero mode of L_1. For gauge theory it is not a gradient (closed forms only are needed, and a multiple of d*d is free): expected harmless, MODEL. In the double well it IS grad r_1, which is why (a) is not cured.
**Weights of the box test. PROVED (identity).** Let G_T(x) = sum_k e^(-T m_k) grad r_k (x) grad r_k, the mixed derivative on the diagonal of the kernel of the vacuum diffusion. Then for t(T) = sum_k e^(-T m_k):
   dt/db = (T/b) sum_k m_k e^(-T m_k) + (4T/b) int tr(S G_T) dnu.   So the weakest sufficient condition for the box is **int tr(S G_T) dnu <= c int tr G_T dnu**: one number, the mean strain in the law of closed loops of length T.
This is weaker than any pointwise bound and gives rare fields only their weight. But it is exact, so by itself it is a restatement of the flow of t(T).
**How much is Proposition 6 a restatement?** Suppose the first level is simple and obeys the flow with constant c, E<grad r_1, S grad r_1> <= c E|grad r_1|^2. Then for every eps > 0 the hypothesis holds with c + eps - tau e in place of c, tau = (sup S - c + (sup|S|)^2/eps)/(e_2 - e_1) (complete the square on the complement of grad r_1), and the conclusion loses only eps. So at tau >= K(eps)/(e_2 - e_1) it IS the flow again; at tau << 1/e it is stronger, more local, and has content.

## 8. Prior art
Contraction principle, eigenvalues under Lipschitz maps: E. Milman, [arXiv:1508.00606](https://arxiv.org/abs/1508.00606); Kim and Milman, arXiv:1002.0373 (quoted through RESPONSE.md). Search summaries only, not opened: Mikulincer and Shenfeld, [arXiv:2201.01382](https://arxiv.org/abs/2201.01382), Lipschitz transport along heat flows; [arXiv:2605.24705](https://arxiv.org/abs/2605.24705), spectral obstructions to contracting transport maps. The last may contain parts of section 4. Two searches found no source for Theorem 2; it is standard convex duality. Agmon estimates: Agmon, Simon (from memory).

## 9. Verdict on "vacuum only"
- **Easier?** No. The exact identity is the flow again. The pointwise version is strictly stronger than the gap flow, and it fails with the constant form 2 needs: PROVED for patches with every surrounding field, MODEL on large tori. A finite constant is OPEN.
- **What is gained:** the sharp form of the obstruction (2g over the number of unstable directions), a dual to test any proposed A, and a version (Proposition 6) in which rare lattice-scale fields drop out.
- **First step a real attack would have to prove:** the hypothesis of Proposition 6 with 1/b + 2c + 2 tau e < 4.0376 in the mean, tau = kappa/e with kappa small, for a periodic box of side about 1/m, uniformly in the lattice spacing. It is on one patch only after a separate argument removes the volume, and its coupling is of order 1 at the scale that matters. Weak-coupling scales give strain of order 1/b(l) and are not where the 2.692 is decided (MODEL). This is (E) of FLOW in new words.
- **A smaller true step:** the same for a box where b(l) is large (expected C = 1/(3 b(l)), MODEL), uniformly in the cutoff. One patch, weak coupling throughout, but it does not touch the core.
**Next attacks, in order:** (1) run cut.py: is min phi > 3.03? That would turn "MODEL" into "excluded on every fixed lattice". (2) Upper bound: a local A for rings of rotors with sup C proved uniform in N. (3) Proposition 6 for the small box.

## 10. Self-review
- Theorem 4 is a statement as b -> infinity on a fixed lattice. The order "volume first" is not covered; 8/3 there is MODEL.
- The horizontal version of Theorem 4 uses smooth equivariant A; reducible fields are avoided by integrating over R in M, not in the quotient.
- phi values come from local minimisation, so they can only overestimate phi; the proved bound is phi >= 2.
- Best-A values are optima on a grid; between grid points the strain can be larger. SOCP (two.py) and smoothed descent (chain_opt.py) agree to about 5 per cent at equal b.
- **Resources.** One batch (first runs of two_form.py, chain.py, dislocation_ridge.py, 09:0x) was started at 30 per cent free memory, below the 35 required: my error, no visible damage. Three earlier runs (second onevar.py, agmon.py, first two.py) were started without a fresh reading (45 before, 57 after). Later runs go through gate.sh.
- A first version of two_form.py had two bugs (odd levels dropped, factor 2 pi); numbers above are from the corrected run, checked against the exact first level.
Files: onevar, two, two_form, chain, chain_opt, agmon, dislocation, dislocation_ridge, cut (.py, .log), gate.sh.

## Revision 1 (23 Dec 2026, coordinator, after ../leads/referee_vacuum/REPORT.md, written independently of this text)

1. **The pointwise certificate cannot give the constant of form 2, for a reason about levels and not only about rare fields.** One field A bounds ALL levels at once. A flux string around the box has energy (string tension) x (length); at fixed lattice length this falls at -d log E/db = 2 C_0 = 5.38, because the string tension scales like the square of the gap. That is above the allowed 4.0376. PROVED: the certificate is at least the largest rate of any level. MODEL: confinement and the scaling of the string tension, so that such a level exists at weak coupling and large volume.
2. Restricting S to horizontal directions removes states with static charges, not the flux strings.
3. In one dimension the certificate can be arbitrarily bad while no level moves at all (symmetric double well, odd perturbation: 61 to 3.5 x 10^11).
4. For one SU(2) plaquette the certificate is nearly sharp (within 1.12 to 1.38 for b = 2 to 36).
5. The weakest form that is not killed is the bound on S restricted to the low, gauge-invariant states without flux. It is no longer pointwise and is close to the gap flow itself.
This line is closed: it does not lead to the open statement.
