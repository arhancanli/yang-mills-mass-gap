# RESPONSE: how much does the box number move when the action is changed locally?

Lane response, 23 Dec 2026, first version 08:44 (+04). PROVED = full argument here, NOT REFEREED. QUOTED, CHECKED (floating point), MODEL, OPEN as usual. No novelty is claimed.
Uses ../two-ends/TWO_ENDS.md (Theorems 1, 3, J), ../prior-art/overlap/OVERLAP.md (Theorem 1), ../two-ends/remainder/REMAINDER.md, ../leads/referee_response/REPORT.md (counterexample, exact identity, hypothesis (H)), ../coarse/referee1/REPORT.md.
Notation: V = one-slice volume (2T)^3, V_T = T V = 8T^4 sites of the box B_1. x_k = e^(-E_k) = lambda_k/lambda_0, t(n;w) = sum_(k>=1) x_k^n, P(T) = 2 log(1+t(T)) - log(1+t(2T)). Perturbed action: S' = S + sum_x e_x, eps = half oscillation of e_x.

## 0. Verdict

1. **The theorem as wanted (only hypothesis: the reference passes with a margin) is FALSE**, for every local norm. The coordinator's second window found this first; my own exact Ising run agrees. The right general statement has the volume of the box in it and is **sharp**: t'(T) <= e^(2 V_T eps) t(T) (Theorem G). Ising in a weak field reaches it up to 1.3 per cent.
2. **Volume-free theorems, PROVED under extra hypotheses:**
   - *Theorem C.* Lattice scalar field, isotropic, any dimension: reference free, perturbation any function V of the fields of one slice with Hess V >= -delta. Then t'(n;w) <= t(n;w) of the free field with m^2 lowered by delta, for all n and all volumes. Sharp.
   - *Theorem L.* Continuous time: E_k'/E_k = e^(+-eps_rel) with eps_rel = h/(2 kappa^2) + 3 g tau/(2 kappa^3), if the vacuum law is *diagonally dominant at every field* (kappa, tau), h = curvature and g = gradient of the perturbation, both local.
3. **A passing box does not give the extra hypothesis**, neither at the same size nor from a smaller one (section 4). It gives decay inside the box, but only down to the square root of t at half the box (Lemma D).
4. **Theorem J.** Under a passing box alone the allowed error is at most 1.7e-4 (T = 4) to 2.7e-3 (T = 2) half oscillation per block site: **the plan stays dead by a factor of at least 27 (T = 2, threshold 0.058) to 1000 (T = 4, 1/46)** against 0.18, and no cleverer proof from these hypotheses alone can change that (2D example exact, 4D by the same mechanism, MODEL).
   Under (H), with the constant of the plaquette term, the last sub-step may have 0.59, 0.30, 0.23 (T = 2, 3, 4) in sup norm: 0.18 fits. In the one-link rms norm it may have 0.08, 0.04, 0.03: 0.26 does not fit, by 3 to 8.
5. **Many steps.** Errors add in log(energy), not in P (Theorem K). Only the *mean loss per step as b -> infinity* counts: 0.0858 in b, that is 0.231 in log(energy). **At bounded b no accuracy is needed at all, only a finite constant uniform in the volume.** But at large b every purely local norm fails by a factor 12 to 24, growing like b^(1/2), because the plaquette direction is amplified by 2.69 b.
6. **So the plan is not revived.** What changes is the request: section 7.

## 1. Intuition

- *Why a volume-free bound should hold.* An excited state of the box differs from the vacuum in a bounded region. The perturbation energy of the rest cancels.
- *Extremal example.* A state that differs everywhere: a second vacuum. Its energy h V may be far above everything the box sees, and a change of h by eps moves it by eps V.
- *Which hypothesis does the work.* No state of small energy with a large content of e. This is what "frustration-free, local gap, topological order" secure in the stability theorems of Bravyi, Hastings, Michalakis; Michalakis, Zwolak; Nachtergaele, Sims, Young (QUOTED from memory; by a search summary, not read, arXiv 2607.08686 of July 2026 still names local topological order or frustration-freeness as the assumptions of the known theorems; short search only).
  In the vacuum representation a continuous-time lattice Hamiltonian IS frustration-free: H = (1/2) sum_l grad_l* grad_l on L^2(nu), nu = |vacuum|^2. What is missing is the *local gap*: a gap for patches with every field around them.
- *Units.* eps_rel is a pure number (relative change of energies). eps is per site. Their ratio is a correlation volume, or 1/kappa^2 for a curvature.
- *Limits.* Free fields: exact. Marginal couplings: the vacuum of a free photon does not react to b at all; for SU(2) log E moves by 2.69 per unit of b. No local norm sees this difference.

## 2. What a passing box gives by itself

**Theorem G (general bound). PROVED.** T >= 0 trace class, T' = e^(-v/2) T e^(-v/2), v a real function of one slice, |v| <= a after subtracting a constant (a <= V eps for v = sum e_x). Then e^(-2a) x_k <= x_k' <= e^(2a) x_k for every k, hence **t'(n) <= e^(2na) t(n)**; at n = T: e^(2 V_T eps).
*Proof.* With g = e^(-v/2) f: <f,T'f>/<f,f> = <g,Tg>/<g,e^v g>, within e^(+-a) of <g,Tg>/<g,g>. Min-max. QED
*Gain* over Theorem 1 of TWO_ENDS: the error multiplies t instead of being added to P. *Restriction:* one-slice terms, two theories with T >= 0. Exact blocked actions and lists are not of this form in general.

**It is sharp.** 2D Ising, ring of 2T sites, ordered, field h tuned to P0; perturbation: a change of h (CHECKED, ising.py, exact spectra):
| T, K | P0 -> P1 | h | true tolerance | (G) | ratio | P at h = 0 |
|---|---|---|---|---|---|---|
| 5, 0.8 | 1/92 -> 1/46 | 0.0523 | 0.00702 | 0.00693 | **1.013** | 0.693 |
| 4, 0.8 | 1/92 -> 1/46 | 0.0819 | 0.01101 | 0.01083 | 1.016 | 0.693 |
| 3, 0.8 | 1/92 -> 1/46 | 0.1472 | 0.02020 | 0.01925 | 1.049 | 0.696 |
| 5, 0.6 | 0.029 -> 0.058 | 0.0440 | 0.00750 | 0.00693 | 1.082 | 0.698 |
The reference passes at T and at every multiple (P(4T) of order 1e-9). Its relative constant is |E_1'|/E_1 = 1/h exactly: no volume in it, but a passing box bounds it only by 2 V_T/log(1/t). So continuity in the parameter does not close the argument: P stays small while the constant is as large as the volume.
**Consequence.** Any theorem with the hypotheses "T >= 0, all sides equal, passes with margin" and a local size of e allows at most about log(t_1/t_0)/(2 V_T).

**Theorem V (mean square, square root of the volume). PROVED.** Let P(s) = 2 f_1(s) - f_2(s), f_j = log Z_j(s), be >= 0 on [-r, 1+r], M = sup |P''|, and r >= (2 P/M)^(1/2). Then |P'| <= (2 P M)^(1/2), so **P(1)^(1/2) <= P(0)^(1/2) + (M/2)^(1/2)**. P'' = 2 Var_1(E) - Var_2(E), E = sum e_x; so M <= 16 T^4 sigma^2, sigma^2 = the larger variance per site of E in the two boxes along the path.
*Proof.* 0 <= P(s+u) <= P(s) + u P'(s) + M u^2/2 at u = -P'/M has discriminant <= 0 (Glaeser's inequality). QED
Terms of any extent in time, rms instead of sup; needed: P >= 0 on a slightly larger path (for example reflection positivity), and the variance along the path. *Refinement:* if |2 Var_1 - Var_2| <= A^2 P along the path, then |d log P/ds| <= 2^(1/2) A, no volume. For one particle A = T |dm/ds|: right up to the factor 1.41. This is a hypothesis on two variances that can be measured. CHECKED: 40 Ising paths, largest ratio 0.81; the constant 0.7 in place of 1 fails 47 times.

**Lemma D (inside the passing box). PROVED.** Z a function of the set of sides, all transfer operators >= 0. On B_1 = T x (2T)^3 read a LONG side as time: t(2T; (T,2T,2T)) <= t(T; (2T)^3) =: t. Hence for functions F, G of single slices orthogonal to a long side, |F|,|G| <= 1, at distances a and 2T - a:
   |Cov_(B_1)(F,G)| <= t^(a/2T) + t^(1-a/2T) + 4t;  on B_2, in every direction: t^(a/T) + t^(2-a/T) + 4 t^2.
*Proof.* Let mu_0, lambda_0 be the top eigenvalues for the sections (T,2T,2T), (2T)^3. Tr K^(2T) <= (Tr K^T)^2 for the box N x (2T)^3 cut in half, N -> infinity: lambda_0 <= mu_0^2. Z(B_1) = mu_0^(2T)(1 + t(2T;(T,2T,2T))) = lambda_0^T (1+t). This is the first claim.
Covariance: write K/mu_0 = P_0 + K_1, |F^| <= 1 in operator norm; the two mixed terms are <= x_1^a, x_1^(2T-a) with x_1^(2T) <= t; the term with K_1 twice is <= Tr K_1^(2T) by Hoelder; the normalisations cost 3t. On B_2, t(2T;(2T)^3) <= t^2. QED (CHECKED: 72 Ising cases, largest ratio 0.59.)
*Reading.* So a passing box does control local observables inside itself, with a rate log(1/t)/(2T) along every long axis. At P = 1/92 this is 5.2/(2T), and at half the box the bound is only 0.17. A sum over the box is thus smaller than the volume by a factor of about 6, not by a power. The Ising example says that this cannot be improved.

## 3. Volume-free theorems

**Theorem C (free reference). PROVED, using three quoted facts.** Slice fields phi in R^N, T_D = e^(-phi D phi/4) e^(Laplacian/2) e^(-phi D phi/4), D > 0 (isotropic lattice scalar: D = -Laplacian + m^2). Let V be any function of one slice with **Hess V >= -delta D_1** as matrices at every field, D_1 >= 0, D - delta D_1 > 0. For T' = e^(-V/2) T_D e^(-V/2):
   **E_1' >= E_1(D - delta D_1), sum_(j<=k) E_j' >= the same sum for D - delta D_1 (every k), and t'(n) <= t(n; D - delta D_1) for all n > 0.**
 In continuous time this holds for each k separately: E_k' >= (1-delta)^(1/2) E_k for D_1 = D, and E_k' >= (1 - delta/m^2)^(1/2) E_k for D_1 = 1.
*Proof.* (1) Move the Gaussian part into the reference: D -> D - delta D_1, V -> U convex. T_D = const e^(-H_c), H_c harmonic (Mehler), in coordinates where its kinetic term is -Laplacian/2, U still convex.
(2) Let psi be the vacuum of T', psi^f_t = e^(-tH_c) e^(-U/2) psi, psi^b_t = e^(-(1-t)H_c) e^(-U/2) psi, nu_t = psi^f_t psi^b_t/lambda' for 0 <= t <= 1. Each factor is the Gaussian vacuum times a log-concave function, because multiplication by e^(-U/2) and the Mehler kernel preserve this (QUOTED: Prekopa; Brascamp and Lieb). So nu_t = (log-concave) x nu_G.
(3) QUOTED (Caffarelli; for this metric Kim and Milman, reverse heat flow, arXiv 1002.0373): there is Phi with Phi_* nu_G = nu_t and |D Phi| <= 1. Hence by min-max the k-th eigenvalue of the form (1/2) E|grad f|^2 in L^2(nu_t) is at least that for nu_G, which is E_k^G (principle: E. Milman, arXiv 1508.00606; both papers quoted from memory and abstracts).
(4) For r in L^2(psi^2) let R_t = e^(-tH_c) e^(-U/2)(psi r)/psi^f_t. Then d/dt E_(nu_t) R_t^2 = -E_(nu_t)|grad R_t|^2, and R_1 = lambda'^(-1) psi^(-1) T'(psi r). For k+1 functions the Gram determinant decays at least at the rate 2 sum_(j<=k) E_j^G (Ky Fan). So prod_(j<=k) x_j' <= exp(-sum_(j<=k) E_j^G) for every k; Weyl's majorisation gives t'(n) <= t_G(n). QED
*CHECKED (thmC.py):* 617 random V, one and two sites, not convex: no violation, equality approached to 1.8e-6 (flat cosine); PLANTED 0.9 delta: 147 of 150 violated.
*Size.* 4D box, V = delta sum cos(phi_x), so eps = delta (free.py):
| T | delta allowed, P from 1/92 to 1/46 | TWO_ENDS Theorem 3 formula | true first-order response / bound |
|---|---|---|---|
| 2 | 32 | 3.0e-4 | 0.995 |
| 4 | 2.6 | 1.9e-5 | 0.973 |
| 8 | 0.27 | 1.2e-6 | 0.940 |
| 16 | 0.052 | 7e-8 | 0.930 |
Not covered: terms that couple two time slices (they change the kernel, not a slice function): OPEN for all k.

**Lemma T (exact, continuous time). PROVED.** H = -Laplacian/2 + U on R^N (or on a compact Riemannian manifold), vacuum law nu = e^(-W), L = H - E_0 on L^2(nu), v a perturbation, g = L^(-1)(v - <v>). For ANY vector field A with (1/2) div_nu A = g and every eigenfunction r_k, normalised in L^2(nu):
   **dE_k/ds = <k|v|k> - <0|v|0> = -E_nu[ <grad r_k, S grad r_k> ],  S = symmetric part of DA.**  So |dE_k/ds| <= 2 sup|S|_op E_k.
*Proof.* K = A.grad + g is antisymmetric in L^2(nu) and K1 = g. [L,K] has the principal symbol of B = -div_nu(S grad). [L,K] - B is real, self-adjoint and of order <= 1, so it is multiplication by its value on 1, which is L g = v - <v>. Finally <r_k,[L,K] r_k> = 0. QED (CHECKED in one and two variables, virial.log, lemmas.log.)
*Meaning.* The vacuum part has cancelled exactly. This is the relative form bound in a version that is not empty (compare REPORT section 3: without the commutator it forces the vacuum to be an eigenvector). S is an N x N matrix built from local pieces; its operator norm carries no volume when A is quasi-local.

**Theorem L (local criterion). PROVED for R^N, continuous time.** Suppose along the whole path, *at every field*, M = (1/2) Hess W satisfies M_ll - sum_(l' not l)|M_ll'| >= kappa > 0 for all l, and sup_a sum_(l,b) (1/2)|W_lab| <= tau. Let h >= |Hess v|_op and g >= sup_l |d_l v|. Then with
   **eps_rel = h/(2 kappa^2) + 3 g tau/(2 kappa^3):  e^(-eps_rel) E_k <= E_k' <= e^(eps_rel) E_k for all k, so t'(n) <= t(e^(-eps_rel) n).**
*Proof.* A = grad phi, phi = -L^(-2)(v - <v>) = -integral t e^(-tL)(v-<v>) dt. With the vacuum diffusion dX = dB - (1/2) grad W dt: Hess e^(-tL)v = E[DX^T Hess v DX + grad v . D^2X]. Dominance gives |DX^T| <= e^(-kappa t) both as operator norm and row sum. D^2X[xi,xi] is driven by -(1/2) W'''(DX xi, DX xi), so |grad v . D^2X| <= g tau |xi|^2 integral_0^t e^(-kappa(t-u)) e^(-2 kappa u) du. Integrate with weight t: |Hess phi| <= h/(4 kappa^2) + g tau (1/(4 kappa^3) + 1/(2 kappa^3)). Lemma T, then integrate in s. QED
Sharp for free fields (mass term: eps_rel = delta/(2 m^2)). CHECKED for two coupled variables: true 0.254, 0.274, bound 0.72, 1.17 (log cosh potential); 0.404 and 0.529 (Gaussian, cosines).
*What dominance at every field excludes:* two wells, hence a second vacuum. In one double well with tilt 0.02 the constant 2 sup|S| is 5, 233, 340 at mu = 2, 3, 4, while max|E'|/E is 0.15, 3.6, 4.0.

## 4. Hypothesis (H) and the box

**(H)** (REPORT): every state that carries weight in P has |<k|E|k> - <0|E|0>| <= K eps per time step. **Lemma H. PROVED:** if (H) holds along a path of theories with T_s >= 0, with K for the average over the weights x_k^T/t, then t'(T) <= e^(T K eps) t(T). (d t/ds = -T sum x_k^T E_k'.) Lemma T gives K eps <= 2 sup|S| x (mean energy) and so (H).

**1. Does (H) follow from a smaller passing box? No.**
- *From the box T itself:* only K <= 2V = 16 T^3, and this is attained (section 2). Phases with excess density below 4.2/V_T are invisible: 0.033, 0.0065, 0.0021 per site at T = 2, 3, 4.
- *From a box l < T:* rigorous is only the detour: if the perturbed theory passes at l, it passes at T. So the tolerance is (G) at the smallest passing box, log(t_1/t_0)/(16 l^4), and this is again sharp. In the two-phase picture the relative constant is |E'|/E <= 2 eps x 8 l^4/4.2 (MODEL).
- *In the plan there is no smaller box:* T = T*(b_0) is by definition the first size that passes.
- A bound on phases of small excess density would do it, but that bound IS the extra hypothesis: a gap for patches with every surrounding field. I know no form of it that follows from one periodic box; by the Ising example none exists for general theories.
**2. Which sizes matter.** The reference must obey (H) at the size T of the test only, and the conclusion is needed at that size only: larger boxes follow by the passing theorem. No statement for all volumes is needed for the join. For Theorem K below, all volumes are needed.
**3. Constants at T = 2, 3, 4.** For the plaquette term, e = db x sum(1 - w): d log P/db = 7, 14, 18 (EVIDENCE, ESTIMATE), 6 db = half oscillation per site. So C = T K = 1.2, 2.3, 3.0 and K = 0.58, 0.78, 0.75 per unit of eps. **Every constant valid for all local terms must be at least this large.** Whether another local term is worse is not known (lane response-mc).

## 5. Kill tests

| Test | Result |
|---|---|
| Ordered Ising in a weak field (favours the other vacuum) | general claim false; (G) sharp to 1.3 per cent; Theorem L excluded by its hypothesis, as it must |
| Ising near P = 0.029 -> 0.058, w = 10, T = 5 (exact) | tolerance per site 0.0275 (nearest neighbours, both directions), 0.107, 0.086, 0.127 (one-slice: nearest, second neighbours, four spins). Using C = max\|E_k'\|/E_k as in Lemma T: 0.0276, 0.085, 0.059, 0.114, always on the safe side for one-slice terms, C = 6.1, 2.0, 2.9, 1.5. (G): 0.0069 |
| Volume, Ising K = 0.2875, w = 4, 6, 8, 10 | C = 2.30, 2.71, 2.82, 2.85 (nearest), 3.0, 4.0, 4.3, 4.4 (second): settles, no volume. K = 0.40 (xi = 8.5): 3.3, 5.3, 6.8, 8.1: grows until w exceeds xi, like 1/gap |
| Free field, small mass term | exact: eps_rel = (1/2) log(1 + delta/m^2) for the constant mode, bound delta/(2 m^2) |
| Massless field, gradient perturbation | (1-delta)^(1/2), uniform down to zero energy; in the box delta = 0.30, 0.18, 0.14, 0.14 allowed at T = 2, 4, 8, 16 |
| Quartic term, first order | dP/dlam = 3 x 16T^4/2 x (c_2^2 - c_1^2), equal to the effect of a mass shift 12 c to all digits shown: dlogP/dlam = -0.16, -3.6, -22 at T = 4, 8, 16, while the count is 8e3, 1.3e5, 2.1e6. lam > 0 is convex: t' <= t by Theorem C, no smallness needed |
| Term on ONE time slice, Ising | tolerance 0.76, 0.59, 0.65 against 0.107, 0.086, 0.127 for all 5 slices: 5 to 7 times more, that is one slice's share of the bulk response, not free |
Against the examples of coarse section 6: theirs 0.036 is a linear estimate; exact is 0.031 (w = 8) and 0.0275 (w = 10). Theorem 3 of TWO_ENDS gives about 8e-4 there, (G) 7e-3 to 1.1e-2 for one-slice terms.

## 6. Many steps

**Lemma W (wide sections). PROVED.** Theories as in OVERLAP Theorem 1. For a >= 2s: p(s;(2a,..)) <= 2 p(s;(a,..)) + p(2s;(2s,..)), with p(n;w) = 2 log Z(n;w) - log Z(2n;w). So after i doublings of sides starting from (2s)^3, p <= 3^i p(s;(2s)^3).
*Proof.* log Z(s;2a) <= 2 log Z(s;a) (trace of a square), and 2 p(s;a) + [2 log Z(2s;a) - log Z(2s;2a)] = 4 log Z(s;a) - log Z(2s;2a). The bracket is p in the direction a at time a >= 2s; p decreases in time, so it is <= p(2s; section with one wide side less) <= p(s; the same). QED (CHECKED: ratio 0.995 at most; 1.5 in place of 2 fails.)

**Theorem K (chain with errors). PROVED, relative to OVERLAP Theorem 1.** Let A_0, ..., A_J be theories with T_j >= 0 and suppose
   (E_j)  t_(A_j)(2n; 2w) <= t_(A_(j+1))(e^(-eps_j) n; w)  for all real n >= 1 and all sections w,
 and let A_J be isotropic and pass at L >= 256: P <= 0.058. Then A_0 passes at size 2^J R s, R = the first power of 2 above e^Sigma, Sigma = sum eps_j, s = O(L (Sigma + 1)).
*Proof.* Iterate: t_(A_0)(2^J n; 2^J w) <= t_(A_J)(e^(-Sigma) n; w). Take n = R s, w = (2Rs)^3, time >= s, and use Lemma W: p <= 2 R^4.76 e^(-0.01 s/L). QED
**So errors add in the logarithm of the energies.** Form (c) needs limsup (J log 2 + Sigma)/b < 4.0376:
- drop 0.2575 per step and mean error eps: eps < (1/2) log 2 = **0.347**; the same allowance written as loss of coupling: **0.0858 per actual step = 0.231 in log(energy)**;
- **steps at bounded b are finite in number and cost only a constant factor, whatever their eps_j < infinity.** There one needs a comparison of energies with *some* constant, uniform in the volume, for the exact block theory and the list. This replaces the demand 1e-5 to 1e-6. At the end A_J still needs one certified box.
(E_j) with eps_j = 0 and exact blocking is an identity, so nothing is lost in the exact step. (E_j) is a statement at all volumes; for it a uniform hypothesis like (H) at all sizes is needed.

## 7. Back to Theorem J: allowed error per block site

One comparison at the end of the chain, P_H = 1/92. Half oscillation per site, except rows marked rms.
| | T = 2, to 1/46 (to 0.058) | T = 3 | T = 4 | measured, b = 2.3, one sub-step |
|---|---|---|---|---|
| Theorem 1 | 2.1e-5 (9.2e-5) | 4.2e-6 (1.8e-5) | 1.3e-6 (5.8e-6) | 0.18 |
| Theorem 3 (proved for T >= 4; formula elsewhere) | 3.0e-4 (7.0e-4) | 5.9e-5 (1.4e-4) | 1.9e-5 (4.4e-5) | 0.18 |
| (G), one-slice terms; **best possible from a passing box** | 2.7e-3 (6.6e-3) | 5.3e-4 (1.3e-3) | 1.7e-4 (4.1e-4) | 0.18: too large by 67 (27), 340 (140), 1070 (440) |
| (V), rms per site of the sum | 3.8e-3 (1.2e-2) | 1.7e-3 (5.4e-3) | 9.5e-4 (3.0e-3) | up to 0.37 (ESTIMATE, additive in links): too large by 30 to 390 |
| (H): K eps at most | 0.35 (0.84) | 0.23 (0.56) | 0.17 (0.42) | |
| (H) with K of the plaquette, sup | **0.59 (1.44)** | **0.30 (0.72)** | **0.23 (0.56)** | 0.18 fits, margin 3.3, 1.6, 1.3 (8, 4, 3) |
| the same, rms change under one link move | **0.08 (0.20)** | **0.04 (0.10)** | **0.03 (0.08)** | 0.26: too large by 3, 6, 8 (1.3, 2.6, 3.4) |
| the same as a shift of b | 0.099 (0.24) | 0.050 (0.12) | 0.039 (0.093) | -0.011(12), one observable, 16 terms |
(One-link row: full change 1.9 at b = 2.3; with 1.24 of RECHECK the allowance is 0.65 of these values. 0.18 is a lower bound for 43 terms.) The bold rows are UPPER limits for what a theorem in that norm can allow, since the plaquette term itself is a local perturbation. They are not proved tolerances: K for all local terms is unknown.

**Along the chain, large b.** Allowed 0.0858 per step, 0.0215 per sub-step in units of b. A remainder known only by its size may point in the plaquette direction and then counts as db = b phi:
| b | 2.3 | 10 | 20 | 40 |
|---|---|---|---|---|
| relative force remainder phi, 74 terms | 0.123 | 0.025 | 0.017 | 0.013 |
| b phi | 0.28 | 0.25 | 0.34 | 0.52 |
| over the allowance | 13 | 12 | 16 | 24 |
In sup norm (0.18, 0.42, 1.5 at b = 2.3, 4, 10): over by 1.4, 3.3, 12. **So no theorem in a purely local norm can carry the chain at large b with a fixed list:** the relevant quantity grows like b^(1/2). A longer list lowers phi, but the accuracy asked is 0.02/b, relative.
*Reason:* log E moves by 2.692 b per relative change of the coupling. This amplification is asymptotic freedom; free fields (Theorem C) have 1/2 in its place, and U(1) has 0 in the massless phase.

## 8. Verdict and what would still be missing

**General theorem: false. Under a named local hypothesis: proved for scalar fields** (Theorem C on the isotropic lattice, free reference; Theorem L in continuous time). **For SU(2): not available.** The plan is not revived. The obstacle has moved:
1. *Crossover, bounded b:* accuracy is no longer the obstacle; a finite constant uniform in the volume is enough (Theorem K). What is missing is the reason for such a constant: (H) or a gap for patches with every surrounding field. Diagonal dominance as in Theorem L fails for SU(2) at b of about 2 (MODEL: fields with plaquettes near -1 have negative curvature of order b). A version where S is averaged over the states that carry P, not taken as a supremum, is the natural repair: OPEN.
2. *Large b:* a remainder must be split into its component along the coupling, to be known up to 0.0215 per sub-step in the mean (perturbation theory gives this in principle), and the rest, whose effect on long-distance energies must be shown to shrink from step to step. That is the renormalisation-group estimate itself, at all volumes. No local norm replaces it.
3. *End A:* one box for a list with T >= 0. The lists measured in remainder/ contain terms over two time spacings, for which positivity can fail (REPORT section 4). (G), (H) and K all use it.
4. Large fields: in C and L they are covered by the supremum; for SU(2) they are exactly where the hypothesis fails.
5. The step from (c) to the continuum: as in the paper.

**Next attacks, in order.** (1) Lemma T with the average E[<grad r_k, S grad r_k>] over the weights x_k^T, for lattice gauge fields in continuous time: take A from the vacuum diffusion of ONE plaquette patch and bound the average of S by Theorem V type variances. (2) Measure 2 Var_1 - Var_2 against P (refinement of Theorem V): it needs no transfer operator and gives a volume-free constant directly. (3) Theorem C for terms that couple neighbouring time slices.

## 9. Self-review

- Proof of C, step (3): the contraction is quoted; the Euclidean metric here is the one of the kinetic term, not of the covariance. Kim and Milman treat a quadratic reference with its own diffusion; the point used is that P_t f stays log-concave. A referee should check this step first. Step (4): regularity of R_t and exchange of limits are not written out.
- Lemma T needs decay of A at infinity (integration by parts); on compact manifolds nothing. Theorem L is written for R^N only; curvature terms of SU(2) are not worked out.
- The isotropic Wilson action has discrete time and a kernel that is not a heat kernel. L does not apply to it as it stands, C covers discrete time for scalars only.
- "Best possible" for (G) rests on the 2D Ising example (exact numbers); in 4D the same mechanism is MODEL. The numbers for T in blocks use V_T = 8T^4.
- Constants for the plaquette come from EVIDENCE (fits), 2.692 from one loop. The factors 12 to 24 inherit the errors of phi and assume the worst direction; the one measured long-distance shift, -0.011(12), says the true direction is much better.
- Withdrawn from the brief: "errors inside one slice are free" (wrong, coarse/referee1). The factor 360 to 770 is replaced by the comparison with Theorem 3.
- One author, programs with planted wrong versions, no second program except the independent Ising numbers of REPORT.
Files: free.py, thmC.py, virial.py, ising.py, lemmas.py with .log; run.sh (all but lemmas.py), under 2 minutes together. Nothing running, nothing committed.

## Revision 1 (23 Dec 2026, coordinator, after referee1/REPORT.md: Theorem C, Lemma T, Theorem L). It replaces the earlier text where they differ. Theorems G, V, D, W, K and Lemma H are with another referee.

Theorem C, Lemma T (as an identity) and Theorem L are right; about 30 table entries were recomputed and agree. Exact replacement texts are in the report.
1. **Lemma T, condition added (E1).** "For ANY vector field A" is false on R^N without a growth condition at infinity (counterexample in the report). On compact manifolds, such as SU(2)^N, no condition is needed. The use in Theorem L is safe. The lemma holds on degenerate levels too (G4). The report has a shorter proof without the commutator.
2. **Quartic row of section 5 (E2):** the printed formula has a wrong factor 1/2; the numbers are right.
3. **"0.18 fits" is withdrawn (G2).** 0.18 is a LOWER bound for the remainder and the entries of the (H) rows are UPPER limits for the tolerance. Nothing follows from comparing them.
4. **"No theorem in a purely local norm can carry the chain at large b" is too strong (G3).** What fails is a norm that does not separate the direction of the coupling, and this claim is MODEL.
5. Step (4) of Theorem C: the argument at the end points is supplied in the report (G1).

## Revision 2 (23 Dec 2026, coordinator, after ../leads/referee_response2/REPORT.md: Theorems G, V, D, W, K, Lemma H)

No error in Theorem G, Lemma D, Lemma W, Theorem K, Lemma H and the main statement of Theorem V. Changes:
1. **Theorem V, refinement: false as printed** (no room at the ends of the path). Correct: if |P''| <= A^2 P on [-r, 1+r], then |P'/P| <= A coth(A r) on [0,1]; this is at most 2^(1/2) A once A r >= 0.881.
2. **Theorem K is right, and (E_j) is stronger than it looks.** At large times (E_j) says 2 E_1(A_j;2w) >= e^(-eps_j) E_1(A_(j+1);w) on every section w: it carries the GAP through one step, at every volume. So (E_j) for all steps is stronger than form 2 and not weaker than form 3 of the paper. There is no circle in the logic.
   **Consequence for section 0, item 5:** "at bounded b only a finite constant uniform in the volume is needed" is correct, but this constant contains a lattice gap in infinite volume at every bounded coupling, which is open for SU(2). It is not a cheap condition.
3. The proof of Theorem K uses (E_j) only on large cubes and at one time for each step; the weaker hypothesis (E_j*) is written out in the report. s is about L (690 + 480 Sigma). 0.347 and 0.231 are two ways of counting and not one allowance.
4. Theorem L: its hypothesis already implies a gap of at least kappa (Bakry and Emery). So it cannot supply (E_j) at large b.
