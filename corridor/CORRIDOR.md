# CORRIDOR: a mass gap on R^2 x (small twisted 2-torus), uniform in the lattice cutoff

22 Dec 2026. Status: PAPER PROOF, NOT REFEREED. Relative to OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026 (cym.txt, cited [p.N]), taken as given and not checked by us,
and to hypothesis H1 (unequal sides, no twist). No claim of novelty (prior art: core/CORE.md section 7). Target: FL of core/CORE.md 5.3. G = SU(2).

## 0. Result

| Item | Status |
|---|---|
| FL with a FIXED number of unit blocks while bhat -> infinity | NOT covered by the text: its last steps need at least C (log bhat)^2 blocks (section 1). Exact failing statement: (1.1) |
| Repaired FL: the same torus, cut into M(bhat) = polylog(bhat) unit blocks | proved here, relative to the text, H1 and Gap Lemmas 1-3 (section 8) |
| Centre twist in one blocking step | same couplings exactly, same small labels exactly; per-site scalars equal up to winding labels (Theorem 3.2) |
| "E_i(1) = 0 for every i" [p.44] | meaningless on a twisted torus for winding labels; repaired, the condition is never used for them (3.1) |
| Plaquette near -1 against the text's small-field conditions | incompatible if the bare plaquette is read, compatible if z_p U_p is read (2.3) |
| Laplace step | proved, uniformly in the cutoff (sections 4-6) |

**Main theorem (under H1 and the Gap Lemmas).** There is bhat_0 such that for all bhat >= bhat_0, all multiples of four M in [(log bhat)^4, (log bhat)^5], and ALL cutoffs N >= 0: let beta be the bare coupling beta_N(M;bhat) for which the
cube of side M reaches inverse coupling bhat at unit block length [Lemma 16.2, p.196]. Put R = side of the small twisted torus = M unit blocks, a = lattice spacing. Then for both flux sectors e = 0, 1
 (i) |D_e(R/a; 4R/a) - Gamma(M,4M)| <= C/M + bhat^(-1/2+o(1)), and limsup Gamma(M,4M) <= 3.3e-4 as M -> infinity, so D_e <= 1/1000 < 1/88;
 (ii) in sector e the transfer matrix on every cross-section (R, R, 2^j 4R), j >= 0, has a gap >= 0.78/R > (log 2)/(4R).
C, bhat_0, o(1) do not depend on N. Section 7 says what this means in the continuum, and what it does not.

**Why it is true.** Blocking integrates only massive fluctuations, so it sees the box, twist included, only through chains around it. Locally a twist is a change of variables by signs. What is left is an integral over a small box at weak
coupling. The twist forces the holonomies around the small torus to anticommute, so no colour has a zero mode, the minimum is isolated, and the integral is Gaussian. Extremal case: colour momentum pi/R, which gives the size e^(-4 pi).
Which hypothesis does the work: the twist (without it Gamma = infinity) and positivity of 1/bhat only; nothing about large R is used. Units: lengths in unit blocks, D and Gamma are pure numbers, scalars are per unit block.

## 1. Where FL fails as written, and the repair

The text admits a step only if the coarse side is at least C_{J,L,k} r output sites: "The required threshold in output-site units is C_{J,L,k} r" [p.39], and "all cover and representability requirements at a transition are bounded by C_L r_{m-1}"
[p.196], with r_m = (log bh_m)^2, bh_m = bhat + b s_m [p.195]. At the last step this reads
  **M >= C_L (log bhat)^2.**                                                                                      (1.1)
So for fixed M and bhat > exp((M/C_L)^(1/2)) Theorem 7.1 cannot be applied down to unit scale. FL asked for fixed M and all large bhat; that is not available. Nothing shows FL false there.
Repair: only R has to be fixed. Stop the blocking when R is still M(bhat) blocks long and call that block length 1. In the plateau schedule this is the same lattice system, stopped a few levels earlier (about 5 log log bhat / log L levels).
Two things must then be paid for: Laplace's method in a number of variables that grows like a power of log bhat, and scalars multiplied by 64 M^4. Both are affordable, for one reason: the text's large-field weight is
w = exp(-varpi^(1/5)) with varpi = exp((log log bhat)^2) [p.38, 45, 195], smaller than exp(-(log bhat)^p) for every p, while varpi = bhat^(o(1)).

**Schedules.** J_0 = J_1 = j_0 and L(j_0) are chosen before bhat [p.194-196], so all constants of the first plateau are numbers independent of bhat. Later plateaus are entered only when
 S'': C_{L_m}, 1/c_{L_m} <= K (1 + s_{m-1}), K independent of bhat and m.
Allowed: "Each plateau can be extended to meet the additional finite requirements" [p.196]. With S'' the period threshold is <= K_1 (log bhat)^2, below M.

**H1 (hypothesis; two-periods/unequal/UNEQUAL.md, Prop. 2.2, 3.1 and Theorem U, under referee).** Boxes without twist with sides multiples of 4 and shortest side M above the threshold. (a) One step, startup and disk bounds hold with the constants of the cube.
(b) At one bare coupling a box and cube(M) have the same couplings z_m and the same D-labels at every level; D_m = labels of diameter < kappa'_m M/a_m, 1/5 < kappa'_m < 1/4; every label nonwrapping in the text's sense [p.44] is in D_m.
(c) Labels outside D_m have d_r(X) >= M/(15 r a_m), and the sum of |F_i(1)| over those at one root is <= M_m e^{-a_out M/(15 r_{m-1} a_{m-1})}, M_m <= 1. (d) Scalars of the box and of cube(M) differ by at most Lambda_1(M) = sum_m a_{m-1}^{-4} theta_m,
theta_m = 2 C_{L_m} e^{-c_{L_m} M/a_{m-1}} + 2 M_m e^{-a_out M/(15 r_{m-1} a_{m-1})}.

**Lemma 1.1.** Under S'' and M >= (log bhat)^4: M^4 Lambda_1(M) <= C exp(-c (log bhat)^2).
Proof. Write s = s_{m-1} >= (m-1) log 3, 1/a_{m-1} = e^s. log(bhat + b s) <= log bhat + log(1 + C s), so r_{m-1} <= C (log bhat)^2 (1 + s)^2. Both exponents in theta_m are >= c (log bhat)^4 e^s / ((log bhat)^2 (1+s)^2) >= c' (log bhat)^2 e^{s/2}.
Hence Lambda_1 <= sum_m e^{4s} C (1+s) exp(-c' (log bhat)^2 e^{s/2}), which is dominated by its first term. QED

## 2. The twist as a change of variables

Box B with sides M_mu (unit blocks), at level m M_mu/a_m sites. z: a function from plaquettes to {1,-1} with product 1 over the faces of every 3-cube. We use z^(a), a = 0,1: -1 on the stack of (0,1)-plaquettes at x_0 = x_1 = 0,
and for a = 1 also on the stack of (2,3)-plaquettes at x_2 = x_3 = 0. Weight: s(z_p U_p) in place of s(U_p).

**Lemma 2.1 (cover form).** Choose signs c on the links of Z^4 with dc = z (pulled back). U -> U~ = c U is a bijection from link fields on B to fields on Z^4 with U~(. + M_mu e_mu) = lambda_mu-transform of U~, lambda_mu : sites -> {1,-1}, and
lambda_mu(x + M_nu e_nu) lambda_mu(x) lambda_nu(x + M_mu e_mu) lambda_nu(x) = z_mu nu, the product of z over a (mu,nu)-section. U~_p = z_p U_p. Haar measure on the links of one period is preserved. Two choices of c differ by a gauge transformation by signs.
Proof. H^2(Z^4) = 0 gives c. c(. + M_mu e_mu)/c is closed, hence d lambda_mu. The commutator of the two translations is the flux through the section. The rest is invariance of Haar measure. QED

**Lemma 2.2 (principle).** Let f be a gauge-invariant function on fields on Z^4 depending on the links in a finite set. Then f(U~) is invariant under the period translations, so f is a function on the twisted box. If the support of a label lifts to
Z^4 (all D-labels), its function on the twisted box is the untwisted one evaluated at c U, c on the lift; and products and integrals of such functions inside one lifted chart are the untwisted ones after U_e -> c_e U_e.
Only a label whose support does not lift can give a different function. Proof. f is invariant under the signs lambda_mu, a special gauge transformation; H^1 of a box is zero, so c is unique on it up to a gauge transformation. QED
The adjoint action of signs is trivial. So Lie-algebra fields (fluctuations a, Gaussian variables Z, curvatures k(z_p U_p) moved to a base point) are strictly periodic, and transport matrices Ad(U(path)) do not see the choice of c.

**Lemma 2.3 (faithful representation, plaquette near -1).** (i) The text's cost, chord and curvature s, r, k [p.14, 36] are functions of the group element. Read at z_p U_p they satisfy all its elementary estimates [p.36], for every faithful unitary representation; the
representation need not send -1 to a scalar. (ii) Read at U_p they fail: in the vacuum of the twisted box r(U_p) >= c_rho > 0 on a whole stack (r = 2 in the fundamental representation), above every small threshold t, so every site of the stack (at least 16 M^2 of them at unit scale)
would carry a large-field flag although the field is a vacuum. (iii) Faithfulness is needed: if rho(-1) = 1 the weight does not see z.
Proof. (i) Those estimates use unitarity, orthogonal projection and Taylor expansion at 1. (ii) rho(-1) is not 1, and U_p near -1. (iii) clear. QED
So every small-field condition of the text is to be read on U~. The identity on 3-cubes (15.5) [p.185], on which the Bianchi step and the startup rest, holds for z_p U_p because z has product 1 over each 3-cube.

## 3. One blocking step on a twisted box

Coarse field: V~ = output of the block rule applied to U~.

| Ingredient | Pages | What changes with the twist |
|---|---|---|
| Frames h, pair objective, connector samples X_x, predictor Q_b, fallback choices, likelihoods | 37-38 | covariant "under the fine gauge action at the vertices and the induced coarse action at the roots" [p.38], signs included, at fixed tags. So Q_b(U~) is twisted-periodic with lambda'_mu(y) = lambda_mu(L y); the class z_mu nu is unchanged. Patches of side C_J L lift |
| Noise penalty s(V_b Q_b^-1), Z_{beta kappa} | 37 | invariant; same number. The kernel still has unit mass, so Z^z is carried from level to level |
| Tree gauge | 38 | choose c = 1 on the block trees. Then lambda_mu is constant on blocks, exactly the residual gauge group "constant on each fine block" [p.38] |
| Background V-bar, relative coordinates a_e = log(U~_e V-bar_e^-1) | 38, 119 | a_e is strictly periodic; V-bar is copied from V~ |
| Linear kernels, metric, A_0, A_tr, square root | 39-41, 73-74 | cover objects; along a path they act by Ad(V~), periodic. The flat symbols and their identities hold at every real momentum [p.40-41], so also on the half-shifted meshes of a twisted flat field |
| Slice gap (8.37), precision gap (10.17) | 73-74, 122-123 | proved patch by patch and summed; "the same estimate controls torus cochains with global flat holonomy" [p.74]. Unchanged |
| Gram matrix, source, windows, covariance, mean, chains | 119-128 | functions of V~ through Ad, z_p V_p and V~ Q^-1. Local logarithms lift; chains may wind and are bounded by norms |
| Flat reference det A_flat, s_g, number of non-tree links | 136 | KEEP the untwisted A_flat: same tree tag, V = 1, periodic a. It is only a number taken out; "Pair each local window diagonal term", chain tails "as differences or as separate signed chain terms" [p.136]. Paired windows lift |
| Energy, seeds, components, second logarithm, flags | 116-117, 133-160 | local patches, overlaps, absolute rooted sums. The text "retains configurations with small plaquettes and nontrivial periodic holonomy" [p.133] |
| Low-order jets, Laurent tensor T, lift T_0, Bianchi | 166-185 | short labels on lifts; T is one finite sum on the cover (ML1 row 9) |
| Constants F_i(1), affine Hessians | 44, 186-187 | the one change: 3.1 |
| Startup | 190-193 | labelwise "on each label lift before evaluating a winding path" [p.191]; row identity (16.1) and the cube identity on z_p U_p; v_N = 0 |

**3.1 The place where the text's wording fails.** The class (7.4) demands E_i(1) = 0 "for every i" [p.44]. On a twisted box the field 1 does not exist; a label that winds cannot be evaluated there, and the flat twisted fields that could replace it form four gauge
orbits (section 4), with no preferred one. Modified class: E_i(1) = 0 and the affine condition only for D-labels; constants are extracted only from D-labels; the others keep theirs.
This is harmless: identity value and affine Hessian are used in one place, the small-support estimate for d_{M_f}(X_i) < L^(1/3) [p.162-166; first use p.165], and such labels are in D by the threshold. Larger supports are contracted by (13.5) and
the support weight, from the norm alone [p.162, 166]. The bound (15.6) on the regular family holds before the F_i(1) are removed [p.185-186]. For the Hessian the text itself does this: "Labels already wrapping are unchanged" [p.187].

**Theorem 3.2 (twisted step; under H1, relative to the text and Gap Lemma 2).** Let cube(M) without twist have at bare coupling beta a trajectory inside the bands. Then on B with any twist class z, at the same beta, for all levels:
 (i) the density has the form (7.4), modified class, with the bounds of the cube; the coupling is the SAME NUMBER z_m; (ii) the D-labels are the same functions on lifts;
 (iii) the per-site scalars satisfy |w_m^{(B,z)} - w_m^{(B,1)}| <= M_m e^{-a_out M/(15 r_{m-1} a_{m-1})}, so |v_0^{(B,z)} - v_0^{(B,1)}| <= Lambda_1(M). If the rule of 3.1 is also used on the untwisted box the scalars are equal exactly.
Proof. Induction from level N. Start: v_N = 0, coupling beta, D-labels equal by 2.2 and the table. Step: let the inputs have the same D-part. (1) A constituent of a D-label of the output is a D-label of the input or a short object (H1, ML1 3.1 (ii)); two D-sets in a
D-union meet on the box exactly when their lifts do. So the coefficient of an output D-label is computed inside one lifted chart, and by 2.2 it is the untwisted function Phi(z, x^D), before the reset. (2) The kinetic number is the sum of the affine
Hessians over nonwrapping labels at a root [p.187]; all are in D, the index sets and the Hessians agree, so eps_kin agrees, and alpha_m is a cover number. Hence the couplings agree, and after the reset the D-labels agree.
(3) Per output site w_m = -4 log Z_{z kappa} + (3L^4+1) log s_g - (1/2n_c) log det A_flat - S (ML1 (1.1)). The first three terms are the same numbers (A_flat is the same matrix). S is the sum of F_i(1) at one root, over D on the twisted box and over all labels on the
untwisted one; D-terms agree, the rest is H1(c). (4) The norm bounds for labels outside D are Gap Lemma 2. QED
The statement asked for, "scalar and small labels agree", is therefore exact for couplings and small labels; for the scalar it is exact up to the constants of winding labels, which are a matter of convention.

## 4. The unit-scale integral: vacuum set and flags

Level 0. B_k = (M,M,kM,kM), k = 4, 8; n = n_k = k^2 M^4 sites; class z^(a). beta = bhat, the same number on all these boxes (3.2). By (7.4) [p.45], with V~, plaquettes z_p V_p:
  Z^a(B_k) = e^{v n} int dV exp( - bhat A_base,t - sum_i 1_{G_i} I_i ) sum_b prod K_alpha.
Known at level 0, constants depending on j_0 only: t = C^{±1} bhat^(-1/2) varpi; sums at one root of the I_i <= C(bhat t^3 + bhat t^4 + Y t^2 + bhat^(-11/10)), Y = varpi^(O(1)) [p.42, 44, 195, 197]; hit norm of K <= w [p.45]; A_base,t >= 0.
**eps_*** denotes any quantity <= bhat^(-1/2) varpi^C (log bhat)^C; so eps_* = bhat^(-1/2+o(1)), and M^C eps_* is again eps_*.

**Lemma 4.1 (flagged terms vanish).** sum_i |I_i| <= eps_* on every field. The part of Z^a(B_k) e^{-v n} with at least one flag is at most 2 n w e^{eps_*} in absolute value, and n w <= exp(-(log bhat)^30) for bhat >= bhat_0.
Proof. First claim: n times the rooted sum. Every admissible family is nonempty if there is a flag, its supports are disjoint, and the exponential is <= e^{eps_*}. So the flagged part is <= e^{eps_*} (prod_alpha (1 + ||K_alpha||) - 1) <= e^{eps_*}(e^{n w} - 1),
because sum_alpha ||K_alpha|| <= sum_x sum_{alpha containing x} ||K_alpha|| <= n w. QED

**Lemma 4.2 (algebra).** Let W_0,..,W_3 be unit quaternions, eta <= 1/10, |W_0W_1 + W_1W_0| <= eta, |W_iW_j - W_jW_i| <= eta for i in {0,1}, j in {2,3}. Then W_2, W_3 are within 1.1 eta of {1,-1}; (W_0,W_1) is within 2 eta of a conjugate of (i,j);
and |W_2W_3 + W_3W_2| >= 1.9.
Proof. Write W = a + w. W_0W_1W_0^-1 + W_1 has norm <= eta and real part 2a_1, so |a_1|, |a_0| <= eta/2 and |w_0|, |w_1| >= 0.9987. The real part of the anticommutator gives |w_0.w_1| <= eta/2 + eta^2/4: the lines of w_0, w_1 make an angle omega
with sin omega >= 0.998. The commutators are 2 w_i x w_j. If alpha_i is the angle between the lines of w_2 and w_i, sin alpha_i <= eta/(2 |w_2| 0.9987), and sin alpha_0 + sin alpha_1 >= sin omega since alpha_0 + alpha_1 >= omega. So |w_2| <= 1.02 eta; same for w_3.
Then |W_2W_3 + W_3W_2| >= 2|a_2a_3 - w_2.w_3| >= 2(1 - 2(1.02 eta)^2) >= 1.9. QED

**Proposition 4.3 (vacuum set).** For bhat >= bhat_0, fields without flags:  (i) a = 1: there are none. So |Z^1(B_k)| e^{-v n} <= 2 n w e^{eps_*}.
 (ii) a = 0: up to a gauge transformation V~ = e^{A} V*, |A| <= C M^2 t, where V* is one of four flat twisted fields V*_{s,s'}, with holonomies (i, j, s, s'), s, s' in {1,-1}. The four are not gauge equivalent (traces of W_2, W_3), each has stabiliser {1,-1}.
Proof. No flag means r(z_p V_p) <= t for all p, so |z_p V_p - 1| <= C_rho t (rho faithful, SU(2) compact). Let W_mu be the holonomies around the box at 0. W_mu W_nu W_mu^-1 W_nu^-1 is the product of M_mu M_nu <= 64 M^2 transported plaquettes, so
|W_mu W_nu - z_mu nu W_nu W_mu| <= 64 C_rho M^2 t =: eta, and eta -> 0. (i) Lemma 4.2 contradicts z_23 = -1. (ii) By 4.2 the W_mu are within C eta of the holonomies of some V*. Put the field in the gauge where a comb tree of the box, seen as a rectangle, is 1. Every link that does not cross the seam closes a loop
of at most 24 M plaquettes with the tree; every link that crosses it in direction mu closes a loop homotopic to that of W_mu, across at most C M^2 plaquettes. So all links are within C M^2 t of those of V*. The adjoint holonomies diag(1,-1,-1), diag(-1,1,-1) generate no invariant vector, so the stabiliser is
the centre. QED
Uniformity: t, C_rho, w and the level-0 constants do not depend on N.

## 5. The unit-scale integral: the Gaussian value

d = twisted covariant difference at V*. In the basis i, j, k of the Lie algebra it splits into three colours with momenta p in P_c = prod (2 pi/M_mu)(Z + sigma^c_mu), sigma = (0,1/2,0,0), (1/2,0,0,0), (1/2,1/2,0,0), the same for all four V*.
Delta(p) = sum 4 sin^2(p_mu/2) >= 4 sin^2(pi/(2M)) >= 4/M^2 on P_c. So d has no kernel on 0-forms, Delta_1 = d*d + dd* none on 1-forms: H^0 = H^1 = 0. S := ker d* in 1-forms (dimension 9n), 1-forms = S + im d.
K := Hessian of A_base at V* = d* H~ d, H~ the level-0 metric with symbol H~_N(p), c_J <= H~_N(p) <= C_J on real momenta, H~_N(0) = 1, all uniformly in N, bhat [p.40, 47-48].

**Lemma 5.1 (gap of the Hessian).** K >= (4 c_J/M^2) on S, uniformly in N. (<a,Ka> >= c_J <da,da> = c_J <a, Delta_1 a>.)

**Lemma 5.2 (expansion).** For V~ = e^A V* without flags, |A| <= rho := M^C t:  bhat A_base,t + sum I_i = (bhat/2)<A,KA> + O(eps_*).
Proof. Without flags every selector is 1 and the direct term is c_d r_p^2/2 [p.45], so A_base,t = A_base. z_pV_p = exp((dA)_p + O(rho^2)); the direct term is (c_d/2)|(dA)_p|^2 + O(rho^3); a transport along a path of length l changes by O(l rho), k = dA + O(rho^2), and the row kernel is
summable with weight e^{c l} [p.40]; so the row term is half the square of (l dA)_p + O(rho^2). c_d + l*l = H~ [p.40, 74]. Total error C bhat n rho^3 = eps_*. The I_i: Lemma 4.1. QED

**Lemma 5.3 (gauge fixing).** Let F be gauge invariant and supported on the flagless fields near the orbit of one V*. With S' = {A in S : e^A V* flagless}, vol = vol(SU(2)) in the metric of the text,
  int F dV = (1/2) vol^(-3n) det(Delta_0)^(1/2) int_{S'} F(e^A V*) (1 + O(eps_*)) dA,   {A in S: |A| <= c t} in S' in {A in S: |A| <= M^C t}.
Proof. Psi(g,A) = g.(e^A V*) on SU(2)^n x S. At A = 0 its derivative is (phi, B) -> B - d phi, with determinant det(d*d)^(1/2) and inverse of maximum norm <= M^C (from Delta_0 >= 4/M^2 and n <= 64 M^4). For |A| <= M^C t the derivative changes by a relative matrix X with ||X|| <= M^C t, and
|log det(1+X)| <= 2 dim ||X|| = eps_*. Every flagless field near the orbit is some Psi(g,A): start from 4.3 and solve d* = 0 by Newton's method, which converges because M^C t -> 0. Fibres are exactly {1,-1}: if g maps e^A V* to e^B V*, then g almost commutes with holonomies i, j at one site and is almost covariantly constant,
so g = ±e^phi with phi small, and phi = 0, A = B by the inverse function theorem on a ball of radius M^(-C). Haar density: vol^(-4n)(1 + O(n rho^2)); the group contributes vol^n. A plaquette of e^A V* has chord <= C|A|, which gives the inner ball. QED

**Proposition 5.4.** For e = 0, 1, uniformly in N:  log Z_e(B_k) = n_k (v^{(k)} + nu) + G_k + eps_*,  nu = (9/2) log(2 pi/bhat) - 3 log vol,  G_k = (1/2) log det Delta_0 - (1/2) log det(K|S).
Proof. Under the Gaussian exp(-(bhat/2)<A,KA>) on S each coordinate has variance <= M^2/(4 c_J bhat) (5.1). So the mass outside |A| <= ct is <= C n exp(-c bhat t^2/M^2) = C n exp(-c varpi^2/M^2), smaller than any eps_*. By 5.2, 5.3 each of the four orbits gives
(1/2) e^{n(v+nu)+G_k}(1 + eps_*). This is >= exp(nv - C n log bhat), n log bhat <= 64 (log bhat)^21, so by 4.1 and 4.3(i) the flagged part and Z^1 (whose scalar differs by 2 Lambda_1) are smaller by exp(-(log bhat)^29). Z_e = (Z^0 ± Z^1)/2. The factor is 4 x 1/2 x 1/2 = 1. QED
Check of the factor 1/2 of the stabiliser: on the 1 x 1 twisted torus the integral is (1/bhat) e^{-bhat}(I_0(bhat) - e^{-bhat}), and the formula gives its leading term (2 pi)^(-1/2) bhat^(-3/2) (exact asymptotics; also log D).

## 6. The number D_e

As 4 n_4 = n_8, D_e = 64 M^4 (v^{(4)} - v^{(8)}) + (4 G_4 - G_8) + eps_*. By H1(d) and 3.2(iii) the scalar difference is <= 4 Lambda_1(M), and Lemma 1.1 gives 256 M^4 Lambda_1 <= C exp(-c (log bhat)^2): this term is inside eps_*.

**Lemma 6.1 (blocked metric against the plain lattice).** |4 G_4 - G_8 - Gamma(M,4M)| <= C/M, C independent of N, where Gamma(l,4l) = - sum_c [4 log det Delta^c_(l,l,4l,4l) - log det Delta^c_(l,l,8l,8l)].
Proof. Per colour and momentum the summand of G_k is f(p) = -log Delta(p) + u(p), u = -(1/2) log(e_3(K(p))/Delta(p)^3), e_3 = product of the three nonzero eigenvalues of K(p). K/Delta is H~_N(p) between vectors q_i/|q|; H~_N is analytic in a strip and bounded, uniformly in N [p.40, 48],
c_J^3 <= e_3/Delta^3 <= C_J^3, and e_3 = Delta^3 when H~ = 1. As H~_N(0) = 1:  |D^alpha u(p)| <= C |p|^(1-|alpha|), |alpha| <= 6. So the Fourier coefficients of u satisfy |u^(x)| <= C |x|^-5 (split the integral at |p| = 1/|x|, integrate by parts six times outside). By Poisson summation
sum_{p in P_c} u = n_k sum_{y in the period lattice of B_k} ± u^(y). In 4 G_4 - G_8 the terms y = 0 cancel; the others are <= 128 M^4 C sum_{y != 0} |My|^-5 = C'/M. QED
(With (17.1)-(17.2) [p.198] e_3 = Delta prod G_i^-1 / sum_i |q_i|^2/G_i, and u is the logarithm of Delta(p) over the bare Laplacian at p/X_N plus a function analytic in a strip; so the true error for depth N is Gamma(M,4M) - Gamma(M X_N, 4M X_N) up to exponentially small terms. Seen in log B.)

**Lemma 6.2 (value).** 0 < Gamma(l,4l) <= 16 sum_c sum_{p_0,p_1,p_2} -log(1 - e^{-4l E(p)}),  2 sinh(E/2) = (4 sum_{i<=2} sin^2(p_i/2))^(1/2), p_2 in (2 pi/4l)Z;   (6.3)
and limsup_l Gamma(l,4l) <= 16 sum_c sum_{nu} -log(1 - e^{-8 pi |nu|}) = 3.2905e-4,  nu in (Z + sigma_0) x (Z + sigma_1) x Z/4.                            (6.4)
Proof. Fix colour and p_0, p_1, mu^2 = their part of Delta > 0, L = 4l. On the L x L torus -log det(Delta + mu^2) = L^2 (C(mu) + sum_{w != 0} g(wL)), g(x) = int_0^oo dt/t e^{-mu^2 t} h_t(x_1) h_t(x_2) > 0, h the heat kernel of Z. So -[4 log det_L - log det_2L] = 4L^2 (sum_{w != 0} g(wL) - sum_{w != 0} g(2wL)),
the sum over w not both even: positive, and <= 8 L^2 sum_{w_1 != 0, w_2} g(wL). The last sum is the winding part in one direction of the product formula det = prod_k 4 sinh^2(L E_k/2), i.e. L^2 sum = -2 sum_k log(1 - e^{-L E_k}). This is (6.3). As |2 sin(p/2)| >= (2/pi)|p| and
2 arcsinh(x/2) >= 0.72 x for x <= 4, lE >= 0.45 x 2 pi |nu|: dominated convergence gives (6.4), since lE -> 2 pi |nu|. The leading terms are the four modes |nu| = 1/2, 16 e^{-4 pi} = 5.6e-5 each. QED [Numerical value by summation, log A.]
So D_e -> at most 3.3e-4, uniformly in N, and D_e <= 1/1000 for bhat >= bhat_0: margin 11 against 1/88 with the crude constant, 34 with the limit. Sides (R,R,4R,4R) are therefore a good choice; (R,R,3R,3R) would leave a factor 1.6 only (CORE 5.2).

**Proposition 6.3 (from the box to the gap; a proof of CORE Theorem T (i) with constants).** Fix lattice, coupling, l, e. p(n;w) = 2 log Z_e(l,l,n,w) - log Z_e(l,l,2n,w) >= 0, S(n;w) = sum_{i>=2} (lambda_i/lambda_1)^n over sector e, T >= 0. Then D(2n) <= 13 D(n)^2 if D(n) <= 1/88, and
if D(n) <= 1/88 every cross-section (l,l,2^j n) has gap >= log(1/(44 D(n)))/n.
Proof. S(n;w) <= e^{p(n;w)} - 1, p(n;w) <= 2 S(n;w), S(2n;w) <= S(n;w)^2. D(n) = 2p(n;n) + p(n;2n) as Z_e(n,2n) = Z_e(2n,n). With P = p(n;2n) <= D(n): S(n;2n) <= 1.01 P. Exchange: p(n;4n) = 2p(n;2n) - 2p(2n;n) + p(2n;2n) <= 2P + 2 S(n;2n)^2 <= 2.03 P, S(n;4n) <= 2.06 P.
D(2n) = 2p(2n;2n) + p(2n;4n) <= 4 S(n;2n)^2 + 2 S(n;4n)^2 <= 13 P^2. So 44 D(2^j n) <= (44 D(n))^(2^j), and lambda_2/lambda_1 on (l,l,w), w = 2^j n, is <= S(w;w)^(1/w) <= D(w)^(1/w) <= (44 D(n))^(1/n). QED
T >= 0 with the twist: the (0,1)-stack lies in the slices orthogonal to directions 2, 3, so it changes only the multiplication factors of T; the electric factors are those of the text [p.260, 265-266]. Exchange of 2 and 3: the (2,3)-class is symmetric.
With D <= 1/1000: gap >= log(22.7)/(4R) = 0.78/R in physical units. This and section 5 prove the main theorem.

## 7. What this says about the continuum theory, and what it does not

**Corollary 7.1.** Fix bhat >= bhat_0, M as above, and unit length = R/M. Let F, F' be bounded gauge-invariant functions of the level-m block fields (any fixed m), supported in slabs orthogonal to direction 2, at distance s, and not winding around direction 3. On R x (R,R,w), w = 2^j 4R, with the (0,1)-twist, for all N >= m:
 |<F F'> - <F><F'>| <= ||F|| ||F'|| exp(-0.78 (s - C a_m)/R). The bound passes to every limit N -> infinity and then w -> infinity. So every continuum limit law of the block fields on R^2 x (twisted torus of side R) clusters exponentially at rate >= 0.78/R, at all block scales.
Proof. Block fields are made from the bare field by local random kernels of total range C a_m [p.37], so the conditional expectations are functions in slabs wider by C a_m. T has a strictly positive kernel: its top vector is unique, positive, in sector e = 0, and gauge-invariant functions that do not wind around direction 3 commute with the flip C_3.
So the covariance is <F^ Omega, T^s F'^ Omega> on sector e = 0 without its top vector, with ||F^ Omega|| <= ||F|| by reflection positivity. The laws live on compact spaces, limits along subsequences exist. QED

It says: at small R, in the regime where the coupling at length R is weak, the non-abelian theory with 't Hooft twist has a gap of order 1/R that survives the removal of the cutoff. bhat fixes R in units of the intrinsic length of the theory: R -> 0 in those units as bhat -> infinity.
It does NOT say:
1. Nothing about R^4, and nothing about large R. The bound 0.78/R tends to 0 if one could let R grow; here R cannot grow, because the coupling at length R must stay weak.
2. No confinement. The gap comes from the boundary condition (momentum pi/R of the charged colours). The test at small R does not tell a theory that is gapped in large volume from one that is massless there (CORE section 4, P_K; MODEL).
3. The two flux sectors e = 0, 1 in direction 3 are not separated uniformly in the cutoff. Lemma 2 of CORE gives a splitting -log tanh(beta l^2), which tends to 0 with N; here Z^1/Z^0 is only shown to be <= exp(-(log bhat)^29). The gap is inside each sector.
4. No statement about the normalised local fields F^2 etc. on this space (Parts II, III of the text are for untwisted cubes), hence no Wightman theory on R^2 x T^2, and no uniqueness of the limit.
5. bhat_0 is not computed. The crude Lemma 4.1 as used here (exponent 30) needs (1/5)(log log bhat)^2 > 30 log log bhat, i.e. log log bhat > 150: an absurdly large number.
6. It is not the first step of an induction in R: the test number rises with R at one loop (one-loop/ONE_LOOP.md).

## 8. What is assumed, as numbered lemmas

**Gap Lemma 1 = H1.** Section 1. In two-periods/unequal/UNEQUAL.md; not redone here.
**Gap Lemma 2 (norm bounds with winding labels on a twisted box).** For every box as in H1, every z, uniformly in the box: the estimates of the text's sections 10-16 used in Theorem 7.1 (gap 10.5, windows 10.6-10.7, energy 10.3, guards 10.8, component and tree bounds of 12, (13.1), (14.2), (15.6), (15.9), startup 16.1)
 hold for the density read on U~, V~, in the modified class 3.1. Evidence, not a full re-derivation: read p.36-48, 73-75, 111-112, 116-117, 119-193, 198-201; each argument there is on patches of the cover, a rooted absolute sum in which transports enter as isometries, or (p.170-179) a computation of jets at the trivial field on
 an untwisted torus whose only output, the short array T, is a cover object. A word search of p.110-260 for wrapping, winding, holonomy, period, torus found no use of the field 1 on a winding support except the normalisation of 3.1. Only searched: p.113-115, 118, 202-217. A referee should attack this first.
**Gap Lemma 3 (schedule S'').** There are schedules satisfying the text's conditions, S, S_H, S' and S''. The text's freedom to delay plateaus [p.196] gives this; it does not state it.
**Not a gap of ours but a premise:** the text (Theorems 7.1, 8.1, 9.1, 16.1-16.2 and the level-0 constants independent of N and bhat).
Everything else above is proved here. Sections 4-6 use only: the form (7.4) with its bounds at level 0, equality of couplings, Lemma 1.1, and the analyticity and positivity of H~_N.

**FL, exact status.** With "bhat at a fixed number of unit blocks" FL stays open because of (1.1). With "R fixed, unit block R/M(bhat), M(bhat) between (log bhat)^4 and (log bhat)^5" it is the main theorem. A proof at fixed M would need a last blocking step with localisation radius independent of the coupling.

## 9. Checks run and next steps

check_corridor_fl.py/.log (one program, floating point, 12 s; illustrations, not proofs). A: Gamma(l,4l) = 2.91e-3, 9.75e-4, 6.24e-4, 4.42e-4, 3.89e-4, 3.54e-4 for l = 2, 3, 4, 6, 8, 12, each below (6.3) by at most 0.4 percent; (6.4) = 3.2905e-4. B: 4G_4 - G_8 with the blocked metric (17.1)-(17.2), L = 3, J = 4,
at depth N = 1: 3.5391e-4, 3.3934e-4 for M = 4, 6 against Gamma(3M,12M) = 3.5396e-4, 3.3934e-4; N = 2: 3.307e-4, 3.292e-4. C: least sum of squared defects of the six relations: 4.000 for a = 1 (so some defect >= 0.816), 0 for a = 0.
D: exact 1 x 1 twisted torus over the Gaussian formula: 1.0025, 1.0006, 1.0002 at 50, 200, 800. E: 2D block average on a twisted 9 x 9 torus, L = 3: norm 0.99 with z_p U_p, 0.34 when the plaquette near -1 is read raw (must fail). Not tested: the gas part, Gap Lemma 2.
Next: 1. a fresh referee on Gap Lemma 2 (first p.113-118, 144-166) and on 3.1. 2. Replace the global bound of 4.1 by a local one, to bring bhat_0 down. 3. The normalised fields on the twisted corridor (item 4 of section 7).

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)
Referee 1: no error in the lattice theorem (sections 1-6), relative to the text and H1. H1 has since been refereed (two-periods/unequal/UNEQUAL.md, Revision 1). Gap Lemmas 2 and 3 are proved in the report.
1. **Corollary 7.1 is replaced.** The claim "every continuum limit law clusters" was too strong (limits of square boxes with a = 0 mix the two flux sectors). Correct statement, proved in the report: for the e = 0 sector measure on (R,R,n,n),
   covariances of bounded block observables decay at rate at least 0.78/R in directions 2 and 3, up to an error that tends to 0 with n uniformly in the cutoff N; hence every joint limit, in any order, clusters at that rate.
2. Wording: "a" bare coupling (existence only); in Lemma 5.3 restrict S' to |A| <= M^C t; the "fine gauge action" quote is on p.37. Exact continuum value of Gamma(l,4l): 3.27993e-4.
