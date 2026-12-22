# WEIGHTS: does criterion (W) survive when plaquettes are added?

Lane orbit-curvature, 22 Dec 2026, 20:2x (+04). Continues CURVATURE.md (notation, Lemma 1, Theorems 1 to 4, Revision 1). PROVED = full argument here, NOT REFEREED. CHECKED = floating point, sampled fields (weights_num.log, weights_trial.log, weights_control.log). MODEL, OPEN as before. No novelty claimed.
mu* = best constant in (W). gap = true lambda_1 = 2 gap(H)/g^2 on gauge-invariant functions. x = 4/g^4.

## 0. Verdict
1. **mu* falls when plaquettes are added at fixed g.** At g = infinity, where the gap stays 3: mu* = 3 for one plaquette, 2.18 to 2.38 for two, 1.50 to 1.99 for three (lower end: weights found; upper end: trial fields). At g^2 = 2 the weights found give 3.43, 2.57, 1.86 against gaps 3.43, 3.35, 3.32.
2. **At g = infinity the fall stops (PROVED):** any row has mu* >= 1; in 3D, in every volume, mu* >= 0.7 on the torus and mu* <= 1.172 with frozen boundary (torus: at most about 1.08, CHECKED). So there (W) keeps a volume-uniform bound but loses about 60% of the gap or more. At finite g no uniform bound is known from the numerics.
3. **Where the loss comes from (PROVED identity).** One scalar weight per link forgets the direction of X_l in colour space. The loss is exactly the energy of the turning of that direction.
4. **At weak coupling in large volume (W) should fail (MODEL, section 5):** the turning energy is then larger than the gap. So (W) with scalar weights is a strong-coupling and small-volume tool, not the route to (K). The repair is a weight that keeps the colour direction.
5. **What it does prove:** volume-uniform Poincare inequalities on a longer range than the pointwise curvature bound: for the 4D Euclidean Wilson measure b < 0.0833 (Ricci only), 0.1071 (with S), **0.1580** (with S and weights), b = 4/g^2 (Theorem 5).
6. The weights are mostly local: plaquettes not containing l add 3% to mu at g = infinity, about 10% at g^2 = 2 and 23% at g^2 = 1 (two plaquettes). Three plaquettes are too few to fit a decay rate.

## 1. Intuition
(W) replaces the vector X_l by its length. For one plaquette X_l always points along the axis of the holonomy, nothing turns, and (W) is exact. A neighbour makes the axis of one plaquette turn relative to the other.
Which hypothesis does the work: locality of the plaquette action for the uniform bounds; non-commutativity for the loss. For U(1) nothing turns, but there (W) fails for another reason: a closed form that is not a gradient.
Units: mu, S, gap are numbers. Extremal example: X = grad t_p, t_p = (1/2) tr U_p. Toolbox: duality, Bochner, interior-point method, Peter-Weyl norms.

## 2. Exact statements
**Theorem 1 (duality; the optimal weights). PROVED (inequality).** Let Lambda(A) >= 0 be a smooth gauge-covariant quadratic form on horizontal vectors (a mixture of fields X tensor X), rho_l = its trace on link l. If (W) holds with mu, then
   mu int tr Lambda dnu <= int <1/2 + S + Hess F, Lambda> dnu + sum_l int |grad sqrt(rho_l)|^2 dnu.
Proof. Contract (W) with Lambda. For w > 0: int (Lw/w) rho dnu = int ( <grad log w, grad rho> - |grad log w|^2 rho ) dnu <= int |grad rho|^2/(4 rho) dnu. QED
Equality needs w_l = sqrt(rho_l). So the best weight is the root-mean-square length of X_l in the worst mixture. That the two sides meet is the usual minimax statement (MODEL; numerics below). Lambda = X tensor X is the necessary condition of CURVATURE.md, Revision 1, item 5. Mixtures give stronger tests.

**Theorem 2 (the loss). PROVED.** For X = grad f, f the lowest excited state (psi_1/psi_0), the right side for Lambda = X tensor X is
   gap x int |X|^2 dnu - T(f),   T(f) = sum_l int |X_l|^2 |nabla^h (X_l/|X_l|)|^2 dnu >= 0.   So **mu* <= gap - T(f)/int |X|^2 dnu.**
Proof. Bochner with Lemma 1, and |nabla X_l|^2 = |grad |X_l||^2 + |X_l|^2 |nabla (X_l/|X_l|)|^2. QED

**Theorem 3 (one plaquette is sharp). PROVED.** One plaquette, any smooth class potential, any g: mu* = gap.
Proof. Functions of theta on (0,pi), measure e^(-W) d theta, W = F - 2 log sin(theta). Then X_l has fixed direction and 1/2 + S + Hess F = W''. The first excited f is strictly monotone (Sturm). Differentiating -f'' + W' f' = gap f gives (L + W'') f' = gap f', so w = |f'| gives gap exactly inside.
w vanishes at 0 and pi; use w + e: the left side is (gap w + W'' e)/(w + e), which is >= gap near the ends, where W'' -> infinity, and tends to gap uniformly inside as e -> 0. QED   CHECKED: 2.999, 3.426, 6.537, 14.635 against 3.000, 3.426, 6.538, 14.654 at g^2 = infinity, 2, 1, 0.5.

**Theorem 4 (tensorisation and stability). PROVED.** (a) Blocks without common sites, F = sum F_B: mu* = min_B mu*_B, whatever their number. (b) If (W) holds for F with weights w and constant mu, and E is gauge invariant with Hess E >= -d_1 and <grad E, grad log w_l> >= -d_2 for every l, then (W) holds for F + E with mu - d_1 - d_2.
Proof. (a) D, G, S, Hess F and the horizontal space are direct sums. Take each w_l from its block (>=), and Lambda in one block times nu on the others (<=). (b) L changes by grad E . grad. QED
For local E both d_1 and d_2 are sums over a bounded neighbourhood of l, so (b) is uniform in the volume.

**Theorem 5 (Euclidean Wilson measure, all volumes). PROVED, up to one constant read from a grid.** SU(2), periodic lattice in d dimensions, period >= 3, dnu proportional to exp( (b/2) sum_p tr U_p ). For gauge-invariant f: mu Var(f) <= int |grad f|^2 dnu with
   mu = 1/2 + 1/(2d-1) - 2(d-1) c_* b - q_d b^2,   c_* = (1 + sqrt 2)/4 = 0.6036,   q_3 = 0.996, q_4 = 2.834.
Proof. Theorem 4 of CURVATURE.md needs only a smooth measure e^(-F) on SU(2)^E; F = -(b/2) sum tr U_p; S >= |X|^2/(2d-1).
(1) *One plaquette.* With y_i the transported X_l and tr U_p = 2 cos theta: Hess F_p = (b/4)[ cos(theta)|sum y|^2 + 2 sin(theta) sum_(i<j) (y_i x y_j).n ]. Its eigenvalues orthogonal to n are b/4 times sin(theta) cot((theta + pi m)/4), those along n are 0 and b cos(theta). So Hess F_p >= -(b/4) m(theta) sum |y_i|^2, m = sin(theta) cot((pi - theta)/4).
(2) *Weights.* log w_l = -alpha sum_(p containing l) tr U_p, alpha = a b/6, a = 1/(16 sin^2(pi/8)) = 0.4268. As -Lap tr U_p = 3 tr U_p, the part of L log w_l without F gives -a b cos(theta_p) for each p containing l. Together at least -b max(m/4 + a cos) = -c_* b per plaquette and link (maximum at pi/2; grid of 4 x 10^5 points), and each link has 2(d-1) plaquettes.
(3) *Second order.* n = 2(d-1). |grad log w_l|^2 <= (n^2 + 3n) alpha^2. In <grad F, grad log w_l> the part on l is a square; on each of the 3n other links it is at least (alpha b/2)(t^2 - (n-1)t) with 0 <= t <= 1, i.e. >= -(alpha b/2)(n-2). QED

| d | Ricci only | with S | with S and weights |
|---|---|---|---|
| 3 | b < 0.1250 | 0.1750 | **0.2617** |
| 4 | b < 0.0833 | 0.1071 | **0.1580** |
The first column is the Shen-Zhu-Zhu condition in this normalisation (../gap-routes 2.6: 0.083). Two differences: we bound gauge-invariant functions only, and theirs is a log-Sobolev inequality. With one weight function per plaquette the leading constant cannot go below the Haar average of m/4, 0.5895, against 0.6036, so this form of the argument is nearly exhausted.
**It does not enlarge the total proved range:** ../ladder quotes b <= 0.3626 for the strong-coupling region (preprint, by other means).

**Theorem 6 (Hamiltonian, 3D, all volumes). PROVED.** Torus, period >= 4, g^4 >= 2143. Then gap(H) >= (g^2/2)(0.7 - 456/g^4) >= 0.24 g^2 on gauge-invariant functions. (This replaces the MODEL entry "strong coupling" in CURVATURE.md section 3.)
Proof. Write f = sum_j f_j over link spins j = (j_l), f_j(U) = Tr(C_j pi_j(U)), norm ||f_j|| = trace norm of C_j; it bounds |f_j|, and it is submultiplicative with projection on sectors. K(j) = sum_l j_l(j_l+1), |j| = 2 sum j_l.
From 2 grad_l f . grad_l h = Lap_l(fh) - f Lap_l h - h Lap_l f, a pair of sectors contributes to grad_l f . grad_l h at most sqrt(k k') ||f|| ||h||, with k = j_l(j_l+1), k' likewise for h.
phi solves, up to constants, K phi = +-x sum tr U_p - |grad phi|^2, and ||tr U_p|| = 16. Let N = sup_l sum_(j containing l) K(j) r^|j| ||phi_j|| with r^4 = e. In a gauge-invariant function each link of a sector lies on a cycle of at least 4 links of that sector, so sqrt(k_l) <= K(j)/3; also sum_l sqrt(k_l) <= (2/sqrt 3) K(j).
Hence N <= 64 e x + 2 (2/sqrt 3)(1/3) N^2, and the iteration converges if 197.1 e x <= 1, i.e. g^4 >= 2143, with N <= 128 e x. The limit gives e^(-phi) > 0, an eigenfunction, so it is the vacuum.
|Hess phi_j(X,X)| <= ||phi_j|| (sum j_l |X_l|)^2 <= ||phi_j|| (sum j) sum_l j_l |X_l|^2. At both ends of l the other spins add up to at least j_l, so j_l <= |j|/6, and sum j <= (2/3) K(j). So |Hess phi| <= sup_(n >= 4) (n/9) r^(-n) N |X|^2 = (4/(9e)) N |X|^2, and |Hess F| <= 113.8 x |X|^2 = 455.2/g^4 |X|^2. Use w = 1. QED

**Theorem 7 (g = infinity). PROVED.** (a) Row of any number of plaquettes: mu* >= 1. (b) 3D box with frozen boundary and an interior plaquette: mu* <= 1.172; and mu* >= 0.7 on the torus, period >= 3. The gap is 3 for rows and on the torus. (Corrected 22 Dec: with a frozen boundary it is not 3 in general; a link between two frozen sites gives 3/4.)
Proof. (a) w = 1; each link has at most 4 further links at its ends, so S >= 1/2 as in Theorem 1 (b) of CURVATURE.md. (b) X = grad t_p: |X_l| = (1/2) sin(theta) on four links, so sum_l |grad |X_l||^2 = cos^2(theta), |X|^2 = sin^2(theta), Haar means 1/4 and 3/4. The trial value is 1/2 + <S> + 1/3, and S <= 0.3388 |X|^2. QED
CHECKED, value for a middle plaquette: rows of 1, 2, 3, 5, 9, 15: 2.99, 2.56, 2.12, 1.84, 1.73, 1.72 (sampling error about 0.01). 3D torus, all gauge transformations: 1.08.

**Theorem 8 (U(1)). PROVED.** U(1), any graph with a cycle, any potential, any coupling: mu* <= 0.
Proof. The orbit space is a flat torus of dimension >= 1, so there is a horizontal X with dX = 0 and zero weighted divergence, X not 0. Bochner: 0 = int ( |nabla X|^2 + Hess F(X,X) ) dnu, and |nabla X_l| = |grad |X_l||. By Theorem 1, 0 >= mu int |X|^2. QED
So (W) with mu > 0 forces the first cohomology of the orbit space to vanish. That is where it separates SU(2) from U(1), also at strong coupling, where U(1) does have a gap. It is a topological distinction, not a dynamical one.

## 3. Numbers (CHECKED)
Method: horizontal vectors have dimension 1, 3, 6 for 1, 2, 3 plaquettes in a row. phi is a polynomial in loop traces solving the vacuum equation; log w_l is a polynomial plus log sin(theta_p). The problem is concave, solved by an interior-point method on sampled fields and tested on untouched ones.

| g^2 | plaquettes | gap | no weights | own plaquettes only | + neighbours | single trial field | mixture of 3 |
|---|---|---|---|---|---|---|---|
| infinity | 1 | 3.000 | 2.00 | 2.999 | | 2.99 | |
| infinity | 2 | 3.000 | 1.64 | 2.08 | 2.15 (degree 7: 2.18) | 2.53 | 2.38 |
| infinity | 3 | 3.000 | 1.38 | 1.48 | 1.50 | 2.10 | 1.99 |
| 2 | 1 | 3.426 | 2.00 | 3.426 | | 3.39 | |
| 2 | 2 | 3.354 | 1.23 | 2.32 | 2.57 | 2.94 | 2.83 |
| 2 | 3 | 3.319 | 0.07 | 1.70 | 1.86 | 2.46 | |
| 1 | 1 | 6.538 | 2.04 | 6.537 | | 6.50 | |
| 1 | 2 | 6.120 | -4.04 | 3.94 | 4.85 | 5.54 | |
Columns 4 to 6 are lower values reached by weights on the constraint fields; on untouched fields the minimum is lower by up to 0.09. The last two are upper bounds up to sampling error (1 to 2%).
**Trial fields asked for by the coordinator.** The smallest single-field values are in column 7. The minimisers are gradients to within 1% in L2, so no non-gradient field did better, and none refutes (W) with mu > 0 here. The mixtures go lower; the first field of each had a non-gradient part of 1 to 7% (the others were not measured). SU(2) at strong coupling is not like U(1): mu* stays >= 0.7 (Theorem 7).
**Falling with the number of plaquettes.** mu/gap: at g = infinity 1, 0.73 to 0.79, 0.50 to 0.66; at g^2 = 2: 1, 0.77 to 0.84, 0.56 to 0.74. That is a loss of about 0.2 of the gap per plaquette, twice. From one and two plaquettes the ratio is slightly better at weak coupling (at least 0.79 at g^2 = 1). Three sizes do not show whether it levels off at finite g.
**Locality.** Part of log w_l that a function of the plaquettes containing l cannot reproduce (relative size in the vacuum): 0.42 for the outer links of two plaquettes at g^2 = 1; 0.33 for three at g^2 = 2, and 0.18 to 0.24 beyond the nearest neighbour. These numbers are soft, because near the optimum the weights are not unique. Range 2 did not raise mu (1.85 against 1.86), but that solve failed on a few untouched fields, so it is not validated.

## 4. Controls
Double well -lam (tr U)^2, one plaquette, g^2 = 1: (W) with w = |f'| returns the true gap, 3.000, 1.293, 0.429, 0.137 at lam = 0 to 3. U(1), one plaquette: best mu = 0 to 3e-3 at x = 0, 0.5, 2, 8, while the gap is 1.0 to 5.4 (angle metric). Rejected, as planted: wrong sign of the weight term (-43); constant weight for the double well (-22).
Finite-difference tests of all gradients and Hessians pass; the vacuum energies of one plaquette agree with check_curvature.log.

## 5. Large volume at weak coupling (MODEL)
By Theorem 2, (W) with mu > 0 needs T(f) < gap x int |X|^2 for the lowest state. Over the orbit space the directions of X_l live in the adjoint bundle at a site, whose curvature is 2 G C(Y,Z). A fluctuation Y at distance r turns the frame by about |A|/(4 pi r), so per unit |X|^2 the turning energy is of order <|A|^2> sum_y G(x,y)^2, i.e. g^2 L in a box of side L.
The gap of L in the perturbative box is about (4/g^2)(2 pi/L). The two are equal at L of order 1/g^2, far below the confinement length e^(10.77/g^2). Beyond that size (W) should fail, whatever the weights. I computed no constant; this is an estimate, not a proof.
**What to use instead.** Keep the direction: replace |grad |X_l||^2 by the covariant energy of X_l, that is, bound from below the operator L + 1/2 + S + Hess F acting on su(2)-valued fields with their orbit-space connection, one component per link. The turning energy then counts for the bound, not against it. For gradients nothing is lost (it is Bochner); the question is again a lower bound for Hess F in typical fields.

## 6. What is missing, next steps
(K) of CURVATURE.md is untouched. Next, in order: (1) make section 5 a theorem: compute T(f) for the two-gluon state at one loop, with its constant; (2) the covariant form with a matrix weight h_l(A) in SU(2) x R on two plaquettes: does it recover the full gap 3 at g = infinity? (3) Theorem 5 with weights depending on pairs of plaquettes, only if a longer strong-coupling range is wanted.

## 7. Self-review
- Theorem 5: the maximum of m/4 + a cos(theta) is read from a grid; the rest is by hand. Theorem 6: the graph facts (each link of a sector lies on a cycle; no double links) need period >= 4.
- Theorem 1 at reducible fields: S is unbounded there; Lambda must make <S,Lambda> integrable. Gradients of smooth invariant functions with bounded coefficients do.
- Lower values in the table hold on finitely many fields; they are not certified bounds. The volume-uniform statements are Theorems 4 to 7 only.
- g^2 = 0.5 was reached for one plaquette only; three plaquettes stop at g^2 = 2 (degree 6 for phi).

Files: weights_num.py, weights_trial.py, weights_control.py and their .log. Usage lines are in the programs. Nothing running, nothing committed.
