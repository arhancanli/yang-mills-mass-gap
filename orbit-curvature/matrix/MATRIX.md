# MATRIX: criterion (W) with matrix weights, and what it can reach in large systems

Lane orbit-curvature/matrix, 22 Dec 2026, 21:09 (+04). Continues ../CURVATURE.md (notation, Lemma 1, Theorems 1 to 4) and ../WEIGHTS.md.
PROVED = full argument here, NOT REFEREED. CHECKED = floating point (matrix_num.log, matrix_trace.log, matrix_controls.log); sampled minima are not certified bounds. MODEL = not proved. No novelty claimed. The mass gap is not proved here.
lambda = true gap of L (gap(H) = (g^2/2) lambda), h = dimension of the horizontal space, V = 1/2 + Q + Hess F on horizontal vectors. mu* = best constant with scalar weights, **mu_mat = best constant with any matrix weight, also one that mixes links.**

## 0. Verdict
1. **Small systems: matrix weights repair most of the loss.** At g = infinity (gap 3) two plaquettes give mu_mat between 2.91 and 2.99 (scalar: 2.18 to 2.38), three give 2.32 to 2.93 (scalar: 1.50 to 1.99). (CHECKED)
2. **Large systems: they cannot recover the gap (Theorem 4, PROVED).** For every weight, mu_mat <= the average of trace(V)/h. This is an average over all directions, so no choice of W moves it.
   At g = infinity in 3D it gives mu_mat <= 0.96 on the 4^3 torus (CHECKED), against the gap 3 and against 0.7 already reached with W = 1. In every volume mu_mat <= 1.895 < 3 when gauge transformations are fixed on a sparse set of sites that leaves the gap at 3 (PROVED).
3. **The ratio falls with the number of plaquettes but not to zero at the two ends that can be computed.** Rows at g = infinity: at most 0.93, 0.86, 0.83, 0.78 for 4, 6, 10, 16 plaquettes, and at least 1/3 for every length. Weak-coupling (Gaussian) limit with many modes: exactly 1/2 (PROVED for the Gaussian model). In between: OPEN.
4. **What is lost (PROVED identity).** A pointwise criterion cannot tell a gauge-invariant state from one with free colour charges whose field energy is not counted. mu_mat is a lower bound for that larger class, not for the gap alone.
5. **The loss comes only from asking for the inequality field by field.** At g = infinity the same inequality, integrated, holds with the full constant 3 for all gauge-covariant vector fields in every volume (Theorem 5, PROVED). So the next form of the criterion should be an operator inequality on finite blocks, not a pointwise one.

## 1. Intuition
X = grad f is one vector field. A pointwise inequality must hold for every vector at every field, so it also controls mixtures of many vector fields, and in a mixture the colour direction may turn at no cost.
Extremal examples: two gradients that do not commute (two plaquettes sharing a link); the full mixture of all directions (large volume). Which hypothesis does the work: non-commutativity; for U(1) the gradients of plaquette angles commute.
Units: V, mu, lambda are numbers. Limits: h = 1 has no loss; many weakly coupled modes lose exactly one half. Toolbox: completing squares, duality, traces, spin networks.

## 2. The criterion
**Theorem 1. PROVED.** On the regular orbit space let B_i (i a horizontal direction) be smooth gauge-covariant symmetric h x h matrices, bounded with bounded support away from reducible fields, or limits of such. If almost everywhere
   **V - div_F B - sum_i B_i^2 >= mu,   div_F B = sum_i (nabla_i B_i - (nabla_i F) B_i),**   (W-mat)
then gap(H) >= (g^2/2) mu. With X = W Y, W invertible and (nabla_i W) W^(-1) symmetric, put B_i = (nabla_i W) W^(-1); then (W-mat) reads **V + (LW) W^(-1) >= mu**. For any other W the same computation gives (W-mat) with the symmetric part of (nabla_i W) W^(-1).
Proof. Bochner on the orbit space: lambda int |X|^2 = int ( |nabla X|^2 + V(X,X) ) for X = grad f_1. From 0 <= sum_i |nabla_i X - B_i X|^2 and 2 <nabla_i X, B_i X> = nabla_i <X, B_i X> - <X, (nabla_i B_i) X> (B_i symmetric), integrate by parts.
(LW)W^(-1) = -div_F B - sum B_i^2 is the product rule. If (nabla_i W) W^(-1) = B_i + A_i, A_i antisymmetric, then X = WY gives nabla_i X = W nabla_i Y + (B_i + A_i) X; completing the square in the first-order term costs |A_i X|^2, and -(B_i+A_i)^2 - A_i^T A_i has symmetric part -B_i^2. QED
**One 3x3 matrix per link is a special case, and the scalar weights too.** If B~_i acts on all link vectors and the criterion is written with S as in (W), then P_h B~_i P_h gives at least the same mu in (W-mat): the two forms differ by sum_i |P_v nabla_i X - P_v B~_i X|^2 >= 0, because S + sum_i |P_v nabla_i X|^2 = Q. So mu* <= mu_mat.
**Gradient-aware form.** X is a gradient, so nabla_i X_j is symmetric in i, j. Then sum B_i^2 may be replaced by the smaller sum_ij s_ij s_ij^T, where s is the part of B symmetric in (i, j). Call the best constant mu_grad >= mu_mat. Theorem 4 covers it.
**Literature.** This is the intertwining method. Arnaudon, Bonnefont, Joulin, [arXiv:1602.03836](https://arxiv.org/abs/1602.03836), in R^d: weight matrix A = W^(-1), Theorem 3.2 (gap >= inf rho_A under the same symmetry condition), equality in dimension one with a = 1/f_1', a diagonal choice for products; they write that optimality "is not so clear in the multi-dimensional context".
Huguet, [arXiv:1912.05376](https://arxiv.org/abs/1912.05376), on Riemannian manifolds: twists in GL(TM), Theorem 6.5 and Proposition 6.6 (symmetric case), Theorem 7.2 and Proposition 7.4 (general case). Both read through a page tool, not in full. What is specific here is the orbit space and V.
Not opened: Bonnefont, Joulin, [arXiv:1710.08106](https://arxiv.org/abs/1710.08106); one-form methods for lattice spins (Helffer; [Shigekawa](https://www.numdam.org/item/AST_2009__327__115_0/)).

## 3. Upper bounds for every weight, and when nothing is lost
**Theorem 2 (duality). PROVED (inequality).** Let Lambda >= 0 be a gauge-covariant field of symmetric forms, smooth, with integrable <V, Lambda>. Then
   mu_mat int tr Lambda <= int <V, Lambda> + J(Lambda),   J = int sum_i tr(Lambda B_i^2), B_i the symmetric solution of B_i Lambda + Lambda B_i = nabla_i Lambda.
If Lambda = sum_(k<=K) X_k tensor X_k, then for EVERY antisymmetric K x K matrix field A_i: **J <= int sum_(i,k) |nabla_i X_k + sum_j A_i^(kj) X_j|^2.**
Proof. Contract (W-mat) with Lambda, integrate by parts, maximise over B. For the second part expand 0 <= sum |nabla_i X_k + (A_i X)_k - B_i X_k|^2; A drops out of the cross term because B_i is symmetric. QED
(J is a quarter of the quantum Fisher information, and the second form is its minimum over purifications; standard, from memory.) The index k behaves as a colour charge that is transported by an arbitrary connection at no cost. That is statement 4 of the verdict. That both sides of the duality meet is the usual minimax statement (MODEL).

**Theorem 3 (is the full gap reached?). PROVED.**
(a) h = 1 (one plaquette): yes, W = |f_1'| (Theorem 3 of ../WEIGHTS.md). Also for blocks without common sites.
(b) If L f_k = lambda_k f_k for k = 1..h with lambda_k >= lambda, and the gradients are independent almost everywhere and commute as vector fields, then W = (grad f_1, .., grad f_h) gives V + (LW)W^(-1) = W diag(lambda_k) W^(-1) >= lambda. This W is singular where the gradients become dependent: critical points and reducible fields.
(c) If f_1, f_2 both have the lowest eigenvalue lambda, then
   **mu_mat <= lambda - int |[grad f_1, grad f_2]|^2 / (|grad f_1|^2 + |grad f_2|^2) dnu / int (|grad f_1|^2 + |grad f_2|^2) dnu,** so commuting gradients are also necessary.
(d) Two plaquettes sharing one link, g = infinity: mu_mat < 3. With a, b, c = half traces of U, V, UV: <grad c, [grad a, grad b]> = (3/16)(b^2 - a^2), not zero. The bound in (c) is 2.9927 (CHECKED, quadrature).
Proof. (b) Differentiating the eigenvalue equation gives (L + V) grad f_k = lambda_k grad f_k. <grad f_j, nabla_i grad f_k> - <grad f_k, nabla_i grad f_j> = [grad f_j, grad f_k]_i up to sign, as Hessians are symmetric. So commuting means W^T nabla_i W symmetric, i.e. B_i symmetric; the matrix is then symmetric with eigenvalues lambda_k.
(c) Theorem 2 with K = 2, A_i the best rotation. (d) grad a . grad b = (c-ab)/4, grad a . grad c = (3/4)(b-ac), grad b . grad c = (3/4)(a-bc), |grad a|^2 = 1-a^2; use [X,Y]c = X(Yc) - Y(Xc). QED
The first excited state alone does not determine W: it fixes B_i only on one vector, B_i X_1 = nabla_i X_1; the rest must be completed, and (c) shows when it cannot be. The Hessian of an eigenfunction is not a good weight: in one dimension W = f'' gives lambda - F'' - F''' f'/f'', which for a Gaussian is half the gap.

**Theorem 4 (trace obstruction). PROVED.** At least two independent loops, any coupling, any graph. If int tr V dnu is finite,
   **mu_mat <= mu_grad <= (1/h) int tr_h V dnu = 1/2 + (1/h) int tr_h Q dnu + (1/h) int tr_h Hess F dnu.**
Proof. Take the trace of (W-mat): the squares are >= 0 and int tr div_F B = 0. Reducible fields: multiply by chi^2, chi a cut-off; the error is h int |grad chi|^2, which can be made small because their codimension in M is at least 2. QED
The integrated bound of Arnaudon, Bonnefont and Joulin (Theorem 3.3, harmonic mean of the lowest eigenvalue) is below the same number.
**Corollary (3D, g = infinity, every volume). PROVED, with one 63 x 63 matrix inverse in floating point.** Torus of period 4m, gauge transformations equal to 1 on the sublattice (4Z)^3. Then lambda = 3 and V <= 1.895 at every field, so mu_mat <= 1.895.
Proof. *Gap.* Expand in link spins. At a site outside (4Z)^3 the number of non-trivial links is not 1. So the non-trivial links contain a cycle (at least 4 links) or a path between two different sites of (4Z)^3 (at least 4 links), each costing at least 3/4; one plaquette gives 3.
*V.* As in Theorem 1 (c) of ../CURVATURE.md, |K_l| <= k_l = (G_0(x,x) + G_0(y,y) + 2 G_0(x,y))/4 with the scalar Green function that vanishes on (4Z)^3, so Q <= 2S <= 4 max k_l. By summing over images the torus of period 4 is the worst: max k_l = 0.3487. QED
**Full gauge group (CHECKED):** trace bound 0.958 on the 3^3 and 4^3 tori, 1.38 on 2D tori. On the 4^3 torus the gap is 3, so 0.23 <= mu_mat/lambda <= 0.32, the lower value from W = 1.

**Theorem 5 (nothing is lost before the inequality is made pointwise). PROVED.** g = infinity, any graph without cycles shorter than 4. For every gauge-covariant vector field X on M, gradient or not, horizontal or not:  int ( |nabla X|^2 + 1/2 |X|^2 ) >= 3 int |X|^2.
Proof. The left side is the Hodge Laplacian on one-forms, which acts on each component X_l separately. On link m other than l the eigenvalues are j(j+1). On link l the form has spins (j,j), j >= 1/2, value j(j+1), or (j+1,j), (j,j+1), value (j+1)^2; the two spins belong to its two ends. Gauge invariance: no site has exactly one non-trivial link end.
If both spins on l are non-zero, the non-trivial links form a graph without end points, so they contain a cycle: at least 4 x 3/4. If l has spins (1,0) it costs 1, and the other links form a non-empty graph with at most one end point, which again contains a cycle: at least 1 + 3. QED

## 4. Weak coupling, many modes
**Theorem 6 (Gaussian model). PROVED.** R^(3N), SO(3) acting on all a_k together, F = sum_k w_k |a_k|^2, w_1 the smallest. On invariant functions lambda = 4 w_1, and
   2 w_1 <= mu_mat <= 2 w_1 (1 + C e),   e = (1 + w_max/w_1) / (w_1 sum_k 1/w_k), N large.   So **mu_mat/lambda -> 1/2** for a long row (e of order 1/N) and for the photon modes of a 3D box of side L (e of order 1/L).
Proof. Lower: W = 1, Q >= 0, Hess F >= 2 w_1. The lowest invariant polynomial is quadratic: 4 w_1. Upper: Theorem 2 with X_a = P_h e_(1a), a = 1..3, the lowest mode with all three colours. The vertical part of e_(1a), the curvature term and the derivatives of P_h are all controlled by the inverse of I = sum_k ( |a_k|^2 - a_k a_k^T ), of size (sum 1/w_k)^(-1). QED
CHECKED, trial value/gap with the frequencies of a row: 1.04, 0.77, 0.63, 0.56 for N = 5, 10, 20, 40. Reading: an invariant state needs two gluons; a pointwise criterion sees one gluon with a free colour index. That the lattice theory at fixed volume has this limit as g -> 0 is used only as MODEL.
**Larger volumes (MODEL).** ../WEIGHTS.md section 5 found that scalar weights should fail beyond size 1/g^2, because the frame at a far site turns. That turning is common to all links in the support of X, and the free connection A of Theorem 2 removes it; what remains for modes of wavelength l is of order 1/l, small against 1/(g^2 l). So that obstacle does not apply to matrix weights. No other obstruction was found at weak coupling, and no construction either.

## 5. Numbers (CHECKED)
Lower: B = polynomial in loop traces times grad t_a tensor (grad t_b . grad t_c), plus singular terms at reducible fields for n = 2; interior-point method; the value given is the minimum on untouched random fields. Upper: Theorem 2 with polynomial trial forms (n = 2: quadrature; n > 2: fresh Haar samples), n = 10, 16: Theorem 4.

| g^2 | plaquettes | gap | scalar weights (../WEIGHTS.md) | matrix, lower | matrix, upper | mu_mat/gap |
|---|---|---|---|---|---|---|
| infinity | 1 | 3 | 3 | 3 | 3 | 1 (PROVED) |
| infinity | 2 | 3 | 2.18 to 2.38 | 2.91 | 2.989 | 0.97 to 0.997 |
| infinity | 3 | 3 | 1.50 to 1.99 | 2.32 | 2.931 +- 0.007 | 0.77 to 0.98 |
| infinity | 4 | 3 | | 1.98 | 2.786 +- 0.004 | 0.66 to 0.93 |
| infinity | 6 | 3 | | 1 | 2.590 +- 0.007 | 0.33 to 0.86 |
| infinity | 10, 16 | 3 | | 1 | 2.49, 2.35 (+- 0.015) | 0.33 to 0.83, 0.78 |
| infinity | 4^3 torus | 3 | | 0.7 | 0.958 | 0.23 to 0.32 |
| 2 | 2 | 3.354 | 2.57 to 2.83 | 3.16 | the gap | 0.94 to 1 |
| 1 | 2 | 6.120 | 4.85 to 5.54 | 5.81 | the gap | 0.95 to 1 |
| 2 | 3 | 3.319 | 1.86 to 2.46 | 2.20 | the gap | 0.66 to 1 |
"The gap" = the trial forms gave nothing below it (3.355, 6.134, 3.329 +- 0.009). The entries 1 and 0.7 are proved (../WEIGHTS.md, Theorem 7). The lower values still rise with the degree (two plaquettes: 2.63, 2.87, 2.91 at degree 2, 4, 6), so for three and more plaquettes they say little about the true mu_mat.
**Local weights.** With only loops of two neighbouring plaquettes in each term: 2.10 to 2.11 for three plaquettes at degree 2 (all loops, degree 3: 2.32) and 1.98 for four. So a local family keeps a good part, but these are fits, not a formula.
**Statement for n plaquettes in a row at g = infinity.** 1 <= mu_mat(n) for every n (PROVED, W = 1), mu_mat(n) < 3 for n = 2 (PROVED), and mu_mat(n) <= 2.35 at n = 16 (CHECKED). mu_mat = 3 is impossible with any local or non-local W for long rows.
**Gradient-aware form.** Two plaquettes: no trial form went below 3.000, lower value 2.88. It may reach the gap for two plaquettes; Theorem 4 excludes it for long rows and in 3D.

## 6. Controls (matrix_controls.log, RESULT OK)
- U(1): mu_mat <= 0 at every coupling (PROVED: the orbit space is a flat torus with a harmonic one-form X; Theorem 2 with X tensor X gives 0). CHECKED for two plaquettes at x = 0, 1, 3. So no gap is claimed at weak coupling in large systems; at strong coupling the criterion misses the gap of the compact theory.
- Double well on two plaquettes, F = -kap (a^2 + b^2): gaps 3.000, 1.401, 0.303, 0.042 at kap = 0, 2, 5, 8; criterion 2.78, 1.16, 0.02, -1.3. It never exceeds the small gap, but at kap = 8 the fitted weights no longer show a positive one.
- Planted wrong criterion (+B^2 instead of -B^2), one plaquette: it would claim 10 against the gap 3 and is refused.
- Bochner identity on two plaquettes, which tests Q and all Hessians: 3, 3, 4.5 to ten digits. Divergence identity for all weight terms: 3e-16.

## 7. What this decides, and next steps
Pointwise criteria with weights, scalar or matrix, cannot give the full gap in large systems. They may give a fixed fraction of it; nothing here refutes that at intermediate coupling, and nothing proves it. (W-mat) asks for more than (K) of ../CURVATURE.md, since it also covers free colour charges, so it is a harder statement, not a shortcut. (K) is untouched.
1. **Operator inequality on blocks.** Write int (|nabla X|^2 + V(X,X)) as a sum over blocks of plaquettes and ask for each block operator, not each field, to be >= mu. Theorem 5 says that at g = infinity nothing is lost in the limit of large blocks. To compute: the block constant for rows at g = infinity and g^2 = 2, blocks of 2 and 3.
2. Theorem 2 at finite coupling in 3D with Lambda = low modes of the covariant fluctuation operator: does the ratio stay of order 1/2 beyond the size 1/g^2?
3. The gradient-aware form on two plaquettes: prove or refute mu_grad = 3.

## 8. Self-review
- Theorem 4 needs int tr V finite. For two plaquettes it is infinite (V grows like distance^(-2) at codimension 2), so the theorem is empty there and Theorem 3 (c) is used.
- The 3^3 torus has winding loops of 3 links, so its gap is 9/4; ratios are quoted only for 4^3.
- In Theorem 6 the constant C is not computed. The step from the lattice to the Gaussian model is MODEL.
- Class of weights: the proofs use bounded B_i or limits. A singular B_i with a flux at the reducible fields would need a separate argument; none was needed.
- Two early runs for four plaquettes used a singular term that is not allowed for n > 2; they failed on untouched fields, stay in the log and are not used.
- **Correction needed in ../WEIGHTS.md, Theorem 7 (b), "The gap is 3 in all cases":** with frozen boundary this is false. Half the trace of a link between two frozen sites is an allowed function with eigenvalue 3/4. The bounds for mu* there stand; the comparison with 3 must use the torus. That is why the Corollary above fixes sites at distance 4.

Files: matlib.py, matrix_primal.py, matrix_dual.py, matrix_trace.py, matrix_controls.py and the logs. Usage lines are in the programs. Nothing running, nothing committed.
