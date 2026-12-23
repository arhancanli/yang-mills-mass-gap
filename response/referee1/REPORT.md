# Referee report 1 on ../RESPONSE.md: Theorem C, Lemma T, Theorem L, their table entries, their use in sections 7 and 8

23 Dec 2026, finished 09:00 (+04). The referee did not write RESPONSE.md. Not my part: Theorems G, V, D, W, K, Lemma H.
Programs (own code, no import from ../): ref_C.py, ref_C3.py, ref_T.py, ref_SU2.py, ref_tab.py, each with .log; together about 1.5 minutes.

## Verdict

| Item | Verdict |
|---|---|
| **Theorem C** | **RIGHT.** All four steps hold. The step named as the weak point, (3), is covered literally by the published theorem. Step (4) needs three more lines (text below), no new idea. |
| **Lemma T** | **RIGHT as an identity, signs and factors included; also on compact manifolds, with no curvature term, and on degenerate levels.** The words "for ANY vector field A" are false on R^N without a condition at infinity (counterexample below). The one use made of it, A = grad phi with bounded Hessian, is safe. |
| **Theorem L** | **RIGHT**, constant h/(2 kappa^2) + 3 g tau/(2 kappa^3) confirmed. Its hypothesis is about the unknown interacting vacuum along the whole path, not about the action. |
| **Table entries** | 30-odd numbers recomputed, all agree. One printed formula is wrong by a factor 2 (its numbers are right). |
| **Sections 7, 8** | "(H) rows are upper limits, not tolerances" is right, but the text then says "0.18 fits", which does not follow. "No theorem in a purely local norm" is too strong: what fails is a norm that does not separate the coupling direction, and the statement is MODEL. |

## ERROR

**E1. Lemma T, "For ANY vector field A" (section 3).** On R^N false. One variable, nu = e^(-W): A -> A + c/nu keeps (1/2) div_nu A = g, because (nu A)' is unchanged. The right side changes by -c int W' r_k'^2 dx, and from -r''/2 + W'r'/2 = E r:
   int W' r_k'^2 dx = [E_k r_k^2 + r_k'^2/2] from -inf to +inf = E_k (r_k(+inf)^2 - r_k(-inf)^2).
For W = 0.35 x^4 + 0.4 x^3 + 0.5 x^2 + 0.3 x this is 0.14587 for k = 1 (scaled to r(25) = 1, r(-25) = -0.927, E_1 = 1.032585; integral and boundary formula agree to five digits), so the identity fails for every c != 0. Section 9 says "needs decay of A at infinity"; the statement itself must say it, and decay is more than is needed.
*Replace* "For ANY vector field A with (1/2) div_nu A = g and every eigenfunction r_k" *by* "For every C^1 vector field A with (1/2) div_nu A = g, on R^N in addition |A| <= C(1+|x|) and E_nu[|S||grad r_k|^2] < infinity (both true for A = grad phi with bounded Hess phi; on a compact manifold no condition), and every eigenfunction r_k".

**E2. Section 5, quartic row.** "dP/dlam = 3 x 16T^4/2 x (c_2^2 - c_1^2)": the 1/2 is wrong. d log Z/dlam = -3 N c^2, N_1 = 8T^4, N_2 = 16T^4. Exact test on one site, T = 3: numerical derivative -2.115545, without the 1/2 -2.115552, with it -1.057776. The numbers -0.16, -3.6, -22 come from the right formula (free.py) and are reproduced.
*Replace by* "dP/dlam = 3 x 16T^4 x (c_2^2 - c_1^2)".

## GAP

**G1. Theorem C, step (4): the end points t = 0, 1 and the integration by parts.** Text that closes it:
"Let X_t be the Markov process on [0,1] with law proportional to e^(-U/2)psi(x_0) x (kernel of e^(-H_c)) x e^(-U/2)psi(x_1); its law at time t is nu_t and R_t(X_t) = E[r(X_0)|X_t]. By Jensen the Gram matrix G(t) = E[R_i R_j](t) decreases in the order of matrices on the closed interval, so det G(1) <= det G(1-e) and det G(e) <= det G(0). On [e, 1-e] everything is smooth, R_t(X_t) is a square integrable martingale in reversed time with bracket |grad R|^2 dt, hence G(e) - G(1-e) = integral E[grad R_i . grad R_j] dt. Then e -> 0."
The rest of step (4) is right: d/dt E R^2 = -E|grad R|^2 (redone by hand, cross terms cancel exactly), -d/dt log det G = 2 tr(G^(-1) form) >= 2 sum_(j<=k) lambda_j(nu_t) (Ky Fan, k+1 functions, E_0 = 0), G(0) = 1, G(1) = diag(x_j'^2). Weyl's majorisation with exp(n .), n > 0, gives t'(n) <= t_G(n).

**G2. Sections 0.4 and 7, "0.18 fits, margin 3.3, 1.6, 1.3".** 0.59, 0.30, 0.23 are upper limits of the possible tolerance (section 7 says so); 0.18 is a lower limit of the remainder ("0.18 is a lower bound for 43 terms"). Lower limit below upper limit proves nothing in either direction. The limits also extrapolate slopes 7, 14, 18 (EVIDENCE) linearly over a change of log P by 0.69 to 1.68.
*Replace in 0.4* "the last sub-step may have 0.59, 0.30, 0.23 (T = 2, 3, 4) in sup norm: 0.18 fits. In the one-link rms norm it may have 0.08, 0.04, 0.03: 0.26 does not fit, by 3 to 8." *by* "no theorem in sup norm can allow the last sub-step more than 0.59, 0.30, 0.23 (T = 2, 3, 4): 0.18 is not excluded, and not shown to be allowed. In the one-link rms norm the upper limits are 0.08, 0.04, 0.03: 0.26 is excluded, by 3 to 8 (MODEL: measured slopes, worst direction)."
*Replace in the table* "0.18 fits, margin 3.3, 1.6, 1.3 (8, 4, 3)" *by* "0.18 not excluded; upper limit / 0.18 = 3.3, 1.6, 1.3 (8, 4, 3)".
The rms row argues in the valid direction (upper limit below the measured value).

**G3. Sections 0.5, 7, 8, "no theorem in a purely local norm can carry the chain at large b".** The argument given is right for this: a theorem whose only input is the size phi of the remainder must cover the plaquette term of the same size, hence can give no better than 2.692 b phi in log E, and b phi is 12 to 24 times the allowance for the measured phi. But (a) locality is not what fails. A norm with the coefficient along the coupling weighted by b and the rest by 1 is just as local and is not touched by the argument; it is what section 8, point 2 asks for. (b) It rests on phi at four values of b for one list, on a one-loop slope, on errors adding with the worst sign, and on b^(1/2) read from three points. So MODEL, not a no-go theorem.
*Replace in 7* "So no theorem in a purely local norm can carry the chain at large b with a fixed list" *by* "So (MODEL) with this fixed list no theorem whose only input is the size of the remainder, in a norm that does not separate the direction of the coupling, can carry the chain at large b".
*Replace in 0.5* "every purely local norm fails by a factor 12 to 24" *by* "every norm that does not separate the coupling direction fails by a factor 12 to 24 for the 74-term list (MODEL)". *Replace in 8.2* "No local norm replaces it." *by* "The size of the remainder alone does not replace it."
The arithmetic is right: 0.0858, 0.0215, 0.231, 13.2, 11.7, 15.8, 24.2; 1.4, 3.3, 12.

**G4. Lemma T, degenerate levels.** Not mentioned, but the lemma extends. Add: "On a degenerate level <r_i|v - <v>|r_j> = -E_nu[<grad r_i, S grad r_j>] for all pairs (same proof, E_i = E_j); the derivatives of the sorted energies are the eigenvalues of this matrix, for almost every s, so the bound integrates along a path."

## WORDING

W1. *Theorem C, step (3), sources.* Now read (arXiv texts). *Replace* "(principle: E. Milman, arXiv 1508.00606; both papers quoted from memory and abstracts)" *by* "(Kim and Milman, arXiv 1002.0373, p. 1, Caffarelli's theorem: source exp(-Q), Q(x) = <Ax,x> + <b,x> + c with ANY positive definite A, target exp(-(Q+V)), V convex: a map contracting the Euclidean distance exists; the same is the case 'U quadratic, V arbitrary convex' of their Theorem 1.1. E. Milman, arXiv 1508.00606, Theorem 1.7, contraction principle: lambda_k(target) >= L^(-2) lambda_k(source) for all k for an L-Lipschitz map of complete weighted manifolds. His Theorem 1.1 alone is not enough: it compares with an isotropic Gaussian.)"
W2. *Section 9, first item*: the doubt can be dropped. In the coordinates where the kinetic term is -Laplacian/2 the reference is an anisotropic Gaussian and the metric is Euclidean, which is the quoted case. Two short independent reasons: (i) at the maximum over x and e of phi_ee for the Brenier potential, e is an eigenvector of D^2 phi with eigenvalue l, and the second derivative of the Monge-Ampere equation gives (l^2 - 1) e.Ae <= 0, for any A; (ii) the reverse flow has velocity -grad log P_t f in the metric of the generator, log P_t f is concave, so the flow expands that metric.
W3. *Section 0.2, Theorem C*: add "delta < m^2".
W4. *Section 5, "Massless field, gradient perturbation"*: Theorem C needs D > 0, and the box numbers 0.30, 0.18, 0.14, 0.14 are for a MASSIVE field (m^2 = 100.6, 10.4, 1.22, 0.254, tuned to P = 1/92) with D_1 = D, mass term included. *Replace* "Massless field, gradient perturbation | (1-delta)^(1/2), uniform down to zero energy; in the box delta =" *by* "Perturbation with Hess V >= -delta D | (1-delta)^(1/2) in continuous time, uniform as m -> 0; in the box, m^2 tuned to P = 1/92, delta =". (Lowering only the gradient part at fixed m^2 allows 0.58, 0.34, 0.37 at T = 4, 8, 16.)
W5. *Section 5, Ising row*: 0.0275 is a change of the coupling, that is 0.055 half oscillation per site; the other three are both. (G) = 0.0069 is for one-slice terms and does not apply to the first entry. *Add* "(0.0275 in the coupling = 0.055 half oscillation)" and "(G), one-slice terms: 0.0069". "C as in Lemma T": Ising has discrete time and discrete spins, Lemma T does not apply; *write* "C, defined like the constant in Lemma T".
W6. *Section 5, "Theorem L excluded by its hypothesis, as it must"*: for Ising, Theorem L is not defined at all. The test that speaks is the double well.
W7. *Theorem L, statement*: add "kappa and tau belong to the interacting vacuum W_s, 0 <= s <= 1, which the action does not give directly; tau = 0 is read as g tau = 0 also when g is infinite (mass term)". *Checks*: "true 0.254, 0.274, bound 0.72, 1.17" are first derivatives at s = 0 with kappa, tau at s = 0; say so. A finite step is checked in ref_tab.py.
W8. *Section 4, "Lemma T gives K eps <= ... and so (H)"*: add "in continuous time, if sup|S| is bounded uniformly along the path and in the volume".
W9. *Section 7, last lines*: 1/2 is exact in continuous time; on the isotropic lattice it is "at most 1/2".

## REMARK

R1. *All k against partial sums (Theorem C)*: stated correctly. In continuous time nu does not depend on t, so the contraction principle gives every k. In discrete time only the product of the decays is controlled, because the best subspace may turn with t. I found no violation for a single k (400 random convex U, two sites, and all cases below), so the weaker claim may not be sharp; nothing depends on it.
R2. *Direct proof of Lemma T* that avoids the commutator and its domain, recommended for the text. Antisymmetry gives <r,Kr> = 0, so 0 = 2E_k<r,Kr> = 2<Lr,Kr> = E[grad r . grad(A.grad r + g r)]. Now grad r . grad(A.grad r) = <grad r,S grad r> + (1/2)A.grad|grad r|^2, because the Hessian of a function is symmetric on every Riemannian manifold; the second term gives -E[g|grad r|^2] and cancels; what is left is E<grad r,S grad r> + (1/2)E[grad g.grad r^2] = E<grad r,S grad r> + E[(v-<v>) r^2]. No derivative is commuted with another, hence **no curvature term**. (S = symmetrised covariant derivative. Curvature does return in a Theorem L for SU(2), in the equation for DX.) On R^N cut-off functions with |grad chi| <= C/|x| suffice for |A| <= C(1+|x|).
R3. *The commutator proof in the text is also right*: K* = -K, K1 = g, principal symbol of [L,K] = that of -div_nu(S grad), a real self-adjoint first-order remainder is a multiplication, value on 1 is Lg = v - <v>.
R4. *Theorem L, constant*: row and column sums and the l^2 norm of DX are each <= e^(-kappa t) (M symmetric, dominant); |grad v.D^2X[xi,xi]| <= g tau e^(-kappa t)(1-e^(-kappa t))/kappa by the Schur test; integral with weight t: (g tau/kappa)(1/kappa^2 - 1/(4kappa^2)) = 3 g tau/(4 kappa^3) and h/(4 kappa^2). Times 2: as printed. -L^(-2)(v-<v>) = -integral t e^(-tL)(v-<v>) dt is right.
R5. *sup|S| is wasteful on a compact group*: one SU(2) variable, U = -1.2x_0 + 0.8x_0^2, v = x_1: 2 sup|S| = 8.8 while the three lowest levels do not move. This supports the averaged form proposed in section 8.
R6. *thmC.py tests only D_1 = 1.* Here also D_1 = D and general D_1 >= 0.

## Numbers

*Theorem C* (oscillator basis and Gauss-Hermite; the author uses a position grid). 430 models with one and two sites, D_1 = 1, D, general: no violation of t' <= t (n = 1, 2, 3, 5, 9) or of the partial sums; closest approach to equality: 8e-5 in the sums, 2e-4 in log t. PLANTED delta x 0.9: 60 of 60 (one site), 5 of 40 (two sites) violated. Step (3) directly (ref_C3.py, exact Mehler kernels): lambda_k(nu_t) - E_k^G >= 0.017 for k <= 6, t = 0, 1/4, 1/2, 1, 15 models; PLANTED non-convex U: 12 of 15 violated. (A first version of this test in a truncated oscillator basis gave false violations of -0.5; they vanish as the basis grows, and that version was removed.)
*Lemma T*: largest difference 2.7e-8 (one variable, asymmetric quartic), 1.7e-9 (two coupled variables), 3.4e-7 (three variables), 1e-9 (SU(2), class and general potentials and perturbations, off-diagonal entries of degenerate blocks included). PLANTED: wrong sign 0.27 to 2.2, factor 2 0.13 to 1.1, added Ricci term 0.46 to 1.35: all detected.
*Theorem L*: 2 and 3 variables with W known at every field: max|E'|/E 0.31, 0.46, 0.44 <= 2 sup|S| 0.44, 0.66, 5.8 (the last from the tail of a polynomial fit) <= bound 6.6, 3.8, 9.0. Finite step, one variable: 0.028, 0.057, 0.116 <= 0.067, 0.133, 0.302.
*Table entries reproduced*: delta 31.74, 2.613, 0.269, 0.0523; ratio 0.995, 0.973, 0.940, 0.930; d 0.298, 0.179, 0.144, 0.140; quartic -0.16, -3.55, -21.97; double well 0.149, 3.61, 4.00 and 5.3, 233.3, 340.3 (stable under the cut in nu); Ising tolerance 0.0275, 0.1066, 0.0856, 0.1267; C = 1.98, 2.85, 1.47 (the same over all states, not only below 3E_1); volume 2.30, 2.71, 2.82, 2.85 and 3.30, 5.28, 6.85, 8.08; section 7: all entries of the three (H) rows and of the shift row.

## Not checked

Theorems G, V, D, W, K and Lemma H; Theorem 3 of TWO_ENDS beyond its use as a formula; the ordered Ising table, the one-slice row, the C for second neighbours and four spins in other volumes; the measured inputs (7, 14, 18; 1.9, 1.24; 0.18, 0.26, phi; T*); the MODEL claim that dominance fails for SU(2) at b of about 2; whether any interacting lattice field in many variables satisfies the hypothesis of Theorem L uniformly in the volume (a product of single sites does, trivially); the proofs inside the quoted papers; the stability literature of section 1; novelty (none is claimed). No website refused; two papers were read.
