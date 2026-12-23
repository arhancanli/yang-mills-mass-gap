# Referee 1 on coarse/COARSE.md (version 23 Dec 2026 08:23)

Report written 23 Dec 2026, 08:39 (+04). Internal AI referee; I did not write the text. All proofs redone by hand; own programs (ref_free.py, ref_ising.py, ref_err.py with .log).
I had seen the author's logs before writing them, so the comparison is not blind. From the author's code I took only the definition of the Ising block picture (block sums) and of the slope in "old demand".

## Verdict

**Theorems A, B, C (a), (b), (c), D, E are right.** No error in a proof. C (b) can be improved: kappa = kappa_M is a theorem for photons too (finding 6), not only kappa >= 1.
**Two readings of the theorems are wrong:** "one-slice errors are free, however large" (finding 1), and "form 4 speaks of finitely many variables" together with "given (FG)" in the equivalence (finding 2).
**One claim of smallness is not proved** (convex scalars, finding 3), and the plan for (FG) with "typical boundary fields" does not reach (FG) as stated; a small change of Theorem B repairs this (finding 4).
**"Equivalent, not strictly easier": fair.** If anything a little too optimistic: one open statement has become two, (FG) and the bound on Dc. Only the second is implied by form 1.
All numbers I redid agree. Nothing in the text gives, or claims, a mass gap for SU(2).

## Findings

**1. ERROR (section 0 item 4, section 6 after Theorem E and "Against the old demand", section 7 item 5). One-slice errors are not free.**
Theorem E is right, but its variance is taken in the law tilted by the error, theta^2 e^a. There g can be large where it was rare before. Counterexample (ref_err.log 1): two coarse states, k = [[1, .02],[.02, .1]], k >= 0, entries > 0, t = 0.0099 < 1/90, H* = 0.0099.
One-slice error a = (0, log 10): H* = 0.57, and Theorem E itself gives 0.68. The box passes before and fails after. In the author's ring (P = 0.058, blocks of 3) the error c x (sum of u_b u_b' over neighbouring blocks) with ONE sign gives H* = 0.0003, 0.0020, 0.0054, 0.0069 at c = 0, 0.1, 0.2, 0.8.
The author's table used random signs (rms 4 gives 0.0014), which hides the effect. In this ring H* stays below 0.011; the two-state example shows that this is no theorem.
*What is true (c = 0):* take theta = top eigenvector of rho_c^(1/2). Then E g = 0 and E g^2 = e^(H*) - 1 under theta^2 x theta^2. With A = max a - min a the tilted density is at most e^(2A) times the old one, so with d^2 = e^(2A) (e^(H*) - 1) < 1: H*(rho') <= log(1 + d^2/(1-d)^2). A is the TOTAL oscillation, not per block.
*Replace* "So the one-slice part of log rho needs no accuracy of its own, however large (it only moves the reference law)" *by:*
"The one-slice part does not enter X, but it moves the reference law: Var X is taken under theta^2 e^a. If a has total oscillation A, the variance of g grows by at most e^(2A). For a sum over many blocks this is no bound, and a one-slice error can spoil the test (two states: H* from 0.0099 to 0.57 with one error of log 10). One needs in addition that g is small in mean square under the tilted law."
*Replace* in 0.4 "one-slice errors are free, cross errors need about 0.2 in total mean square" *by* "one-slice errors enter only through the reference law (no bound for large ones), cross errors need a total root mean square of about 0.2 under that law". In section 6, first bullet, delete "One-slice errors are free". In 7.5 replace "only the cross part counts" by "the one-slice part counts only through the reference law".

**2. ERROR in the statement of form 4 (section 6); the verdict survives.**
(a) Form 4 contains the clause "P - Dc <= e". That clause speaks about the whole fine field, so form 4 is not a statement on finitely many links. (b) With this clause (FG) is not needed for the equivalence: form 4 gives P <= 0.058 at once; conversely, if P <= 0.029 then P - Dc <= 0.029 and Dc <= 0.029, which is form 4 with e = 0.029 for EVERY block map and every m, even a bad one.
(P <= 0.029 follows from P <= 0.058 on a box about 2^9 times larger at the same bare coupling, PAPER Theorem 3.0.) (c) Form 1 has a window of couplings; form 4 has none.
*Replace form 4 and the next paragraph by:*
"**Form 4.** There are R_0, m and e > 0 with -2 log(1 - (2/(m kappa)) Theta(R_0/2;(4,4,4);b)) < e on the window |b - bbar| <= eps(R_0) of form 1, such that on this window and on all fine lattices the block links at scale R_0/m of two opposite slices of the torus of side 2R_0 have Dc <= 0.058 - e.
(FG) and form 4 give form 1 (Corollary 1). Form 1 with a margin gives form 4 for m large, without (FG), because Dc <= P. So, given (FG), the two are equivalent. (FG) itself is not known to follow from form 1; the pair (FG) + form 4 is at least as strong as form 1."

**3. GAP (sections 0.2, 7.1): "for convex scalars it is small uniformly in cutoff and volume (Theorem C, with the bound on U)".**
Theorem C gives kappa, not U. No bound of U or of t(L/2;w) is given for interacting scalars, and log(1 + t(L/2;w)) is not bounded over all convex v (a flat v lets the constant mode have arbitrarily many low levels). "Uniform in the volume" is wrong for P - Dc also for free fields: it is extensive, as the table says.
*Repair.* If v'' >= m^2 > 0: by C (c) nu = e^(-W) with Hess W >= 2 Omega_m, so nu is the image of the free Gaussian vacuum of mass m under a map with Lipschitz constant 1 (Caffarelli's contraction theorem; QUOTED from memory, not looked up). Composition with this map keeps variances and does not raise E|grad r|^2, so by min-max E_n >= E_n(free, mass m) for all n, and t(s;w) <= t_free,m(s;w).
*Replace the sentence by:* "For free fields, and for scalars with v'' >= m^2 > 0 (levels above the free ones, by Caffarelli), P - Dc is small when l is small, uniformly in the cutoff, on a slice of fixed size; it is proportional to the volume of the slice." In 0.1 add after "No volume factor": "in front; the thermal energy U contains the volume".

**4. GAP (next attack 1): (FG) for "typical boundary fields" is not (FG).** (FG), and also its version with a defect eta ||r||^2, are statements about all r, including those that live on untypical block fields. A bound on typical fields gives neither. What Theorem B needs is weaker, and this holds:
"**Theorem B'.** Let G be a set of coarse pictures with integral over G of nu(z) Var(r|z) dm <= (l/kappa) <r,H r> for all r. Then P - Dc <= -2 log(1 - (l/kappa) U - p(G^c)), p = law of the picture of one slice on the SHORT torus L x w.
*Proof.* For z outside G bound the loss by integral w(z|x) |psi_n|^2 dmu. Its thermal sum over n is integral over G^c of Tr k_zz dm = p(G^c) Tr k. QED"
In continuous time the condition on G is one inequality per fibre z in G: Var(r|z) <= (l/2 kappa) E[|grad r|^2 | z]. p(G^c) is again proportional to the number of blocks.

**5. GAP (small; section 6): "a little noise on the block links makes rho smooth and Theorem A still holds".** True, but the fine part is then larger, and (FG) for the exact block links does not by itself give (FG) for the noisy ones. *Repair for (a), (b), (c):* noise of variance v per normalised block mode adds E/v to the Hessian, and 2 Omega + E/v >= 2 (kappa/l) Q + E/v, because Omega >= (kappa/l) Q. So for v <= l/(2 kappa) (FG) holds for the noisy picture with the SAME kappa. For SU(2) it has to be assumed.

**6. REMARK, improvement of C (b): kappa = kappa_M for photons is proved.** Let g(a) be the mean of f_i in the plane a, a = -1 the near face. (a+1) g(M-1)/M + (M-1-a) g(-1)/M is the straight line between the two faces, so h = g - line vanishes at a = -1 and a = M-1. The lowest Dirichlet eigenvalue on M steps is 4 sin^2(pi/2M) = lambda_M,
so sum |h|^2 <= lambda_M^(-1) sum |g(a+1) - g(a)|^2. The part f_i - g(a) has mean zero in the plane and costs lambda_M^(-1) times its transverse gradients. The two parts are orthogonal, each link step is used once: ||f - b||^2 <= lambda_M^(-1) <f,-Delta f>. Checked: the largest ratio times lambda_M is 1.000000 for M = 2, 3, 4 (ref_free.log 2).
*Replace* in (b) "with kappa >= 1 ... (proved for scalars only)" by "with kappa = kappa_M", the last three lines of its proof by the above, and in "Free fields, stronger" "photons with lambda_M replaced by M^(-2)" by "photons with the same lambda_M".

**7. REMARK, discrete time (self-review, second point; needed because Corollary 1 is used on the Wilson lattice).** For free fields on the isotropic lattice (FG) for H = -log T is one line more. It reads Q (s/omega) Q <= (l/kappa) Q s Q, s = sinh omega >= (-Delta + m^2)^(1/2). As s/omega <= 1 + 0.236 s, it holds with l/kappa = M/kappa_M + 0.236.
Exact best constants (8 block momenta): 2.63, 2.89, 2.99, 3.07 for M = 2, 3, 4, 6; the bound gives 2.12, 2.43, 2.59, 2.77. So write "continuous time: kappa_M; isotropic lattice: kappa_M/(1 + 0.236 kappa_M/M)". For (c) and for SU(2) discrete time stays open.

**8. WORDING (section 6, "Against the old demand").** (i) "may change by 0.036 per site": this is 0.029 divided by the slope at P = 0.058, that is for P going from 0.058 to 0.087; the text does not say so. I get slope 0.794 and 0.0365 (author 0.804, 0.036; forward difference). The true finite change is about 0.030, since P is convex there (P = 0.0936 at 0.036).
(ii) 0.0001 = 0.029/288 comes from TWO_ENDS **Theorem 1** (2|B_2| eps), not from Theorem 2, the last one named before it. (iii) The comparison is with the weaker theorem. The terms used are short ranged, so the estimate of TWO_ENDS Theorem 3 (Theorem 2 plus second order) applies and allows 7.6e-4. *Replace* "the sup-norm theorem allows 0.0001: a factor 360 to 770" by
"for a change of P by 0.029 (linear); TWO_ENDS Theorem 1 allows 0.0001, its Theorem 3 for short terms 0.0008: a factor 360 to 770, respectively 50 to 100".

**9. WORDING, (FG) is sufficient, not necessary.** 0.3 "is what is needed for SU(2)" -> "would suffice for SU(2)". Table, antiferromagnet: "it is exactly (FG)" -> "it needs a hypothesis such as (FG)". (P - Dc <= P is small without (FG) in every box that passes.)

**10. WORDING, notation in section 2.** lambda_0 is first the top eigenvalue of k = T^L, then of T. Write H = -log T + log Lambda, Lambda = top eigenvalue of T. At theta = pi use |T| (L even). Say that H acts on L^2(nu) through r -> psi_0^(-1) H psi_0 r.

**11. REMARK, a shorter proof of Theorem A that settles the weak spots.** Put a_z = k^(1/2) w(z|.) k^(1/2) (for block maps a_u = h_u* h_u, h_u = k^(1/2) restricted to the fibre u). Then a_z >= 0, integral a_z dm = k, ||a_z||_2 = ||k_zz||_2, Tr a_z = Tr k_zz and rho(z,z') ||k||_2^2 = <a_z,a_z'>.
The lemma is Cauchy-Schwarz; Dc >= 0 and the chain rule are the triangle inequality, for channels and block maps alike. In the text, "the operator with blocks k_zz' is V k V*, hence >= 0" should be said for each pair (z,z'), because single pictures have measure zero.
*Measure-zero question:* a_u is Bochner integrable (integral ||a_u||_2 < infinity), so averages of rho over small balls around (u,u) converge to ||a_u||^2 for almost every u. Hence the diagonal, and Dc, are determined by the joint LAW, although the diagonal is a null set. The block map need only be measurable. *Add this to section 1; it justifies "it sees only rho".*

**12. REMARK, how many links.** Corollary 1 says "finitely many"; the number is large. For free gluons L U = 12.3 and log(1 + t(L/2;2L)) = 36.9, so P - Dc <= 0.029 needs m >= 272 with U itself and m >= 1632 with the bound of the corollary: 5e8 and 1e11 block links (e = 0.01: 1e10 and 2.5e12). The true (l/L)^3 law would need only m about 6 (MODEL). So next attack 3 (a better rate) matters.
Theorem D has a square root: right side <= 1.0055 needs S <= 1.5e-5.

**13. REMARK, C (c), degenerate form.** No limit of masses is needed. With psi = e^(-<phi,Omega phi>/2) g the free evolution acts on g by an Ornstein-Uhlenbeck semigroup (heat flow on the constant mode), which keeps log-concavity by Prekopa; multiplication by e^(-t sum v) keeps it too. The author's limit also works if the mass is added to H, not taken out of v.

## The points checked and found right
Lemma for channels; choice of f_z (unit vector; continuity of psi_n makes fibre values meaningful) and the formula for delta_n when psi_0 has zeros; gauge invariance (g~ from a homomorphism, orbit block has the same 2-norm and trace); U <= (2/L) log(1 + t(L/2;w)) from convexity; the factor 2/(m kappa) in Corollary 1 (kappa is a pure number, l and L in the same unit);
kappa_M = M lambda_M^(1/2) = 2.83, 3.00, 3.06; Q <= lambda_M^(-1)(-Delta) and its root; weights (a+1)/M, (M-1-a)/M and that beta is divergence-free; x^(1/2) tanh(c x^(1/2)) = sum (2/c) x/(x+c_j), operator monotone, 0 at x = 0; c = 0.760; the determinant formulas for P - Dc and Dc;
in D: k(x,y) >= 0 is used where the author says (||k^c|| = 1 for a kernel >= 0), ||k||^2 - ||k^c||^2 <= 2S, 1.0055^2 < 1 + 1/90; in E: symmetry (the same a on both slices) is needed for q x q.

## Kill tests redone
| Row | mine | COARSE |
|---|---|---|
| photons, l/L = 1/2, M = 12: P, Dc, fine | 1.96637, 1.70596, 0.26041 | 0.260 |
| photons, 1/4, M = 12 | 1.94899, 1.91999, 0.02900 | 0.0290 |
| photons, 1/8, M = 8; slice 4L; straight lines M = 4, 12 (share) | 0.00323; 0.03289; 0.59, 0.84 | 0.0032; 0.0329; up to 0.84 |
| scalar, 1/2, 1/4, 1/8 | 0.1450, 0.01737, 0.00197 | 0.145, 0.0174, 0.0020 |
| critical Ising, 16 sites, full kernel (no levels dropped), l/L = 1, 1/2, 1/4; P by Kaufman's formula 0.79096 | 0.04627, 0.00631, 0.00067 | 0.0463, 0.0063, 0.0007 |
| same, N = 8 and 12 at l = L and L/2 | 0.0582, 0.0487; 0.0096, 0.0068 | same |
| **antiferromagnet**, 12 sites, blocks of 2, critical and K = 0.8 | fine 0.6931, 0.6928, Dc 0.1031, 0.0004 | same: it fails, as it must |
| ordered ring K = 0.55, l = L | P 0.7024, fine 0.0033 | same |
| P = 0.058 at K = 0.28747; Dc, H* (blocks of 3) | 0.05351, 0.000289 | same |
| Theorems A (two channels in a chain), B, E on 400 random kernels | no violation | |

## Prior work in our own files
- INFORMATION Theorem 4 already has "block test equivalent to lattice test, given a locality hypothesis"; section 5 says so. The order-1/2 test and its exact minimum are INFORMATION Theorem 1; Theorem D at z = x is that theorem. Both are credited. Not there: Theorem B, (FG), Theorems C and E.
- CLAIMS part D (Gounder and Schmidt) has, for Gaussian noise, both the monotone lower bound Dc <= P and an exact formula for P - Dc. So "New here: an identity instead of an inequality" is new only against INFORMATION. *Write:* "New against lane information: an identity (for Gaussian noise an identity for P - Dc is Gounder and Schmidt's), one slice, no slab, ..." The credit line at the top is correct.

## Not checked
The rows O(3), SU(2) x SU(2), double well, theta = pi, the best constants of (FG) in Ising; the chain over scales of the free gluons; dP/d eta of the free scalar in 4D; second-neighbour and four-spin tolerances (0.049, 0.078); the Dc column of the error table. Gounder and Schmidt's text (only our summary), Brascamp and Lieb 1976 and Caffarelli 2000 were not opened.
UNEQUAL Theorem V and INFORMATION Theorem 3, on which Corollary 1 rests, including that R_0/2 is an admitted period with its own window. Whether (FG) is plausible for SU(2).
