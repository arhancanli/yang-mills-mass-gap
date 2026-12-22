# ML1: one exact blocking step on two periodic boxes, scalar included

Date: 22 Dec 2026 12:15 (+04). Status: PAPER PROOF, NOT REFEREED. It is a proof RELATIVE TO THE TEXT: it takes the constructions and
one-period estimates of OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026 (cym.txt, cited [p.N]) as given. We have not
checked those. No novelty claim (prior art not searched). Target: ML1 of ../continuum-transfer/B_PROOF.md, 5.1.

## 0. Result

**Theorem ML1.** With the stipulation S (section 1) and Delta_m read as in Definition 2.3, clauses (a)-(e) of ML1 hold, with
 theta_m(R) = A_m exp(-c_m R/a_{m-1}),  c_m = min( a/(60 r_{m-1}), c_{L_m} ),
A_m, W_m and 1/c_m at most a constant times bh_m = beta-bar + b s_m (so polylogarithmic in 1/a_m), uniformly in N and R' >= R.

| Clause | Status | What theta_m is made of |
|---|---|---|
| (a) regular and forced families | proved (section 5) | only the kinetic number eps_kin, fed back by the reset |
| (b) coupling | proved (section 5) | output labels of diameter >= R/(20 a_{m-1}) |
| (c) scalar | proved (section 6) | the same labels, plus the finite-mesh error of one flat log det |
| (d) start data | proved, stronger: Delta_N = 0 (section 7) | nothing |
| (e) summability | proved (section 8); also Lambda(R) -> 0 | |

Changed against the statement in B_PROOF.md: Delta_m runs over labels of small DIAMETER, not over all labels that are nonwrapping
about their own anchor (reason in 2.4). Sections 5.2-5.4 of B_PROOF.md go through unchanged (section 9). What a referee must check
is listed in section 10.

**Why it is true.** Given the coarse field, a step integrates only fluctuations with a mass: block average and tree gauge give the gap
(8.37), which "includes harmonic modes" and has a constant "independent of the period" [p.73-74]. So nothing in one step feels a
flat holonomy around the box except through chains of length R/a_{m-1}. Power-law finite-size terms (zero modes, R^-4 log beta) sit
only in the last integral Z^_0(R), never in the scalars w_m. The text cuts every kernel at a finite range before it integrates, so
most terms are not just close on the two boxes: they are the same function. The work is to find the few places where a sum over all
translations is taken. There are four: the Laurent tensor T, the number eps_kin, the constants F_i(1), and log det A_flat.

## 1. The step, on the cover

Step m -> m-1. L = L_m, R_c = R/a_{m-1} output sites per side, n_c = R_c^4, r = r_{m-1} (localisation radius M_c), t, t' the thresholds,
delta = bg_m^{11/5}, delta' = bg_{m-1}^{11/5}, w, w' the forced caps, ||(E/delta, K/w)|| the normalised norm of x_m.

Notation: bh_m, bg_m = bh_m^{-1/2} are the text's hatted reference couplings, Y its loop bound (Upsilon), aa_m its bound for |e_m|, r_m also its coupling-disk radius
where it occurs in 1/(4r_m) and aa_m/r_m; the localisation radius is always written r or r_{m-1} with a length.

**Input.** The density (7.4) [p.45]: exp( v|Lambda| - beta A_base - sum_i 1_{G_{X_i}} I_i ) * sum_{b adm} prod K_alpha.
 Prescribed part: the kernels, r_2, r_3, r_4. Free part: beta = z, x = (E,K).
**Kernel.** Normalised block kernel Z_{beta kappa}^{-|E'|} exp(-beta kappa sum_b s(V_b Q_b^{-1})) [p.37], |E'| = 4 n_c.
**Output.** The same form with v', beta' = beta + alpha + eps_kin (15.10), E', K' [p.188-189].

**Scalar per output cell.** Collecting (11.3) [p.136], the r = -1 constants [p.169] and "v -> v - (1/n_c) sum_i F_i(1)" [p.186]:
 v_{m-1} = L^4 v_m + w_m,
 w_m(z,x) = -4 log Z_{z kappa} + (3L^4+1) log s_g - (1/(2 n_c)) log det A_flat - S(z,x),
 S(z,x) = (1/n_c) sum_i F_i(1) = sum over i with anchor o_i = 0 of F_i(1)   (translation covariance [p.44, 186]).      (1.1)
 Here s_g = (2 pi g^2)^{dim G/2} j(0), g = z^{-1/2}; N_nt/n_c = 4L^4 - (L^4-1) = 3L^4+1 counts non-tree fine links; A_flat is the
 truncated flat Gram matrix with empty seed set; F_i are all the regular potentials before their constants are removed.

**Prescribed data do not see the period.**
- "The translation kernels are first constructed without a period"; tori use their periodisation, with lifted path and true length kept [p.48, 50-51, 69].
- r_3', r_4' are defined on the cover; "a single coefficient array on the cover" supplies every period [p.75-76, 88-90].
- r_2' and alpha are the period-LIMIT data [p.43, 76, 104-106]. The finite-period loop error C_L Y e^{-c_L R_c} appears in the text only in
  the BOUND of Lemma 14.1 [p.179-180], never in a definition.
- The schedule (L_m, J_m, r_m, t_m, bh_m, all profiles) is fixed before the period; one threshold R_adm serves all levels [p.194-196].

**Stipulation S.** Every arbitrary choice in the step (shortest paths and ties, hull boxes, result anchors, label splittings, smooth extensions,
lifts, symmetry averages) is made once, on the cover, by a translation covariant rule, and used at all periods. The text already
fixes these choices once for all cutoffs [p.206, 212] and puts paths and kernels on the cover [p.36, 48, 75]. S is a choice we are free to
make, not an extra fact: every such rule is local and only a finite patch of the lattice enters.
Period threshold: add to the finite list allowed on p.196 the conditions R >= 30 and 20(2 C_L r_{m-1} + 1) <= R/a_{m-1}, where C_L r_{m-1} bounds
the radius of every short hull of the text's sections 11, 14, 15 [p.142-145, 180-185] and of the startup [p.192].

## 2. Small labels

d_T is the maximum-norm torus distance in native units; diam(X) = max d_T(x,y) over the complete support X (which contains the image of every
path, window, tag, test and history [p.43-44, 126, 145]).

**Lemma 2.1 (covers).** If each coordinate projection of X lies in an arc with at most R_s/2 + 1 sites of the circle of R_s sites, and 2r+1 <= R_s, then the
connected ball cover number d_r(X) [p.44] is the same on the torus and for the lift of X on Z^4.
Proof. Projecting a cover from Z^4 gives <=. Conversely let [0,l], l <= R_s/2, be the arc in one coordinate. The map of the circle onto [0,l] that is
the identity on [0,l] and goes back from l to 0 over the remaining R_s - l >= l steps, changing by 0 or 1 per step, is 1-Lipschitz. The product map q fixes X, is
1-Lipschitz in maximum norm and sends neighbours to equal or neighbouring sites. So q(B(c,r)) lies in B(q(c),r), the union of the images is connected
and contains X, and replacing each image by its full ball keeps it connected. The number of balls has not grown. QED

**Lemma 2.2 (long labels are expensive).** If diam(X) >= D then d_r(X) >= D/(3r). (A connected union of d balls has diameter <= d(2r+1).)

**Definition 2.3.** kappa_m = 1/20 + (a_0 + ... + a_{m-1})/R, which lies in [1/20, 1/10). A label at level m is *R-small* if diam(X) < kappa_m R/a_m.
On a second period R' >= R use the same absolute bound kappa_m R/a_m. An R-small label lies within 1/10 of the period of its anchor, so it is nonwrapping
in the text's sense and has a unique lift (points of a circle with pairwise distances below a third of its length lie in one arc whose length is their diameter). Delta_m(x,x') is the normalised norm of x - x' restricted to translation classes of R-small labels.
x^s is x with all other labels set to zero.

**2.4 Why diameter.** The text tests wrapping about each label's own anchor [p.44]. A union can be nonwrapping about its anchor while a constituent is wrapping
about another one. Diameter is monotone under inclusion, so this cannot happen for small labels.

**Lemma 2.5 (transplant).** Let x' be an input at period R'. Put its R-small classes on the torus R; call the result x''. Then x'' is an admissible input at
period R (covariance, gauge invariance, E_i(1) = 0, zero affine Hessian on the lift), and ||x''|| = ||x'^s|| <= ||x'||.
Proof. Coefficients are functions of the links in X (and one-plaquette flag reads), which lift. Distances from the anchor and, by 2.1, cover numbers agree, so
each weighted term of the anchored and of the hit norm [p.44-45] agrees; both suprema run over the same classes. The affine test is made on the lift [p.44]. QED

**Lemma 2.6 (smallness goes down).** If an output support X' (level m-1) contains the projection pi X of a fine support X and X' is R-small, then X is R-small.
Proof. x = L pi x + rest, |rest| <= (L-1)/2, so diam X <= L diam(pi X) + L - 1 < L(kappa_{m-1} R_c + 1) = kappa_m R/a_m. QED

## 3. Locality of the step

**Proposition 3.1.** Fix N, m, z. Let X' be the support of an R-small output label, regular or forced, taken after all operations of sections 11-15 of the text. Then
its coefficient, as a function of the links on the lift of X', is
 Phi(z, x^s) + eps Psi(z)  (regular),    Phi(z, x^s, eps)  (forced),   eps = eps_kin,                                       (3.1)
where Phi, Psi are the same functions for every admitted period R' >= R, and the lists of R-small output labels are the same. The numbers F_i(1) and
the Hessians B_i of (15.7) of R-small labels depend only on (z, x^s) and are the same too (these are computed before eps exists).

Proof. Three remarks, then the list.
(i) A connected path, or a chain whose jumps are at most r/10, with R-small image stays in one lifted chart; hence it lifts, does not wind, and closes on the torus
only if its lift closes. (ii) Every constituent of a merged label has its projected support inside the merged support, which is a union that includes earlier supports
[p.136, 145-147, 157, 160]. By monotonicity and 2.6 every constituent of an R-small output label is R-small, at this level and in x. (iii) Two R-small sets inside one
R-small union intersect on the torus exactly when their lifts do.

| # | Operation | Pages | Why an R-small result is the same function at R and R' |
|---|---|---|---|
| 1 | Prescribed kernels and arrays, alpha | 39-43, 48, 75-76, 88-90 | defined on the cover (section 1); a path label with small image has one lift |
| 2 | Gram matrix A, source j, windows O_i, C, mean a-bar | 114, 119-124, (10.18)-(10.19) | every factor is cut at path length r/10^5, entries have range r/100, windows r/20, full dependence 15r [table p.124]; with period >> r one lift contributes to each entry |
| 3 | Selectors, seeds, sector, required products B | 111, 116, 135-138 | tests reach O(1+log 1/t) or at most 500r halos; all tests, also negative ones, are in the support |
| 4 | Optional factors: ratio and determinant chains, defaults, K, raw and principal E, C terms, base tails, short analytic rows | 126-127, 138-145 | each label carries its ordered positions, paths and tests; remote and hull rules are decided inside the support |
| 5 | Component integral over Z, frozen links, tags | 145-148 | "This coefficient is determined by the recorded local data"; any completion outside the support gives the same entries [p.146-147]; tag law is a product |
| 6 | Connected logarithm (12.14) | 159 | the Ursell function depends only on overlaps, remark (iii); all clusters with small union have small members, sum absolutely convergent |
| 7 | Exclusions around flagged components; indicator moves | 159-160 | labelwise, union supports |
| 8 | Low-order jets: common chart, T_{1,g}, T_{2,g}, covariances, degree cuts | 166-169 | E = 0 and no K, seed, tail or chain here: local cumulants (14.3) of short labels in hulls of radius C_L r; functions of z only |
| 9 | Laurent tensor T, lift T_0, Bianchi step | 180-185 | see below |
| 10 | Constants F_i(1) | 186 | labelwise |
| 11 | Affine Hessian B_i, clover subtraction (15.8) | 186-187 | the affine test is on the lift; labelwise |
| 12 | eps_kin, atoms of A'_base, reset | 187-189 | see below |

Row 9. T in (15.3) sums ALL placements with last argument at x, so it is a sum over translations. But all its terms are short ("Every relative position lies within
C_L r of the last-argument root" [p.180]), the relative displacements are read on the cover, and each term is a function of z that is the same at R and R'
(row 8). By the period threshold these hulls are R-small. So T is the same finite sum at both periods. T_0 and the T_j are the images of T under one fixed linear
lift on Laurent polynomials on the cover [p.184, 8.5], so they agree. (Lemma 14.1 is needed only to BOUND T_0. As T_0 does not depend on the period, the bound may even
be read at R -> infinity, without the loop mesh error.)
Row 12. eps_kin = sum of B_i over labels at one root [p.187] is a sum over all labels, including long ones. It is one number per step; it enters afterwards only as:
eps (response clover - atom), atom by atom [p.187-188]; (beta' - beta) on the C_{3,4} paths, linear [p.188]; and the factor alpha + eps in the attachments of the clipped base
and of the clover alignments [p.187-188], which are merged into forced labels. This is (3.1). QED

**The only non-local inputs of a small output label are therefore zero, except eps.**

## 4. Two estimates

**Lemma 4.1 (flat determinant).** Let nu_m = c_{L_m} be a small enough stage constant. For all admitted R, uniformly in N,
 | (1/n_c) log det A_flat^{(R)} - l_infinity | <= C_L exp(-c_L R/a_{m-1}),  l_infinity independent of R.
Proof. The determinant does not depend on the tree tags [p.136], so take the same tree in every block. Then A_flat is invariant under coarse translations. It is
finite-range, c_L <= A_flat <= C_L, with exponential row sums <= C_L (Lemma 10.5 [p.122-123], for the cut flat matrix [p.175]). Its symbol A^(p), of size
d_L = (3L^4+1) dim G on non-tree links, is a trigonometric polynomial that is the same for all R (range below half the period), and
(1/n_c) log det = average over the mesh (2 pi/R_c)Z^4 of f(p) = log det A^(p). For |Im p| <= nu the operator A^(p) differs from A^(Re p) by <= C_L nu <= c_L/2, so its
numerical range stays in Re >= c_L/2 and f is analytic, periodic, |f| <= d_L (log(2C_L/c_L) + pi). Its Fourier coefficients are <= sup|f| e^{-nu |k|}. The mesh average
minus the coefficient at 0 is the sum of the coefficients at R_c k, k != 0, which is <= C sup|f| e^{-nu R_c} for nu R_c >= 1. QED

**Lemma 4.2 (long labels at a root).** Let a = a_out > a_in be the reserved output exponent [p.148, 186]. On the unit ball of inputs and |z - B| < r_m:
 sum over i, o_i = x, i not R-small, of |B_i| <= C_J aa_m e^{-aD},   the same sum of |F_i(1)| <= M_m e^{-aD},   D = R/(60 r_{m-1} a_{m-1}),
at every period R' >= R. Here aa_m is the text's kinetic bound and M_m <= 1.
Proof. Such a label has diam >= R_c/20, so e^{a d_r} >= e^{aD} by 2.2. The weighted rooted sums are bounded uniformly in the period:
sum e^{a d_r}|B_i| <= C_J (t')^{-2} eps_step [p.187], which is the bound behind aa_m [p.215]. For the F_i: the logarithm of the gas has hit norm g^{1-o(1)} at every reserved
exponent [p.158-159, (12.13)-(12.14)], the inherited part is (13.1), the r = -1 constants are <= C_L(1+r+Y)^C g^2 [p.169]. The complex ball: [p.212-216]. QED
No volume appears: these are sums at one root. The domination argument that "relies on fixed period" [p.216] is not used here.

## 5. Clauses (a), (b)

Let x, x' (periods R, R') have norm <= 1/4, z, z' in the band, x'' the transplant of x' (2.5); then ||x^s - x''|| = Delta_m(x,x').

(b) By 3.1 the B_i of R-small labels at (R; z, x) and (R; z, x^s) agree, and those at (R; z', x'') and (R'; z', x') agree. By 4.2 each of the two exchanges costs at
most 2 C_J aa_m e^{-aD}. Between (z, x^s) and (z', x'') at the ONE period R use the text's Lipschitz bound [p.201]. Hence
 |e^R(z,x) - e^{R'}(z',x')| <= (4 aa_m/3) Delta_m + (aa_m/r_m)|z - z'| + 4 C_J aa_m e^{-aD}.                             (5.1)

(a) By 3.1 the two exchanges change R-small outputs only through eps, by at most 2 C_J aa_m e^{-aD} each. Let Lip be the Lipschitz constant of the normalised R-small output in
eps for |eps| <= 1/2. Regular part: linear in eps, with norm <= C_L (t')^2 per unit of eps [p.188-189], so C_L (t')^2/delta'. Forced part: for
a free complex eps with |eps| <= 1 the attachments have hit <= C_L(1+r)^C (t' + (t')^2) = o(1), because the text's bounds use only |alpha + eps| <= C_L + 1 [p.188, 215]; so the
merged forced families stay below the cap w'/4 and Cauchy gives 1/2. With t' = bg_{m-1} times ϖ up to constants, Lip <= C_L bh_m^{1/10} ϖ^2 + 1/2. At one period use the constants (1/3, 1/(4r_m)) [p.201].
 Delta_{m-1}(F^R(z,x), F^{R'}(z',x')) <= Delta_m/3 + |z - z'|/(4 r_m) + 4 C_J Lip aa_m e^{-aD}.                             (5.2)
Since aa_m = bh_m^{-1/10+nu} [p.215], Lip aa_m <= C_L bh_m^{nu} ϖ^2. QED (a), (b)

## 6. Clause (c)

Use (1.1). -4 log Z_{z kappa} + (3L^4+1) log s_g is one function of z for all periods, with derivative <= C_L/|z| on the band. Lemma 4.1 (A_flat contains neither z nor x) gives
2 C_L e^{-c_L R_c}. For S: R-small terms agree after transplant (3.1), the others cost 4 M_m e^{-aD} (4.2). At the one period R, S is holomorphic and bounded by M_m on the unit
ball times the disk of radius r_m, so Cauchy gives (4 M_m/3)||x^s - x''|| + (M_m/r_m)|z - z'|. Therefore
 |w^R(z,x) - w^{R'}(z',x')| <= W_m (Delta_m + |z - z'|) + 2 C_L e^{-c_L R_c} + 4 M_m e^{-aD},   W_m = C_L + 2.               (6.1)
Convergence of w^{N,R} as N -> infinity on fixed inputs at fixed R: the prescribed kernels converge [Prop. 18.2, p.204-206], so the finite matrix A_flat^N converges with a common
gap; each F_i(1) converges and the sum has a common summable majorant [p.208-210, 216 "extraction of the finite jets, paths, and scalar and kinetic terms"]. This step is at a
fixed period, as the text's argument requires. QED (c)

## 7. Clause (d)

At level N, Lemma 16.1 [p.190-193] writes e^{-beta A_W} with v_N = 0. The row identity is taken "on each label lift before evaluating a winding path on the torus" [p.191]. Labels
are: long row terms and long C-terms, labelwise [p.192]; the short difference, treated by section 15 on hulls C_J r (row 9: same T, same T_0; no constants, no Hessian, no kinetic shift
[p.193]); flag groups and attachments, labelwise [p.193]. So at one bare coupling the R-small start labels coincide: Delta_N = 0. QED (d)

## 8. Clause (e)

theta_m := the sum of the exponential terms in (5.1), (5.2), (6.1). Write X_m = 1/a_{m-1} = e^{s_{m-1}} >= 3^{m-1}, bh_m = beta-bar + b s_m <= 2 bh_{m-1} [p.195: b log L_m <= sqrt(bh_{m-1})].
All stage constants (C_L, 1/c_L, W_m, r, ϖ^2) can be required to be <= K bh_m by delaying the plateaus and taking beta-bar large; the text allows this explicitly [p.196, 215]. So
 theta_m <= K' bh_m exp( -R X_m/(K' bh_m) ),  K' independent of m, N, R.
With aa_j <= 1: U_m = T_m + (4/3) sum_{j>m} aa_j T_j <= 3 sum_{i>m} i theta_i. Exchanging sums, and X_m <= X_i, bh_m <= bh_i for m <= i,
 Lambda(R) <= sum_i X_i^4 theta_i ( 9 K i^2 bh_i + K bh_i + 1 ).                                                            (8.1)
bh_i is affine in log X_i up to a factor 2 and X_i >= 3^{i-1}, so the terms are at most X_i^4 polylog(X_i) exp(-R X_i/polylog(X_i)): the sum converges, decreases in R, and tends to 0
as R -> infinity; so does U_0(R) <= 3 sum_i i theta_i. Even R^4 Lambda(R) -> 0. QED (e)

## 9. What follows for B_PROOF.md

- 5.2 (P1, P2): Delta_m enters only through (a), (b), (d), and the full one-period convergence theorem is used separately; Definition 2.3 changes nothing. In 5.3, Delta_m <= (3/8)(20/17)U_m + T_m
  and d_m <= (20/17)U_m, so Delta_m + d_m <= 2.62 U_m <= 3 U_m as used there. R_adm is replaced by the threshold of section 1.
- So Lemmas P1, P2, Theorem B2 and the corollary with (5.1) of B_PROOF.md need no missing lemma any more; they rest on the text and on this file. Missing Lemma 2 is untouched.
- Extra: |sigma| <= Lambda(R_0) and R_0^4 Lambda(R_0) -> 0. For large R_0 the scalar term 16 R_0^4 sigma is negligible, and the one inequality concerns only the unit-scale integrals:
  16 log Z^_{R_0} - log Z^_{2R_0} < 2^-13 - 16 R_0^4 Lambda(R_0). Nothing here bears on whether it is true.

## 10. What is not closed, stated exactly

1. **The text itself.** Theorems 7.1, 8.1, 9.1, 17.4, 19.1 and the estimates of its sections 10-15 are used as given. We have not verified them.
2. **Read-off 1 (used in 4.2, 6).** For |z - B| < r_m (the disk of p.212), ||(E/delta, K/w)|| < 1: every F_i(1) is holomorphic in (z,E,K) and sup_x sum_{o_i = x} e^{a_out d_r(X_i)} |F_i(1)| <= 1,
   uniformly in N, R, where F_i are the regular potentials BEFORE constants are removed. The text displays this for the final families and for eps_kin [p.215]; for the F_i it is what its proof
   establishes [p.158-169, 186, 212-217], but there is no displayed statement.
3. **Read-off 2 (used in 5(a)).** The reset estimates of p.187-189 hold with eps_kin replaced by a free complex number |eps| <= 1. The text's bounds there use only |eps|(t')^2 and |alpha+eps| <= C_L+1.
4. **Read-off 3 (used in 3.1(ii)).** The support of a component contains the full projected support pi X_alpha of each incoming K and E it uses, and no later operation drops a constituent's support, except
   the translation sums T and eps_kin treated in rows 9 and 12. Sources: p.136, 141 (11.7), 145-147, 160, 187 ("Use the union of its old support and the clover support").
5. **Stipulation S** must be adopted for all periods at once when the construction is quoted. It is compatible with the text, which makes these choices once for all cutoffs.
I know of no other gap. No clause of ML1 was found false. The first point where a sum over all translations could have broken the argument is row 9; it does not, because T is built from short labels only.

## 11. Checks run

check_two_periods.py (one program, 17 s; a sanity check, not a proof): Lemma 2.1 with r = 0 in 2D by exact Steiner search, 120 cases, 0 failures; Lemma 2.6 on 200,000 random cases, 0 failures; Lemma 4.1 in the
free abelian step with d1*d1 + Q*Q on the tree slice, L = 3: Bloch average = direct torus determinant to 4e-15 (2D); distance of the per-cell log det from its large-box value 3e-3, 2e-6, 3e-9, 9e-15 at
R_c = 2, 4, 6, 10 (2D) and 2e-1, 2e-2, 2e-3, 4e-4 at R_c = 2, 3, 4, 5 (4D, against R_c = 7; 244 = 3L^4+1 active links). With the block term almost removed (kappa = 1e-6) the decay is lost (0.6, 0.25, 0.08 at R_c = 4, 6, 10).
It does not test the gas part, which was checked by reading only.

## 12. Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)

Referee 1: no false step; (a)-(e) hold relative to the text. These corrections replace the text above where they differ (proofs in the report).
1. **Added clause (c'), one period, FULL norm:** |w^{N,R}(z,x) - w^{N,R}(z',x')| <= (4M_m/3)||x-x'|| + (M_m/r_m + C_L/min|z|)|z-z'| <= W_m(||x-x'|| + |z-z'|).
   Proof: log det A_flat contains neither z nor x; S is holomorphic, |S| <= M_m on ||x|| < 1, |z-B| < r_m; Cauchy; differentiate the explicit z-term.
   Theorem B2 uses (c') for convergence of each scalar term and equicontinuity in b. The sentence "Definition 2.3 changes nothing" in section 9 is withdrawn.
2. **Hypothesis S' (schedule), next to S:** C_L, 1/c_L, W_m, r and the squared threshold factor are <= K bh_m, and the period threshold is the enlarged one of section 1.
   The text permits such schedules (p.196, 215) but does not assert this one. B1, B2 and the corollary are for one trajectory satisfying S and S'.
3. **Row 12:** eps_kin sums labels NONWRAPPING at the given period (p.187), so the index set depends on the period. R-small labels are in both sets; the
   others are bounded at each period by 4.2. (5.1) and (5.2) are unchanged.
4. **Section 9, scalar term:** 16 R_0^4 sigma -> 0 is true, but only for R_0 >> K' beta-bar log(beta-bar) with K' not explicit. The shortened inequality is not usable at a concrete R_0.
5. Small: a fifth translation sum (p.188) is taken on the cover and is harmless; coefficients also read a one-plaquette collar; use |eps_kin| <= bh^{-1/10+nu} (p.215) in 5(a).
