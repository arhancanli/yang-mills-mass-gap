# UNEQUAL: the comparison lemma for boxes with unequal sides, and (T_q) as one inequality

22 Dec 2026 13:35 (+04). Status: PAPER PROOF, NOT REFEREED. Relative to OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026 (cym.txt, cited [p.N]): its constructions and
one-step estimates are taken as given. Uses ../ML1_PROOF.md (with its section 12), ../../continuum-transfer/B_PROOF.md (F1-F8, P1, P2), ../../cover-groups/COVER.md (Theorems 3, 4).
No claim of novelty (prior art not searched). Nothing here bears on whether the final inequality is true.

## 0. Result

Notation. A box **R** = (R_1,..,R_4) has physical sides R_i, multiples of 4; l = l(**R**) = min R_i; cube(l) = (l,l,l,l). H = signed coordinate permutations [p.15]. bh_m, bg_m, aa_m, r_m, M_m, W_m, theta_m,
U_m, Lambda(R), eps(R) as in ML1_PROOF and B_PROOF 5. Lambda_1(l) := sum_m a_{m-1}^{-4} theta_m(l); since W_m >= 1, Lambda_1 <= Lambda/2.

| Item | Status |
|---|---|
| Which parts of the step see only the cover and the shortest side | section 2, item by item; one part of the text uses the cube itself: the kinetic extraction on p.187 |
| Symmetry: one coupling survives EXACTLY on every box; breaking terms are exponentially small in l/a_m | proved (Prop. 3.1, 3.3) |
| Theorem U: box **R** against cube(l) at one bare coupling: same couplings and same small labels at every level, scalars differ by <= Lambda_1(l) | proved, relative to the text and to Read-off 4 (section 7) |
| Theorem V: every ratio in (T_q) converges, uniformly for b near beta-bar | proved, same basis |
| Theorem W: one inequality for one q and one R_0 gives Theorem 4(b) of COVER.md for all periods 2^k R_0, one threshold for all k | proved, same basis |
| The inequality itself | OPEN |

**The inequality.** With rho_oo(j;w;b) = lim_N Z(jL,wL)/Z(L,wL)^j at L = R_0/a_N and bare coupling beta_N(R_0;b), tau_q = (2q)^{-(q+1)} A(q)^{-6},
  **sup_{|b - beta-bar| <= eps(R_0)}  max_{w in {1..B(q)}^3}  (1/(q+1)!) sum_{pi in S_{q+1}} sgn(pi) prod_{cycles c of pi} rho_oo(|c|;w;b)  <  tau_q.**      (*_q)
For q = 2 the sum is (1 - 3 rho_oo(2;w) + 2 rho_oo(3;w))/6.

**Why it is true.** One step integrates only massive fluctuations, so it feels a box only through chains of length l/a_{m-1}, l the SHORTEST side. The one place where a cube seems needed is the coupling: the
sum of the affine Hessians at a root must be a multiple of the metric, and on a box with unequal sides no symmetry exchanges the axes. But the text subtracts Hessians only for labels that fit
within "one tenth of the shortest period" [p.16, 44]. Such a label does not know the box: it is the same function as on the cube of side l, where the axes can be exchanged. So the coupling is not just nearly
isotropic, it is the SAME NUMBER on all boxes with the same shortest side. What does break the symmetry sits in long labels, which pay e^{-a l/(15 r a_m)}. Extremal case: long thin boxes, where only l matters; as l -> r_m a_m nothing survives.
Units: all lengths in native sites, l/a_m; the scalar is per output cell, weighted by a_{m-1}^{-4}.

## 1. Geometry on unequal sides

d_T is the maximum-norm torus distance; coordinate i has its own circle of R_i/a_m sites.

**Lemma 1.1 (covers).** If each coordinate projection of X lies in an arc with at most R_i/(2a_m) + 1 sites, and 2r+1 <= l/a_m, then d_r(X) on the box equals d_r of the lift on Z^4.
Proof. The folding map of ML1 2.1 acts on one coordinate at a time, so it can use a different circle in each. The product is 1-Lipschitz in maximum norm, fixes X, maps neighbours to equal or neighbouring sites. QED

**Definition 1.2.** kappa'_m = 1/5 + (a_0 + ... + a_{m-1})/l. For l >= 30: 1/5 < kappa'_m < 1/4. A label at level m belongs to the class D_m(l) if diam(X) < kappa'_m l/a_m, the diameter taken over its complete support.
Compared with ML1 2.3 only the constant is new (1/5 in place of 1/20). The reason is (i):
 (i) every label that is nonwrapping in the text's sense is in D_m(l): it lies within l/(10 a_m) of its anchor, so diam < l/(5 a_m);
 (ii) a D-label has pairwise distances below a quarter of every side, so it has a unique lift, with the same diameter, on every box with shortest side >= l;
 (iii) if an output support contains pi X and lies in D_{m-1}(l), then X is in D_m(l): diam X <= L diam(pi X) + L - 1 < L(kappa'_{m-1} l/a_{m-1} + 1) = kappa'_m l/a_m;
 (iv) a label not in D_m(l) has d_r(X) >= l/(15 r a_m)  (a connected union of d balls has diameter <= d(2r+1) <= 3rd).
x^D is x with all labels outside D set to zero.

**Lemma 1.3 (transplant).** Putting the D-classes of an input on box **R** onto cube(l), or back, preserves values, E_i(1) = 0, the affine condition, and all norms of the D-part.
Proof. As ML1 2.5, with 1.1 for the cover numbers; the affine test and the nonwrapping test depend on the lift and on l only [p.44]. QED

Period threshold R_adm*: the one of ML1 (sections 1, 12), read for the shortest side. Schedule: S' of ML1. Stipulation S as in ML1, and in addition
**S_H.** Each average over H in the text is an average of RULES on the cover: a rule R (path orders, ties, extensions, hull and row choices) is replaced by the finitely many rules sigma R sigma^{-1}, sigma in H; each of
them is translation covariant and local, so it can be evaluated on any box, and each gives an exact identity there. This is what the text does: "average complete additive identities" [p.190], "average the complete protected
exponent identity over its finitely many transformed copies" [p.143; also p.41, 142, 182, 186]. No action of H on the torus is needed. Bounds for sigma R sigma^{-1} on **R** are those for R on the box with permuted sides.

## 2. What enters where

| Part of the construction | Pages | Where the period or the cube enters | On unequal sides |
|---|---|---|---|
| Lattice, bare weight | 14, (3.1) | (a_N Z/RZ)^4 | product of four circles; schedule L_m is "independent of the physical period" [p.14] |
| Block kernel, trees, tags, predictor | 36-38, 134 | "RL fine sites and R coarse sites in each direction" [p.36]; tags per site and bond | local; each side must be divisible by L_m, true. sends box to box |
| Linear kernels, metric, square root | 39-41, 48, 69, 198-200 | "on all coordinates and on arbitrary tori" [p.69]; symbols bounded on all real momenta [p.199] | cover plus periodisation |
| Arrays r_3', r_4' | 75-76, 88-90 | "defined on the lattice cover and then periodized" [p.75]. Theorem 9.1 matches on admitted cubic periods | cover objects. The symbol identities hold on the meshes of all large cubes, which are dense, hence everywhere |
| r_2', alpha | 43, 76, 93, 97, 104-106 | period LIMIT of cubes; per-cell sums "R^4" [p.97] are used only to define and bound the limit | cover objects, same on every box. Signed symmetry is used for the limit kernel [p.99], not on a box |
| Tree-slice gap (8.37) | 73-74 | patches of side C_J L; "includes harmonic modes", "independent of the period" | only patches must lift: shortest side |
| Gram matrix, windows, chains | 110-128 | cuts at r/10^5, windows r/20 (ML1 table, row 2) | shortest side > full dependence length |
| Regrouping, seeds, hulls | 133-147 | "We choose the period large enough that the cover hulls ... lift injectively" [p.133]; p.141 the same | shortest side |
| Gas sums, trees, logarithm | 148-160 | "a torus count is bounded by the corresponding full-ball count" [p.157] | same bound, rooted sums, no volume |
| Inherited contraction (13.1) | 162-166 | affine condition used only for d_{M_f}(X) < L^{1/3} [p.162, 165]; longer supports use the weight, (13.5) | such X are nonwrapping by the threshold; no axis exchange is used, only colour invariance and the affine test |
| Laurent tensor T, lift T_0 | 180-185 | Lemma 14.1 is proved on a cube: n_c = R^4 [p.174], Fourier inversion with R^{4(n-1)} terms [p.180] | T and T_0 are Laurent polynomials on the cover made of short terms, the same at every period (ML1 row 9). So the bound on cube(l) IS the bound on **R**. Lemma 14.1 is not needed on **R** |
| H-symmetry of T, T_0 | 63, 181-184 | symmetric tensors "on the cover" [p.184] | same |
| **eps_kin** | **187** | **"It must be a scalar multiple ... reflections kill the off-diagonal components and axis permutations equate the diagonal ones": H acts on the family at ONE box** | **the only use of the cube; repaired by 3.1** |
| Response sum of base atoms | 188 | "Define this response on the cover even for a winding atom" | cover identity, same on every box |
| Constants F_i(1) | 186 | per cell | per cell, translation covariance on **R** suffices |
| Flat determinant | 122-123, 136, 175 | mesh of the torus | Lemma 2.1 |
| Normalisation | 37, 136 | |E'| = 4 n_c, 3L^4+1 non-tree links per cell | same per cell, n_c = prod R_i/a_{m-1} |
| Startup | 190-193 | labelwise on lifts [p.191]; short hulls [p.192] | same; v_N = 0 |
| Partition bounds | 197 | n_m = (R/a_m)^4 | n_m = prod R_i/a_m |
| Fixed-period limits | 201, 205-210, 212-217 | "a fixed finite torus" [p.207] | any fixed box; the kernel limits (Prop. 18.2) are on the cover |
| Shooting (Lemma 16.2) | 196 | needs one coupling per box | not used on **R**: its trajectory is given by Theorem U |

What fails if quoted literally: "The family is covariant under translations and H" [p.44, 45, 47, 189] is false on a box with unequal sides. It is replaced by
 (C1) covariance under translations of **R**; (C2) rho^{sigma R}(sigma U) = rho^{R}(U) for sigma in H, between boxes; (C3) the D-part is H-covariant on lifts. C1, C2 follow from S and S_H; C3 is 3.1.

**Lemma 2.1 (flat determinant).** |(1/n_c) log det A_flat^{(**R**)} - l_oo| <= C_L exp(-c_L l/a_{m-1}), with the same l_oo as in ML1 4.1.
Proof. As ML1 4.1. The symbol A^(p) is the same trigonometric polynomial (its range is below half of every side) and f = log det A^ is analytic for |Im p| <= nu. The mean of f over the product mesh prod (2 pi a_{m-1}/R_i)Z minus its
integral is the sum of the Fourier coefficients of f at (k_i R_i/a_{m-1})_i, k != 0, each <= sup|f| exp(-nu max_i |k_i| R_i/a_{m-1}); the sum is <= C sup|f| e^{-nu l/a_{m-1}}. No symmetry of f is used. QED

**Proposition 2.2 (one step on R).** For all sides >= R_adm*, the step, the startup and the disk bounds of [p.212-217] hold on **R** with the constants of the cube, with C1-C3 in place of H-covariance.
Proof, relative to the text: the table lists the entries of the period; each is the cover, the shortest side, or a rooted sum. The affine subtraction needs one number eps at each root; this is 3.1, applied level by level. [This is Read-off 4.]

## 3. Symmetry

**Proposition 3.1 (one coupling, exactly).** Let x on **R** (with C1) and y on cube(l) (in the text's class, so H-covariant) be inputs in the unit ball with the same D-part on lifts, and take the same z. Then
 (a) the D-parts of the outputs, regular and forced, are equal;  (b) eps_kin^{**R**}(z,x) = eps_kin^{l}(z,y);  (c) F_i(1) and B_i agree for all D-labels;  (d) on **R** the matrix sum_i B_i at a root is eps_kin times the metric.
Proof. ML1 3.1 holds with D for "R-small" and with **R**, cube(l) for the two periods. Its proof uses only: sets of small diameter lift uniquely (1.2 ii), constituents of a small union are small (1.2 iii), two small sets in a small
union meet on the box exactly when their lifts do, the table of cut or labelled objects, and T on the cover. All short hulls are in D by the threshold. So before the reset the coefficient of a D-label is a function Phi(z,x^D),
and B_i, F_i(1) are functions of (z,x^D), the same on both boxes. This is (c). The sum defining eps_kin runs over the labels nonwrapping at the shortest period [p.44, 187; ML1 section 12, item 3]. By 1.2(i) they are all in D, and the
two index sets correspond (same lift, same l). So the two sums are equal term by term. On cube(l) the text's argument [p.187] applies and the sum is scalar: (b), (d). The reset uses (z, x^D, eps_kin) and cover data only
(ML1 row 12): regular Phi + eps Psi, forced Phi(.,eps). With equal eps the outputs agree: (a). C3 follows because it holds on cube(l). QED

**Remark 3.2 (sharper than ML1).** ML1 allowed the error 4 C_J aa_m e^{-aD} in the coupling because its class was smaller than the summation set of eps_kin. Between boxes with the same shortest side there is no error at all.

**Proposition 3.3 (size of what breaks the symmetry).** On **R**, at level m, everything that is not H-covariant on lifts is of three kinds.
 (a) Labels outside D_m(l). At one root the sum of their unweighted norms is <= bg_m^{11/5} e^{-a_in l/(15 r_m a_m)} (regular), and at one site <= w_m e^{-a_in l/(15 r_m a_m)} (forced).
 (b) Base and C-term paths whose image is outside D: length >= l/(5 a_m), so by (9.2) coefficient sums <= C_J e^{-c_J l/a_m}, times beta in the exponent.
 (c) The scalar: by at most 2 C_L e^{-c_L l/a_m} + 2 M_m e^{-a_out l/(15 r_m a_m)} per cell (4.2 below).
None of them enters the coupling. Proof. (a): the norms [p.44-45] carry e^{a_in d_r}; use 1.2(iv). (b): a path label with image of diameter >= D has length >= D. (c): 2.1 and 4.2. QED
So long labels stay irrelevant: they keep their affine Hessian, as wrapping labels do in the text [p.187], and contract by their weight (13.5), not by the affine condition.

**3.4 What would fail.** Judge "nonwrapping" by each axis's own period. Then labels longer than l/(10 a_m) enter with an axis-dependent rule and sum_i B_i = diag(eps_ij) with different entries. By the weighted bound on p.187
|eps_ij - eps_kl| <= 2 C_J aa_m e^{-a_out l/(30 r a_m)}: small, but not zero, and the form (7.4) has room for one coupling only. The shortest-side rule, which is the text's, leaves these Hessians in the long labels.

## 4. The comparison lemma

**Theorem U.** Let l >= R_adm*, l(**R**) = l, and let cube(l) have at bare coupling beta a trajectory (z_m, y_m), 0 <= m <= N, inside the coupling bands. Then at the same beta, on the box **R**:
 (i) the recursion runs from N to 0 with ||x_m|| <= 1/4, and z_m^{**R**} = z_m exactly;
 (ii) x_m and y_m have the same D-part, H-covariant on lifts; the other labels obey 3.3(a);
 (iii) with v_{m-1} = L_m^4 v_m + w_m:  |w_m^{**R**} - w_m^{l}| <= 2 C_L e^{-c_L l/a_{m-1}} + 2 M_m e^{-a_out l/(15 r_{m-1} a_{m-1})} <= theta_m(l);
 (iv) |v_0^{**R**} - v_0^{l}| <= Lambda_1(l) <= Lambda(l)/2, uniformly in N and in the longer sides.
Proof. Start: the labels of Lemma 16.1 are built on lifts, so the D-parts at level N agree, and z_N = beta (ML1 section 7 with D for "small"). Step: 3.1 gives equal D-parts and equal eps_kin; alpha_m^N is a cover number; so z_{m-1} agrees. The bands
and thresholds are the same numbers, so the step is legitimate on **R** when it is on the cube, and 2.2 gives the norm bound. This is (i), (ii).
(iii) Per cell, on any box (ML1 (1.1)): w_m = -4 log Z_{z kappa} + (3L^4+1) log s_g - (1/(2n_c)) log det A_flat - S, S = sum over labels with anchor 0 of F_i(1). The first two terms are functions of z. The third differs by at most 2 C_L e^{-c_L l/a_{m-1}} (2.1, twice, factor 1/2).
In S the D-labels agree by 3.1(c); the others are bounded on each box by the rooted weighted sum:                                                                                  (4.2)
   sum_{o_i = 0, i not in D} |F_i(1)| <= M_m e^{-a_out l/(15 r_{m-1} a_{m-1})}.
(iv) v_N = 0 and v_0 = sum_{m=1}^N a_{m-1}^{-4} w_m. QED

**Corollary U'.** Let R_0 >= R_adm* with eps(R_0) < r_b/2 and eps(R_0) <= beta-bar/8, and let R_0 <= l = l(**R**). Start both boxes at beta_N(R_0;b), |b - beta-bar| <= eps(R_0). Then
 |z_m^{**R**} - z_m^{R_0}| <= (20/17) U_m(R_0)   and   |v_0^{**R**} - v_0^{R_0}| <= Lambda_1(l) + Lambda(R_0) <= (3/2) Lambda(R_0).
Proof. Theorem U for **R** against cube(l), then ML1 and Lemma P1 of B_PROOF for cube(l) against cube(R_0); Lambda decreases (ML1 section 8). QED

## 5. Convergence

Fix R_0 as in U', I = {|b - beta-bar| <= eps(R_0)}, and a finite set of boxes with sides in R_0 {1,2,...,B}. Every such side is a multiple of 4 and >= R_0, so the boxes are allowed (F1). Bare coupling beta_N(R_0;b). Then
  Z_beta(**R**/a_N) = exp( v_0^{N,**R**} prod R_i ) Zhat^{N,**R**},                                                             (5.1)
Zhat being the Haar integral over G^{links of prod Z/R_i Z} of the level-0 density with its scalar removed (the block kernels have unit mass).

**Theorem V.** As N -> infinity, along the full sequence and uniformly for b in I: Zhat^{N,**R**} -> Zhat^{**R**} > 0; v_0^{N,**R**} - v_0^{N,**R'**} converges for any two boxes of the set; hence
  rho_N(j;w;b) := Z(jL,wL)/Z(L,wL)^j -> rho_oo(j;w;b) = Zhat^{(j,w)R_0} (Zhat^{(1,w)R_0})^{-j} exp( j w_1w_2w_3 R_0^4 sigma_{j,w}(b) ),   |sigma_{j,w}| <= 2 Lambda(R_0),        (5.2)
and rho_oo is continuous in b on I.
Proof. *Couplings.* For l(**R**) = R_0 they are those of cube(R_0), which converge [Prop. 34.1, p.340]. For l(**R**) = jR_0 they are those of cube(jR_0) (Theorem U), started from the bare coupling of cube(R_0);
 these converge by B_PROOF 5.3 (the argument of P2(ii) with the two periods exchanged: P1 is symmetric in which period carries the target). All of them are Lipschitz in b with constant 1.2 * 1.2 < 1.5, uniformly in N (proof of P2(i)), so the convergence is uniform on I.
*Interactions.* On the fixed box **R** the step maps have the Lipschitz constants (1/3, 1/(4r_m)) (Cauchy on the disks, 2.2; [p.201]) and converge on fixed inputs (Lemma 18.4 [p.208-210], whose domination needs a fixed finite torus and has one here; the kernels converge on the cover, Prop. 18.2).
With the couplings already known to converge, put zero at level m+k: the error at level m is <= 3^{-k}/4, and the finite composition converges. So x_m^{N,**R**} converges in norm. In b: ||x_m(b) - x_m(b')|| <= C|b - b'| from the same constants and the startup bound [p.341].
No shooting on **R** is used, so the one place where p.196 needs a single coupling per box does not arise.
*Scalars.* The difference is sum_m a_{m-1}^{-4}(w_m^{**R**} - w_m^{**R'**}). The m-th term is bounded by a summable sequence independent of N and b (U(iii), and ML1 (c) with P1 when l differs), and converges for each m: by the one-box bound (c') of ML1 section 12, valid on **R** with the same
proof (log det A_flat contains neither z nor x; S is holomorphic and bounded by M_m), and by convergence on fixed inputs. Dominated convergence; (c') also gives equicontinuity in b. The bound: ( j,w ) and ( 1,w ) are compared through cube(R_0), 3/2 + 1/2 = 2.
*Integrals.* On finitely many links, with thresholds and predicates not depending on N, norm convergence of (z_0, x_0) and of the kernels gives uniform convergence of the density, and Zhat >= e^{-C_0 prod R_i} [p.197; the bound counts sites, not a cube]. The same estimate gives equicontinuity in b. QED

## 6. One inequality

T_w, r_q, R_q, B = B(q) = max(q+K(q)-1, 8q), A = A(q) as in COVER.md 5.1. Since q+1 <= B, every partition function in (5.1) of COVER.md is a box of section 5, and
 r_q(1;w) at bare coupling beta_N(R_0;b), L = R_0/a_N, equals (1/(q+1)!) sum_pi sgn(pi) prod_c rho_N(|c|;w;b); its limit is r_q^oo(w;b).

**Theorem W.** Fix q >= 1 and R_0 >= R_adm*, a multiple of 4, with eps(R_0) < r_b/2, eps(R_0) <= beta-bar/8. Let X = sup_{b in I} max_{w in {1..B}^3} r_q^oo(w;b). If
  **X < tau_q = (2q)^{-(q+1)} A(q)^{-6},**                                                                                    (*_q)
then there are ONE N_0 and ONE eta with A^6 eta < 1 such that (T_q) holds at L = R_0/a_N, at the coupling beta_N(2^k R_0; beta-bar), for every k >= 0 and every N >= N_0. So the hypothesis of Theorem 4(b) of COVER.md holds for all periods 2^k R_0, and every hierarchy
extracted along them is a convex combination of at most q^2 vacuum phases, each with a unique vacuum and a gap m >= log(tau_q/X)/(q R_0).
Proof. Choose eta with (2q)^{q+1} X < eta < A^{-6}. By Theorem V there is N_0 with r_q(1;w) < (2q)^{-(q+1)} eta for all N >= N_0, all w (finitely many), all b in I. This number is below 2^{-q}/(q+1)! because A >= 3*9^8, so (L3) of COVER.md 5.2 gives R_q(1;w) <= eta: (T_q) at every coupling beta_N(R_0;b), b in I.
*One threshold for all k.* Let R = 2^k R_0. P1 with the pair R_0 <= R, applied to the trajectory of R with target beta-bar, says beta_N(R;beta-bar) = beta_N(R_0;b_{k,N}) with |b_{k,N} - beta-bar| <= eps(R_0), for all k and N. eps depends on the SMALLER period only. So b_{k,N} is in I, and N_0, eta do not depend on k.
Theorem 4(b) gives the gap log(1/(A^6 eta))/(q R_0) for each such eta; let eta decrease to (2q)^{q+1} X. (X > 0 may be assumed: if X = 0 every eta > 0 is allowed.) QED

**6.1 Variants.** (a) Only large k matter for a hierarchy. phi_{2^k R_0}(beta-bar) -> b_oo (P2(iii)) and r_q^oo is continuous, so max_w r_q^oo(w;b_oo) < tau_q is enough, with N(R) depending on k and one eta. (b) As r_q^oo >= 0, the maximum may be replaced by the sum over w. Z does not change
when sides are permuted, so w_1 <= w_2 <= w_3 suffices. (c) By (5.2) the left side contains only level-0 integrals and the numbers sigma, at unit lattice spacing on boxes of B(q)^3 R_0^3 (q+1) R_0 sites at most.
(d) For q = 1 the original inequality (*) of REDUCTION.md, with cubes and 2^{-13}, is a much weaker requirement than (*_1) (tau_1 is about 10^{-56.5}). The new statement matters for q >= 2.
**6.2 Which G.** ML1 and this file use of G only what [p.14] asks (compact, simple nonabelian Lie algebra, a faithful unitary representation): colour invariance of the Lie algebra, local charts, Haar measure. A word search of p.1-420 found no use of simple connectedness. So (*_q) also applies to direct Wilson
theories of SO(3), PSU(N), SU(2) x Z_2: item 2 of COVER.md 5.7 is settled on the basis stated here. (B_PROOF section 10 restricts G because the q = 1 test can fail there, not because the comparison does.)

## 7. Remaining gaps, exactly

1. **(*_q) is open for every q and R_0.** It contains the mass gap.
2. **The text.** Theorems 7.1, 8.1, 9.1, 17.4, 19.1, Prop. 18.2, 34.1 and the estimates of its sections 10-15 are taken as given.
3. **Read-off 4 (new; Prop. 2.2).** For every box with sides multiples of 4 and >= R_adm*, uniformly in the box: (a) the exact step (density (7.4) to density (7.4)) under S, S_H; (b) the bounds of p.189 and (16.7), and of Lemma 16.1; (c) on the disks |z-B| < r_m, ||(E/delta,K/w)|| < 1, the bounds 1/4 and aa_m of p.215 and
   holomorphy. The text states these for cubes ("uniformly in the admitted tori" [p.46]). I checked where the period enters, by reading the pages in section 9 and a word search of the others; I did not re-derive the estimates of p.144-161 and 167-178 on unequal tori. A referee should attack this item first.
4. **Read-offs 1-3 of ML1 section 10**, now for boxes **R** and the class D: the rooted bound sum e^{a_out d_r}|F_i(1)| <= M_m before constants are removed; the reset with a free eps (needed only in U', through ML1); supports only grow.
5. **S, S_H and S'** are choices the text permits [p.143, 190, 196, 212, 215]; it does not assert them. All statements are for one trajectory satisfying them.
6. **R_0 is not explicit.** R_adm*, r_b, eps(.), Lambda(.) are constants of the text's kind ("sufficiently large"), without numbers.
7. **The supremum over I** can be avoided only by 6.1(a) or by changing the construction: if at ALL periods the affine Hessian were subtracted only for labels within R_0/10 of the root (instead of one tenth of the shortest period), the proof of 3.1 would give the same z_m on all boxes with sides >= R_0, and beta_N would not depend on k.
   The affine condition is needed only for d_{M_f} < L^{1/3} [p.162], so the vacuum step should allow this; the field parts of the text (Parts II, III) have not been read for it. NOT PROVED, not used.
8. **tau_q is tiny** (10^{-56.5}, 10^{-115.7}, 10^{-342.5} for q = 1, 2, 3; about 10^{-942351} for q = 8), from the factor 9^B in COVER.md 5.3. The inequality is a statement for a proof, not for a computer.
9. Theorem 4(b) of COVER.md and F1-F8 are used as stated there (one internal referee each).
First obstruction met: the single coupling on p.187. It is removed by 3.1. No other was found; item 3 is where one could hide.

## 8. Checks run

check_unequal.py, check.log (one program, floating point, 40 s; illustrations, not a proof).
(1) Lemma 1.1 in 2D on tori 8x12, 8x20, 12x8, exact Steiner search: 120 cases, 0 failures; planted (arcs too long): 28 of 40 differ. (2) 1.2: 200,000 consistent histories, largest kappa' 0.2500, 0 failures of (iii). (The first run drew the history and the lattice side independently, which is impossible data, and reported 3098 violations of kappa' <= 1/4; the sampler was corrected.)
(3) 2.1 in the free abelian step, L = 3. 2D, distance from the infinite box: 1.3e-5, 1.5e-5, 1.5e-5 for (3,3), (3,5), (3,16); 4.6e-8, 2.6e-8 for (5,5), (5,16); 5e-12, 3e-12 for (8,8), (8,16): the shortest side decides. Exchange of axes: equal to rounding. 4D against (6,6,6,6), 244 links per cell: 1.7e-2, 1.1e-2, 3.3e-3 for
(3,3,3,3), (3,3,3,6), (3,6,6,6); 2.1e-3, 1.5e-3, 4.7e-4 for the same with 4. Planted (noise term 1e-6): decay lost (0.37 at (5,5), 0.13 at (8,8)). Two log det routes agree to 1.5e-15 relative to the conditioning; numpy printed floating-point warnings in one routine, the values are finite and agree.
(4) 3.1 and 3.4 on closed-walk labels in 3D: shortest-side rule, affine Hessians in the three planes equal to 12 digits; planted per-axis rule on (k,k,2k): relative anisotropy 8.5e-2, 8.1e-3, 6.8e-4, 5.2e-5, 3.8e-6, 2.7e-7 for k = 1..6. In this toy the equality is a direct consequence of the symmetric cut; it illustrates the mechanism only.
(5) Formula for r_q, (L3), and tau_q below the condition of (L3): 0 failures in 400 random spectra. Not tested: the gas part, Read-off 4.

## 9. Pages read for this file

In full: 14, 43-47, 72-76, 133-136, 141-143, 162-166, 179-201, 203-217, 268, 340-342. In part: 16, 36, 38, 39, 69, 93, 97, 110, 157, 174. Word search (period, torus, side, wrapping, R^4): 14-23, 36-43, 60-193; (symmetry, average, H): 33-217. The pages quoted through ML1 (110-128, 145-160, 166-169) were read by its author and referee, not again here.
Weakest points for a referee: Read-off 4, above all p.144-161 on unequal tori; 3.1, that the index set of eps_kin lies in D also after the support is enlarged by the clover (B_i belongs to the label before enlargement, which is nonwrapping, so yes); S_H for rules whose tie-breaking is not translation covariant (excluded by S).

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)
Referee 1: no false step; two gaps, both repaired with proof in the report, which replaces the text above where they differ.
R1. Theorem V: the step maps of a rectangular box act on the ball of families whose small-diameter part is H-covariant on lifts (not on all translation-covariant families). Prop. 3.1 holds there.
R2. Continuity in b uses the disk form of the startup [p.341] on the rectangular box. R3-R5: Lemma 8.2 [p.50-51] is used for unequal periods (its proof works); only axis permutations fail, not reflections; wording.
Read-off 4 certified by the referee for p.110-128 and 133-193. The gas part was checked by reading, not by computation.
