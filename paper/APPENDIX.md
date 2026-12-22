# Appendix to "A box criterion for a mass gap in a construction of four-dimensional Yang-Mills theory"

Belongs to PAPER.md, version 6, 23 December 2026. **The mass gap is not proved. No outside mathematician has checked this work. It was written with AI systems.** Sections, steps, theorems and items without a letter are those of PAPER.md, and so are "the text", [p.N], "refereed", the notation and the file names; short names such as ML1 or TWO_CUTOFFS are the files of its section 10. A to D are taken over from version 3, with the cross-references adapted; two internal AI referees read the proofs in A and B. E holds details that version 4 had in its main text. F and G are new in version 6 and were not read by a referee as texts; each result in them has the status given there. For version 5 of this appendix: the differences are the first lines, F and G.

## A. The schedule

### A.1 The conditions

"Delay" means a lower bound on bh_{m-1}, met by a large bbar on the first plateau and by a longer previous plateau later. j is the smoothing index and J_m its value at level m. Letters that had two meanings in the sources are separated here:
- **r_m** = (log bh_m)^2 is the localisation length [p.195]; **zeta_m** = c_* bh_m^(1-e), with a small fixed e > 0, is the radius of the disk around the running coupling [p.217, 341]. The sources write r_m for both.
- B(q) is the shape bound in (b); the odd tile side of Theorem A, also called B there, is **T_0**. d is the weight of a field; the rate in Theorem A is **alpha**.

Harmless double uses remain: T_0 here is not the starting size T_0 of section 7; K is a depth, a constant, or the number K(q); S is a condition or the tail S(n;w); r_b is the radius of Prop. 34.1, and r_2, r_3, r_4 are the arrays. In Appendix B, M is a ratio of spacings and not the box side, P_3 and P_4 are jets and not box numbers, and the index q of r_q is not a number of levels.

| Condition | Content | Needed for | Kind |
|---|---|---|---|
| S | ties, paths, hulls, lifts are chosen once, on the cover, by translation covariant rules, for all periods and cutoffs | two-period comparison (ML1); used by every continuum statement | choice of rules |
| S_H | averages over signed coordinate permutations are averages of such rules | boxes with unequal sides, only for the limits in Remark 3.2 | choice of rules |
| Mirror | each regular family is averaged over point inversion at its anchor | contraction L^-2 instead of L^-1 (Theorem A) | choice of rules |
| Profiles | cut-off profiles are fixed functions of the physical displacement [p.211] | coupling derivative of the source step | choice of rules |
| S' | post-L constants C_L, 1/c_L, W_m, the length r_m and the squared threshold factor varpi_m^2 are <= K bh_m; source powers p_m <= K_d bh_m for weight d | summability in ML1 and in the normalisation comparison | delay |
| S'' | for fields of weight d, at every level above a reference level m_d: the step hypotheses hold with doubled weights, support exponents and powers raised by fixed amounts, and a wider coupling band | coupling derivative of the source step | orders, then delay |
| S34 | the delays and larger bbar of Prop. 34.1, including sum_i aa_i/zeta_i < 10^-3 | uniqueness of beta_N(R;b), radius r_b | delay, bbar |
| (s1) | S and S' | Theorem A | as above |
| (s2) | L(j) >= max(C*_j, C_step(j), D_j)^(2/eta_j), with eta_j -> 0. These constants precede L: contraction after reset, array recursion, differentiated array recursion | exponent up to 2 in Theorem A; Appendix B | lower bound on L(j) |
| (s3) | each post-L error of a step <= L_m^-2; L_m^4 <= bh_m^(1/8); kinetic bound aa_m <= 1/20; stage constants, with the loop bound Y_m of Appendix B among them, <= bh_m^nu, nu <= 1/100 | Theorem A; Appendix B | delay |
| (s4) | J_0 >= 5, Taylor order >= 3, derivative order k >= 7, support exponent a_in >= 4 | mirror sharpening; forest sum in Theorem A | orders |
| (s5) | varpi_0^2 >= C (log bbar)^45 | large fields in Theorem A | bbar |
| Per | 4 divides R, R >= 30, 20(2 C_L r_{m-1} + 1) a_{m-1} <= R for all m (shortest side, if sides differ) | all comparisons of periods | period threshold R_* |
| Win | eps(R_0) < r_b/2 and eps(R_0) <= bbar/8; tests are made for all b with abs(b - bbar) <= eps(R_0) | one threshold for all later periods | R_0 |
| Shapes | sides R_0 and 2R_0 in (a); jR_0 with j <= B(q) in (b); M a multiple of 4T_0, T_0 odd, T_0 >= C (log bbar)^9, in (c) | the tests; reflection tiling | R_0, or M |

In S34, aa_i = bh_i^(-1/10+nu) is the kinetic bound and bh_i grows linearly in log(1/a_i), so the sum converges because e + nu < 1/10, and it is small for large bbar. With the localisation length r_i in place of zeta_i it would diverge.

eps(R) is defined in section 2. The constant K' there does not depend on m, N or R (ML1, section 8). eps(R) bounds how far the unit-scale coupling moves when the period changes from R to any larger one at the same bare coupling (B_PROOF 5.2).

### A.2 No clash

**Proposition 2.1.** There are one schedule, one value bbar and one trajectory (bare couplings beta_N(R;bbar) for all N and admitted R) for which all conditions of A.1 hold together, those on fields of weight d at all levels above a reference level m_d.

*Proof.* Choose in this order; each line uses only earlier lines.

| Step | Chosen | Conditions acting here |
|---|---|---|
| 0 | G~, rho, block noise, kernel conventions | S, S_H, Mirror, Profiles |
| 1 | for each j: a finite list of requirements (all fields of weight <= j-3), orders, support exponents with the reserves of S'', path widths | (s4), S'' (orders) |
| 2 | constants that precede L, for both neighbouring transitions | none (they are outputs) |
| 3 | odd L(j) | (s2), the lower bounds on L that S'' needs with its raised exponents, and the text's bounds [p.195]; **all are lower bounds** |
| 4 | constants and powers after L; loop exponent for the raised powers | S'' (powers) |
| 5 | entrance thresholds for bh_{m-1} at index j | S', S'', S34, (s3), the text's delays |
| 6 | bbar | step 5 for the first plateau, S34, (s5) |
| 7 | plateau lengths, hence all L_m, J_m, a_m, bh_m; then r_b and eps(.) are determined | step 5 for later plateaus |
| 8 | threshold R_* | Per |
| 9 | the family of fields, of weight d; then its reference level m_d by (i), (ii) below; then the constants K_d | S'' for this d; small source hulls |
| 10 | R_0; or q and R_0; or the exponent, T_0, K and M of (c) | Win, Shapes |

Three points need an argument.
- *Upper bounds on L.* Conditions that bound L_m from above are L_m^4 <= bh_m^(1/8), b_1 log L_m <= bh_{m-1}^(1/2), log L_m = o(s_{m-1}), a_m >= c a_{m-1}^2, and C_J L^4 <= a small power of varpi_{m-1}. All compare a fixed number L(j) with a quantity that grows along a plateau (on the first plateau, with bbar), so they are delays and never compete with step 3. The two conditions in s_{m-1} are finite checks on the first plateau.
- *Families.* The schedule comes before the family. For S', which is a list of inequalities with a constant, the finitely many low levels are absorbed in K_d. For S'' this is not possible: where a step hypothesis fails there is no bound to absorb. Instead, given d, let m_d be a level such that for all m > m_d: (i) J_{m-1} >= d + 3, so the requirements for weight d are in force; (ii) (C_d r_{m-1} + diam Y_d) a_{m-1} <= R_*/80, with C_d r_{m-1} the hull radius and Y_d the stencil of the family (C_d may contain constants fixed after L; S' bounds them). Such a level exists: J_m is nondecreasing and tends to infinity, and by S' and bh_m <= 2 bh_{m-1} the left side of (ii) is at most a constant times (1 + bh_{m-1}^2) e^(-s_{m-1}), which tends to 0. By (ii) the source hulls and the stencil are small, in the sense of Proposition 4.1, at every admitted R >= R_*. The source recursion is used only at the steps m > m_d (ML2 (1.4), (4.1)), so S'' is needed only there. The text has the same rule: weight d is included "once J >= d + 3 and its stencil, support, projection, and H requirements are available", with one reference level [p.400]. **This point affects only the uniqueness across periods (step 5 of section 4).** Nothing in the gap statement depends on it.
- *Rules.* Point inversion is central in the group of signed permutations, so the mirror average commutes with S_H, and both preserve translation covariance. A merged label is small, or nonwrapping, only if both halves are, so the locality arguments of ML1 and UNEQUAL are unchanged.

The text allows finitely many extra requirements at each index and keeps earlier ones [p.194-196, 211-212, 215, 400-402]. Steps 1 to 7 are such a list. Lemma 16.2 and Prop. 34.1 then give the trajectory. QED

The text permits this schedule but does not assert it. No independence of the schedule or of bbar is proved.

## B. The rate for the prescribed arrays

This is the proof of Proposition 5.2.

Let N >= K >= m, let x_m = a_K/a_m, and let Delta denote the difference between depths N and K, extending arrays by zero to a common label list. The prescribed data in the density are the metric (through its kernel ell) and the path arrays r_2, r_3, r_4. C_J denotes constants fixed before L. In this appendix M is the ratio of a_m to the bare spacing, not the box side.

*Symbols of the text.* In Lemma 5.1, p is the momentum at level m, G_i the covariance of the potential in direction i, s(p) = M^2 Delta(p/M) the lattice symbol of -Laplace at the bare spacing, a_i/s the part of the zero alias and R_i the rest [(8.10), p.54]; h and H are given by (8.11), (8.13); H~ is H modified as in (17.2) [p.198], ell the kernel of (H~ - c_d I)^(1/2) [Remark 17.2, p.200], and K_kin = d_1^* H d_1 is the precision of the potential. The stationary column A_0 is defined by (8.15) [p.56]. f_i is the product of the box and line filters, B_M the box filter [p.198]. In Prop. 5.2, P_3 and P_4 are the cubic and quartic jets of the one-step action, f the covector of its cubic jet and Q_0 its gauge-completed Hessian [p.84-86].

**Lemma 5.1 (linear data).** On a common complex strip, at levels m and m-1, Delta of the metric H~, its inverse, ell, and the precision K_kin are <= e_m := C_J (1+K-m) x_m^2. The stationary column A_0 of the step m -> m-1 obeys its bounds [(8.19), p.56-57], also for fine differences, with the extra factor e_m.

*Proof.* Write the covariance as G_i = a_i/s + R_i [(8.10), p.54].

(i) Noise terms introduced at levels r < K are the same for both depths. Those with r >= K are <= C_J (a_r/a_m)^2 [p.54, 107].

(ii) In the initial term, let l be the alias index and u its momentum.
- *Phase.* The line filter is T_M(u/M) = M e^(i(M-1)u/(2M)) B_M(u/M) [p.198]. Its phase depends on the depth through e^(-iu/(2M)), which is linear in u x_m, not even. It cancels, because the covariance is diagonal in the alias and contains only f_i f_i^* (17.1); this stays true after continuation to the strip.
- *Factors.* What is left of an alias at the two depths differs by factors that are all even in u: sinc(u/2P) with P >= 1/x_m; sinc(u x_m/2) to a power <= 2(J_m + K - m + 1); for depth N also the denominators sinc(u/(2M_N)), M_N = a_m/a_N, to a power <= 2(J_m + N - m + 1); and at both depths the lattice Laplacian M^2 Delta(u/M). The last two are 1 + O((J_m + N - m)|u|^2/M_N^2) and 1 + O(|u|^2/M^2). Since M_N >= 3^(N-K)/x_m, the first of these is 1 + O((J_m + K - m)|u|^2 x_m^2).
- *Range.* So the relative error of an alias is <= C_J (1+K-m)|u|^2 x_m^2 as long as this number is <= 1, and the alias weights sum |u|^2. For larger |u| the power of sinc(u x_m/2) is not close to 1. There one uses that every term, at either depth, is <= C_J omega(l)^2/(1+|l|^2), omega(l) = prod_i (1+|l_i|)^(-J_{m+1}) [p.54, 199]: the terms with |u|^2 > 1/((1+K-m) x_m^2) sum to at most C_J (1+K-m) x_m^2 sum_l |l|^2 omega(l)^2/(1+|l|^2) <= C_J (1+K-m) x_m^2, as J_m >= 4.

The same holds for a_i and s.

(iii) Ghat_i = a_i + s R_i, h in the pole-free form (8.13), and H are rational in these quantities, with denominators bounded below uniformly in the depth [p.54]. H~^-1 and the square root follow by the resolvent identity [p.107].

(iv) A_0 is given by (8.15) in the pole-free form (8.17)-(8.18), with denominators v, Ghat', h' bounded below [p.56]. Here s also depends on the depth, with relative change O(x_m^2 |k_l|^2) at the alias momentum k_l, so (8.14) keeps the factor e_m. Replace one factor at a time by its difference. QED

**Proposition 5.2 (rate).** Under (s2) and (s3) of A.1, for every eta in (0,1/4] and q = 2, 3, 4, in the working path norm (9.2),

    |r_q(N,m) - r_q(K,m)|  <=  C_eta bh_K^(1/4) (a_K/a_m)^(2-eta).

*Proof.* Let u_q(m) be the left side. The step map for the classical arrays is explicit [(9.22), p.86]: the output degree-3 and degree-4 kernels are P_3 and P_4 - (1/2) f^t Q_0^-1 f, evaluated on the wave (A_0 B, 0), minus the jets of the output base action and of the cubic completion [p.89].
- *What depends on the depth.* Only ell (or H~) at levels m and m-1, A_0, r_3 and r_4. The block predictor and its jets depend on L and J only [p.108, 205]. Q_0 contains the depth only through K_kin [p.83-84].
- *Telescoping.* Each term is a finite sum of products, linear in each occurrence of these kernels, and the text bounds it by absolute sums in which each factor enters through its norm [p.86-88]. Replacing one factor by its difference replaces its norm by e_m or u_q. For the inverse use Delta(Q_0^-1) = -Q_0^-1 (Delta K_kin) Q_0^-1 with the weighted bound (9.21) [p.84]. This is the calculation the text makes for the derivative in the block-noise coefficient [p.108], with a finite difference in place of the dot.
- *From symbols to arrays.* The strip bound gives coefficient bounds, and the lift and path assembly are fixed linear maps [p.60-62, 89, 204]. The external width does not depend on the input decay rates [p.90], so no width is lost from step to step.

With constants D_J fixed before L this gives

    u_3(m-1) <= D_J ( e_m + L_m^-2 u_3(m) ),
    u_4(m-1) <= D_J ( e_m + L_m^-2 u_3(m) + u_3(m-1) + L_m^-4 u_4(m) ).

*Loop array.* The inherited part is linear in r_2 with norm D_J L^-2, and quadratic in d_1 A_0 [(9.47), p.105]. The new part is the quadratic coefficient of the slice determinant, that is, one momentum integral of traces of products of the inverse, first and second variations of fixed-size matrices [(9.36), p.97]. Its entries are analytic with bounds at fixed L, so telescoping costs a post-L constant. Subtracting the kinetic jet and lifting are linear. Hence u_2(m-1) <= D_J L_m^-2 u_2(m) + C_L (e_m Y_m + u_3(m) + u_4(m)), where Y_m is the loop bound, one of the stage constants of (s3) [p.195].

*Solving.* Put V(m) = u_3(m) x_m^-(2-eta). Since x_{m-1} = x_m/L_m, and D_J <= L_m^(eta/2) by (s2) once eta_j <= eta,

    V(m-1) <= L_m^(-eta/2) V(m) + D_J L_m^(2-eta) e_m x_m^-(2-eta).

The last factor is e_m x_m^-(2-eta) = C_J (1+K-m) x_m^eta <= C_eta C_J, because x_m <= 3^-(K-m). At m = K both arrays are inside the caps. So V is bounded by C_eta times stage constants times L^2, and L_m^2 <= bh_m^(1/16) by (s3). The same argument applies to u_4 and then to u_2, with one more factor of this size. In total the power of bh_K is at most 1/8 plus about six stage constants of at most 1/100 each, below 1/4. The finitely many levels with eta_j > eta cost a constant. QED

*Use.* Lemma 2 of TWO_CUTOFFS works at the level m_1 with x_{m_1} <= bh_K^-2 and needs a difference of at most bh_K^-3. Proposition 5.2 gives bh_K^(1/4 - 4 + 2 eta), which suffices for eta <= 1/4.

## C. Words of the text

*The construction in brief.* The text integrates out the lattice fields in steps. The step m -> m-1 replaces the lattice of spacing a_m by the one of spacing a_{m-1}. Level N, the *depth*, is the bare lattice, and level 0 is the unit lattice. At level m the density consists of one running coupling, *prescribed* kernels fixed in advance (a metric and arrays r_2, r_3, r_4), *regular* and *forced* terms, and a constant per site, the *scalar*. The sequence of couplings and terms is the *trajectory*.

*Words of the text.*
- A *label* is one term of the effective action, a function of the links in a finite set, its *support*; its *anchor* is a chosen site of the support, and its *constituents* are the terms it was built from. *Regular* terms sit in the exponent and are small; *forced* terms live where some plaquette is far from 1.
- The *cover* of a torus is Z^4; a small support has a unique *lift* to it. *Paths* are the lattice paths of the parallel transporters in a term; *ties* are choices between equally short paths. A *hull* is a box around a support, of radius a multiple of the localisation length r_m.
- A support at level m is *small* if its diameter is below kappa_m R/a_m, with kappa_m between 1/20 and 1/10 (the exact form is in Proposition 4.1; ML1 2.3). A support that needs d balls of radius r_m to cover it carries a weight e^(a d); a is a *support exponent*.
- The *reset* moves the quadratic part of the new terms into the coupling. A *source* is a field insertion carried through the steps; one step costs it a factor p_m, the *source power*.
- varpi_m = exp((log log bh_m)^2) is the threshold factor: a plaquette is "large" beyond varpi_m bh_m^(-1/2) [p.195]. The *forest sum* expands the difference of two large-field sums (Theorem A).
- C_J, D_J are constants fixed before L. C_L, c_L, W_m (the Lipschitz constant of the scalar of one step) and Y_m (the bound imposed on r_2 [p.195]) are fixed after L; these are the *stage constants*. A *plateau* is a run of levels with the same smoothing index.

## D. Prose items used only for Remark 3.2

They continue the list of 6.4.

8. **One step on boxes with unequal sides,** with averages over signed permutations (S_H of A.1). The text states its estimates for cubes. That they hold with the shortest side was checked by reading [p.50-51, 110-128, 133-193, 341].
9. **Convergence of the scalar.** The per-site constant w_m, on fixed inputs, converges as N -> infinity. The text states Lemma 18.4 only for the other data and excludes the scalar from its statements [p.210, 212]. The argument is in its prose: componentwise convergence, with "constant or affine extractions and their clover resets" [p.209], one majorant "including the translation sums" [p.210], "scalar and kinetic terms" [p.216].
10. **Startup on the coupling disk, on unequal boxes** [p.341]. Used for continuity in b (UNEQUAL Revision 1, R2).

## E. Details for sections 6.2, 6.3 and 9

**The q-level test in Lean (6.2).** The q-level test in step-a/final has constants other than those of (b) (for q = 2, shapes up to 28 and a threshold near 10^-187). For q = 1 it implies the 1/46 test at the same size. **For q >= 2 it is not a weaker test: at the same size neither implies the other.** The final file states only the ratio bound for i >= q+1; the tail bound that (b) uses is in a separate file written by the referee, which also compiles. For q = 1, D(L) <= 1/46 also suffices for the ratio bound on cubes.

**The published Lean release of the construction (6.3).** We read the release of the construction and did not build it. C0 to C5 and the first half of C6 were found in it by reading; most of them are internal theorems of the release, not part of the statement its comparator checks. The shipped October file that defines the Wightman axioms has a different hash from the one in the release's own verification log. For the November version we did not trace how its family of measures is built (lean-map/LEAN_MAP.md, sources/FINDINGS.md).

**Limits of some methods (section 9).**
- **Curvature of the space of gauge orbits.** *Refereed* (orbit-curvature/CURVATURE.md, Revision 1; SU(2) Hamiltonian lattice in three space dimensions): the curvature term is a number of order one in lattice units (at least 0.7 at every irreducible field on the torus, at most 1.178 with frozen boundary), so wherever the gap is below 0.35 g^2 the vacuum must cancel it; and a bound asked at every field fails by at least 8/(3 g^4) - 1.178 in every volume, at a very rare field. *Not refereed* (orbit-curvature/WEIGHTS.md, orbit-curvature/matrix/MATRIX.md): averaged criteria with scalar or matrix weights, asked field by field, keep only a fraction of the gap in large volumes at infinite coupling. Bounds of this kind were proposed for the gap by Moncrief, Marini and Maitra.
- **One-link properties of the Wilson action** (wilson-form/WILSON_FORM.md, Revision 1; refereed). For SU(2) the law of one link given its neighbours is unimodal and has a Poincare constant of at least 3 for every b and every surrounding, and among real-analytic plaquette actions only the Wilson action has a unimodal law for every surrounding. The same holds in five dimensions, where a first-order transition was reported (Creutz 1979); so an argument that uses these facts only in a form valid in both dimensions cannot exclude such a transition in four, if the one in five is real. No implication from the absence of a transition to form 3 is known.
- **A case where form 2 holds: the two-dimensional O(4) model** (ladder/o4/O4.md, Revision 1; refereed; relative to OpenAI's manuscript on that model). The published mass bounds give log T = pi b - (1/2) log b + O(1) for the least passing size T at a fixed threshold, so the end-point form of the ladder holds with the full one-loop drop. Single doublings follow at a small threshold only. The rate comes from an upper bound on the stiffness, by two rotations that do not commute, and not from the block renormalisation. This says nothing by itself about four dimensions.

## F. Who had what, and when

All dates are of 2026 and are those of the documents or of public records. None of these works is peer reviewed, as far as we know. "Read" means that we read the statements named, not the proofs. "Page" means an abstract, a README or a web page. "Second-hand" means that another author describes it. Our own work was written from 22 December on. Sources of this list: sources/watch/WATCH_20261222.md, prior-art/overlap/OVERLAP.md with its referee report, prior-art/COMPARISON.md with its Revision 2.

**The one-box test and the passage to the continuum.**

| Date | Work | What it has | How we know it |
|---|---|---|---|
| 23, 24 Sep, released 6 Oct | OpenAI, manuscripts on the two-dimensional O(4) model and on the Haldane gap | The test in one and two dimensions. The initial inequality is part of what is proved there | O(4): read in part; Haldane gap: as described by later authors |
| by 6 Oct; 1 Nov | E. Sussman, L. Alpoege, github.com/ethanwsussman/Yang--Mills-LLM-experiment | 6 Oct: an announcement for four dimensions (second-hand). 1 Nov, manuscript YM3_II, SU(2) in three dimensions: from 2 log Z(l,2l,2l) - log Z(2l,2l,2l) <= 0.069 at one physical size one limit for every order of the limits, one vacuum, a gap and an area law (Theorem BK); the inequality at one label gives it at all (BL); one cutoff decides, with margins (BM). **This is the pattern of our main theorem, earlier, in three dimensions.** The authors say that the text has not been satisfactorily vetted. Also a construction in four dimensions for SU(2), without a gap claim | Read: definition and theorems; their long four-dimensional text by keywords only |
| 8 Oct; by 17 Oct; 20 Oct; 9 Nov | J. G. George; S. Lu; A. Ursachi; I. J. Sessford | Forms of the box test | Second-hand |
| 5 Nov | T. Grover, arXiv:2611.07400 | The test in every dimension (cubes; 1/450 in 3+1 dimensions); several nearly degenerate levels tied to a finite symmetry | Read in part |
| 12 Nov to 21 Dec | D. Bhattacharjee, U. Bhattacharya, J. M. Lockwood, T. Romanov, I. J. Sessford, S. Singha Roy, preprints.org 202611.1282, v1 12 Nov, v4 8 Dec, v5 21 Dec by their repository | v4: the test on our box, 1/4097, every compact simple group; all larger boxes (Theorems 11, 12); wide boxes (Theorem 67, Remark 36); a continuum gap, a unique vacuum and one phase under an existence hypothesis (Theorems 14, 15); tests on two slices (Proposition 123, Theorem 63); the ladder (Definitions 19, 21); strong coupling to 0.3626. v5, by its description: Section 13.3 on symmetric tori such as those of OpenAI's construction, with a unique vacuum, a gap and equal phases | v4: about a third read, once. **v5, Section 13.3: not read** |
| 16 Nov | K. Remondiere, Zenodo 24287758 | The test on cubes, D <= 2^-9; a continuum step under convergence hypotheses; Lean for the abstract statement | Page |
| 28 Nov | M. Maloney, Zenodo 24628312 | The test on our box for SU(3), 1 - e^(-P) <= 1/48, gap 0.0408/L | Page |
| 2 Dec | rStation, note 4 | The test on cubes, 1/69, every shape of the torus | Page |
| 13 Dec | SYLforge, four drafts, github.com/SYLforge/yang-mills-spectral-tests | **0.058 on our box for L >= 256, the threshold used here;** 0.055 from L = 64; the test with mutual information 0.029; a conditional continuum form; a test for at most k low levels with at most k phases (constant 1.65 x 10^-21 for k = 2); the logarithmic-time test | Read; the proofs of the first and the last were re-derived by us |
| 16 to 22 Dec | J. C. da Silva Junior, Zenodo 25508176, github.com/JoseClaudioSJr/yang-mills-mass-gap-lean | Lean files over the November construction, every gauge group in it: a box that passes at the couplings of infinitely many periods gives a gap (16 Dec) and one phase (20 Dec), for a refinement that the proof chooses; threshold 0.058 (21 Dec) | Statements read; not built by us |
| 20 Dec | B. W. Daugherty, Zenodo 25452048 | A test with five boxes | Page |

**Strong coupling, SU(2) in four dimensions, b = 4/g^2.**

| Date | Work | Range and statement | How we know it |
|---|---|---|---|
| 15 Nov | Y. Yan, Zenodo 24245672 | b <= 0.672487: unique infinite-volume state, exponential clustering, a gap | Abstract and introduction |
| 8 Dec | Bhattacharjee et al., v4 | b <= 0.3626: the box test | Read |
| 11 Dec, posted 20 Dec | H. T. Rajabu, Zenodo 25434121 | b <= 0.81379: a gap for the state with free boundaries | First two of six pages |
| 12 Dec | H. T. Rajabu | b <= 0.45: a uniform gap on periodic boxes; log of the ratio in our P below 0.022 for time sides from 460 on | Second-hand |
| 16 Dec | J. C. da Silva Junior, Zenodo 25303933 | b <= 0.6246: abs(P(L)) <= 983370240 L^4 exp(-(floor(L/4) - 1)/100000), so our test for L from about 4 x 10^7 | Abstract, contents, README |
| 17 Dec | "Sonny", Zenodo 25389881 | b <= 0.5325 on boxes | Abstract |
| 22 Dec | This work | b <= 0.515, box side 65536; b <= 0.685, box side 131072; b <= 0.77, box 2 x 4^3, by Francescato's method (status of each: section 8) | |

**Related.** A. Francescato, Zenodo 10.5281/zenodo.25188355 and github.com/altair-veyr/su2-3d-lattice-gap (9 to 22 Dec): certified gap for SU(2) in three dimensions for b <= 2 from small slices, and a counter-model to a rule like transport. T. Misumi, arXiv:2612.00849 (1 Dec): a lattice gap at weak coupling on a twisted torus with a fixed number of sites. H. Shen, arXiv:2611.39042 (28 Nov): a gap when only disjoint planes have a large coupling; its abstract calls the gap at every coupling open.

**Not found by us elsewhere, in four dimensions.** (1) The comparison of two periods at one bare coupling (Proposition 4.1), hence a test at one period on a window of couplings. In three dimensions the bare coupling does not depend on the period, so the step does not arise. (2) Convergence of the box number. (3) Independence of the sequence of periods; this must still be compared with version 5 of Bhattacharjee et al. (4) The comparison of two lattice spacings with the exponent 3/2. (5) A Lean proof that transport gives a lattice gap. Items 2 to 4 have versions in three dimensions by Sussman and Alpoege, without the exponent. The search covered arXiv, Zenodo, GitHub and general web search; it did not cover works behind a login, texts not in English, or talks. "Not found" does not mean new.

## G. Weak coupling: the pieces of a block step (section 8)

SU(2), Wilson action b sum_p (1 - Re U_p) with U_p a unit quaternion, b = 4/g^2. All results are for the lattice in any volume unless stated. None gives a gap, and all have analogues for U(1), with other constants.

**G.1 Cells with fixed walls: first stage** (explicit-step/STEP.md, Revision 1; one internal referee). Fix all links on the walls of the 2^4 cells. The rest is an exact product over cells. In a cell with walls W let m(W) be the least possible action.
- For every b > 0 the law of a cell conditioned on {cell action <= 2} satisfies a logarithmic Sobolev inequality with constant at least 2 + 0.454 b, for functions invariant under gauge transformations at the centre, whenever m(W) < 2. For b >= 26 and m(W) <= 1/2 the excluded set has probability below 0.004.
- From b = 13 on, for walls with m(W) <= 1: conditioned on {cell action <= 4} the constant is at least 2 + 0.48 b, and the excluded probability is below 0.004.
- In simulations at b = 26 about 99.7 per cent of the cells have m(W) <= 1/2. For the other cells no bound on the excluded probability is given there; two-sided bounds on the partition function hold in every cell.

**G.2 Second stage** (explicit-step/stage2/STAGE2.md, Revision 1; one internal referee, who repaired one proof). Take a torus with even sides, each at least 4. The local action of a cell is the action of its innermost plaquettes plus half of that of its eight boundary 3-cells. A cell is bad if this exceeds 0.22; freeze any set of bad cells.
- On the region where the local action of every other cell is at most 0.22, if it has positive measure, the joint law of the links of the two stages has constant at least 2 + 2.06 b, for functions invariant under the gauge transformations at the centres.
- The probability that all cells of a set Y are bad is at most 0.004^abs(Y) for b >= 665 (energy-bound, Revision 1; 889 in STAGE2). So the two stages together are controlled only from there on, and only outside bad cells. Nothing is said about the links inside bad cells, and the third stage is open.

**G.3 Nested midpoints** (explicit-step/kernel/KERNEL.md, Revisions 1 and 2; one internal referee for the theorems). One direction at a time, two neighbouring parallel transports are replaced by the midpoint of the geodesic between them; four such sub-steps make a block factor 2.
- Given the block field the fluctuations are independent group elements, one per block link, with an exact product measure and no gauge fixing. In the linearised theory the gaps of the four sub-steps stay at least 4, 2, 4, 8 (times b) after any number of steps.
- First sub-step: the fluctuation measure is convex at links where the plaquettes have small total action. Given the block field and any set of frozen irregular links, the regular links have a logarithmic Sobolev inequality and covariances that decay at an explicit rate. Nothing is said about the law given the block field alone.
- *Computed only:* on 4^4 the Hessian of the complete step is positive at 6 of 8 thermal fields at b = 12 and at 8 of 8 at b = 14. An earlier estimate of the coupling at which a repeated step might close had no support and is withdrawn.

**G.4 Tails** (explicit-step/energy-bound/ENERGY.md, Revision 1; one internal referee).
- *Plaquettes as if independent.* On every torus, for every b > 0 and all numbers 0 <= nu_p < b: E exp(sum_p nu_p s_p) <= prod_p zeta(b - nu_p)/zeta(b), with s_p = 1 - Re U_p and zeta(x) the integral of e^(-x(1 - Re q)) over SU(2). A link is irregular in the sense of G.3 only if one of 25 fine plaquettes near it has an angle above a cap; this has probability below 0.01 from b = 6980 for the cap 0.06 and from b = 1745 for the cap 0.12.
- *After one complete midpoint step* (sides divisible by 4): P(angle of a block plaquette >= th) <= 4 x 10^-4 from b = 17700, 6400, 2400 for th = 0.06, 0.12, 0.25; for sets, at most 0.01^abs(Y) from b = 80000, 29000, 9500.
- For U(1) there is a bound for all steps j <= b/41. For SU(2) and general j the bound is open.

**G.5 Moving frames** (explicit-step/frames/FRAMES.md; not refereed; paper proof, sums in double precision). In the Wilson measure the moving frames of a block flux cost nothing in the exponential moment. With this the tail at angle 0.06 holds after one, two and three complete steps from b = 12000, 145000 and 2700000. *Computed only:* the second-order cost of commutators grows linearly in the number j of steps, relative size about 0.1 j/b; it is not a convergent sum. What is open for all j is a bound on time-ordered commutators of electric fluxes on every scale.

**G.6 The action after the first sub-step** (explicit-step/effective-action/EFFECTIVE.md; not refereed). If every block plaquette satisfies abs(1 - V_p) <= 0.005 and the fluctuation is integrated over angles up to 0.04, then for b >= 50000 the action is a constant per link plus b times the minimum over the fluctuation plus a rest of order b^0; the first and second derivatives of the rest have explicit bounds with decay e^(-0.2 d). At b = 10^5 the bound is about 1 per cent of the action and about 2000 times the one-loop term. *Computed only:* in the exact first step the one-loop shift of b is -0.7071 for all six orientations of a plaquette, so orientation-dependent couplings are not generated at one loop; a class of actions that drops part of the classical action generates them falsely. *Open:* irregular links for each fixed block field, isotropy as a theorem, convexity after a complete step.
