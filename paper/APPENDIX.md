# Appendix to "A box criterion for a mass gap in a construction of four-dimensional Yang-Mills theory"

Belongs to PAPER.md, version 10, 23 December 2026. **The mass gap is not proved. No outside mathematician has checked this work. It was written with AI systems.** Sections, steps, theorems and items without a letter are those of PAPER.md, and so are "the text", [p.N], "refereed", the notation and the file names; short names such as ML1 or TWO_CUTOFFS are the files of its section 10. Three internal AI referees read the proofs in A and B. F and G were read twice (referee4, referee5). In H, steps 1 to 8 are the text of referee4, derived again in referee5 and referee6; step 9 is taken from OVERLAP. The better number at the end of step 8 was read by referee6.

## A. The schedule

### A.1 The conditions

"Delay" means a lower bound on bh_{m-1}, met by a large bbar on the first plateau and by a longer previous plateau later. j is the smoothing index and J_m its value at level m. Letters that had two meanings in the sources are separated here:
- **r_m** = (log bh_m)^2 is the localisation length [p.195]; **zeta_m** = c_* bh_m^(1-e), with a small fixed e > 0, is the radius of the disk around the running coupling [p.217, 341].
- B(q) is the shape bound in (b); the odd tile side of Theorem A, also called B there, is **T_0**. d is the weight of a field; the rate in Theorem A is **alpha**.

The two meanings of b: PAPER, end of section 1. Harmless double uses remain: T_0 here is not the starting size T_0 of section 7; K is a depth, a constant, or the number K(q); S is a condition or the tail S(n;w); r_b is the radius of Prop. 34.1, and r_2, r_3, r_4 are the arrays. In Appendix B, M is a ratio of spacings and not the box side, P_3 and P_4 are jets and not box numbers, and the index q of r_q is not a number of levels.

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

In S34, aa_i = bh_i^(-1/10+nu) is the kinetic bound and bh_i grows linearly in log(1/a_i), so the sum converges because e + nu < 1/10, and it is small for large bbar.

eps(R) is defined in section 2. K' there does not depend on m, N or R (ML1, section 8). eps(R) bounds how far the unit-scale coupling moves when the period changes from R to any larger one at the same bare coupling (B_PROOF 5.2).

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

No independence of the schedule or of bbar is proved.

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
- *Telescoping.* Each term is a finite sum of products, linear in each occurrence of these kernels, and the text bounds it by absolute sums in which each factor enters through its norm [p.86-88]. Replacing one factor by its difference replaces its norm by e_m or u_q. For the inverse use Delta(Q_0^-1) = -Q_0^-1 (Delta K_kin) Q_0^-1 (one inverse at depth N, the other at depth K; both obey (9.21)) with the weighted bound (9.21) [p.84]. This is the calculation the text makes for the derivative in the block-noise coefficient [p.108], with a finite difference in place of the dot.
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

**The q-level test in Lean (6.2).** The q-level test in step-a/final has constants other than those of (b) (for q = 2, shapes up to 28 and a threshold near 10^-187). For q = 1 it implies the 1/46 test at the same size. **For q >= 2 it is not a weaker test: at the same size neither implies the other.** The final file states only the ratio bound for i >= q+1; the tail bound that (b) uses is in a separate file written by the referee, which also compiles.

**The published Lean release of the construction (6.3).** We read the release of the construction and did not build it. C0 to C5 and the first half of C6 were found in it by reading; most of them are internal theorems of the release, not part of the statement its comparator checks. The October file that defines the Wightman axioms has a different hash from the one in the release's own verification log. For the November version we did not trace how its family of measures is built (lean-map/LEAN_MAP.md, sources/FINDINGS.md).

**Limits of some methods (section 9).**
- **Curvature of the space of gauge orbits.** *Refereed* (orbit-curvature/CURVATURE.md, Revision 1; SU(2) Hamiltonian lattice in three space dimensions): the curvature term is a number of order one in lattice units (at least 0.7 at every irreducible field on the torus, at most 1.178 with frozen boundary), so wherever the gap is below 0.35 g^2 the vacuum must cancel it; and a bound asked at every field fails by at least 8/(3 g^4) - 1.178 in every volume, at a very rare field. *Not refereed* (orbit-curvature/WEIGHTS.md, orbit-curvature/matrix/MATRIX.md): averaged criteria with scalar or matrix weights, asked field by field, keep only a fraction of the gap in large volumes at infinite coupling. Bounds of this kind were proposed for the gap by Moncrief, Marini and Maitra.
- **One-link properties of the Wilson action** (wilson-form/WILSON_FORM.md, Revision 1; refereed). For SU(2) the law of one link given its neighbours is unimodal and has a Poincare constant of at least 3 for every b and every surrounding, and among real-analytic plaquette actions only the Wilson action has a unimodal law for every surrounding. The same holds in five dimensions, where a first-order transition was reported (Creutz 1979); so an argument that uses these facts only in a form valid in both dimensions cannot exclude such a transition in four, if the one in five is real.
- **A case where form 2 holds: the two-dimensional O(4) model** (ladder/o4/O4.md, Revision 1; refereed; relative to OpenAI's manuscript on that model). The published mass bounds give log T = pi b - (1/2) log b + O(1) for the least passing size T at a fixed threshold, so the end-point form of the ladder holds with the full one-loop drop. Single doublings follow at a small threshold only. The rate comes from an upper bound on the stiffness, by two rotations that do not commute, and not from the block renormalisation.

## F. Who had what, and when

All dates are of 2026 and are those of the documents or of public records. None of these works is peer reviewed, as far as we know. "Read" means that we read the statements named, not the proofs. "Page" means an abstract, a README or a web page. "Second-hand" means that another author describes it. Our own work was written from 22 December on. Sources of this list: sources/watch/WATCH_20261222.md and WATCH_20261223.md, prior-art/overlap/OVERLAP.md, prior-art/COMPARISON.md, each with its revisions.

**The one-box test and the passage to the continuum.**

| Date | Work | What it has | How we know it |
|---|---|---|---|
| 23, 24 Sep, released 6 Oct | OpenAI, manuscripts on the two-dimensional O(4) model and on the Haldane gap | The test in one and two dimensions. The initial inequality is part of what is proved there | O(4): read in part; Haldane gap: as described by later authors |
| by 6 Oct; 1 Nov | E. Sussman, L. Alpoege, github.com/ethanwsussman/Yang--Mills-LLM-experiment | 6 Oct: an announcement for four dimensions (second-hand). 1 Nov, manuscript YM3_II, SU(2) in three dimensions: from 2 log Z(l,2l,2l) - log Z(2l,2l,2l) <= 0.069 at one physical size one limit for every order of the limits, one vacuum, a gap and an area law (Theorem BK); the inequality at one label gives it at all (BL); one cutoff decides, with margins (BM). **This is the pattern of our main theorem, earlier, in three dimensions.** Also a construction in four dimensions for SU(2), without a gap claim | Read: definition and theorems; their long four-dimensional text by keywords only |
| 8 Oct; by 17 Oct; 20 or 21 Oct; 9 Nov | J. G. George; S. Lu; A. Ursachi; I. J. Sessford | Forms of the box test | Second-hand |
| 5 Nov | T. Grover, arXiv:2611.07400 | For quantum lattice systems, not gauge theories: the test in every dimension (cubes; 1/450 in 3+1 dimensions); several nearly degenerate levels tied to a finite symmetry | Read in part |
| 12 Nov to 21 Dec (public repository since 17 Oct) | D. Bhattacharjee, U. Bhattacharya, J. M. Lockwood, T. Romanov, I. J. Sessford, S. Singha Roy, preprints.org 202611.1282, v1 12 Nov, v4 8 Dec, v5 21 Dec by their repository | v4: the test on our box, 1/4097, every compact simple group; all larger boxes (Theorems 11, 12); wide boxes (Theorem 67, Remark 36); a continuum gap, a unique vacuum and one phase under an existence hypothesis (Theorems 14, 15); tests on two slices (Proposition 123, Theorem 63); the ladder (Definitions 19, 21); strong coupling to 0.3626. Repository, 23 Dec: 109/300 = 0.36333; the "global formulation" (PAPER, 7.1), stated as not proved. v5, by its description: Section 13.3 on symmetric tori such as those of OpenAI's construction, with a unique vacuum, a gap and equal phases | v4: about a third read, once. **v5, Section 13.3: not read** |
| 16 Nov | K. Remondiere, Zenodo 24287758 | The test on cubes, D <= 2^-9; a continuum step under convergence hypotheses; Lean for the abstract statement | Page |
| 27 Nov | A. R. Cohen, Zenodo 24614275 | Lean, over the public release of the construction (that of October, by the account of another author): one phase if and only if the lattice limit clusters. Our "one phase" step (section 4, step 4) uses the same mechanism | Page |
| 28 Nov | M. Maloney, Zenodo 24628312 | The test on our box for SU(3), 1 - e^(-P) <= 1/48, gap 0.0408/L | Page |
| 2 Dec | rStation, note 4 | The test on cubes, 1/69, every shape of the torus | Page |
| 4 Dec | H. Jiang, Zenodo 24832401 | A Lean definition of the mass gap for the October construction, in three equivalent forms, and one named missing hypothesis | Abstract |
| 13 Dec | SYLforge, four drafts, github.com/SYLforge/yang-mills-spectral-tests | **0.058 on our box for L >= 256, the threshold used here;** 0.055 from L = 64; the test with mutual information 0.029; **the whole implication on paper, under assumptions on the limit, with the order of limits and the quantifiers of our Lean theorem** ("Exterior powers and gaps above a finite band", Section 10); a test for at most k low levels with at most k phases (constant 1.65 x 10^-21 for k = 2); the logarithmic-time test | Read; the proofs of the first and the last were re-derived by us |
| 16 to 22 Dec | J. C. da Silva Junior, Zenodo 25508176, github.com/JoseClaudioSJr/yang-mills-mass-gap-lean | Lean files over the November construction, every gauge group in it: a box that passes at the couplings of infinitely many periods gives a gap (16 Dec) and one phase (20 Dec), for a refinement that the proof chooses; threshold 0.058 (21 Dec) | Statements read; not built by us |
| 20 Dec | B. W. Daugherty, Zenodo 25452048 | A test with five boxes | Page |
| 22 Dec | R. Gounder, S. Schmidt, Zenodo 25505276 | An exact formula for our P(L) (PAPER, 7.1); no gap claimed | Read in part |

**Strong coupling, SU(2) in four dimensions, b = 4/g^2.**

| Date | Work | Range and statement | How we know it |
|---|---|---|---|
| 15 Nov | Y. Yan, Zenodo 24245672 | b <= 0.672487: unique infinite-volume state, exponential clustering, a gap | Abstract and introduction |
| 8 Dec | Bhattacharjee et al., v4 | b <= 0.3626: the box test | Read |
| 11 Dec, posted 20 Dec | H. T. Rajabu, Zenodo 25434121 | b <= 0.81379: a gap for the state with free boundaries | First two of six pages |
| 16 Dec | J. C. da Silva Junior, Zenodo 25303933 | b <= 0.6246: abs(P(L)) <= 983370240 L^4 exp(-(floor(L/4) - 1)/100000), so our test for L from about 4 x 10^7 | Abstract, contents, README |
| 17 Dec | "Sonny", Zenodo 25389881 | b <= 0.5325 on boxes | Abstract |
| 20 Dec | H. T. Rajabu, Zenodo 25433564 | b <= 0.46: a uniform gap on periodic boxes with spatial sides of at least 5; P(n) < 1.4 x 10^-5 for n >= 320 | First page |
| 21 Dec | H. T. Rajabu, Zenodo 25503120 | b <= 0.8123: a bound on P and a gap on periodic boxes with even sides of at least 1012. By our arithmetic P(T) <= 0.058 from T = 1012 on for b <= 0.806, and from about 1.5 x 10^5 on up to 0.8123 | Six of its pages |
| 22, 23 Dec | This work | b <= 0.515, box side 65536; b <= 0.685, box side 131072; b <= 0.91, box 2 x 4^3, by Francescato's method (status of each: section 8) | |

**Related.** A. Francescato, Zenodo 10.5281/zenodo.25188355 and github.com/altair-veyr/su2-3d-lattice-gap (9 to 22 Dec): certified gap for SU(2) in three dimensions for b <= 2 from small slices, and a counter-model to a rule like transport. T. Misumi, arXiv:2612.00849 (1 Dec): a lattice gap at weak coupling on a twisted torus with a fixed number of sites. H. Shen, arXiv:2611.39042 (28 Nov): a gap when only disjoint planes have a large coupling. I. Fedotkin, Zenodo 25166286 (13 Dec): a conditional criterion with 1/220 (abstract). M. Peev and A. S. Dogra, github.com/MathePhysics/4D_Wilson_Loop_RG (21 Dec): a third programme in four dimensions, with a lattice gap for b <= 0.35 (a draft in their repository). Y. Meurice, arXiv:2612.06189 (3 Dec): a programme for the gap by tensor renormalisation, without a rigorous bound on the truncation error so far.

**Not found by us elsewhere, in four dimensions:** the list in the Status of PAPER. In three dimensions the comparison of two periods does not arise; the other items on the continuum have versions there by Sussman and Alpoege, without the exponent 3/2. Independence of the periods must still be compared with version 5 of Bhattacharjee et al. The search did not cover works behind a login, texts not in English, or talks. "Not found" does not mean new.

## G. Weak coupling: the pieces of a block step (section 8)

SU(2), Wilson action b sum_p (1 - Re U_p) with U_p a unit quaternion, b = 4/g^2. All results are for the lattice in any volume unless stated. None gives a gap.

**G.1 Cells with fixed walls: first stage** (explicit-step/STEP.md, Revision 1; one internal referee). Fix all links on the walls of the 2^4 cells. The rest is an exact product over cells. In a cell with walls W let m(W) be the least possible action.
- For every b > 0 the law of a cell conditioned on {cell action <= 2} satisfies a logarithmic Sobolev inequality with constant at least 2 + 0.454 b, for functions invariant under gauge transformations at the centre, whenever m(W) < 2. For b >= 26 and m(W) <= 1/2 the excluded set has probability below 0.004.
- From b = 13 on, for walls with m(W) <= 1: conditioned on {cell action <= 4} the constant is at least 2 + 0.48 b, and the excluded probability is below 0.004.
- At b = 26 no bound on the excluded probability is given for cells with m(W) > 1/2 (in simulations about 0.3 per cent of the cells).

**G.2 Second stage** (explicit-step/stage2/STAGE2.md, Revision 1; one internal referee, who repaired one proof). Take a torus with even sides, each at least 4. The local action of a cell is the action of its innermost plaquettes plus half of that of its eight boundary 3-cells. A cell is bad if this exceeds 0.22; freeze any set of bad cells.
- On the region where the local action of every other cell is at most 0.22, if it has positive measure, the joint law of the links of the two stages has constant at least 2 + 2.06 b, for functions invariant under the gauge transformations at the centres.
- The probability that all cells of a set Y are bad is at most 0.004^abs(Y) for b >= 665 (energy-bound, Revision 1; 889 in STAGE2). So the two stages together are controlled only from there on, and only outside bad cells. Nothing is said about the links inside bad cells, and the third stage is open.

**G.3 Nested midpoints** (explicit-step/kernel/KERNEL.md, Revisions 1 and 2; one internal referee for the theorems). One direction at a time, two neighbouring parallel transports are replaced by the midpoint of the geodesic between them; four such sub-steps make a block factor 2.
- Given the block field the fluctuations are independent group elements, one per block link, with an exact product measure and no gauge fixing. In the linearised theory the gaps of the four sub-steps stay at least 4, 2, 4, 8 (times b) after any number of steps.
- First sub-step: the fluctuation measure is convex at links where the plaquettes have small total action. Given the block field and any set of frozen irregular links, the regular links have a logarithmic Sobolev inequality and covariances that decay at an explicit rate. Nothing is said about the law given the block field alone.
- *Computed only:* on 4^4 the Hessian of the complete step is positive at 6 of 8 thermal fields at b = 12 and at 8 of 8 at b = 14.

**G.4 Tails** (explicit-step/energy-bound/ENERGY.md, Revision 1; one internal referee).
- *Plaquettes as if independent.* On every torus, for every b > 0 and all numbers 0 <= nu_p < b: E exp(sum_p nu_p s_p) <= prod_p zeta(b - nu_p)/zeta(b), with s_p = 1 - Re U_p and zeta(x) the integral of e^(-x(1 - Re q)) over SU(2). A link is irregular in the sense of G.3 only if one of 25 fine plaquettes near it has an angle above a cap; this has probability below 0.01 from b = 6980 for the cap 0.06 and from b = 1745 for the cap 0.12.
- *After one complete midpoint step* (sides divisible by 4): P(angle of a block plaquette >= th) <= 4 x 10^-4 from b = 17700, 6400, 2400 for th = 0.06, 0.12, 0.25; for sets, at most 0.01^abs(Y) from b = 80000, 29000, 9500.
- For U(1) there is a bound for all steps j <= b/41. For SU(2) and general j the bound is open.

**G.5 Moving frames** (explicit-step/frames/FRAMES.md, Revision 1; one internal referee, report in explicit-step/effective-action/referee1). In the Wilson measure on long tori the moving frames of a block flux add no term to the exponential moment that grows with the number of frame links; where the electric angles are at most 0.3 they appear as a factor 1 - 2.04/b per link of the path. With this a block plaquette has an angle of at least 0.06 with probability at most 4 x 10^-4 after one, two and three complete steps from b = 12000, 145000 and 2700000, in the limit of tori long in all four directions (as proved, sides far above 6 x 10^5, 10^7, 5 x 10^8; the referee repeated the sums with his own program, in double precision). For a set Y of blocks, each with at least one bad plaquette among its six, the bound 0.01^abs(Y) holds from about 78000, 590000 and 1.2 x 10^7. *Computed only:* b^2 times the mean square of the part not covered is 0.84, 0.95, 1.10, 1.22, 1.42 after one to five steps; the first four values were confirmed by a second program. What is open for all j is a bound on time-ordered commutators of electric fluxes on every scale.

**G.6 The action after the first sub-step** (explicit-step/effective-action/EFFECTIVE.md, Revision 1; one internal referee). If every block plaquette satisfies abs(1 - V_p) <= 0.005, the block sides are above 24 and the fluctuation is integrated over angles up to 0.04, then for b >= 50000 the action is a constant per link plus b times the minimum over the fluctuation plus a rest of order b^0, with explicit bounds on the first and second derivatives of the rest. A decay e^(-0.2 d) of the second derivatives is stated in the file; its proof there has a gap at large distance, and the referee's repair, which keeps all numbers, has had no second reader. At b = 10^5 the bound on the second derivatives without the decay factor is about 1 per cent of the action for two links in the directions not blocked and 3 per cent for two links in the blocked direction, far above the one-loop terms. *Computed only:* in the exact first step the one-loop shift of b is -0.7071 for all six orientations of a plaquette (confirmed by the referee with another method, for the first complete step). *Open:* irregular links for each fixed block field, isotropy as a theorem, convexity after a complete step.

## H. Proof of Theorem 3.0 and of the constants in the continuum

The theorem and the method are SYLforge's (13 December 2026). *Setting:* Z > 0 depends only on the set of the four sides, and Z(n;w) = sum_i lambda_i(w)^n with lambda_i >= 0 for all integers n >= L.

*1. One parameter.* Let p_i = lambda_i^n/Z, decreasing, and e = sum p_i^2 = e^(-P), P < log 2. Define r in [0,1) by P = phi(r), phi(r) = 2 log(1+r) - log(1+r^2); this is the ratio of two levels with the same P. Then p_1 >= e > 1/2, and e <= p_1^2 + (1-p_1)^2 gives p_1 >= 1/(1+r). So S(n;w) <= r.

*2. Time.* r(un) <= r(n)^u for real u >= 1. One has de/d(log n) = 2 sum_{i<j} p_i p_j (p_i - p_j) log(p_i/p_j). Keep i = 1; x -> (p-x) log(p/x) is convex, so with p = p_1 Jensen gives de/d(log n) >= 2p(p-e) log[p(1-p)/(e-p^2)]. For fixed e this increases in p, because p >= e and the derivative of the argument of the logarithm has the numerator (p-e)^2 + e(1-e) > 0. Its value at p = 1/(1+r) is that of two levels, where d(log r)/d(log n) = log r. Hence d(log r)/d(log n) <= log r always, and (log r)/n does not increase.

*3. Loss.* If r(n) <= 1/4 and v >= 1, then v log Z(2n;w) - log Z(2vn;w) <= v log(1+r^2) - log(1+r^(2v)). Put x_i = (lambda_i/lambda_1)^n, i >= 2, so sum x_i <= r, and S_a = sum x_i^a. The left side is v log(1+S_2) - log(1+S_2v), with derivative 2v E(x_i) in x_i, E(x) = x/(1+S_2) - x^(2v-1)/(1+S_2v). E increases on [0,r], because (2v-1) r^(2v-2) <= exp((2v-2)(1+log r)) <= exp((2v-2) r^2 log r) <= (1+S_2v)/(1+S_2): the second step is (1-r^2) log(1/r) >= 1, true for r <= 1/4; the third is Jensen with the weights 1 and x_i^2, and x log(1/x) increasing below 1/e. So neither moving mass to the larger coordinate nor adding mass lowers the left side, and the maximum is one coordinate equal to r. For infinitely many levels truncate.

*4. One longer side.* Write Z(s,t) for two of the sides, the others being fixed. Let 1 <= v <= u = 1 + 1/s with 2vs an integer. Since a sum of v-th powers is at most the v-th power of the sum, log Z(s,2vs) <= v log Z(s,2s), so

    2 log Z(s,2vs) - log Z(2s,2vs) <= v [2 log Z(s,2s) - log Z(2s,2s)] + [v log Z(2s,2s) - log Z(2s,2vs)].

The first bracket is phi(r), r the parameter at time s of the section with the side 2s. The second is step 3 for the direction that is lengthened, at time s, with the same r because the directions are equivalent. So the new parameter is at most U_v(r) = phi^(-1)(2v log(1+r) - log(1+r^(2v))), which increases in v and r.

*5. Induction.* Let r_s be the largest parameter at time s over integer w in [2L,2s]^3. Sides up to 2s+2 come from sides up to 2s by at most three steps 4, one for each direction; then step 2 gives time s+1. So r_(s+1) <= (U_u(U_u(U_u(r_s))))^u, and r_L = phi^(-1)(P(L)), because for s = L there is only the cube (2L)^3.

*6. Closing.* Let C(h) = ((1+h)/(1-h)) [(1+h^2) log(1+h)/h - h log h], which increases for h <= 1/4. (Reason: C = q(A + B) with q = (1+h)/(1-h), A = (1+h^2) log(1+h)/h, B = -h log h. Here q'/q = 2/(1-h^2) >= 2; A' >= -(1+h^2)/2 >= -17/32, since log(1+h)/h is the integral of 1/(1+ht) over t in [0,1]; B' = -log h - 1 > 0; A + B >= 4 log(5/4) > 0.89. So C'/C >= 2 - 0.60 > 0.) The derivative of log U_v in v is a quotient whose numerator 2 log(1+r) + 2 r^(2v) log(1/r)/(1+r^(2v)) falls with v and whose denominator w phi'(w), w = U_v, rises for w <= 1/4; at v = 1 it equals C(r). So U_v(r) <= r exp((v-1) C(h)) as long as the output is at most h, and by continuity in v it stays below h if r exp((u-1) C(h)) < h. Put c = 3 C(h) and z_s = -log r_s. Then z_(s+1) >= (1+1/s)(z_s - c/s). If z_L >= mL + c(1+1/L) with m > 0 and r_L e^(c/L) < h, then z_s >= ms + c(1+1/s) for all s >= L by induction, z_s increases, and h is never reached. So S(s;w) <= r_s <= e^(-ms) for w in [2L,2s]^3. For a fixed w let s -> infinity: lambda_2/lambda_1 <= e^(-m).

*7. Numbers.* For P(L) <= 0.058 and L >= 256 take r_L <= 0.0299, h = 0.0305, c = 3.486, m = 0.01/L; the two conditions hold at L = 256 and become weaker as L grows. For 17 <= L <= 255 the recursion of step 5 is run first (a finite computation, see Theorem 3.0).

*8. The continuum.* Let p be the left side of (a), p < p' < 0.0594, R' = phi^(-1)(p'), and h slightly above R' with mu = -log R' - 3 C(h) > 0. The side s_0 = R_0/a_N tends to infinity, so for large N, uniformly on the window, r_(s_0) <= R' and R' e^(c/s_0) < h, and step 6 holds with m s_0 = mu - c/s_0. By step 3 of section 4 this is true at beta_N(R;bbar) for every admitted R >= R_0. For R >= 2R_0 the box with s = R/a_N and w = (s,s,s) lies in the range, so lambda_2/lambda_1 <= e^(-m) and S(s;w) <= exp(-(mu - c/s_0) R/R_0). With p' -> p and h -> R' the gap is at least F(r)/R_0, F(r) = -log r - 3 C(r), r = phi^(-1)(p). For p = 0.058 this is 0.035. 

*A better number (checked by two programs, check_rate9.py and referee6/rate6.py).* Step 6 can start at any size tL with z = z_(tL), c = 3 C(e^-z) and slope (z - c)/(tL), up to terms that vanish as L -> infinity. At the next size t'L this gives z' >= (z - c) t'/t + c, with a smaller c from there on. From z = 3.51042 at t = 1 the sizes t = 2, 3, 5, 8, 14, 25 give z = 3.54577, 3.58820, 3.68400, 3.84865, 4.21823, 4.97134 (unrounded values are carried on) and the final slope (4.97134 - 3.13640)/25 = 0.07340. So m >= 0.07/R_0 at the threshold 0.058. The Lean files have the same number for L >= 10^6 (step-b/release/LatticeGap/LargeBox.lean). With infinitely many sizes the method gives about 0.096.

*9. Second part of Lemma 3.1* (OVERLAP, Corollary 2). Let P(L) <= 0.058, L >= 256 and n >= 2L. Then D(n) is a sum of 8 + 4 + 2 + 1 = 15 terms 2 log Z(n;w) - log Z(2n;w) with w in {n,2n}^3, which lies in [2L,2n]^3, and each term is at most 2S(n;w). By step 6, D(n) <= 30 e^(-0.01 n/L). For n >= 1250 L this is at most 1.12 x 10^-4, below 2^-13 and below 1/6912, and Proposition A(iii) of continuum-transfer/B_PROOF.md gives S(n;w) <= 2000 D(n) for all integer w in [n,4n]^3.
