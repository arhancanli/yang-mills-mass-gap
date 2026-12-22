# A box criterion for the mass gap of the constructed four-dimensional Yang-Mills theory

Third version, 22 December 2026. Changes against the earlier versions: CHANGES.md.

**Status, stated first.**
- **The mass gap is not proved here.** We prove an implication: one inequality about finite boxes gives the gap. The inequality is open, and we have no evidence for or against it.
- **No outside mathematician has checked this work.** The arguments were written with AI systems. Each source document had one internal AI referee, except where sections 6 to 8 say otherwise. Version 2 was read by a second internal AI referee (referee2/REPORT.md). The changes made after that have not been read again.
- Everything about the continuum is relative to OpenAI, "Continuum Yang-Mills theory", 15 November 2026 ("the text", cited [p.N]). Its theorems and estimates are taken as given and were not checked by us. An objection posted by J. L. Nielsen (PhilArchive NIETOA-3, November 2026) concerns the October 2026 Lean release, not the text. In our reading (sources/OBJECTION_NIELSEN.md) its substantial points are that uniqueness of the infinite-volume limit is not proved and that generalised free fields are not all excluded. On the first: under hypothesis (a) or (c) of section 3 the limit of the construction of the text does not depend on the sequence of periods, for one schedule and one bbar. The second is not addressed here.
- **Prior art.** D. Bhattacharjee, U. Bhattacharya, J. M. Lockwood, T. Romanov, I. J. Sessford and S. Singha Roy, "Proof of the Yang-Mills Mass Gap from a Finite-Volume Bound", preprints.org 202611.1282 v4, 8 December 2026, 448 pages, not peer reviewed ("the preprint"; theorem numbers are its own). It is earlier than this work. Its main theorem is stated for SU(2), but its test and the passage to the continuum are there for every compact simple group. It has: the test on the same quantity P as in our hypothesis (a), with threshold 1/4097; a gap on all larger boxes from one box that passes (Theorems 11, 12); and, if the test holds at every large period at the coupling used there, a continuum spectrum in {0} u [m, infinity), a unique vacuum and one phase (Theorems 14, 15). It assumes the continuum limit as a hypothesis and leaves its inequality open at weak coupling. **These parts are not new here.** The item-by-item comparison in prior-art/COMPARISON.md is one reading of about a third of the preprint, so "not found there" does not mean new. We make no claim of novelty for anything in this paper.

## 1. Introduction

The text constructs local fields on R^4 as limits of Wilson lattice measures. The lattice spacing goes to zero at a fixed period R, and then R goes to infinity along a subsequence. The text claims no mass gap, and no independence of the subsequence.

On a periodic box the partition function is, in each axis direction, the trace of a power of a positive transfer operator. If one state dominates that trace on one box, positivity and the freedom to choose the time axis force one state to dominate on all larger boxes, with a rate. That is a gap. This mechanism is in OpenAI's manuscript on sharp mass bounds for the two-dimensional O(4) model and, in four dimensions, in the preprint (Theorems 11, 12). Three things must then be supplied:

1. The bare coupling depends on the period. A test at one period must be carried to the couplings used at all later periods.
2. The per-site constant does not cancel for free between boxes of different periods. This matters for the comparison of two lattice spacings, and if the test is to be one inequality in the continuum.
3. The lattice gap must pass to the unbounded renormalised fields. The preprint does this under an existence hypothesis, without bounds on the fields (its Lemmas 12 and 14). It also remarks (Remark 2, p. 88) that, given its inequality, its theorem would then apply to the construction of OpenAI if the boundary conditions, couplings and observables match, which it did not check. Here it is done for the fields of the text, with the text's slab bounds.

These parts were written in separate documents, each with its own conditions on the renormalisation schedule. This paper puts them under one set of hypotheses (section 2), states the resulting theorem (section 3), outlines the proof (section 4), derives a rate for the prescribed arrays (section 5), and lists what every step rests on (section 6) and what is open (section 7).

*How to read it.* For the statement alone, read the rest of this section, Proposition 2.1 and section 3. The table in 2.1 is a checklist for readers of the text; all later sections use from it only that its conditions can hold together. File names are relative to the project folder; CHANGES.md, check_paper.py and the two referee reports are in the folder of this paper. In each file the final "Revision" section replaces earlier text.

### Setting and normalisation

G is compact, connected and simple, and G~ is its universal cover, which is compact. Lattice theories below are for G~, with a faithful unitary representation rho of dimension d_rho. The Wilson weight is exp(-b sum_p s(U_p)), with s(U) = 1 - Re tr rho(U)/d_rho and probability Haar measure [p.14]. The adjoint Casimir C_A is defined by -tr(ad Y ad Z) = C_A <Y,Z>, with <X,Y> = -tr(XY)/d_rho [p.14].

Spacings are a_0 = 1 and a_{m-1} = L_m a_m with L_m odd; s_m = log(1/a_m); the reference couplings are bh_m = bbar + b_1 s_m with b_1 = 11 C_A/(24 pi^2) [p.194-195]. **C_0 := 1/b_1 = 24 pi^2/(11 C_A)** is the asymptotic-freedom exponent: a physical length should grow like exp(C_0 b) lattice units.

*Value for every G.* Let h be the dual Coxeter number and T(rho) the index of rho, normalised to 1/2 for the defining representation of SU(N). Then C_A = h d_rho/T(rho) and b = d_rho/(T(rho) g^2), so C_0 b = 24 pi^2/(11 h g^2) for every G and rho.

| G~, rho | C_A | C_0 | (3/2) C_0 |
|---|---|---|---|
| SU(2), dim 2 (b = 4/g^2) | 8 | 2.692 | 4.038 |
| SU(3), dim 3 (b = 6/g^2) | 18 | 1.196 | 1.795 |
| SU(N), dim N | 2N^2 | 12 pi^2/(11 N^2) | 18 pi^2/(11 N^2) |
| Sp(n), dim 2n | 4n(n+1) | 6 pi^2/(11 n(n+1)) | 9 pi^2/(11 n(n+1)) |
| Spin(n), n >= 7, full spinor | 8(n-2) | 3 pi^2/(11(n-2)) | 9 pi^2/(22(n-2)) |
| G2, F4, E6, E7, E8, dim 7, 26, 27, 56, 248 | 28, 78, 108, 168, 248 | 0.769, 0.276, 0.199, 0.128, 0.087 | 1.154, 0.414, 0.299, 0.192, 0.130 |

*Periods and couplings.* Admitted periods are the multiples of 4 above one threshold [p.196]. For b near bbar, beta_N(R;b) is the unique bare coupling at spacing a_N whose period-R trajectory ends at b at unit scale; it exists for |b - bbar| < r_b, uniformly in N and R [Prop. 34.1, p.340]. The construction uses beta_N(R;bbar).

*Box numbers.* Z(n;w) is the partition function with time side n and transverse sides w = (w1,w2,w3).
- P(n) = 2 log Z(n;2n,2n,2n) - log Z(2n;2n,2n,2n), and D(n) = 16 log Z(n;n,n,n) - log Z(2n;2n,2n,2n). Bulk free energy cancels in both, and 0 <= P <= D. In both, one state dominates exactly when the number is small: if t_i is the share of the i-th transfer level in Z(n;2n,2n,2n), then e^(-P(n)) = sum_i t_i^2.
- S(n;w) = sum over i >= 2 of (lambda_i/lambda_1)^n, for the transfer eigenvalues lambda_1 > lambda_2 >= ...
- P_N(R_0;b) and D_N(R_0;b) are P(n) and D(n) at n = R_0/a_N and bare coupling beta_N(R_0;b).

### Names and words used below

*Documents.* TARGET: weak-target/TARGET.md. B_PROOF: continuum-transfer/B_PROOF.md; its Theorem B1 is step 4 of section 4, its Lemma P1 is the comparison of couplings in step 2, and its F1-F7 are the facts taken from the text (periods, dependence of the bare coupling on the period, transfer operator, slab operators, one-cell bound, limits at fixed period, reconstruction). TRANSFER: continuum-transfer/final/TRANSFER.md, a shorter version of step 4, not refereed. ML1: two-periods/ML1_PROOF.md (interactions at two periods). UNEQUAL: the same for unequal sides. ML2 and DERIVATIVE: in uniqueness/ (normalisation of the fields at two periods). TWO_CUTOFFS: two-cutoffs/TWO_CUTOFFS.md (two spacings). COVER: cover-groups/COVER.md (q levels, and other groups). (T_q) is the inequality of hypothesis (b) on one lattice. A "read-off" is a statement read from prose of the text.

*The construction in brief.* The text integrates out the lattice fields in steps. The step m -> m-1 replaces the lattice of spacing a_m by the one of spacing a_{m-1}. Level N, the *depth*, is the bare lattice, and level 0 is the unit lattice. At level m the density consists of one running coupling, *prescribed* kernels fixed in advance (a metric and arrays r_2, r_3, r_4), *regular* and *forced* terms, and a constant per site, the *scalar*. The sequence of couplings and terms is the *trajectory*.

*Words of the text.*
- A *label* is one term of the effective action, a function of the links in a finite set, its *support*; its *anchor* is a chosen site of the support, and its *constituents* are the terms it was built from. *Regular* terms sit in the exponent and are small; *forced* terms live where some plaquette is far from 1.
- The *cover* of a torus is Z^4; a small support has a unique *lift* to it. *Paths* are the lattice paths of the parallel transporters in a term; *ties* are choices between equally short paths. A *hull* is a box around a support, of radius a multiple of the localisation length r_m.
- A support at level m is *small* if its diameter is below kappa_m R/a_m, with kappa_m between 1/20 and 1/10 (ML1 2.3). A support that needs d balls of radius r_m to cover it carries a weight e^(a d); a is a *support exponent*.
- The *reset* moves the quadratic part of the new terms into the coupling. A *source* is a field insertion carried through the steps; one step costs it a factor p_m, the *source power*.
- varpi_m = exp((log log bh_m)^2) is the threshold factor: a plaquette is "large" beyond varpi_m bh_m^(-1/2) [p.195]. The *forest sum* expands the difference of two large-field sums (Theorem A).
- C_J, D_J are constants fixed before L. C_L, c_L, W_m (the Lipschitz constant of the scalar of one step) and Y_m (the bound imposed on r_2 [p.195]) are fixed after L; these are the *stage constants*. A *plateau* is a run of levels with the same smoothing index.

## 2. One set of hypotheses

### 2.1 The conditions

"Delay" means a lower bound on bh_{m-1}, met by a large bbar on the first plateau and by a longer previous plateau later. j is the smoothing index and J_m its value at level m. Letters that had two meanings in the sources are separated here:
- **r_m** = (log bh_m)^2 is the localisation length [p.195]; **zeta_m** = c_* bh_m^(1-e), with a small fixed e > 0, is the radius of the disk around the running coupling [p.217, 341]. The sources write r_m for both.
- B(q) is the shape bound in (b); the odd tile side of Theorem A, also called B there, is **T_0**. d is the weight of a field; the rate in Theorem A is **alpha**.

Harmless double uses remain: K is a depth, a constant, or the number K(q); S is a condition or the tail S(n;w); r_b is the radius of Prop. 34.1, and r_2, r_3, r_4 are the arrays. In section 5, M is a ratio of spacings and not the box side, P_3 and P_4 are jets and not box numbers, and the index q of r_q is not a number of levels.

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
| (s2) | L(j) >= max(C*_j, C_step(j), D_j)^(2/eta_j), with eta_j -> 0. These constants precede L: contraction after reset, array recursion, differentiated array recursion | exponent up to 2 in Theorem A; section 5 | lower bound on L(j) |
| (s3) | each post-L error of a step <= L_m^-2; L_m^4 <= bh_m^(1/8); kinetic bound aa_m <= 1/20; stage constants, with the loop bound Y_m of section 5 among them, <= bh_m^nu, nu <= 1/100 | Theorem A; section 5 | delay |
| (s4) | J_0 >= 5, Taylor order >= 3, derivative order k >= 7, support exponent a_in >= 4 | mirror sharpening; forest sum in Theorem A | orders |
| (s5) | varpi_0^2 >= C (log bbar)^45 | large fields in Theorem A | bbar |
| Per | 4 divides R, R >= 30, 20(2 C_L r_{m-1} + 1) a_{m-1} <= R for all m (shortest side, if sides differ) | all comparisons of periods | period threshold R_* |
| Win | eps(R_0) < r_b/2 and eps(R_0) <= bbar/8; tests are made for all b with abs(b - bbar) <= eps(R_0) | one threshold for all later periods | R_0 |
| Shapes | sides R_0 and 2R_0 in (a); jR_0 with j <= B(q) in (b); M a multiple of 4T_0, T_0 odd, T_0 >= C (log bbar)^9, in (c) | the tests; reflection tiling | R_0, or M |

In S34, aa_i = bh_i^(-1/10+nu) is the kinetic bound and bh_i grows linearly in log(1/a_i), so the sum converges because e + nu < 1/10, and it is small for large bbar. With the localisation length r_i in place of zeta_i it would diverge.

Here eps(R) = (20/17) U_0(R), with U_0(R) <= 3 sum_i i theta_i(R) and theta_i(R) <= K bh_i exp(-R e^{s_{i-1}}/(K bh_i)). So eps decreases, and is exponentially small in R. It bounds how far the unit-scale coupling moves when the period changes from R to any larger one at the same bare coupling (B_PROOF 5.2, ML1 section 8).

### 2.2 No clash

**Proposition 2.1.** There are one schedule, one value bbar and one trajectory (bare couplings beta_N(R;bbar) for all N and admitted R) for which all conditions of 2.1 hold together, those on fields of weight d at all levels above a reference level m_d.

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
- *Families.* The schedule comes before the family. For S', which is a list of inequalities with a constant, the finitely many low levels are absorbed in K_d. For S'' this is not possible: where a step hypothesis fails there is no bound to absorb. Instead, given d, let m_d be a level such that for all m > m_d: (i) J_{m-1} >= d + 3, so the requirements for weight d are in force; (ii) (C_d r_{m-1} + diam Y_d) a_{m-1} <= R_*/80, with C_d r_{m-1} the hull radius and Y_d the stencil of the family (C_d may contain constants fixed after L; S' bounds them). Such a level exists: J_m is nondecreasing and tends to infinity, and by S' and bh_m <= 2 bh_{m-1} the left side of (ii) is at most a constant times (1 + bh_{m-1}^2) e^(-s_{m-1}), which tends to 0. By (ii) the source hulls and the stencil are small, in the sense defined in section 1, at every admitted R >= R_*. The source recursion is used only at the steps m > m_d (ML2 (1.4), (4.1)), so S'' is needed only there. The text has the same rule: weight d is included "once J >= d + 3 and its stencil, support, projection, and H requirements are available", with one reference level [p.400]. **This point affects only the uniqueness across periods (step 5 of section 4).** Nothing in the gap statement depends on it.
- *Rules.* Point inversion is central in the group of signed permutations, so the mirror average commutes with S_H, and both preserve translation covariance. A merged label is small, or nonwrapping, only if both halves are, so the locality arguments of ML1 and UNEQUAL are unchanged.

The text allows finitely many extra requirements at each index and keeps earlier ones [p.194-196, 211-212, 215, 400-402]. Steps 1 to 7 are such a list. Lemma 16.2 and Prop. 34.1 then give the trajectory. QED

The text permits this schedule but does not assert it. No independence of the schedule or of bbar is proved.

### 2.3 Mismatches found while joining the parts, and their repair

1. *Test (a) and uniqueness.* The uniqueness proof asks for D < 2^-13, which (a) gives only on the larger box 2^10 R_0, and the window of couplings of that box can leave the tested window. Repair: only the couplings beta_N(R;bbar), R >= R_0, are used, and these lie in the window at R_0 (section 4, step 3).
2. *Gap constant.* The 1/46 theorem (Theorem 3.0) speaks of cubes 2^k R_0 only. Lemma 3.1 gives the constant for every admitted period R >= 2^11 R_0. This is enough, because only R -> infinity is used.
3. *Order of constants.* With one fixed eta in (s2) the schedule would depend on the exponent wanted; with eta_j -> 0 one schedule serves every exponent below 2 (two-cutoffs/referee1, section 5). The constant C*_j must be taken after the exponents of S'' are raised, as in steps 1 to 3 (uniqueness/derivative/referee1, point 5).
4. *"Length bound".* Hypothesis (c) is about the full trace on a torus. A bound on lambda_2/lambda_1 alone, or a gap on the infinite lattice, does not imply it by the arguments given here. An abstract example with positive operators and a trace symmetric in the sides has lambda_2/lambda_1 = e^(-1/X) on every box and still D(n) >= 32 log 2 for sides n from X up to about b X^4 (referee1/REPORT.md, section 4). It is not a statement about the Wilson theory.

## 3. The theorem

Fix the schedule and trajectory of Proposition 2.1.

**(a)** For one admitted R_0 with eps(R_0) < r_b/2 and eps(R_0) <= bbar/8 (condition Win):

    limsup_{N -> infinity}  max over |b - bbar| <= eps(R_0) of  P_N(R_0;b)  <  1/46.

In words: on this window of couplings and for all large N, the ratio Z((2R_0)^4)/Z(R_0,(2R_0)^3)^2 stays above a number larger than e^(-1/46) = 0.9785. The same bound with D_N in place of P_N is enough, since P <= D.

**(b)** For one q >= 1 and one such R_0, put rho_N(j;w;b) = Z(jR_0; wR_0)/Z(R_0; wR_0)^j at bare coupling beta_N(R_0;b), and

    X_q = limsup_{N -> infinity}  max over |b - bbar| <= eps(R_0) and w in {1,...,B(q)}^3 of
          (1/(q+1)!) sum_{pi in S_{q+1}} sgn(pi) prod_{cycles c of pi} rho_N(|c|;w;b).

Require X_q < tau_q := (2q)^-(q+1) A(q)^-6. Here B(q) = max(q + K(q) - 1, 8q), A(q) = 3 * 9^B(q) (2q(q+1))^(q+1), and K(q) is the number of monomials prod_c y_{j(c)}(c), where c runs over the parts of a partition of q+1 and 1 <= j(c) <= q: K(1), K(2), K(3) = 2, 10, 51. (For q = 1 the two monomials are y_1(2) and y_1(1)^2.) In words: at most q transfer levels matter on these boxes.

**(c)** For the Wilson theory of G~ there are b_*, C, p and a function X(b) with D_b(n) <= C (1+b)^p n^p exp(-n/X(b)) for all b >= b_* and all n, and

    limsup_{b -> infinity}  log X(b)/b  <  (3/2) C_0 = 36 pi^2/(11 C_A).

For SU(2) this holds if X(b) <= C exp(sigma b) with sigma < 4.038; asymptotic freedom predicts 2.692. It suffices to bound torus traces, because D_b(n) <= 30 max of S(n;w) over w in {n,2n}^3.

*Source of (a).* With 1/4097 in place of 1/46 this inequality is the "one-cube datum" of the preprint, asked there at every large period at the coupling of that period, and here at one period on a window of couplings. By our floating-point reading, later steps of the preprint would accept about 1/247 on this box.

**Main Theorem (conditional).** Let G be compact, connected and simple.

*If (a) or (c) holds,* then as R -> infinity through all admitted periods the correlations at bbar converge to one theory on R^4. It has a unique vacuum and one phase. For some m > 0 its Hamiltonian spectrum lies in {0} u [m, infinity), its joint spectrum lies in {0} u {p^2 >= m^2, p^0 > 0}, and truncated correlations of separated clusters decay like e^(-m|x|) in every Euclidean direction. Its mass is finite.
- Under (a): m >= 0.0109/R_0. If moreover limsup_N of the maximum of D_N over the window is < 2^-13: m >= (log 2)/R_0.
- Under (c): m >= (log 2)/M for some finite period M, which is not explicit.

*If (b) holds,* then every limit theory extracted along periods 2^k R_0 is a mixture of at most q^2 phases. Each phase has a unique vacuum and a gap m >= log(tau_q/X_q)/(q R_0). Independence of the sequence of periods is not claimed for q >= 2.

In each case the theory (each phase, under (b)) satisfies, for G, the conditions of Jaffe and Witten on R^4 in the reading of COVER 1.2, with non-triviality in the sense of the text: no field class is lost in a phase [p.23], and the identifications with free fields named in its Propositions 92.1 and 93.1 are excluded [p.750, 754]. The text does not claim to exclude every generalised free field [p.750]. In this reading G enters only through its local invariant polynomials and its perturbative data.

*What is earlier.* Given the test at every large period, the gap, the unique vacuum and the single phase are Theorems 14 and 15 of the preprint, for every compact simple group; at its stricter threshold the rate is better, 0.677/T for box size T. Different here, which is not a claim of novelty: the threshold 1/46, one period on a window, convergence through all admitted periods, the q-level test, and (c).

Units: R_0 is measured in a_0 = 1, the scale at which the inverse coupling is bbar. Hypothesis (c) implies (a). Constants R_*, r_b, eps(.), M come from "sufficiently large" choices in the text and have no numerical values. The numbers tau_q are about 10^-56 and 10^-116 for q = 1 and 2, so (b) is a target for a proof, not for a computer.

**Theorem 3.0 (one box; TARGET Theorem 2; the 1/46 theorem).** Fix one bare coupling b >= 0. Let s = S(L;(2L)^3) <= 1/90; this holds, with s <= 0.01099, if P(L) <= 1/46. Then for all k >= 0

    S(2^k L; (2^(k+1) L)^3)  <=  (90 s)^(2^k) / 90.

Hence lambda_2/lambda_1 <= (90 s)^(1/L) on every transverse cube (2^(k+1) L)^3, and under P(L) <= 1/46 this is below e^(-0.0109/L).

Only two facts about the theory are used: Z(n;w) = sum_i lambda_i(w)^n with lambda_i >= 0, and Z depends only on the set of its four sides. The proof is step 1 of section 4. With other constants it is Theorems 11 and 12 of the preprint.

**Lemma 3.1 (joining the thresholds; written for this paper; one internal referee).** At one bare coupling let P(L) <= 1/46, L_k = 2^k L, gamma = 0.01095. Then for k >= 10: D(L_k) <= 1.21 e^(-gamma 2^k) < 2^-13, and for all integer w in [L_k, 4L_k]^3

    -log(lambda_2/lambda_1)(w)  >=  gamma/L - log(2401)/L_k.

*Proof.* Theorem 3.0 gives s = S(L;(2L)^3) <= 0.01099 and S(L_k;(2L_k)^3) <= (90 s)^(2^k)/90, where 90 s <= 0.9891 <= e^-gamma. Since P <= 2S, P(L_k) <= e^(-gamma 2^k)/45, which is <= 1/108 for k >= 7. Proposition A(i) of B_PROOF, D(2r) <= 2431 P(r)^2 if P(r) <= 1/108, gives D(L_k) <= (2431/2025) e^(-gamma 2^k) for k >= 8. For k >= 10 this is at most 1.7e-5, below 2^-13 and 1/6912. Then Proposition A(iii) gives S(L_k;w) <= 2000 D(L_k) <= 2401 e^(-gamma 2^k), and (lambda_2/lambda_1)^(L_k) <= S(L_k;w). QED

*Range of periods.* With L = R_0/a_N the lemma bounds the gap on the cubic torus of period R if some k >= 10 has 2^k R_0 in [R/4, R/2]. This is so for every admitted R >= 2^11 R_0, and it is not claimed for smaller R. As R -> infinity the bound tends to gamma/R_0 >= 0.0109/R_0.

A statement of this kind (one box controls all larger boxes and nearby shapes, with a rate) is Theorem 12 of the preprint, at threshold 1/4097.

**Remark 3.2 (the limits exist).** By UNEQUAL Theorem V and B_PROOF Theorem B2 the box numbers in (a) and (b) converge along the full sequence, uniformly on the window, to continuous functions of b. So each limsup is a limit, and (a) and (b) are each one inequality in the continuum. The Main Theorem does not use this. The existence of the limits needs three more prose inputs (6.4, items 8 to 10).

**Remark 3.3 (one-torus test; information/INFORMATION.md, Theorem 1 with Revision 1; one internal referee; its use in place of (a): referee2/REPORT.md, section 5).** Let n be even, and at one bare coupling let J be the joint law of all spatial links on two opposite time slices (distance n/2) of the torus n x (2n)^3, nu its marginal, and tv(n) the total variation distance between J and nu x nu. **If tv(n) <= 1/200, then S(n;(2n)^3) <= 0.01008 < 1/90,** and Theorem 3.0 gives a gap on all cubes 2^(k+1) n. Reason: J has density K^2/Z, with K >= 0 the kernel of the (n/2)-th power of the transfer operator, so its overlap (the integral of the square root of the product of densities) with any product law q x q is at most (1+S)^(-1/2); it is at least 1 - tv(n). The proof of Lemma 3.1 uses P(L) only through S(L;(2L)^3) <= 0.01099, so "limsup_N of the maximum of tv over the window is below 1/200, at n = R_0/a_N" can replace the inequality in (a), with the same conclusions.

This is not a weaker condition: conversely tv(n) <= (3 log(1+S))^(1/2), so the two tests agree up to constants and further doublings. A spectral gap alone is not known to imply either. The preprint has related forms (Proposition 123, Theorem 63).

## 4. Outline of the proof

**Step 1. One box controls all larger boxes** (B_PROOF section 2; TARGET 2.1; COVER 5.1-5.4). For q = 1 this is Theorems 11 and 12 of the preprint with another constant, and the method of the O(4) manuscript. Let F(a,b) = log Z with time side a and one transverse side b. Reading the box with either side as time expresses the change of P under enlarging a side by quantities already small, with constant 4 per side. Doubling the time side squares the tail S. In four dimensions three transverse sides are enlarged: the cost 4^3 is beaten by the square once P <= 1/46. For q levels the tail S is replaced by the elementary symmetric function e_{q+1} of the eigenvalues, and extrapolation in a side by a K(q)-term recurrence, with a bound independent of how close the levels are.

**Step 2. One bare coupling at two periods** (ML1; B_PROOF 5.2). This is the main technical input.

> **Proposition 4.1 (two periods; ML1 (a), (b), (d) and B_PROOF P1).** Let R <= R' be admitted periods with eps(R) < r_b/2 and eps(R) <= bbar/8. Run both periods from one bare coupling at the same depth N, one of them with end point within r_b/2 of bbar. Let d_m be the difference of the two running couplings at level m, and Delta_m the normalised difference of the terms with small support. Then d_N = Delta_N = 0,
>
>     Delta_{m-1} <= Delta_m/3 + d_m/(4 zeta_m) + theta_m(R),
>     d_{m-1}     <= d_m + (4 aa_m/3) Delta_m + (aa_m/zeta_m) d_m + theta_m(R),
>
> so d_m <= eps(R) for all m, and both trajectories exist down to unit scale. The bound does not depend on N or R'.

Here zeta_m, aa_m, theta_m and eps are as in 2.1. *Reason.* One blocking step integrates only massive fluctuations, so a term whose support has small diameter is the same function at every period (6.4, item 7a). Only a few quantities per step are sums over all translates. The low-order jets are made of short terms and are the same at every period. The others are the shift of the coupling and two parts of the scalar. In them the long supports cost exp(-c R/(r_{m-1} a_{m-1})), r_{m-1} the localisation length, and the determinant costs exp(-c R/a_{m-1}). The coupling is not contracted, but its errors are summable. Only cubes are used.

*The limits of Remark 3.2* need more. The blocking step is exact, so Z(R) = exp(R^4 v_0(R)) Zhat(R), with v_0 = sum_m a_{m-1}^-4 w_m, and the constants w_m depend on the period; the text says nothing about their size. By ML1 (c) the sum of a_{m-1}^-4 |w_m(R) - w_m(R')| converges. For unequal sides see UNEQUAL.

**Step 3. The test at R_0 serves every later period.** By P1, for R >= R_0 we have beta_N(R;bbar) = beta_N(R_0;b') with |b' - bbar| <= eps(R_0). So b' is in the window, whatever N and R are. By the limsup form of (a) or (b) there is one N_0 such that for all N >= N_0 and all b in the window the lattice test holds at side R_0/a_N at the coupling beta_N(R_0;b). Hence it holds at beta_N(R;bbar) for all N >= N_0 and all admitted R >= R_0. No limit in N of a box number is used. Under (a), Lemma 3.1 upgrades the test to D < 2^-13 at 2^10 R_0, at the *same* couplings.

**Step 4. Passage to the fields** (B_PROOF section 3). Given the test at every large period, this conclusion is Theorems 14 and 15 of the preprint, whose argument uses no bounds on the fields; that it might apply to this construction is its Remark 2 (p. 88). Here the fields are those of the text, and the argument is another one. Take transverse sides R/a_N, R >= 2^11 R_0, and k with 2^k R_0 in [R/4, R/2]. By Lemma 3.1 the lattice gap divided by a_N is at least gamma/R_0 - log(2401)/(2^k R_0), uniformly in N >= N_0. The renormalised fields are unbounded, so one uses the text's slab operators, whose norms, for a field averaged over a cell of side a_m, are bounded uniformly in N and R [p.262, 266]. This gives |omega(AB) - omega(A)omega(B)| <= C(A) C(B) (e^(-m_R t) + error_R), with m_R -> gamma/R_0 and error_R -> 0. Let N -> infinity, then R -> infinity. The vectors made from local fields are dense, so the spectrum has no part in (0,m) and the vacuum is unique. The remaining spectral statements follow from the text's reconstruction [p.376-389].

*A shorter version, not refereed* (TRANSFER). It follows the method of the preprint (its Lemmas 12 and 14): the constants C(A), C(B) are replaced by correlations at separated points. It uses fewer facts about the construction. For the gap and the unique vacuum these are the set-up, the convergence of correlations at distinct points [p.18, 22] and the exact symmetries of the lattice fields. No bound on unbounded fields is used directly, but the text's own proof of that convergence uses such bounds.

For q levels the test enters step 4 directly, without Lemma 3.1, and Lorentz invariance does the last step: a mass below m would give infinitely many momenta below m, but at most q^2 are possible (COVER 5.5).

**Step 5. One limit for all periods, q = 1** (ML2; DERIVATIVE). The normalisation of the fields at two periods, at one bare coupling, differs by theta_src(R) -> 0. The coordinate map expands by powers of 1/a_m, but all differences are exponentially small in R/a_m and win. The step uses the derivative of one source step in the coupling, which is derived from the text's bounds at real couplings, at levels above m_d. The step also uses the text's slab bounds. Together with step 4 and continuity of the fixed-period correlations in the target, the correlations are Cauchy in R. The proof of ML2 Theorem 3 uses its hypothesis only to obtain "D <= eta < 2^-13 at the couplings beta_N(R;bbar)", which step 3 provides at 2^10 R_0.

**Step 6. From (c) to (a)** (TWO_CUTOFFS). *Theorem A:* for every alpha < 2 and N >= K >= K_1, all b with |b - bbar| <= eps(M), and M a multiple of 4T_0 with M >= C s_K and C M^4 a_K^alpha <= 1,

    |D_N(M;b) - D_K(M;b)| <= C M^4 a_K^alpha.

Both depths are run from their bare ends to the *same* coupling at unit scale, so only differences of data enter, and these contract by about L_m^-2 per step. The loss is linear in the volume M^4, because signed large-field sums are compared after integration, with reflection positivity and a gauge-field filling lemma that needs G~ simply connected. Now let X(b) <= exp((3/2 - delta) C_0 b), and take M close to a_K^-z with z < 1/2 close to 1/2. The bare coupling is (1+o(1)) s_K/C_0 [p.197], so the lattice side M/a_K = a_K^-(1+z) exceeds X by a positive power of a_K^-1. Hence D_K(M;b) -> 0 on the whole window while M^4 a_K^alpha -> 0. Fix one such K with D_K(M;b) + C M^4 a_K^alpha <= 2^-14: then D_N(M;b) <= 2^-14 for all N >= K on the window, which is (a) with R_0 = M in the limsup form, with D < 2^-13. The bound (c) is used only at this K, on one short interval of couplings. The per-site constants of the two depths are never compared: they cancel inside each D up to e^(-cM), by the bounds ML1 (c), (c'). With the contraction exactly as printed in the text, 3/2 becomes 5/4.

**Step 7. From G~ to G** (COVER 1-3). Gauge transformations and bundles on R^4 lift to the cover, and the invariant polynomials are the same, so a theory for G~ is a theory for G in the reading above. We do not prove that the lattice theory with G-valued links has the same limit. The preprint applies its test to every compact simple group directly (Proposition 29, Theorem 15).

## 5. A rate for the prescribed arrays

Lemma 1 of TWO_CUTOFFS used a rate at which the prescribed data of depth K approach those of depth N. The text proves convergence, by normal families, without a rate for the arrays [Prop. 18.2, p.204-206]. We now derive a rate from formulas displayed in the text. This replaces one input of Theorem A that the text does not display ("read-off 2" of TWO_CUTOFFS, a rate) by a weaker one: that the displayed formulas are the whole step map (6.4, item 7b). Others remain (6.4, items 1 to 5, 7 and 7a).

Let N >= K >= m, let x_m = a_K/a_m, and let Delta denote the difference between depths N and K, extending arrays by zero to a common label list. The prescribed data in the density are the metric (through its kernel ell) and the path arrays r_2, r_3, r_4. C_J denotes constants fixed before L. In this section M is the ratio of a_m to the bare spacing, not the box side.

*Symbols of the text.* In Lemma 5.1, p is the momentum at level m, G_i the covariance of the potential in direction i, s(p) = M^2 Delta(p/M) the lattice symbol of -Laplace at the bare spacing, a_i/s the part of the zero alias and R_i the rest [(8.10), p.54]; h and H are given by (8.11), (8.13); H~ is H modified as in (17.2) [p.198], ell the kernel of (H~ - c_d I)^(1/2) [Remark 17.2, p.200], and K_kin = d_1^* H d_1 is the precision of the potential. f_i is the product of the box and line filters, B_M the box filter [p.198]. In Prop. 5.2, P_3 and P_4 are the cubic and quartic jets of the one-step action, f the covector of its cubic jet and Q_0 its gauge-completed Hessian [p.84-86].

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

**Proposition 5.2 (rate).** Under (s2) and (s3), for every eta in (0,1/4] and q = 2, 3, 4, in the working path norm (9.2),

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

*Status.* Two internal AI referees for Lemma 5.1 (ii); one for the rest. The result is relative to the displayed formulas cited and to item 7b of 6.4. *Checks* (floating point, no proof): check_paper.py, part C, for formula (8.15) in dimension four with L = 3, J = 4, at five momenta: the change of A_0 when one level is added falls by 9.0 to 9.2 per level at the last depth, as x_m^2 predicts. referee1/check_ref1.py finds 9.0 for the metric, and only about 3 when the phase is not cancelled. The array recursion was not tested numerically.

## 6. What each step rests on

### 6.1 Dependency graph

An arrow means "is used for". "Text" is the published construction; numbers in brackets are the prose items of 6.4.

    trace formula ------------------> doubling, 1/46 test ----------> Lemma 3.1
    trace formula ------------------> q-level test (T_q)
    text: one blocking step [1,2,3,7,7a] --------------------------> ML1 (a),(b),(d)
    ML1 (a),(b),(d) + text: Prop. 34.1 ----------------------------> P1 (one bare coupling, two periods)

    (a) + P1 + Lemma 3.1 ------------------------------------------> test and gap at every period R >= 2^11 R_0
    (b) + P1 + q-level test ---------------------------------------> q-level test at every period 2^k R_0
    either of these + text: F1-F7 (slab bounds, reconstruction) ---> step 4: gap

    text: one source step [6,7a,7c] + ML1 + P1 -------------------> normalisation comparison, coupling derivative
    normalisation comparison + P1 + Lemma 3.1 + step 4 ------------> one limit for all periods (q = 1)

    text: recursions p.86-109 [7b] -------------------------------> section 5 (rate)
    section 5 + P1 + ML1 (c),(c') bounds + mirror average [4,5]
      + text: reflection positivity p.260-261, block kernel p.340 -> Theorem A (two cutoffs)
    (c) + Theorem A -----------------------------------------------> (a) at R_0 = M

    step 4 for G~ + theorems of Weyl and Peter-Weyl ---------------> the same for G
    ML1 (c),(c') + unequal sides [8,9,10] -------------------------> limits of box numbers (Remark 3.2 only)

### 6.2 Grades

"Own Lean": proved in our own proof files, with only the axioms propext, Classical.choice and Quot.sound. "Own" does not mean a new theorem: the one-box statements are, with other constants, Theorems 11 and 12 of the preprint. "Release": a theorem in the published Lean release of the construction. "Displayed": a displayed statement of the text. "Paper": our written proof. Numbers after "prose" are items of 6.4.

| Step | Grade | Remarks |
|---|---|---|
| Z = sum of x_i^T for any sides; test P <= 1/46 on one box gives the ratio bound of Theorem 3.0 and tail bounds; q-level test | own Lean, for the Wilson partition function itself (step-a/final) | exact content and limits: next paragraph |
| Theorem 3.0 in the form printed; the q-level test with the constants of (b) | paper | one internal referee each; prior form for q = 1: preprint, Theorems 11, 12 |
| All shapes, Prop. A(iii); Lemma 3.1 | paper | one internal referee each; prior form: preprint, Theorem 12 |
| Remark 3.3 (one torus) | paper | one internal referee for each part |
| Transfer operator, slab bound, one-cell bound (cubes); full limits at fixed period; reconstruction in every phase | release and displayed (F3-F7) | caveats in 6.3 |
| Every multiple of 4 above the threshold is admitted | displayed [p.196] | the release exports a weaker statement; needed for periods 2^k R_0 |
| Unique calibration, analytic in the target, uniform radius | displayed (Prop. 34.1); release, on an internal family | |
| Step 4 from a gap and trace bound on cubic tori | paper | B_PROOF, one internal referee; inputs all in the release, plus textbook operator theory; prior form: preprint, Theorems 14, 15; shorter version TRANSFER, not refereed |
| ML1, P1 (Prop. 4.1), P2 | paper; displayed inputs, prose items 1, 2, 3, 7, 7a | no statement in the release compares one full step at two periods or gives the recursion of v |
| Limits of box numbers, unequal sides | paper; also prose items 8, 9, 10 | not used for the Main Theorem |
| Uniqueness for q = 1 | paper; displayed inputs, ML1, prose items 1, 2, 3, 6, 7, 7a, 7c | |
| Theorem A | paper; displayed inputs, ML1, section 5, prose items 1 to 5, 7, 7a, 7b | filling lemma is our own |
| Cover | paper; classical theorems of Weyl and Peter-Weyl | depends on our reading of the problem |

*What our Lean files prove (step-a/final/README.md; state of 22 December 2026).* The log check_all.log ends with RESULT OK: all 11 files compile from a clean folder, and the 11 final theorems use only the three axioms above. The setting is a compact second countable group, a continuous unitary representation, one coupling b >= 0 and finite periodic boxes; Z is written as an integral over the link variables, and SU(N) and SU(2) are instances.
- The statements are about *weights*: the unique decreasing sequence x_i >= 0 with finite sum and Z(T;w) = sum_i x_i^T for all T >= 1. The transfer operator is not named in Lean. That the nonzero x_i are its nonzero eigenvalues is a short paper argument (step-a/referee-definitions, M3).
- If P(L) <= 1/46 at one L >= 1, then x_i <= e^(-0.0109/L) x_1 for all i >= 2, on the transverse cubes of side 2^(k+1) L and on all transverse boxes with sides at least 2L and within a factor 2 of each other. The sum over i >= 2 of (x_i/x_1)^T is at most 0.9891^(2^k)/90 on these cubes for T >= 2^k L, and at most 0.9891^(2^(k+1)) for sides between 2^(k+1) L and 2^(k+3) L and T >= 2^(k+1) L. The bound D(L) <= 1/46 implies the test.
- The q-level theorem (at most q weights lie above an explicit bound) has larger constants than (b): shapes up to q + (q+1)^(q+1) - 1 (28 for q = 2, not 16), and a larger A.

*Limits.* That the test itself holds is proved there only for b <= 1/8832, at L = 1, deep in strong coupling. No independent referee has yet read YMFinal.lean and Shapes.lean, and no human has read any of our Lean files; the definitions of the earlier files were compared with the Wilson measure of the text by one internal AI referee (step-a/referee-definitions). Nothing about infinite volume, about a coupling that changes with the size, or about the continuum is in Lean.

### 6.3 Caveats on the published Lean release

We read it and did not build it. Most facts used are internal theorems of the release, not part of the statement its comparator checks. The shipped October file that defines the Wightman axioms has a different hash from the one in the release's own verification log. For the November version we did not trace how its family of measures is built (LEAN_MAP sections 0 and 5; sources/FINDINGS.md section 7).

### 6.4 Dependencies that rest on prose only

These are used but not displayed as statements in the text; internal referees accepted them by reading.

*Used for the Main Theorem.*
1. **Complex disk for the vacuum step.** The final bounds are displayed [p.215], but their proof [p.212-217] is prose. In particular the rooted bound on the constants F_i(1) before their removal is displayed only for real inputs [(15.6), p.185]. Used in ML1, hence in (a), (b), (c).
2. **Reset with a free number** in place of the kinetic shift, |eps| <= 1 [p.187-189]. Used in ML1.
3. **Supports only grow:** each output label contains the supports of all its constituents, except in the listed translation sums [p.136, 141, 145-147, 157, 160, 187]. Used in ML1, for unequal sides, and for sources.
4. **Reset with a small quadratic perturbation** that vanishes at zero momentum, in place of the kinetic shift [p.160, 187-188]. Used in TWO_CUTOFFS Lemma 2 only, hence only for (c).
5. **Mirror average.** Theorem 7.1 and the contraction survive when each family is replaced by its average over point inversion (read-off 6 of TWO_CUTOFFS). The text uses such averages itself [p.143, 186, 190] but does not state this. Used only for (c), for the exponent 3/2; without it 5/4.
6. **Sources:** partial sums over output labels obey the same bounds [p.231, 238, 245]; constants are uniform for targets near bbar [p.341-342, 345]. Used only for independence of the periods.
7. **The schedule** of Proposition 2.1 is permitted by the text's wording and not asserted there.

    7a. **Locality of a step.** The coefficient of a term with a small support is computed inside that support by rules fixed once on Z^4, so it is the same function at every period. We obtained this by going through the operations of one step one by one (ML1 3.1; for sources ML2 2.1). The text says it for single operations (for example [p.146, 180]); that the list is complete is our reading. Used in ML1, hence in (a), (b), (c), and for sources.

    7b. **The array recursion.** That every step map of the arrays is given by the displayed formulas (9.22), (9.36), (9.47) and fixed linear maps is our reading of p.86-109 (section 5). Used only for (c).

    7c. **Where the coupling enters.** The formulas of one source step are displayed; that the table in DERIVATIVE, section 2, contains every place where the coupling enters is our reading. Used only for independence of the periods.

*Used only for the existence of the limits in Remark 3.2.*

8. **One step on boxes with unequal sides,** with averages over signed permutations (S_H). The text states its estimates for cubes. That they hold with the shortest side was checked by reading [p.50-51, 110-128, 133-193, 341].
9. **Convergence of the scalar.** The per-site constant w_m, on fixed inputs, converges as N -> infinity. The text states Lemma 18.4 only for the other data and excludes the scalar from its statements [p.210, 212]. The argument is in its prose: componentwise convergence, with "constant or affine extractions and their clover resets" [p.209], one majorant "including the translation sums" [p.210], "scalar and kinetic terms" [p.216].
10. **Startup on the coupling disk, on unequal boxes** [p.341]. Used for continuity in b (UNEQUAL Revision 1, R2).

So, with the limsup form of section 3, the gap under (a) or (b) uses items 1, 2, 3, 7 and 7a; uniqueness across periods adds items 6 and 7c; and (c) adds items 4, 5 and 7b and the bounds ML1 (c), (c'), but not item 9. If (a) were stated with a limit of D_N, item 9 would be added; with a limit of P_N, items 8 to 10. For the gap, none of these items is needed if the lattice test is proved directly at the couplings beta_N(R;bbar) for all large R; that is also the form of the preprint's hypothesis.

## 7. What is open

1. **The inequality.** (a), (b) and (c) are open for every G. This is the whole difficulty of the mass gap, and we have no method. The preprint also leaves its inequality open at weak coupling.
2. **A ladder with room (open problem; one internal referee, prior-art/referee1/REPORT.md, section 2).** Take SU(2) and the Wilson action, and put E(n;b) = log(1 + S(n;(2n)^3)) at bare coupling b and n_j = 1012 * 2^j.

   *Problem.* Find kappa > 1/4.03 and c_0 such that every large b has a chain: an integer k <= (b - 1/3)/(kappa log 2) + c_0, couplings b_k = b, b_{k-1}, ..., b_0 with b_0 in [0,1/3], and eps_j >= 0 with sum eps_j <= 1.6e-4, such that for j = 1, ..., k

       E(n_j; b_j)  <=  E(n_{j-1}; b_{j-1}) + eps_j.

   *What it would give.* Add the k inequalities. Theorem 57 of the preprint bounds E(1012;b_0) by 3.49e-5 (taken as stated), so E(n_k;b) <= 1.95e-4, below the fixed point 1/4160 of its Theorem 13. The result is (c), full trace included, with a length of at most C exp(b/kappa), 1/kappa < 4.03 < 4.038; hence, through step 6, (a) for SU(2).

   *Margin.* Only the mean drop of the coupling per doubling counts. It must be at least 0.172; the one-loop value is 0.2575. The lag behind one-loop running may grow linearly, up to one third of it.

   *What is earlier.* The ladder is the preprint's. Its Definition 19 (p. 238) asks for 0.2575 at every doubling; its Definition 21 (p. 241) allows a bounded total lag, and on a bounded window of couplings it asks only for some positive drop (p. 242). Only the linearly growing lag is added here, and it can be used only because of the margin 3/2 of (c).

   *Limits.* This is not a weaker hypothesis than (c): with only the end points kept it is equivalent to (c), and as a ladder it asks for comparisons at couplings from large b down to 1/3. It implies a lattice gap at every b_j. No such chain exists at large b for Z_2 or for U(1), so a proof must use the nonabelian group. We have no method.

   *Present status* (ladder/LADDER.md with its Revision 1; one internal referee; relative to the text and to step 6).
   - *Weak coupling.* On boxes that are small in physical units the comparison is proved for D only, not for P, and at a fixed reference coupling only for finitely many N. It is not proved uniformly in the cutoff. No chain that ends at b_0 <= 1/3 contains such a box.
   - *Lower bound on the length.* Along the bare couplings of the construction, the least n with S(n;(2n)^3) <= 1/180 has limsup (log n)/b >= C_0 = 2.692. So the exponent allowed in (c) is at most a factor 3/2 above this lower bound.
   - *Upper and lower end.* No comparison is needed above a coupling b_K at which Theorem A applies. The first one, up to b = 0.3626, follows from statements of the preprint, taken as stated.
   - *What is open.* All comparisons between 0.3626 and b_K. With the schedule of TWO_CUTOFFS there are at least about 10^(2.5 x 10^9) of them, so a proof needs an argument uniform in b.
   - *One sufficient statement.* Let M be as in Theorem A, S the last size of the chain, and K such that M/a_K >= 2^11 S. For every b' in (1/3 - 0.172, b_K - 0.172] and every size n on the chains: P(n;b') <= 1/46 implies P(2n; b' + 0.172) <= 1/46. This gives (a) for SU(2). It is stronger than (c), not equivalent to it. The condition on K leaves almost no room with the drop 0.172 (0.19 percent); a drop of 0.18 leaves 4.9 percent.
3. *Constraints on any proof* (core/CORE.md, relative to standard inputs). A proof of (a) cannot be uniform over position-dependent couplings. It must distinguish theta = 0 from theta = pi, where D >= 4 log(4/3) at every even size (SU(2)); for q >= 2 this is not known to apply.
4. *The threshold 1/46.* With positivity and symmetry in the sides alone no threshold can exceed log 2, the value for two equal vacua; the preprint has the same limit (Remark 36). On wider boxes, (RT)^3 x T, its Theorem 67 reaches every number below log 2.
5. *Exponent 3/2.* The Wilson action has order a^2 errors, so 2 is the limit of the rate alpha for this route.
6. *Independence of the periods for q >= 2* needs one more uniform bound (ML2 7.5). Independence of the schedule and of bbar is not addressed.
7. *The construction itself:* its estimates are not checked by us. The exclusion of all generalised free fields is not addressed here (section 3).
8. *Next checks of this work:* an outside reading of step 4 and of ML1; the prose items 1 to 3, 7a and 7b; a reading of YMFinal.lean and Shapes.lean. With Lemmas 12 and 14 of the preprint step 4 needs no bound on unbounded fields (written out, with credit, in prior-art/referee1/REPORT.md, section 3, and in TRANSFER; the latter needs a referee). Uniqueness still uses the slab bounds.

## 8. Where the full proofs are

| Topic | File | Internal referee | Earlier in the preprint |
|---|---|---|---|
| Step 1 | continuum-transfer/B_PROOF.md 2; weak-target/TARGET.md 2.1; cover-groups/COVER.md 5; step-a/final/ (Lean) | one each; Lean: definitions of the earlier files only | Theorems 11, 12 (q = 1) |
| Step 2, Prop. 4.1; Remark 3.2 | two-periods/ML1_PROOF.md with 12; B_PROOF 5 with 10; two-periods/unequal/UNEQUAL.md | one each | |
| Steps 3, 4 | B_PROOF 3, 5.4; COVER 5.5; Lemma 3.1 here | one each | Theorems 12, 14, 15 (step 4, q = 1); Remark 2 |
| Step 4, shorter version | continuum-transfer/final/TRANSFER.md | none | Lemmas 12, 14, Theorems 14, 15 |
| Step 5 | uniqueness/ML2_PROOF.md; uniqueness/derivative/DERIVATIVE.md | one each | |
| Step 6 | two-cutoffs/TWO_CUTOFFS.md with its referee report (five repairs); section 5 here | one each | |
| Step 7 | COVER 1-3 | one | all compact simple groups, directly (Theorem 15) |
| Remark 3.3 | information/INFORMATION.md with Revision 1 | one | related forms (Prop. 123, Theorem 63) |
| Section 7, item 2 | prior-art/referee1/REPORT.md 2; status: ladder/LADDER.md | one each | Definitions 19, 21 |
| Lean release | lean-map/LEAN_MAP.md; sources/FINDINGS.md | none | |

Checks for this paper (floating point, no proofs): check_paper.py (constants of Lemma 3.1; C_A for 15 cases; the rate check of section 5, with dimension two as a planted failure), referee1/check_ref1.py and referee2/check_ref2.py, each with its log.
