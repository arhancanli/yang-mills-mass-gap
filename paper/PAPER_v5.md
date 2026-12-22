# A box criterion for a mass gap in a construction of four-dimensional Yang-Mills theory

Fifth version, 22 December 2026. Changes: CHANGES.md. Version 3 is kept as PAPER_v3.md for the record. Two proofs (Proposition 2.1 and section 5) and a list of words are in APPENDIX.md.

**Status, stated first.**
- **The mass gap is not proved here.** We prove an implication: one inequality about finite boxes gives the gap. The inequality is open, and we have no method for it.
- **No outside mathematician has checked this work.** The arguments were written with AI systems. "Refereed" below always means: read by one internal AI referee. What was not refereed is marked. Three internal AI referees read versions 1, 2 and 4, one each (referee1, referee2, referee3); version 5 applies the third report and has not been read again.
- Everything about the continuum is relative to OpenAI, "Continuum Yang-Mills theory", 15 November 2026 ("the text", cited [p.N]), which is not peer reviewed, as far as we know. Its theorems and estimates are taken as given and were not checked by us. An objection posted by J. L. Nielsen (PhilArchive NIETOA-3, November 2026) concerns the October 2026 Lean release, not the text. In our reading (sources/OBJECTION_NIELSEN.md) its substantial points are that uniqueness of the infinite-volume limit is not proved and that generalised free fields are not all excluded. On the first: under hypothesis (a) or (c) of section 3 the limit of the construction of the text does not depend on the sequence of periods, for one schedule and one bbar. The second is not addressed here.
- **Prior art.** D. Bhattacharjee, U. Bhattacharya, J. M. Lockwood, T. Romanov, I. J. Sessford and S. Singha Roy, "Proof of the Yang-Mills Mass Gap from a Finite-Volume Bound", preprints.org 202611.1282 v4, 8 December 2026, 448 pages, not peer reviewed ("the preprint"; theorem numbers are its own). It is earlier than this work. Its main theorem is stated for SU(2), but its test and the passage to the continuum are there for every compact simple group. It has: the test on the same quantity P as in our hypothesis (a), with threshold 1/4097; a gap on all larger boxes from one box that passes (Theorems 11, 12); and, if the test holds at every large period at the coupling used there, a continuum spectrum in {0} u [m, infinity), a unique vacuum and one phase (Theorems 14, 15). It assumes the continuum limit as a hypothesis and leaves its inequality open at weak coupling. **These parts are not new here.** Our comparison (prior-art/COMPARISON.md) is one reading of about a third of the preprint, so "we did not find it in the preprint" does not mean new. We make no claim of novelty for anything in this paper.

## 1. Introduction

The text constructs local fields on R^4 as limits of Wilson lattice measures. The lattice spacing goes to zero at a fixed period R, and then R goes to infinity along a subsequence. The text claims no mass gap, and no independence of the subsequence.

On a periodic box the partition function is, in each axis direction, the trace of a power of a positive transfer operator. If one state dominates that trace on one box, positivity and the freedom to choose the time axis force one state to dominate on all larger boxes, with a rate. That is a gap. This mechanism is in OpenAI's manuscript on sharp mass bounds for the two-dimensional O(4) model and, in four dimensions, in the preprint. Three things must then be supplied:

1. The bare coupling depends on the period. A test at one period must be carried to the couplings used at all later periods (step 2).
2. The test should be allowed on the lattice, with a rate that need not be sharp. This needs a comparison of two lattice spacings (step 6).
3. The lattice gap must pass to the renormalised fields (step 4). The preprint does this under an existence hypothesis (its Lemmas 12 and 14), and remarks (Remark 2, p. 88) that its theorem would then apply to the construction of OpenAI if the boundary conditions, couplings and observables match, which it did not check. We follow its method.

*Reading guide.* The statement: section 3. What is missing: sections 7 to 9. What each step rests on: section 6. Words of the text: APPENDIX.md, C. File names are relative to the project folder; in each file the final "Revision" section replaces earlier text.

**Setting.** G is compact, connected and simple, and G~ is its universal cover, which is compact. Lattice theories below are for G~, with a faithful unitary representation rho of dimension d_rho. The Wilson weight is exp(-b sum_p s(U_p)), s(U) = 1 - Re tr rho(U)/d_rho, with probability Haar measure [p.14]. The adjoint Casimir C_A is defined by -tr(ad Y ad Z) = C_A <Y,Z>, <X,Y> = -tr(XY)/d_rho. Spacings are a_0 = 1 and a_{m-1} = L_m a_m with L_m odd; s_m = log(1/a_m); reference couplings are bh_m = bbar + b_1 s_m with b_1 = 11 C_A/(24 pi^2) [p.194-195]. Level N is the bare lattice ("depth N"), level 0 the unit lattice.

**C_0 := 1/b_1 = 24 pi^2/(11 C_A)** is the asymptotic-freedom exponent: a physical length should grow like exp(C_0 b) lattice units. In terms of the dual Coxeter number h, C_0 b = 24 pi^2/(11 h g^2) for every G and rho.

| G~, rho | b | C_0 | (3/2) C_0 |
|---|---|---|---|
| SU(2), dim 2 | 4/g^2 | 2.692 | 4.038 |
| SU(3), dim 3 | 6/g^2 | 1.196 | 1.795 |
| SU(N), dim N | 2N/g^2 | 12 pi^2/(11 N^2) | 18 pi^2/(11 N^2) |

**Periods and couplings.** Admitted periods are the multiples of 4 above one threshold [p.196]. For b near bbar, beta_N(R;b) is the unique bare coupling at spacing a_N whose period-R trajectory ends at b at unit scale; it exists for |b - bbar| < r_b, uniformly in N and R [Prop. 34.1, p.340]. The construction uses beta_N(R;bbar).

**Box numbers.** Z(n;w) is the partition function with time side n and transverse sides w = (w1,w2,w3).
- P(n) = 2 log Z(n;2n,2n,2n) - log Z(2n;2n,2n,2n), and D(n) = 16 log Z(n;n,n,n) - log Z(2n;2n,2n,2n). Bulk free energy cancels in both, and 0 <= P <= D. If t_i is the share of the i-th transfer level in Z(n;2n,2n,2n), then e^(-P(n)) = sum_i t_i^2. So P is small exactly when one state dominates.
- S(n;w) = sum over i >= 2 of (lambda_i/lambda_1)^n, for the transfer eigenvalues lambda_1 > lambda_2 >= ...
- P_N(R_0;b), D_N(R_0;b) are P(n), D(n) at n = R_0/a_N and bare coupling beta_N(R_0;b).

## 2. The schedule

The text allows finitely many extra requirements at each step of its renormalisation schedule and keeps earlier ones [p.194-196, 211-212, 215, 400-402]. The component documents ask for requirements of five kinds, listed in Appendix A: **rules** for the choices inside a blocking step, made once on Z^4 for all periods and spacings and averaged over point inversion and signed coordinate permutations; **orders** of smoothing, Taylor expansion and differentiation; **lower bounds on the block ratios** L(j); **delays**, by which each constant fixed after L is at most a small power, or a multiple, of the running coupling; and **thresholds** for bbar and for the period, R >= R_*.

One quantity enters the statements. Let theta_m(R), m >= 1, be the error terms of Proposition 4.1. They are explicit sums of exponentials that decrease in R, fixed by the schedule, and theta_m(R) <= K' bh_m exp(-R e^(s_(m-1))/(K' bh_m)). With aa_m as in Proposition 4.1 put Theta_m(R) = sum_{j > m} theta_j(R) and

    U_0(R) = Theta_0(R) + (4/3) sum_{j >= 1} aa_j Theta_j(R)  <=  3 sum_{j >= 1} j theta_j(R),        eps(R) = (20/17) U_0(R).

So eps(R) decreases, exponentially in R. It bounds how far the unit-scale coupling moves when the period changes from R to any larger one at the same bare coupling. **Condition Win** on a period R_0: eps(R_0) < r_b/2 and eps(R_0) <= bbar/8.

**Proposition 2.1.** There are one schedule, one value bbar and one trajectory (bare couplings beta_N(R;bbar) for all N and admitted R) for which all conditions used below hold together.

*Idea.* In the order of choice, all conditions on L(j) at its own place are lower bounds. Conditions that bound L_m from above compare a fixed number with one that grows along the trajectory, so they are delays. The table of conditions and the proof are in Appendix A; two internal referees read the proof. The text permits this schedule but does not assert it.

## 3. The theorem

Fix the schedule and trajectory of Proposition 2.1.

**(a) One box.** For one admitted R_0 with condition Win:

    limsup_{N -> infinity}  max over |b - bbar| <= eps(R_0) of  P_N(R_0;b)  <  1/46.

In words: on this window of couplings and for all large N, the ratio Z((2R_0)^4)/Z(R_0,(2R_0)^3)^2 stays above a number larger than e^(-1/46) = 0.9785. The same bound with D_N in place of P_N is enough.

**(b) A different test, with q levels.** For one q >= 1 and one such R_0, put rho_N(j;w;b) = Z(jR_0; wR_0)/Z(R_0; wR_0)^j at bare coupling beta_N(R_0;b), and

    X_q = limsup_{N -> infinity}  max over |b - bbar| <= eps(R_0) and w in {1,...,B(q)}^3 of
          (1/(q+1)!) sum_{pi in S_{q+1}} sgn(pi) prod_{cycles c of pi} rho_N(|c|;w;b).

Require X_q < tau_q := (2q)^-(q+1) A(q)^-6, where B(q) = q + K(q) - 1, A(q) = 3 * 9^B(q) (2q(q+1))^(q+1), and K(q) = 2, 10, 51 for q = 1, 2, 3 is the number of monomials prod_c y_{j(c)}(c), c running over the parts of a partition of q+1 and 1 <= j(c) <= q. In words: at most q transfer levels matter on these boxes. For q >= 2 neither (a) nor (b) implies the other at the same size. For q = 1, (b) implies (a) at the same R_0, because the sum at w = (2,2,2) is (1 - e^(-P))/2; then all conclusions under (a) hold. The numbers tau_q are about 10^-22 and 10^-87 for q = 1, 2, so (b) is a target for a proof, not for a computer.

**(c) A length bound on the lattice.** For the Wilson theory of G~ there are b_*, C, p and a function X(b) with D_b(n) <= C (1+b)^p n^p exp(-n/X(b)) for all b >= b_* and all n, and

    limsup_{b -> infinity}  log X(b)/b  <  (3/2) C_0.

For SU(2) this holds if X(b) <= C exp(sigma b) with sigma <= 4.037 (the exact bar is 18 pi^2/44 = 4.0376); asymptotic freedom predicts 2.692. It suffices to bound torus traces, because D_b(n) <= 30 max of S(n;w) over w in {n,2n}^3. A bound on lambda_2/lambda_1 alone, or a gap on the infinite lattice, does not imply (c) by the arguments given here.

**Main Theorem (conditional).** Let G be compact, connected and simple.

*If (a) or (c) holds,* then as R -> infinity through all admitted periods the correlations at bbar converge to one theory on R^4. It has a unique vacuum and one phase. For some m > 0 its Hamiltonian spectrum lies in {0} u [m, infinity), its joint spectrum lies in {0} u {p^2 >= m^2, p^0 > 0}, and truncated correlations of separated clusters decay like e^(-m|x|) in every Euclidean direction. Its mass is finite.
- Under (a): m >= 0.0109/R_0, and m >= 5.2/R_0 if the bound in (a) is 2^-13 in place of 1/46.
- Under (c): m >= 5.2/M for some finite period M, which is not explicit.

*If (b) holds,* then every limit theory extracted along a sequence of admitted periods is a mixture of at most q^2 phases. Each phase has a unique vacuum and a gap m >= log(tau_q/X_q)/(q R_0). Independence of the sequence of periods is not claimed for q >= 2.

The Hilbert space is the closed span of the words of local gauge-invariant fields at positive times; nothing is said about states that these fields do not generate from the vacuum. In each case the theory (each phase, under (b)) satisfies, for G, the conditions of Jaffe and Witten on R^4 in the reading of cover-groups/COVER.md 1.2, with non-triviality in the sense of the text: no field class is lost in a phase [p.23], and the identifications with free fields named in its Propositions 92.1 and 93.1 are excluded [p.750, 754]. The text does not claim to exclude every generalised free field [p.750].

*What is earlier:* Status and section 10. At the stricter threshold of the preprint the rate is better, 0.677/T for box size T. Different here, which is not a claim of novelty: the threshold 1/46 (by our floating-point reading, later steps of the preprint would accept about 1/247 on this box), one period on a window, convergence through all admitted periods, the q-level test, and (c).

Units: R_0 is measured in a_0 = 1, the scale at which the inverse coupling is bbar. R_*, r_b, eps(.), M come from "sufficiently large" choices in the text and have no numerical values.

**Theorem 3.0 (one box; weak-target/TARGET.md, Theorem 2).** Fix one bare coupling b >= 0. Let s = S(L;(2L)^3) <= 1/90; this holds, with s <= 0.01099, if P(L) <= 1/46. Then for all k >= 0

    S(2^k L; (2^(k+1) L)^3)  <=  (90 s)^(2^k) / 90.

Hence lambda_2/lambda_1 <= (90 s)^(1/L) on every transverse cube (2^(k+1) L)^3, and under P(L) <= 1/46 this is below e^(-0.0109/L).

Only two facts about the theory are used: Z(n;w) = sum_i lambda_i(w)^n with lambda_i >= 0, and Z depends only on the set of its four sides. With other constants it is Theorems 11 and 12 of the preprint.

**Lemma 3.1 (one internal referee).** At one bare coupling let P(L) <= 1/46, L_k = 2^k L, gamma = 0.01095. Then for k >= 10: D(L_k) <= 1.21 e^(-gamma 2^k) < 2^-13, and S(L_k;w) <= 2401 e^(-gamma 2^k) for all integer w in [L_k, 4L_k]^3.

*Proof.* Theorem 3.0 gives S(L_k;(2L_k)^3) <= (90 s)^(2^k)/90 with 90 s <= 0.9891 <= e^-gamma. Since P <= 2S, P(L_k) <= e^(-gamma 2^k)/45, which is <= 1/108 for k >= 7. Proposition A(i) of continuum-transfer/B_PROOF.md, D(2r) <= 2431 P(r)^2 if P(r) <= 1/108, gives D(L_k) <= (2431/2025) e^(-gamma 2^k) for k >= 8. For k >= 10 this is at most 1.7e-5, below 2^-13. Proposition A(iii) there gives S(L_k;w) <= 2000 D(L_k). QED

So one box that passes at coupling b bounds D_b(n) by 30 * 2401 * exp(-gamma n/(2L)) for all n >= 2^10 L; for smaller n one has D_b(n) <= 192 b n^4. Together this is the trace bound asked in (c), with X(b) = 2L/gamma (explicit-step/referee1/REPORT.md, R2).

**Remark 3.2 (limits).** The box numbers in (a) and (b) converge as N -> infinity, uniformly on the window (two-periods/unequal/UNEQUAL.md, Theorem V; B_PROOF, Theorem B2). So (a) and (b) are each one inequality in the continuum. The Main Theorem does not use this.

**Remark 3.3 (a test on one torus; information/INFORMATION.md, Theorem 1 with Revision 1).** Let tv be the total variation distance between the joint law of the spatial links on two opposite time slices of the torus R_0 x (2R_0)^3 and the product of its marginals. "limsup_N of the maximum of tv over the window is below 1/200" can replace the inequality in (a), with the same conclusions. It is not a weaker condition.

## 4. Outline of the proof

**Step 1. One box controls all larger boxes** (TARGET 2.1; COVER 5.1-5.4; TRANSFER section 3); the constants of (b) are those of TRANSFER, 3.4. COVER asks for more shapes and a smaller threshold than needed. Reading a box with either side as time expresses the change of P under enlarging a side by quantities already small. Doubling the time side squares the tail S. In four dimensions three transverse sides are enlarged: the cost, about 4^3, is beaten by the square once P <= 1/46. For q levels the tail is replaced by the elementary symmetric function e_{q+1} of the eigenvalues, and extrapolation in a side by an inequality for sums of K(q) exponentials that does not depend on how close the levels are.

**Step 2. One bare coupling at two periods** (two-periods/ML1_PROOF.md; B_PROOF 5.2).

> **Proposition 4.1** (relative to the text and to items 1, 2, 3, 7 and 7a of 6.4). Fix the schedule of Proposition 2.1. Let R <= R' be admitted periods, R with condition Win. Run both periods from one bare coupling at the same depth N, and let one of the two trajectories reach unit scale with end point within r_b/2 of bbar. At level m call a support *small* if its diameter is less than kappa_m R/a_m lattice steps, kappa_m = 1/20 + (a_0 + ... + a_(m-1))/R, which lies in [1/20, 1/10); the same bound is used at both periods. Let d_m be the absolute difference of the two running couplings at level m. Let Delta_m be the norm of the text [p.44-45], divided by its caps, of the difference of the two families of terms with small support. Then d_N = Delta_N = 0,
>
>     Delta_{m-1} <= Delta_m/3 + d_m/(4 zeta_m) + theta_m(R),
>     d_{m-1}     <= d_m + (4 aa_m/3) Delta_m + (aa_m/zeta_m) d_m + theta_m(R),
>
> so d_m <= eps(R) for all m, and both trajectories exist down to unit scale. The bound does not depend on N or R'.

Here zeta_m = c_* bh_m^(1-e) and aa_m = bh_m^(-1/10+nu), with small fixed e, nu > 0 and e + nu < 1/10. *Reason.* One blocking step cuts its kernels at a finite range and computes each term from data on its own support, by rules fixed once on Z^4. So a term whose support has small diameter is the same function at every period (6.4, item 7a). The fluctuations that a step integrates are massive, which makes the terms with long supports exponentially small. Only a few quantities per step are sums over all translates in which long supports occur: the shift of the coupling and two parts of the constant per site. In them the long supports cost exp(-c R/(r_{m-1} a_{m-1})), r_m = (log bh_m)^2 being the localisation length of the text, and the determinant costs exp(-c R/a_{m-1}). The coupling is not contracted, but its errors are summable.

**Step 3. The test at R_0 serves every later period.** For R >= R_0 step 2 gives beta_N(R;bbar) = beta_N(R_0;b') with |b' - bbar| <= eps(R_0). So b' is in the window, whatever N and R are. By the limsup form of (a) or (b) there is one N_0 such that for all N >= N_0 and all b in the window the lattice test holds at side R_0/a_N at the coupling beta_N(R_0;b). Hence it holds at beta_N(R;bbar) for all N >= N_0 and all admitted R >= R_0.

**Step 4. Passage to the fields** (continuum-transfer/final/TRANSFER.md, Theorems 1 and 2). The method is that of the preprint. It uses C0 to C6 of 6.1.
- *Lattice input.* By steps 1 and 3, on the cubic torus of period R at the coupling of that period, lambda_2/lambda_1 <= exp(-m a_N) and sum_{i>=2} (lambda_i/lambda_1)^(R/a_N) <= kappa_R, where kappa_R -> 0 as R -> infinity and kappa_R does not depend on N.
- *Two inequalities.* The torus state and the vacuum state differ, on a function of a slab, by at most the square root of kappa_R times a variance. In the vacuum state, truncated correlations decay like e^(-mt), with a constant that is again a pair of correlations at separated points.
- *Limit.* These correlations converge, first N -> infinity at fixed R, then R -> infinity. In the limit |S(F^theta tau_t H) - conj(S(F)) S(H)| <= e^(-mt) V(F)^(1/2) V(H)^(1/2), with V(F) = S(F^theta F) - |S(F)|^2. So the vectors made from local fields have no spectrum in (0,m), and the vacuum is unique. No bound on unbounded fields is used here; the text's own proof of the convergence does use such bounds.
- *The rest.* One phase follows because the algebra of phases acts on multiples of the vacuum; decay in all directions from SO(4) covariance; the joint spectrum from the relativistic reconstruction of the text; a finite mass because no field class is lost.
- *q levels.* At most q energies lie below m, the same for all vectors. A point p != 0 of the joint spectrum of a phase with energy below m would give, by Lorentz invariance, a whole interval of energies below m, which is impossible.

**Step 5. One limit for all periods, q = 1** (uniqueness/ML2_PROOF.md; uniqueness/derivative/DERIVATIVE.md). The normalisation of the fields at two periods, at one bare coupling, differs by an amount that is exponentially small in R/a_m at each level, against powers of 1/a_m in the coordinate map. This uses the derivative of one source step in the coupling, derived from the text's bounds at real couplings, and the text's slab bounds for the fields. Together with step 4 the correlations are Cauchy in R. The input is D < 2^-13 at the couplings beta_N(R;bbar), which Lemma 3.1 provides at 2^10 R_0.

**Step 6. From (c) to (a)** (two-cutoffs/TWO_CUTOFFS.md). *Theorem A:* for every alpha < 2 and N >= K >= K_1, all b with |b - bbar| <= eps(M), and M a multiple of a fixed integer with M >= C s_K and C M^4 a_K^alpha <= 1,

    |D_N(M;b) - D_K(M;b)| <= C M^4 a_K^alpha.

Both depths are run from their bare ends to the *same* coupling at unit scale, so only differences of data enter, and these contract by about L_m^-2 per step. The loss is linear in the volume M^4, because signed large-field sums are compared after integration, with reflection positivity and a gauge-field filling lemma that needs G~ simply connected. Now let X(b) <= exp((3/2 - delta) C_0 b), and take M close to a_K^-z with z < 1/2 close to 1/2. The bare coupling is (1+o(1)) s_K/C_0 [p.197], so the lattice side M/a_K = a_K^-(1+z) exceeds X by a positive power of a_K^-1. Hence D_K(M;b) -> 0 on the whole window while M^4 a_K^alpha -> 0. For one such K this gives D_N(M;b) <= 2^-14 for all N >= K on the window, which is (a) with R_0 = M and with 2^-13. The bound (c) is used only at this K, on one short interval of couplings.

**Step 7. From G~ to G** (COVER 1-3). Gauge transformations and bundles on R^4 lift to the cover, and the invariant polynomials are the same, so a theory for G~ is a theory for G in the reading above. We do not prove that the lattice theory with G-valued links has the same limit.

## 5. A rate for the prescribed arrays

Theorem A uses a rate at which the prescribed data of depth K (a metric, through its kernel ell, and arrays r_2, r_3, r_4) approach those of depth N. The text proves convergence by normal families, without a rate for the arrays [Prop. 18.2, p.204-206].

**Proposition 5.2.** Under the lower bounds on L(j) and the delays of section 2, for every eta in (0,1/4], q = 2, 3, 4, and N >= K >= m, in the path norm (9.2) of the text,

    |r_q(N,m) - r_q(K,m)|  <=  C_eta bh_K^(1/4) (a_K/a_m)^(2-eta).

*Idea.* The linear data (metric, its inverse, ell, the stationary column; symbols in Appendix B) differ by C_J (1+K-m)(a_K/a_m)^2 (Lemma 5.1): all factors that depend on the depth are even in the momentum. The displayed recursions of the arrays are finite sums of products, so differences of outputs are bounded by differences of inputs, and inherited terms contract by L_m^-2. Full proof: Appendix B. *Status:* two internal referees, and a third for the part of Lemma 5.1 on aliases; relative to the displayed formulas and to item 7b of 6.4. Floating-point checks of the linear data agree with the rate; the array recursion was not tested numerically.

## 6. What each step rests on

### 6.1 Facts used about the construction

**Passage to the fields (step 4).** Read at the cited pages by the referee of TRANSFER.

| | Fact | Page | Used for |
|---|---|---|---|
| C0 | Set-up: Wilson measure of period R; 1/a_N is an integer; an unbounded list of integer periods; beta_N(R) > 0 for N large, uniformly in R | 14; 22 | everything |
| C1 | Convergence of all correlations of smeared fields at distinct points: the full sequence N -> infinity at fixed R, then along periods; the limit has a smooth kernel S | 18-19; 22 | everything |
| C2 | The lattice fields are continuous functions of the links in a fixed finite stencil; exact covariance under lattice translations and signed permutations; reality | 16, 18; 247-248; 260; 270 | everything |
| C3 | S is translation invariant; S and its phases are covariant under SO(4) on positions and field classes | 19, 22-23; 270; 376; 381 | decay in all directions |
| C4 | Decomposition of S into phases, given by the characters of a commutative algebra on the ground states | 379-382 | one phase; q >= 2 |
| C5 | Each phase has a relativistic Hilbert space with the same vacuum and translations, spectrum in the closed forward cone, and a unique vacuum | 388-390 | joint spectrum; q >= 2 |
| C6 | No field class vanishes in a phase; ranks as in the free comparison | 19; 23; 389 | finite mass |

The gap, the unique vacuum and decay in time use only C0, C1 and C2.

**The other steps use more.** Steps 2 and 3 use the estimates of one blocking step and Proposition 34.1, with items 1, 2, 3, 7 and 7a of 6.4. Step 5 adds one source step, the slab bounds [p.262, 266] and items 6 and 7c. Step 6 adds reflection positivity [p.260-261], section 5, two bounds of ML1 on the constant per site, and items 4, 5 and 7b. Suppose instead that, for one fixed physical side R_0, the box R_0/a_N is proved to pass at the couplings beta_N(R;bbar), for unboundedly many R and for infinitely many N at each of them. Then steps 1 and 4 alone give the gap (TRANSFER, Theorem 1), and none of the items of 6.4 is used.

### 6.2 Grades

| Step | Grade | Referee |
|---|---|---|
| Step 1: 1/46 test, ratio and tail bounds; a q-level test with other constants | machine-checked for the Wilson partition function (next paragraph) | statements read by one internal referee |
| Theorem 3.0 as printed; q-level step with the constants of (b); all side ratios | paper | one each |
| Lemma 3.1; Remark 3.3 | paper | one each |
| Step 2, Proposition 4.1; step 3 | paper; displayed inputs and prose items | one |
| Step 4 | paper; C0 to C6 | one, for the version cited |
| Step 5 | paper; displayed inputs and prose items | one each |
| Step 6; Proposition 5.2 | paper; displayed inputs and prose items | one for step 6, who repaired five steps; two for Proposition 5.2 |
| Step 7 | paper; theorems of Weyl and Peter-Weyl; depends on our reading of the problem | one |

**What is machine-checked, 1: one box (step-a/final).** Eleven Lean 4 files compile from a clean folder, and the final theorems use only the axioms propext, Classical.choice and Quot.sound. The setting is a compact second countable group, a continuous unitary representation, one coupling b >= 0 and finite periodic boxes; Z is written as an integral over the link variables, and SU(N) and SU(2) are instances. An internal referee compared the statements with the prose and found no false, vacuous or mis-indexed statement.
- The statements are about *weights*: the unique decreasing sequence x_i >= 0 with finite sum and Z(T;w) = sum_i x_i^T for all T >= 1. The transfer operator is not named in Lean. That the nonzero x_i are its nonzero eigenvalues on gauge-invariant functions is a short argument on paper.
- If P(L) <= 1/46 at one L >= 1, then x_i <= e^(-0.0109/L) x_1 for all i >= 2, on the transverse cubes of side 2^(k+1) L and on all transverse boxes with sides at least 2L and within a factor 2 of each other. The sum over i >= 2 of (x_i/x_1)^T is at most 0.9891^(2^k)/90 on these cubes for T >= 2^k L.
- The q-level test there has other constants than (b). For q = 1 it implies the 1/46 test; for q >= 2 neither implies the other at the same size (Appendix E).
- *Not covered:* that the test holds at any coupling above 1/8832; boxes with sides below 2L or with very unequal sides; an infinite-volume state or decay of correlations; a coupling that changes with the size of the box; the continuum. That the test is necessary for a gap is not claimed.

**What is machine-checked, 2: one transport statement gives a lattice gap (step-a/ladder; one internal referee compared the statements with this paper and redid the induction by hand; the Lean proofs were not read).** Three more files, compiled with the eleven from a clean copy (RESULT OK, the same three axioms, two planted false variants rejected). The theorem is quoted in section 7. For SU(2) its hypothesis is open for d <= 0.2575 and false for larger d (section 8, lower bound on the length).

No human has read any of our Lean files.

### 6.3 Caveats on the published Lean release

We read the release of the construction and did not build it. What we found, and what we did not trace, is in Appendix E.

### 6.4 Dependencies that rest on prose only

These are used but not displayed as statements in the text; internal referees accepted them by reading.
1. **Complex disk for the vacuum step.** The final bounds are displayed [p.215], but their proof [p.212-217] is prose. The rooted bound on the constants F_i(1) before their removal is displayed only for real inputs [(15.6), p.185]. The disk is used in step 2, hence in (a), (b), (c). The bound on F_i(1) enters only the constant per site, hence only (c) and Remark 3.2.
2. **Reset with a free number** in place of the kinetic shift, of absolute value at most 1 [p.187-189]. Used in step 2.
3. **Supports only grow:** each output term contains the supports of all terms it was built from, except in the listed translation sums [p.136, 141, 145-147, 157, 160, 187]. Used in step 2 and for sources.
4. **Reset with a small quadratic perturbation** that vanishes at zero momentum [p.160, 187-188]. Used only for (c).
5. **Mirror average.** Theorem 7.1 and the contraction survive when each family is replaced by its average over point inversion. The text uses such averages itself [p.143, 186, 190] but does not state this. Used only for (c), for the exponent 3/2; without it 5/4.
6. **Sources:** partial sums over output terms obey the same bounds [p.231, 238, 245]; constants are uniform for targets near bbar [p.341-342, 345]. Used only for independence of the periods.
7. **The schedule** of Proposition 2.1 is permitted by the text's wording and not asserted there.
   - 7a. **Locality of a step.** The coefficient of a term with a small support is computed inside that support by rules fixed once on Z^4, so it is the same function at every period. We obtained this by going through the operations of one step one by one (ML1 3.1). The text says it for single operations: "each formula uses only tags on its own physical support", "the cover and torus coefficients agree" [p.180, end of the proof of Lemma 14.1]; see also [p.146]. That the list of operations is complete is our reading. Used in step 2, hence in (a), (b), (c), and for sources.
   - 7b. **The array recursion.** That every step map of the arrays is given by the displayed formulas (9.22), (9.36), (9.47) and fixed linear maps is our reading of p.86-109. Used only for (c).
   - 7c. **Where the coupling enters.** That the table in DERIVATIVE, section 2, contains every place where the coupling enters one source step is our reading. Used only for independence of the periods.

Three more items are used only for Remark 3.2. They are items 8 to 10 of Appendix D.

## 7. The open problem

### 7.1 One problem in three forms

For SU(2), with b = 4/g^2 and C_0 = 2.692; forms 1 and 2 are stated in section 3 for every G. Say that *the box T passes at b* if P(T;b) = 2 log Z(T;(2T)^3) - log Z(2T;(2T)^3) <= 1/46 at bare coupling b.

> **Form 1 (one box at one physical size).** Inequality (a): at one physical side R_0, for all bare couplings beta_N(R_0;b) with |b - bbar| <= eps(R_0) and all fine enough lattices, the box R_0/a_N passes, with a margin that does not depend on N.
>
> **Form 2 (length bound).** Inequality (c): torus traces decay on a length X(b) with limsup log X(b)/b < (3/2) C_0 = 4.0376.
>
> **Form 3 (transport).** There are an integer T_0 >= 1 and kappa > 2/(3 C_0) = 0.2477 such that, with d = kappa log 2 (so d > 0.1717), for every size T = 2^j T_0 and every b >= 1/(8832 T_0^4): if the box T passes at every coupling in [0,b], then the box 2T passes at every coupling in (b, b+d].

The value of d predicted by one-loop running is (log 2)/C_0 = 0.2575. No start is assumed: that T_0 passes for b <= 1/(8832 T_0^4) is proved (in Lean), and so is that a box that passes at b still passes at b after doubling.

### 7.2 Which implies which

- **3 implies 2.** The induction is machine-checked, for every compact G and every kappa > 0: T(b) = 2^ceil(b/d) T_0 passes at b for every b >= 0, T(b) <= 2 T_0 e^(b/kappa), and x_i <= exp(-(0.0109/(2T_0)) e^(-b/kappa)) x_1 for i >= 2 on transverse sides at least 2 T(b) and within a factor 2 of each other. This is already a lattice gap at every coupling, with a rate. On paper, Lemma 3.1 turns T(b) into the trace bound of form 2 with exponent 1/kappa < (3/2) C_0.
- **2 implies 1,** for every G~: step 6, relative to the text. **1 implies the gap:** the Main Theorem.
- **A finite, pointwise variant of 3 implies 1 directly** (ladder/LADDER.md with Revision 1, one internal referee, relative to the text). With the base quoted below it follows from form 3 with T_0 = 1012 and d = 0.172 (step-a/ladder/referee1/extra.lean, `variant_of_form3`), and it asks for less, because it stops at b_K: by `orbit_transport_iff_ranges` it says that S_j passes on [0, min(1/3 + 0.172 j, b_K)] for every j. Take K and M as in step 6, let b_K be the largest coupling of the window at depth K, put S_j = 1012 * 2^j, and let n be the least j with 1/3 + 0.172 j >= b_K. K and M must also satisfy M/a_K >= 2^11 S_n. Such K exist, because (log 2)/0.172 = 4.030 is below (3/2) C_0 and alpha in Theorem A may be any number below 2; the room is only 0.19 per cent (4.9 per cent with 0.18 in place of 0.172). *Statement:* for every j >= 0 and every b' with 1/3 - 0.172 < b' <= min(1/3 + 0.172 j, b_K - 0.172), if S_j passes at b', then S_(j+1) passes at b' + 0.172. The base is quoted: S_0 = 1012 passes for every b <= 1/3 (preprint, Theorem 57). Because it stops at b_K, this statement does not give form 2.
- **Converses are not known.** It is also not known that a gap of the continuum theory implies form 1. Form 1 gives passing boxes only at the couplings of its window; form 2 says nothing at couplings of order one, and nothing on how the passing size grows from one coupling to the next. Up to a given coupling, and with a base box that passes on an interval of length at least d, pointwise transport on the orbits of a base interval [0,B], B >= d, up to M is equivalent to the statement that 2^j T_0 passes on [0, min(B + j d, M)] for every j (Lean, `orbit_transport_iff_ranges`), which is a length bound at every coupling with one prefactor. Form 3 is stronger than its own conclusion: it asks for a rise at every doubling.

*What is earlier.* The ladder is the preprint's. Its Definition 19 (p. 238) asks for the drop 0.2575 at every doubling; its Definition 21 (p. 241) allows a bounded total lag, and on a bounded window of couplings asks only for some positive drop (p. 242). A lag that grows linearly is added here; it can be used only because of the margin 3/2 in form 2.

### 7.3 What a proof must use

- *The nonabelian group.* Forms 2 and 3 fail at large b for Z_2 (low-temperature expansion) and for U(1) (massless phase: Guth; Froehlich and Spencer), for every exponent; both are quoted, not proved here.
- *The uniform Wilson coupling.* A proof of (a) cannot be uniform over position-dependent couplings (core/CORE.md, relative to standard inputs).
- *The value of theta.* At theta = pi, with a charge defined cell by cell, the SU(2) box has D >= 4 log(4/3) at every even size and every coupling where the partition function is not zero. Perturbation theory and reflection positivity in planes through sites do not see theta (same source, Revision 1). So a proof of (a) in its D form that uses only these two would also apply at theta = pi, where it is false. For q >= 2 no such obstruction is known.
- *Uniformity in b.* With the schedule of Theorem A, b_K is at least about 10^(2.5 x 10^9), with constants put to one. So form 3 cannot be done rung by rung.
- *No first-order transition at any coupling (form 3 only).* Form 3 asks for passing boxes on all of [0,b]. At a coupling where two phases coexist P is about log 2 at every large size. For the Wilson action simulations see such a transition for SU(N), N >= 5, and a crossover for N <= 4 (arXiv:2311.10243). So for N >= 5 form 3 should be asked only from a coupling above the transition on, with a base window there. Forms 1 and 2 are not affected.

### 7.4 Other open points

Independence of the periods for q >= 2; independence of the schedule and of bbar; the exclusion of all generalised free fields; the estimates of the text, which we did not check; the prose items of 6.4.

## 8. What is known at the two ends

**Strong coupling: b <= 0.515 for SU(2)** (certificate/CERTIFICATE.md; one internal referee, who used a third program; relative to standard theorems on expansions and correlation inequalities).

> For every 0 <= b <= 0.515 and T = 65536: |16 log Z(T^4;b) - log Z((2T)^4;b)| <= 2 x 10^-8 < 1/46.
>
> *Corollary.* For 0 <= b <= 0.515 and every integer T >= 65536, on the spatial cube of side 2T: log(x_1/x_2) >= 2.7 x 10^-4 per lattice step, and the lower bound tends to 10^-3 as T grows.

*Method.* A polymer expansion with a criterion, both in the form of the preprint. Two programs check the finite part; both reject seven planted wrong inputs. The largest range we found proved elsewhere is 0.3626 (preprint, Proposition 41, Corollary 34; its treatment up to 0.600 is conditional); our search was not exhaustive. In the same normalisation, exponential decay with a unique infinite-volume state is proved for b < 1/12 by Shen, Zhu and Zhu, and an area law for b < 1/6 by Cao, Nissim and Sheffield; the certificate contains neither statement. *Where it ends.* By a floating-point check, a criterion of this form with one constant fails from b = 1.21 on. Simulations place the crossover near b = 2.2.

**Weak coupling: one stage of one block step for SU(2)** (explicit-step/STEP.md with Revision 1; one internal referee). Fix all links on the walls of the 2^4 cells. The rest is an exact product over cells, in any volume. In a cell with walls W let m(W) be the least possible action.

> For every b > 0, the law of a cell conditioned on {cell action <= 2} satisfies a logarithmic Sobolev inequality with constant at least 2 + 0.454 b, for functions invariant under gauge transformations at the centre, whenever m(W) < 2. For b >= 26 and m(W) <= 1/2 the excluded set has probability below 0.004.

In simulations at b = 26 about 99.7 per cent of the cells have m(W) <= 1/2. For the others no bound on the excluded probability of the set {cell action <= 2} is given at b = 26; two-sided bounds on the partition function hold in every cell.

*The second stage* (explicit-step/stage2/STAGE2.md with Revision 1; one internal referee, who repaired one proof).
- The first stage alone holds from b = 13 on for walls with m(W) <= 1: conditioned on {cell action <= 4} the constant is at least 2 + 0.48 b, and the excluded probability is below 0.004.
- Take a torus with even sides, each at least 4. The local action of a cell is the action of its innermost plaquettes plus half of that of its eight boundary 3-cells; call a cell bad if it exceeds 0.22, and freeze any set of bad cells. On the region where the local action of every other cell is at most 0.22, if it has positive measure, the joint law of the links of the two stages has constant at least 2 + 2.06 b, in every volume, for functions invariant under the gauge transformations at the centres.
- For b >= 889 and sides 2^k >= 8, the probability that all cells of a set Y are bad is at most 0.004^|Y|.

So the two stages together are controlled only from b = 889 on, and only outside bad cells. Nothing is said about the links inside bad cells.

*What this does not give.* A complete block step. Five pieces are missing: the partition function of the second stage as a function of the remaining links, bad cells included; the tail of the third stage; decay of covariances with a rate; an averaged kernel with a class of actions that the step reproduces; and the inequality between the two boxes of P, to which nothing here contributes. For that inequality a bound with an error per cell is not enough, because the errors must cancel between the two boxes. All these statements have analogues for U(1), with other constants, so they do not contain the mechanism of the gap.

**A lower bound on the length** (LADDER, Corollary 2, relative to the text). Along the bare couplings of the construction, the least n with S(n;(2n)^3) <= 1/180 has limsup (log n)/b >= C_0. So the exponent allowed in form 2 is at most a factor 3/2 above a proved lower bound. On boxes that are small in physical units a comparison like form 3 is proved, with D in place of P, with the odd block ratio L_m in place of the factor 2 and a drop of at most 0.29 log L_m, and at a fixed reference coupling only for finitely many spacings; no chain that starts at strong coupling contains such a box.

**Between the two ends no method is known,** to us, for any of the three forms. Moving the strong-coupling end from 0.3626 to 0.515 is less than one step of the ladder.

## 9. Limits of some methods

- **Curvature of the space of gauge orbits** (SU(2) Hamiltonian lattice in three space dimensions; numbers in Appendix E). *Refereed* (orbit-curvature/CURVATURE.md, Revision 1): the curvature term is a number of order one in lattice units, so wherever the gap is below 0.35 g^2 the vacuum must cancel it; for small g a bound asked at every field fails, at a very rare field. *Not refereed* (orbit-curvature/WEIGHTS.md, orbit-curvature/matrix/MATRIX.md): averaged criteria, asked field by field, keep only a fraction of the gap in large volumes at infinite coupling.
- **Two more refereed results are in Appendix E:** one-link properties of the Wilson action, which hold in five dimensions too and so cannot alone exclude a first-order transition in four, if the one reported in five is real; and a case where form 2 holds, the two-dimensional O(4) model, which says nothing by itself about four dimensions.
- **Comparing two spacings by energy shifts** (two-cutoffs/energy-shift/SHIFT.md, Revision 1; one internal referee). There are local models with positive, reflection-positive and lattice-symmetric unit-scale densities that differ by O(a^2) per cell between two spacings, that satisfy the length bound with exactly 3/2 and have two vacua in the limit. So a proof that uses only these properties cannot reach beyond 3/2. Theorem A uses more, a finite coupling and the gauge field, and arguments that use the gauge field itself are not excluded. For smooth densities a spectral-gap bound at one spacing would replace 3/2 by 5/3 or 2. For the densities of the text this is not shown: three hypotheses on the comparison of the large-field sums ((G1) to (G3) there) are missing, and the gradients are not bounded, because the terms carry sharp good-set indicators.
- **Numerical evidence, which proves nothing** (evidence/EVIDENCE.md; not refereed). From published SU(2) data, a spectrum model and small simulations, every drop per doubling that we can estimate, from T = 2 -> 4 to 16 -> 32, is above 0.18; the smallest is 0.220, at T = 10 -> 20 near b = 2.45, and 0.199 with errors taken in the worst way. For sizes 6 to 12 the data contradict the full one-loop drop 0.2575. They do not reach the sizes at which a proved base box starts.

## 10. Where the full proofs are

| Topic | File | Internal referee | Earlier in the preprint |
|---|---|---|---|
| Proposition 2.1; section 5 | paper/APPENDIX.md, A and B | two | |
| Step 1 | weak-target/TARGET.md 2.1; cover-groups/COVER.md 5; TRANSFER 3; step-a/final (Lean) | one each | Theorems 11, 12 (q = 1); Theorem 67, Remark 36 (wider boxes, thresholds below log 2) |
| Steps 2, 3; Remark 3.2 | two-periods/ML1_PROOF.md; continuum-transfer/B_PROOF.md 5; two-periods/unequal/UNEQUAL.md | one each | |
| Step 4 | continuum-transfer/final/TRANSFER.md | one | Lemmas 12, 14; Theorems 14, 15; Remark 2 |
| Step 5 | uniqueness/ML2_PROOF.md; uniqueness/derivative/DERIVATIVE.md | one each | |
| Step 6 | two-cutoffs/TWO_CUTOFFS.md with its referee report | one | |
| Step 7 | COVER 1-3 | one | Theorem 15, for all groups directly |
| Remark 3.3 | information/INFORMATION.md | one | Proposition 123, Theorem 63 |
| Section 7 | step-a/ladder (Lean); ladder/LADDER.md; prior-art/referee1/REPORT.md 2 | statements compared with the prose in referee3; one; is itself a referee report | Definitions 19, 21; Theorem 57 |
| Section 8 | certificate/CERTIFICATE.md; explicit-step/STEP.md; explicit-step/stage2/STAGE2.md | one; one; one | Proposition 41, Corollary 34 |
| Section 9; Appendix E | as named there | as stated there | |

**References.** OpenAI, "Continuum Yang-Mills theory", 15 November 2026; "Sharp mass bounds for the two-dimensional O(4) model", 2026 (OpenAI Math Release; not peer reviewed, as far as we know). Bhattacharjee et al., preprints.org 202611.1282 v4. J. L. Nielsen, PhilArchive NIETOA-3. A. Jaffe, E. Witten, "Quantum Yang-Mills theory" (problem description). H. Shen, R. Zhu, X. Zhu, arXiv:2204.12737. S. Cao, R. Nissim, S. Sheffield, arXiv:2509.04688. V. Moncrief, A. Marini, R. Maitra, arXiv:1809.06318. M. Creutz, Phys. Rev. Lett. 43 (1979) 553; A. H. Guth, Phys. Rev. D 21 (1980) 2291; J. Froehlich, T. Spencer, Commun. Math. Phys. 83 (1982) 411 (these three quoted, not opened by us). Data for section 9: arXiv:2106.00364, 1612.07347, 1505.01106, hep-th/9812187, hep-lat/9207010.
