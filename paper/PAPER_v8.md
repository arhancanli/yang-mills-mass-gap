# A box criterion for a mass gap in a construction of four-dimensional Yang-Mills theory

Eighth version, 23 December 2026. Changes: CHANGES.md. Versions 3, 5, 6 and 7 are kept as PAPER_v3.md, PAPER_v5.md, PAPER_v6.md and PAPER_v7.md for the record. APPENDIX.md has three proofs (Proposition 2.1, section 5, Theorem 3.0), a list of words, a dated list of earlier work, and details.

**Status, stated first.**
- **The mass gap is not proved here.** We prove an implication: one inequality about finite boxes gives the gap. The inequality is open, and we have no method for it. Most of the implication is not new (*Prior art* below).
- **No outside mathematician has checked this work.** The arguments were written with AI systems. "Refereed" below always means: read by one internal AI referee. What was not refereed is marked. Internal AI referees read versions 1, 2, 4 and 6 of this paper, one each (referee1 to referee4); another read the threshold 0.058 and our account of earlier work (prior-art/overlap/referee1). The present version 8 has not been read as a whole by a referee; it applies the last of these reports and adds results of 23 December (sections 6.2 and 8).
- Everything about the continuum is relative to OpenAI, "Continuum Yang-Mills theory", 15 November 2026 ("the text", cited [p.N]), which is not peer reviewed, as far as we know. Its theorems and estimates are taken as given and were not checked by us. An objection posted by J. L. Nielsen (PhilArchive NIETOA-3, November 2026) concerns the October 2026 Lean release, not the text. In our reading (sources/OBJECTION_NIELSEN.md) its substantial points are that uniqueness of the infinite-volume limit is not proved and that generalised free fields are not all excluded. On the first: under hypothesis (a) or (c) of section 3 the limit does not depend on the sequence of periods, for one fixed renormalisation schedule and one fixed coupling at unit scale. The second is not addressed here. A status sheet on nLab (30 November 2026, no author named) lists agreement of the construction with standard perturbation theory, which the problem description asks for, as under review by others.
- **Prior art. Most of the implication is not new.** The idea of a condition on one finite box that forces a gap on all larger ones is classical (Knabe; Dobrushin and Shlosman; Martinelli and Olivieri), and so is the use of ratios of torus partition functions as a sign of a gap ('t Hooft; Tomboulis and Yaffe). The form used here asks that P(L) = 2 log Z(L;(2L)^3) - log Z(2L;(2L)^3) be small, where Z is the partition function of the periodic box with the given time side and transverse sides. This test of purity goes back to OpenAI's manuscript on the Haldane gap (September 2026; known to us through later authors). E. Sussman and L. Alpoege have it for SU(2) in three dimensions (1 November), T. Grover in every dimension (arXiv:2611.07400, 5 November). With this pair of boxes, in four dimensions, it is in D. Bhattacharjee, U. Bhattacharya, J. M. Lockwood, T. Romanov, I. J. Sessford and S. Singha Roy ("the preprint", preprints.org 202611.1282, v1 12 November, v4 8 December 2026; threshold 1/4097; theorem numbers below are those of v4), in M. Maloney (28 November; for SU(3), 1 - e^(-P) <= 1/48, that is P <= 0.0210; abstract only) and in SYLforge ("An information test on one Wilson torus", 13 December; 0.058 for sides of at least 256 sites, the best value we know, which we use here). K. Remondiere (16 November) and rStation note 4 (2 December) have the test on cubes. Identifiers: Appendix F.
  The passage to the continuum fields is in the preprint (Theorems 14, 15), whose version 5 treats constructions such as OpenAI's (Section 13.3; **we have not read it**, only its description). SYLforge's draft has a conditional continuum form of its test (Section 6). J. C. da Silva Junior (16 to 22 December) has a Lean proof, over the November construction and for every gauge group in it, that a box of bounded physical size passing at the couplings of infinitely many periods gives a gap and one phase for a suitable refinement; with the threshold 0.058, credited there to SYLforge, since 21 December. We read the statements and did not build the files. Our own Lean proof (6.2) proves less: it takes the facts on the construction as assumptions. A test for at most k low levels, with at most k phases, is in SYLforge ("Exterior powers and gaps above a finite band", "Six tori and a bound on the number of vacuum phases", 13 December).
  In three dimensions, E. Sussman and L. Alpoege (manuscript YM3_II, 1 November) derive for SU(2) from one box inequality one limit for every order of the limits, one vacuum, a gap and an area law (Theorem BK), and prove that one cutoff decides (Theorem BM). The authors say that the text has not been satisfactorily vetted.
  None of these works is peer reviewed, as far as we know. For Yang-Mills theory in three and four dimensions the box inequality is open at weak coupling in all of them. In OpenAI's models in one and two dimensions it is part of what is proved.
  **Not found by us elsewhere, for four dimensions:** the comparison of two periods at one bare coupling, so that one period on a small window of couplings is enough; convergence of the box number; independence of the sequence of periods; the comparison of two lattice spacings with the exponent 3/2; and a Lean proof that the transport statement of section 7 gives a lattice gap. This is the result of a limited search (prior-art/overlap/OVERLAP.md; dated list in Appendix F). **We make no claim of novelty for anything in this paper.**

## 1. Introduction

The text constructs local fields on R^4 as limits of Wilson lattice measures, which it controls by repeated block averaging. Block averaging for lattice gauge fields in this sense goes back to T. Balaban (1984 to 1989). The lattice spacing goes to zero at a fixed period R, and then R goes to infinity along a subsequence. The text claims no mass gap, and no independence of the subsequence.

On a periodic box the partition function is, in each axis direction, the trace of a power of a positive transfer operator (Luescher; Osterwalder and Seiler). If one state dominates that trace on one box, positivity and the freedom to choose the time axis force one state to dominate on all larger boxes, with a rate. That is a gap. This mechanism is not new (Status). Three things must then be supplied:

1. The bare coupling depends on the period. A test at one period must be carried to the couplings used at all later periods (step 2).
2. The test should be allowed on the lattice, with a rate that need not be sharp. This needs a comparison of two lattice spacings (step 6).
3. The lattice gap must pass to the renormalised fields (step 4). The preprint does this under an existence hypothesis (its Lemmas 12 and 14), and da Silva Junior has a Lean proof over OpenAI's construction. We follow the method of the preprint.

*Reading guide.* The statement: section 3. What is missing: sections 7 to 9. What each step rests on: section 6. Words of the text: APPENDIX.md, C. Who had what, and when: Appendix F. Complete proofs in this paper and its appendix: Propositions 2.1 and 5.2, Theorem 3.0 with the constants of the Main Theorem, and Lemma 3.1 from Theorem 3.0; quoted there are a finite computation for L <= 255 and the earlier version of Theorem 3.0 (TARGET.md), both also in Lean, and Proposition A of B_PROOF.md. The other steps are outlines; their proofs are in the files of section 10. What is proved in Lean: 6.2. File names are relative to the project folder, and short names such as TRANSFER or ML1 are the files listed in section 10; in each file the final "Revision" section replaces earlier text.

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

The *schedule* is the list of the choices made at each blocking step: the block ratio L_m, the orders of smoothing and expansion, and the constants fixed after them. The text allows finitely many extra requirements at each step and keeps earlier ones [p.194-196, 211-212, 215, 400-402]. The proofs below ask for requirements of five kinds, listed in Appendix A: **rules** for the choices inside a blocking step, made once on Z^4 for all periods and spacings and averaged over point inversion and signed coordinate permutations; **orders** of smoothing, Taylor expansion and differentiation; **lower bounds on the block ratios** L(j); **delays**, by which each constant fixed after L is at most a small power, or a multiple, of the running coupling; and **thresholds** for bbar and for the period, R >= R_*.

One quantity enters the statements. Let theta_m(R), m >= 1, be the error terms of Proposition 4.1. They are explicit sums of exponentials that decrease in R, fixed by the schedule, and theta_m(R) <= K' bh_m exp(-R e^(s_(m-1))/(K' bh_m)). With aa_m as in Proposition 4.1 put Theta_m(R) = sum_{j > m} theta_j(R) and

    U_0(R) = Theta_0(R) + (4/3) sum_{j >= 1} aa_j Theta_j(R)  <=  3 sum_{j >= 1} j theta_j(R),        eps(R) = (20/17) U_0(R).

So eps(R) decreases, exponentially in R. It bounds how far the unit-scale coupling moves when the period changes from R to any larger one at the same bare coupling. **Condition Win** on a period R_0: eps(R_0) < r_b/2 and eps(R_0) <= bbar/8.

**Proposition 2.1.** There are one schedule, one value bbar and one trajectory (bare couplings beta_N(R;bbar) for all N and admitted R) for which all conditions used below hold together.

*Idea.* In the order of choice, all conditions on L(j) at its own place are lower bounds. Conditions that bound L_m from above compare a fixed number with one that grows along the trajectory, so they are delays. The table of conditions and the proof are in Appendix A; two internal referees read the proof. The text permits this schedule but does not assert it.

## 3. The theorem

Fix the schedule and trajectory of Proposition 2.1.

**(a) One box.** For one admitted R_0 with condition Win:

    limsup_{N -> infinity}  max over |b - bbar| <= eps(R_0) of  P_N(R_0;b)  <  0.058.

In words: on this window of couplings and for all large N, the ratio Z((2R_0)^4)/Z(R_0,(2R_0)^3)^2 stays above a number larger than e^(-0.058) = 0.9436. The same bound with D_N in place of P_N is enough. The threshold is SYLforge's. On the lattice it needs a box whose short side R_0/a_N has at least 17 steps, and 256 for the bound on all higher levels together (Theorem 3.0). Here R_0/a_N tends to infinity with N, so this costs nothing.

**(b) A different test, with q levels.** For one q >= 1 and one such R_0, put rho_N(j;w;b) = Z(jR_0; wR_0)/Z(R_0; wR_0)^j at bare coupling beta_N(R_0;b), and

    X_q = limsup_{N -> infinity}  max over |b - bbar| <= eps(R_0) and w in {1,...,B(q)}^3 of
          (1/(q+1)!) sum_{pi in S_{q+1}} sgn(pi) prod_{cycles c of pi} rho_N(|c|;w;b).

Require X_q < tau_q := (2q)^-(q+1) A(q)^-6, where B(q) = q + K(q) - 1, A(q) = 3 * 9^B(q) (2q(q+1))^(q+1), and K(q) = 2, 10, 51 for q = 1, 2, 3 is the number of monomials prod_c y_{j(c)}(c), c running over the parts of a partition of q+1 and 1 <= j(c) <= q. In words: at most q transfer levels matter on these boxes. For q >= 2 neither (a) nor (b) implies the other at the same size. For q = 1, (b) implies (a) at the same R_0, because the sum at w = (2,2,2) is (1 - e^(-P))/2; then all conclusions under (a) hold. The numbers tau_q are about 10^-22 and 10^-87 for q = 1, 2, so (b) is a target for a proof, not for a computer. SYLforge's test for several levels has better constants (1.65 x 10^-21 for two levels).

**(c) A length bound on the lattice.** For the Wilson theory of G~ there are b_*, C, p and a function X(b) with D_b(n) <= C (1+b)^p n^p exp(-n/X(b)) for all b >= b_* and all n, and

    limsup_{b -> infinity}  log X(b)/b  <  (3/2) C_0.

For SU(2) this holds if X(b) <= C exp(sigma b) with sigma <= 4.037 (the exact bar is 18 pi^2/44 = 4.0376); asymptotic freedom predicts 2.692. It suffices to bound torus traces, because D_b(n) <= 30 max of S(n;w) over w in {n,2n}^3. A bound on lambda_2/lambda_1 alone, or a gap on the infinite lattice, does not imply (c) by the arguments given here.

**Main Theorem (conditional).** Let G be compact, connected and simple.

*If (a) or (c) holds,* then as R -> infinity through all admitted periods the correlations at bbar converge to one theory on R^4. It has a unique vacuum and one phase. For some m > 0 its Hamiltonian spectrum lies in {0} u [m, infinity), its joint spectrum lies in {0} u {p^2 >= m^2, p^0 > 0}, and truncated correlations of separated clusters decay like e^(-m|x|) in every Euclidean direction. Its mass is finite.
- Under (a): m >= 0.035/R_0; m >= 1.30/R_0 if the bound in (a) is 1/46, and m >= 6.70/R_0 if it is 2^-13. These numbers are proved on paper (Appendix H). At the threshold 0.058 our Lean files give 0.07/R_0, from the test in the form at the end of 6.1; this number is proved only in Lean.
- Under (c): m >= 6.70/M for some finite period M, which is not explicit.

*If (b) holds,* then every limit theory extracted along a sequence of admitted periods is a mixture of at most q^2 phases. Each phase has a unique vacuum and a gap m >= log(tau_q/X_q)/(q R_0). Independence of the sequence of periods is not claimed for q >= 2.

The Hilbert space is the closed span of the words of local gauge-invariant fields at positive times; nothing is said about states that these fields do not generate from the vacuum. In each case the theory (each phase, under (b)) satisfies, for G, the conditions of Jaffe and Witten on R^4 in the reading of cover-groups/COVER.md 1.2, with non-triviality in the sense of the text: no field class is lost in a phase [p.23], and the identifications with free fields named in its Propositions 92.1 and 93.1 are excluded [p.750, 754]. The text does not claim to exclude every generalised free field [p.750].

*What is earlier* (Status, section 10): the one-box test, the passage to the fields and a test with several low levels, with better constants. Not found elsewhere in four dimensions, which is not a claim of novelty: one period on a window of couplings, convergence through all admitted periods, and (c) with the exponent 3/2.

Units: R_0 is measured in a_0 = 1, the scale at which the inverse coupling is bbar. R_*, r_b, eps(.), M come from "sufficiently large" choices in the text and have no numerical values.

> **Theorem 3.0 (one box; SYLforge, "An information test on one Wilson torus", 13 December 2026, Theorem 2; proof in our notation: APPENDIX.md, H; also in Lean, 6.2).** Fix one bare coupling b >= 0. Let P(L) <= 0.058 for one L >= 256. Then S(s;w) <= e^(-0.01 s/L) for all integers s >= L and all integer w in [2L,2s]^3, and lambda_2/lambda_1 <= e^(-0.01/L) on every transverse box with all sides at least 2L.
> *Smaller boxes (the same proof and a finite computation, by two programs and in Lean):* the bound on lambda_2/lambda_1 holds for 17 <= L <= 255 too, and P(L) <= 0.030 is enough for a gap at every L >= 1. For L = 17, 18, 19 the constant 0.01 rests on one program; Lean has 0.001 there.
> *Earlier version, for every L >= 1 (weak-target/TARGET.md, Theorem 2; machine-checked, 6.2):* if P(L) <= 1/46, then s = S(L;(2L)^3) <= 0.01099 and S(2^k L;(2^(k+1) L)^3) <= (90 s)^(2^k)/90 for all k >= 0. Hence lambda_2/lambda_1 <= e^(-0.0109/L) on every transverse cube (2^(k+1) L)^3.

Only two facts about the theory are used: Z(n;w) = sum_i lambda_i(w)^n with lambda_i >= 0, and Z depends only on the set of its four sides. With other constants the theorem is Theorems 11 and 12 of the preprint.

*Constants in the continuum* (APPENDIX.md, H, step 8). For a box of fixed physical size L tends to infinity with N, and the same proof gives the numbers of the Main Theorem. Let p be the left side of (a) and p < 0.0594. Then m >= F(r)/R_0, where r is the root in (0, 1/4] of 2 log(1+r) - log(1+r^2) = p, and F(r) = -log r - 3 ((1+r)/(1-r)) [(1+r^2) log(1+r)/r - r log r]. This proof cannot reach beyond 0.0594. Used again at larger sizes, its last step gives a better number (Appendix H, end of step 8).

**Lemma 3.1 (one internal referee for each part).** At one bare coupling let P(L) <= 1/46, L_k = 2^k L, gamma = 0.01095. Then for k >= 10: D(L_k) <= 1.21 e^(-gamma 2^k) < 2^-13, and S(L_k;w) <= 2401 e^(-gamma 2^k) for all integer w in [L_k, 4L_k]^3.
*With 0.058:* if P(L) <= 0.058 and L >= 256, then D(n) <= 30 e^(-0.01 n/L) for all n >= 2L. For n >= 1250 L this is below 2^-13, and S(n;w) <= 60000 e^(-0.01 n/L) for all integer w in [n,4n]^3 (APPENDIX.md, H, step 9).

*Proof of the first part.* Theorem 3.0, earlier version, gives S(L_k;(2L_k)^3) <= (90 s)^(2^k)/90 with 90 s <= 0.9891 <= e^-gamma. Since P <= 2S, P(L_k) <= e^(-gamma 2^k)/45, which is <= 1/108 for k >= 7. Proposition A(i) of continuum-transfer/B_PROOF.md, D(2r) <= 2431 P(r)^2 if P(r) <= 1/108, gives D(L_k) <= (2431/2025) e^(-gamma 2^k) for k >= 8. For k >= 10 this is at most 1.7e-5, below 2^-13. Proposition A(iii) there gives S(L_k;w) <= 2000 D(L_k). QED

So one box with P(L) <= 1/46 at coupling b bounds D_b(n) by 30 * 2401 * exp(-gamma n/(2L)) for all n >= 2^10 L; for smaller n one has D_b(n) <= 192 b n^4. Together this is the trace bound asked in (c), with X(b) = 2L/gamma (explicit-step/referee1/REPORT.md, R2).

**Remark 3.2 (limits).** The box numbers in (a) and (b) converge as N -> infinity, uniformly on the window (two-periods/unequal/UNEQUAL.md, Theorem V; B_PROOF, Theorem B2). So (a) and (b) are each one inequality in the continuum. The Main Theorem does not use this.

**Remark 3.3 (tests on one torus; information/INFORMATION.md, Theorem 1 with Revision 1).** Let tv be the total variation distance between the joint law of the spatial links on two opposite time slices of the torus R_0 x (2R_0)^3 and the product of its marginals. "limsup_N of the maximum of tv over the window is below 1/70" can replace the inequality in (a), with the same conclusions; so can "the mutual information of the two slices is below 0.029" (SYLforge). Neither is a weaker condition than (a). (Constants: OVERLAP, Theorem 4.)

## 4. Outline of the proof

**Step 1. One box controls all larger boxes** (OVERLAP section 1; TARGET 2.1; COVER 5.1-5.4; TRANSFER section 3); the constants of (b) are those of TRANSFER, 3.4. Reading a box with either side as time expresses the change of P under enlarging a side by quantities already small. Doubling the time side squares the tail S. In four dimensions three transverse sides are enlarged: the cost, about 4^3, is beaten by the square once P <= 1/46. Growing the box by one site in the time side and two in the others, instead of doubling it, allows 0.058 (SYLforge). For q levels the tail is replaced by the elementary symmetric function e_{q+1} of the eigenvalues, and extrapolation in a side by an inequality for sums of K(q) exponentials that does not depend on how close the levels are.

**Step 2. One bare coupling at two periods** (two-periods/ML1_PROOF.md; B_PROOF 5.2).

> **Proposition 4.1** (relative to the text and to items 1, 2, 3, 7 and 7a of 6.4). Fix the schedule of Proposition 2.1. Let R <= R' be admitted periods, R with condition Win. Run both periods from one bare coupling at the same depth N, and let one of the two trajectories reach unit scale with end point within r_b/2 of bbar. At level m call a support *small* if its diameter is less than kappa_m R/a_m lattice steps, kappa_m = 1/20 + (a_0 + ... + a_(m-1))/R, which lies in [1/20, 1/10); the same bound is used at both periods. Let d_m be the absolute difference of the two running couplings at level m. Let Delta_m be the norm of the text [p.44-45], divided by its caps, of the difference of the two families of terms with small support. Then d_N = Delta_N = 0,
>
>     Delta_{m-1} <= Delta_m/3 + d_m/(4 zeta_m) + theta_m(R),
>     d_{m-1}     <= d_m + (4 aa_m/3) Delta_m + (aa_m/zeta_m) d_m + theta_m(R),
>
> so d_m <= eps(R) for all m, and both trajectories exist down to unit scale. The bound does not depend on N or R'.

Here zeta_m = c_* bh_m^(1-e) and aa_m = bh_m^(-1/10+nu), with small fixed e, nu > 0 and e + nu < 1/10. *Reason.* One blocking step cuts its kernels at a finite range and computes each term from data on its own support, by rules fixed once on Z^4. So the coefficient of an output term with small support is the same function, at every period, of the running coupling, of the input terms with small support and of the shift of the coupling (6.4, item 7a); the values may differ, by what d_m and Delta_m measure. The fluctuations that a step integrates are massive, which makes the terms with long supports exponentially small. Only a few quantities per step are sums over all translates in which long supports occur: the shift of the coupling and two parts of the constant per site. In them the long supports cost exp(-c R/(r_{m-1} a_{m-1})), r_m = (log bh_m)^2 being the localisation length of the text, and the determinant costs exp(-c R/a_{m-1}). The coupling is not contracted, but its errors are summable.

**Step 3. The test at R_0 serves every later period.** For R >= R_0 step 2 gives beta_N(R;bbar) = beta_N(R_0;b') with |b' - bbar| <= eps(R_0). So b' is in the window, whatever N and R are. By the limsup form of (a) or (b) there is one N_0 such that for all N >= N_0 and all b in the window the lattice test holds at side R_0/a_N at the coupling beta_N(R_0;b). Hence it holds at beta_N(R;bbar) for all N >= N_0 and all admitted R >= R_0.

**Step 4. Passage to the fields** (continuum-transfer/final/TRANSFER.md, Theorems 1 and 2). The method is that of the preprint; da Silva Junior has a version of this step in Lean. It uses C0 to C6 of 6.1.
- *Lattice input.* By steps 1 and 3, on the cubic torus of period R >= 2R_0 at the coupling of that period, lambda_2/lambda_1 <= exp(-m a_N) and sum_{i>=2} (lambda_i/lambda_1)^(R/a_N) <= kappa_R, where kappa_R -> 0 as R -> infinity and kappa_R does not depend on N.
- *Two inequalities.* The torus state and the vacuum state differ, on a function of a slab, by at most the square root of kappa_R times a variance. In the vacuum state, truncated correlations decay like e^(-mt), with a constant that is again a pair of correlations at separated points.
- *Limit.* These correlations converge, first N -> infinity at fixed R, then R -> infinity. In the limit |S(F^theta tau_t H) - conj(S(F)) S(H)| <= e^(-mt) V(F)^(1/2) V(H)^(1/2), with V(F) = S(F^theta F) - |S(F)|^2. So the vectors made from local fields have no spectrum in (0,m), and the vacuum is unique. No bound on unbounded fields is used here; the text's own proof of the convergence does use such bounds.
- *The rest.* One phase follows because the algebra of phases acts on multiples of the vacuum; decay in all directions from SO(4) covariance; the joint spectrum from the relativistic reconstruction of the text; a finite mass because no field class is lost.
- *q levels.* At most q energies lie below m, the same for all vectors. A point p != 0 of the joint spectrum of a phase with energy below m would give, by Lorentz invariance, a whole interval of energies below m, which is impossible.

**Step 5. One limit for all periods, q = 1** (uniqueness/ML2_PROOF.md; uniqueness/derivative/DERIVATIVE.md). The normalisation of the fields at two periods, at one bare coupling, differs by an amount that is exponentially small in R/a_m at each level, against powers of 1/a_m in the coordinate map. This uses the derivative of one source step in the coupling, derived from the text's bounds at real couplings, and the text's slab bounds for the fields. Together with step 4 the correlations are Cauchy in R. The input is D < 2^-13 at the couplings beta_N(R;bbar), which Lemma 3.1 provides at 2^11 R_0.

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

**The other steps use more.** Steps 2 and 3 use the estimates of one blocking step and Proposition 34.1, with items 1, 2, 3, 7 and 7a of 6.4. Step 5 adds one source step, the slab bounds [p.262, 266] and items 6 and 7c. Step 6 adds reflection positivity [p.260-261], section 5, two bounds of ML1 on the constant per site, and items 4, 5 and 7b. Suppose instead that, for one fixed physical side R_0, the box R_0/a_N is proved to satisfy P <= 0.058 at the couplings beta_N(R;bbar), for unboundedly many R and for infinitely many N at each of them. Then steps 1 and 4 alone give a gap of at least 0.035/R_0, one vacuum and one phase for every limit along these periods (TRANSFER, Theorem 1, which is printed with 1/46, with the lattice input (I_1) taken from Theorem 3.0), and none of the items of 6.4 is used. This form of the implication is earlier: the preprint, Theorems 14 and 15, and da Silva Junior in Lean, for a refinement that the proof chooses. Our Lean theorem has this form too, without the statement on one phase and with 0.07/R_0 (6.2, item 3).

### 6.2 Grades

| Step | Grade | Referee |
|---|---|---|
| Step 1 with 1/46: ratio and tail bounds; a q-level test with other constants | machine-checked for the Wilson partition function (item 1 below) | statements read by one internal referee |
| Theorem 3.0 with 0.058 | paper; and machine-checked for the Wilson partition function (item 1) | paper proof: one, with his own program; Lean statements: being read by a referee |
| The constants 0.035, 1.30, 6.70 under (a); Lemma 3.1 with 0.058; Remark 3.3 | paper; the arithmetic by two or three programs | one, with his own program |
| The test in the form at the end of 6.1 gives a gap of 0.07/R_0 and a unique vacuum | machine-checked, with facts from C0, C1, C2 as assumptions (item 3) | the assumptions and the passage to the limit: one; the other statements: being read by a referee |
| Step 1 with 1/46 for all side ratios; q-level step with the constants of (b); Lemma 3.1 with 1/46 | paper | one each |
| Step 2, Proposition 4.1; step 3 | paper; displayed inputs and prose items | one |
| Step 4 | paper; C0 to C6 | one, for the version cited |
| Step 5 | paper; displayed inputs and prose items | one each |
| Step 6; Proposition 5.2 | paper; displayed inputs and prose items | one for step 6, who repaired five steps; two for Proposition 5.2 |
| Step 7 | paper; theorems of Weyl and Peter-Weyl; depends on our reading of the problem | one |

**What is machine-checked, 1: one box (step-a/final with 1/46, step-a/threshold-058 with 0.058).** The Lean 4 files compile from an empty folder, and the final theorems use only the axioms propext, Classical.choice and Quot.sound. The setting is a compact second countable group, a continuous unitary representation, one coupling b >= 0 and finite periodic boxes; Z is written as an integral over the link variables, and SU(N) and SU(2) are instances. An internal referee compared the statements of step-a/final with the prose and found no false, vacuous or mis-indexed statement. Those of step-a/threshold-058 are being read by a referee.
- The statements are about *weights*: the unique decreasing sequence x_i >= 0 with finite sum and Z(T;w) = sum_i x_i^T for all T >= 1. The transfer operator is not named in Lean. That the nonzero x_i are its nonzero eigenvalues on gauge-invariant functions is a short argument on paper.
- If P(L) <= 1/46 at one L >= 1, then x_i <= e^(-0.0109/L) x_1 for all i >= 2, on the transverse cubes of side 2^(k+1) L and on all transverse boxes with sides at least 2L and within a factor 2 of each other. The sum over i >= 2 of (x_i/x_1)^T is at most 0.9891^(2^k)/90 on these cubes for T >= 2^k L.
- If P(L) <= 0.058 at one L >= 20, then x_i <= e^(-0.01/L) x_1 for all i >= 2, on every transverse box with sides at least 2L, of any shape. For L >= 256 the sum over i >= 2 obeys the bound of Theorem 3.0. P(L) <= 0.030 is enough at every L >= 1, and at L = 2 it is enough that P(2) <= 0.04445; then log(x_1/x_2) >= 0.005. The method is SYLforge's; da Silva Junior had the test with 0.058 in Lean before us.
- step-a/final also has a q-level test, with other constants than (b) (Appendix E).
- *Not covered:* that the test holds at any coupling above 1/8832; boxes with sides below 2L, and with 1/46 also boxes with very unequal sides; an infinite-volume state; a coupling that changes with the size of the box. That the test is necessary for a gap is not claimed.

**What is machine-checked, 2: one transport statement gives a lattice gap (step-a/ladder; one internal referee compared the statements with this paper and redid the induction by hand; the Lean proofs were not read).** Three more files, compiled from a clean copy (the same three axioms; two planted false variants rejected). The theorem is quoted in section 7. For SU(2) its hypothesis is open for d <= 0.2575 and false for larger d (section 8, lower bound on the length).

**What is machine-checked, 3: from the test on one box to the gap of the limit theory (step-b/release).** This is proved in Lean; the statements are being read by a referee. One package of 42 files contains items 1 and 2 and what follows. *Theorem* (`mass_gap_of_test_058`), in the setting of item 1: let R_j -> infinity be a sequence of periods along which the limit theory exists, and R_0 >= 1 an integer. Suppose that for every large j the box L = R_0/a_N satisfies P(L) <= 0.058 at the bare coupling of the period R_j, for infinitely many N. Then, on the Hilbert space reconstructed from the limit, e^(-tH) has norm at most e^(-0.07 t/R_0) on the complement of the vacuum, and the vacuum is unique.
- *Assumed:* the test, which is open, and a list of facts about the construction, the fields of one structure `Construction`. The lattice fields are continuous, of finite range, and exactly covariant under translation and reflection of time (C0, C2); their correlations converge, first in N, then in j, and the limit is continuous in time (C1). We wrote the list down from the text and did not derive it in Lean from the released code. One internal referee compared it with the cited pages and found no false entry (step-b/referee1).
- *Proved, not assumed:* the lattice part; the formula for expectations of functions of a time slab as traces with the transfer matrix (step-b/slab); positivity of the limit state; the passage to the limit; the Hilbert space.
- *Not covered:* that the Hilbert space is larger than the vacuum line; one phase and independence of the sequence of periods; decay in all directions; the joint spectrum; a finite mass; Lemma 3.1; hypotheses (b) and (c) and steps 2, 3, 5, 6, 7; every estimate of the text.
- *State of the check.* All 42 files compiled from an empty folder, with the three axioms, and passed a second time through Lean's kernel. The last step, the planted false variants, passed only in a second run on the same compiled files, after a correction of the script. One complete run from an empty folder is in progress.
- Da Silva Junior's Lean proof is earlier and proves more (Status).

No human has read any of our Lean files.

### 6.3 Caveats on the published Lean release

We read the release of the construction and did not build it. What we found, and what we did not trace: Appendix E.

### 6.4 Dependencies that rest on prose only

These are used but not displayed as statements in the text; internal referees accepted them by reading.
1. **Complex disk for the vacuum step.** The final bounds are displayed [p.215], but their proof [p.212-217] is prose. The rooted bound on the constants F_i(1) before their removal is displayed only for real inputs [(15.6), p.185]. The disk is used in step 2, hence in (a), (b), (c). The bound on F_i(1) enters only the constant per site, hence only (c) and Remark 3.2.
2. **Reset with a free number** in place of the kinetic shift, of absolute value at most 1 [p.187-189]. Used in step 2.
3. **Supports only grow:** each output term contains the supports of all terms it was built from, except in the listed translation sums [p.136, 141, 145-147, 157, 160, 187]. Used in step 2 and for sources.
4. **Reset with a small quadratic perturbation** that vanishes at zero momentum [p.160, 187-188]. Used only for (c).
5. **Mirror average.** Theorem 7.1 and the contraction survive when each family is replaced by its average over point inversion. The text uses such averages itself [p.143, 186, 190] but does not state this. Used only for (c), for the exponent 3/2; without it 5/4.
6. **Sources:** partial sums over output terms obey the same bounds [p.231, 238, 245]; constants are uniform for targets near bbar [p.341-342, 345]. Used only for independence of the periods.
7. **The schedule** of Proposition 2.1 is permitted by the text's wording and not asserted there.
   - 7a. **Locality of a step.** The coefficient of a term with a small support is computed inside that support by rules fixed once on Z^4, so as a function of the coupling, of the input terms with small support and of the shift of the coupling it is the same at every period. We obtained this by going through the operations of one step one by one (ML1 3.1). The text says it for single operations: "each formula uses only tags on its own physical support", "the cover and torus coefficients agree" [p.180, end of the proof of Lemma 14.1]; see also [p.146]. That the list of operations is complete is our reading. Used in step 2, hence in (a), (b), (c), and for sources.
   - 7b. **The array recursion.** That every step map of the arrays is given by the displayed formulas (9.22), (9.36), (9.47) and fixed linear maps is our reading of p.86-109. Used only for (c).
   - 7c. **Where the coupling enters.** That the table in DERIVATIVE, section 2, contains every place where the coupling enters one source step is our reading. Used only for independence of the periods.

Three more items are used only for Remark 3.2. They are items 8 to 10 of Appendix D.

## 7. The open problem

### 7.1 One problem in three forms

For SU(2), with b = 4/g^2 and C_0 = 2.692; forms 1 and 2 are stated in section 3 for every G. Say that *the box T passes at b* if P(T;b) = 2 log Z(T;(2T)^3) - log Z(2T;(2T)^3) <= 1/46 at bare coupling b. The word keeps the older threshold 1/46, which is enough at every size T >= 1. The two thresholds differ only by a fixed factor in the size: if P(L;b) <= 0.058 and L >= 256, then P(n;b) <= 2 e^(-0.01 n/L), so every box n >= 453 L passes at b. (Form 3 with 0.058 also gives a gap at every coupling, if T_0 >= 256: Lean, step-a/threshold-058.)

> **Form 1 (one box at one physical size).** Inequality (a): at one physical side R_0, for all bare couplings beta_N(R_0;b) with |b - bbar| <= eps(R_0) and all fine enough lattices, P(R_0/a_N; .) is below 0.058, with a margin that does not depend on N.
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

*What is earlier.* The ladder, that is the chain of doublings in form 3, is the preprint's. Its Definition 19 (p. 238) asks for the drop 0.2575 at every doubling; its Definition 21 (p. 241) allows a bounded total lag, and on a bounded window of couplings asks only for some positive drop (p. 242). A lag that grows linearly is added here; it can be used only because of the margin 3/2 in form 2. We did not find elsewhere a Lean proof that transport gives a lattice gap.

### 7.3 What a proof must use

- *The nonabelian group.* Forms 2 and 3 fail at large b for Z_2 (low-temperature expansion) and for U(1) (massless phase: Guth; Froehlich and Spencer), for every exponent; both are quoted, not proved here.
- *The uniform Wilson coupling.* A proof of (a) cannot be uniform over position-dependent couplings (core/CORE.md, relative to standard inputs).
- *The value of theta.* With a topological term at theta = pi, its charge defined cell by cell, the SU(2) box has D >= 4 log(4/3) at every even size and every coupling where the partition function is not zero (core/CORE.md, Revision 1). There P(L) > 0.058 at every even L >= 512 (prior-art/overlap/referee1, Proposition H). Perturbation theory and reflection positivity in planes through sites do not see theta. So a proof of (a) that uses only these two would also apply at theta = pi, where (a) is false. For q >= 2 no such obstruction is known.
- *More than positivity (forms like 3).* A. Francescato has a three-dimensional gauge model on SU(2) x (Z/32)^3, reflection positive and with an action linear in the coupling, that satisfies the same starting inequalities as the Wilson theory and violates a rule like transport by a factor above 19 (22 December; we read the statement and did not check it). We know no four-dimensional version. So a proof of transport may have to use something special to the SU(2) Wilson action.
- *Uniformity in b.* With the schedule of Theorem A, b_K is at least about 10^(2.5 x 10^9), with constants put to one. So form 3 cannot be checked by computer one doubling after another.
- *No first-order transition at any coupling (form 3 only).* Form 3 asks for passing boxes on all of [0,b]. At a coupling where two phases coexist P is about log 2 at every large size. For the Wilson action simulations see such a transition for SU(N), N >= 5, and a crossover for N <= 4 (arXiv:2311.10243, arXiv:2306.14319). So for N >= 5 form 3 should be asked only from a coupling above the transition on, with a base window there. Forms 1 and 2 are not affected.

### 7.4 Other open points

Independence of the periods for q >= 2; independence of the schedule and of bbar; the exclusion of all generalised free fields; the estimates of the text, which we did not check; the prose items of 6.4.

## 8. What is known at the two ends

All statements in this section up to the lower bound on the length are for SU(2) at a fixed lattice coupling. They say nothing about the continuum.

**Strong coupling, a small box** (seeds/SEEDS.md; seeds/v2/SEEDS2.md; seeds/v3/SEEDS3.md with seeds/v3/interval/INTERVAL.md). A computer-assisted proof with two programs. One internal AI referee for each part, with computations of his own; the corrections are applied and everything was run again, but no referee has seen the corrected versions. The method is A. Francescato's, who used it in three dimensions (Zenodo 10.5281/zenodo.25188355).

> For every b in (0, 0.91]: P(2;b) = 2 log Z(2;(4,4,4)) - log Z(4;(4,4,4)) <= 0.0444. For b <= 0.8 it is at most 0.02171, which is below 1/46.

At this size 0.0445 is a sufficient threshold (SEEDS, section 2; 0.04445 in Lean, 6.2). So on every periodic box with transverse sides of at least 4 one has log(lambda_1/lambda_2) >= 0.0123 per lattice step, and >= 0.517 for b <= 0.8. Up to b = 0.85 the two programs give 0.04412 and 0.04439, on 21 intervals of b. From 0.85 to 0.91 they give 0.04424 and 0.04397, on 1200 and 600 intervals. There both use the same tables of integrals over two-dimensional layers, computed in double precision with a proved bound for every rounding error; another program, with a different algorithm, confirms the sums. *Where it ends:* at b = 0.92 the bound is 0.064, so the method stops slightly above 0.91. By simulations and estimates, not by proof, the test on this box is itself false above b of about 1.3 to 1.4.

**Strong coupling, a large box** (certificate/CERTIFICATE.md; one internal referee, who used a third program; relative to standard theorems on expansions and correlation inequalities).

> For every 0 <= b <= 0.515 and T = 65536: |16 log Z(T^4;b) - log Z((2T)^4;b)| <= 2 x 10^-8. *Corollary:* log(x_1/x_2) >= 2.7 x 10^-4 per lattice step on the spatial cube of side 2T, for every integer T >= 65536.

The method is a polymer expansion with a criterion, both in the form of the preprint. By a floating-point check a criterion of this form with one constant fails from b = 1.21 on. Simulations place the crossover near b = 2.2. An extension to b <= 0.685 at T = 131072 (certificate/v2/CERTIFICATE2.md, two programs) is not refereed.

**Strong coupling, the work of others.** The preprint has 0.3626 (Proposition 41, Corollary 34; its treatment up to 0.600 is conditional). Larger ranges are claimed in unrefereed preprints that we have not checked: the same box test for b <= 0.6246 on much larger boxes (J. C. da Silva Junior, Zenodo 25303933), and a lattice gap in infinite volume for b <= 0.672487 (Y. Yan, Zenodo 24245672) and, for the state built with free boundaries, for b <= 0.81379 (H. T. Rajabu, Zenodo 25434121). H. T. Rajabu also has a uniform gap and a bound on the same ratio on periodic boxes for b <= 0.45 (12 December; second-hand). In the same normalisation, exponential decay with a unique infinite-volume state is proved for b < 1/12 by Shen, Zhu and Zhu, and an area law for b < 1/6 by Cao, Nissim and Sheffield. So 0.515 is not the largest range of the test on a large box. The range b <= 0.91 above is a different statement from those in infinite volume: a gap on finite periodic boxes, uniform in their size. We derive neither from the other.

**Weak coupling: parts of one block step** (explicit-step/; statements in Appendix G). **No repeated block step exists, and we know no coupling at which one would close.** What is proved concerns pieces of a step that starts from the Wilson measure. The constants do not depend on the volume, but some lines need a torus of a minimal size, stated there. Apart from the first line the couplings go from hundreds to millions:

| Statement | From b = | Status |
|---|---|---|
| Fine plaquettes are bounded as if they were independent (energy-bound) | every b | one internal referee |
| Step with 2^4 cells, first two of three stages: a convexity constant outside bad cells; P(all cells of Y are bad) <= 0.004^abs(Y) (STEP, stage2, energy-bound) | 665 | one internal referee each |
| Step with nested midpoints: exact product form of the fluctuations; first of four sub-steps convex at regular links; an irregular link has probability below 0.01 (kernel, energy-bound) | 1745 to 6980, by the size allowed | one internal referee each |
| One complete midpoint step: a block plaquette has an angle of at least 0.06, 0.12, 0.25 with probability below 4 x 10^-4 (energy-bound) | 17700, 6400, 2400 | one internal referee |
| The same at angle 0.06 after one, two, three steps, in the limit of tori long in all directions (as proved, sides far above 6 x 10^5, 10^7, 5 x 10^8) (frames) | 12000; 145000; 2.7 million | one internal referee, who repeated the sums with his own program; sums in double precision |
| Action after the first sub-step, at block fields with all plaquettes below 0.005 and block sides above 24: b times the classical minimum plus a rest of order b^0 with explicit bounds on its first and second derivatives (effective-action). Their decay with the distance rests on a repair by the referee that has had no second reader | 50000 | one internal referee |

*Missing for a step that can be repeated:* the tail for all later steps, where the open term is the commutator of two electric fluxes at different times on every scale (computed values of its second-order size, times b^2, grow from 0.84 to 1.42 over five steps; whether they converge is not known); the partition function of the fluctuations when some links are irregular; a class of actions that the step reproduces; and the inequality between the two boxes of P, to which nothing here contributes. All these statements have analogues for U(1), so they do not contain the mechanism of the gap.

**A lower bound on the length** (LADDER, Corollary 2, relative to the text). Along the bare couplings of the construction, the least n with S(n;(2n)^3) <= 1/180 has limsup (log n)/b >= C_0. So the exponent allowed in form 2 is at most a factor 3/2 above a proved lower bound. On boxes that are small in physical units a comparison like form 3 is proved, with D in place of P, with the odd block ratio L_m in place of the factor 2 and a drop of at most 0.29 log L_m, and at a fixed reference coupling only for finitely many spacings; no chain that starts at strong coupling contains such a box.

**Between the two ends no method is known,** to us, for any of the three forms; the plan we tried is in section 9, first item. All the ranges named above, from 0.3626 to 0.91, lie within four doublings of form 3 (0.1717 in b for each).

## 9. Limits of some methods

- **Joining the two ends: tried, and it fails in the form stated** (two-ends/TWO_ENDS.md, Revisions 1 and 2). *The theorem* (one internal referee): suppose that exact block steps lead, on both boxes of P, from every large b to reference actions with the same local terms and the same constant per site, up to a remainder that is small on all allowed fields, that the box number of the reference action is below 1/46 with a margin, and that b falls by more than 0.1717 per step on average. Then form 2 holds. The error allowed per block site is about 10^-5 to 10^-6 for boxes with T = 2 to 4. *The measurement* (two-ends/remainder/REMAINDER.md; numerical evidence by one author, not refereed): at b = 2.3, after one sub-step, the remainder per block site is at least 0.18 for every choice of coefficients in a list of 43 local terms. It is too large on typical fields as well: moving one block link changes it by 0.26, where 0.011 is allowed for the whole box. A second program confirms the size of the typical-field number for lists of 2 and 4 terms; the values for 43 terms were not measured again. No b up to 40 was found where the hypotheses hold. So a blocked action is not a short list of local terms plus a remainder that is small on all fields. What this does not exclude: the box number itself may be much less sensitive than this norm, but no method to use that is known to us.
- **Plaquettes bounded as if independent** (independence-bound/INDEPENDENCE.md, Revision 1; one internal referee). For SU(2) this gives b E(1 - (1/2) Re tr U_p) = 3/4 + O((log b/b)^(1/6)) on tori of side at least (b/log b)^(1/3), with constants (for the leading term for U(N) see Chatterjee). It cannot bound the box number uniformly in the coupling, because it holds also for the Ising model in five and more dimensions, where the box number is unbounded (from quoted facts).
- **A logarithmic time in place of a fixed box** (SYLforge, "A logarithmic-time test for a gap in a relativistic limit", 13 December; our reading: prior-art/log-time/LOGTIME.md, Revision 1; one internal referee, who worked from our account and not from the draft). For a gap in every phase it is enough that log(Z(s;R^3)^2/Z(2s;R^3)) at the time s = c log R grows at most like R^alpha, alpha < 1, for infinitely many periods R. Each of (a), (b) and (c) implies this, but it is not a smaller task: it still says that the thermal pressure is at most e^(-const/T), and what we can prove is a bound of order R^3.
- **Curvature of the space of gauge orbits** (SU(2) Hamiltonian lattice in three space dimensions; details in Appendix E). *Refereed* (orbit-curvature/CURVATURE.md, Revision 1): wherever the gap is below 0.35 g^2 the vacuum must cancel the curvature term, and for small g a bound asked at every field fails. *Not refereed* (orbit-curvature/WEIGHTS.md, orbit-curvature/matrix/MATRIX.md): averaged criteria, asked field by field, keep only a fraction of the gap in large volumes at infinite coupling.
- **Two more refereed results are in Appendix E:** one-link properties of the Wilson action, which hold in five dimensions too and so cannot alone exclude a first-order transition in four, if the one reported in five is real; and a case where form 2 holds, the two-dimensional O(4) model, which says nothing by itself about four dimensions.
- **Comparing two spacings by energy shifts** (two-cutoffs/energy-shift/SHIFT.md, Revision 1; one internal referee). There are local models with positive, reflection-positive and lattice-symmetric unit-scale densities that differ by O(a^2) per cell between two spacings, that satisfy the length bound with exactly 3/2 and have two vacua in the limit. So a proof that uses only these properties cannot reach beyond 3/2. Theorem A uses more, a finite coupling and the gauge field, and arguments that use the gauge field itself are not excluded. For smooth densities a spectral-gap bound at one spacing would replace 3/2 by 5/3 or 2. For the densities of the text this is not shown: three hypotheses on the comparison of the large-field sums ((G1) to (G3) there) are missing, and the gradients are not bounded, because the terms carry sharp good-set indicators.
- **Numerical evidence, which proves nothing** (evidence/EVIDENCE.md; not refereed). From published SU(2) data, a spectrum model and small simulations, every drop per doubling that we can estimate, from T = 2 -> 4 to 16 -> 32, is above 0.18; the smallest is 0.220, at T = 10 -> 20 near b = 2.45, and 0.199 with errors taken in the worst way. For sizes 6 to 12 the data contradict the full one-loop drop 0.2575. They do not reach the sizes of the chain that starts from the base box quoted in 7.2 (1012 at b = 1/3).

## 10. Where the full proofs are

| Topic | File | Internal referee | Earlier work by others |
|---|---|---|---|
| Proposition 2.1; section 5 | paper/APPENDIX.md, A and B | two | |
| Step 1 | paper/APPENDIX.md, H; prior-art/overlap/OVERLAP.md 1 to 3; weak-target/TARGET.md 2.1; cover-groups/COVER.md 5; TRANSFER 3; step-a/final and step-a/threshold-058 (Lean) | one each; threshold-058: being read by a referee | OpenAI, Sussman and Alpoege (three dimensions), Grover, the preprint (Theorems 11, 12, 67), Maloney, rStation note 4, SYLforge; q levels: SYLforge |
| Steps 2, 3; Remark 3.2 | two-periods/ML1_PROOF.md; continuum-transfer/B_PROOF.md 5; two-periods/unequal/UNEQUAL.md | one each | not found; convergence in three dimensions: Sussman and Alpoege, Theorem BM |
| Step 4 | continuum-transfer/final/TRANSFER.md; step-b/release (Lean) | one; Lean: see 6.2 | the preprint, Lemmas 12, 14, Theorems 14, 15, and version 5, Section 13.3 (not read by us); da Silva Junior (Lean); a conditional form: SYLforge |
| Step 5 | uniqueness/ML2_PROOF.md; uniqueness/derivative/DERIVATIVE.md | one each | in three dimensions: Sussman and Alpoege, Theorem BK |
| Step 6 | two-cutoffs/TWO_CUTOFFS.md with its referee report | one | one cutoff decides, in three dimensions: Sussman and Alpoege, Theorem BM |
| Step 7 | COVER 1-3 | one | the preprint, Theorem 15, for all groups directly; da Silva Junior |
| Remark 3.3 | information/INFORMATION.md; OVERLAP 5 | one each | the preprint, Proposition 123, Theorem 63; SYLforge |
| Section 7 | step-a/ladder (Lean); ladder/LADDER.md; prior-art/referee1/REPORT.md 2 | one each for the first two; the third is itself a referee report | the preprint, Definitions 19, 21, Theorem 57; a three-dimensional counter-model to a similar rule: Francescato |
| Section 8, strong coupling | seeds/SEEDS.md; seeds/v2/SEEDS2.md; seeds/v3/SEEDS3.md; seeds/v3/interval/INTERVAL.md; certificate/CERTIFICATE.md | one each | Francescato (method, three dimensions); the preprint, Proposition 41, Corollary 34; da Silva Junior; Yan; Rajabu |
| Section 8, weak coupling | explicit-step/STEP.md; in explicit-step/: stage2, kernel, energy-bound, frames, effective-action | one each | |
| Section 9; Appendix E | as named there | as stated there | |

**References.** OpenAI, "Continuum Yang-Mills theory", 15 November 2026; "Sharp mass bounds for the two-dimensional O(4) model" and a manuscript on the Haldane gap (OpenAI Math Release, October 2026). Works of 2026 on the box test and on strong coupling, with identifiers: Appendix F. J. L. Nielsen, PhilArchive NIETOA-3. Status sheet YM-Mass-Gap-Status_2026-11-30, nLab (no author named). A. Jaffe, E. Witten, "Quantum Yang-Mills theory" (problem description). H. Shen, R. Zhu, X. Zhu, arXiv:2204.12737. S. Cao, R. Nissim, S. Sheffield, arXiv:2509.04688. S. Chatterjee, leading term of the Yang-Mills free energy (read as restated in arXiv:2511.07297v2). V. Moncrief, A. Marini, R. Maitra, arXiv:1809.06318. M. Creutz, Phys. Rev. Lett. 43 (1979) 553; A. H. Guth, Phys. Rev. D 21 (1980) 2291; J. Froehlich, T. Spencer, Commun. Math. Phys. 83 (1982) 411 (these three quoted, not opened by us). Data for section 9: arXiv:2106.00364, 1612.07347, 1505.01106, hep-th/9812187, hep-lat/9207010.

Classical sources, quoted and not opened by us for this paper: M. Luescher, Commun. Math. Phys. 54 (1977) 283; K. Osterwalder, E. Seiler, Ann. Phys. 110 (1978) 440; G. 't Hooft, Nucl. Phys. B 138 (1978) 1; E. T. Tomboulis, L. G. Yaffe, Commun. Math. Phys. 100 (1985) 313; R. L. Dobrushin, S. B. Shlosman, J. Stat. Phys. 46 (1987) 983; S. Knabe, J. Stat. Phys. 52 (1988) 627; F. Martinelli, E. Olivieri, Commun. Math. Phys. 161 (1994) 447 and 487; T. Balaban, papers on renormalisation of lattice gauge theories, Commun. Math. Phys., 1984 to 1989 (from 95 (1984) 17 to 122 (1989) 355).
