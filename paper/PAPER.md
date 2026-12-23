# A box criterion for a mass gap in a construction of four-dimensional Yang-Mills theory

Tenth version, 23 December 2026. Changes: CHANGES.md. Version 3 and versions 5 to 9 are kept as PAPER_v3.md and PAPER_v5.md to PAPER_v9.md for the record. APPENDIX.md has three proofs (Proposition 2.1, section 5, Theorem 3.0), a list of words, a dated list of earlier work, and details.

**Status, stated first.**
- **The mass gap is not proved here.** We prove an implication. Take one periodic box of fixed physical size. Suppose that one quantum state dominates it, in the sense that one ratio of partition functions is close to 1, on all fine lattices and in a small window of couplings. Then one state dominates every larger box, and the continuum theory built from these lattices has a mass gap. The "if" is open, and we know no method for it. Most of the implication is not new (*Prior art* below).
- **No outside mathematician has checked this work.** The arguments were written with AI systems. "Refereed" below always means: read by one internal AI referee. What was not refereed is marked. Versions 1, 2, 4, 6, 8 and 9 of this paper were read as a whole by one such referee each (referee1 to referee6); another read the threshold 0.058 and our account of earlier work (prior-art/overlap/referee1). The corrections after the last report have not been read again.
- Everything about the continuum is relative to OpenAI, "Continuum Yang-Mills theory", 15 November 2026 ("the text", cited [p.N]), which is not peer reviewed, as far as we know. Its theorems and estimates are taken as given and were not checked by us. Two outside works concern OpenAI's Lean release of October 2026, not the text: a replay that reports success (Y. Liu, Zenodo 24639604; abstract only) and an objection (J. L. Nielsen, PhilArchive NIETOA-3, November 2026). In our reading (sources/OBJECTION_NIELSEN.md) the substantial points of the objection are that uniqueness of the infinite-volume limit is not proved and that generalised free fields are not all excluded. On the first: under hypothesis (a) or (c) of section 3 the limit does not depend on the sequence of periods, for one fixed renormalisation schedule and one fixed coupling at unit scale. The second is not addressed here. A status sheet on nLab (30 November 2026, no author named) lists agreement of the construction with standard perturbation theory, which the problem description asks for, as under review by others.
- **Prior art. Most of the implication is not new.** That a condition on one finite box can force a gap on all larger ones is classical (Knabe; Dobrushin and Shlosman; Martinelli and Olivieri), and so is the use of ratios of torus partition functions as a sign of a gap ('t Hooft; Tomboulis and Yaffe). The form used here asks that P(L) = 2 log Z(L;(2L)^3) - log Z(2L;(2L)^3) be small, where Z is the partition function of the periodic box with the given time side and transverse sides. P(L) is never negative, and zero exactly when a single state carries the whole partition function. This test of purity goes back to OpenAI's manuscript on the Haldane gap (September 2026; known to us through later authors). E. Sussman and L. Alpoege have it for SU(2) gauge theory in three dimensions (1 November), T. Grover for quantum lattice systems in every dimension (arXiv:2611.07400, 5 November). For gauge theory in four dimensions, with this pair of boxes, it is in D. Bhattacharjee, U. Bhattacharya, J. M. Lockwood, T. Romanov, I. J. Sessford and S. Singha Roy ("the preprint", preprints.org 202611.1282, v1 12 November, v4 8 December 2026; threshold 1/4097; theorem numbers below are those of v4), in M. Maloney (28 November; for SU(3), 1 - e^(-P) <= 1/48, that is P <= 0.02105; abstract only) and in SYLforge ("An information test on one Wilson torus", 13 December; 0.058 for sides of at least 256 sites, the best value we know, which we use here). K. Remondiere (16 November) and rStation note 4 (2 December) have it on cubes.
  The passage to the continuum fields is in the preprint (Theorems 14, 15), whose version 5 treats constructions such as OpenAI's (Section 13.3; **we have not read it**, only its description). SYLforge has the whole implication on paper: a box of bounded physical size that passes at arbitrarily large periods and arbitrarily fine lattices gives a gap in every phase, under a list of assumptions on the limit ("Exterior powers and gaps above a finite band", 13 December, Section 10). Our Lean theorem (6.2) has the same order of limits and the same quantifiers, and also takes the facts on the construction as assumptions. J. C. da Silva Junior (16 to 22 December) has a Lean proof, over the November construction and for every gauge group in it, that a box of bounded physical size passing at the couplings of infinitely many periods gives a gap and one phase for a suitable refinement; with the threshold 0.058, credited there to SYLforge, since 21 December. This is more than we prove in Lean; we read the statements and did not build the files. A test for at most k low levels, with at most k phases, is in the same draft of SYLforge and in "Six tori and a bound on the number of vacuum phases" (13 December).
  In three dimensions, Sussman and Alpoege (manuscript YM3_II) have the whole pattern for SU(2): from one box inequality one limit for every order of the limits, one vacuum, a gap and an area law (Theorem BK), and one cutoff that decides (Theorem BM). The authors say that the text has not been satisfactorily vetted.
  None of these works is peer reviewed, as far as we know. For Yang-Mills theory in three and four dimensions the box inequality is open at weak coupling in all of them. In OpenAI's models in one and two dimensions it is part of what is proved.
  **Not found by us elsewhere, for four dimensions:** the comparison of two periods at one bare coupling, so that one period on a small window of couplings is enough; convergence of the box number; independence of the sequence of periods; the comparison of two lattice spacings with the exponent 3/2; and a Lean proof that the transport statement of section 7 gives a lattice gap. This is the result of a limited search (Appendix F). **We make no claim of novelty for anything in this paper.**

## 1. Introduction

The text constructs local fields on R^4 as limits of Wilson lattice measures, which it controls by repeated block averaging. Block averaging for lattice gauge fields in this sense goes back to T. Balaban (1984 to 1989). The lattice spacing goes to zero at a fixed period R, and then R goes to infinity along a subsequence. The text claims no mass gap, and no independence of the subsequence.

On a periodic box the partition function is, in each axis direction, the trace of a power of a positive transfer operator (Luescher; Osterwalder and Seiler). If one state dominates that trace on one box, positivity and the freedom to choose the time axis force one state to dominate on all larger boxes, with a rate: that is a gap. Three things must then be supplied:

1. The bare coupling depends on the period. A test at one period must be carried to the couplings used at all later periods (step 2).
2. The test should be allowed on the lattice, with a rate that need not be sharp. This needs a comparison of two lattice spacings (step 6).
3. The lattice gap must pass to the renormalised fields (step 4). We follow the method of the preprint (its Lemmas 12 and 14).

*Reading guide.* The statement: section 3. What is missing: sections 7 to 9. What each step rests on, and what is in Lean: section 6. Words of the text: Appendix C. Who had what, and when: Appendix F. Complete proofs here: Propositions 2.1 and 5.2, Theorem 3.0 with the constants of the Main Theorem, and Lemma 3.1; they quote a finite computation for L <= 255 and the earlier version of Theorem 3.0 (TARGET.md), both also in Lean, and Proposition A of B_PROOF.md. The other steps are outlines; their proofs are in the files of section 10. File names are relative to the project folder, and short names such as TRANSFER or ML1 are the files listed there; in each file the final "Revision" section replaces earlier text.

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
- *Two meanings of b.* In D_b(n), S, X(b), P(T;b) and Theorem 3.0, b is the bare coupling. In beta_N(R;b), P_N(R;b), D_N(R;b) and wherever |b - bbar| occurs, b is the running coupling at unit scale; the bare coupling is then beta_N(R;b).

## 2. The schedule

The *schedule* is the list of the choices made at each blocking step: the block ratio L_m, the orders of smoothing and expansion, and the constants fixed after them. The text allows finitely many extra requirements at each step and keeps earlier ones [p.194-196, 211-212, 215, 400-402]. The proofs below ask for requirements of five kinds, listed in Appendix A: **rules** for the choices inside a blocking step, made once on Z^4 for all periods and spacings; **orders** of smoothing, expansion and differentiation; **lower bounds on the block ratios** L(j); **delays**, by which each constant fixed after L is at most a small power, or a multiple, of the running coupling; and **thresholds** for bbar and for the period, R >= R_*.

One quantity enters the statements. A larger period changes each blocking step a little. theta_m(R), m >= 1, bounds this change at level m, and eps(R) below bounds the total effect on the coupling at unit scale. (Precise form: Proposition 4.1.) The theta_m are sums of exponentials that decrease in R, fixed by the schedule, and theta_m(R) <= K' bh_m exp(-R e^(s_(m-1))/(K' bh_m)). With aa_m as in Proposition 4.1 put Theta_m(R) = sum_{j > m} theta_j(R) and

    U_0(R) = Theta_0(R) + (4/3) sum_{j >= 1} aa_j Theta_j(R)  <=  3 sum_{j >= 1} j theta_j(R),        eps(R) = (20/17) U_0(R).

So eps(R) falls exponentially in R. **Condition Win** on a period R_0: eps(R_0) < r_b/2 and eps(R_0) <= bbar/8.

**Proposition 2.1.** There are one schedule, one value bbar and one trajectory (bare couplings beta_N(R;bbar) for all N and admitted R) for which all conditions used below hold together.

*Idea.* In the order of choice, all conditions on L(j) at its own place are lower bounds. Conditions that bound L_m from above compare a fixed number with one that grows along the trajectory, so they are delays. The table of conditions and the proof are in Appendix A; three internal referees read the proof. The text permits this schedule but does not assert it.

## 3. The theorem

Fix the schedule and trajectory of Proposition 2.1.

**(a) One box.** For one admitted R_0 with condition Win:

    limsup_{N -> infinity}  max over |b - bbar| <= eps(R_0) of  P_N(R_0;b)  <  0.058.

Here b runs over couplings at unit scale; the lattice partition functions are taken at the bare coupling beta_N(R_0;b). The window is there because the same bare coupling, used at a larger period, ends at a slightly different b. In words: on this window and for all large N, the ratio Z((2R_0)^4)/Z(R_0,(2R_0)^3)^2 stays above a number larger than e^(-0.058) = 0.9436. The same bound with D_N in place of P_N is enough. On the lattice it needs a box whose short side R_0/a_N has at least 17 steps, and 256 for the bound on all higher levels together (Theorem 3.0). Here R_0/a_N tends to infinity with N, so this costs nothing.

**(a') The same test at the later couplings.** For one integer R_0 >= 1, admitted or not, for unboundedly many periods R and for infinitely many N at each of them, P(R_0/a_N) <= 0.058 at the bare coupling beta_N(R;bbar). By step 3 of section 4, (a) implies (a'). (a') alone gives the gap, one vacuum and one phase along these periods, but not independence of the periods (6.1).

**(b) A different test, with q levels.** For one q >= 1 and one admitted R_0 with condition Win, put rho_N(j;w;b) = Z(jR_0; wR_0)/Z(R_0; wR_0)^j at bare coupling beta_N(R_0;b), and

    X_q = limsup_{N -> infinity}  max over |b - bbar| <= eps(R_0) and w in {1,...,B(q)}^3 of
          (1/(q+1)!) sum_{pi in S_{q+1}} sgn(pi) prod_{cycles c of pi} rho_N(|c|;w;b).

Require X_q < tau_q := (2q)^-(q+1) A(q)^-6, where B(q) = q + K(q) - 1, A(q) = 3 * 9^B(q) (2q(q+1))^(q+1), and K(q) = 2, 10, 51 for q = 1, 2, 3 is the number of monomials prod_c y_{j(c)}(c), c running over the parts of a partition of q+1 and 1 <= j(c) <= q. In words: at most q transfer levels matter on these boxes. (If t_1, t_2, ... are the shares of the levels in Z(R_0;wR_0), the signed sum is the elementary symmetric function e_(q+1)(t), which vanishes when only q shares are nonzero.) For q >= 2 neither (a) nor (b) implies the other at the same size. For q = 1, (b) implies (a) at the same R_0, because the sum at w = (2,2,2) is (1 - e^(-P))/2; then all conclusions under (a) hold. The numbers tau_q are about 10^-22 and 10^-87 for q = 1, 2, so (b) is a target for a proof, not for a computer. SYLforge's test for several levels has better constants.

**(c) A length bound on the lattice.** For the Wilson theory of G~ there are b_*, C, p and a function X(b) with D_b(n) <= C (1+b)^p n^p exp(-n/X(b)) for all b >= b_* and all n, and

    limsup_{b -> infinity}  log X(b)/b  <  (3/2) C_0.

For SU(2) this holds if X(b) <= C exp(sigma b) with sigma <= 4.037 (the exact bar is 18 pi^2/44 = 4.0376); asymptotic freedom predicts 2.692. It suffices to bound torus traces, because D_b(n) <= 30 max of S(n;w) over w in {n,2n}^3. A bound on lambda_2/lambda_1 alone, or a gap on the infinite lattice, does not imply (c) by the arguments given here.

**Main Theorem (conditional).** Let G be compact, connected and simple.

*If (a) or (c) holds,* then as R -> infinity through all admitted periods the correlations at bbar converge to one theory on R^4. It has a unique vacuum and one phase. For some m > 0 its Hamiltonian spectrum lies in {0} u [m, infinity), its joint spectrum lies in {0} u {p^2 >= m^2, p^0 > 0}, and truncated correlations of separated clusters decay like e^(-m|x|) in every Euclidean direction. Its mass is finite.
- Under (a): m >= 0.07/R_0, proved on paper (Appendix H, end of step 8) and, from (a'), in Lean. With one use of the closing step the numbers are 0.035/R_0 at 0.058, 1.30/R_0 if the bound in (a) is 1/46, and 6.70/R_0 if it is 2^-13 (Appendix H). All are refereed.
- Under (c): m >= 6.70/M for some finite period M, which is not explicit.

*If (b) holds,* then every limit theory extracted along a sequence of admitted periods is a mixture of at most q^2 phases. Each phase has a unique vacuum and a gap m >= log(tau_q/X_q)/(q R_0). Independence of the sequence of periods is not claimed for q >= 2.

The Hilbert space is the closed span of the words of local gauge-invariant fields at positive times; nothing is said about states that these fields do not generate from the vacuum. In each case the theory (each phase, under (b)) satisfies, for G, the conditions of Jaffe and Witten on R^4 in the reading of cover-groups/COVER.md 1.2, with non-triviality in the sense of the text: no field class is lost in a phase [p.23], and the identifications with free fields named in its Propositions 92.1 and 93.1 are excluded [p.750, 754]. The text does not claim to exclude every generalised free field [p.750].

Units: R_0 is measured in a_0 = 1, the scale at which the inverse coupling is bbar. R_*, r_b, eps(.), M come from "sufficiently large" choices in the text and have no numerical values.

> **Theorem 3.0 (one box; SYLforge, "An information test on one Wilson torus", 13 December 2026, Theorem 2; proof in our notation: APPENDIX.md, H; also in Lean, 6.2).** Fix one bare coupling b >= 0. Let P(L) <= 0.058 for one L >= 256. Then S(s;w) <= e^(-0.01 s/L) for all integers s >= L and all integer w in [2L,2s]^3, and lambda_2/lambda_1 <= e^(-0.01/L) on every transverse box with all sides at least 2L.
> *Smaller boxes (the same proof and a finite computation, by two programs and in Lean):* the bound on lambda_2/lambda_1 holds for 17 <= L <= 255 too, and P(L) <= 0.030 is enough for a gap at every L >= 1. For L = 17, 18, 19 the constant 0.01 is checked by three programs and not in Lean, which has 0.001 there. SYLforge's own table has the thresholds 0.030, 0.044, 0.049, 0.052 at L = 1, 2, 3, 4 and 0.055 for L >= 64; the statement for every size in between is ours.
> *Earlier version, for every L >= 1 (weak-target/TARGET.md, Theorem 2; machine-checked, 6.2):* if P(L) <= 1/46, then s = S(L;(2L)^3) <= 0.01099 and S(2^k L;(2^(k+1) L)^3) <= (90 s)^(2^k)/90 for all k >= 0. Hence lambda_2/lambda_1 <= e^(-0.0109/L) on every transverse cube (2^(k+1) L)^3.

Only two facts about the theory are used: Z(n;w) = sum_i lambda_i(w)^n with lambda_i >= 0, and Z depends only on the set of its four sides. With other constants the theorem is Theorems 11 and 12 of the preprint.

*Constants in the continuum* (APPENDIX.md, H, step 8). For a box of fixed physical size L tends to infinity with N, and the same proof gives the numbers of the Main Theorem. Let p be the left side of (a) and p < 0.0594. Then m >= F(r)/R_0, where r is the root in (0, 1/4] of 2 log(1+r) - log(1+r^2) = p, and F(r) = -log r - 3 ((1+r)/(1-r)) [(1+r^2) log(1+r)/r - r log r]. This proof cannot reach beyond 0.0594. Used again at larger sizes, its last step gives a better number (Appendix H, end of step 8).

**Lemma 3.1 (one internal referee for each part).** At one bare coupling let P(L) <= 1/46, L_k = 2^k L, gamma = 0.01095. Then for k >= 10: D(L_k) <= 1.21 e^(-gamma 2^k) < 2^-13, and S(L_k;w) <= 2401 e^(-gamma 2^k) for all integer w in [L_k, 4L_k]^3.
*With 0.058:* if P(L) <= 0.058 and L >= 256, then D(n) <= 30 e^(-0.01 n/L) for all n >= 2L. For n >= 1250 L this is below 2^-13, and S(n;w) <= 60000 e^(-0.01 n/L) for all integer w in [n,4n]^3 (APPENDIX.md, H, step 9).

*Proof of the first part.* Theorem 3.0, earlier version, gives S(L_k;(2L_k)^3) <= (90 s)^(2^k)/90 with 90 s <= 0.9891 <= e^-gamma. Since P <= 2S, P(L_k) <= e^(-gamma 2^k)/45, which is <= 1/108 for k >= 7. Proposition A(i) of continuum-transfer/B_PROOF.md, D(2r) <= 2431 P(r)^2 if P(r) <= 1/108, gives D(L_k) <= (2431/2025) e^(-gamma 2^k) for k >= 8. For k >= 10 this is at most 1.7e-5, below 2^-13. Proposition A(iii) there gives S(L_k;w) <= 2000 D(L_k). QED

So one box with P(L) <= 1/46 at coupling b bounds D_b(n) by 30 * 2401 * exp(-gamma n/(2L)) for all n >= 2^10 L; for smaller n one has D_b(n) <= 192 b n^4. Together this is the trace bound asked in (c), with X(b) = 2L/gamma (explicit-step/referee1/REPORT.md, R2).

**Remark 3.2 (limits).** The box numbers in (a) and (b) converge as N -> infinity, uniformly on the window (two-periods/unequal/UNEQUAL.md, Theorem V; B_PROOF, Theorem B2). So (a) and (b) are each one inequality in the continuum. The Main Theorem does not use this.

**Remark 3.3 (tests on one torus; information/INFORMATION.md, Theorem 1 with Revision 1).** Let tv be the total variation distance between the joint law of the spatial links on two opposite time slices of the torus R_0 x (2R_0)^3 and the product of its marginals. "limsup_N of the maximum of tv over the window is below 1/70" can replace the inequality in (a), with the same conclusions; so can "the mutual information of the two slices is below 0.029" (SYLforge). Neither is a weaker condition than (a). (Constants: OVERLAP, Theorem 4. They need R_0/a_N even; it is, because R_0 is a multiple of 4.)

## 4. Outline of the proof

**Step 1. One box controls all larger boxes** (OVERLAP section 1; TARGET 2.1; COVER 5.1-5.4; TRANSFER section 3); the constants of (b) are those of TRANSFER, 3.4. Reading a box with either side as time expresses the change of P under enlarging a side by quantities already small. Let S be the sum of (lambda_i/lambda_1)^L over all levels but the first. Making the three transverse sides twice as long multiplies S by about 2^3 = 8 (by at most 9.4 when S <= 1/90). Doubling the time side then squares it, which gives at most 90 S^2. This is below S when S < 1/90, and P <= 1/46 gives S <= 0.01099 < 1/90. Growing the box by about one site at a time wastes less and allows 0.058 (SYLforge). For q levels the tail is replaced by the elementary symmetric function e_{q+1} of the eigenvalues, and extrapolation in a side by an inequality for sums of K(q) exponentials that does not depend on how close the levels are.

**Step 2. One bare coupling at two periods** (two-periods/ML1_PROOF.md; B_PROOF 5.2).

> **Proposition 4.1** (relative to the text and to items 1, 2, 3, 7 and 7a of 6.4). Fix the schedule of Proposition 2.1. Let R <= R' be admitted periods, R with condition Win. Run both periods from one bare coupling at the same depth N, and let one of the two trajectories reach unit scale with end point within r_b/2 of bbar. At level m call a support *small* if its diameter is less than kappa_m R/a_m lattice steps, kappa_m = 1/20 + (a_0 + ... + a_(m-1))/R, which lies in [1/20, 1/10); the same bound is used at both periods. Let d_m be the absolute difference of the two running couplings at level m. Let Delta_m be the norm of the text [p.44-45], divided by its caps, of the difference of the two families of terms with small support. Then d_N = Delta_N = 0,
>
>     Delta_{m-1} <= Delta_m/3 + d_m/(4 zeta_m) + theta_m(R),
>     d_{m-1}     <= d_m + (4 aa_m/3) Delta_m + (aa_m/zeta_m) d_m + theta_m(R),
>
> so d_m <= eps(R) for all m, and both trajectories exist down to unit scale. The bound does not depend on N or R'.

Here zeta_m = c_* bh_m^(1-e) and aa_m = bh_m^(-1/10+nu), with small fixed e, nu > 0 and e + nu < 1/10. *Reason.* One blocking step cuts its kernels at a finite range and computes each term from data on its own support, by rules fixed once on Z^4. So the coefficient of an output term with small support is the same function, at every period, of the running coupling, of the input terms with small support and of the shift of the coupling (6.4, item 7a); the values may differ, by what d_m and Delta_m measure. The fluctuations that a step integrates are massive, which makes the terms with long supports exponentially small. Only a few quantities per step are sums over all translates in which long supports occur: the shift of the coupling and two parts of the constant per site. There the long supports cost a factor that is exponentially small in R (ML1). The coupling is not contracted, but its errors are summable.

**Step 3. The test at R_0 serves every later period.** For R >= R_0 step 2 gives beta_N(R;bbar) = beta_N(R_0;b') with |b' - bbar| <= eps(R_0). So b' is in the window, whatever N and R are. By the limsup form of (a) or (b) there is one N_0 such that for all N >= N_0 and all b in the window the lattice test holds at side R_0/a_N at the coupling beta_N(R_0;b). Hence it holds at beta_N(R;bbar) for all N >= N_0 and all admitted R >= R_0.

**Step 4. Passage to the fields** (continuum-transfer/final/TRANSFER.md, Theorems 1 and 2). The method is that of the preprint; for SYLforge and da Silva Junior see Status. It uses C0 to C6 of 6.1.
- *Lattice input.* On the cubic torus of period R >= 2R_0 at the coupling of that period, lambda_2/lambda_1 <= exp(-m a_N) and sum_{i>=2} (lambda_i/lambda_1)^(R/a_N) <= kappa_R, where kappa_R -> 0 as R -> infinity and kappa_R does not depend on N.
- *Two inequalities.* The torus state and the vacuum state differ, on a function of a slab, by at most the square root of kappa_R times a variance. In the vacuum state, truncated correlations decay like e^(-mt), with a constant that is again a pair of correlations at separated points.
- *Limit.* These correlations converge, first N -> infinity at fixed R, then R -> infinity. In the limit |S(F^theta tau_t H) - conj(S(F)) S(H)| <= e^(-mt) V(F)^(1/2) V(H)^(1/2), with V(F) = S(F^theta F) - |S(F)|^2. So the vectors made from local fields have no spectrum in (0,m), and the vacuum is unique. No bound on unbounded fields is used here.
- *The rest.* One phase follows because the algebra of phases acts on multiples of the vacuum; decay in all directions from SO(4) covariance; the joint spectrum from the relativistic reconstruction of the text; a finite mass because no field class is lost.
- *q levels.* At most q energies lie below m, the same for all vectors. A point p != 0 of the joint spectrum of a phase with energy below m would give, by Lorentz invariance, a whole interval of energies below m, which is impossible.

**Step 5. One limit for all periods, q = 1** (uniqueness/ML2_PROOF.md; uniqueness/derivative/DERIVATIVE.md). The normalisation of the fields at two periods, at one bare coupling, differs by an amount that is exponentially small in R/a_m at each level, against powers of 1/a_m in the coordinate map. This uses the derivative of one source step in the coupling, derived from the text's bounds at real couplings, and the text's slab bounds for the fields. Together with step 4 the correlations are Cauchy in R. The input is D < 2^-13 at the couplings beta_N(R;bbar), which Lemma 3.1 provides at 2^11 R_0.

**Step 6. From (c) to (a)** (two-cutoffs/TWO_CUTOFFS.md). *Theorem A:* for every alpha < 2 and N >= K >= K_1, all b with |b - bbar| <= eps(M), and M a multiple of a fixed integer with M >= C s_K and C M^4 a_K^alpha <= 1,

    |D_N(M;b) - D_K(M;b)| <= C M^4 a_K^alpha.

Both depths are run from their bare ends to the *same* coupling at unit scale, so only differences of data enter, and these contract by about L_m^-2 per step. The loss is linear in the volume M^4, because signed large-field sums are compared after integration, with reflection positivity and a gauge-field filling lemma that needs G~ simply connected. There are two demands on the box side M: long compared with X, so that D_K is small, and short compared with a_K^(-1/2), so that Theorem A carries this to finer lattices. Both are possible when X is shorter, by a power of a_K, than a_K^(-3/2) lattice steps. This is where 3/2 comes from. Now let X(b) <= exp((3/2 - delta) C_0 b), and take M close to a_K^-z with z < 1/2 close to 1/2. The bare coupling is (1+o(1)) s_K/C_0 [p.197], so the lattice side M/a_K = a_K^-(1+z) exceeds X by a positive power of a_K^-1. Hence D_K(M;b) -> 0 on the whole window while M^4 a_K^alpha -> 0. For one such K this gives D_N(M;b) <= 2^-14 for all N >= K on the window, which is (a) with R_0 = M and with 2^-13. The bound (c) is used only at this K, on one short interval of couplings.

**Step 7. From G~ to G** (COVER 1-3). Gauge transformations and bundles on R^4 lift to the cover, and the invariant polynomials are the same, so a theory for G~ is a theory for G in the reading above. We do not prove that the lattice theory with G-valued links has the same limit.

## 5. A rate for the prescribed arrays

Theorem A uses a rate at which the prescribed data of depth K (a metric, through its kernel ell, and arrays r_2, r_3, r_4) approach those of depth N. The text proves convergence by normal families, without a rate for the arrays [Prop. 18.2, p.204-206].

**Proposition 5.2.** Under the lower bounds on L(j) and the delays of section 2, for every eta in (0,1/4], q = 2, 3, 4, and N >= K >= m, in the path norm (9.2) of the text,

    |r_q(N,m) - r_q(K,m)|  <=  C_eta bh_K^(1/4) (a_K/a_m)^(2-eta).

*Idea.* The linear data (metric, its inverse, ell, the stationary column; symbols in Appendix B) differ by C_J (1+K-m)(a_K/a_m)^2 (Lemma 5.1): all factors that depend on the depth are even in the momentum. The displayed recursions of the arrays are finite sums of products, so differences of outputs are bounded by differences of inputs, and inherited terms contract by L_m^-2. Full proof: Appendix B. *Status:* three internal referees; relative to the displayed formulas and to item 7b of 6.4. Floating-point checks of the linear data agree with the rate; the array recursion was not tested numerically.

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

**The other steps use more.** Steps 2 and 3 use the estimates of one blocking step and Proposition 34.1, with items 1, 2, 3, 7 and 7a of 6.4. Step 5 adds one source step, the slab bounds [p.262, 266] and items 6 and 7c. Step 6 adds reflection positivity [p.260-261], section 5, two bounds of ML1 on the constant per site, and items 4, 5 and 7b. If (a') is proved directly, steps 1 and 4 alone give a gap of at least 0.07/R_0, one vacuum and one phase for every limit along its periods (TRANSFER, Theorem 1, printed there with 1/46; the lattice input (I_1) is Theorem 3.0), and none of the items of 6.4 is used. This form of the implication is earlier: the preprint, Theorems 14 and 15; SYLforge, Section 10; da Silva Junior in Lean. Our Lean theorem has it without the statement on one phase (L3 in 6.2).

### 6.2 Grades

| Step | Grade | Referee |
|---|---|---|
| Step 1 with 1/46: ratio and tail bounds; a q-level test with other constants | machine-checked for the Wilson partition function (L1) | statements read by one internal referee |
| Theorem 3.0 with 0.058 | paper; and machine-checked for the Wilson partition function (L1) | paper proof: three, with their own programs (overlap/referee1, referee4, referee5); statements in Lean: one |
| The constants 0.07, 0.035, 1.30, 6.70 under (a); Lemma 3.1 with 0.058; Remark 3.3 | paper; the arithmetic by two or three programs | three, with their own programs (the same); for 0.07 one (referee6), with his own program |
| (a') gives a gap of 0.07/R_0 and a unique vacuum | machine-checked, with facts from C0, C1, C2 as assumptions (L3) | statements: one each for the assumptions with the limit, the lattice part, and the rest; one for the final form |
| Step 1 with 1/46 for all side ratios; q-level step with the constants of (b); Lemma 3.1 with 1/46 | paper | one each |
| Step 2, Proposition 4.1; step 3 | paper; displayed inputs and prose items | one |
| Step 4 | paper; C0 to C6 | one, for the version cited |
| Step 5 | paper; displayed inputs and prose items | one each |
| Step 6; Proposition 5.2 | paper; displayed inputs and prose items | one for step 6, who repaired five steps; three for Proposition 5.2 |
| Step 7 | paper; theorems of Weyl and Peter-Weyl; depends on our reading of the problem | one |

L1 to L3 are the three Lean results described below. "Prose items" are those of 6.4. "Steps" are those of section 4.

**L1: one box (step-a/final with 1/46, step-a/threshold-058 with 0.058).** The Lean 4 files compile from an empty folder, and the final theorems use only the axioms propext, Classical.choice and Quot.sound. The setting is a compact second countable group, a continuous unitary representation, one coupling b >= 0 and finite periodic boxes; Z is written as an integral over the link variables, and SU(N) and SU(2) are instances. Two internal referees, one for each folder, compared the statements with the prose and found none false or empty (step-a/final/referee1, step-b/release-referee-lattice); the second redid the recursion with his own program.
- The statements are about *weights*: the unique decreasing sequence x_i >= 0 with finite sum and Z(T;w) = sum_i x_i^T for all T >= 1. The transfer operator is not named in L1 (for cubes it is in L3); that the nonzero x_i are its nonzero eigenvalues on gauge-invariant functions is a short argument on paper.
- If P(L) <= 1/46 at one L >= 1, then x_i <= e^(-0.0109/L) x_1 for all i >= 2, on all transverse boxes with sides at least 2L and within a factor 2 of each other. On the cubes of side 2^(k+1) L the sum over i >= 2 of (x_i/x_1)^T is at most 0.9891^(2^k)/90 for T >= 2^k L. Since 1/46 < 0.030, the theorem with 0.030 in the next item gives more: x_i <= e^(-0.03/L) x_1 on every transverse box with sides at least 2L, of any shape.
- If P(L) <= 0.058 at one L >= 20, then x_i <= e^(-0.01/L) x_1 for all i >= 2, on every transverse box with sides at least 2L, of any shape. For L >= 256 the sum over i >= 2 obeys the bound of Theorem 3.0. P(L) <= 0.030 is enough at every L >= 1, and at L = 2 it is enough that P(2) <= 0.04445; then log(x_1/x_2) >= 0.005. The method is SYLforge's; da Silva Junior had the test with 0.058 in Lean before us.
- step-a/final also has a q-level test, with other constants than (b) (Appendix E).
- *Not covered:* that the test holds at any coupling above 1/8832; boxes with sides below 2L; an infinite-volume state; a coupling that changes with the size of the box. That the test is necessary for a gap is not claimed.

**L2: one transport statement gives a lattice gap (step-a/ladder; one internal referee compared the statements with this paper and redid the induction by hand; the Lean proofs were not read).** Three more files, compiled from a clean copy (the same three axioms; two planted false variants rejected). The theorem is quoted in section 7 (with 0.058, for T_0 >= 256: step-a/threshold-058). For SU(2) its hypothesis is open for d <= 0.2575. For larger d it is false, relative to the text (section 8, lower bound on the length); this is a paper argument, not in Lean.

**L3: from the test on one box to the gap of the limit theory (step-b/release).** This implication is proved in Lean; the test and the facts on the construction are its assumptions. One package of 43 files, with L1 and L2 in it. *Theorem* (`mass_gap_of_frequent_test_058`), in the setting of L1: let R_j -> infinity be a sequence of periods along which the limit theory exists, and suppose that for infinitely many j the condition of (a') holds at the period R_j. Then, on the Hilbert space reconstructed from the limit, e^(-tH) has norm at most e^(-0.07 t/R_0) on the complement of the vacuum, and the vacuum is unique.
- *Assumed:* the test, which is open, and a list of facts about the construction, the fields of one structure `Construction`. The lattice fields are continuous, of finite range, and exactly covariant under translation and reflection of time (C0, C2); their correlations converge, first in N, then in j, and the limit is continuous in time (C1). We wrote the list down from the text and did not derive it in Lean from the released code. Lean does not know which fields or couplings are meant.
- *Proved, not assumed:* the lattice part; the formula for expectations of functions of a time slab as traces with the transfer matrix (step-b/slab); positivity of the limit state; the passage of the decay to the limit; the Hilbert space.
- *Not covered:* that the Hilbert space is larger than the vacuum line; one phase and independence of the sequence of periods; decay in all directions; the joint spectrum; a finite mass; Lemma 3.1; hypotheses (b) and (c) and steps 2, 3, 5, 6, 7; every estimate of the text.
- *Referees.* One internal referee compared the list of facts with the cited pages and found no false entry (step-b/referee1). Another read the slab formula, tested it by exact sums over small finite groups, and read the final theorem (step-b/release-referee-continuum). The second referee of L1 read the lattice part. None found an error in the statements, or a hidden, false or empty hypothesis. Comments were corrected afterwards, and the form with infinitely many j was added (it follows by passing to a subsequence). A fourth referee read this last file (paper/referee6) and found its statement right.
- *State of the check.* One complete run from an empty folder passed on 23 December (step-b/release/logs/full-check-final.log): all 43 files compiled, with the three axioms; the 41 of them that contain proofs (the other two only import these) passed a second time through Lean's kernel; the 12 planted variants were rejected.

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
   - 7a. **Locality of a step.** The coefficient of a term with a small support is computed inside that support by rules fixed once on Z^4, so as a function of the coupling, of the input terms with small support and of the shift of the coupling it is the same at every period. We went through the operations of one step one by one (ML1 3.1). The text says it for single operations: "each formula uses only tags on its own physical support", "the cover and torus coefficients agree" [p.180, end of the proof of Lemma 14.1]; see also [p.146]. That the list of operations is complete is our reading. Used in step 2, hence in (a), (b), (c), and for sources.
   - 7b. **The array recursion.** That every step map of the arrays is given by the displayed formulas (9.22), (9.36), (9.47) and fixed linear maps is our reading of p.86-109. Used only for (c).
   - 7c. **Where the coupling enters.** That the table in DERIVATIVE, section 2, contains every place where the coupling enters one source step is our reading. Used only for independence of the periods.

Three more items are used only for Remark 3.2. They are items 8 to 10 of Appendix D.

## 7. The open problem

### 7.1 One problem in three forms

For SU(2), with b = 4/g^2 and C_0 = 2.692; forms 1 and 2 are stated in section 3 for every G. Say that *the box T passes at b* if P(T;b) = 2 log Z(T;(2T)^3) - log Z(2T;(2T)^3) <= 1/46 at bare coupling b. The word keeps the older threshold 1/46. It is enough at every size T >= 1, and at every size a box that passes still passes after doubling. (0.030 is enough at every size as well, but for T = 1 our bound for the doubled box is then 0.043.) The two thresholds differ only by a fixed factor in the size: if P(L;b) <= 0.058 and L >= 256, then P(n;b) <= 2 e^(-0.01 n/L), so every box n >= 453 L passes at b.

> **Form 1 (one box at one physical size).** Inequality (a): at one physical side R_0, for all bare couplings beta_N(R_0;b) with |b - bbar| <= eps(R_0) and all fine enough lattices, P(R_0/a_N; .) is below 0.058, with a margin that does not depend on N.
>
> **Form 2 (length bound).** Inequality (c): torus traces decay on a length X(b) with limsup log X(b)/b < (3/2) C_0 = 4.0376.
>
> **Form 3 (transport).** There are an integer T_0 >= 1 and kappa > 2/(3 C_0) = 0.2477 such that, with d = kappa log 2 (so d > 0.1717, rounded up), for every size T = 2^j T_0 and every b >= 1/(8832 T_0^4): if the box T passes at every coupling in [0,b], then the box 2T passes at every coupling in (b, b+d].

The value of d predicted by one-loop running is (log 2)/C_0 = 0.2575. No start is assumed: that T_0 passes for b <= 1/(8832 T_0^4) is proved in Lean.

*Formulations of others, close to these.* The repository of the preprint (23 December) has a "global formulation": the least good cube T*(b) is at most C exp(l(b)), with l the two-loop scale function. It is stated there as not proved. It is close to form 2; its leading exponent is 2.692, where form 2 allows anything below 4.037. R. Gounder and S. Schmidt (Zenodo 25505276, 22 December) have an exact formula for P(L), an integral over the precision of a reading of two opposite time slices. Both ends of the integral vanish in the limit, and a bound on the open middle range is equivalent to form 1 (our reading, not refereed: sources/claims-20261223/CLAIMS.md, part D).

### 7.2 Which implies which

- **3 implies 2.** The induction is machine-checked, for every compact G and every kappa > 0: T(b) = 2^ceil(b/d) T_0 passes at b for every b >= 0, T(b) <= 2 T_0 e^(b/kappa), and x_i <= exp(-(0.0109/(2T_0)) e^(-b/kappa)) x_1 for i >= 2 on transverse sides at least 2 T(b) and within a factor 2 of each other. This is already a lattice gap at every coupling, with a rate. (With the theorem for 0.030 in L1 it holds on every shape, with 0.03 in place of 0.0109; this step is not written in Lean.) On paper, Lemma 3.1 turns T(b) into the trace bound of form 2 with exponent 1/kappa < (3/2) C_0.
- **2 implies 1,** for every G~: step 6, relative to the text. **1 implies the gap:** the Main Theorem.
- **A finite, pointwise variant of 3 implies 1 directly** (ladder/LADDER.md with Revision 1, one internal referee, relative to the text). *Idea.* Form 3 is needed only up to the bare couplings of one fine lattice. Start from a box that is known to pass for b <= 1/3, double it n times, gain 0.172 in b each time, and stop at the largest bare coupling b_K = max beta_K(M;b) of the window at depth K, with K and M as in step 6. *Statement:* put S_j = 1012 * 2^j. For every j >= 0 and every b' with 1/3 - 0.172 < b' <= min(1/3 + 0.172 j, b_K - 0.172), if S_j passes at b', then S_(j+1) passes at b' + 0.172. The base is quoted: S_0 = 1012 passes for every b <= 1/3 (preprint, Theorem 57). *Condition:* M/a_K >= 2^11 S_n, n the least j with 1/3 + 0.172 j >= b_K. Such K exist, because (log 2)/0.172 = 4.030 is below (3/2) C_0 and alpha in Theorem A may be any number below 2; the room is only 0.19 per cent. Given the base, the statement says that S_j passes on [0, min(1/3 + 0.172 j, b_K)] for every j, and it follows from form 3 with T_0 = 1012 and d = 0.172 (Lean: step-a/ladder/referee1/extra.lean, `variant_of_form3`). It stops at b_K, so it does not give form 2.
- **Converses are not known.** It is also not known that a gap of the continuum theory implies form 1. Form 1 gives passing boxes only at the couplings of its window; form 2 says nothing at couplings of order one, and nothing on how the passing size grows from one coupling to the next. If a base box passes on [0,B], B >= d, then pointwise transport on the orbits of [0,B] up to M is equivalent to the statement that 2^j T_0 passes on [0, min(B + j d, M)] for every j (Lean, `orbit_transport_iff_ranges`). Form 3 is stronger: it asks for a rise at every doubling.

*What is earlier.* The ladder, that is the chain of doublings in form 3, is the preprint's. Its Definition 19 (p. 238) asks for the drop 0.2575 at every doubling; its Definition 21 (p. 241) allows a bounded total lag, and on a bounded window of couplings asks only for some positive drop (p. 242). A lag that grows linearly is added here; it can be used only because of the margin 3/2 in form 2.

### 7.3 What a proof must use

- *The nonabelian group.* Forms 2 and 3 fail at large b for Z_2 (low-temperature expansion) and for U(1) (massless phase: Guth; Froehlich and Spencer), for every exponent; both are quoted.
- *The uniform Wilson coupling.* A proof of (a) cannot be uniform over position-dependent couplings (core/CORE.md, relative to standard inputs).
- *The value of theta.* With a topological term at theta = pi, its charge defined cell by cell, the SU(2) box has D >= 4 log(4/3) at every even size and every coupling where the partition function is not zero (core/CORE.md, Revision 1). There P(L) > 0.058 at every even L >= 512 (prior-art/overlap/referee1, Proposition H). Perturbation theory and reflection positivity in planes through sites do not see theta. So a proof of (a) that uses only these two would also apply at theta = pi, where (a) is false.
- *More than positivity (forms like 3).* A. Francescato has a three-dimensional gauge model on SU(2) x (Z/32)^3, reflection positive and with an action linear in the coupling, that satisfies the same starting inequalities as the Wilson theory and violates a rule like transport by a factor above 19 (22 December; we read the statement and did not check it). We know no four-dimensional version. A proof of transport may have to use something special to the SU(2) Wilson action.
- *Uniformity in b.* The chain of 7.2 is far too long to be checked by computer, one doubling after another (section 8).
- *No first-order transition at any coupling (form 3 only).* Form 3 asks for passing boxes on all of [0,b]. At a coupling where two phases coexist P is about log 2 at every large size. For the Wilson action simulations see such a transition for SU(N), N >= 5, and a crossover for N <= 4 (arXiv:2311.10243, arXiv:2306.14319). So for N >= 5 form 3 should be asked only from a coupling above the transition on, with a base window there. Forms 1 and 2 are not affected.

### 7.4 Other open points

Independence of the periods for q >= 2; independence of the schedule and of bbar; the exclusion of all generalised free fields; the estimates of the text, which we did not check; the prose items of 6.4.

## 8. What is known at the two ends

All statements in this section up to the lower bound on the length are for SU(2) at a fixed lattice coupling. They say nothing about the continuum.

**Strong coupling, a small box** (seeds/SEEDS.md; seeds/v2/SEEDS2.md; seeds/v3/SEEDS3.md with seeds/v3/interval/INTERVAL.md). A computer-assisted proof with two programs. One internal AI referee for each part, with computations of his own; the corrections are applied and everything was run again, but no referee has seen that. The method is A. Francescato's, who used it in three dimensions (Zenodo 10.5281/zenodo.25188355).

> For every b in (0, 0.91]: P(2;b) = 2 log Z(2;(4,4,4)) - log Z(4;(4,4,4)) <= 0.0444. For b <= 0.8 it is at most 0.02171, which is below 1/46.

At this size 0.0445 is a sufficient threshold (SEEDS, section 2; 0.04445 in Lean, 6.2; 0.044 in SYLforge's table). So on every periodic box with transverse sides of at least 4 one has log(lambda_1/lambda_2) >= 0.0123 per lattice step, and >= 0.517 for b <= 0.8. Up to b = 0.85 the two programs give 0.04412 and 0.04439 (21 intervals of b), from 0.85 to 0.91 they give 0.04424 and 0.04397 (1200 and 600 intervals). There both use the same tables of integrals over two-dimensional layers, computed in double precision with a proved bound for every rounding error; another program, with a different algorithm, confirms the sums. The rounding bound assumes standard floating-point arithmetic of the processor, the compiler and the linear algebra library. The programs share the formulas of SEEDS3.md, the tables of shell sums for the states of higher energy, the cut-offs and the list of cells, so an error there would be in both. *Where it ends:* at b = 0.92 the bound is 0.064, so the method stops slightly above 0.91. By simulations and estimates, not by proof, the test on this box is itself false above b of about 1.3 to 1.4.

**Strong coupling, a large box** (certificate/CERTIFICATE.md; one internal referee, who used a third program; relative to standard theorems on expansions and correlation inequalities).

> For every 0 <= b <= 0.515 and T = 65536: |16 log Z(T^4;b) - log Z((2T)^4;b)| <= 2 x 10^-8. *Corollary:* log(x_1/x_2) >= 2.7 x 10^-4 per lattice step on the spatial cube of side 2T, for every integer T >= 65536.

The method is a polymer expansion with a criterion, both in the form of the preprint. By a floating-point check a criterion of this form with one constant fails from b = 1.21 on. An extension to b <= 0.685 at T = 131072 (certificate/v2/CERTIFICATE2.md, two programs) is not refereed.

**Strong coupling, the work of others.** The ranges in b that follow are claims of unrefereed preprints that we have not checked (identifiers: Appendix F). *The box test:* 0.3626 in the preprint (up to 0.600 conditionally) and 109/300 = 0.36333 in its repository; on much larger periodic boxes 0.6246 (J. C. da Silva Junior, 16 December) and 0.8123, with even sides of at least 1012 (H. T. Rajabu, Zenodo 25503120, 21 December), the largest range on large boxes that we know. *A gap on periodic boxes with spatial sides of at least 5:* 0.46 (Rajabu). *A gap in infinite volume:* 0.672487 (Y. Yan) and, for the state built with free boundaries, 0.81379 (Rajabu). In the same normalisation, exponential decay with a unique infinite-volume state is proved for b < 1/12 by Shen, Zhu and Zhu, and an area law for b < 1/6 by Cao, Nissim and Sheffield. So 0.515 is not the largest range on a large box. The range b <= 0.91 above is a statement on finite periodic boxes, uniform in their size, and not one in infinite volume; we derive neither from the other.

**Weak coupling: parts of one block step** (explicit-step/; statements, sizes and status in Appendix G). **No repeated block step exists, and we know no coupling at which one would close.** What is proved concerns pieces of a step that starts from the Wilson measure, with constants that do not depend on the volume; each has one internal referee. In short:
- At every b fine plaquettes are bounded as if they were independent.
- *Step with 2^4 cells:* the first two of three stages are controlled outside bad cells, and bad cells are rare, from b = 665 on.
- *Step with nested midpoints:* the fluctuations have an exact product form. After one complete step a block plaquette has an angle of at least 0.06, 0.12, 0.25 with probability below 4 x 10^-4 from b = 17700, 6400, 2400 on; at angle 0.06 the same holds, on very long tori, after one, two, three steps from 12000, 145000, 2.7 million on. After the first of four sub-steps the action is b times a classical minimum plus a bounded rest, from 50000 on, at small block fields.

*Missing for a step that can be repeated:* the tail for all later steps (G.5); the partition function of the fluctuations when some links are irregular; a class of actions that the step reproduces; and the inequality between the two boxes of P, to which nothing here contributes. All these statements have analogues for U(1), so they do not contain the mechanism of the gap.

**A lower bound on the length** (LADDER, Corollary 2, relative to the text). Along the bare couplings of the construction, the least n with S(n;(2n)^3) <= 1/180 has limsup (log n)/b >= C_0. So the exponent allowed in form 2 is at most a factor 3/2 above a proved lower bound. On boxes that are small in physical units a comparison like form 3 is proved (for D, with the odd block ratio L_m in place of the factor 2), but no chain that starts at strong coupling contains such a box.

**Between the two ends no method is known,** to us, for any of the three forms; the plan we tried is in section 9, first item. All ranges of the box test named in this section end between b = 0.3626 and b = 0.91. In form 3 one doubling has to raise b by more than 0.1717, so this whole interval is worth about three doublings, while the chain of 7.2 needs at least about 10^(2.5 x 10^9) of them (constants put to one).

## 9. Limits of some methods

- **Joining the two ends: tried, and it fails in the form stated** (two-ends/TWO_ENDS.md, Revisions 1 and 2). *The theorem* (one internal referee): suppose that exact block steps lead, on both boxes of P, from every large b to reference actions with the same local terms and the same constant per site, up to a remainder that is small on all allowed fields, that the box number of the reference action is below 1/46 with a margin, and that b falls by more than 0.1717 per step on average. Then form 2 holds. The error allowed per block site is about 10^-5 to 10^-6 for boxes with T = 2 to 4. *The measurement* (two-ends/remainder/REMAINDER.md; numerical evidence by one author, not refereed): at b = 2.3, after one sub-step, the remainder per block site is at least 0.18 for every choice of coefficients in a list of 43 local terms. It is too large on typical fields as well: moving one block link changes it by 0.26, where 0.011 is allowed for the whole box. No b up to 40 was found where the hypotheses hold.
- **The same plan, measured on the box number itself** (truncation-test/TRUNCATION.md; Monte Carlo at T = 2, one author, not refereed). After one block step from the Wilson action the blocked action is replaced by a fitted list of local terms. At b = 2.3 lists of 1, 2 and 4 terms miss P by more than 0.2 in b, lists of 8, 16 and 43 terms by -0.002(9), +0.024(10) and +0.046(10); at b = 2.5 lists of 16 and 43 terms by -0.165(9) and -0.145(11). The plan can afford about 0.08 per step. Longer lists are not better. P is about 2 and 9 there, far above the threshold; larger T, and couplings with P near 1/46, are not decided.
- **A passing box gives no bound free of the volume** (leads/referee_response/REPORT.md; response/RESPONSE.md, Theorem G, with leads/referee_response2). One would like: if the action changes by at most eps per site, log P changes by at most C eps, with C independent of the box. This is false. In the two-dimensional Ising model at inverse temperature 0.6, in a field chosen so that P = 0.03, a change of the field by 0.071, 0.024, 0.012, 0.0071 at T = 2, 3, 4, 5 gives P = 0.058 (exact transfer matrices). The tolerance tends to 0.674/(2 m* V), V = 2T^2 the number of sites and m* = 0.974, because the weight of the second phase changes by a factor e^(2 m* V eps). For changes inside time slices the general bound t' <= e^(2 V eps) t is proved, t the sum of (lambda_i/lambda_1)^T over i >= 2, and it is sharp up to a few per cent. Bounds free of the volume are proved for scalar fields only, under hypotheses that a passing box does not give.
- **Splitting off the fine field** (coarse/COARSE.md, Revision 1; one internal referee). P is exactly the sum of a number that depends only on the joint law of the block links of two opposite time slices, and of a fine part, bounded by a conditional variance. If the fine field at fixed block field has a gap of the order of the inverse block size (proved for free fields and convex scalars, open for SU(2)), the first number decides. The two statements together are at least as strong as form 1, so nothing becomes easier.
- **The vacuum law alone** (vacuum-field/VACUUM.md, Revision 1; leads/referee_vacuum, written independently; Hamiltonian lattice). If the vacuum law moves with b by a flow whose strain is at most c(b) at every field, then -d log m/db <= 1/b + 2 c(b). For SU(2) the mean of 2 c(b) at large b is at least 8/3 on every fixed lattice, and at least 32/3 for one link with frozen neighbours, where form 2 allows less than 4.0376 in all. The bound holds for all levels at once, and flux strings are expected to fall at 2 C_0 = 5.38 (not proved). If so, this certificate cannot give form 2.
- **Plaquettes bounded as if independent** (independence-bound/INDEPENDENCE.md, Revision 1; one internal referee). For SU(2) this gives b E(1 - (1/2) Re tr U_p) = 3/4 + O((log b/b)^(1/6)) on large tori (for the leading term for U(N) see Chatterjee). It cannot bound the box number uniformly in b, because it holds also for the Ising model in five and more dimensions, where the box number is unbounded (from quoted facts).
- **A logarithmic time in place of a fixed box** (SYLforge, "A logarithmic-time test for a gap in a relativistic limit", 13 December; our reading: prior-art/log-time/LOGTIME.md, Revision 1; one internal referee, who worked from our account). For a gap in every phase it is enough that log(Z(s;R^3)^2/Z(2s;R^3)) at the time s = c log R grows at most like R^alpha, alpha < 1, for infinitely many periods R. Each of (a), (b) and (c) implies this, but it is not a smaller task: it still says that the thermal pressure is at most e^(-const/T).
- **Three more results are in Appendix E:** bounds from the curvature of the space of gauge orbits, which fail at weak coupling if asked at every field; one-link properties of the Wilson action, which hold in five dimensions too and so cannot alone exclude a first-order transition in four, if the one reported in five is real; and a case where form 2 holds, the two-dimensional O(4) model, which says nothing by itself about four dimensions.
- **Comparing two spacings by energy shifts** (two-cutoffs/energy-shift/SHIFT.md, Revision 1; one internal referee). There are local models with positive, reflection-positive and lattice-symmetric unit-scale densities that differ by O(a^2) per cell between two spacings, that satisfy the length bound with exactly 3/2 and have two vacua in the limit. So a proof that uses only these properties cannot reach beyond 3/2. Arguments that use the gauge field itself are not excluded. For smooth densities a better exponent (5/3 or 2) would follow from a spectral-gap bound at one spacing; for the densities of the text this is not shown.
- **Numerical evidence, which proves nothing** (evidence/EVIDENCE.md; not refereed). From published SU(2) data, a model and small simulations, every drop per doubling that we can estimate, from T = 2 -> 4 to 16 -> 32, is above 0.18; the smallest is 0.220 (0.199 with errors taken in the worst way). For sizes 6 to 12 the data contradict the full one-loop drop 0.2575. They do not reach the sizes of the chain of 7.2.

## 10. Where the full proofs are

| Topic | File | Earlier work by others |
|---|---|---|
| Proposition 2.1; section 5 | paper/APPENDIX.md, A and B |  |
| Step 1 | paper/APPENDIX.md, H; prior-art/overlap/OVERLAP.md 1 to 3; weak-target/TARGET.md 2.1; cover-groups/COVER.md 5; TRANSFER 3; step-a/final and step-a/threshold-058 (Lean) | Status; the preprint, Theorems 11, 12, 67; SYLforge |
| Steps 2, 3; Remark 3.2 | two-periods/ML1_PROOF.md; continuum-transfer/B_PROOF.md 5; two-periods/unequal/UNEQUAL.md | not found; convergence in three dimensions: Sussman and Alpoege, Theorem BM |
| Step 4 | continuum-transfer/final/TRANSFER.md; step-b/release (Lean) | the preprint, Theorems 14, 15; SYLforge, under assumptions on the limit; da Silva Junior (Lean) |
| Step 5 | uniqueness/ML2_PROOF.md; uniqueness/derivative/DERIVATIVE.md | in three dimensions: Sussman and Alpoege, Theorem BK |
| Step 6 | two-cutoffs/TWO_CUTOFFS.md with its referee report | one cutoff decides, in three dimensions: Sussman and Alpoege, Theorem BM |
| Step 7 | COVER 1-3 | the preprint, Theorem 15, for all groups directly; da Silva Junior |
| Remark 3.3 | information/INFORMATION.md; OVERLAP 5 | the preprint, Proposition 123, Theorem 63; SYLforge |
| Section 7 | step-a/ladder (Lean); ladder/LADDER.md; prior-art/referee1/REPORT.md 2 | as named there |
| Section 8, strong coupling | seeds/SEEDS.md; seeds/v2/SEEDS2.md; seeds/v3/SEEDS3.md; seeds/v3/interval/INTERVAL.md; certificate/CERTIFICATE.md | as named there; the preprint, Proposition 41, Corollary 34 |
| Section 8, weak coupling | explicit-step/STEP.md; in explicit-step/: stage2, kernel, energy-bound, frames, effective-action |  |
| Section 9; Appendix E | as named there |  |

The referees are named in 6.2 and in the sections.

**References.** OpenAI, "Continuum Yang-Mills theory", 15 November 2026; "Sharp mass bounds for the two-dimensional O(4) model" and a manuscript on the Haldane gap (OpenAI Math Release, October 2026). Works of 2026 on the box test and on strong coupling, with identifiers: Appendix F. J. L. Nielsen, PhilArchive NIETOA-3. Status sheet YM-Mass-Gap-Status_2026-11-30, nLab (no author named). A. Jaffe, E. Witten, "Quantum Yang-Mills theory" (problem description). H. Shen, R. Zhu, X. Zhu, arXiv:2204.12737. S. Cao, R. Nissim, S. Sheffield, arXiv:2509.04688. S. Chatterjee, leading term of the Yang-Mills free energy (read as restated in arXiv:2511.07297v2). V. Moncrief, A. Marini, R. Maitra, arXiv:1809.06318. M. Creutz, Phys. Rev. Lett. 43 (1979) 553; A. H. Guth, Phys. Rev. D 21 (1980) 2291; J. Froehlich, T. Spencer, Commun. Math. Phys. 83 (1982) 411 (these three quoted, not opened by us). Data for section 9: arXiv:2106.00364, 1612.07347, 1505.01106, hep-th/9812187, hep-lat/9207010.

Classical sources, quoted and not opened by us for this paper: M. Luescher, Commun. Math. Phys. 54 (1977) 283; K. Osterwalder, E. Seiler, Ann. Phys. 110 (1978) 440; G. 't Hooft, Nucl. Phys. B 138 (1978) 1; E. T. Tomboulis, L. G. Yaffe, Commun. Math. Phys. 100 (1985) 313; R. L. Dobrushin, S. B. Shlosman, J. Stat. Phys. 46 (1987) 983; S. Knabe, J. Stat. Phys. 52 (1988) 627; F. Martinelli, E. Olivieri, Commun. Math. Phys. 161 (1994) 447 and 487; T. Balaban, papers on renormalisation of lattice gauge theories, Commun. Math. Phys., 1984 to 1989 (from 95 (1984) 17 to 122 (1989) 355).
