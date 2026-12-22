# A box criterion for the mass gap of the constructed four-dimensional Yang-Mills theory

Draft, 22 December 2026.

**Status, stated first.**
- **The mass gap is not proved here.** We prove an implication: one inequality about finite boxes gives the gap. The inequality is open, and we have no evidence for or against it.
- **No outside mathematician has checked this work.** The arguments were written with AI systems. Each source document had one internal AI referee, except where section 6 says "none". Section 5 and Lemma 3.1 are new in this paper and have had no referee.
- Everything about the continuum is relative to OpenAI, "Continuum Yang-Mills theory", 15 November 2026 ("the text", cited [p.N]). Its theorems and estimates are taken as given and were not checked by us.
- **Prior art.** Bhattacharjee, Bhattacharya, Lockwood, Romanov, Sessford and Singha Roy (preprints.org 202611.1282 v4, 8 December 2026, not peer reviewed) already have the one-box reduction for SU(2) on the same pair of tori, with threshold 1/4097, the passage to the continuum under an existence hypothesis, and the implication from zero-free regions to the gap. Those parts are not new here. The 45 degree limit for zero-free regions is theirs too. The lattice gap at a fixed twisted torus is in T. Misumi, arXiv:2612.00849. See ../prior-art/COMPARISON.md; we make no claim of novelty for the rest. A published objection to the construction exists (PhilArchive NIETOA-3); we have not read it yet.

## 1. Introduction

The text constructs local fields on R^4 as limits of Wilson lattice measures. The lattice spacing goes to zero at a fixed period R, and then R goes to infinity along a subsequence. The text claims no mass gap, and no independence of the subsequence.

On a periodic box the partition function is, in each axis direction, the trace of a power of a positive transfer operator. If one state dominates that trace on one box, positivity and the freedom to choose the time axis force one state to dominate on all larger boxes, with a rate. That is a gap. Three things must then be supplied:

1. The box numbers must have a continuum limit. The per-site constant does not cancel for free, because the two boxes have different periods.
2. The test must hold at the bare couplings used for every later period, not only at one coupling.
3. The lattice gap must pass to the unbounded renormalised fields.

These parts were proved in separate documents, each with its own conditions on the renormalisation schedule. This paper puts them under one set of hypotheses (section 2), states the resulting theorem (section 3), outlines the proof (section 4), closes one read-off about convergence rates (section 5), and lists what every step rests on (section 6). File names are relative to the project folder. In each file the final "Revision" section replaces earlier text.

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
- P(n) = 2 log Z(n;2n,2n,2n) - log Z(2n;2n,2n,2n), and D(n) = 16 log Z(n;n,n,n) - log Z(2n;2n,2n,2n). Bulk free energy cancels in both, and 0 <= P <= D.
- S(n;w) = sum over i >= 2 of (lambda_i/lambda_1)^n, for the transfer eigenvalues lambda_1 > lambda_2 >= ...

## 2. One set of hypotheses

### 2.1 The conditions

"Delay" means a lower bound on bh_{m-1}, met by a large bbar on the first plateau and by a longer previous plateau later. j is the smoothing index and J_m its value at level m. Letters that had two meanings in the sources are separated here: B(q) is the shape bound in (b), while the odd tile side in Theorem A, also called B there, is **T_0** here.

| Condition | Content | Needed for | Kind |
|---|---|---|---|
| S | ties, paths, hulls, lifts are chosen once, on the cover, by translation covariant rules, for all periods and cutoffs | two-period comparison (ML1); used by every continuum statement | choice of rules |
| S_H | averages over signed coordinate permutations are averages of such rules | boxes with unequal sides | choice of rules |
| Mirror | each regular family is averaged over point inversion at its anchor | contraction L^-2 instead of L^-1 (Theorem A) | choice of rules |
| Profiles | cut-off profiles are fixed functions of the physical displacement [p.211] | coupling derivative of the source step | choice of rules |
| S' | post-L constants C_L, 1/c_L, W_m, radius r_m and squared threshold factor varpi_m^2 are <= K bh_m; source powers p_m <= K_d bh_m for weight d | summability in ML1 and in the normalisation comparison | delay |
| S'' | step hypotheses hold with doubled weights, support exponents and powers raised by fixed amounts, and a wider coupling band | coupling derivative of the source step | orders, then delay |
| S34 | the delays and larger bbar of Prop. 34.1, including sum aa_i/r_i < 10^-3 | uniqueness of beta_N(R;b), radius r_b | delay, bbar |
| (s1) | S and S' | Theorem A | as above |
| (s2) | L(j) >= max(C*_j, C_step(j), D_j)^(2/eta_j), with eta_j -> 0. These constants precede L: contraction after reset, array recursion, differentiated array recursion | exponent up to 2 in Theorem A; section 5 | lower bound on L(j) |
| (s3) | each post-L error of a step <= L_m^-2; L_m^4 <= bh_m^(1/8); kinetic bound aa_m <= 1/20; stage constants <= bh_m^nu, nu <= 1/100 | Theorem A; section 5 | delay |
| (s4) | J_0 >= 5, Taylor order P >= 3, derivative order k >= 7, support exponent a_in >= 4 | mirror sharpening; forest sum in Theorem A | orders |
| (s5) | varpi_0^2 >= C (log bbar)^45 | large fields in Theorem A | bbar |
| Per | 4 divides R, R >= 30, 20(2 C_L r_{m-1} + 1) a_{m-1} <= R for all m (shortest side, if sides differ); source hulls small | all comparisons of periods | period threshold R_* |
| Win | eps(R_0) < r_b/2 and eps(R_0) <= bbar/8; tests are made for all b with abs(b - bbar) <= eps(R_0) | one threshold for all later periods | R_0 |
| Shapes | sides R_0 and 2R_0 in (a); jR_0 with j <= B(q) in (b); M in 4T_0 N, T_0 odd, T_0 >= C (log bbar)^9, in (c) | continuum limits; reflection tiling | R_0, or M |

Here eps(R) = (20/17) U_0(R), with U_0(R) <= 3 sum_i i theta_i(R) and theta_i(R) <= K bh_i exp(-R e^{s_{i-1}}/(K bh_i)). So eps decreases, and is exponentially small in R. It bounds how far the unit-scale coupling moves when the period changes from R to any larger one at the same bare coupling (B_PROOF 5.2, ML1 section 8).

### 2.2 No clash

**Proposition 2.1.** There are one schedule, one value bbar and one trajectory (bare couplings beta_N(R;bbar) for all N and admitted R) for which all conditions of 2.1 hold together.

*Proof.* Choose in this order; each line uses only earlier lines.

| Step | Chosen | Conditions acting here |
|---|---|---|
| 0 | G~, rho, block noise, kernel conventions | S, S_H, Mirror, Profiles |
| 1 | for each j: a finite list of requirements (all fields of weight <= j), orders, support exponents with the reserves of S'', path widths | (s4), S'' (orders) |
| 2 | constants that precede L, for both neighbouring transitions | none (they are outputs) |
| 3 | odd L(j) | (s2) and the text's bounds [p.195]; **all are lower bounds** |
| 4 | constants and powers after L; loop exponent for the raised powers | S'' (powers) |
| 5 | entrance thresholds for bh_{m-1} at index j | S', S'', S34, (s3), the text's delays |
| 6 | bbar | step 5 for the first plateau, S34, (s5) |
| 7 | plateau lengths, hence all L_m, J_m, a_m, bh_m; then r_b and eps(.) are determined | step 5 for later plateaus |
| 8 | threshold R_* | Per |
| 9 | the family of fields, its reference level and constants K_d | none |
| 10 | R_0; or q and R_0; or the exponent, T_0, K and M of (c) | Win, Shapes |

Three points need an argument.
- *Upper bounds on L.* Conditions that bound L_m from above are L_m^4 <= bh_m^(1/8), b_1 log L_m <= bh_{m-1}^(1/2), log L_m = o(s_{m-1}), a_m >= c a_{m-1}^2, and C_J L^4 <= a small power of varpi_{m-1}. All compare a fixed number L(j) with a quantity that grows along a plateau, so they are delays and never compete with step 3. On the first plateau bbar plays this role, and the two conditions in s_{m-1} are finite checks there.
- *Families.* S' and S'' depend on the weight d of the fields, but the schedule comes first. So index j carries the requirements of all weights <= j. For a given d only finitely many levels have J_m < d; they are absorbed in K_d.
- *Rules.* Point inversion is central in the group of signed permutations, so the mirror average commutes with S_H, and both preserve translation covariance. A merged label is small, or nonwrapping, only if both halves are, so the locality arguments of ML1 and UNEQUAL are unchanged.

The text allows finitely many extra requirements at each index and keeps earlier ones [p.194-196, 211-212, 215, 400-402]. Steps 1 to 7 are such a list. Lemma 16.2 and Prop. 34.1 then give the trajectory. QED

The text permits this schedule but does not assert it. No independence of the schedule or of bbar is proved.

### 2.3 Mismatches found while joining the parts, and their repair

1. *Test (a) and uniqueness.* The uniqueness proof asks for D < 2^-13, which (a) gives only at the larger box R_0' = 2^10 R_0. The window of couplings at R_0', read at R_0, can reach eps(R_0) + eps(R_0'), which is outside the tested window. Repair: do not pass through the window at R_0'. Only the couplings beta_N(R;bbar), R >= R_0, are used, and these lie in the window at R_0 (section 4, step 3).
2. *Gap constant.* The 1/46 theorem speaks of cubes 2^k R_0 only. Lemma 3.1 extends the constant to every period.
3. *Exponent.* With one fixed eta in (s2) the schedule would depend on the exponent wanted. With eta_j -> 0 one schedule serves every exponent below 2 (two-cutoffs/referee1, section 5).
4. *Order.* The constant C*_j in (s2) must be taken after the exponents of S'' are raised (derivative/referee1, point 5). Steps 1 to 3 above do this.
5. *"Length bound".* Hypothesis (c) is about the full trace on a torus. A bound on lambda_2/lambda_1 alone, or a gap on the infinite lattice, does not imply it by the arguments given here.

## 3. The theorem

Fix the schedule and trajectory of Proposition 2.1. All limits N -> infinity below exist along the full sequence and are continuous in b (UNEQUAL Theorem V, B_PROOF Theorem B2).

**(a)** For one admitted R_0 satisfying Win and all b with |b - bbar| <= eps(R_0), at bare coupling beta_N(R_0;b):

    lim_N  Z((2R_0)^4) / Z(R_0,(2R_0)^3)^2  >  e^(-1/46) = 0.9785...

It is enough that lim_N D < 1/46 on the same window, since P <= D.

**(b)** For one q >= 1, one such R_0 and the same b, let rho_oo(j;w;b) = lim_N Z(jR_0; wR_0)/Z(R_0; wR_0)^j, and

    X_q = max over b and w in {1,...,B(q)}^3 of  (1/(q+1)!) sum_{pi in S_{q+1}} sgn(pi) prod_{cycles c of pi} rho_oo(|c|;w;b).

Require X_q < tau_q := (2q)^-(q+1) A(q)^-6. Here B(q) = max(q + K(q) - 1, 8q), A(q) = 3 * 9^B(q) (2q(q+1))^(q+1), and K(q) is the combinatorial number of COVER 5.1, with K(1), K(2), K(3) = 2, 10, 51. In words: at most q transfer levels matter on these boxes.

**(c)** For the Wilson theory of G~ there are b_*, C, p and a function X(b) with D_b(n) <= C (1+b)^p n^p exp(-n/X(b)) for all b >= b_* and all n, and

    limsup_{b -> infinity}  log X(b)/b  <  (3/2) C_0 = 36 pi^2/(11 C_A).

For SU(2) this holds if X(b) <= C exp(sigma b) with sigma < 4.038; asymptotic freedom predicts 2.692. It suffices to bound torus traces, because D_b(n) <= 30 max of S(n;w) over w in {n,2n}^3.

**Main Theorem (conditional).** Let G be compact, connected and simple.

*If (a) or (c) holds,* then as R -> infinity through all admitted periods the correlations at bbar converge to one theory on R^4. It has a unique vacuum and one phase. For some m > 0 its Hamiltonian spectrum lies in {0} u [m, infinity), its joint spectrum lies in {0} u {p^2 >= m^2, p^0 > 0}, and truncated correlations of separated clusters decay like e^(-m|x|) in every Euclidean direction. Its mass is finite.
- Under (a): m >= 0.0109/R_0. If moreover lim_N D < 2^-13 on the window: m >= (log 2)/R_0.
- Under (c): m >= (log 2)/M for some finite period M, which is not explicit.

*If (b) holds,* then every limit theory extracted along periods 2^k R_0 is a mixture of at most q^2 phases. Each phase has a unique vacuum and a gap m >= log(tau_q/X_q)/(q R_0). Independence of the sequence of periods is not claimed for q >= 2.

In each case the theory (each phase, under (b)) satisfies, for G, the conditions of Jaffe and Witten on R^4 in the reading of COVER 1.2. There G enters only through its local invariant polynomials and its perturbative data.

Units: R_0 is measured in a_0 = 1, the scale at which the inverse coupling is bbar. Hypothesis (c) implies (a). Constants R_*, r_b, eps(.), M come from "sufficiently large" choices in the text and have no numerical values. The numbers tau_q are about 10^-56 and 10^-116 for q = 1 and 2, so (b) is a target for a proof, not for a computer.

**Lemma 3.1 (joining the thresholds; new here, no referee).** At one bare coupling let P(L) <= 1/46, L_k = 2^k L, gamma = 0.01095. Then for k >= 10: D(L_k) <= 1.21 e^(-gamma 2^k) < 2^-13, and for all integer w in [L_k, 4L_k]^3

    -log(lambda_2/lambda_1)(w)  >=  gamma/L - log(2401)/L_k.

*Proof.* TARGET Theorem 2 gives s = S(L;(2L)^3) <= 0.01099 and S(L_k;(2L_k)^3) <= (90 s)^(2^k)/90, where 90 s <= 0.9891 <= e^-gamma. Since P <= 2S, P(L_k) <= e^(-gamma 2^k)/45, which is <= 1/108 for k >= 7. Proposition A(i) of B_PROOF, D(2r) <= 2431 P(r)^2 if P(r) <= 1/108, gives D(L_k) <= (2431/2025) e^(-gamma 2^k) for k >= 8. For k >= 10 this is at most 1.7e-5, below 2^-13 and 1/6912. Then Proposition A(iii) gives S(L_k;w) <= 2000 D(L_k) <= 2401 e^(-gamma 2^k), and (lambda_2/lambda_1)^(L_k) <= S(L_k;w). QED

## 4. Outline of the proof

**Step 1. One box controls all larger boxes** (B_PROOF section 2; TARGET 2.1; COVER 5.1-5.4). Let F(a,b) = log Z with time side a and one transverse side b. Reading the box with either side as time expresses the change of P under enlarging a side by quantities already small, with constant 4 per side. Doubling the time side squares the tail S. In four dimensions three transverse sides are enlarged: the cost 4^3 is beaten by the square once P <= 1/46. For q levels the tail S is replaced by the elementary symmetric function e_{q+1} of the eigenvalues, and extrapolation in a side by a K(q)-term recurrence, with a bound independent of how close the levels are.

**Step 2. The box numbers have limits** (ML1; UNEQUAL; B_PROOF 5). The blocking step is exact, so Z(R) = exp(R^4 v_0(R)) Zhat(R), with v_0 = sum_m a_{m-1}^-4 w_m, and the constants w_m depend on the period. The text says nothing about them. One step integrates only massive fluctuations, so a term whose support has small diameter is the same function at every period. Only four numbers per step are sums over all supports, and there the long supports cost exp(-c R/(r_m a_m)). Hence at one bare coupling the trajectories of two periods stay within eps(R) of each other, and sum_m a_{m-1}^-4 |w_m(R) - w_m(R')| converges. For unequal sides the single coupling survives exactly, because the text subtracts Hessians only from labels that fit in a tenth of the *shortest* side.

**Step 3. The test at R_0 serves every later period.** By P1 of B_PROOF, for R >= R_0 we have beta_N(R;bbar) = beta_N(R_0;b') with |b' - bbar| <= eps(R_0). So b' is in the window, whatever N and R are. The limits in (a) and (b) are uniform on the compact window, so there is one N_0 such that for all N >= N_0 and all admitted R >= R_0 the lattice test holds at side R_0/a_N at the coupling beta_N(R;bbar). Under (a), Lemma 3.1 upgrades this to D < 2^-13 at 2^10 R_0, at the *same* couplings.

**Step 4. Passage to the fields** (B_PROOF section 3). Take transverse sides R/a_N and choose k with 2^k R_0 in [R/4, R/2]. By Lemma 3.1 the lattice gap divided by a_N is at least gamma/R_0 - log(2401)/(2^k R_0), uniformly in N >= N_0. The renormalised fields are unbounded, so one uses the text's slab operators: a field averaged over a cell of side a_m has slab norm bounded uniformly in N and R [p.262, 266]. This gives |omega(AB) - omega(A)omega(B)| <= C_A C_B (e^(-m_R t) + error_R), with m_R -> gamma/R_0 and error_R -> 0. Let N -> infinity, then R -> infinity. The vectors made from local fields are dense, so the spectrum has no part in (0,m) and the vacuum is unique. The remaining spectral statements follow from the text's reconstruction [p.376-389]. For q levels, Lorentz invariance does the last step: a mass below m would give infinitely many momenta below m, but at most q^2 are possible (COVER 5.5).

**Step 5. One limit for all periods, q = 1** (ML2; DERIVATIVE). The normalisation of the fields at two periods, at one bare coupling, differs by theta_src(R) -> 0. The coordinate map expands by powers of 1/a_m, but all differences are exponentially small in R/a_m and win. The step uses the derivative of one source step in the coupling, which is derived from the text's bounds at real couplings. Together with step 4 and continuity of the fixed-period limits in the target, the correlations are Cauchy in R. The proof of ML2 Theorem 3 starts from "D < 2^-13 at the couplings beta_N(R;bbar)", which step 3 provides at 2^10 R_0.

**Step 6. From (c) to (a)** (TWO_CUTOFFS). *Theorem A:* for every d < 2 and N >= K >= K_1, all b with |b - bbar| <= eps(M), and M in 4T_0 N with M >= C s_K and C M^4 a_K^d <= 1,

    |D_N(M;b) - D_K(M;b)| <= C M^4 a_K^d.

Both depths are run from their bare ends to the *same* coupling at unit scale, so only differences of data enter, and these contract by about L_m^-2 per step. The loss is linear in the volume M^4, because signed large-field sums are compared after integration, with reflection positivity and a gauge-field filling lemma that needs G~ simply connected. Now let X(b) <= exp((3/2 - delta) C_0 b), and take M close to a_K^-z with z < 1/2 close to 1/2. The bare coupling is (1+o(1)) s_K/C_0 [p.197], so the lattice side M/a_K = a_K^-(1+z) exceeds X by a positive power of a_K^-1. Hence D_K(M;b) -> 0 on the whole window while M^4 a_K^d -> 0. Fix one such K: then lim_N D_N(M;b) < 2^-13 on the window. The bound (c) is used only at this K, on one short interval of couplings. With the contraction exactly as printed in the text, 3/2 becomes 5/4.

**Step 7. From G~ to G** (COVER 1-3). Gauge transformations and bundles on R^4 lift to the cover, and the invariant polynomials are the same, so a theory for G~ is a theory for G in the reading above. We do not prove that the lattice theory with G-valued links has the same limit.

## 5. A rate for the prescribed arrays

Lemma 1 of TWO_CUTOFFS used a rate at which the prescribed data of depth K approach those of depth N. The text proves convergence, by normal families, without a rate for the arrays [Prop. 18.2, p.204-206]. This was the one non-displayed input ("read-off 2") of Theorem A that was more than a rewording. We now derive the rate from formulas displayed in the text.

Let N >= K >= m, let x_m = a_K/a_m, and let Delta denote the difference between depths N and K, extending arrays by zero to a common label list. The prescribed data in the density are the metric (through its kernel ell) and the path arrays r_2, r_3, r_4. C_J denotes constants fixed before L.

**Lemma 5.1 (linear data).** On a common complex strip, at levels m and m-1, Delta of the metric H~, its inverse, ell, and the precision K are <= e_m := C_J (1+K-m) x_m^2. The stationary column A_0 of the step m -> m-1 obeys its bounds [(8.19), p.56-57], also for fine differences, with the extra factor e_m.
*Proof.* Write the covariance as G_i = a_i/s + R_i [(8.10), p.54]. (i) Noise terms introduced at levels r < K are the same for both depths. Those with r >= K are <= C_J (a_r/a_m)^2 [p.54, 107]. (ii) In the initial term, each alias of the two depths differs by factors sinc(u/2P), P >= 1/x_m, and by sinc(u x_m/2) to a power <= J_m + K - m. All are even, so the relative error is C_J (1+K-m) |u|^2 x_m^2. The alias weights sum |u|^2, and the tail |u| > 1/x_m obeys the same bound. The same holds for a_i and s. (iii) Ghat_i = a_i + s R_i, h in the pole-free form (8.13), and H are rational in these quantities, with denominators bounded below uniformly in the depth [p.54]. H~^-1 and the square root follow by the resolvent identity [p.107]. (iv) A_0 is given by (8.15) in the pole-free form (8.17)-(8.18), with denominators v, Ghat', h' bounded below [p.56]. Replace one factor at a time by its difference. QED

**Proposition 5.2 (rate).** Under (s2) and (s3), for every eta in (0,1/4] and q = 2, 3, 4, in the working path norm (9.2),

    |r_q(N,m) - r_q(K,m)|  <=  C_eta bh_K^(1/4) (a_K/a_m)^(2-eta).

*Proof.* Let u_q(m) be the left side. The step map for the classical arrays is explicit [(9.22), p.86]: the output degree-3 and degree-4 kernels are P_3 and P_4 - (1/2) f^t Q_0^-1 f, evaluated on the wave (A_0 B, 0), minus the jets of the output base action and of the cubic completion [p.89].
- *What depends on the depth.* Only ell (or H~) at levels m and m-1, A_0, r_3 and r_4. The block predictor and its jets depend on L and J only [p.108, 205]. Q_0 contains the depth only through K [p.83-84].
- *Telescoping.* Each term is a finite sum of products, linear in each occurrence of these kernels, and the text bounds it by absolute sums in which each factor enters through its norm [p.86-88]. Replacing one factor by its difference replaces its norm by e_m or u_q. For the inverse use Delta(Q_0^-1) = -Q_0^-1 (Delta K) Q_0^-1 with the weighted bound (9.21) [p.84]. This is the calculation the text makes for the derivative in the block-noise coefficient [p.108], with a finite difference in place of the dot.
- *From symbols to arrays.* The strip bound gives coefficient bounds, and the lift and path assembly are fixed linear maps [p.60-62, 89, 204]. The external width does not depend on the input decay rates [p.90], so no width is lost from step to step.

With constants D_J fixed before L this gives

    u_3(m-1) <= D_J ( e_m + L_m^-2 u_3(m) ),
    u_4(m-1) <= D_J ( e_m + L_m^-2 u_3(m) + u_3(m-1) + L_m^-4 u_4(m) ).

*Loop array.* The inherited part is linear in r_2 with norm D_J L^-2, and quadratic in d_1 A_0 [(9.47), p.105]. The new part is the quadratic coefficient of the slice determinant, that is, one momentum integral of traces of products of the inverse, first and second variations of fixed-size matrices [(9.36), p.97]. Its entries are analytic with bounds at fixed L, so telescoping costs a post-L constant. Subtracting the kinetic jet and lifting are linear. Hence u_2(m-1) <= D_J L_m^-2 u_2(m) + C_L (e_m Y_m + u_3(m) + u_4(m)), where Y_m is the loop bound.

*Solving.* Put V(m) = u_3(m) x_m^-(2-eta). Since x_{m-1} = x_m/L_m, and D_J <= L_m^(eta/2) by (s2) once eta_j <= eta,

    V(m-1) <= L_m^(-eta/2) V(m) + D_J L_m^(2-eta) e_m x_m^-(2-eta).

The last factor is e_m x_m^-(2-eta) = C_J (1+K-m) x_m^eta <= C_eta C_J, because x_m <= 3^-(K-m). At m = K both arrays are inside the caps. So V is bounded by C_eta times stage constants times L^2, and L_m^2 <= bh_m^(1/16) by (s3). The same argument applies to u_4 and then to u_2, with one more factor of this size. The finitely many levels with eta_j > eta cost a constant. QED

*Use in TWO_CUTOFFS.* Lemma 2 there works at the level m_1 with x_{m_1} <= bh_K^-2 and needs a difference of at most bh_K^-3. Proposition 5.2 gives bh_K^(1/4 - 4 + 2 eta), which suffices for eta <= 1/4. Much less would do. If the difference were only exp(-(log(a_m/a_K))^c), c > 0, one could take m_1 with a_{m_1} = a_K^(1-o(1)), and the exponent 3/2 would not change.

*Status.* Read-off 2 is closed relative to the displayed formulas cited; no referee yet. *Check* (check_paper.py, part C; not a proof): formula (8.15) in dimension four with L = 3, J = 4, at five momenta including the corner of the zone. The change of A_0 when one level is added falls by 9.0 to 9.2 per level at the last depth, as x_m^2 predicts, and the identity (8.16) holds to 4e-15. The array recursion itself was not tested numerically.

## 6. What each step rests on

### 6.1 Dependency graph

    published construction (text) --> facts F1-F7 --------------------------+
    trace formula (Lean) --> doubling, 1/46, T_q (Lean) --> Lemma 3.1 ------+--> step 4: gap from a test at every period
    text: one step --> ML1 --> P1, P2, box limits --> (unequal sides) ------+         |
                        |                                                             v
                        +--> normalisation comparison + coupling derivative --> one limit for all periods (q = 1)
                        +--> Theorem A (two cutoffs) <-- section 5 (rate)
    hypothesis (c) --> Theorem A --> (a)        hypothesis (a) or (b) --> step 3 --> step 4        cover G~ --> G

### 6.2 Grades

"Own Lean": proved in our Lean files, with only the axioms propext, Classical.choice and Quot.sound; their definitions have not been read by a second person, and we did not recompile them for this paper. "Release": a theorem in the published Lean release of the construction. "Displayed": a displayed statement of the text. "Paper": our written proof.

| Step | Grade | Remarks |
|---|---|---|
| Z = sum of q_i^n for any sides, Wilson action, any compact G | own Lean (step-a/transfer) | |
| Test D <= 1/4096 at one box gives the ratio bound on all cubes 2^k L | own Lean, for the Wilson action | |
| Test P <= 1/46, same conclusion | own Lean (step-a/threshold), abstract family of boxes | that Wilson boxes form this family is the first line; the join is not yet one Lean theorem |
| Doubling of the q-level test | own Lean (step-a/weak-test), abstract family | with a larger shape range and larger constant than B(q), A(q); the values in (b) rest on the paper proof |
| All shapes, Prop. A(iii); Lemma 3.1 | paper | Prop. A: one referee. Lemma 3.1: none |
| Transfer operator, slab bound, one-cell bound (cubes); full limits at fixed period; reconstruction in every phase | release and displayed (F3-F7) | caveats in 6.3 |
| Every multiple of 4 above the threshold is admitted | displayed [p.196] | the release exports a weaker statement; needed for periods 2^k R_0 |
| Unique calibration, analytic in the target, uniform radius | displayed (Prop. 34.1); release, on an internal family | |
| Step 4 from a gap and trace bound on cubic tori | paper | inputs all in the release, plus textbook operator theory |
| ML1, P1, P2, box limits, unequal sides | paper; inputs displayed plus prose items 1-3, 5 | no statement in the release compares one full step at two periods or gives the recursion of v |
| Uniqueness for q = 1 | paper; displayed inputs, ML1, prose item 6 | |
| Theorem A | paper; displayed inputs, ML1, section 5, prose items 1-4 | filling lemma is our own |
| Cover | paper; classical theorems of Weyl and Peter-Weyl | depends on our reading of the problem |

### 6.3 Caveats on the published Lean release

We read it and did not build it. Most facts used are internal theorems of the release, not part of the statement its comparator checks. The shipped October file that defines the Wightman axioms has a different hash from the one in the release's own verification log. For the November version we did not trace how its family of measures is built (LEAN_MAP sections 0 and 5; sources/FINDINGS section 7).

### 6.4 Dependencies that rest on prose only

These are used but not displayed as statements in the text; internal referees accepted them by reading.

1. **Complex disk for the vacuum step.** The final bounds are displayed [p.215], but their proof [p.212-217] is prose. In particular the rooted bound on the constants F_i(1) before their removal is displayed only for real inputs [(15.6), p.185]. Used in ML1, hence in (a), (b), (c).
2. **Reset with a free number** in place of the kinetic shift, |eps| <= 1 [p.187-189]. Used in ML1.
3. **Supports only grow:** each output label contains the supports of all its constituents, except in the listed translation sums [p.136, 141, 145-147, 157, 160, 187]. Used in ML1, for unequal sides, and for sources.
4. **Reset with a small quadratic perturbation** that vanishes at zero momentum, in place of the kinetic shift [p.160, 187-188]. Used in TWO_CUTOFFS Lemma 2 only, hence only for (c).
5. **One step on boxes with unequal sides.** The text states its estimates for cubes. That they hold with the shortest side was checked by reading [p.110-128, 133-193, 341]. Used for (a) as a ratio and for (b); not for the cubic form lim_N D < 1/46, and not for (c).
6. **Sources:** partial sums over output labels obey the same bounds [p.231, 238, 245]; constants are uniform for targets near bbar [p.341-342, 345]. Used only for independence of the periods.
7. **The schedule** of Proposition 2.1 is permitted by the text's wording and not asserted there.

For the cubic form of (a), items 1, 2, 3 and 7 are the whole list for the gap itself. For the gap, none of these items is needed if the lattice test is proved directly at the couplings beta_N(R;bbar) for all large R.

## 7. What is open

1. **The inequality.** (a), (b) and (c) are open for every G. This is the whole difficulty of the mass gap. We have no method.
2. *Constraints on any proof* (core/CORE.md, relative to standard inputs). A proof of (a) cannot be uniform over position-dependent couplings. It must distinguish theta = 0 from theta = pi, where D >= 4 log(4/3) at every even size (SU(2)). For q >= 2 the second constraint is not known to apply.
3. *The threshold 1/46.* With positivity and symmetry in the sides alone it cannot be raised to log 2, the value for two equal vacua.
4. *Exponent 3/2.* The Wilson action has order a^2 errors, so 2 is the limit of the rate d for this route.
5. *Independence of the periods for q >= 2* needs one more uniform bound (ML2 7.5). Independence of the schedule and of bbar is not addressed.
6. *The construction itself:* its estimates are not checked by us, and the objection cited above is unread.
7. *Next checks of this work:* an outside reading of step 4 and of the scalar part of step 2; a referee for Lemma 3.1 and section 5; one Lean theorem joining the trace formula with the 1/46 and q-level tests; the prose items 1 to 3.

## 8. Where the full proofs are

| Topic | File | Referee |
|---|---|---|
| Step 1 | continuum-transfer/B_PROOF.md 2; weak-target/TARGET.md 2.1; cover-groups/COVER.md 5; step-a/ (Lean) | one each; Lean files none |
| Step 2 | two-periods/ML1_PROOF.md with 12; two-periods/unequal/UNEQUAL.md; B_PROOF 5 with 10 | one each |
| Steps 3, 4 | B_PROOF 3, 5.4; COVER 5.5; Lemma 3.1 here | one; Lemma 3.1 none |
| Step 5 | uniqueness/ML2_PROOF.md; uniqueness/derivative/DERIVATIVE.md | one each |
| Step 6 | two-cutoffs/TWO_CUTOFFS.md with its referee report (five repairs); section 5 here | one; section 5 none |
| Step 7 | COVER 1-3 | one |
| Lean release | lean-map/LEAN_MAP.md; sources/FINDINGS.md | none |

Checks for this paper: check_paper.py, check_paper.log (one floating-point program, no proof). Part A gives the constants of Lemma 3.1. Part B computes C_A for 15 cases from Cartan data. Part C is the rate check of section 5. A first run of part C also used dimension two, where the differences did not decay at one momentum. The cause is the dimension: outside four dimensions the covariance grows like a power of the scale. The log keeps this case as a planted failure.
