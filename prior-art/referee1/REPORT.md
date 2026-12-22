# Referee 1 on COMPARISON.md: Lemma S (3.2), the use of BH Lemma 14 (3.5), and three table entries

22 December 2026. One internal (AI) referee, one reading. BH = Bhattacharjee, Bhattacharya, Lockwood, Romanov, Sessford, Singha Roy, preprints.org 202611.1282 v4 (not peer reviewed); PDF pages.
"The text" = OpenAI, "Continuum Yang-Mills theory", 15 November 2026, cited [p.N]; its theorems are taken as given.
Marks: PROVED = proof written here. QUOTED = taken as stated from a source. CHECKED = floating point (check_ref1.py, check_ref1.log, 14 checks, two planted wrong cases detected). MODEL = physical argument.
**The mass gap is not proved by anything below. Every route here still needs one open inequality.**

## 0. Verdict

1. **Lemma S is right, and it does deliver form (c) with the full torus trace.** The threshold is kappa > (2/3) c1 = 22/(9 pi^2) = 0.24767, a mean drop of 0.17168 per doubling. The printed 1/4.03 and 0.172 are safe roundings.
2. **It is a reorganisation, not a weaker hypothesis.** With only the end points of the ladder kept, the condition is equivalent to form (c) (section 2.4). What is new against BH is only the slope, and the slope can be used only because of Corollary B of two-cutoffs/.
3. **Printed form to be corrected.** The quantifier ("couplings and rungs met below") is ambiguous. "Only the average drop matters" is not what the printed lemma proves. The error budget is 69 times too small. Summable errors are not needed.
   The sentence "BH's ladder asks for the full one-loop rate at every step" is wrong for BH's own weaker condition (SSD).
4. **Two of the four "better posed" bullets are about boxes that the ladder never visits** (section 2.6). They do not support the orbit form.
5. **Section 3.5 is right in substance, but Lemma 14 alone is not enough.** Together with BH Lemma 12 it replaces Steps 2, 3 and 4 of Theorem B1 and one line of Step 6. Theorem B1 then uses no bound on unbounded fields. It still uses the convergence theorem of the text.
   Theorem 3 (uniqueness) still uses slab bounds.
6. The three table entries on 1/46, the two-cutoff margin and uniqueness stand, with small corrections (section 4).

## 1. Definitions and constants checked

- BH p. 238: X(T;b) = log Tr R^T, R = T/lambda_0 the normalised transfer operator on the spatial cube of side 2T, time extent T. In our notation X(T;b) = log(1 + t(T;b)), t(T;b) = S(T;(2T)^3).
  BH (28), p. 78: X <= psi <= 2X, and psi_T = P(T). The two Wilson weights differ by a constant per plaquette, which cancels in R, X, P and D.
- Couplings agree: beta_W = b = 4/g^2, and c1 = 11/(3 pi^2) = 0.371511 equals the text's b_1 for SU(2). So C_0 = 1/c1 = 2.6917 and (3/2) C_0 = 4.0376.
- X sees only the box (2T)^3 x T. D(n) also contains boxes with sides n at time n. These are reached by BH Theorem 11 (p. 80), at the price of a bounded factor in the size. Nothing is lost in the exponent.
- Base: BH Theorem 57, row b <= 1/3, box 2024^3 x 1012. The bound B(1/3, 1012, q) of Theorem 23 recomputes to 3.355e-5 (CHECKED). Its input, Proposition 43 with the seven-spin Lemma 44, was read but not verified.
- *The base is not delicate.* PROVED: X(100;b) <= 1.6e-5 for 0 <= b <= 1/36. Proof. A single link of SU(2) with staple sum B has a law whose mean of any 1-Lipschitz function moves by at most |Delta B| (covariance bound with variances <= 1), so each of its 18 partners has influence at most b, and 18 b <= 1/2.
  The mean plaquette in two tori with sides >= 2R+3 therefore differs by at most 16 * 2^-R. By BH Corollary 10 (p. 120) psi_T <= 96 T^4 b * 16 * 2^-R with R = 48. QED
  A lower base only means that the ladder hypothesis is needed for more couplings. So the logic of Lemma S does not depend on Theorem 57; the position 1/3 does.

## 2. Lemma S in final form

### 2.1 Chains
SU(2), Wilson action. S_j = 1012 * 2^j. t(T;b) as above.
A **chain for b** is an integer n >= 0 with couplings b_n = b, b_(n-1), ..., b_0, where b_0 lies in [0,1/3], such that each step j = 1..n is of one of two types:

- (C) *comparison*, a hypothesis: t(S_j; b_j) <= t(S_(j-1); b_(j-1)) + e_j, e_j >= 0;
- (F) *free doubling*, no hypothesis: b_j = b_(j-1).

Put u_0 = 3.4e-5, u_j = u_(j-1) + e_j at (C), u_j = 90 u_(j-1)^2 at (F). The chain is **good** if u_j <= 1/180 for all j. No sign of b_j - b_(j-1) and no monotonicity of X in b is assumed.

**Lemma S. PROVED** (from BH Theorem 11, our doubling step t(2T) <= 90 t(T)^2 for t(T) <= 1/90, weak-target/ Theorem 2, and QUOTED BH Theorem 57). If b has a good chain of length n, then
 (i) t(S_n;b) <= u_n <= 1/180;
 (ii) **D_b(m) <= 1080 * 2^(-m/(2 S_n)) for every integer m >= 16 S_n**; for m >= 32 S_n this is below 3e-7;
 (iii) D_b(m) <= 24576 b m^4 * 2^(-m/(2 S_n)) for every m >= 3.
*Proof.* (i) t(1012;b_0) = e^X - 1 <= 3.4e-5. A free step holds because u <= 1/180 < 1/90. Induct on j.
(ii) At the fixed coupling b, t(2^i S_n) <= (90 u_n)^(2^i)/90 <= 2^(-2^i)/90. Take i >= 3 with 2^(i+1) S_n <= m < 2^(i+2) S_n and T = 2^i S_n. For w in {m,2m}^3 all sides lie in [2T, 8T), so BH Theorem 11 gives log(1 + S(T;w)) <= 512 X(T) <= 5.69 * 2^(-2^i).
Hence S(m;w) <= S(2T;w) <= S(T;w)^2 <= 36 * 2^(-2^(i+1)), and 2^(i+1) > m/(2 S_n). Finally D_b(m) <= 30 max_w S(m;w).
(iii) For m < 16 S_n use D_b(m) <= -log Z((2m)^4) <= 96 b m^4 (Jensen, weight exp(-b sum s)) and 2^(-m/(2S_n)) >= 1/256. QED

(ii) and (iii) are form (c) with X(b) = 2 S_n/log 2 and p = 4. **So the full torus trace is delivered**, for D itself and not only for the eigenvalue ratio.

**Corollary S1 (slope). PROVED.** Suppose every b >= b_* has a good chain with n <= (b - 1/3)/(kappa log 2) + n_0. Then (c) holds with X(b) <= 2920 * 2^(n_0) * exp((b - 1/3)/kappa), and limsup log X(b)/b <= 1/kappa. This is below (3/2) C_0 exactly when **kappa > (2/3) c1 = 0.24767**.
The fixed-drop lemma of COMPARISON.md is the case n_0 = 1, all steps (C), b_(j-1) = b_j - kappa log 2.

**Corollary S2 (errors that do not decay). PROVED.** Repeat the block "one step (F), then r steps (C)", each (C) with drop delta and error at most eps. The chain is good if r eps <= 1/360, for chains of any length: 90/180^2 = 1/360. The mean drop is r delta/(r+1). So the conditions are

  r eps <= 1/360 and r delta/(r+1) > (2/3) c1 log 2 = 0.17168.

With the full one-loop drop delta = 0.2575 one needs r >= 3 and may allow eps = 9.2e-4 at every step, for ever. With the measured drop 0.210 one may take r = 5, eps = 5.5e-4. The constant is sharp for this recursion: 1.02/360 already escapes (CHECKED). Moreover (C) is needed only where the coarse box already has t <= 1/180.

### 2.2 Weakest version that still gives the continuum gap
**Theorem W. PROVED relative to Theorem A of two-cutoffs/** (hence to the text, to ML1 and P1 of our files, and to trajectories with the schedule S* used there). Fix D < 2 and the constants C, K_1, B of Theorem A. Suppose that for ONE K >= K_1 and ONE M in 4B*N with M >= C s_K and C M^4 a_K^D <= 1/100,
every b in the interval I = {beta_K(M;h) : |h - beta-bar| <= eps(M)} has a good chain with 32 * 1012 * 2^n <= M/a_K. Then the continuum theory has a gap at least 0.0109/M, a unique vacuum and one phase.
*Proof.* Lemma S(ii) at m = M/a_K gives D_K(M;h) <= 3e-7 on the window. Theorem A gives D_N(M;h) <= 0.0101 < 1/46 for all N >= K, uniformly on the window. This is form (a) of PAPER.md at R_0 = M. (With C M^4 a_K^D <= 2^-14 the gap is at least (log 2)/M.) QED

Such K and M exist if the bound on n in S1 holds for b in I along some sequence K -> infinity. Choose c1/kappa - 1 < z < D/4 and M next to a_K^(-z); b = c1 s_K (1+o(1)) [p.197] and the strict inequality absorbs the o(1) and all constant factors.

What is therefore **not** needed: all b; all rungs; monotonicity in b; a drop at each step; errors that decay; the exact one-loop rate; b_j far from the base; uniformity in anything but the chain length.
What **is** needed: finitely many comparisons, along the orbits that start in one very short interval I of couplings.
*Uniformity over the window.* Each b in I may have its own chain. Only the common bound on n enters. A jump of n by one inside I is harmless.

### 2.3 Dependencies
Lemma S and S1, S2: elementary, plus the quoted base. From there to the continuum: Theorem A (one internal referee; its rate for the arrays is closed in PAPER.md section 5 without a referee; one read-off rests on prose), then the passage of section 3. SU(2) only as stated. For other simply connected G the base coupling and c1 change.

### 2.4 The end-point form is form (c)
Let l(b) = min{T >= 3 : t(T;b) <= 1/180}. **PROVED:** (c) holds if and only if limsup log l(b)/b < (3/2) C_0.
From (c): X(T) <= P(T) <= D(T), so l(b) <= C X(b) log(b X(b)). Conversely apply Lemma S(ii), (iii) with S_n replaced by l(b). QED
So the ladder with prescribed end points is form (c), and the ladder with steps is a sufficient condition for it. In BH's language it is their weakest bound (P) (Remark 14, p. 249) with the two-loop length replaced by any length exp(sigma b), sigma < 4.0376. In terms of l, (C) and (F) say how fast log l may grow: at mean slope below 4.0376.
The drops quoted by BH from string tensions correspond to slopes 3.30, 2.73, 3.19 (CHECKED; string tension used in place of X; MODEL).

### 2.5 What the condition says about the continuum box number
Let a(b) = exp(-C_0 b) up to logarithmic corrections, and x_a(L) = t(L/a; b(a)), the box number at physical size L and spacing a; x(L) is its limit a -> 0. A comparison step with drop delta = kappa' log 2 reads

  x_a(L) <= x_(lambda a)(theta L) + eps, lambda = 2^(kappa'/c1), theta = lambda/2.

- kappa' = c1: theta = 1. The same physical box at spacings a and 2a: **a pure cutoff effect**.
- kappa' = (2/3) c1: lambda = 1.587, theta = 0.794. For a -> 0: **x(L) <= x(0.794 L) + eps**, that is, the box number does not rise when the box grows by 26 percent.
- Free step: x(2L) <= 90 x(L)^2, a theorem when x(L) <= 1/90.

Along a chain from coarse to fine the physical size only grows, from the base box to M, which is of order a^(-z), z < 1/2. The couplings between the base and the top split into three ranges.

| Range | What is asked | Status |
|---|---|---|
| 1/3 < b <= b_1, b_1 of order one (say 2.5) | One finite lattice statement: for some side S, t(S;b') <= 1/360 for all b' in one interval of length delta below b_1. **No rate is asked**: any finite S will do if K may be large, because S enters only through n_0 | Open. No method known. This is where Z_2, 4D U(1), patterned couplings and actions with a first-order transition must fail, and where the base fails at theta = pi. Reaching b = 2.5 at the mean drop 0.1717 takes 13 rungs, side 8.3e6; the box expected to suffice there has side of order 20 (MODEL). So the difficulty is to prove any bound, not a sharp one |
| b_1 <= b <= b_K | At fixed physical size L >= L_1 with x <= 1/180: halving the spacing changes the box number by at most about 9e-4, uniformly in the spacing. Boxes are larger than the correlation length, so finite-volume perturbation theory does not apply | Open in this range. **Theorem A does not cover it**: it compares depths N >= K >= K_1 of one trajectory, whose bare couplings lie above beta-bar, and beta-bar is at least exp(exp(16)) in the printed schedule (expert summary, section 3) |
| b >= b_K | Nothing | Theorem A |

*Must-fail cases.* In 4D U(1) at large b the box number tends to a constant, and steps in the second range are expected to hold there (MODEL). So the second range alone cannot produce smallness; the first range must. This agrees with the filters listed in 3.2.

### 2.6 Corrections to the text of 3.2
1. *Quantifier.* Replace "for the couplings and rungs met below" by the chain definition. X(T;.) is not known to be monotone in b, so (SL_kappa) for a larger kappa does not formally imply it for a smaller one. Chains with free couplings b_(j-1) avoid this.
2. *Budget.* With our doubling the total rise allowed in X is log(1+1/90) - 3.4e-5 = 0.0110, not 1.6e-4 (factor 69). With free steps no total budget is needed (S2).
3. *BH's own slack.* (LX) and (SS) ask the one-loop drop at every rung. (SSD) (Definition 21, p. 241) asks it only up to a bounded total lag, and BH says (p. 242) that on a bounded window any positive drop is enough. Credit this. New here: a lag that grows linearly in b, up to one third of one-loop running.
4. *BH Remark 16 (p. 250)* explains why comparison at the matched coupling cannot give (R): the reference map lowers the coupling by more than the matched one. For kappa log 2 below the matched drop this obstruction is absent. Worth saying; it is the real advantage of the smaller slope.
5. *Bullets 3 and 4* (X about (3/2) log b at small physical size; change of the free modes -0.270 and -0.060) describe pairs with b -> infinity at fixed S_j. No chain visits them, since every box on a chain is physically larger than the base box.
   They matter only for the stronger statement "for all b > 1/3 and all j". There, at fixed j and b -> infinity, the sign of the difference is decided by a constant that includes the zero modes; the free non-zero modes alone (recomputed: -0.270, -0.060, CHECKED) do not settle it. Use the chain form.
6. *"Strict inequalities with room"* is right on the chain only in the sense of S2: a fixed error per step.
7. *Scope.* Add "for trajectories with schedule S*" wherever Corollary B is used.

Suggested replacement for the lemma in 3.2: the chain definition, Lemma S, S1, S2 and Theorem W above, followed by the table of 2.5.

## 3. Theorem B1 without bounds on unbounded fields

### 3.1 Two lemmas
Let R be a positive Hilbert-Schmidt operator with simple top eigenvalue 1, eigenvectors phi_i, eigenvalues r_1 = 1 > r_2 >= ..., Omega = phi_1. A bounded function G of the slab [0,w] has a slab operator; let X be its normalised form (X = R^w for G = 1).
Write Z = Tr R^M, mu(G) = Tr(X R^(M-w))/Z (torus, period M), mu0(G) = <Omega, X Omega>, theta(G)* the complex conjugate of the time reflection of G, tau_s the time shift, and C(G) = mu(theta(G)* G) - |mu(G)|^2.

**Lemma 3.1 (BH Lemma 14, p. 40).** If M >= 2w+2, then |mu(G) - mu0(G)|^2 <= (Z - 1) C(G).
*Proof (short form).* Let p_i = r_i^M/Z and a_i = r_i^(-w) <phi_i, X phi_i>, over r_i > 0. Then mu(G) = sum p_i a_i. Also mu(theta(G)* G) = Z^-1 sum r_i^(M-2w) |X phi_i|^2 >= sum p_i |a_i|^2. So the variance of a under p is at most C(G).
With p_1 = 1/Z and a_1 = mu0(G), any random variable satisfies (p_1/(1-p_1)) |a_1 - mean|^2 <= variance. QED

**Lemma 3.2 (BH Lemma 12, p. 36).** If r_2 <= rho, F and H are bounded slab functions and s >= s_1 >= 0, then |mu0(theta(F)* tau_s H) - conj(mu0(F)) mu0(H)| <= rho^(s-s_1) [C0_F(s_1) C0_H(s_1)]^(1/2), where C0_F(s) = mu0(theta(F)* tau_s F) - |mu0(F)|^2.
*Proof.* With psi = X_F Omega minus its component along Omega, the left side is |<psi_F, R^s psi_H>|. Write R^s = R^(s_1/2) R^(s-s_1) R^(s_1/2) on the complement of Omega and use Cauchy-Schwarz. QED

Both constants are themselves correlations at separated points. That is the whole gain.

### 3.2 Replacement text for Steps 2, 3, 4 of B_PROOF section 3
**Step 2' (lattice functions).** (The method of Steps 2' to 5' is that of Bhattacharjee, Bhattacharya, Lockwood, Romanov, Sessford and Singha Roy, preprints.org 202611.1282 v4: Lemmas 12 and 14, Proposition 4, Theorems 14 and 15.)
A cluster c is a finite list of labels with a smooth test function phi of compact support in configurations of distinct points whose times all lie in (delta, d), delta > 0, d an integer. Its lattice function at (N,R) is g_c = a_N^(4m) sum_x phi(x) prod_i O_N(v_i; x_i), a **finite** sum of continuous functions on a compact space.
For fixed N and R it is bounded and gauge invariant. **The size of the bound is never used.** For large N it lives in a slab of width at most (d + 1)/a_N. Let F, H be finite linear combinations of such functions and constants. Reflection and conjugation act on the literal labels [p.18, 270], so theta(F)* tau_sigma H is again a combination of lattice functions of clusters at distinct points,
for every integer sigma >= 0 (1/a_N is an integer). After a shift by d + 1 its times are positive too, so it may be reflected again.

**Step 3' (torus inequality).** Fix integers sigma >= sigma_1 >= 0 and R > 2 sigma + 4 d + 8 in the set of periods; let N >= N(R), M = R/a_N, omega_(N,R) the torus state, eps = S(M;w) <= 2000 d_j from Step 1, rho^(1/a_N) <= e^(-m_*) from (3.1). Put Q_0 = theta(F)* tau_sigma H, Q_1 = theta(F)* tau_(sigma_1) F, Q_2 = theta(H)* tau_(sigma_1) H.
Apply Lemma 3.2 with s = sigma/a_N, s_1 = sigma_1/a_N, and replace each vacuum value of F, H, Q_0, Q_1, Q_2 by the torus value with Lemma 3.1. The result is

 |omega(Q_0) - conj(omega(F)) omega(H)| <= e^(-m_*(sigma - sigma_1)) [(omega(Q_1) - |omega(F)|^2 + E)_+ (omega(Q_2) - |omega(H)|^2 + E)_+]^(1/2) + E, (3.3')

where E is bounded by eps^(1/2) times a fixed continuous function of the finitely many numbers omega(G), omega(theta(G)* G), G in {F, H, Q_0, Q_1, Q_2}.

**Step 4' (limits).** All these numbers are tested correlations at distinct points. They converge as N -> infinity at fixed R along the full sequence, and then as R = R_j -> infinity [(3.6), p.18; Theorem 4.2(2), p.22]. In particular they stay bounded along these limits. Since eps -> 0 as R -> infinity, uniformly in N >= N(R), E -> 0. Hence

 |S(theta(F)* tau_sigma H) - conj(S(F)) S(H)| <= e^(-m_*(sigma - sigma_1)) [S_c(F;sigma_1) S_c(H;sigma_1)]^(1/2), S_c(F;s) = S(theta(F)* tau_s F) - |S(F)|^2 >= 0. (3.4')

**Step 5' (spectrum).** Take sigma_1 = 0, H = F, u = psi_F - S(F) Omega. Then (u, E_sigma u) <= e^(-m_* sigma) |u|^2 for all integers sigma >= 0. As in Step 5, 1_[0,m_*)(H) u = 0. The psi_F are dense in H_0 by its definition [p.19: positive-time words are smeared words]. This proves (1).

**Step 6, change in (2).** Let A, B be clusters of distinct points in the ball of radius r, |b| >= 2r + 2, and g in SO(4) with g e_4 = b/|b|. By covariance S(A tau_b B) = (psi_(F_g), E_t psi_(H_g)) with t = |b| - 2r - 2, F_g = Theta(tau_(-r-1) g^-1 A), H_g = tau_(r+1) g^-1 B; both have times in [1, 2r+1]. Vectors of point clusters exist in H_0 as limits of smeared ones, since S is continuous at distinct points.
By (1), |S(A tau_b B) - S(A) S(B)| <= e^(-m_* t) |u_(F_g)| |u_(H_g)|. The norms squared are S_c(F_g;0) and S_c(H_g;0), continuous in g on a compact group. So C does not depend on the direction of b. The slab operators I_A(d) are not needed.
(3) and (4) stay as they are.

**Theorem B1'. PROVED relative to the inputs listed next.** With Steps 2' to 5' and the change in Step 6, Theorem B1 holds as stated. F4 (Schatten bound of slab operators) and F5 (one-cell bound) are no longer used.

### 3.3 What B1 still needs
| Input | Used for | Is it a bound on unbounded fields? |
|---|---|---|
| Positive transfer operator, trace formula (F3) | Lemmas 3.1, 3.2, Step 1 | no; elementary for the Wilson action |
| Test (T) and Proposition A at the couplings beta_N(R) | eps -> 0, rho | no |
| Existence of the iterated limits (3.6) for each finite list, including lists copied up to four times by reflection | Step 4' | no, a convergence statement. The text's **proof** of it does use its cell bounds [p.262-270]. So the dependence moves into a quoted theorem; it does not disappear |
| Reflection and conjugation act on the literal labels | Step 2' | no |
| O(4) covariance and continuity of S at distinct points (Theorem 4.2) | (2) only | no |
| Decomposition S = integral of S_alpha, Wightman boundary (F7) | (3), (4) only | no as used. Alternative without phases: BH Theorem 15(iv), p. 87 |

Further gains. Coordinate ties need no separate argument, because smeared clusters are used. (At fixed period the point version is also available: Corollary 29.4 [p.326] gives uniform convergence on compact sets of distinct points, ties included.) The lattice sequence and N(R) may be arbitrary. The theorem holds for any construction with (3.6), as in BH Theorem 15; its generality is BH's.

*Correction to 3.5.* "This should replace Step 2" should read: Lemma 14 with Lemma 12 replaces Steps 2 to 4 and the slab operators in Step 6(2). Question 1 of the expert summary can be reworded for Theorem 2: "Is the use of (3.6) for reflected and doubled clusters right?"

### 3.4 The q-level theorem can be treated the same way; uniqueness not yet
*q levels (COVER.md 5.5, Step 1). PROVED for that step.* Let p_i, a_i be as in Lemma 3.1 and eta_q = sum_(i>q) p_i. For Q = theta(F)* tau_s F the slab operator is X* R^s X >= 0, and by Cauchy-Schwarz

 Z^-1 sum_(i>q) sum_j r_i^(M-2w-s) r_j^s |X_ji|^2 <= eta_q^(1/2) mu(theta(Q)* Q)^(1/2).

This bounds the states i > q in the trace by a separated correlation. For i <= q < j and s >= s_1: if r_i^(1/a_N) >= e^(-eta), then r_j^s r_i^(M-2w-s) <= e^(-(m-eta)(s-s_1)a_N) r_j^(s_1) r_i^(M-2w-s_1), and the sum is at most that factor times mu(theta(F)* tau_(s_1) F);
the other i <= q have p_i <= e^(-eta R) and contribute at most (q e^(-eta R))^(1/2) mu(theta(Q)* Q)^(1/2). Let R -> infinity, then eta -> 0. The constant C_A of COVER.md is not needed for this step. (Both inequalities CHECKED on random matrices.)
*Uniqueness (uniqueness/ML2_PROOF.md, Theorem 3, step 1)* compares states on boxes of different shape along a growing number of moves. Each application of Lemma 3.1 doubles the cluster, so the number of copies grows with the number of moves. **There the slab bounds are still used.** I did not find a replacement.

## 4. Table entries checked by search in the preprint

| Entry | Search | Result |
|---|---|---|
| **Threshold 1/46 on (2L)^3 x L**, "ours stronger on this box" | 1/46, 1/45, 1/90, 1/92: no hit. All statements with "threshold", "fixed point", "fractional", "aspect ratio" listed and the relevant ones read | **Stands.** On this box BH print 1/4097 (Theorem 12), and Corollary 36 (p. 254) gives 1/246.6. The limit of Corollary 7 is 1/204.2. A scan over the time-first steps of Theorem 67 started from this box gives the same limit, X = e^-6 to first order (CHECKED). Factor 4.4 to 5.4. **Add:** Theorem 63 (p. 287): on (24T)^3 x T the test psi <= log(3/2) suffices; and (B*), Theorems 8 and 9 (pp. 71-72), a one-scale test on all boxes with sides in [2T, 48T). Its number 1/20 is normalised to volume (96T)^3 and is not a competing threshold for this box |
| One-box test, ascent, zero-one law, continuum passage: "same, BH first" | Lemma 35, Theorems 11-15 read with proofs | **Stands**, pages correct. The method of our Theorem 2 after section 3 above is BH's |
| **Two-cutoff margin**, "not in BH" | Symanzik, irrelevant, cutoff effect, lag, slope, two spacings, two resolutions, power of the spacing, growing t_0 | **Stands.** BH always keep the box at a bounded physical size (T_0 <= t_0 N) and never compare two spacings quantitatively; p. 248 names the continuum limit of the box pressure as a hypothesis. **Correct the row and 3.2:** a bounded lag, and any positive drop on a bounded window, are BH's (pp. 241-242) |
| **Uniqueness across periods**, "not in BH" | subsequence, unique, same limit, every limit, independent | **Stands**, and BH say so directly: "different subsequences may give different limits, each with the same gap" (p. 88). Cite this rather than p. 31, which is about the order of two volume limits. What BH do prove is a unique vacuum for each limit |

"Not in BH" means not found by these searches and readings.

## 5. Not covered
The proofs of BH Proposition 43, Lemma 44 and Section 21; the other rows of the table; Theorem A of two-cutoffs/ (it has its own referee); literature other than BH; numerical data behind the quoted string tensions.
In section 2.5 the statement about the second range is a reformulation and not a result: no bound on the cutoff effect between b_1 and b_K is known to me.
