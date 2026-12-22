# ML2: the field normalisation on two periodic boxes, the moving target, and independence of the periods

22 Dec 2026 (+04). Status: PAPER PROOF, NOT REFEREED. It is relative to OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026 (cym.txt, cited [p.N]): its constructions and one-period
estimates are taken as given, not checked by us. Uses ../two-periods/ML1_PROOF.md with its section 12 (refereed once), ../continuum-transfer/B_PROOF.md with its section 10 (refereed once), and for q >= 2
../cover-groups/COVER.md section 5 (refereed once). No claim of novelty (prior art not searched). Nothing here bears on whether the box test holds.

## 0. Result

| Item | Status |
|---|---|
| **Theorem 1** (ML2, first half). At one bare coupling, for admitted R <= R' and every N: norm of N_{N,R} N_{N,R'}^{-1} - 1 is <= theta^src(R), and theta^src(R) -> 0 | proved relative to the text, sections 2-4; read-offs in section 8 |
| **Theorem 2** (ML2, second half). S_{N,R}[b_N] -> S_R[b] whenever b_N -> b; so S_R[.] is continuous | proved relative to the text, section 5 |
| **Theorem 3** (q = 1). Under the box test, S_R converges as R -> infinity through ALL admitted periods; one limit theory | proved from Theorems 1, 2, ML1 and B1, section 6 |
| **Theorem 4** (q >= 2, one bare coupling). (T_q) at one box: the torus states of the lattice theory converge as the box grows, no subsequence | proved, section 7; uses COVER 5.2-5.4 only, not the text |
| **Theorem 5** (q >= 2, continuum). (T_q) plus "the q tolerated levels are degenerate on the scale of the box" gives the conclusion of Theorem 3 | proved, section 7 |
| (T_q) alone, q >= 2, in the continuum | NOT proved to give uniqueness. Reduced to Missing Lemma 3 (section 7.5) |

Theorems 1 and 2 use no box test and no restriction on the group beyond [p.14].

**Why it is true.** The normalisation is read off a finite list of curvature jets at one point. One step moves this list by a sum over short diagrams near the point, so it can feel the box only through diagrams
that reach length R/a_{m-1}. *The danger:* the coordinate map is expanding. Coordinates grow by L^{D-n} per step, over all levels by up to a_N^{-D}, so a small error per step is not enough. *What saves it:* at level m
all errors, including those in the vacuum data, are exponentially small in R/a_{m-1}, and a power of 1/a_{m-1} times exp(-c R/a_{m-1}) is summable. *Extremal case:* one source label winding the box at the coarsest
levels, where R/a_{m-1} is about R; this gives the size of theta^src(R). *Hypothesis that does the work:* the common bare coupling (then all vacuum differences start from zero at the top [ML1, clause (d)]).
*Units:* lengths at level m in native sites, R/a_m; coordinates are those of a_m^D times the physical insertion; D = weight bound.

## 1. Objects

F^N_c = a_N^{-D}(c_0 + sum_{alpha>0} t_N^{-l_alpha} c_alpha f_alpha), f_alpha on one fixed stencil Y_D [p.18, 247]. As a function of links it is the same at every period. N_{N,R}(c) = c_{m_d}(F^N_c), the coordinates after
exact transfer to the reference level m_d, and O_{N,R}(v;0) = F^N_{N_{N,R}^{-1} v}; other anchors carry literal translates [p.18, 247]. Hence, for two periods,
 O_{N,R'}(v;x) = O_{N,R}( N_{N,R} N_{N,R'}^{-1} v ; x )  as functions of links.                                                   (1.1)

**The step.** At level m the insertion is (c, Rem): Rem = regular F_i with o in X_i, F_i(1) = 0, Jet F_i = 0, and forced K^s_gamma with o in X_gamma [p.228]. On a given vacuum input omega = (z,x) the transfer is linear
[p.229, 239] and, by (21.10) and (17.4) [p.202, 229],
 c' = B D_m c + b(c,Rem),   Rem' = C(c) + Q(Rem),                                                                     (1.2)
B = B_tri and D_m from (21.8) [p.227]. The unit is transferred exactly [p.247]. B_tri D_m involves only thresholds, L and the fixed representatives: no period, no coupling.
Bounds, uniform in the period [p.229, 246, 267]: |B|,|B^{-1}| <= C_m, |D_m^{-1}| <= 1, |b| <= eta_m(|c|+|Rem|), |C(c)| <= C_m|D_m c|, |Q| <= q_m, with cone numbers K_m so that
 C_m eta_m(1+K_m) <= 1/2,   2C_m(C_m + q_m K_m) <= K_{m-1},   2C_m(q_m + K_{m-1} eta_m)K_m/K_{m-1} <= 1/3   [p.202].                      (1.3)
**Graphs.** Bare columns stay graphs Rem = Y_m c, |Y_m| <= K_m; c_{m-1} = D[Y_m] c_m with D[Y] = B D_m + b(1,Y); |D[Y]^{-1}|, |D_m D[Y]^{-1}| <= 2C_m; Y_{m-1} = (C + Q Y_m) D[Y_m]^{-1} [Prop. 17.7, p.202-203]. So
 N_{N,R} = P_N,  P_m := D[Y_{m_d+1}] ... D[Y_m];  |P_m| <= prod 2C_i L_i^D,  |P_m^{-1}| <= prod 2C_i   [(22.4), p.247].                         (1.4)

R-small labels, kappa_m, Delta_m, transplant, x^s: ML1 Def. 2.3 and Lemma 2.5. A source label is R-small if its complete support, which contains the anchor, has diameter < kappa_m R/a_m. Rem^s, Y^s = parts in R-small
labels. eps = eps_kin; e_m^R = its value on the trajectory.
**Threshold.** To ML1's period threshold add: every canonical output support, i.e. a hull of radius C r_{m-1} around o' (the text allows a 1000 r halo, p.230), and Y_D are R-small at every level m > m_d. For a fixed family
this holds for all large R, since r_{m-1} a_{m-1} is bounded [p.196].

## 2. What sees the period

**Proposition 2.1 (locality of the source step).** Fix N, m, z. For R-small output labels, the coefficients of Rem', and the contribution of each such label to c', are
 Phi( z, x^s, eps ; c, Rem^s ),
linear in (c, Rem^s), with the same Phi and the same list of labels for every admitted period R' >= R.
Proof. "At a singleton, each labelled output contains exactly one source occurrence ... All its other factors come from the unmarked construction" [p.239]. So only the source occurrence is new against ML1, Prop. 3.1:

| # | Operation | Pages | Why an R-small result is the same function at R and R' |
|---|---|---|---|
| S1 | Canonical input t^{-l} f_alpha, indicator of Y_D | 224, 228 | fixed stencil, fixed function, no dependence on R |
| S2 | Reindexing, protectors, split of a regular source into isolated part and companion | 232-233 | decided by "complete query at all these sites"; all queried sites are in the support |
| S3 | Component integral with one source occurrence | 233-235 | "exactly those of the unmarked calculation": scalar, normalisation, conditional covariance; ML1 rows 2-5 |
| S4 | Isolated term (21.15): E_tag E_C[chi F] | 231, 240 | windowed covariance and mean, "no-hole data"; ML1 row 2 |
| S5 | Connected logarithm, term linear in the marker | 235-236 | overlaps only; ML1 remark (iii) |
| S6 | Forced exclusions, omitted clusters, mergers | 237-238 | union supports, labelwise |
| S7 | Vacuum reset and attachments acting on the source | 237 | "applied only to the marker-free part of the additive bulk"; its factors multiply the source and are merged into forced labels. T, T_0, T_j are the same at both periods (ML1 row 9); eps_kin is the one number eps |
| S8 | Extraction (21.21): Jet at o', move to Y_D, indicator corrections | 238 | one label at a time; the jet uses the local lift [p.17, 223]; corrections are attached to forced labels they meet |
| S9 | Rescaling by L^D, unit | 229, 247 | explicit numbers |

Supports only grow, so every constituent of an R-small output label is R-small (ML1 Lemma 2.6; [p.230, 232-233, 237-238]), whether it is a vacuum label or the incoming source label. This is why x^s and Rem^s suffice.
The full-cover column A_0, the periodic tree tags in A_tr and the polynomial directions [p.226, 243-245] occur only in the ESTIMATES of c' - B D c, never in its definition. QED

**What does see the period:** (P1) c' is a sum over ALL output labels at the anchor, also long ones; for labels that wrap only the constant is read [p.17, 231], and wrapping is tested against the period in use; (P2) eps;
(P3) the vacuum input: z and x^s differ at the two periods; (P4) long parts of Rem and x, which by 2.1 reach R-small outputs only through (P1), (P2). There is no other place.

## 3. One step at two periods

Let D*_m := R/(60 r_{m-1} a_{m-1}) and lambda_m := C_m p_m L_m^D, p_m the post-L power in (21.13) [p.231].

**Lemma 3.1 (long labels).** At every period R' >= R the output labels that are not R-small contribute to c' at most lambda_m e^{-a D*_m}(|c| + |Rem|).
Proof. (21.13) bounds the source mass, "generated coordinates" included, at every exponent of a fixed list containing a_in + 20 [p.229, 231]; the input uses only a_in. A label with diameter >= R/(20 a_{m-1}) has cover
number >= D*_m (ML1 2.2). Its coordinate is <= C_J times its norm, wrapping or not [(21.2), p.223]. So the part beyond D*_m is e^{-a D*_m} times the mass at the higher exponent. The sum is at one root: no volume. QED

**Lemma 3.2 (dependence on the vacuum input, one period).** The sums over R-small output labels in (1.2) change, when (z,x,eps) changes within the band, the 1/4 ball and |eps| <= 1/2, by at most 4 Omega times the bounds of section 1, where
 Omega = ||x_1 - x_2|| + |z_1 - z_2|/r_m + |eps_1 - eps_2|.
Proof. The bounds of section 1 are absolute sums over labels, so they hold for partial sums (the one canonical label carrying B D c is R-small). They hold, with holomorphy, for ||x|| < 1/2, |z - B| < r_m, |eps| < 1
(read-off 1). Cauchy with radii 1/4, r_m, 1/2. QED

**Lemma 3.3.** At one bare coupling, periods R <= R', let Y^R_m, Y^{R'}_m be the graphs, y_m := |(Y^R_m - Y^{R'}_m)^s|, delta_m := D[Y^R_m] D[Y^{R'}_m]^{-1} - 1,
 g_m := 8( Delta_m + |z_m - z'_m|/r_m + |e_m^R - e_m^{R'}| ) + 4 C_m(1+K_m) lambda_m e^{-a D*_m}.
Then y_N = 0,  y_{m-1}/K_{m-1} <= (1/3) y_m/K_m + g_m,  |delta_m| <= y_m/K_m + g_m <= sum_{j>=m} g_j.
Proof. *Top.* The first remainder is the complement of the stencil indicator merged with the forced start labels it meets [p.248, (22.5)], labelwise, a function of x_N^s; and Delta_N = 0 (ML1(d)). So y_N = 0.
*Step.* Write 1, 2 for R, R'. By 2.1 the R-small part of (C+QY)_2 is the period-R function at the arguments (z', x'', eps'; c, Y_2^s c), x'' the transplant. So the comparison is made at ONE period:
 |[(C+QY)_1 - (C+QY)_2]^s c| <= q_m y_m |c| + 4(C_m|D_m c| + q_m K_m|c|) Omega_m,
 |(D_1 - D_2)c| <= eta_m y_m|c| + 4 eta_m(1+K_m) Omega_m|c| + 2 lambda_m(1+K_m)e^{-aD*_m}|c|       (3.1 once at each period; B D_m cancels).
Insert in (Y'_1 - Y'_2)^s = { [(C+QY)_1 - (C+QY)_2]^s - (Y'_2)^s (D_1 - D_2) } D_1^{-1} and use |D_1^{-1}|, |D_m D_1^{-1}| <= 2C_m, |Y'_2| <= K_{m-1} and (1.3): the y-terms give the factor 1/3, the Omega-terms <= 8 K_{m-1} Omega_m.
For delta_m multiply (D_1 - D_2) by |D_2^{-1}| <= 2C_m; 2C_m eta_m K_m <= 1. Iterate. QED

## 4. Theorem 1

**Theorem 1.** Fix a finite label family of weight <= D and an admitted schedule with S, S' of ML1. Let R <= R' be admitted, R above the threshold, and let both periods run from the same bare coupling, one of them with target within r_b/2 of
beta-bar (the other trajectory is then successful too, B_PROOF P1). Then for all N >= m_d: | N_{N,R} N_{N,R'}^{-1} - 1 | <= theta^src(R), with theta^src independent of N and R', decreasing, and theta^src(R) -> 0.
Proof. Let A_m = P_m^R (P_m^{R'})^{-1}. Then A_m = P_{m-1}^R (1+delta_m)(P_{m-1}^{R'})^{-1}, so
 N_{N,R} N_{N,R'}^{-1} - 1 = sum_{m=m_d+1}^{N} P^R_{m-1} delta_m (P^{R'}_{m-1})^{-1}.                                                  (4.1)
With X_m = 1/a_{m-1}, (1.4) and sum log 2C_i = o(s_m) [p.248]: |P_{m-1}||P_{m-1}^{-1}| <= K X_m^{D+1}. By 3.3 the sum is <= K sum_j j X_j^{D+1} g_j.
P1 and ML1(b): Delta_j + |z_j - z'_j| <= 2.62 U_j and |e_j^R - e_j^{R'}| <= (4/3)2.62 U_j + theta_j, so the vacuum part of g_j is <= 8(7U_j + theta_j), with U_j <= 3 sum_{i>j} i theta_i(R), theta_i(R) <= K bh_i exp(-R X_i/(K bh_i)) (ML1 section 8).
The long part: p_j, r_{j-1}, C_j(1+K_j) <= K X_j by S' and (22.1) [p.215, 246], L_j^D <= K X_j since log L_j = o(s_{j-1}) [p.22], so it is <= K X_j^4 exp(-R X_j/(K bh_j)). Hence
 theta^src(R) := K sum_{i>=1} i^2 X_i^{D+5} exp( -R X_i/(K bh_i) ).                                                          (4.2)
X_i >= 3^{i-1} and bh_i is affine in log X_i up to a factor 2, so the sum converges, decreases in R and tends to 0. K depends on the family and the schedule and is not explicit. QED

Size: theta^src(R) = O(exp(-R/K')), from the levels with a_{m-1} of order one. Nothing in the proof is uniform in the weight D.

## 5. Theorem 2: moving target

**Theorem 2.** Fix an admitted R and a finite family. Let |b_N - beta-bar| <= r_b/2, b_N -> b. Then S_{N,R}[b_N] -> S_R[b], locally uniformly on configurations separated modulo R, also for lattice points tending to them.
Consequently b -> S_R[b](X) is continuous on that interval.
Proof. S_{N,R}[b_N] is the correlation at bare coupling beta_N(R;b_N), which exists and is unique [Prop. 34.1, p.340-342]. I go through the convergence proof and mark each use of the target.
1. *Fixed data.* The blocking prescription, hence alpha^N_m, F^N_m, e^N_m, is fixed "from the hatted sequence with initial value beta-bar" [p.340]: it does not contain the target. All bounds hold on the whole band [p.341-342, 345].
2. *Vacuum* (Theorem 17.4 [p.201]). The target enters in one line, "beta_0 = b_0", for the extracted limit. With b_N -> b every subsequential limit satisfies the limiting recursion with beta_0 = b. In the uniqueness
 step two limits have the same beta_0, so d_m <= sum_{j<=m} aa_j((4/3)v_j + d_j/r_j) as in the text, and they agree. The start x^N_N may depend on b_N: its influence at level m is <= 3^{-(N-m)}/4. So z^N_m -> z_m[b], x^N_m -> x_m[b] at every fixed m.
3. *One source* (Prop. 17.7 [p.202-203]). It uses convergence of the step maps on fixed inputs along the actual trajectory. The text derives this from strong convergence of the vacuum inputs at the fixed level and nothing else [p.267-268];
 step 2 gives that. The start graph has norm <= K_N by (22.5), uniformly on the band. So the normalised singleton data converge to those of b.
4. *Mixed terms and the stop* (Prop. 17.8 [p.203, 268]). Same remark; caps and separation gates do not contain the target. At the fixed stop the represented integrals are continuous in the norms, and the denominator with the scalar cancelled is
 bounded below uniformly on the band [p.197, 254]. So product expectations at aligned configurations converge to a number depending on b only.
5. *All positions* (R above the period minimum of Theorem 29.2). Value bounds (23.12) and first-difference bounds (Theorem 29.2 [p.321], used for a real target interval on p.345) are uniform in N and in the target. A dense set of aligned configurations and equicontinuity give the claim.
6. The constant sequence b_N = b identifies the limit as S_R[b]. *Continuity:* let b^k -> b, choose N_k increasing with |S_{N_k,R}[b^k](X) - S_R[b^k](X)| < 1/k and put b_N = b^k for N_k <= N < N_{k+1}. The first part gives S_R[b^k](X) -> S_R[b](X). QED

Second route, as a check: the proof of Prop. 34.1 uses the centre beta-bar only through positivity of a denominator [p.344], which holds at every real target of the band. Recentred at each point of the compact interval it gives, at fixed R,
convergence uniform in b, which is stronger than Theorem 2.

## 6. Theorem 3: all admitted periods, q = 1

**Theorem 3.** G compact, connected, simply connected, simple; schedule with S, S'. Suppose for one R_0 >= R_adm divisible by 4, with eps(R_0) < r_b/2 and eps(R_0) <= beta-bar/8,
 sup_{|b - beta-bar| <= eps(R_0)} D_infinity(R_0;b) < 2^-13.                                                                   (6.1)
Then for every finite list of labels S_R(X) := S_R[beta-bar](X) converges as R -> infinity through ALL admitted periods, locally uniformly, with all position derivatives, on separated configurations X of R^4.
So Theorem 4.2 of the text needs no choice of a subsequence of periods: every extraction gives the same hierarchy S, which by B1 has one vacuum, one phase and spectrum in {0} u [m_*, infinity), m_* >= (log 2)/R_0.
Proof. *0. Test.* By P1 beta_N(R;beta-bar) = beta_N(R_0;b') with |b'-beta-bar| <= eps(R_0); B2 (uniform on compact b-sets) and (6.1) give eta < 2^-13 with D <= eta at R_0/a_N, coupling beta_N(R;beta-bar), for all admitted R >= R_0 and N >= N(R).
*1. Two boxes, one coupling, literal cylinders.* Let R_1 = 2^k R_0 be large, R >= R_1 admitted, beta = beta_N(R;beta-bar), X with pairwise distinct coordinates on every axis. Claim, for N >= N(R,R_1,X):
 | omega_{N,R}(prod O_{N,R}(x_i)) - omega_{N,R_1}(prod O_{N,R}(x_i)) | <= C_X sum_{i>=0} d_{k+i-2},  d_j = C_0^{-1}(C_0 eta)^{2^j}, both states at coupling beta.       (6.2)
 Pass from the cube R through the cubes 2^i R_1, 2^i R_1 <= R, to R_1, one side at a time. Each move keeps all sides in a window [2L,4L], L = 2^j R_0/a_N. With the changed side as time, both states differ from the vacuum value of the same slab operator
 by <= 2 S(L;w)||F|| <= 4000 d_j ||F|| (B_PROOF 6.2). ||F|| <= product of one-cell seminorms on the smaller box up to a fixed factor, by lengthening from the smaller cube (B_PROOF 6.2). On the cube 2^i R_1 the cylinder O_{N,R}(v) equals
 O_{N,2^iR_1}(A v), |A - 1| <= theta^src(2^i R_1) <= 1, by (1.1) and Theorem 1; beta is there the successful coupling of a target within eps(2^i R_1) of beta-bar (P1); so Lemma 23.2 [p.262] bounds the seminorms, uniformly in admitted periods and
 in the target. The cell sides 2a_m fit an even number of times in all these sides, since they are divisible by 4 and 1/a_m is odd.
*2. Relabel on R_1.* By Theorem 1 replacing O_{N,R} by O_{N,R_1} costs <= C_X theta^src(R_1). The result is S_{N,R_1}[b_N](X), b_N = phi^N_R(beta-bar) the target at period R_1.
*3. N -> infinity.* b_N -> phi_R(beta-bar) (P2(ii), base R_1); Theorem 2 gives
 | S_R(X) - S_{R_1}[phi_R(beta-bar)](X) | <= err(R_1) := C_X( sum_{i>=0} d_{k+i-2} + theta^src(R_1) ).                                       (6.3)
*4. R -> infinity.* phi_R(beta-bar) converges through all admitted R (P2(iii), base R_1) and S_{R_1}[.](X) is continuous (Theorem 2). So the oscillation of S_R(X) at infinity is <= 2 err(R_1), and err(R_1) -> 0.
*5. All X.* Differences of any fixed order have cell bounds independent of N and R [Theorem 29.2, p.321], so S_R and its derivatives are equicontinuous on separated compacts and the generic X suffice. QED

Remarks. (a) The same proof gives convergence of S_R[b] for every |b - beta-bar| < r_b/2 - eps(R_0) for which the test holds around b. (b) No rate: the modulus of continuity of S_{R_1}[.] is not controlled uniformly in R_1.
(c) "Independent of the periods" is all that is shown. The schedule (L_m, J_m), the reference levels and beta-bar stay fixed; independence of them is not claimed.

## 7. What survives for (T_q), q >= 2

Notation of COVER.md section 5: B, A, R_q, tau. One bare coupling; (T_q) holds at L = R_0/a_N with constant eta, zeta := A^6 eta < 1. l_k = 2^k L. For transverse sides u l_k (u real, u l_k integer) let x_i(u) = lambda_i^{l_k}, x^_i = x_i/x_1,
Lambda(u) = x_1(u), s_a(u) = sum_i x^_i(u)^a. So Z(a l_k, u l_k) = Lambda(u)^a s_a(u). C = constants depending on q only.

### 7.1 Lemma 7.1 (long boxes). There is a_k = 2^{j_k} >= exp(c 2^k), c = c(q,zeta) > 0, k >= k_0, with sum_i x^_i(w) <= q+1 for all w in {1,a_k}^3; and sum_{i>q} x^_i(1,1,1) <= tau_k <= zeta^{c2^k}.
Proof. Take 2^{c_0} in [q,2q), l' = l_{k-c_0}. COVER Theorem 3: R_q(time l'; w l') <= A^{-6} zeta^{2^{k-c_0}} =: rho for w in {1..B}^3. The Step Lemma (COVER 5.3) also holds when transverse direction 1 is measured in the unit 2^j l' and time in the unit l':
its only other input is the tail with direction 1 as time, R_q(time 2^j l'; (c,w')l') <= R_q(time l'; (c,w')l') by (L1). So each doubling of the range of one direction costs a factor A; do the three directions in turn. After j doublings in each direction
R_q <= A^{3j} rho, allowed while this is <= A^{-6} [and A^{-3} <= 2^{-q}/(q+1)!]. (L2) with exponent 2^{c_0} >= q turns R_q at time l' into the tail at time l_k. QED

### 7.2 Lemma 7.2 (the ground energy is extensive). For u in [1,8]^3 and k >= k_0: |log Lambda(u) - u_1u_2u_3 log Lambda(1,1,1)| <= kappa_k and sum_i x^_i(u) <= q+2, kappa_k := C/a_k.
Proof. One direction, w' fixed: N(t,u) = Z(t,u,w') = sum_i x_i(u)^t = sum_i x_i(t)^u. Suppose sum_i x^_i <= Q = q+2 at transverse side 1 and at a = a_k. Then |log Lambda(a) - a log Lambda(1)| <= log Q, from N(a,1).
Upper: Lambda(u)^a <= N(a,u) <= Q Lambda(a)^u. Lower: Q^{-u}Lambda(1)^{au} <= Lambda(a)^u <= N(a,u) <= Lambda(u)^{a-1}N(1,u) <= Lambda(u)^{a-1} Q Lambda(1)^u. Both give |log Lambda(u) - u log Lambda(1)| <= 9 log Q/(a-1), and then
sum_i x^_i(u) = N(1,u)/Lambda(u) <= Q e^{9 log Q/(a-1)}. Do direction 1 with (w_2,w_3) in {1,a}^2, then direction 2 with (u_1,w_3), then direction 3; the losses in Q are exponentially small. QED

**Consequence.** Put Z^_k(n) = Z(n) / Lambda(1,1,1)^{n_1n_2n_3n_4/l_k^4}. For all boxes with sides in [l_k, 8l_k]: Z^_k(n) = s_{n_1/l_k}(n'/l_k) e^{O(kappa_k)}. The left side is symmetric in the four sides; the right side does not increase with
the time side. So **Z^_k is non-increasing in every side, up to factors e^{O(kappa_k)}**; consecutive k agree up to the same factors. Let S_k = s_1(1,1,1) at scale k (the cube l_k): 1 <= S_k <= q + tau_k and S_{k+1} <= S_k e^{C kappa_k}.
For comparison: (T) or q = 1 forces S_k -> 1 by itself. For q >= 2 the number S_k is what has to be controlled.

### 7.3 Lemma 7.3 (levels are dead or degenerate). Let m be an integer and suppose |Z^_k(n) - m| <= r <= c(q) for all boxes with sides in [l_k, max(3l_k, h)], for some h <= 8l_k. Then for transverse sides in that range the m top levels satisfy
sum_{i<=m}(1 - x^_i) <= C(r+kappa_k) and sum_{i>m} x^_i <= C(r+kappa_k).
Proof. s_a = m + O(r+kappa_k) for a = 1,2,3, so sum x^_i(1-x^_i)^2 = s_1 - 2s_2 + s_3 = O(r+kappa_k). So the levels below 1/2 sum to O(r+kappa_k) and those above 1/2 are near 1; s_1 counts them: m. As x^_i <= 1 all signs agree and s_1 gives the first sum. QED

**Lemma 7.4 (degeneracy improves on smaller boxes).** Let delta_k = sum_{i<=q}(1 - x^_i(1,1,1)). If delta_k <= 1/2 then delta_k <= (2/3)delta_{k+1} + C(kappa_k + tau_k).
Proof. At time 2: sum_{i<=q}(1 - x^_i^2) >= (2-delta_k)delta_k >= (3/2)delta_k. And sum_{i<=q}(1-x^_i^2) <= q - s_2(1,1,1) + tau_k <= q - S_{k+1} + C(kappa_k+tau_k) <= delta_{k+1} + C(kappa_k+tau_k), by monotonicity of Z^_k. QED
So splittings of the q levels grow at least by 3/2 per doubling: near-degeneracy at the scale of a big box forces much better degeneracy below it, with a summable total.

**Theorem 4 (one bare coupling).** If (T_q) holds at one L, there is an integer 1 <= m <= q with S_k -> m, and for every bounded gauge-invariant local F the expectations omega_n(F) converge as all sides of the box n tend to infinity with
bounded ratios. No subsequence. The limit is lim (1/m) sum_{i<=m} <i|F|i>, the average over the m surviving levels.
Proof. sum kappa_k < infinity, so S_k converges; by monotonicity Z^_k(n) has the same limit on every fixed range of shapes. Then s_1 - s_2 -> 0, so sum x^_i(1-x^_i) -> 0 and the limit is an integer m. By 7.3 (range enlarged to B(m)) the levels i > m die on all shapes
{1..B(m)}^3, so (T_m) holds at some l_{k_1}. Replace q by m and L by l_{k_1}: tails are doubly exponentially small, delta_k -> 0, and 7.4 gives delta_k <= C sum_{i>=k}(kappa_i + tau_i). So r_k = sup |Z^_k(n) - m| over sides in [l_k,8l_k] is summable.
Change one side at a time inside [2l_k,8l_k], as time: by 7.3 omega_n(F) = (1/m) sum_{i<=m} <i|F|i> + O(r_k + kappa_k)||F||, the same operator F and levels i before and after. Sum over the moves.
(For side ratios up to rho replace the range [1,8] of 7.2 by [1,4 rho]; only constants change.) QED

### 7.4 Theorem 5 (continuum). Suppose
 (F1) (T_q) holds at L = R_0/a_N and coupling beta_N(R;beta-bar), one eta < A^{-6}, for all large admitted R and N >= N(R);
 (F2) delta(R) := limsup_N sum_{i<=q} ( 1 - (lambda_i/lambda_1)^{R/a_N} ) -> 0 as R -> infinity through admitted periods (levels of the cubic 3-torus of side R at the same coupling).
Then S_R(X) converges as in Theorem 3, through all admitted periods. For q = 1 (F2) is empty. The limit is a mixture of at most q^2 gapped phases (COVER Theorem 4).
Proof. As Theorem 3, with (6.2) replaced. Coupling beta_N(R;beta-bar), R_1 = 2^k R_0, l_K in (R/8, R/4]. Monotonicity: every box with sides in [l_K,R] has q - delta(R) - C(kappa_K+tau_K) - o(1) <= Z^_K <= q + C(kappa_K+tau_K). By 7.4 the defects at the scales l_i below
sum up to <= C( delta(R) + sum_{i >= k-2}(kappa_i+tau_i) ), uniformly in N >= N(R,R_1). Each move of a side then costs C_X times the defect of its scale, as in Theorem 4; slab norms as in step 1 of Theorem 3, with 1+S replaced by q+2. Steps 2-5 are unchanged and the
oscillation of S_R(X) is <= C_X( limsup_R delta(R) + sum_{i>=k-2}(kappa_i+tau_i) + theta^src(R_1) ) -> 0. QED

### 7.5 What is lost, and the exact gap
(T_q) allows a level with (E_i - E_1)R of order one at the scale of the box: the weights of the phases then move with R. *Abstract example (not Yang-Mills):* two gapped systems with energy densities f_1 = 0, f_2 = c(R)/R^4 and c(R) alternating between 0 and 1. (T_2) holds at every
large size, S_R = (S_1 + e^{-c(R)}S_2)/(1+e^{-c(R)}) has no limit. At ONE coupling this is impossible (Theorem 4); it needs a coupling that moves with R. Along our trajectory the move is only eps(R), exponentially small, so the missing statement is a stability bound:

**Missing Lemma 3 (q >= 2 only).** With s^N_R[b] = Z/lambda_1^{R/a_N} on the cube R at coupling beta_N(R;b):  limsup_N sup_{|b-beta-bar| <= eps(R)} | log s^N_R[b] - log s^N_R[beta-bar] | -> 0 as R -> infinity.
(The sup stands inside the limit because the target reached at period R from the bare coupling of a larger period moves with N.)
(Expected derivative in b: of order R^4, against eps(R) ~ e^{-cR}. The bounds at a fixed level [p.197, 254] only give e^{C R^4}, which is not enough.)

**Proposition 7.5.** (F1), ML3, and convergence as N -> infinity of the box ratios at fixed R (Theorem V of ../two-periods/unequal/UNEQUAL.md, unrefereed) imply (F1), (F2) for some m <= q at a larger box, hence the conclusion of Theorem 5.
Proof. s(R) := lim_N s^N_R[beta-bar] exists (lambda_1 is recovered from time-elongated boxes by 7.1-7.2, uniformly). For R <= R' the coupling of R' has target within eps(R) at period R, so by 7.2 and ML3 s(R') <= s(R)e^{o(1)}, o(1) as R -> infinity uniformly in R' >= R.
A bounded almost non-increasing function converges: s(R) -> m. The same comparison squeezes Z^ on all shapes with sides in [R, B(m)R] at every coupling of a period R' >= B(m)R; as in Theorem 4, m is an integer, the levels i > m die there, (T_m) holds at box R for all those couplings,
and sum_{i<=m}(1-x^_i) = m - s + (dead part) -> 0 at R' itself. QED

**Without ML3, under (F1):** every limit hierarchy is a mixture of at most q^2 phases, each with one vacuum and the same gap bound (COVER Theorem 4); Theorems 1, 2, 4 hold; the set of phases and their weights may depend on the sequence of periods.

## 8. What is not closed, stated exactly

1. **The text itself.** Theorems 7.1, 19.1, 21.2, 22.4, 29.2, Lemmas 21.3, 21.4, 22.2, 23.2, Props 17.7, 17.8, 34.1 are used as given.
2. **ML1, P1, P2, B1, B2** as refereed once, with stipulation S and hypothesis S'. Added to S': p_m <= K bh_m for the source powers; allowed by "one may require all displayed polynomial costs and stage constants to fit" [p.215], not asserted for this list.
3. **Read-off 1 (Lemma 3.2).** The one-source bounds (21.10), (21.13) hold, holomorphically and uniformly in the period, for |z - B| < r_m, complex ||x|| < 1/2, and eps_kin replaced by a free complex |eps| < 1 in the attachments. For real x, Theorem 21.2 assumes only the vacuum-step
   hypotheses, i.e. ||x|| <= 1 [p.44-45, 229]. The complex version is written for x in the 1/4 ball [p.342-344]; the vacuum version is on ||x|| < 1 [p.212] and p.211 reserves "twice the inherited caps"; the text itself invokes "parameter holomorphy with
   reserves for the dependence on inherited vacuum variables to take Lipschitz estimates here" [p.268]. There is no displayed statement on the larger ball. This is the point a referee should press first.
4. **Read-off 2 (Lemma 3.1, 3.2).** Coordinates and remainders are bounded as absolute sums over output labels at every exponent of the list [p.231, 238, 245], so partial sums obey the same bounds.
5. **Read-off 3 (Prop. 2.1).** Supports of marked labels contain the projected supports of all constituents, vacuum and source [p.229-230, 232-233, 237-238].
6. **Read-off 4 (Theorems 2, 3).** The constants of Lemma 23.2, (22.4), (22.5), Theorem 29.2 are uniform for targets in |b - beta-bar| <= r_b/2 [p.341-342, 345: "the successful trajectories remain in the same bands"].
7. **(6.1), (T_q), (F2)**: hypotheses, OPEN. **ML3**: OPEN, needed only for q >= 2.
8. Not shown: independence of schedule and references; a rate in Theorem 3; box shapes other than cubes in the continuum statement.
No clause of ML2 was found false.

## 9. Checks run

check_ml2.py (one program, floating point, about 1 min; a sanity check, not a proof). A: identity (4.1) and the bounds of 3.3, 4 on 60 random linear recursions with dilations 27, 3, 1 satisfying (1.3): identity to 3e-29, bounds hold. Planted: differences that do not decay
with m give |A_N - 1| up to 1e4 (the expansion is real, decay in m is needed); leaving the condition number out of the bound fails by a factor 4700. B: exact 2D Ising transfer spectra, widths up to 12: the defects of 7.2 and of the symmetry s_1(2) = s_2(1) fall by 0.20 (beta = 0.7),
0.04 (small field), 0.06 (beta = 0.9) from l = 4 to 6; monotonicity and 7.4 hold; at the planted critical point the defects do not decay (0.97). The first version of the program failed (run 1 log kept): double precision was too short for A, its plant was too weak, and B
used a fixed threshold 1e-3 where the lemma claims only decay in l. The tests were changed to what the lemmas state; no statement was changed. Neither part tests the gas estimates, which were checked by reading only.

## 10. Pages read for this file

14-19, 22, 44-48 (part), 195-197, 199-204, 207-217, 218-270, 311-317, 321-322 (part), 326-331 (extract), 340-346. Not read: 23.3 onwards for the weak comparison (271-310), Part III, Part IV.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)
Referee 1: no false step in sections 1-7, relative to the text, ML1, B_PROOF and COVER 5.2-5.4. Repairs with proofs in the report replace the text above where they differ:
1. **Read-off 1.** The ball ||x|| < 1/2 is not in the text and is not needed: after one permitted delay every trajectory lies in the 3/16 ball ((15.6), p.189, p.195). Lemma 3.2: 4 becomes 16; g_m: 8 becomes 32.
   REMAINING DEPENDENCE: the z-derivative of the source step rests on prose in the text (pp. 213-215, 342-344), with no displayed statement. Without it Theorems 1, 3 and 5 are unproved; Theorems 2 and 4 stand.
2. 7.5 "Without ML3": COVER 4(b) covers only 2^k R_0; repaired by (L4) for real exponents. 3. Theorem 2 needs a period minimum (removable by Cor. 29.4); S' includes the delays and larger beta-bar of Prop. 34.1.
4. q >= 2: ML3 is open. One uniform one-cell bound on the unit-cell action insertion would imply it (proved in the report); that bound is open too.
