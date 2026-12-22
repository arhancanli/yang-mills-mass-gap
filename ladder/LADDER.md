# LADDER: which rungs of the chain with slack are proved, and what is left

Lane ladder, 22 Dec 2026, 19:1x (+04). PROVED = full argument here, NOT REFEREED. QUOTED = theorem of others or of another file. CHECKED = floating point or Monte Carlo (check_ladder.log, check_o4.log). MODEL = not proved. OPEN.
"Relative to the construction" = uses OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026 [p.N], and our TWO_CUTOFFS (Theorem A), ML1, UNEQUAL, PAPER (one internal referee each, or as stated there). [BH] = preprints.org 202611.1282 v4, not peer reviewed. [REF] = ../prior-art/referee1/REPORT.md. [BOX] = ../box-number/BOXNUMBER.md (unrefereed). No novelty claimed.
**The mass gap is not proved here. The remaining rungs are the whole difficulty.**
Notation: SU(2), b = 4/g^2, c1 = 11/(3 pi^2) = 0.3715, C_0 = 1/c1 = 2.692. t, X = log(1+t), P on (2T)^3 x T; D(T) = 16 log Z(T^4) - log Z((2T)^4); X <= P <= 2X, P <= D. l(b) = least T with t(T;b) <= 1/180.
beta_N(M;h): bare coupling at spacing a_N whose period-M trajectory ends at h at unit scale. D_N(M;h) = D(T;b) at T = M/a_N, b = beta_N(M;h). bbar = reference value of h. J_m, L_m: smoothing index and block ratio at level m.
**Rung**: P(LT;b) <= P(T; b - kappa log L) + eps (same with X or D), 1/4.03 = kappa, drop 0.172 for L = 2 (one loop: 0.2575). The construction has odd L only, so rungs with L = L_m are used below; the ladder does not care.

## 0. Answers

1. **Weak-coupling rungs. PROVED relative to the construction (Theorem 1), uniformly in the cutoff**, for boxes whose coupling at the scale of the box is above a fixed H_1 and whose lattice size is at least a fixed power of H_1 times the box. They hold with eps = 0 and gain 22.5 u/h (D), u = (c1 - kappa) log L.
   The flat directions only add a term of the good sign. Missing: the same on very coarse lattices (section 2.5). False for P from T = 1 to T = 2.
2. **But no chain that ends at b = 1/3 contains such a rung.** All its boxes are physically large, and the size grows by 2^(1/3) per rung. [BH] p. 249 and [REF] 2.6 say the same. Theorem 1 helps in another way: **a passing box must have log l(b) >= (C_0 - o(1)) b (Corollary 2).** So the slope lies in [2.692, 4.038), and no chain has mean drop above c1 log 2.
3. **Scaling rungs** follow from one continuum statement (M): the box number does not increase when the box grows by the factor lambda (1.26 for doubling). (M) is neither the gap nor strong enough to give it. **And it is not needed:** once a chain reaches the region of Theorem A with a passing box, that theorem does the rest.
4. **Lattice rungs** from 0.3626 up to b_K: none is proved. With schedule S* of TWO_CUTOFFS b_K is at least of order 10^(2.5 x 10^9), and so is the number of rungs. A different base coupling or another family of actions changes the start but not the total that must be carried (section 4).
5. **The one statement left** is the transport inequality (Tr) of section 6.

## 1. The chain: what it says, and its tolerance

[REF] gives the definitive form (chains with free doublings t(2T) <= 90 t(T)^2; end-point form equal to the length bound limsup log l(b)/b < 4.0376). Two additions.

**Lemma 1 (tolerance). PROVED from ../weak-target Theorem 2 and [BH] Theorem 57.** With P in the rung, P(1012;b) <= 3.4e-5 for b <= 1/3, and the chain delivers P <= 1/46 at its top as soon as sum eps_j <= 0.0217 (COMPARISON allowed 1.6e-4). With X: 0.0110, as in [REF].
A larger threshold hardly shortens the base box: from 1012 to about 921 at b = 1/3, 2631 at 0.35, 40465 at 0.36 (CHECKED, formula of [BH] Theorem 23). The base coupling cannot move above 0.3626 by this.

**Lemma 2 (chain of n rungs = n passing boxes). PROVED.** Let S_j = 2^j S_0, b_j = b_0 + j kappa log 2, 0 <= j <= n. (i) A chain whose errors obey Lemma 1 gives P(S_j;b_j) <= 1/46 for every j. (ii) Conversely, if P(S_j;b_j) <= 1/46 for every j, the rungs hold on the sizes 2^m S_j, 2^m <= 183 log(100 n), with eps_j = P(2^m S_j;b_j) and total error at most 1/2000.
Proof. (i) Add up. (ii) At fixed b_j, P(2^m S) <= e^(-0.01095 * 2^m)/45 (PAPER, Lemma 3.1), which is <= 1/(4500 n) once 2^m >= 91.4 log(100 n). QED
So the ladder does not lower the difficulty. It is a way to organise an induction: smallness at (T,b') has to be carried to (2T,b'+0.172).

**Where the boxes are.** log S_j = log S_0 + j log 2 and b_j grows by kappa log 2, so the formal coupling at the scale of the box, b_j - c1 log S_j, falls by (c1 - kappa) log 2 = 0.0855 per rung. It starts at 1/3 - c1 log 1012 = -2.24. There is no weak-coupling box anywhere on the orbit.

## 2. Boxes that are small in physical units

### 2.1 Intuition
A small box at weak coupling holds three kinds of modes. Oscillating modes: 9V-9 quadratic directions, a power of h that cancels between the boxes. Constant fields: they cost nothing if they commute. Their integral gives h^-3 (a log h + b).
So log Z = const - ((9V-3)/2) log h + log(a log h + b), and in a combination with sum of volumes 0 only the "-3" and the logarithm survive: P = (3/2) log h + log log h + c, D = 15 times that. The box number counts log(coupling); making the box larger at fixed physics lowers h; so it falls. Theory with the opposite answer: U(1), where h does not run.
What does the work: running (sign of c1), and that the unknown part of the effective action is O(h^(-11/10)) per site, just below the 1/h that is needed. Toolbox: Laplace's method, singular values of a 3 x 4 matrix, convexity in h, Theorem A.

### 2.2 Four constant fields
**Lemma 3. PROVED.** x = (x_1..x_4) in su(2)^4 = 3 x 4 matrices, q(x) = sum_{mu<nu} |x_mu x x_nu|^2, Phi smooth and positive near 0. Then int_{|x|<=1} Phi e^(-h q) dx = h^-3 [a log h + b + O(h^(-1/5))], a = const x Phi(0) > 0.
Proof. With singular values s1 >= s2 >= s3: q = s1^2 s2^2 + s1^2 s3^2 + s2^2 s3^2 and dx = const x s1 s2 s3 (s1^2-s2^2)(s1^2-s3^2)(s2^2-s3^2) ds x (rotations). For s1 >= rho = h^(-1/4+e) the integral over s2, s3 is Gaussian up to relative O(1/(h s1^4)) and gives const x h^-3 ds1/s1.
For s1 <= rho put x = h^(-1/4) y: h^-3 times int_{|y| <= h^e} e^(-q) dy = const' + const log h^e + O(h^(-4e)). Both logarithms have the same coefficient, because both come from the same region, so the cut drops out; the errors h^(-4e) and rho balance at e = 1/20. QED
The same holds with q replaced by an analytic q~, c q <= q~ <= C q, equal to q to leading order. CHECKED by quadrature: slope of h^3 J per unit log h settles to 0.3%; mean of h q = 3 - 1/(log h + b/a) to 6e-4 for h >= 10^6.

### 2.3 Unit-scale integral
Fix the blocking rules at bbar [p.340]. Let the box have sides M or 2M, V sites, M a multiple of 4 T_0 between (log bbar)^p and 2 (log bbar)^p, p >= 10 fixed (T_0 is the tile side of Theorem A). Z^_N(box;h) is the unit-scale integral of [p.45, (7.4)] without the scalar.
**Lemma 4. PROVED relative to the construction.** There are alpha > 0 and H_1 such that for bbar >= H_1, |h - bbar| <= bbar/8, 0 <= u <= log bbar, and **all N**:
  log Z^_N(box;h+u) - log Z^_N(box;h) = (u/h) [ -(9V-3)/2 + tau ] + O(u h^(-1-alpha)) + O(V bbar^(-11/10)),  0 <= tau <= 2/log h.
Proof. (1) *No flags.* TWO_CUTOFFS Proposition 8 with the second gas equal to 0: dropping all flagged fields changes Z^ by a relative amount <= 2V exp(-varpi^(1/5)), smaller than any power of bbar.
(2) *Regular rest.* |sum E_i| <= V bbar^(-11/10) [p.44]. What remains is int over unflagged fields of e^(-hB-W): on them all masks equal 1, B = clipped base + C_3 r_3 + C_4 r_4, W = C_2 r_2. Kernels, thresholds and domain do not depend on h.
(3) *Shape of B.* B vanishes on flat fields, is gauge and translation invariant, analytic near flat fields with bounds C_J uniform in N [p.40-42], and B >= (c_d/4) sum r(V_p)^2, since the cubic and quartic terms are smaller by the threshold t = bbar^(-1/2+o(1)).
(4) *Laplace.* M^C and varpi^C are bbar^(o(1)). An unflagged field is, up to gauge, within M^C t of a flat field. Near a central one use constant fields x and mean-zero fields xi in the Coulomb slice (9V-9 variables). The term linear in xi at constant x vanishes by translation invariance. The Hessian in xi is >= M^-C.
So the xi integral is (2 pi/h)^((9V-9)/2) times a smooth positive function of x times 1 + O(h^(-1/2+o(1))), and Lemma 3 applies. Away from the central fields the flat fields form a manifold of codimension 9V-3 modulo gauge, with transverse Hessian >= M^-C: contribution h^(-(9V-3)/2) x positive constant.
Hence log int = -((9V-3)/2) log h + log(a log h + b) + const + O(h^(-alpha_0)). The range |x| <= M^-C alone gives a (log h - C log M), so b/a >= -C log M, and only this side is used: the derivative of log(a log h + b) lies between 0 and 2/(h log h).
(5) *From values to increments.* F(h) = log int e^(-hB-W) is convex in h. If it is within eta = h^(-alpha_0) of a function f_0 with 0 <= f_0'' <= C V/h^2, then its increment over u differs from that of f_0 by at most u (C V s/h^2 + 4 eta/s); take s = h^(1-alpha_0/2). QED

### 2.4 The rung
Call N *interior* if the C log bbar_N levels below the top have the same (J, L).
**Lemma 5 (one step of the bare coupling). PROVED relative to the construction.** For interior N, beta_(N+1)(M;h) - beta_N(M;h) = c1 log L (1 + r) + o(1), |r| <= 1/(c1 J^2) <= 0.17, L = L_(N+1).
Proof. Compare the two chains at equal distance from the unit scale up to level k = N - C log bbar_N: the metrics and arrays differ by a power of a_N/a_k, so couplings differ by o(1) (TWO_CUTOFFS Lemmas 1, 5). Above k compare at equal distance from the top: the unclipped loop shifts of [p.43, (7.2)] depend only on the rules between the level and the top, so they are equal.
The other corrections sum to O(log bbar_N) bbar_N^(-1/10+nu) = o(1). One shift is left over, and it is -c1 log L up to c_beta(J) <= (log L)/J^2 [p.43, 195]. QED
**Theorem 1 (weak-coupling rungs). PROVED relative to the construction, for D.** Let 0 < kappa <= 0.29, bbar >= H_1, M as above, |h - bbar| <= bbar/16, N interior with a_N <= bbar^(-C_1). With T = M/a_N, b = beta_(N+1)(M;h):
   **D(LT;b) <= D(T; b - kappa log L) - (u/h)(45/2 - 3/log h),   u >= (c1 - 1/J^2 - kappa) log L - o(1) > 0.**
Proof. LT = M/a_(N+1), and b - kappa log L = beta_N(M;h+u), because beta_N(M;.) has slope 1 + o(1) uniformly in N (differences of couplings and data in the proof of Prop. 34.1 [p.341-342], errors sum d_i/r_i = o(1)); u is bounded below by Lemma 5. So the difference is [D_(N+1) - D_N](M;h) - [D_N(M;h+u) - D_N(M;h)].
*Second bracket.* Scalars and the change of period cost bbar^C exp(-cM/(log bbar)^2) = o(bbar^-2) (TWO_CUTOFFS (5.1), ML1 with its displayed rate c/r_m, r_m = (log bbar_m)^2; the first plateau is taken long enough that a_m^-1 >= bbar_m^2 after it). Lemma 4 with weights 16, -1 (volumes cancel): (u/h)(45/2 + 16 tau_1 - tau_2) + o(1/h).
*First bracket.* Theorem A: <= bbar^C (a_N^D + e^(-cM/(log bbar)^2)) = o(1/h) for C_1 large. QED
For P: the same with 3/2 in place of 45/2, if Theorem A and Lemma 4 are used on (M;2M,2M,2M) (UNEQUAL gives the scalars and couplings; Theorem A is printed for cubes only: **not written out**).
**Remarks.** (a) N -> infinity: D_oo(M;h+u) - D_oo(M;h) >= (45/2 - o(1)) u/h: the continuum box number falls strictly with the size while the box is small. This was MODEL in TARGET 3.1 and [BOX] section 0, item 5. In the terms of [BOX] section 5: E(M) > 0 on such boxes.
(b) kappa > c1 (1 + 1/(c1 J^2)): the same formula with u < 0 shows that the rung is **false** there. (c) 4D U(1): h does not run, u = -kappa log L, the rung fails by (3/2) kappa log L/b. (d) theta = pi: nothing in the argument sees theta (MODEL). So these rungs cannot contain the mechanism of the gap.

**Corollary 2 (the length is at least the asymptotic-freedom length). PROVED relative to the construction.** Along the couplings b = beta_N(M;h), N -> infinity:  liminf log l(b)/b >= C_0 = 2.692.
Proof. Take bbar = H_1 (larger if needed), M, h fixed. By Lemma 4's expansion D_N(M;h) = (45/2) log h + 15 log(log h + b/a) + c_N(M) + o(1). The constant c_N(M) is, up to O(1), the Gaussian finite-size term of the form K = d*Hd, which is |p|^2 (1 + O(|p|^2)) near 0 and analytic in a strip, uniformly in N [p.40]; so it is three times the lattice photon value (positive, CHECKED: 25.7 per colour) plus O(1).
So D_N(M;h) >= 1 for all N if H_1 is large. If t(S;b) <= 1/180 with 32 S <= M/a_N, then D(M/a_N;b) < 3e-7 ([REF] Lemma S (ii)): contradiction. So l(b) > M/(32 a_N), and b = c1 log(1/a_N)(1 + o(1)) [p.197]. QED
Consequence: the exponent allowed in form (c), below (3/2) C_0, is at most a factor 3/2 above a proved lower bound. Any chain with mean drop above c1 log 2 contains a false rung.

### 2.5 What is missing at weak coupling
Coarse lattices, a_N > bbar^(-C_1), that is T below a power of b. There the lattice error of the free part, order 1/T^2, is larger than 1/h and decides the sign. Free value per colour (CHECKED): P = 5.663, 7.665, 5.345, 4.254, 4.075, 4.036, 4.026 at T = 1, 2, 4, ..., 64; it approaches its limit from above, T^2 (P - limit) -> about 13.3.
So for b -> infinity at fixed T the rung holds for T = 2..32 and **fails for T = 1 -> 2** (+2.0 per colour). Exact missing estimate, one-sided: [D_(N+1) - D_N](M;h) <= (free part) + bbar^(-1-alpha), i.e. Theorem A with an extra small power of the coupling on the interacting part. Not needed anywhere below.

### 2.6 Check of the two results of [BOX]
Result 2 (P = (3/2) log b + log log b + O(1) at a fixed box): **confirmed**, same count 9V-3, by a separate derivation; one-site slope 0.012652 from the singular-value integral against 1/(8 pi^2) = 0.012665. It is at fixed lattice size; Theorem 1 is the version uniform in the cutoff.
Result 1 (step formula): the integral form is right and is used in section 3. One repair: its proof says b+ - b = c1 log L + o(1) by taking each step equal to c1 log L_m up to small terms; the text displays only |alpha + c1 log L| <= c_beta(J) [p.43]. Lemma 5 gives c1 log L (1 + r) + o(1), which is enough for its use.

## 3. Scaling rungs

**(M)** (continuum; depends on kappa through u, Lemma 5). For all admitted M >= M_0 and h in the window: **D_oo(M;h+u) >= D_oo(M;h) - eps(M).** In words: weakening the unit-scale coupling by u, i.e. *shrinking* the box by lambda = e^(u/c1), does not lower the box number. With exact one-loop running lambda = L^(1-kappa/c1), 1.26 for L = 2 (MODEL reading).
**Theorem 3. PROVED relative to the construction.** Let M >= C s_N, C M^4 a_N^D <= 1 (D < 2).
(i) The rung at T = M/a_N, b = beta_(N+1)(M;h) holds with error eps(M) + 2 C M^4 a_N^D if (M) does, and conversely. Along an orbit M grows like 2^(j(1-kappa/c1)), and these errors are summable exactly when kappa > (2/3) c1.
(ii) Exact form: rung difference = [D_(N+1) - D_N](M;h) - 96 T^4 int [u_b'(T) - u_b'(2T)] db' over beta_N(M;h) <= b' <= beta_N(M;h+u). So (M) follows if the smaller torus never has the smaller mean plaquette there: the sign in estimate (E) of [BOX].
(iii) *Dichotomy.* Either D_oo(M;.) < 1/46 on the window at one M; then D_oo decays exponentially and (M) holds with eps(M) = sup D_oo(M;.). Or D_oo >= 1/46 somewhere on the window at every M; then (M) may be true or false and decides nothing (free photons: D constant, (M) holds with eps = 0 when stated for the size).
(iv) *Not needed.* If for one K >= K_1 and one M with C M^4 a_K^D <= 1/100 D_K(M;h) <= 1/100 at every h of the window, the continuum gap follows. (P <= 1/46 at a size S gives this at sizes M/a_K >= 2^10 S up to a fixed factor: PAPER Lemma 3.1.)
Proof. (i) Theorem A at depths N, N+1 against infinity, at h and at h+u. (ii) D' = 96 T^4 [u(T) - u(2T)]. (iii) PAPER Lemma 3.1 and the two-valued limit in REDUCTION. (iv) TWO_CUTOFFS Corollary B; [REF] 2.2. QED
**Relation to the gap.** (M) allows a positive limit. What would give the gap without any lattice chain is the strict form: D_oo(M;h+u) >= D_oo(M;h) + phi(D_oo(M;h)), phi > 0 continuous (TARGET Theorem 4: equivalent to the test passing at some size). By Theorem 1 it holds for h >= H_1. So only boxes with coupling between O(1) and H_1 at their own scale are left: a compact range, and OPEN.
**Where a chain breaks if there is no gap.** Then all pairs with b >= b_K and M^4 a^D small have D >= 1/46 - 1/100, while a chain keeps P below its budget. So the break is always at a bare coupling below b_K, never at a scaling rung.

## 4. Lattice rungs, 1/3 < b < b_K

*Proved:* rungs whose upper coupling is at most 0.3626 ([BH] Prop. 41 and Corollary 34, QUOTED; both sides are small once the base box is large enough). That is at most the first rung.
*Length of the rest.* K_1 is not explicit; no upper bound for b_K is available. Lower bound from schedule S* of TWO_CUTOFFS: b_K >= about bbar, and
| Condition | Forces |
|---|---|
| varpi_0^2 >= (log bbar)^45 with varpi_0 = exp((log log bbar)^2) (large fields, (s5)), constant put to 1 | log log bbar >= 22.5, bbar >= 10^(2.57 x 10^9) |
| L^4 <= bbar^(1/8), L >= 3 | bbar >= 1.9 x 10^15 |
| bbar^(-1/10+1/100) <= 1/20 | bbar >= 2.9 x 10^14 |
So the number of rungs is at least 10^(2.5 x 10^9), and at least 10^16 even if only the last two conditions are kept. Physics expects scaling from b of about 2.5, 13 rungs from 1/3 (MODEL). The gap between 13 and these numbers is a defect of the constants, not of the statement; but a proof has to cross it, by an argument uniform in b.
*It is a finite list.* For one K the window is one short interval of b, and every condition is a strict inequality on a finite-dimensional integral. So if the test holds, finitely many finite computations would confirm it. This is a remark on logic, not a plan.

**Can the range be avoided?**
| Other start | Outcome |
|---|---|
| Another coupling b_1 where a box is known to pass | Any size S will do (it enters only the prefactor), so only b_1 counts. No b_1 > 0.3626 is known. Each new b_1 saves (b_1 - 1/3)/0.172 rungs |
| Start at b_K | That is the statement itself |
| Another one-parameter family of actions (mixed, heat-kernel, anisotropic, or the exact blocking flow) | Only the ends count: log l must rise from its base value to less than (3/2) C_0 b_K, and by Corollary 2 it rises by at least (1-o(1)) C_0 b_K. No path shortens this. Along the blocking flow the rungs are identities, but the action is under control only down to coupling bbar; the range from bbar to O(1) is the same open range |
| Weak-coupling end, small box (Theorem 1) | The first rungs are proved, but the box number there is large, at least 22 log h (D). The chain has to go down to 1/46 through couplings O(1); needs the strict form of (M) |
| Twisted corridor (../corridor), where a gap is known at weak coupling without strong coupling | Starts from a passing test and needs no lattice range below b_K. But the first correction has the wrong sign (../one-loop: the test number rises by 2.1e-6 g^4 per doubling), so the rungs need slack there; and its end point is the test in each flux sector, not the box test. Not excluded, not advanced here |

## 5. Tests (all CHECKED, none is evidence of proof)

| Case | Result |
|---|---|
| 2D SU(2), exact; T = 1..16, b = 0.4..40, drop 0.172 | rung holds everywhere. There b falls to b/4 per doubling, so the slack is huge. b = 200, T = 4: P(2T;b) = 0.6256, P(T;b/4) = 0.6215. PLANTED map b/8: fails by +0.372, caught |
| 2D O(4), Monte Carlo, T = 1 -> 2 -> 4, b <= 3 | rung holds with drop 0.668 c1 log 2 (c1 = 1/pi) and with the full one-loop drop. PLANTED drop 4 c1 log 2: fails (+0.2 to +1.2), caught. A drop of 1.6 c1 log 2, false for large T, is **not** seen as false on these boxes: small boxes do not test the rate |
| 2D O(N), N = infinity, exact; T = 2..128, b = 0.2..2 | asymptotically free with a gap. Rung holds (largest value 7e-12, rounding) for both drops. PLANTED 1.3 c1 log 2 at b = 2: fails for T = 8, 32, 64, caught. b dP/db -> 1/2 per component. Slope of log length for b >= 0.1 at most 7.53, one-loop 6.28, allowed 9.42 |
| Free photons (no running) | T = 32 -> 64, b = 20: rung **fails** by +0.0032; at T = 8 -> 16 lattice errors hide this |
| 2D Ising, drop 0.02 in K | K = 0.9 K_c: holds. K_c: fails from T = 8 on (+0.07 to +0.76). 1.03 K_c: fails from T = 32 on. Far above K_c both sides tend to log 2 and the rung holds trivially |
| Ising chain from (4, 0.82 K_c) | P = 0.54, 0.33, 0.20, 0.19, **0.78**, 0.69, 0.69: it breaks at the one rung that crosses K_c and nowhere after it, as section 3 says |
| 4D SU(2), Monte Carlo table of [BOX], T = 2 -> 4, b = 2.6 | P(4;2.6) = 11.9(1.2) against P(2;2.428) = 16.3(0.2): holds; also with the full drop. PLANTED drop 0.6: fails, caught |
Remark (QUOTED from memory): the deconfinement couplings for 4, 8, 16 time slices are about 2.299, 2.512, 2.74. They mark where P(T;b) leaves small values. Steps 0.21 and 0.23 per doubling: above 0.172, below 0.2575.

## 6. Summary

**Proved rungs** (relative to the construction where stated): weak coupling, small boxes, lattice at least a power of H_1 fine (Theorem 1; not on any chain to strong coupling); strong coupling up to 0.3626 (QUOTED). **Replaced by a theorem:** all rungs above b_K (Theorem A).
**Not proved:** (1) lattice rungs from 0.3626 to b_K; (2) (M) for boxes with coupling O(1) at their own scale, needed only for a chain that starts at the weak end; (3) coarse lattices at weak coupling (2.5), needed by nobody.
**The single statement.** Fix one K >= K_1 and one M as in Theorem 3 (iv).
   **(Tr) For every b' between 1/3 and b_K and every size T on the orbit: if P(T;b') <= 1/46, then P(2T; b'+0.172) <= 1/46** (start: 2^m x 1012, Lemma 2).
(Tr) implies the gap: for each b in the window induct from a coupling at most 1/3, then double ten times and more at fixed b, then Theorem 3 (iv). It is weaker than the chain, since nothing is asked where the coarse box does not pass, and only the mean drop matters ([REF] S1). Equivalent content: log l(b) rises between 1/3 and b_K by less than 4.0376 b_K.
Local form (FLOW Theorem 2 and 3(iii)): where D is small, 96 n^4 [u_b(n) - u_b(2n)] <= C(b) D_b(n) log(1/D_b(n)) (1 + integrable), with int C <= (3/2 - e) C_0 b_K over that range. The true C is about 2.69 at weak coupling: **the lowest excited state may lower the action by at most 4.03 times its mass, on average; asymptotic freedom predicts 2.69 times.**
What a proof must use: Wilson action (patterned couplings and bulk transitions break it), non-abelian group (U(1), Z_2 break it), and at theta = pi the base already fails.

## 7. Self-review
- Weakest points: Lemma 4 step (4), uniformity in N of the Laplace expansion for V of size a power of log bbar (constants M^C, not computed); use of TWO_CUTOFFS Proposition 8 with one gas zero; Theorem A for M of size (log bbar)^p, where its extra error e^(-cM/(log bbar)^2) is taken with the displayed rate of ML1, not the majorant K bbar_m; Corollary 2, bounded Gaussian constant uniformly in N.
- Lemma 5 assumes interior N. Near a change of plateau take several levels as one rung.
- Theorem 1 inherits the read-offs of TWO_CUTOFFS (Revision 1, item 6).
- Tests: one program per case; O(4) and 4D numbers are on tiny boxes.
**Next, in order:** (1) referee for Lemma 4, Lemma 5, Corollary 2. (2) (Tr) in a model that is asymptotically free with known gap and finite N: 2D O(4) from the exact S-matrix, at T of order the correlation length, to see how much slack the crossover leaves. (3) (Tr) through the single-state form: an upper bound on the action deficit of the lightest state in terms of its mass.

## 8. Files
check_ladder.py/.log (20 s; sections S, B, Z, G, T, I, N, M), check_o4.c/.log (cc -O3 check_o4.c -lm; about 1 minute). Nothing running, nothing committed.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md). This replaces the earlier text where they differ.
Certified: Lemmas 1, 2, 3, 5; Corollary 2 along the couplings beta_N(M;h); Theorem 3 (i)-(iv) in the range of item 2; the lower bounds on the number of rungs; the error budget 0.0217. Corrections:
1. **Lemma 4, step (4) contains a false sentence** (near the central flat fields the distance to a flat field is of order t^(1/2), not M^C t). The lemma is true; the report gives the repair. H_1 is larger than the threshold of (s5), and h itself should be taken as the reference value.
2. **Theorem 1 claimed too much.** It holds for interior N with (c1(1+r) - kappa) log L_(N+1) <= log bbar, so at a fixed reference coupling only for finitely many N: NOT uniformly in the cutoff. It needs a power of bbar, not of H_1, and it is proved for D only, not for P.
3. **(Tr) was not sufficient as printed.** Corrected form: fix K with M/a_K >= 2^11 S_n (S_n = top of the orbit). For **every b' in (1/3 - 0.172, b_K - 0.172]** and T on the dyadic orbits, P(T;b') <= 1/46 implies P(2T; b' + 0.172) <= 1/46. With both conditions it implies the gap, relative to the construction. The condition on K leaves a margin of only 0.19% with the drop 0.172 and asks b_K >= about 528 bbar; a drop of 0.18 leaves 4.9%.
4. **"Equivalent content" was false.** (Tr) on all orbits holds if and only if sup{b : the test passes at size S_j on [0,b]} >= min(1/3 + 0.172 j, b_K) for every j. This is stronger than the end-point form (c) of the paper. (Tr) and OBSERVABLE Theorem 5 are independent of each other.
5. **"No path shortens this" (section 4) was false.** Decoupled layers of 2D SU(2) (coupling b' on one plane, zero on the others) pass the test at size about 2 to 2.7 sqrt(b') for every b', so there are proved base points of any length. The sentence holds only for bases with log l = O(1). Whether a path from such a base stays in the passing region is open.
6. Corollary 2 gives limsup log l(b)/b >= 2.692, not a statement at every b. In (M): "for each M some h in the window", not "all pairs".
7. (22 Dec, later) The proved strong-coupling range for SU(2) is now b <= 0.515 (../certificate/, refereed), in place of 0.3626 in the text above. In the finite form (Tr) stops at b_K: with the condition on K it gives a passing box at one physical size directly; it does not give the length bound (c) of the paper at every large b.
8. (22 Dec, later still) Unrefereed preprints claim more than 0.515: the box test for b <= 0.6246, a gap in infinite volume for b <= 0.672487 and, with free boundaries, for b <= 0.81379. See ../sources/watch/WATCH_20261222.md.
