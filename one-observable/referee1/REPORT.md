# Referee 1 on OBSERVABLE.md (22 Dec 2026, 14:10 +0400)

Read: OBSERVABLE.md, REDUCTION.md, B_PROOF.md, COVER.md, TOOLS.md, the lane's three logs, cym.txt pages 14, 19, 22, 196-197, 270, 331-333, 340-341, 665-666.
Own programs: ref_test.py (one process, 8 s, 85 MB, floating point and 60 digits), ref_zeros_mp.py (40 digits). Logs next to them. Nothing in the document was edited.

## 0. Verdict

**Theorems 2, 3, 4, 5, 5' and 6(i), 6(ii) for R > R_1, the strip corollary, and "C1 and C2 give (*)" are correct**, given B_PROOF (P1)-(P3), Theorem B2 and COVER 5.1-5.5. No repair changes a constant that is used.
What is wrong, in order of weight:

| # | Place | Problem | Repair |
|---|---|---|---|
| 1 | Verdict item 3 | FALSE as written: "the energy density of one direction does decide it". c alone does not. | add the hypothesis S <= Q (section 3) |
| 2 | 4.2 "Exact example" and check_region.log | The example is the one-variable limit function, not a lattice theory. For the 2D SU(2) WILSON action the zero-free hypothesis with the natural a(b) = 1/b is FALSE, and the lane's zero search missed it | section 1.2: another map a(b); C1 must be worded accordingly |
| 3 | Theorem 6(ii) | FALSE for R < R_1 as written ("for these b") | write "for these b with n a(b) > R_1"; nothing downstream uses more |
| 4 | Section 5, C2 | Not a standalone input: a(b) must be the SAME function as in C1. With the pure exponential of the strip corollary at the "critical half-width", C2 fails under two-loop scaling | section 5 |
| 5 | 4.1, "if and only if" | The direction "gap at every b implies b*(n) -> infinity" is not proved | section 2 |
| 6 | Verdict item 5 | Leaves out two hypotheses that the theorem has: the test passes at one size on an interval J, and b lies beyond J | add them |

## 1. Theorem 6

### 1.1 Step by step: certified
- *Domain and map.* G n R = (b_0, inf) and a onto the half-disc force a(b) -> 2r at b_0 and a(b) -> 0 at infinity, so a is a decreasing bijection onto (0,2r). W = {Re w > R_1/n, |w| < 2r} is convex. J must have positive length
  (a point is enough after one doubling, by continuity) and lie in b >= 0, where (P1) holds.
- *Logarithm.* W is simply connected and Z is zero-free there, so the branch that is real on the real axis exists, for n and 2n. D is holomorphic on W and equals the true D on the real axis.
- *Upper bound.* |Z_b| <= Z_{Re b} <= exp(6 n^4 |Re b|), and |Re b| <= C(1 + (n/R_1)^C) on W. At w = r use -6 n^4 |b| (the text has b).
- *Harnack.* The distance d to the boundary is concave on a convex set, so along the segment d(t) >= (1-t) d_0 + t d_1, and |grad log u| <= 2/d gives the factor (d_0/d_1)^(2|w-r|/(d_0-d_1)). With |w-r| <= sqrt5 r, d_0 = r - R_1/n, d_1 >= 1/n
  the exponent tends to 2 sqrt5. So s = 4 + C + 2 sqrt5 + o(1) works. The imaginary part needs a word: |grad v| = |grad u| <= 2u/d, and the same integral bounds |v| by the same power.
- *Zeros of D.* log|D| is subharmonic with value -infinity there; the two-constants bound needs only an upper bound. Correct. Use log+(C n^s) on the outer boundary.
- *Hopf constant, uniform in n.* Let t = (R_1+1)/n, a(J) = [p,q], t <= min(r/4, (q-p)/2). The set H = t + {Re z > 0, |z| < 1.5 r} lies in {dist to the boundary of W >= 1/n}, and a(J) - t contains the fixed slit [p, (p+q)/2]. By monotonicity
  omega(w) >= omega_0(w-t), omega_0 the harmonic measure of a fixed slit in a fixed half-disc, and omega_0(x) >= c_1 x on (0,p). No n is left.
- *n to infinity at fixed b.* (lambda_2/lambda_1)^n <= S(n;n,n,n) <= e^{D/8} - 1 <= 2D; the n-th root removes n^s and R_1. The result is c = c_0 c_1, c_0 = log(1/(C_0 eta))/n_0, independent of b.
- *(ii).* |1+z| >= (1+|z|)/sqrt2 for Re z > 0 is right, 1+nw has no zero on W, and the bound holds on all of W, so no layer 1/n is lost. R_0 large forces n large, because a(b) < min a(J).
- *Strip corollary.* Map, factor 2 (b > b_0 + (2h/pi) log 2) and exponent are right. In 1D Ising (zeros exactly at |Im b| = pi/4) the exponent is attained.

**Restriction needed in (ii).** For n a(b) < R_1 nothing is assumed, and the claim is false: 2D SU(2) heat kernel has D(R) ~ 1.5 log(1/R) as R -> 0 (8.2, 11.7, 18.6 at R = 1e-2, 1e-3, 1e-5). The same growth is expected in 4D (flat directions, b -> infinity at fixed n; not proved here).

### 1.2 The hypothesis on a real lattice example
check_region.py asks whether the zeros of Z_b(N), 2D SU(2) Wilson action, satisfy Re(N^2/b) <= const uniformly in N. Its log reports maxima 2.03, 0.46, 0.28 for N = 8, 16, 32. These are not maxima: Newton was started only near the heat-kernel zeros. True zeros
(40 digits, winding number 1): b = 1.20742+3.07884i, 1.26290+3.13505i, 1.26751+3.14004i with **Re(N^2/b) = 7.07, 28.3, 113.2**. They converge to a FIXED b.
Reason (exact): Z = sum_d (2 I_d(b)/b)^(N^2). Zeros accumulate on the curve |I_1(b)| = |I_2(b)|, which enters Re b > 0 (Re b = 1.54 at Im b = 3.7, 2.2 at 10.2, growing like log |Im b|). There N^2 Re(1/b) -> infinity, so with a(b) = 1/b no R_1 works.
The theorem is not damaged. With b = 1 + 1/a + 2 log(1 + 1/a), still a ~ 1/b on the real axis, winding numbers give no zeros for N = 4..64 (and 2N), R_1 = 3, |a| < 1.4; sup|D| <= 0.32, and the inequality of (ii) holds.
**Lesson for C1.** At a fixed non-real b_0 in G, Re(n a(b_0)) -> infinity. So the hypothesis contains: no zeros accumulate at any fixed point of G. It is not only a statement about scaling sizes. In 4D it asks that the free energy per site is analytic in all of G, whose half-width tends to
pi b_1/2 = 0.584. G may be taken narrower at moderate Re b, at the cost of the constant c only; C1 should say so.
Also: the document says "2D Ising: Im = 0.42/n" for Z_b(n). That is the zero of the product Z(n)Z(2n); the lowest zero of Z(n) itself is at 0.84/n (0.817, 0.829, 0.836, 0.839 for n = 8..64). Harmless.

### 1.3 "Critical half-width"
pi b_1/2 = 0.5836 is right as the width where the EXPONENT is right. It does not give the scaling law: asymptotic freedom gives a_N ~ (b/b_1)^(51/121) exp(-b/b_1), so the bound exp(-b/b_1) is too small by a power of b. See section 5.

## 2. Theorems 5 and 5': certified, with constants
- 4.1: D(n') <= 60000 C_0^-1 (C_0 eta)^16 = 8.9e-8 for even n' >= 16n: correct, and eta < 1/6912 as (P2) needs. "b* -> infinity implies a gap at every b": correct.
- The converse is not proved. From (lambda_2/lambda_1) <= e^{-mu} on all tori one gets only S(n) <= e^{-mu(n-m)} e^{C m n^3}; the number of levels is not controlled. It is true by definition if "gap" means D_b(n) -> 0. It is not used later.
- Theorem 5: 1 - C_0 eta = 0.7032; correct. Theorem 5': Borel-Caratheodory (2r/(R-r) = 2) gives 384 n^4 rho_k, so M = 385 n^4 is right; point x_k + rho_k/64 is at 9/8 in the normalised interval; T_m(9/8) <= 1.6404^m; 1/log(2/1.6404) = 5.045.
  Sum < eta for 7 <= k < 4000 (smallest margin 1.417 in the log), and in general because the exponent -7.045k beats +6.925k. k - j_k >= 0 from k = 7.
- "Radius const/k is enough": the chain k -> k - j_k has steps of length ~ log2 k, and sum 1/(k log k) diverges. Correct (like log log log n).

## 3. Theorem 4: certified. The verdict line about it is not
Key inequality, split at 1/3, count (< Q+1 levels besides the ground level, so at most q = Q+1 in all), tail (9/4) kappa, converse of (L2), and the use of COVER 5.1 are correct; 20000 random spectra, no violation. log10 eps(1) = -115.5. Part (b) is correct but is not the converse of (a)
(range [1,4] instead of {1..B(q)}).
**Counterexample to verdict item 3.** n decoupled 2D Ising layers at K = 0.48 (exact): c = 0.065, 0.0018, 4.1e-7 at n = 16, 32, 64, while S -> 2^n - 1, so no (T_q) ever passes. The document says this itself in the last line of section 2. So c decides the test only together with S <= Q, and the "proved separation" is for
the pair (S, c). Also S contains lambda_1, an infinite box; to have a finite-shape test use p(L;Lw) <= log(1+Q), which implies S <= Q, and S <= Q implies p <= 2 log(1+Q). That hypothesis is bulk-free, but it is an absolute bound: the "missing constant" returns as a boundedness condition.

## 4. Theorem 3, section 1, section 3
- Theorem 3: correct (1/2431 < 1/108).
- (1.1), (1.2), (1.3): correct; 96 n^4 checked in both terms; r_q(b=0) = 0 for q >= 1.
- Theorem 2: correct relative to B2, for real b, admitted R with eps(R) as in B2. It is (1.1) plus the limit, nothing more, as the document says.
- "u(n) >= u(2n) is false": CONFIRMED twice. (a) Enumeration only (2x2 and 4x4): D(2) - 3 log 2 = 2.5e-3 at K = 1 and tends to 0+, dD/dK = -0.019. (b) Kaufman, 60 digits, K = 0.48: u(16)-u(32) = -4.003e-5, u(32)-u(64) = -1.386e-6 (u(8)-u(16) = +1.3e-3).
- 2D SU(2), U(1) sign proof (stochastic order plus Bessel identity, boundary term at 0 checked) and the derivative bound: correct. Photons D = 32.979 at e^2 = 2 pi, c >= 0.4576; Potts q = 10 max D(2) = 7.039; c = 0.0909 at K_c: reproduced.
- Scale invariance: F_11 + 3F_12 = 0 at the cube is right.
- *Four page-based reasons in 1.3.* Rows 1, 2 and 4 agree with the pages (p.19 "delta = 1 when n = 1", p.22; p.331-332 "modulo delta 1", "scalar expectation removed"; p.666 "omit multiples of the unit", p.665 no numerical two-loop coefficient). Row 3: right in content ((32.1) has X at distinct nonzero points in the
  infinite-volume hierarchy; periods are cubic, integers divisible by 4). Its sign is wrong: with the document's own T_aa = -Theta (p.331: T_11 = (E^2 - B^2)/2 with 1 as time) it is -d log Z/dL_1 = - integral of T_11.

## 5. Do C1 and C2 give the hypothesis of REDUCTION.md?
**Yes.** For each admitted R with R >= 32 R_c/kappa (R_c = size where M'(1+R)^P e^{-c(R-R_1)} <= eta from there on), sup over |b - beta-bar| <= eps(R) of D_infinity(R;b) <= 1e-7. So (*) holds at one R_0 and at all larger admitted R. The steps 16 n_k <= n_N < 32 n_k, a(beta) >= kappa a_N, 4.1 are right; N must be so
large that a(beta_N) < min a(J), which holds since beta_N -> infinity.

**What C2 must say.** With the SAME map a(b) as in C1: there is kappa > 0, and for each R of an unbounded set of admitted periods an N(R), such that a(beta_N(R; beta-bar)) >= kappa a_N for all N >= N(R).
- Only this one-sided bound (an UPPER bound on the bare coupling), only at b = beta-bar, is needed if it is known for all these R: it gives hypothesis (T) of Theorem B1 with one R_0 directly, without ML1 and without (*).
- For (*) via P1, P2: "enough at one R" is true but needs the window eps(R) + eps(R'), the Lipschitz bound 1.2 for beta_N in b, and sup |(log a)'| < infinity on the real axis (true if G contains discs of fixed radius around large real b). This condition on a is missing.
- For SU(2), b = 4/g^2, a(b) comparable to (b/b_1)^(51/121) exp(-b/b_1), it reads b_N <= b_1 s_N + (51/121) b_1 log s_N + O(1). The text has error O(1) per STEP only [p.196-197, (16.8)], i.e. o(s_N).
- With a = exp(-b/b_1), the critical strip, C2 is false under that law: a(beta_N)/a_N = 0.36, 0.14, 0.054, 0.021 at s_N = 10, 1e2, 1e3, 1e4. So "zero-free critical strip plus bounded D" does not give (*). A map that already contains the two-loop power is needed, and C1 then fixes it from above: by 6(i) the gap is >= c a(b).

**Section 5 text.** "That uniformity is the whole content" understates C1: it also asks for almost the whole critical width, and for no accumulation at fixed b (1.2). The quotation is one-sided: p.341 has period-dependent discs for CORRELATIONS, but p.340 (Prop. 34.1) gives a common disc, independent of cutoff and period, for the
bare coupling and the normalised interactions.

**Comparison with TOOLS.md sections 2-4 ((Z_w) and (C_D) give (*)).**
| | OBSERVABLE (C1 + C2) | TOOLS (Z_w + C_D) |
|---|---|---|
| zero-free region | asymptotically the full half-width 0.584, for all sizes n a(b) >= const | half-width > 0.467 (D = 1) or 0.389 (D = 2), only for sizes n a(b_K) >= a_K^(-z), z > 0 |
| bound on D in the complex region | yes, polynomial | none |
| scaling of the bare coupling | up to a constant factor (C2) | only b_K = b_1 s_K + o(s_K), which IS in the text |
| comparison of two cutoffs | none | (C_D): power rate a_K^D M^4, uniform in N >= K; not in the text |
- **About zeros, TOOLS needs strictly less**: C1 implies (Z_w) for large sizes, apart from the part of the strip near strong coupling, and not conversely.
- **About real weak coupling, OBSERVABLE needs less in kind**: one number per N instead of a comparison of partition functions. Neither pair implies the other.
- They combine: Theorem 6(i) (zeros only, loss n^s) with (C_D) already gives (*), with no bound on D and no C2; that is TOOLS section 4 with a moving boundary. TOOLS sections 2-4 were not refereed here (tools/referee1).

## 6. Tests (ref_test.log): 0 failures; every planted wrong statement is rejected
Theorem 6 in 1D Ising (n = 16..512) and in 2D SU(2) Wilson with the corrected map (N = 8..64 where points left of J exist): two-constants inequality with computed harmonic measure, smallest slack 1.8 and 1.3 in the log, omega/(w - R_1/n) bounded below.
Planted and rejected: strip of half-width 0.15 for 2D Ising (zeros inside for all n); "gap >= c a(K)" at K = 0.6 (ratio 1.3, 8e-3, 6e-7, 0); "test passes at fixed n a(K)" at K_c (D = 1.921, 1.920, 1.920); a = 1/b for the Wilson action; (ii) for R < R_1; "c alone decides"; C2 with the pure exponential.

## 7. Not checked
Theorem B2, ML1, COVER Theorems 3-4, CORE (taken as stated); the proofs of the text; prior art; 4D numerics; whether C1, C2, (Z_w) or (C_D) are true. No statement here bears on that.
