# OBSERVABLE: the box test as a statement about one local observable

Lane one-observable, 22 Dec 2026. Status words: PROVED = full proof here, NOT REFEREED. QUOTED = theorem of others. CHECKED = floating point only. MODEL = not proved. OPEN.
No novelty is claimed; no literature search was made for sections 4 and 5 (Fisher zeros against mass gaps is an old theme; check before any claim).
Conventions: weight exp(b sum_p s_p), |s_p| <= 1, Haar mass 1; Z_b(n) on the 4-torus of side n; Z(m;w) = Tr T_w^m; V = number of sites; u_b(box) = mean of s_p over all 6V plaquettes;
D_b(n) = 16 log Z_b(n) - log Z_b(2n); eta = 2^-13; C_0 = 2431; C_0 eta = 0.2968; p, S as in B_PROOF section 2 (S(n;w) = sum_{i>=2} (lambda_i/lambda_1)^n).
Used from B_PROOF: (P1) D <= 1/108 gives D(2n) <= C_0 D(n)^2; (P2) D(L) <= 1/6912 gives S(L;w) <= 2000 D(L) for w in [L,4L]^3; (P3) D = 8p+4p+2p+p, all p >= 0.

## 0. Verdict

1. The identities are exact. On the lattice: D_b(n) = 96 n^4 int_0^b [u(n) - u(2n)] db'. In the continuum the COUPLING form follows from B2 with nothing new (Theorem 2). The form with the trace Theta of the
   stress tensor is not available from the text, for four named reasons (section 1.3).
2. The trace alone cannot decide the test. Free photons and every scale-invariant theory have <Theta>_R - <Theta>_2R = 0 exactly, so NO decay rate in R is enough. What is missing is one additive constant,
   and it is quantised from below: D(2^k L) -> 0, or D(2^k L) >= 1/2431 for all k (Theorem 3). Photons: D >= 32.9 (CHECKED).
3. The energy density of one direction (instead of the trace) does decide it: a constant-free, sign-definite, finite-shape test c(n;w) with a proved separation from every massless theory (Theorem 4).
4. "Mean plaquette decreases with the box size" is FALSE in general (2D Ising at K = 0.48, exact formula). It is proved for 2D SU(2) and U(1).
5. Main gain (Theorem 6, PROVED): smallness is not needed. If Z_b(n) has no zeros for complex b in a region mapped by a function a(b) onto a half-disc, uniformly in n, then the lattice gap is >= c a(b) at every b.
   A half-strip |Im b| < h gives a gap >= c exp(-pi b/(2h)). If moreover |D| is bounded there (not small), the test passes at a fixed size n a(b) = R_0. The critical half-width is pi b_1/2, b_1 = asymptotic-freedom slope.
6. So step C is reduced to one BOUNDEDNESS lemma in complex coupling, plus asymptotic scaling up to a constant factor (section 5). Both are OPEN. I found no mechanism that proves the lemma.

## 1. The identities (task 1)

**Intuition.** log Z(box) = (bulk) V + finite-size part. Differentiating in b inserts the action density; differentiating in the size inserts the energy density. Bulk cancels in D. The integration constant is where
the difficulty hides: b' = 0 fixes it on the lattice, nothing fixes it in R.

### 1.1 Lattice. PROVED (one line each)
(1.1) d/db log Z_b(box) = 6 V u_b(box), so d/db D_b(n) = 96 n^4 [u_b(n) - u_b(2n)], and D_0(n) = 0 because Z_0 = 1. Hence D_b(n) = 96 n^4 int_0^b [u(n) - u(2n)] db'.
(1.2) (T_q): r_q(1;w) = (1/(q+1)!) sum_pi sgn(pi) exp G_pi, G_pi = sum_c log Z(|c|;w) - (q+1) log Z(1;w), and
      G_pi(b) = 6(q+1) V int_0^b [ sum_c (|c|/(q+1)) u(|c|;w) - u(1;w) ] db'.  The volumes match because sum |c| = q+1. At b = 0 all G_pi = 0 and r_q = 0.
      So every ratio in (T_q) is the exponential of a coupling integral of finite-size differences of the same observable, and the test passes at b = 0.
(1.3) Side form. l(m;w) = log Z(m+1;w) - log Z(m;w) = - (energy of the slice, one lattice step). l is nondecreasing in m (Z(m) is a moment sequence, T >= 0): **finite-size differences in ONE direction have a sign.**
At theta = pi, D >= 1.15 also at b = 0 (CORE Theorem 2, when Z(pi) != 0). There is no anchor. This is how the anchored form (1.1) meets the theta filter.

### 1.2 Continuum, coupling form. Theorem 2. PROVED relative to B2 (text + ML1)
For b, b' in |b - beta-bar| <= r_b/2:  D_inf(R;b) - D_inf(R;b') = lim_N 96 (R/a_N)^4 int_{beta_N(R;b')}^{beta_N(R;b)} [u(R/a_N) - u(2R/a_N)] d beta.
Proof. (1.1) at each N, then B_PROOF Theorem B2. QED  No stress tensor, no trace formula, no renormalised operator. The pointwise derivative in b needs ML1(c) for complex coupling; not written, not claimed.

### 1.3 Continuum, size form. FORMAL
With Theta = sum of the four energy densities: R d/dR log Z(R) = -R^4 <Theta>_R (vacuum energy included) and R dD/dR = -16 R^4 [<Theta>_R - <Theta>_2R]. (The text's (31.1) has classically T_aa = -Theta.) What the text gives:
| Needed | In the text |
|---|---|
| one-point function of the label T_ab at fixed period | yes: full mesh limit for every finite family, one insertion included [p.19, 22, 270] |
| the additive constant in Theta | no: T is defined modulo delta_ab 1 [p.331], its expectation in the infinite-volume theory is subtracted [p.332]; trace formulas "omit multiples of the unit" [p.666]. It cancels in <Theta>_R - <Theta>_2R only if both periods use the same cylinder at the same bare coupling, a two-period statement |
| the response identity -d log Z/dL_1 = integral of T_11 on a torus | no: the flux identities (32.1) are for separated insertions in infinite volume; only cubic tori with integer sides divisible by 4 occur |
| T_aa = 2 (beta(g)/g) x (action density) | only to every fixed formal order, on separated insertions [p.666]; the two-loop number is not calculated [p.665] |
So the size form is a translation, not a tool. Theorem 2 replaces it.

## 2. What smallness of the one-point difference decides (task 2)

**Theorem 3 (the constant is quantised). PROVED.** For D as above (or any family with (P1)): either D(2^k L) -> 0, doubly exponentially, or D(2^k L) >= 1/2431 for ALL k >= 0.
Proof. If D(L) < 1/2431 then C_0 D(L) < 1 and C_0 D(2^k L) <= (C_0 D(L))^(2^k). QED
Hence, writing delta(R) = 16 R^4 [<Theta>_R - <Theta>_2R] in a continuum family with real R (FORMAL identity of 1.3):
- the test passes at some 2^k R_0 if and only if D -> 0, that is: int^inf delta dR/R converges AND the limit D(inf) is 0. The first condition alone, even delta = 0 for all R, is not sufficient.
- D(inf) in {0} u [1/2431, inf]. The two cases are separated by a fixed amount in D and by nothing at all in delta.
| Theory | delta(R) | D |
|---|---|---|
| gap, one vacuum | O(e^{-cR}) | -> 0 |
| gap, q vacua | O(e^{-cR}) | -> 15 log q (10.4 for q = 2) |
| scale invariant | 0 | 15 log Z_*, >= 1/2431 |
| free photons, charge e | 0 | 15 log Z_*(e); least value 32.98 at e^2 = 2 pi (CHECKED; Casimir + oscillators + electric and magnetic fluxes) |
| infrared-free (e^2 ~ 1/log R) | -22.5/log R (MODEL) | -> infinity like 22.5 log log R (MODEL) |
The trace is also blind on every other flat shape. In a scale-invariant theory F = log Z obeys F_11 + 3 F_12 = 0 at the cube: the positive second derivative in one direction is cancelled exactly by the mixed ones.

**Theorem 4 (constant-free test). PROVED.** Put c(n;w) = log Z(n;w) - 2 log Z(2n;w) + log Z(3n;w) = sum_{s=0}^{n-1} [l(2n+s;w) - l(n+s;w)] >= 0: a finite-size difference of the energy density of ONE direction.
Bulk and additive constant both cancel. Let y_i = (lambda_i/lambda_1)^n. Then  **sum_{i>=2} y_i (1-y_i)^2 <= kappa := (1+S(n;w))^2 (e^{c(n;w)} - 1).**
(a) Let Q >= 1 be an integer, q = Q+1. If S(L;Lw) <= Q and c(L;Lw) <= eps for all w in {1..B(q)}^3, with kappa < 1/(3(Q+1)^2) and (9/4) kappa (q+1)^q/q! <= eta_q, A(q)^6 eta_q < 1 (COVER 5.1), then (T_q) holds at L.
(b) Conversely, if (T) holds at L then S and c on w in [1,4]^3 tend to 0 doubly exponentially along 2^k L.
Proof. Z_k = sum y_i^k: Z_1 Z_3 - Z_2^2 = (1/2) sum_ij y_i y_j (y_i - y_j)^2 >= sum_{i>=2} y_i (1-y_i)^2, and Z_2 <= 1+S. (a) Levels with y < 1/3 have total <= (9/4) kappa. The others have 1-y <= sqrt(3 kappa) < 1/(Q+1), so
their number is < Q (Q+1)/Q = Q+1. So at most q levels (ground level included) lie outside a tail s <= (9/4) kappa, and R_q <= s (q+s)^q/q! (converse of (L2)). (b) (P1), (P2), c <= log(1+S(n)) + log(1+S(3n)). QED
Consequences. (i) By COVER Theorem 4 this gives a gap in every vacuum phase, if it holds at the couplings of the periods 2^k R_0. q-fold degeneracy is invisible to c, and harmless.
(ii) In any theory where no (T_q) ever passes, at EVERY size either some S(L;Lw) > Q or some c(L;Lw) > eps(Q): a fixed amount, independent of the size. It is explicit but tiny (log10 eps(1) about -115, from the constants of COVER).
(iii) Photons at the cube: c >= 0.457 for every charge (CHECKED). 2D Ising: c = 0.0909 at K_c, and 9e-10, 4e-12 at K = 0.40, 0.48, n = 128 (CHECKED); D -> 2.0794 at K = 0.48, so (T) fails there and c does not.
(iv) c on unequal boxes (side ratios 2 and 3) has the same continuum status as (T_q): it needs two-periods/unequal.
What S <= Q excludes: decoupled ordered layers (CORE Theorem A) have c -> 0 and 2^(n^2/4) low levels.

## 3. Inequalities for this observable (task 3)

| Inequality | Status | Test on exact cases |
|---|---|---|
| l(m;w) nondecreasing in m; p, c, D >= 0 | PROVED, every phase | true everywhere, so by itself no gap |
| log Z convex in b; u_b(n) increasing in b | PROVED | true everywhere |
| D(2^k n) >= 1/2431 for all k, or -> 0 | PROVED (Theorem 3); strongest consequence I know of positivity in all four directions at once | photons 32.98; 2D Ising K_c: 1.9197 (>= the 2D bound) |
| **u_b(n) >= u_b(2n)** | **FALSE in general** | 2D Ising, K = 0.48: u(16) - u(32) = -4.0e-5, u(32) - u(64) = -1.4e-6 (Kaufman formula). Reason: in a phase with q vacua D tends to its limit from ABOVE. 2D Potts q = 10: max D(2) = 7.039 > 3 log 10 = 6.908. At a coexistence point of 1 + 8 phases (4D Z_2 gauge theory if the transition is first order, QUOTED/MODEL) D peaks at 15 log 9 = 32.96 and falls to 15 log 8 = 31.19 |
| u_b(n) >= u_b(2n), 2D SU(2) and U(1), all n, b > 0 | PROVED below | no massless phase in 2D gauge theory |
| abs(d_b D_b(n)) <= 4 n^2 sqrt(2 eta chi) if D <= eta on [b-h, b+h], h^2 = 2 eta/((2n)^4 chi), chi = max specific heat per site at side 2n | PROVED below | 2D Ising at the border: 0.062 against 10.3 (n = 128) |
| Gibbs variational bound | gives D_b(n) <= 16 log Z(n) - [b<sum s>_mu - KL(mu)] for any mu on the box 2n | true everywhere; a useful mu must already know that the box 2n factorises. With independent n-boxes the loss is of order b n^3. Trial = other coupling: convexity again. No gain |

*Sign in 2D.* Z(A) = sum_j m_j r_j^A, A = area, r_j = I_{nu_j}(b)/I_{nu_1}(b) decreasing in j, and d_b D = 4A sum_j [p_j(A) - p_j(4A)] g_j, g_j = d log r_j/db, p_j(A) proportional to m_j r_j^A. The ratio p_j(A)/p_j(4A) increases in j,
so p(A) dominates p(4A) stochastically. g_j increases in j: from Bessel's equation d/dx [x(I_nu dI'_nu - I'_nu dI_nu)] = 2 nu I_nu^2/x (d = derivative in nu), so d(I'_nu/I_nu) = (x I_nu^2)^{-1} int_0^x 2 nu I_nu^2 dt/t > 0. QED
*Derivative bound.* D = 16 f - g, f and g convex in b. f'(b) <= (f(b+h) - f(b))/h gives d_b D <= D(b+h)/h + (h/2) sup g'', and the mirror bound from below; g'' <= (2n)^4 chi; choose h. QED
In words: bounded specific heat gives n^2; section 4 needs about n^0. The missing two powers are the ultraviolet cancellation in u(n) - u(2n).

## 4. Smallness follows from analyticity (tasks 2 and 3, main result)

**Intuition.** At strong coupling D is exponentially small in n. A holomorphic function that is tiny on one interval and at most polynomially large in a region is tiny along the whole region, with the harmonic measure as exponent.
The only way to lose the gap while b grows is a zero of Z_b(n) (equivalently a pole of the mean plaquette u_b(n) as a function of complex b) coming down to the real axis.
Massless cases: at a critical point the zeros do come down (2D Ising: Im = 0.42/n, CHECKED), and the hypothesis fails there, as it must.

**4.1 Border.** b*(n) = inf{b >= 0: D_b(n) >= eta} > 0. By (P1), D_b(2^j n) <= C_0^{-1} (C_0 eta)^(2^j) for b <= b*(n). So b*(2n) > b*(n), and b*(2^k n_0) -> infinity if and only if the lattice theory has the gap at every b (doubling; the converse by
compactness of [0,B] and (P2): D_b(n) <= eta implies D_b(n') <= eta for all even n' >= 16n).
**Theorem 5. PROVED.** With K_k = sup of 96 n_k^4 [u_b(n_k) - u_b(2n_k)] over b <= b*(n_k), n_k = 2^k n_0: b*(n_k) - b*(n_{k-1}) >= 0.703 eta/K_k. So sum 1/K_k = infinity gives a gap at every coupling. (D rises from <= 0.297 eta to eta.)
CHECKED: 2D Ising K_n = 4.9e-4 n (sum converges, b* -> K_c); 2D SU(2) K_n = 0.0088/n^2, b* ~ 0.145 n^2.
**Theorem 5' (discs). PROVED.** Let n_k = 4 * 2^k, k >= 7, j_k = least integer with 2^{j_k} >= 48 + 5.8 k, x_k = b*(n_{k-j_k}). If Z_b(n_k) and Z_b(2n_k) have no zero in |b - x_k| < rho_k, rho_k <= min(1, 4x_k), then b*(n_k) >= x_k + rho_k/64.
So zero-free discs of radius const/k = const/log n (at sizes about log n times the size that already passes) give a gap at every coupling.
Proof. h = log Z_b - log Z_{x_k} is holomorphic, Re h <= 6 V rho_k since |Z_b| <= Z_{Re b}. Borel-Caratheodory on half the radius: |D| <= M = 385 n^4. On [x_k - rho_k/4, x_k]: 0 <= D <= e = C_0^{-1}(C_0 eta)^(2^{j_k}). Taylor polynomial P of
degree m at x_k: error M 2^{-m} on radius rho_k/4; |P| <= T_m(9/8)(e + M 2^{-m}) on [x_k, x_k + rho_k/64], T_m(9/8) <= 1.6404^m. m = ceil(5.046 log(4M/eta)) and the choice of j_k make the sum < eta. QED (constants CHECKED for k <= 80.)

**4.2 Theorem 6. PROVED.** Let a(b) be holomorphic and injective on a domain G, real and decreasing on G n R = (b_0, inf), a(G) = {Re a > 0, |a| < 2r}, |Re b| <= C(1 + |a(b)|^{-C}) on G. Let the test pass at one size n_0 on some compact interval J in G n R
with a(J) in (0,r). Fix R_1 > 0 and put G_n = {b in G: Re(n a(b)) > R_1}, n = 2^k n_0.
(i) If Z_b(n) Z_b(2n) != 0 on G_n for all large k, then there is c > 0 with: lattice gap at b >= c a(b) for all real b in G with a(b) < min a(J).
(ii) If moreover |D_b(n)| <= M (1 + n|a(b)|)^P on G_n, uniformly in k, then for these b, with R = n a(b): D_b(n) <= M' (1+R)^P exp(-c(R - R_1)). So the test passes at every such (n,b) with n a(b) >= R_0, R_0 independent of b and n.
Proof. Work in w = a(b), domain W = {Re w > R_1/n, |w| < 2r}, which is convex.
(i) Re log Z_b(n) <= log Z_{Re b}(n) <= 6 n^4 |Re b| <= A_n := C n^{4+C} on W, and at the real point w = r also Re log Z_b(n) >= -6 n^4 b. Harnack for A_n - Re log Z along the segment from r to w (convexity: the distance to the boundary decreases at most linearly)
gives |log Z_b(n)| <= C n^s at distance >= 1/n from the boundary; same for 2n. So |D| <= C n^s there. On a(J): D <= exp(-c_0 n) by (P1). log|D| is subharmonic, so log D <= C + s log n - c_0 n omega(w), omega = harmonic measure of the slit a(J).
By the Hopf boundary lemma omega(w) >= c_1 (w - (R_1+1)/n) for real w below a(J), uniformly in n. So D_b(n) <= C n^s exp(-c (n a(b) - R_1 - 1)); at fixed b let k -> infinity and use (lambda_2/lambda_1)^n <= S(n) <= 2 D_b(n).
(ii) Apply the same argument to D/(1 + n w)^P, which is bounded by 2^{P/2} M because |1+z| >= (1+|z|)/sqrt 2 for Re z > 0. No factor n^s appears. QED

**Corollary (strip).** a(b) = exp(-pi b/(2h)): if Z_b(n) has no zeros in a half-strip |Im b| < h, Re b > b_0 (n = 2^k n_0 large), and the test passes at one size on an interval to the right of b_0 + (2h/pi) log 2, then the gap at b is >= c exp(-pi b/(2h)).
With b = 4/g^2 for SU(2) asymptotic freedom is a(b) ~ exp(-b/b_1), b_1 = 0.3715, so h = pi b_1/2 = 0.584 is the width at which the bound has the right exponent. |Im b| = pi b_1/2 means arg R = +-pi/2: imaginary box size.
Exact example where the hypotheses of (ii) hold (CHECKED): 2D SU(2), heat-kernel limit, variable area A in place of n a(b): all zeros found (Newton from a grid of starts, not a proof of completeness) have Re A <= 0.277; on Re A = 0.327, sup|D| = 8.62; D(real A) = 0.0099, 2.5e-5 at A = 4, 8.
**Filters.** Critical points (Ising, U(1), first-order transitions): zeros reach the real axis, no such G. Photons: D constant and bounded, but the test passes nowhere, so there is no J. theta = pi: no J (1.1).
Patterned or Higgs actions (CORE A, H): their coupling paths cross transitions. Every one of these is stopped by a hypothesis of a proved theorem, not by hand.
A baseline without any hypothesis: zero-free radius >= const n^{-2} chi^{-1/2} (second moment of the action). Needed: const/log n (Theorem 5'), or the region G_n (Theorem 6).

## 5. What is left of step C in this form (task 4)

**Lemma C1 (OPEN), SU(2), Wilson action.** There are R_1, M, P and a conformal a(b) as in Theorem 6, with the test passing at one size on some J, such that for all n = 2^k n_0 and all complex b with Re(n a(b)) > R_1:
**Z_b(n) and Z_b(2n) do not vanish and |D_b(n)| <= M (1 + n|a(b)|)^P.**
In one observable: the mean plaquette on the tori n and 2n, continued in b, has no poles there, and its anchored integral 96 n^4 int [u(n) - u(2n)] db stays bounded. It is a bound, not a smallness statement.
**Input C2 (not in the text): scaling up to a constant factor,** a(beta_N(R;b)) >= kappa a_N with kappa > 0 independent of N and R, for |b - beta-bar| <= eps(R) (by B_PROOF P1, P2 it is enough at one R). The text has only beta_m = beta-bar + b_1 s_m + o(s_m) [p.22].
**C1 and C2 give (*).** PROVED: with n_N = R_0/a_N take k with 16 n_k <= n_N < 32 n_k; by C2 n_k a(beta) >= kappa R_0/32, large for R_0 large; Theorem 6(ii) and 4.1 give D_beta(n_N) small, uniformly in N and in the window of b. QED
C1 without the bound on D still gives an unconditional-in-b lattice statement (gap >= c a(b) at every b), which is not (*): the loss n^s forces R_0 to grow like log(1/a_N).

Does the form give something new?
- Size form (Theta, or D as a running coupling with delta its beta function): NO. "D strictly decreases under doubling while it is above 1/2431" is C restated, and the constant is lost.
- Coupling form with the anchor b = 0: YES, one change of difficulty. C asks for an upper bound uniform in the size, in a complex region, instead of a small number. The text proves analyticity in the coupling on discs that "may depend on the period"
  [p.341], for normalised correlations with the scalar excluded [p.340]. C1 asks for the same with the scalar, uniformly in the period. That uniformity is the whole content.
- C1 is sufficient. I do not know that it is necessary: a gap does not obviously exclude zeros at bounded distance. For groups with a first-order lattice transition the Wilson path is wrong for J at strong coupling; start J beyond it, or change the path.

Next attacks, in order:
1. C1 for one blocking step: is the scalar w_m(z,x) of ML1 bounded for complex z in a sector of fixed opening, uniformly in the period? This is finite range and massive. If yes, C1 is reduced to the last unit-scale integral at complex coupling.
2. Theorem 5' at one size: a lower bound for |E_b[exp(i y sum(s_p - <s_p>))]|, |y| <= const/log n, in a box log n times larger than the passing size, by blocks of the passing size. The naive block gives y <= (passing size)^-4; the task is to renormalise the dimension-4 operator.
3. Two-loop control of beta_N(R;b) for C2.

## 6. Self-review
- Rejected on the way: "u(n) >= u(2n) for periodic boxes" (Ising); "a rate for Theta suffices" (photons); zero-free discs with only the smallness 0.297 eta (Markov's inequality at an end point gives steps of order 1/k^2, which are summable; repaired by going back j_k ~ log2 k sizes);
  discs of radius growing with k for the sharp slope (zeros near imaginary size would forbid them, MODEL; replaced by the region G_n).
- A referee should look first at: Theorem 6(i), polynomial bound near the boundary of W, and uniformity of the Hopf constant; 4.1, "D_b(n) <= eta implies D_b(n') <= eta for n' >= 16n": with 2^j n <= n' < 2^{j+1} n, j >= 4, D(n') <= 15*2*S(2^j n;.) <= 60000 D(2^j n) <= 1e-7; Theorem 4(a), counting.
- Nothing here says whether C1 is true. No Monte Carlo was used.
Files: check_observable.py/.log (identities, Ising, photons, Potts, Theorem 4), check_zeros.py/.log (constants, zeros, steps), check_region.py/.log (region hypothesis in 2D SU(2)). One program each, floating point, under 25 s. No jobs running, nothing committed.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)
Referee 1: Theorems 2, 3, 4, 5, 5', 6(i), the strip corollary and "C1 + C2 give (*)" hold, given (P1)-(P3), B2 and COVER 5. Corrections:
1. **Verdict item 3 is false and withdrawn.** Small c alone does not decide the test: n decoupled 2D Ising layers at K = 0.48 have c -> 0 and fail every (T_q). The bound S <= Q of Theorem 4 is needed.
2. **2D SU(2) Wilson action:** check_region.log missed zeros. They converge to b = 1.268 + 3.140i, so with a = 1/b the zero-free hypothesis is false; an adjusted a(b) works. Hence C1 also forbids zeros accumulating at any fixed point of G.
3. **Theorem 6(ii)** holds for n a(b) > R_1 only.
4. **C2, exact form:** a(beta_N(R; beta-bar)) >= kappa a_N with the SAME a as in C1, for N >= N(R) and unboundedly many R. This gives (T) of B1 directly. With pure exp(-b/b_1) (critical strip) it fails under two-loop scaling.
5. The converse in 4.1 is unproved (not used). "C2 at one R is enough" needs a slightly larger window and bounded (log a)'. Row 3 of 1.3 has a sign slip.
6. Against tools/TOOLS.md: that route asks less about zeros but needs (C_D); this one needs C2 instead. Neither implies the other.
