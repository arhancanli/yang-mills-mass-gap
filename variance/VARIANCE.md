# VARIANCE: the one-sided variance bound (V), what it is worth, and what replaces it

Lane variance, 22 Dec 2026. PROVED = full proof here, NOT REFEREED. QUOTED = theorem of others. CHECKED = exact models in floating point. EVIDENCE = Monte Carlo. MODEL = not proved. OPEN.
No novelty is claimed. Conventions of FLOW.md and OBSERVABLE.md: weight exp(b sum s_p), S = sum s_p, F_n = log Z_b(n), D = 16 F_n - F_2n, eta = 2^-13, C_0 = 2431, b*(n) = first b with D = eta, n = dyadic,
t(n;w) = sum_{i>=2} (lambda_i/lambda_1)^n on the slice w. (P1): D <= 1/108 gives D(2n) <= C_0 D(n)^2. D'' = 16 Var_n(S) - Var_2n(S).

## 0. Verdict

1. **(V) is neither proved nor disproved. It is EQUIVALENT to the lattice gap at every coupling (Theorem 1, PROVED).** So it is not an easier statement. The same holds for every version: averaged in b, any order of derivative, any box shape,
   any bound K_2 with the divergent sum. The freedom changes constants and proofs, not the truth of the statement.
2. **The block route of FLOW 4(g) is dead.** Var_n(S) - Var_2n(S_B) = 1.5 n^3 - 0.375 n^2 exactly at b = 0 (same as referee1 of FLOW). The lost surface term is the response of the vacuum to b (fidelity susceptibility, exact formula 3.1).
3. **New reduction, surface-free, ONE torus instead of two (Theorem 3, PROVED).** Let I_b(n) be the mutual information between two opposite slices of the torus n x (2n)^3. I_b(n) <= 1/100 at one size gives the gap, and conversely. Its flow is a covariance:
   dI/db = 2 Cov(H, i), H = mean action of the half torus given the two slices, i = pointwise mutual information. **Cov(H,i) <= C(b) log n, C locally bounded, is equivalent to the gap at every b.**
4. **The bootstrap at the border does not close.** Smallness of D controls every derivative at sizes A n log n (PROVED), so (V) is only open in a band of sizes of width log n. Inside the band the same inputs hold for 2D Ising and the 4D free scalar, where (V) fails.
5. **Filter (PROVED from a QUOTED theorem):** (V) is false for the single-plaquette action b sum ((1+s_p)/2)^P with P large. That action has the same symmetries, reflection positivity and naive continuum limit. So a proof must use the Wilson form itself at intermediate b.
6. Missing estimate: section 7.

## 1. Intuition

n^4 (chi_n - chi_2n), chi = specific heat, asks how much of the heat capacity feels the size of the box. An operator of dimension Delta gives n^{2(4 - Delta)}. The action should have Delta = 4, hence O(1); powers of log n are allowed.
Extremal example: 4D free scalar with coupling -M^2, Delta = 2, D'' = c n^4. Which hypothesis does the work: that the lattice action has no part of dimension below 4 at the border. Units: b, S, D, I are numbers; n in lattice steps; D'' and I' are numbers.
Limit: positivity, convexity and doubling never see Delta. Toolbox: transfer operators, relative entropy, finite differences, reflection positivity.

## 2. What is needed (task 1)

**Theorem 1. PROVED.** Compact group, d = 4, plaquette action b sum phi(U_p), |phi| <= 1, reflection positive for b >= 0. Fix a dyadic sequence n_k = 2^k n_0. Equivalent:
(i) for every B some n_k has sup_{b<=B} D_b(n_k) < eta;   (ii) for every B, J >= 0, p: sup_{b<=B} |d_b^J D_b(n_k)| <= n_k^{-p} for all large k;   (iii) (V) with C locally bounded: for every B, sup_{b<=B, k} D''_b(n_k)/(log n_k)^2 < infinity.
Proof. (i)=>(ii): by (P1), 0 <= D(2^j n) <= e_j = C_0^{-1}(C_0 eta)^(2^j) on [0,B], smaller than every power of the size. All cumulants of S are bounded by powers of the size: |D^(J+1)| <= C n^{4(J+1)}. The J-th difference quotient with step h
gives |D^(J)| <= 2^J e_j h^{-J} + C J h n^{4(J+1)}; put h = e_j^{1/(2J)}. Steps to the left suffice, except for b < Jh, where steps to the right are used. (ii)=>(iii) clear.
(iii)=>(i): FLOW (e) with the window of its referee: b_k = b*(n_k), d_k = D(n_k) at b_{k-1} <= 0.297 eta, K_k >= D'' on [b_{k-1} - sqrt(2 d_k/K_k), b_k] cut at 0. Then D <= (sqrt d_k + sqrt(K_k/2)(b - b_{k-1}))^2, so b_k - b_{k-1} >= 0.643 sqrt(eta/K_k) >= c/k. The sum diverges. QED
"Locally bounded" is the whole content: 2D Ising has sup_k D''/(log n_k)^2 < infinity at EVERY fixed K, K_c included (FLOW referee1; CHECKED at 0.40, K_c, 0.48). Only the supremum over K just below K_c is infinite.
**Corollary (what a transition must do). PROVED.** If the gap closes first at b_c < infinity, then for infinitely many dyadic n there is b < b_c with chi_n(b) - chi_2n(b) >= (log n)^2 / n^4 (chi = Var/n^4), and b -> b_c.

**Theorem 2 (averages, any order). PROVED.** Let a = b*(n_{k-j}) with 2^j >= A_J k. If for some J >= 1 and all 0 < h' <= h_k:   int_0^{h'} (h'-s)^{J-1}/(J-1)! D^(J)_{a+s}(n_k) ds <= eta/2,   then b*(n_k) >= a + h_k.
So h_k = c/k is enough: the chain k -> k + log_2 k gives sum 1/(k log k) = infinity. Proof. Taylor at a: by Theorem 1 (ii) the terms of order < J are below any power of n_k. QED
Hence D'' <= C (log n)^2 is needed only on average over b in [a, a + c/log n], with weight (h - s), and it can be replaced by D^(J) <= C_J (log n)^J for ONE J of our choice (J = 1: D' <= C log n).

| Question | Answer |
|---|---|
| which b | for each n only b*(n/(A log n)) < b <= b*(n). Below this band (V) is proved (section 5). Any finite set of n is free |
| average in b | enough (Theorem 2) |
| ratio 3; P(L) = 2 F(L,2L,2L,2L) - F((2L)^4) with threshold 1/46 (TARGET 2.1); other shapes | each version is again equivalent to (i): constants change, not the difficulty |
| growth of C(b) as b -> infinity | free for the gap; it matters only for scaling m >= c a(b) |

## 3. Block against torus (task 2)

**3.1 Where the surface sits. PROVED.** Slab operator T(b), vacuum psi_b, slab covariance g(t) = sum_{i>=2} |T'_{i1}|^2 lambda_i^{t-1}/lambda_1^{t+1} >= 0. In the infinite cylinder, for m slabs, with errors exponentially small in m times the gap:
   Var_{torus m}(S) - Var_{cylinder}(S of m slabs) = 2 sum_t t g(t) = 2 chi_F,   chi_F = sum_{i>=2} |T'_{i1}|^2/(lambda_1 - lambda_i)^2 >= g(1).
Proof. E[e^{hS_m}] = <psi_b,(T_{b+h}/lambda_1(b))^m psi_b> = e^{m(log lambda_1(b+h) - log lambda_1(b))} <psi_b,psi_{b+h}>^2 (1 + ...); -log <psi_b,psi_{b+h}>^2 = h^2 chi_F + ... QED   CHECKED (Ising strips): 7.75518 on both sides.
So the loss is the overlap of the vacua at b and b+h: an extensive quantity of the slice, order n^3. In four dimensions at b = 0: Var_n(S) - Var_2n(S_B) = 1.5 n^3 - 0.375 n^2 (count of the face weights). By continuity at fixed n, and by the
cluster expansion (QUOTED) uniformly in n, the block inequality with K_2 = C (log n)^2 fails for small b > 0; for all b with bounded slice specific heat see FLOW referee1, 1.4.
**3.2 Where it cancels. PROVED.** In one direction p = 2 F(m) - F(2m) = 2 log(1 + r_m) - log(1 + r_2m), r_m = sum_{i>=2} e^{-m m_i}, m_i = log(lambda_1/lambda_i): only differences to the vacuum appear, bulk and surface cancel identically, and
r_m'' = sum_i e^{-m m_i} [ (m m_i')^2 - m m_i'' ]. Read loosely, (V) says: at the border m |m_i'| and (-m m_i'')^{1/2} are O(log n) on average over the low levels.

**3.3 Theorem 3 (one torus). PROVED.** Circumference n even, slice w, K_b(x,y) = T_b^{n/2}(x,y), J = K_b^2/Z the joint law of the slices 0 and n/2 in the torus, nu its marginal, i = log[J/(nu nu)], I = E_J[i] = mutual information.
**(a)** For every symmetric law J~ on pairs of slices with marginal nu~, and J*(x,y) = psi(x) psi(y) K_b(x,y)/lambda_1^{n/2} (vacuum law of two slices at distance n/2):
      I(J~) + KL(J~ || J) = log(1 + t(n;w)) + 2 [ KL(J~ || J*) - KL(nu~ || psi^2) ].     So   **0 <= log(1 + t(n;w)) <= I**,   more generally <= I(J~) + KL(J~ || J), with equality at J~ = J*.
Proof. Left side = E~[2 log J~ - log nu~(x) nu~(y) - 2 log K] + log Z. Insert log K = log J* - log psi(x) psi(y) + (n/2) log lambda_1 and log Z - n log lambda_1 = log(1+t). The bracket is >= 0 because relative entropy decreases when one variable is dropped. J~ = J gives I. QED
**(b)** One size is enough: if I <= 1/100 on the torus n x (2n)^3, then t(n;(2n)^3) <= 0.0101 < 1/90 and by TARGET 2.1 t(2^k n;(2^{k+1}n)^3) <= (0.91)^(2^k)/90: a gap. No second torus and no difference of large numbers.
**(c)** Converse: on circumference 2m,  I <= 2 [ r + 72 b |w| r^2 ],  r = t(m;w). Proof. rho = K/(lambda_1^m psi psi) obeys rho^2 <= a(x) a(y), a(x) = T^m(x,x)/(lambda_1^m psi(x)^2) = 1 + sum_{i>=2} l_i^m psi_i^2/psi^2, l_i = lambda_i/lambda_1 (Cauchy-Schwarz, T >= 0). I is the least
KL(J || product law) <= KL(J || psi^2 x psi^2) <= 2 E_nu[log a]. The density of nu is <= psi^2 (1 + l_2^m (a - 1)), log a <= a - 1, int psi^2 (a - 1) = r, and log a <= 72 b|w| because one slab kernel oscillates by at most e^{9b|w|} in one slice. QED
   With t(m;(4m)^3) <= 9.4 t(m;(2m)^3) (TARGET 2.1): once the test has passed at n on [0,B], I_b(n') is below every power of n' for dyadic n' >= A n log n.
**(d)** H(x,y) = E[S_1 | x,y], S = S_1 + S_2 the two halves. Then **I' = 2 Cov_J(H, i)** and Var_J(H) = Cov(S_1,S_2). So |I'| <= 2 [Cov(S_1,S_2) Var(i)]^{1/2}. Proof. (log J)' = 2H - <S>; int J i' = 0; the halves are independent copies given (x,y). QED
**(e) Equivalence.** The gap in the sense (i) for all B holds if and only if for every B: Cov_{b,n}(H,i) <= C(B) log n for all b <= B, dyadic n, torus n x (2n)^3. The average over b in windows of length c/log n is enough.
Proof. "If": as Theorem 2 with J = 1; I = 0 at b = 0, start at the point where I reaches 1/100 at size n_{k-j}, use (b),(c). "Only if": |i| <= 72 b|w|, E|i| <= I + (2I)^{1/2} (Pinsker), so Var(i) and by (d) also I' are below every power of n. QED
**(f) Step from b to b+h with the surface removed.** Lambda_h = log E_b[e^{h S_1} | x,y]. For ANY function a on slices put c = 2 Lambda_h - a(x) - a(y), J~ = J_b e^{a(x)+a(y)}/norm, nu' = nu_b e^a/norm. Then
      log(1 + t_{b+h}) <= E_{J~}[i_b] - E_{nu' x nu'}[i_b] + ( log E_{J~}[e^c] - E_{J~}[c] ).     Proof. (a) at b+h, with KL(J~||J_{b+h}) = the last bracket and I(J~) <= KL(J~ || nu' x nu'). QED
   Only cross terms (dependence on both slices at once) are left. With a = 0 one keeps the surface and loses h^2 n^3. CHECKED, strip width 6, K = .38, h = .06: true 0.0394, surface kept 0.264, surface removed 0.0593.
**Best inequality from positivity alone:** if Cov(S_1,S_2) <= C n^3 and Var(i) <= C at the border, then I' <= C n^{3/2} (bounded specific heat alone gives n^2). For dimension Delta < 5/2 the covariance of the halves is n^{2(4-Delta)} and the bound is sharp;
for Delta > 5/2 it saturates at n^{3/2} (MODEL count). So this tool sees the dimension of the action only up to 5/2, and needs 4.

## 4. Filter: the form of the action matters

**Theorem 4. PROVED, given van Enter-Shlosman.** QUOTED (arXiv cond-mat/0306362, Theorem 2, text read; also mp_arc 04-121): for lattice gauge models with plaquette action of the type ((1 + L(U_P))/2)^P, d >= 3, P large, the free energy is not differentiable in the coupling at some b_t.
For every such model (V) is false, and so are Theorem 2's hypothesis for each J, (E) of FLOW with C locally bounded, and the bound in Theorem 3(e).
Proof. Each of them gives (i). Then f(b) = F_n/n^4 - sum_{j>=0} D(2^j n)/(16^{j+1} n^4), and by (ii) the series converges with all derivatives, uniformly on [0,B]; so f is smooth. Contradiction at b_t. QED
Caution: the part of their proof I read is written with U(1) arcs in d = 3; SU(n) in d = 4 is mentioned in their remarks, not worked out there. The application to SU(2), d = 4 rests on their general statement.
Meaning. ((1+s)/2)^P is a positive single-plaquette action with the hypercubic symmetry and, after b -> b/P, the same naive continuum limit. They conjecture confinement on both sides of b_t for SU(n), d = 4. So (V) is a property of the lattice path from b = 0, not of the
continuum theory, and it is stronger than what (*) needs. Symmetry, positivity and weak coupling cannot prove it; the exponent P = 1 has to enter at intermediate b. This filter is closer to Wilson than CORE A, A', H and filter C of TARGET: no extra loops, no pattern.

## 5. The bootstrap at the border (task 3)

**What smallness of D gives. PROVED.** If b <= b*(n_0) and n >= A(J,p) n_0 log n_0 (dyadic multiples), then |D^(J)_b(n)| <= n^{-p} for all J, and I_b(n) <= n^{-p}. (Theorem 1 (ii) with left differences; Theorem 3 (c).) So (V) holds there with K_2 -> 0, for every reflection-positive model.
**What it does not give.** (1) At the same b, n = n_0: correlations at distance n_0 are controlled up to a constant factor only, and D'' = 96 n^4 [difference of plaquette susceptibilities] multiplies this by n^4 times a covariance at distance n. No power of n is gained without the dimension of s_p.
(2) Beyond b*(n_0): the first derivatives at b*(n_0) are negligible, the remainder needs K_2 at b*(n_0) + s, s up to c/log n. There D(n) <= eta is known only with the constant eta, not with n^{-p}. What follows is a step h >= c n^{-2} (specific heat bounded) and no more.
**The same argument on 2D Ising.** Every input holds: T >= 0, convexity, doubling, D^(J) <= n^{-p} at K <= K*(n/(A log n)). CHECKED: K_c - K*(n) = 2.81/n, D'' = 1.9e-3 n^2 at the border (n = 128). A persistence of c/log n would push the border through K_c. It must therefore fail, and the step that fails is:
"the cross term c of 3.3(f), which is tiny to first order in h, stays bounded for h up to c/log n". In Ising it holds only for h <= c/n.
**The four-dimensional case. CHECKED to n = 64 (exact formula).** Free scalar, S = (1/2) sum phi^2, coupling -M^2: T >= 0, convex, specific heat only log n, and at the border D'' = 1.24e-7 n^4, D' = 3.75e-6 n^2. So from these inputs alone the step n^{-2} cannot be improved in d = 4. The bootstrap needs one input that
Ising and the free scalar do not have: that the action has no component of dimension < 4.

## 6. Tests

| Case | Result (CHECKED) | Verdict |
|---|---|---|
| 1D Ising | D'' at the border 0.0415, 0.0412 (n = 64, 512); sup over all K 1.84 | (V) holds, K_2 = O(1); gap closes only at K = infinity |
| 2D Ising in the window below K_c | D''/n^2 = 3.1, 2.3, 2.0, 1.9 e-3 at n = 16, 32, 64, 128; D''/(log n)^2 = 0.10, 0.20, 0.48, 1.33 | **(V) fails with K_2 ~ n^2, as it must** |
| 2D Ising at K_c itself | D'' = -7.07 n^2 | (V) holds there: a test at K_c proves nothing |
| 2D SU(2), U(1) | n^4 D'' at the border 0.51, 6.1 (n = 16); sup over b <= 8 b*: 4.4, 78 | (V) holds, K_2 ~ n^{-4} |
| free photons | D'' = const/b^2, independent of n | (V) holds; the test never starts (D >= 32.98) |
| 4D free scalar | D''/n^4 -> 1.24e-7 | (V) fails, as it must |
| I <= 1/100 test, 2D Ising, square tori n = 4, 6, 8, 10 | I' = 0.266, 0.321, 0.391, 0.463: linear in n | bound C log n fails, as it must |
| I <= 1/100 test, 2D SU(2) | n^2 I' = 0.0924 at n = 8, 16 | holds |
| log(1+t) <= I | Ising strips, 18 cases, both sides of K_c; ordered phase 0.674 <= 0.691 (limit log 2 on both sides); 2D SU(2) | holds |
Planted wrong statements, all caught: (V) for 2D Ising in the window; the block inequality; log(1+t) <= I/2; I' <= C log n for 2D Ising. The first version of the first test compared n = 8 with n = 64 and missed the error (small-lattice value at n = 8); it was corrected.

**EVIDENCE only, 4D SU(2) Monte Carlo** (one seed, errors from 50 bins; plaquette on 8^4 at b = 2.3: 0.6023). D' = 16<S>_n - <S>_2n and D'' = 16 Var_n - Var_2n:
| b | n=2: D', D'' | n=3: D', D'' | n=4: D', D'' |
|---|---|---|---|
| 1.6 | 45.8(3), 151(3) | 2.0(7), 7(23) | 0.3(1.6), -36(94) |
| 1.9 | 91.5(4), 83(3) | 26.2(1.0), 337(31) | -0.5(2.3), 16(143) |
| 2.1 | 85.7(4), -145(4) | 131.0(1.3), 603(40) | 35.8(2.9), 609(159) |
| 2.2 | 64.0(3), -257(4) | 149.5(1.3), -151(41) | 131.8(3.1), 1318(170) |
| 2.3 | 44.2(3), -145(3) | 106.2(1.1), -675(38) | 173.5(2.9), -462(186) |
| 2.4 | 34.1(3), -66(2) | 60.2(8), -265(24) | 106.9(2.1), -714(126) |
The largest D' on this grid is 91, 150, 174; the largest D'' is 151, 603, 1318 and still grows. The peaks lie ABOVE the border b*(n): D is of order 10 there, not small. At the border itself D'' is below the errors. The sizes are too small to separate log n from a power. The table decides nothing about (V).

## 7. The single missing estimate

**(M), OPEN, SU(2), d = 4, Wilson action.** For every B there is C(B) such that for all b <= B and dyadic n with b_I(n/(A log n)) < b <= b_I(n), b_I(n) = first b with I_b(n) = 1/100, on average over b in windows of length c/log n:
      **Cov_{b, n x (2n)^3}( H, i ) <= C(B) log n**      (equivalently chi_n(b) - chi_2n(b) <= C(B) (log n)^2/n^4).
In words: at the size where the box test is just passing, the action of half the torus and the information shared by its two cuts are correlated by at most C log n, although H alone fluctuates by order n^{3/2} (surface, 3.1).
By Theorem 3(e) it is not only sufficient but equivalent to the lattice gap at every b. By Theorem 4 its proof must distinguish P = 1 from large P; by section 5 it must use the dimension of the action.
Difference to (V): one torus, first order, no cancellation between two boxes; the surface enters only through its correlation with i. Difference to (E): no eigenfunctions, no zero modes, a plain covariance of two functions of two slices.

Next attacks, in order:
1. For b >= B large: split H = (function of the block-averaged field at scale n) + rest. The rest is conditionally independent of i up to exponentially small terms if i depends on the averaged field only. Then (M) is the statement that the renormalised action at scale n has O(1) response, i.e. one
   last integral. The text's small-field expansion should give it at small effective coupling; at coupling of order 1 it is open.
2. Compact range b <= B: (M) is a finite statement there (one n with I <= 1/100). Find the least n for which I_b(n) <= 1/100 at b = 2.2 to 2.4; a rigorous numerical proof of I <= 1/100 is far out of reach by direct integration, so look for an upper bound of I by a trial product law:
   log(1+t) <= KL(nu~ x nu~ || J) for every trial nu~ (from (a), I(product) = 0).
3. Replace the start at b = 0: Theorem 4 says the path through b is an accident of the action. Choose a path of actions for SU(2) along which (M) is easiest, with the same weak-coupling end.

## 8. Self-review
- Withdrawn on the way: "the free scalar border at n = 4, 8" (outside the scaling range, only n >= 16 is used); the test at K_c (moved to the window, coordinator and FLOW referee1); the planted test with n = 8 (it missed).
- First points for a referee: Theorem 3(a) identity and the direction of the relative-entropy inequality; 3(c), the bound of nu and the constant 72; 3(e), that the starting point uses (b) at size n_{k-j} on ALL b below it; Theorem 1 (i)=>(ii) near b = 0 and at the right end.
- Theorem 3 uses T >= 0 with a positive kernel. At theta = pi J is not a probability law and nothing here applies, as it should be.
- Theorem 4 depends on the generality of a quoted theorem (see its caution). Theorems 1 to 3 do not use it.
- The dimension count in 1 and at the end of 3 is MODEL. No literature search on 3.3 was made: variational bounds of this type (Markov or Bethe approximation) are classical, and (a) may be known.
Files: check_variance.py/.log (51 s, 7 sections), su2mc.c/.log, tab.py, su2mc_table.log. No jobs running, nothing committed.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)
Referee 1: no error in Theorem 3 (a)-(f), Theorems 1 and 2 with the exact window, 3.1, 3.2, or the proved part of section 5. So **mutual information <= 1/100 between two opposite slices of ONE torus n x (2n)^3 forces the gap.** Corrections:
1. "(V) is equivalent to the gap at every coupling" is proved only when "gap" means that the box test passes, sense (i). (V) => (i) => spectral gap is proved; spectral gap => (i) is not.
2. Theorem 4: delete (E) of FLOW from the list of statements that give (i); it gives only the spectral gap. The quoted theorem's trace is unnormalised and the coupling match is b -> 2b/P; the filter survives. Its source only sketches U(1), d = 3.
3. Theorem 3 (a): assume KL(J~||J) finite; (f) needs one Jensen step; 27 can replace 72.
4. "The bootstrap does not close" refers to the inputs listed there only. "One input: dimension 4" is MODEL and incomplete: first-order transitions must be excluded too.
