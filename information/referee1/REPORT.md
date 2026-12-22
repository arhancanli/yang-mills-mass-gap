# Referee 1 on INFORMATION.md

22 Dec 2026. Internal referee, not an outside mathematician. Read: INFORMATION.md in full with its script and log; TARGET.md 2.1 and 1.3, VARIANCE.md, UNEQUAL.md, TWO_CUTOFFS.md with their revisions; EXPERT_SUMMARY.md; CORE.md 2.3.
Not available to me: the text of 15 Nov 2026 itself. Everything said here about that text is taken from the documents above.
Own program: ref_information.py, log ref_information.log (3 s; 33 checks, 13 of them planted wrong statements, all caught). Floating point, not proofs.

## 1. Verdict

**No error in the proofs of Theorems 1, 2, 3, 4, 5. The one-torus test of order 1/2 stands:** total variation at most 1/200 between the joint law of two opposite slices of n x (2n)^3 and the product of the marginals forces the gap.
What is wrong is in the sentences that say "equivalent to the gap", in one sentence of Theorem 2(a), and in the unqualified remark on couplings. None of these is used to derive the test.

| # | Where | Problem | Repair |
|---|---|---|---|
| 1 | **Theorem 6; verdict 4 "IS the gap (equal to (*))"; verdict 5** | FIRST UNJUSTIFIED STEP. "Only if" starts from g <= n^(-p), that is, from the box test having passed. From a uniform spectral gap this is not proved: t counts levels, l_2 does not. VARIANCE Revision 1, item 1, already made this correction; it was not carried over | write "for every B some box passes the test on all of [0,B]" in place of "the lattice gap holds at every b". That statement implies the spectral gap; the converse is open |
| 2 | **Section 6, (K) "EQUIVALENT to the length bound asked for in Theorem 7"** | true if the length bound is meant as in Corollary B of TWO_CUTOFFS (a bound on D or on t with a polynomial prefactor). Not proved if it means a correlation length or a spectral gap, which is how EXPERT_SUMMARY words it. Then only (K) => bound is proved | section 5 below |
| 3 | **Verdict 5 and 6(ii): "any coupling of two fields bounds it from above"** | false without saying which fields. Two counterexamples in section 6 | section 6 below |
| 4 | Theorem 2(a): "the best J~ for it is M" | M does not have the marginal nu~, so it is not among the laws considered. For a fixed marginal nu~ the least value is H(nu~) + 2 min KL(.\|\|M) over laws with that marginal, in general above H(nu~) | "M is a trial law with H(marg M) <= I(M) + KL(M\|\|J) <= H(nu~)". Proof in section 3. The conclusion (infimum over pair laws = infimum over q) is right |
| 5 | (K): "at one sufficiently large b ... one admissible n" | b must lie on the trajectory of schedule S* that ends at beta-bar; an arbitrary large b does not help. The range of M is missing | (K') in section 5. **There the uniformity over the window can be dropped** |
| 6 | Section 6: "Sections 2 to 5 show that no choice of trial law, block variable or contraction constant supplies it" | too strong. They show that these inequalities lose at most constants, not that no trial law can work: a trial q with a proof of H(q) <= 0.011 would force the gap | "do not supply it by themselves" |
| 7 | Section 4, last table row: "information decreases under each block step (data processing)" | true for block variables that are functions of the fine slab. The slabs A_(m-1) here are wider than A_m, and the author's own log has I_block = 0.0051 (one block layer) against I_fine = 0.0008. Only I_fine <= I_block + 2 e_1 + e_2 is proved | say so |
| 8 | Theorem 4, "up to R -> R - O(log R) EQUIVALENT" | also up to constants: beta_0 <= 1/200 through (b) needs tau <= 2.7e-6, i.e. 7 further doublings after beta = 1/200 | add |
| 9 | Theorem 4(a) | order of kernels: q = nu_0 G_1 G_2 ... G_N | wording |
| 10 | Section 7: "its referee is not back" | outdated; VARIANCE Theorem 3 was certified in its Revision 1 | delete |
| 11 | Published files | the author's log prints local directory names in three warning lines and in its last line | remove before publishing |

## 2. Theorem 1: certified

- Density: K = T^(n/2) has a continuous kernel, strictly positive for the Wilson action, on the compact space of all spatial links of a slice; T >= 0 and trace class. After integrating every other link the law of slices 0 and n/2 has density K(x,y)^2/Z, Z = Tr T^n.
  No restriction to gauge-invariant functions is needed: K is the kernel on all spatial links and the vacuum is a positive invariant function.
- (a) BC = <sqrt q, K sqrt q>/sqrt Z <= lambda_1^(n/2)/(lambda_1^(n/2) (1+t)^(1/2)). Only the norm of K and K(x,y) >= 0 are used. Also valid for q x q'.
- (b) nu >= psi^2/(1+t), and K >= 0 as an operator, give BC >= (1+t)^(-3/2). Jensen gives H(nu) <= I. **The constant 3 is optimal:** T = 1 plus N levels with l_i^n = tau, all in disjoint places, t = N tau fixed, tau -> 0, gives H(nu)/log(1+t) -> 3 (2.997 at tau = 1e-6, t = 1; also for t = 0.01).
- (c) 1 - BC <= TV <= (1 - BC^2)^(1/2). TV <= 1/200 gives 1+t <= (200/199)^2, t <= 0.010076, 90 t <= 0.907.
- Circumference: t in Theorem 1 is taken at the FULL circumference n, the slices are at distance n/2, K = T^(n/2). TARGET 2.1 needs t(L;(2L)^3) with L the time side: the same box, L = n. The confusion with n/2 is a false statement (caught).
- TARGET 2.1: with one side, 2F(1,4) - F(2,4) = 4h(1;2) - 4h(2;1) + 2h(4;1) - h(4;2) <= 4h(1;2) rechecked. From s = 1/90 the best constants of the three sides are 0.02261, 0.04687, 0.10158, squared 0.01032 <= 1/90. Gap >= log(1/0.907)/n = 0.097/n on all slices (2^(k+1) n)^3.
  VARIANCE Theorem 3 is not needed for this conclusion.

## 3. Theorem 2 and the condition 0.011: certified, with item 4

- Identity KL(R||P) + KL(R||Q) = 2 KL(R||M) - 2 log BC(P,Q): correct, for finite KL(J~||J).
- Repair of item 4. At R = M the identity gives KL(M||nu~ x nu~) + KL(M||J) = H(nu~), and I(M) <= KL(M||nu~ x nu~). With the theorem applied to M: H(marg M) <= I(M) + KL(M||J) <= H(nu~). The marginal of M is proportional to sqrt(nu~) K sqrt(nu~). QED
- (2.1): s_A(a+n)/s_A(a) = lambda_1^n sum p_i l_i^n. Loss bounds, monotonicity in a, and the case T hermitian with n, a even: correct. With odd exponents and T not positive it fails (caught).
- 0.011: exp(0.011) - 1 = 0.011061 < 1/90 = 0.011111. Correct. In F(n) + F^(b')(a+1) - F^(b')(a+n+1) the modified layer adds one step to the circumference, as written; b' = b, a = n-1 is the two-tori number.
- (c) factor 2: correct. (d) fidelity >= 0.9938, so "exceeds 0.993" is correct. "The best form in free energies" is an opinion, not proved.

## 4. Theorems 3 and 4: certified

**Theorem 3.** rho_N(j) = Z(jL,wL)/Z(L,wL)^j has the same slice wL above and below, so lambda_1 cancels and -(1/j) log rho_N(j) = g_N - (1/j) log(1 + t_N(jR_0)). The boxes (j,w), (1,w) are exactly those of Theorem V, which gives, for each fixed j, convergence uniform on I to a positive continuous limit. Positivity on the compact I bounds c_(2,N).
Then |g_N - g_N'| <= |c_(j,N) - c_(j,N')| + 4 sup c_2/j. No uniformity in j is needed and R_adm* does not depend on j. L is even because L_m is odd and 4 divides R_0. The two-sided bound for Theta follows. Relative to the construction, to ML1, and to the repairs R1, R2 of UNEQUAL.
If Theta(R_0;(2,2,2);b) < log(1+1/90) on the window, then t_N < 1/90 for all large N on the window, so the gap follows for all later periods: correct.
Shannon part: I = sum log coth(omega n/2) <= 2 log(1+t) for free fields is correct. "It follows from (FL)" is NOT certified: the chain rule with 2 e_1 + e_2 is correct (I derived it again), and KL <= sup|log ratio| x L^1 is correct, but the density bound exp(+-C b_m (R/a_m)^4) for the conditional laws needs upper and lower bounds of the block kernel that the document only names in brackets.

**(FL), exact form.** Fixed N, bare coupling, R > 4 h_0. For every m = 1..N there are kernels G_m, G'_m (they may depend on N, m, R, the coupling), G_m reading Y^(m-1) only on A_(m-1), G'_m only on A'_(m-1), such that the average over the torus law of Y^(m-1) of the total variation distance between the joint conditional law of Y^m on A_m and A'_m
given ALL of Y^(m-1), and the product G_m x G'_m, is at most eps_m. It contains two facts at once: each slab forgets the far block field, and the two slabs are independent given the block field.
**(a) follows:** averaging over Y^(m-1) (convexity), contraction under kernels, triangle inequality, Theorem 1(a),(c) with q. Translation is not even needed, since Theorem 1(a) holds for q x q'. The result is a gap at that N and that coupling; for the continuum the bound on beta_0 + sum eps_m must hold for all large N and on the window.
**(b) follows:** the density relative to the vacuum slabs is rho(x_+,y_-) rho(y_+,x_-)/(1+t); the norm of g in L^2(psi^2 x psi^2) is t(R-4h)^(1/2). The two pairs are not independent of each other (x_- and x_+ belong to one slab), but Cauchy-Schwarz is enough: TV <= sqrt tau + tau. Factor 3 for own marginals. tau must be taken at circumference R - 4h, not R (caught).
Checked on 200 rings of 8 slices with 4 blocks and eps computed exactly; a block map blind to a nearly ordered spin gives log(1+t) = 0.546 with beta_0 near 0, so (FL) cannot be dropped, as the document says.
(FL) is a hypothesis. Whether the text can supply it I could not check.

## 5. The missing estimate (K)

*Direction (K) => gap: correct.* beta <= 1/200 => t(n;(2n)^3) <= 0.01008 => after k doublings all shapes needed for D at side M = 2^k n a_K are small => Theorem A of TWO_CUTOFFS at this one K => (*). Theorem A and the proof of Corollary B are used, not its statement (which asks for all b).
*Direction bound => (K): correct for the D-form.* D >= P >= log(1+t), so D <= 8e-6 at side n gives beta <= (3 log(1+t))^(1/2) <= 1/200. With D <= C (1+b)^p n^p exp(-n/X) this happens at n = X(b) times a power of b. From a spectral gap alone it does not follow.

**The window is automatic. PROVED, relative to B_PROOF P1/P2 (h -> b_K(M;h) Lipschitz with constant below 1.5, uniformly in K).** The slope of g_n = log(1+t) is 48 n^4 times a difference of two means of s_p in [-1,1], so |g_n'| <= 96 n^4. The bare couplings of the window lie within 1.5 eps(M) of b_K(M;beta-bar), and eps(M) <= C e^(-c M).
With n <= M/a_K the change of g_n over the window is <= 144 C M^4 a_K^(-4) e^(-c M), which tends to 0 when M >= C' s_K, C' large. The test leaves room: 2 log(200/199) = 0.01003 against log(1+1/90) = 0.01105. QED
So the missing estimate can be stated at ONE coupling:

**(K').** There are K >= K_1 and M in 4B*N with M >= C' s_K and C M^4 a_K^D <= 2^(-15), D < 2, and k >= 8 with 2^(k+1) dividing M, such that beta_b(n) <= 1/200 for n = M/(2^k a_K) at the single coupling b = b_K(M;beta-bar), schedule S*.

Here n <= e^(sigma b) with sigma < 4.03 is allowed because b_K = b_1 s_K (1+o(1)) and 3/2 x 3 pi^2/11 = 4.0376. As 1/a_K is odd, admissible n are even multiples of B/a_K. "Sufficiently large" is not explicit (K_1, C, C').

## 6. Which two fields may be coupled

Correct statements. Let P_x be the law of slice n/2 of the torus field conditioned on slice 0 = x (a bridge that starts and ends at x). For x, x' independent from nu:
   beta <= E TV(P_x, P_x') <= 2 beta.
So the two fields are **two torus fields on n x (2n)^3 with slice 0 fixed to independent x, x', each having its own conditional law for given (x,x')**; then beta <= P(slices n/2 differ). This is what the paragraph "Equivalently in words" says, with 199/200 and 99/100 correct. Another correct version: two torus fields U, U' with slice 0 of U independent of slice n/2 of U'.
Wrong versions (both caught):
- Two torus fields coupled so that only their slices 0 are independent. Signs with correlation 0.4: independent U_0, U'_0 and a COMMON end slice exist with both pairs having the right law; P(differ) = 0, beta = 0.2.
- Two vacuum chains (infinite cylinder) from independent starts. They bound the mixing of the vacuum, not the torus test: with many weak levels in places the vacuum does not visit, P(differ) is near 0 and t is of order 1. The numerical couplings of section 6 (Ising cylinders) are of this kind, so they say nothing direct about beta_b(n) in (K).

## 7. Theorems 5 and 6

Theorem 5 (a)-(d) correct. l_2^n <= 1/90 does not imply t <= 1/90 (caught).
Theorem 6: formula and count 48 n^4 correct (checked in 2D Ising to 1e-6). "If": correct; 90 (e^0.01 - 1) = 0.9045, start b_g > 0 because T has rank 1 at b = 0, the chain k -> k + log_2 k + A diverges. "Only if": correct from the box test, with (log lambda_1)'' <= C n^7 and h = n^(-p/2), p > 16. See item 1 for the name.

## 8. Must-fail values

| Case | Document | Here |
|---|---|---|
| free photons, n = 8, 16, 32 | 1.10, 1.01, 0.99 | 1.1015, 1.0114, 0.9912; continuum 0.9847 |
| critical 2D Ising | 0.5816 | 0.6277, 0.6072, 0.5953, 0.5897 at n = 2..5 by direct diagonalisation; conformal torus formula 0.5816 |
| critical 4D Ising | t > 1/90 at every n | follows from TARGET 2.1 and 1.3 with the quoted facts; no numerics |
| theta = pi | t > 1/90 | logic correct (n even, T hermitian, Z not 0). 2D U(1): log(1+t) >= log 2 at both couplings tried; T has negative eigenvalues, so Theorem 1 does not apply and (2.1) does |
| patterned action | t >= 0.19 in directions 1, 2 | CORE proves r >= 0.193 on cubes; on n x (2n)^3 it is not written out. One tube, b = 12, n = 2, width 4: t >= 0.99 (coarse quadrature). Directions 3, 4: rank 1, correct |
| gluon numbers | 37.5; 0.043; 0.66; 1/728 | 36.90 in the continuum; 0.0432; 0.658; 1/727 |
| passing sizes 2D SU(2), U(1), 4D scalar | 1.22, 2.28 sqrt b; 7.0/M | 1.224, 2.276 sqrt b; 7.04/M |

## 9. Not covered

The 15 Nov text; ML1, P1, B1, B2, Theorem V and Theorem A beyond their use here; whether (FL) can be proved; MODEL statements; the author's sections F and G numerics beyond reading them. My first run reported one failure in Theorem 1(c); it was the square root of a rounding error -1e-16 at t = 0 and disappears when log(1+t) is cut at 0.
Nothing here is evidence for or against (K).
