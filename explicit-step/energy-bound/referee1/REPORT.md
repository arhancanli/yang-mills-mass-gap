# Referee report 1 on ENERGY.md (22 Dec 2026)

Internal AI referee, adversarial reading, three own programs: theorem_a_b.py (1 min), matrix_m.py (1 to 2 min), rows.py (15 s), each with its .log and planted errors; all end with RESULT OK. Nothing here is a statement about a mass gap.

## 1. Verdict

**First false step: the corollary in section 2 on the stage-2 cells.** The exponent 48 is a miscount; Theorem A gives 72. The certified numbers 475, 209, 105 fall; with 72 the same bound is empty there (b h < 108). Correct: **665, 293, 147**.
**Theorems A, B (after R2, R3) and C, all eight certified rows of Theorem C, and the step-0 numbers 6980 and 1745 are correct.** The domination lemma as printed does not cover its own use for nu > 0; a two-line repair is given (R2). Inequality (D) is not the exact missing piece: it says nothing about block plaquettes near -1 (R4).

| Item | Verdict |
|---|---|
| Theorem A | correct; the quoted Bessel property has a three-line proof (R7) |
| Corollary, stage-2 cells | **false count**, R1 |
| Domination lemma | true as stated, but its hypothesis fails for a lowered coupling; R2 |
| Theorem B | correct after R2; the printed range of B_g is too large (R3) |
| Lemma 1, matrix M | correct; recomputed by a second program |
| Theorem C, eight certified rows (five single, three for sets) | confirmed with my own M and parameters; three unstated points (R5) |
| Free theory, U(1), 2D SU(2), Theorem D | correct |
| "log b steps" | needs a different cut from the one printed; R6 |
| (D) "one inequality is missing" | insufficient as stated; R4 |

## 2. Errors and gaps, in order of weight

**E1. The exponent 48 (section 2, corollary; section 0, item 2; certificate.py, three lines).** G_c = S_4(c) + (1/2) sum over 8 faces of S_3(f) contains 24 class-4 plaquettes with weight 1 and 8 x 12 = 96 class-3 plaquettes with weight 1/2. With f(nu) = log zeta(b-nu)/zeta(b), convex and f(0) = 0, Theorem A gives 24 f(nu) + 96 f(nu)/2 = **72 f(nu)** per cell. The 24 class-4 plaquettes were left out. The count is confirmed on a 4^4 lattice (24, 48, 24 plaquettes of classes 2, 3, 4 per cell) and by STAGE2.md itself (mean of G_c = 54/b = 72 x 0.75/b). Since the bound is 1 for b h <= 1.5 x 72 = 108, it is empty at all three printed couplings. I do not claim that the probability is above 0.004 there, only that nothing proves the bound.

**E2. Domination lemma against its use.** The lemma asks for 0 <= N_t <= C_t K *pointwise*. In Theorem B links with nu_p > 0 have N = K_(b-nu), and pointwise the best constant is e^(2 nu), not zeta(b-nu)/zeta(b) (b = 10, nu = 5: 22026 against 2.70). The constant used is an *operator* bound. Operator and pointwise bounds do not combine in arbitrary order; here they do, operator first. See R2. Theorem B and Theorem C keep their constants.

**E3. (D) cannot give the tail.** It bounds exponential moments of Vec V_c. A block plaquette with angle close to pi has |Vec V_c| close to 0; a law concentrated at V_c = -1 satisfies (D) with C = 1 and has P(angle >= th) = 1. In Theorem C this case is excluded by the second inequality of Lemma 1 (angle <= sum a_p angle_p < 1.5), which is not available for large j because sum a_p grows with L.

**E4. Number of steps.** The displayed form contains 1 - C_j th. For fixed th it is empty as soon as C_j th >= 1, however large b is, so this form covers about log(1/th) steps, not log b. A count of order log(b th) follows only if the quadratic term is bounded by the cut c_p <= d instead of being put into the exponent. R6.

**E5. Smaller points.** (a) Theorem B: B_g < b/S_g must be B_g < (b - nu)/S_g; otherwise the right side is not defined. (b) Theorem C: the values of d are not in the text; without the bound angle < 1.5 the step from angle >= th to |Vec V| >= sin th is missing. (c) The bound for the angle of a block plaquette used by the program (factor (1 + pv^2/20)/cos^2) is nowhere in the text. With the simple estimate chord <= angle the factor is 0.15 per cent too small in one row (sets, th = 0.25, d = 0.164); with mean chord <= 2 sin(mean angle/2) it is sufficient in all eight rows (smallest quotient 1.000007). My own M uses a factor that needs no such care and all rows pass.

## 3. Priority 1: domination lemma and Theorem B, step by step

1. *One time step.* After integrating the links in direction e the step is K P; insertions depending on the vector parts and on midpoints carried by the time links become kernels in U, U'. Correct, including plaquettes of the slice in A_t^2.
2. *Fixed h and g.* The operator is M_r (tensor product of e^(b''-(b-nu)) K_(b'') R_u) M_r with R_u a translation. R_u commutes with K_(b''), so |<f, K g>| <= <f, N f>^(1/2) <g, N g>^(1/2), N = M_r (tensor product of e^(b''-(b-nu)) K_(b'')) M_r. N depends on h only through |h| because the frames are rotations. Correct. It is not gauge invariant yet.
3. *Average.* The condition survives averaging (Cauchy-Schwarz for the average). After both averages, over g with Haar measure and over h with a rotation-invariant law, K_t and N_t commute with P. Only then may Hoelder with P be used; one average alone is not enough. The text says this for h only.
4. *From the condition to Schatten norms.* K_t = N^(1/2) W N^(1/2) with |W| <= 1, and W commutes with P. The product becomes 2n factors with norms Tr(P (N_t A^2)^n)^(1/2n). Correct for every n >= 1, so for every finite time extent; side 2 or 1 and odd sides make no difference.
5. *Raising b.* k_(b') <= k_b pointwise, all other kernels and the kernel of P non-negative: correct, cost 1.
6. *(b), (c).* G = J(2 kappa cos(phi/2))/J(2 kappa), c(x) = 1 - 4 I_2(x)/(x I_1(x)) = I_3(x)/I_1(x): proved and checked by quadrature and sampling. The mean along a path is the product of the c's only if no link occurs twice in the path and the g_i are independent; true for the paths used. Jensen has the right direction (lower bound for the insertion on the left).
7. *Several groups in one time step, disjoint cells.* Needed and true: the links l of different groups in one step are different; frame links may be shared (one g_i). Independent Gaussians h_g then factorise.
8. *One frame for several time steps, infinite time extent:* correct (operator norms; the top eigenvector on the full space is positive, hence gauge invariant).
Tests: 300 random matrix systems for the lemma (equality reached to 1e-14; constants reduced by 0.1 per cent refused); Theorem B on the uncoupled slice, b = 2000: 2.031 against 2.152, and refused with S replaced by 0.9 S; Monte Carlo on 2^3 and 2^4.

## 4. Priority 2: Theorem A

The ratio of multipliers is I_r(x) b/(I_r(b) x), largest at r = 1 (R7). B_t is a function of the Laplacians on the links, so it commutes with P and with K. Hoelder: Tr(P prod B_t G_t) = Tr prod (B_t P G_t). G_t is trace class. The induction works because the factors left after each step contain none of the directions used, and every plaquette contains one of any d - 1 directions. No parity or reflection is used.
Tests: exact spin sums on the 2D torus with 400 random sets of couplings (quotient up to 1.000000000000, 1 per cent less refused); exact traces for the binary tetrahedral group on 3D tori 1 x 1 x 1, 2, 3 with random couplings on all plaquettes of all orientations; Monte Carlo for one plaquette and for the six faces of a cube on 2^3 and 2^4.
*Prior art.* Bounds of the generating function of plaquette fields, uniform in volume, spacing and coupling, are in P. A. Faria da Veiga and M. O'Carroll, arXiv:2005.00899 and 2205.07376 (gauge group U(N), periodic boundary conditions, multi-reflection method; search results describe the bound in 2005.00899 as a product of single-plaquette partition functions). I saw abstract and search summaries only. The Hoelder argument with the transfer matrix is standard since Froehlich, Israel, Lieb, Simon. I found no paper with exactly Theorem A (every torus, constant exactly zeta(b-nu)/zeta(b)), but I would not call it new.

## 5. Priority 3: Lemma 1 and Theorem C

*Derivation.* h_V = Ad(..) h_3^(1/2) Ad(..) h_2 h_1^(1/2) and both remainder formulas re-derived; both are correct (a/16 is enough where a/15 is printed). "Late" frames: groups are never mixed by the in-plane sub-steps once n and k are blocked, so common frames drop out; correct. Base points of the groups and the comb: consistent.
*Matrix M.* Second program, top-down recursion without a box (the 148 plaquettes come out as the support), same comb. At d = 0.08:
| plane | 01 | 02 | 03 | 12 | 13 | 23 |
|---|---|---|---|---|---|---|
| sum of M, document | 66.75 | 63.02 | 46.81 | 58.06 | 41.87 | 29.05 |
| sum of M, referee (slightly sharper constants) | 65.85 | 61.98 | 45.59 | 57.08 | 40.72 | 27.97 |
Every entry of my M is at most the document's (quotients 0.81 to 0.9999); weights, frame links and sum a_p agree.
*Exact fields.* Every intermediate inequality of the recursion (angles, frame deviations, remainder of Vec h) on 1200 fields per plane: largest quotients 1.000 (equality with one non-trivial pin), 1.000, 0.991; final inequality 0.24. The ascent on the final quotient was weak (0.01) and proves nothing.
*Rows.* With my M and my own parameters, in ball arithmetic:
| th | 0.01 | 0.03 | 0.06 | 0.12 | 0.25 | 0.06 sets | 0.12 sets | 0.25 sets |
|---|---|---|---|---|---|---|---|---|
| b | 390000 | 54500 | 17700 | 6400 | 2400 | 80000 | 29000 | 9500 |
| q | 3.72e-4 | 3.59e-4 | 3.22e-4 | 2.85e-4 | 7.7e-5 | 1.34e-50 | 1.34e-50 | 1.34e-50 |
b = 14000 at 0.06 refused.
*Sets.* The alternatives per cell, their product, the 4 tilings by parity and the 6 orientations are correct: q^(|Y|/24). Sides: a class with plane (e,m) needs sides divisible by 4 in e and m and even in the other two; all six orientations together need all four sides divisible by 4, as stated.

## 6. Priorities 4 and 5

Step 0: b = 6980 and 1745 confirmed (25 x 3.81e-4, 25 x 3.84e-4), also 251000, 27900, 404. Stage-2 cells: E1.
U(1), Villain: the shift, the positivity of the Fourier coefficients, the cube argument (six fluxes below pi/3), sum w^2 <= 4 and the count 48 x 16^j are correct; sigma_j^2 checked for j = 1 to 6; j <= b/41 gives 96 e^(-0.069 b); the example holds for j = 2 to 100 and fails at j = 1, as stated. The remark on the Wilson action (sum of w sin F, all j and b) is correct.
2D SU(2): correct; P(angle >= 0.25) at b = 400 is 0.000, 0.100, 0.664, 0.938 for j = 0 to 3.
Theorem D: correct. (D): E3.

## 7. Replacement texts

**R1.** Section 2, corollary: "*Corollary (STAGE2.md, Theorem D).* G_c contains 24 class-4 plaquettes with weight 1 and 96 class-3 plaquettes with weight 1/2 (each lies in two cells). log zeta(b-nu) is convex in nu, so P(G_c > h on Y) <= [min e^(-nu h) (zeta(b-nu)/zeta(b))^72]^|Y| <= 0.004^|Y| for b >= 665, 293, 147 at h = 0.22, 1/2, 1 (CERTIFIED). STAGE2.md had 889, 391, 196. The bound is empty for b h <= 108."
Section 0, item 2: "stage-2 cells h = 0.22 from **b = 665** (STAGE2: 889)". Section 8, first row: "b = 600 for 665" in place of "b = 420 for 475".
certificate.py: in the loop over h use (Q(22,100), 665, 889), (Q(1,2), 293, 391), (Q(1), 147, 196) with best_lam(b, A(h), 72) and exponent 72; planted line with b = 600 and 72.

**R2.** Section 3: "**Domination lemma. PROVED.** Let K_t, N_t, N'_t commute with P, |<f, K_t g>| <= <f, N_t f>^(1/2) <g, N_t g>^(1/2), 0 <= N_t <= N'_t *as operators*, and let the kernel of N'_t satisfy 0 <= N'_t <= C_t K *pointwise*. Then the insertion of all K_t costs at most prod C_t.
Proof. K_t = N_t^(1/2) W_t N_t^(1/2) with |W_t| <= 1, W_t commuting with P. Hoelder with 2n factors A_(t-1) N_t^(1/2) and N_t^(1/2) A_t gives Tr(P (A N_t A)^n)^(1/2n) twice. For 0 <= X <= Y one has Tr X^n <= Tr Y^n, so N_t may be replaced by N'_t; then Tr(P (N'_t A^2)^n) <= C_t^n Tr(P (K A^2)^n) because all kernels are non-negative. QED
*Use.* For fixed h and g, N = M_r (tensor product over links of e^(b''-(b-nu)) K_(b'')) M_r. On links with b'' < b replace K_(b'') by [zeta(b'')/zeta(b)] K_b (operator inequality; it survives the tensor product with positive operators and the factors M_r on both sides); on links with b'' >= b keep K_(b''). Average over g (Haar) and h (rotation invariant): the averages of K and N commute with P, the condition survives by Cauchy-Schwarz, and the kernel of N' is at most the mean of prod e^(h_l^2/(2(b-nu_l))) zeta(b-nu_l)/zeta(b) times prod G_i times K."
Delete the sentence in brackets "(Lowering it costs zeta(b-nu)/zeta(b).)" or add "as an operator inequality, not pointwise".
Proof of Theorem B, first sentence: "Average over the frames g_i and over Gaussian h, one for each group; both averages together make the operators of each time step gauge invariant. Links l of different groups in one time step are different, no path contains a link twice; frame links may be shared."

**R3.** Theorem B: "0 <= B_g < (b - nu)/S_g" in place of "0 <= B_g < b/S_g", nu = max of nu_p on the group.

**R4.** Section 6: "**Missing: two statements.** (D) as printed, and (D') a bound, uniform in j, for block plaquettes far from 1: P(angle V_c >= pi/2 on Y) <= eps^|Y|. (D) alone does not see them, because Vec V = 0 at V = -1. One inequality would do if Vec V_c is replaced in (D) by 2 Vec(V_c^(1/2)), whose length 2 sin(angle/2) increases with the angle on all of [0, pi]." In section 0, item 5, and in the title line of section 6 replace "one inequality" accordingly.

**R5.** Lemma 1, add: "*Angles.* In the plane: angle h_V <= a_2 + (a_1 + a_3)/2. Across: |cos t_1 cos t_2 h_V - cos t_3 cos t_4| <= mean of |h - 1| over the copies + (p_1 p_2 + p_3 p_4)/4, and the left side is at least cos^2(t_max) 2 sin(angle h_V/2). With mean |h - 1| <= 2 sin(mean angle/2) this gives angle h_V <= (1 + pv^2/20)/cos^2(t_max) [mean angle + (2 t_max/8) sum of the four pin angles], pv = 1.1 max(2 t_max, mean angle) (checked on a grid for every use)."
Theorem C, add after the formula: "d = 6.3/sqrt(b) in the first table and 16/sqrt(b) for sets; M depends on d." Proof, first sentence: "On the event with all c_p <= d Lemma 1 gives angle V_c <= sum a_p angle_p < 1.5, so angle V_c >= th implies |Vec V_c| >= sin th, and sin th <= ...".

**R6.** Section 4, *Larger j*: "The recursion works for every fixed j. With the quadratic term in the exponent, as in Theorem C, it gives the factor 1 - C_j th, which is empty for C_j th >= 1 whatever b is. For more steps bound the term by the cut: on c_p <= d it is at most m_j d^2, m_j = sum of the entries of M_j, and P <= C_j (b th^2)^(m) e^(-(b (sin th - m_j d^2)^2/(2 sigma_j^2))(1 - C_j/sqrt b)) + 24 x 16^j x (bound of Theorem A for c_p > d). Constants not computed; if m_j and C_j grow like powers of 2^j (ESTIMATE), this covers a number of steps of order log(b th)." Section 0, item 5: "works for a number of steps of order log(b th) (ESTIMATE)".

**R7.** Theorem A, replace QUOTED by: "v_r = x I_r'(x)/I_r(x) satisfies x v_r' = x^2 + r^2 - v_r^2, v_r(0) = r. For s > r, v_s > v_r near 0, and at a first zero of v_s - v_r > 0 one would have x (v_s - v_r)' = s^2 - r^2 > 0, impossible. So I_r'/I_r increases in r and I_r(x)/I_r(b) = exp(- integral from x to b of I_r'/I_r) decreases in r." Then Theorem A is PROVED without a quotation.

**R8.** Header or section 2, add: "Related: bounds of plaquette generating functions by the multi-reflection method, Faria da Veiga and O'Carroll, arXiv:2005.00899, 2205.07376 (abstracts seen)."

## 8. Not checked

The Monte Carlo figures on 4^4 and 8^4 of check.py were read, not repeated. The ESTIMATES of section 6 (b_j, true tail near 1100) were checked for arithmetic only. The use of the bounds inside KERNEL.md and STAGE2.md was checked for the counts (25 plaquettes, 72 weights), not beyond.
