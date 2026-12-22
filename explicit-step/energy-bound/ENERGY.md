# ENERGY: the probability of bad blocks after block steps, without a bulk error

Lane explicit-step/energy-bound, 22 Dec 2026. Continues ../kernel/KERNEL.md (with its Revision 1), section 7.1, items (R) and (E). Units: action b S, S = sum over plaquettes of (1 - Re U_p), b = 4/g^2, SU(2) = unit sphere. s_p = 1 - Re U_p, c_p = sqrt(2 s_p) = 2 sin(angle_p/2), zeta(x) = integral of e^(-x(1 - Re q)) dq.
PROVED = full argument here, **NOT REFEREED**. CERTIFIED = finite part in ball arithmetic (certificate.py). CHECKED = floating point (check.py). QUOTED, ESTIMATE, OPEN as marked. No novelty is claimed.
**No mass gap. For SU(2) in four dimensions the tail bound is proved with numbers after one complete step only; for every number of steps it is proved for U(1) (up to j = b/41), not for SU(2).**

## 0. Answers

1. **Reformulation (task 1): yes.** The block plaquette after j steps is a function of the fine links in a box of 2L x 2L x L x L sites, L = 2^j. The bad event can be treated in the original Wilson measure; no action after j steps, no block coupling and no splitting of b by orientation enters.
2. **No error per block in the bulk (task 2). PROVED (Theorem A):** in any dimension, on every torus and for every b, the plaquettes are bounded as if they were independent. The bulk constants cancel exactly, because numerator and denominator are traces of products of the same positive operators (the block partition function is the fine one, KERNEL.md, Proposition 2 (a), so nothing changes with j). The chessboard estimate is not needed. So requirement (E) is not an obstacle in the original measure.
   Gain at step 0: caps 0.06 and 0.12 from **b = 6980 and 1745** (KERNEL: 9100 and 2290), stage-2 cells h = 0.22 from **b = 475** (STAGE2: 889). All for arbitrary sets Y, with no loss from tilings.
3. **What is left for SU(2) is not the bulk but the non-commuting frames.** The linear part of the block flux satisfies a sharp Gaussian bound (Theorem B); the difference between it and the true block plaquette must be controlled.
4. **One explicit case (task 3). PROVED, numbers CERTIFIED (Theorem C):** 4D SU(2), one complete step, block side 2, all six orientations, torus with sides divisible by 4: P(angle of a block plaquette >= th) <= 4 x 10^(-4) for
   | th | 0.01 | 0.03 | 0.06 | 0.12 | 0.25 |
   |---|---|---|---|---|---|
   | b, after one step | 390000 | 54500 | **17700** | **6400** | 2400 |
   | b, fine plaquettes (Theorem A) | 251000 | 27900 | 6980 | 1745 | 404 |
   For sets: P(all of Y bad) <= 0.01^|Y| for every Y at (th, b) = (0.06, 80000), (0.12, 29000), (0.25, 9500); the factor 24 in the exponent (four tilings, six orientations) is included.
5. **Repetition:** U(1): uniform in j. SU(2), general j: OPEN; the explicit route here loses a power of L and works for about log(b) steps.
6. **Where it must fail (task 4):** section 6. Everything here holds for U(1) as well, so it is no source of a gap.

## 1. Intuition

- *Why the bulk cancels.* Fix a direction e and call it time. A bound on functions of the plaquettes containing e is an operator inequality for one time step, relative to the kinetic operator K itself, not to its largest eigenvalue. Relative bounds multiply without any reference to the ground-state energy.
- *Extremal case.* Two dimensions, free boundary: the plaquettes are independent and Theorem A is an equality.
- *Which hypothesis does the work.* K is a positive operator (all character coefficients of e^(b Re q) are positive), and its kernel is a positive function. The first gives Cauchy-Schwarz, the second lets us raise b on some links for free.
- *Why an averaged flux is better than one plaquette.* The weights of a block flux satisfy sum w^2 = sigma^2 = ((2L^2+1)/(3L^2))^2: 1, 0.5625, 0.473, ..., 4/9. The exponent b th^2/(2 sigma^2) improves with j.
- *Units.* b has no dimension in 4D. In 2D sum w^2 grows like 4^j, and the same bound becomes empty at 4^j of order b, as it must.
- *Limit.* The bound uses b, not a running coupling. It is therefore false for SU(2) if j is too large (section 6), and its proof has to break down before that: it does, at the frames.

## 2. Theorem A

k(q) = e^(-b(1 - Re q)). **Theorem A. PROVED (one property of Bessel functions QUOTED).** SU(2), dimension d >= 2, any torus with sides >= 2, b > 0, any numbers 0 <= nu_p < b, all orientations:
   **E exp(sum nu_p s_p) <= product over p of zeta(b - nu_p)/zeta(b).**
Hence for every set Y of plaquettes: P(s_p >= s_0 on Y) <= [min over nu of e^(-nu s_0) zeta(b-nu)/zeta(b)]^|Y|, about [(e x/1.5)^(3/2) e^(-x)]^|Y| with x = b s_0.
Proof. *One step.* Time direction e with n slices. K = convolution with k on the links of a slice, A_t^2 >= 0 the multiplication by e^(-b S) of the slice plaquettes times the factors e^(nu_p s_p) belonging to them, P = projection on gauge-invariant functions. The integral over the links in direction e gives E = Tr(P prod K_t A_t^2)/Z, Z = Tr(P prod K A^2), where K_t has kernel prod k(q) e^(nu_p s(q)), q = U_l^(-1) U_l'.
K_t is a convolution with a class function whose multiplier on spin (r-1)/2 is I_r(x)/x with x = b - nu_p, up to common factors. The ratio I_r(x)/I_r(b), x < b, decreases in r = 1, 2, ... (QUOTED: x I_r'(x)/I_r(x) increases in r). So 0 <= K_t <= C_t K as operators, C_t = prod zeta(b-nu_p)/zeta(b), and K_t = K^(1/2) B_t K^(1/2), 0 <= B_t <= C_t.
Hoelder for Schatten norms, everything commuting with P: Tr(P prod B_t G_t) <= prod C_t [Tr(P G_t^n)]^(1/n), G_t = K^(1/2) A_t^2 K^(1/2). And Tr(P G_t^n)/Z = E[the factors of slice t repeated in every slice].
*All orientations.* The remaining expectations contain only plaquettes without direction e, repeated in all n slices, with power 1/n. Apply the step again with the next direction. After d-1 directions nothing is left. QED
Only positivity of K is used: no reflection, no even sides, no quoted chessboard estimate.
*Check of the size:* log E exp(0.6 b x sum of 24 plaquettes) on 4^4: 13.5, 12.6, 12.4 at b = 40, 400, 4000; bound 33 (CHECKED). In four dimensions the true mean of b s_p is 0.75, the bound corresponds to 1.5. On the 2D torus bound and exact spin sum agree to 0.1 per cent at b = 4 (CHECKED).
*Corollary (STAGE2.md, Theorem D).* A class-3 plaquette counts 1/2 in each of two cells, and log zeta(b-nu) is convex, so P(G_c > h on Y) <= [min e^(-nu h) (zeta(b-nu)/zeta(b))^48]^|Y| <= 0.004^|Y| for b >= 475, 209, 105 at h = 0.22, 1/2, 1 (CERTIFIED). The window e^85.6 is gone.
*The ratio asked for in task 2.* If the bad event is put in all N blocks, log(Z_bad/Z) <= N log q with the same q: the error is per block and there is no error per fine site.

## 3. Theorem B: averaged fluxes with moving frames

**Domination lemma. PROVED.** If the operator for time step t satisfies |<f, K_t g>| <= <f, N_t f>^(1/2) <g, N_t g>^(1/2) with N_t positive as an operator and, as a kernel, 0 <= N_t <= C_t K pointwise, everything gauge invariant, then the insertion of all K_t costs at most prod C_t.
Proof. As above with 2n factors A_(t-1) N_t^(1/2) and N_t^(1/2) A_t; Tr(P (N_t A^2)^n) <= C_t^n Tr(P (K A^2)^n) because all kernels are non-negative. QED
So on every link the coupling may be raised at no cost: k_(b') <= k_b pointwise for b' >= b. (Lowering it costs zeta(b-nu)/zeta(b).)
*Linear functionals.* For h in R^3: k(q) e^(nu s(q) + h . Vec q) is a translate of e^(-b''(1 - Re q)) times e^(b'' - (b-nu)), b'' = sqrt((b-nu)^2 + h^2). So it is dominated with C = e^(h^2/(2(b-nu))) zeta(b-nu)/zeta(b).
*Frames.* Let l run over links of one slice and gamma_l(U) be a product of slice links from a base point to l; Umid_i = the midpoint of U_i(t) and U_i(t+1) (carried by the time links). Want e^(h . sum w_l Ad(gamma_l(Umid)) X_l), X_l = vector part of the plaquette (l, time step). Give every frame link i a random element g_i with weight r_g(U_i) r_g(U_i'), r_g(U) = e^(kappa(Re(U g^(-1)) - 1)). Then:
 (a) for fixed g the operator is a product of one-link operators as above, times multiplications by r_g; so it is dominated, with cost sum w_l^2 h^2/(2b) in the exponent;
 (b) integral r_g(U) r_g(U') dg / integral r_g(U)^2 dg = G = J(2 kappa cos(phi/2))/J(2 kappa) <= 1, J(x) = 2 I_1(x)/x, phi = angle between U and U': it only multiplies K by a factor <= 1;
 (c) given U and U', g_i is distributed symmetrically around Umid_i with concentration x = 2 kappa cos(phi/2), so the mean of Ad(g_i) is c(x) Ad(Umid_i), c(x) = 1 - 4 I_2(x)/(x I_1(x)). By Jensen the average over g is at least G e^(h . sum w_l c(x)^|gamma_l| Ad(gamma_l(Umid)) X_l).
**Theorem B. PROVED.** For disjoint cells, groups g of links in one time step, Psi_g = sum w_l Ad(gamma_l(Umid)) X_l with weights enlarged by c(2 kappa)^(-|gamma_l|), S_g the sum of their squares, 0 <= nu_p < b, 0 <= B_g < b/S_g, on every torus containing the cells:
   E prod_g e^(B_g |Psi_g|^2/2) prod_i G_i prod_p e^(nu_p s_p) <= prod_g (1 - B_g S_g/(b - nu))^(-3/2) prod_p zeta(b-nu_p)/zeta(b),
where |Psi_g| is taken with the factors c(x_i)/c(2 kappa) in its weights and nu = max of nu_p on the group.
Proof. Average over Gaussian h, one for each group; this makes the insertion gauge invariant. The factors e^(nu_p s_p) of slice plaquettes are part of A_t^2 and are treated by Theorem A. QED
*One frame for several time steps.* The same with one h for all time steps of a cell is PROVED only for infinite time extent (the operators are then not gauge invariant between the steps; use operator norms and the top eigenvalue, which belongs to a positive, hence gauge-invariant, eigenfunction). It replaces the 9 components below by 3.
*Consequence for the averaged flux itself, block side 2:* sigma^2 = 0.5625; P >= th is below 4 x 10^(-4) from b = 37.5 sigma^2/th^2 (9 components: 5860 at 0.06) or 25.1 sigma^2/th^2 (3 components: 3920), up to the corrections in kappa. Measured variance per component: 0.18 to 0.24 divided by b (CHECKED).

## 4. Theorem C: one complete step

Block plaquette (y; e, m) after the four midpoint sub-steps in the order 0, 1, 2, 3; time direction e = one of its two directions; cell of 4 x 4 x 2 x 2 sites, 148 plaquettes. The 36 parallel plaquettes form 9 groups of 4 (time step, position along m), w_g = (1,2,1) x (1,2,1)/4, sum w_g = 4.
**Lemma 1 (exact inequality). PROVED, matrix computed by certificate.py.** If c_p <= d on the cell,  |Vec V_c| <= sum_g w_g |Psi_g| + c^T M c,  and  angle V_c <= sum a_p angle_p, with explicit M >= 0 and a >= 0 (sum a_p between 4.36 and 4.60 at d = 0.08).
Proof. Induction over the sub-steps, h(x) = holonomy of a plaquette of the current lattice, t = half the angle of a pin plaquette, p = 2 sin t.
*Sub-step in the plane:* h_V = Ad(..) h_3^(1/2) h_2 h_1^(1/2) exactly (three plaquettes in a row, h_2 also transported). From abc - 1 = sum + pair products + triple product: Vec h_V = (1/2) Vec h_1 + Vec h_2 + (1/2) Vec h_3 + error, |error| <= (1+a)(a_3 a_2/2 + a_1 a_3/4 + a_1 a_2/2) + (a/15)(a_1^2 + a_3^2), a = largest angle.
*Sub-step across the plane:* P = V u, P' = V u^(-1), P + P' = 2 cos t V, and (ab + a'b')/2 = mean(a) mean(b) + (a-a')(b-b')/4. This gives Vec h_V = (Vec h_+ + Vec h_-)/2 + error, |error| <= sum over the two copies of |h - 1| (t_3 + t_4)/2 + (p_1 p_2 + p_3 p_4)/4 + (t_1^2 + t_2^2) |Vec h_V|/2, where 1, 2 and 3, 4 are the pins of the two halves of the plaquette.
*Frames.* An averaged link is within angle dev = sum of half pin angles of its first fine path. Two fine paths differ by the plaquettes swept between them. Rotating a frame by an element of angle x changes a vector by at most 2x times its length. Frames common to a whole group do not matter, only |Psi_g| enters. Adding all products gives M. QED
Sizes: sum M = 67, 63, 47, 58, 42, 29 for the planes 01, 02, 03, 12, 13, 23. CHECKED: the two sub-step inequalities are sharp (ratios 0.991 and 0.995 on random elements); the final inequality is far from sharp (largest ratio 0.13 on thermal, sparse and smooth fields), and M/20 is refused.
**Theorem C. PROVED, numbers CERTIFIED.** For cells of one tiling class, P(angle V_c >= th for all c in Y) <= q^|Y|, q = q_1 + 148 q_2,
 q_2 = bound of Theorem A for c_p > d;  q_1 = e^(-lam (sin th - 1.1 d^2/(kappa c_0))) prod_g e^((lam w_g)^2/(2 B_g)) (1 - B_g S_g/(b-nu))^(-3/2) prod_p zeta(b-nu_p)/zeta(b),
 nu_p = 2 lam sum_q M_pq + 0.502 kappa [p belongs to a frame link], for any lam, kappa, B_g > 0. For large th the second inequality of Lemma 1 is better: q_1 = e^(-lam th') prod_p e^((lam a_p)^2/(2B_p)) zeta(b-B_p)/zeta(b).
For arbitrary Y (all orientations, overlapping cells): q^(|Y|/24).
Proof. On the event with all c_p <= d, sin th <= sum w_g |Psi_g| + sum mu_p c_p^2, mu = row sums of M; w|Psi| <= B|Psi|^2/(2 lam) + lam w^2/(2B); then Theorem B. If some c_p > d use Theorem A for that plaquette. The product over cells is expanded into these alternatives; each term is bounded by the product of its costs, the supports being disjoint. A set Y splits into 4 classes by the parity of the block position in the plane, times 6 orientations. QED
*Where the numbers come from (th = 0.06):* the Gaussian part alone would need b th^2 of about 35; the products of angles (sum M) raise it to 64. The measured difference between |Vec V| and the averaged flux is 0.47/b on average, 2.7/b at most (CHECKED), against about 200/b allowed by M in the bound. The true tail probably starts near b = 1100 at th = 0.06 (ESTIMATE from the measured variance).
*Larger j.* The recursion works for every fixed j and gives P <= C_j (b th^2)^(m_j) e^(-(b th^2/(2 sigma_j^2))(1 - C_j th - C_j/sqrt b)) with finite, not computed, constants. C_j grows like a power of 2^j (ESTIMATE), so this covers a number of steps of order log b.

## 5. The test cases

**Free theory. PROVED.** For the block fluxes of one orientation the covariance C satisfies C <= 1/b on the whole block lattice, for every j: the weights satisfy sum_c w^c_p <= 1/L^2 and sum_p w^c_p = L^2, so their Gram matrix has norm <= 1 (Schur), and the covariance of the fine fluxes is <= 1/b. So log E e^((lam/2) sum Phi_c^2) = -(1/2) tr log(1 - lam C) <= (N/2) log(1/(1 - lam/b)) per colour, uniformly in j.
| L | variance x b | sigma^2 | log E per block, lam/b = 0.5, 0.9, 0.99 (CHECKED) | bound |
|---|---|---|---|---|
| 1 | 0.500 | 1 | 0.149, 0.335, 0.402 | 0.347, 1.151, 2.303 |
| 2 | 0.235 | 0.5625 | 0.064, 0.123, 0.138 | same |
| 4 | 0.172 | 0.4727 | 0.046, 0.088, 0.098 | same |
| 8 | 0.156 | 0.4514 | 0.041, 0.079, 0.088 | same |

**U(1), all j. PROVED, example CERTIFIED.** Villain action, weight prod_p sum_n e^(-b F_p^2/2), F_p = (dA)_p + 2 pi n_p. *Lemma:* E e^(sum h_p F_p) <= e^(sum h_p^2/(2b)) for every real h, all orientations. Proof: completing the square shifts F by h/b; the shifted partition function is a sum over closed integer configurations of positive Fourier coefficients times phases. QED
**Theorem U.** For j >= 1 nested midpoint steps, L = 2^j, cells of one tiling class: P(|angle of V_c| >= th on Y) <= q^|Y|, **q = 2 e^(-b th^2/(2 sigma_j^2)) + 96 x 16^j e^(-pi^2 b/72)**, sigma_j^2 = ((2L^2+1)/(3L^2))^2.
Proof. Give every plaquette of every intermediate lattice the flux Phi = sum w_p F_p by the linear recursion (h_2 + h_1/2 + h_3/2, or the mean of two copies). If all of them in the cell are below pi/3, every holonomy is e^(i Phi): the pins are below pi, and the six faces of a cube sum to less than 2 pi, so the two copies differ by exactly the four pins. Such a plaquette with extents a has sum w^2 <= a_m a_n/(a_k a_l) <= 4, so it fails with probability <= 2 e^(-b (pi/3)^2/8); there are at most 48 x 16^j of them. QED
Example: th = 0.06, b = 2300: q <= 4 x 10^(-4) for all j = 2, ..., 100. In general for j <= b/41 the second term is at most 96 e^(-0.069 b). For the Wilson action the same Gaussian bound holds for sum w_p sin F_p (section 3, no frames), for all j and b; replacing sin F by F costs an amount of order 4^j b^(-3/2) with absolute values (ESTIMATE).

**2D SU(2). PROVED.** On the plane with free boundary the plaquettes are independent with density k/zeta: Theorem A is an equality. After j steps of thin lines the block plaquette has the 4^j-fold convolution of k/zeta as its law; its coefficients (I_r(b)/I_1(b))^(4^j), r >= 2, tend to 0, so it tends to Haar measure and P(angle >= th) tends to 1 - th/pi + sin(2 th)/(2 pi). The effective coupling is b/4^j; every tail bound with a fixed b fails when 4^j is of order b.

## 6. SU(2) in four dimensions: what is missing, and where it must fail

**Missing: one inequality.** (D) For the block plaquette after j steps and |h| <= c b:  E e^(h . Vec V_c) <= C e^((h^2 sigma^2/(2b))(1 + C j/b)), for products over disjoint cells, with C independent of j. (Frame of h at the corner, averaged over its direction.) Theorem B gives this for the linear part; the frames cost kappa x 16^j/b with the present proof, because every one of the 16^j small frames gets its own random element.
*Why (D) is plausible.* Measured difference between |Vec V| and the averaged flux on 8^4: 0.48/b and 0.81/b after one and two steps at b = 40, 0.47/b and 0.93/b at b = 400 (CHECKED, few configurations). Small, but not constant in j.
*In continuous time the frames cost nothing.* **Theorem D. PROVED.** H = -(1/(2b)) Laplacian + V on the slice fields, V smooth, ground state Om, energy E_0. For smooth real functions F_1, ..., F_n and times t_0 < ... < t_n:  E prod_i e^(F_i(U(t_(i-1))) - F_i(U(t_i))) <= exp(sum_i (t_i - t_(i-1)) sup|grad F_i|^2/(2b)).
Proof. e^F H e^(-F) = H + (1/(2b))(2 grad F . grad + Laplacian F) - |grad F|^2/(2b); the middle term is antisymmetric. So the norm of e^F e^(-tH) e^(-F) is at most e^(-t(E_0 - sup|grad F|^2/(2b))). Multiply over i and divide by e^(-t E_0). QED
With F = w h . W(U), W any averaged link of a slice, however non-linear, only the Lipschitz constant of W enters. For nested midpoints it is the linear one (squared: of order 1/L) times factors 1/cos^2 t of the pins at every scale. So in continuous time the missing point is only this: the Lipschitz constant on the slices that occur, that is, the magnetic plaquettes of all smaller scales. For the lattice with discrete time the operator e^F K e^(-F) is not bounded relative to K for non-linear F, which is why Theorem B needs the random frames.
**At which couplings (ESTIMATE).** A true bound after j steps has b_j in place of b: b_0 = b, falling by about 1 in the first step and by the one-loop amount 0.2575 in later ones (numbers of KERNEL.md; six orientations differ). The Gaussian form with probability 4 x 10^(-4) asks for b_j th^2 >= 25 sigma_j^2, about 11 to 14: b_j of 3100 to 3900 at th = 0.06, 770 to 980 at 0.12, 180 to 230 at 0.25, and of order 10 at angle one. With the constants proved here for one step: 17700, 6400, 2400.
**Where it must fail.** (i) For fixed b and all j the bound with b in the exponent cannot hold for SU(2) if the coupling grows as perturbation theory says: b_j is of order one after about 4b steps, and there is no small angle left. In 2D this is the exact statement of section 5. (ii) At b_j of about one no choice of th helps: 25 sigma^2/b_j exceeds pi^2. (iii) U(1) shows no failure for j <= b/41, and none is expected for larger j at large b; the theorem says nothing about a gap. **The tail bound is a tool for the region of small coupling and cannot see the difference between a theory with a gap and one without.**
*Relation to KERNEL.md, section 7.* Theorem C supplies item 7.1 for the second step (block plaquettes after one step), in the original measure. It does not touch 7.2 (partition function of the fluctuation), 7.3 (convexity for later actions) or the six couplings. A bound on the probability of irregular blocks is not a bound conditional on neighbouring blocks beyond the product form stated.

## 7. Next attacks

1. (D) for two steps: clouds on the averaged links instead of the fine ones, and second-order treatment of the small frames (their total cost in second order is a convergent sum over scales, ESTIMATE).
2. Discrete time: compare e^F K e^(-F) with K plus a kick term from the slice action; the extra term is linear in slice plaquettes with coefficients smaller by 1/L, to be iterated through the other directions by Theorem A.
3. Lower sum M: keep signed second-order coefficients (the measured defect is less than 1/50 of what M allows) with a certified third-order remainder. A first attempt with norms only gave a fourth-order constant of about 300, usable from b of about 10^5 (CHECKED, not kept).
4. Theorem A with the known mean 3/4 per plaquette in place of 3/2 would halve all noise terms.

## 8. Checks and self-review

| Check | Result |
|---|---|
| certificate.py (15 s) | RESULT OK, 25 lines; planted and refused: b = 6000 for 6980, b = 420 for 475, b = 13000 at 0.06, b = 5000 at 0.12, y = 24 for 25.1, U(1) at j = 118 |
| check.py (30 s) 1: Monte Carlo 4^4, b = 40, 400, 4000 | all tails and exponential moments below the bounds; flux gauge invariant to 1e-15 |
| 2: 2D torus, exact spin sums | Theorem A holds, to 0.1 per cent sharp |
| 3: free theory, L = 1 to 8 | table of section 5 |
| 4: Lemma 1 with independent blocking code | ratios <= 0.13 and 0.89; without M and with M/20 refused |
| 5: 8^4, two steps | defect 0.8 to 0.9 divided by b |

Weak points, in order: (a) Theorem B: the C-S step for fixed random frames, and the claim that raising b on a link is free, should be read first by a referee. (b) Gauge projection in the Hoelder step (all inserted operators must commute with it: true after averaging over h and g). (c) Lemma 1 is a recursion executed by a program with floating-point sums and a safety factor 1 + 10^(-9); the matrix M is not printed. (d) The one-frame version needs infinite time extent. (e) Theorem U is for the Villain action. (f) Theorem D concerns the ground state of the Hamiltonian lattice theory, not the Wilson action. (g) Both programs have one author. (h) The order of the sub-steps is fixed; the planes are not equivalent.

## 9. Files
certificate.py/.log, check.py/.log (check.py imports the matrix M and the plane table from certificate.py, nothing else). Python with numpy, scipy, python-flint. Nothing running, nothing committed.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md). This replaces the earlier text where they differ.
Referee 1 (internal AI, own programs): no error in Theorem A (every torus, all orientations; the quoted Bessel property now has a short proof, R7), in Theorem B after the repair in item 2, in Lemma 1 (the matrix M was recomputed independently), in Theorem C and its certified rows, in b = 6980 and 1745, and in the U(1), free and 2D SU(2) cases. Exact texts R1 to R8 are in the report. Corrections:
1. **Stage-2 cells: the corollary of section 2 was wrong.** G_c contains 24 class-4 plaquettes with weight 1 and 96 class-3 plaquettes with weight 1/2, so the exponent is 72, not 48. Correct values: **b = 665, 293, 147** at h = 0.22, 1/2, 1 (STAGE2.md: 889, 391, 196), in place of 475, 209, 105. certificate.py is corrected and was run again.
2. **Domination lemma.** For nu > 0 the factor zeta(b-nu)/zeta(b) is an operator bound, not a pointwise kernel bound. Use the operator inequality first and pointwise domination afterwards (full statement and proof: R2). All constants survive. Theorem B needs 0 <= B_g < (b - nu)/S_g.
3. **(D) is not the exact missing piece.** A law concentrated at V = -1 satisfies (D) and has P(angle >= th) = 1. Needed for general j: (D) with 2 Vec(V^(1/2)) in place of Vec V, or (D) together with a bound, uniform in j, for block plaquettes far from 1.
4. **Number of steps reached by the present route:** with the cut of R6 about log(b th) (ESTIMATE); the printed form gives only about log(1/th).
5. Lemma 1 and Theorem C: the bound angle < 1.5 and the values of d (6.3/sqrt(b), and 16/sqrt(b) for sets) must be stated (R5).
6. Related earlier work: P. A. Faria da Veiga and M. O'Carroll, arXiv:2005.00899 and 2205.07376 (bounds on plaquette generating functions for U(N); abstracts seen).
