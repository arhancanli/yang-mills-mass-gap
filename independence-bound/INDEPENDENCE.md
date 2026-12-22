# INDEPENDENCE: how far does the bound "plaquettes as if independent" reach?

Lane independence-bound, 22 Dec 2026 (+04). Starts from ../explicit-step/energy-bound/ENERGY.md, Theorem A (refereed: referee1/REPORT.md there). Units: weight e^(-b S), S = sum of s_p, s_p = 1 - Re U_p, b = 4/g^2, SU(2) = unit sphere, zeta(x) = int e^(-x s) dU, V = n^4 sites, s-bar = E s_p, J(b) = jump of s-bar in infinite volume.
PROVED = full argument here, **NOT REFEREED**. CERTIFIED = numbers in ball arithmetic (check.py). CHECKED = floating point or Monte Carlo. QUOTED = theorem of others. MODEL, OPEN as marked. No novelty is claimed.
**No mass gap, and neither (E) nor (K) nor (G) is proved. One estimate improves: the bound on a first-order jump at large b.**

## 0. Answers

| Question | Answer |
|---|---|
| General groups and weights | **Theorem 1**: any compact group, any class-function weight that is non-negative as a function and as an operator; also spin models. Section 6 says where it fails. |
| 1. (E), box number | **No**, for two exact reasons (section 3): the tool holds word for word in models where P is unbounded, and its error is a fixed fraction of 1/b per plaquette, while (E) needs n^(-4), that is e^(-10.7 b). By-product: P(T;b) <= 48 T^3 log(1/zeta(b)) for every b and T. |
| 2. (K), jump | (K) itself: **no**, OPEN. The jump: **yes. Theorem 3: b s-bar = 3/4 + O((log b/b)^(1/6)), uniformly in the volume, so J(b) <= 21 b^(-7/6) (log b)^(1/6) for b >= 10^12**; the bound was 5/(4b). Numbers beat 5/(4b) from b = 10^8. |
| 3. (G1) to (G3) | **No**: at the depth where they are needed the box contains more than e^(10.7 b) plaquettes and the best bound for one large plaquette is e^(-2b); signs are lost as well. The part of the range that becomes unconditional is empty. |
| 4. Certificate | Theorem A goes the wrong way for the Z2 comparison. The method gives a better activity bound for polymers with a preferred direction (Proposition 5), not for isotropic ones (2.02 u against 1.83 u per plaquette). |

## 1. Intuition

- *Theorem A* compares the full system with free plaquettes. It loses a factor 2 in the mean at weak coupling (3/2 against 3/4), because only half of the 6 plaquettes per site are free (3 links per site after gauge fixing). It is exact in two dimensions.
- *What finds the true mean:* equipartition. Each of the 9 Gaussian variables per site carries 1/(2b), so 6 s-bar = 9/(2b). To prove it, scale the gauge field, A -> (1+eps) A, in a finite box and integrate by parts. That needs (i) a gauge in which A is small on average, (ii) no large plaquettes in the error terms. (ii) is Theorem A; (i) is positivity of the transfer operator: a 1 x m rectangle fluctuates at most m times as much as one plaquette.
- *Extremal case:* the free field. *Hypothesis that does the work:* the plaquette action has one non-degenerate maximum on a Lie group, so near it the field is Gaussian and only the dimension counts.
- *Units:* b s-bar, b J, m^(-1/2) and m b^(-1/2) are numbers. *Limits:* the box may not be larger than about b^(1/3), and the result says nothing at b of order one.
- *Toolbox:* Peter-Weyl, Hoelder in Schatten norms, log-convexity in the time extent, comb gauge, integration by parts, convexity of the free energy.

## 2. Theorem 1: general form

G compact (Lie or finite), one plaquette weight kappa per orientation, a continuous class function with kappa(q^-1) = kappa(q) and kappa >= 0. For a representation r put w^(r) = int w chi_r/d_r. Hypothesis (P): **kappa^(r) >= 0 for all r**. Z[w] = partition function on a torus of any dimension and any sides, with weights w_p at the plaquettes p.
**Theorem 1. PROVED.** Let w_p >= 0 be continuous class functions, w_p(q^-1) = w_p(q), with |w_p^(r)| <= C_p kappa^(r) for all r. Then **Z[w] <= Z[kappa] prod_p C_p.**
Proof. Time direction e, n slices, temporal gauge: Z[w] = Tr(Pi prod_t K_t M_t); K_t = convolution by the weights of the plaquettes containing e, M_t >= 0 multiplication by the weights of slice t, Pi = gauge projection. All convolutions by class functions commute with each other and with Pi. K = the same with kappa: K >= 0, trace class.
|K_t| <= C_t K as operators, C_t = product of the C_p of that step, so K_t = K^(1/2) B_t K^(1/2), |B_t| <= C_t. Hoelder: Z[w] <= prod_t C_t prod_t [Tr(Pi (K^(1/2) M_t K^(1/2))^n)]^(1/n).
Each trace is Z of the array with kappa on all plaquettes containing e and the weights of slice t repeated in every slice. Repeat with d - 1 directions; every plaquette contains one of them, and each C_p is counted n times with power 1/n. QED
Only operator bounds are used, no pointwise domination of kernels; the order-of-bounds problem found by the referee of ENERGY.md does not arise. For spin models (weights on bonds, no Pi) the proof is the same.
**Corollary 1 (cutting costs nothing). PROVED.** With kappa normalised to integral 1, replacing kappa by 1 on any set of plaquettes does not increase Z. (C_p = 1.) So Z^ = Z/zeta(b)^(number of plaquettes) satisfies Z^(torus) >= product of Z^ over disjoint open pieces.
**Corollary 2 (weights e^(-b s), s = 1 - phi, phi of positive type, phi(1) = 1). PROVED.** For 0 <= nu_p <= b:  E e^(sum nu_p s_p) <= prod zeta(b)^(-nu_p/b), for every G. Proof. log E is convex in nu; at the vertices of the cube (nu_p = 0 or b) this is Corollary 1; a convex function lies below the multilinear interpolation. QED
**Sharp constant zeta(b - nu)/zeta(b):** holds whenever the ratios w^(r)/w^(1) increase with b. PROVED for SU(2) and phi_P = ((1+s')/2)^P, s' = Re U, **P = 1, 2, 3, ...**: the coefficients of phi_P^k are, up to the trivial one, prod_(i=1..2j) (m-i+1)/(m+i+2), m = kP, which increases with m, and quotients of such power series increase. Also for Z_q Potts weights (direct), and for abelian G (Ginibre, QUOTED). CHECKED only for SU(3) Wilson (20 representations, b <= 40).

## 3. Question 1: (E) and the box number

**What follows. PROVED.** *Proposition 2.* For SU(2) (any G), T >= 2 and every spatial torus w with |w| sites: 1 + t(T;w) <= [zeta(b) e^(b s-bar)]^(-3|w|), s-bar the mean of a time-like plaquette on T x w. Hence **P(T;b) <= 48 T^3 log(1/zeta(b)) <= 48 T^3 min(b, 1 + (3/2) log b)** (second entry for b >= 1).
Proof. In the trace for the torus kT x w replace K by the projection on constants in every T-th step. By Corollary 1 the k-th power of O = (open box of T slices) is at most Z^(kT;w), so O <= lambda^T, lambda the top eigenvalue of one step, and 1 + t = Z^(T;w)/lambda^T <= Z^(T;w)/O. And O/Z^(T;w) = E prod over one step of zeta(b) e^(b s_p), to which Jensen applies. P <= 2 log(1+t) with |w| = 8T^3; zeta(b) b^(3/2) increases. QED
This is the growth T^3 of BOXNUMBER Theorem 2, now without a starting size. It counts all variables of one slice; a bounded P needs that the short-distance ones do not count.
**Why (E) does not follow.**
(a) *The class is too large.* Theorem 1 holds with the same proof for the Ising model. There P is unbounded near K_c in d >= 5 (BOXNUMBER, Proposition 6), and d D/dK < 0 occurs in two dimensions at 1.03 K_c. It also holds for the 4D gauge theory with Z_q Potts weight, which has a first-order transition for large q (QUOTED: Laanait, Messager, Ruiz, from memory). So no argument made only of positivity of the weights, the operator inequality and Hoelder can give the sign in (E), a bounded P, or (K).
(b) *The direction is fixed.* Allowed: lower couplings against the uniform one, on the same torus. A smaller torus is not a pattern of lower couplings on the larger one (it needs plaquettes that close up after T steps); only open pieces are. Open against closed costs a term of order T^3 log b, not O(1).
(c) *The size of the error.* (E) compares u_b(n) and u_b(2n) after multiplication by 96 n^4, with n >= 1/a = e^(2.69 b): an accuracy e^(-10.7 b) is needed. Theorem 3 below gives |u_b(n) - u_b(2n)| <= 42 b^(-7/6) (log b)^(1/6). Any statement with a loss per plaquette that is a power of 1/b misses (E) in this way.
*Two couplings and two sizes.* Z^_(b')(T^4)^16 <= Z^_b((2T)^4) holds at large b as soon as (b - b')/b >= C (log b)/T: the left side exceeds its bulk value by at most 16 x 12 T^3 log(1/zeta) (Corollary 1), and by Theorem 3 the bulk gains (9/2) log(b/b') per site. For a bounded D one needs the same with (b - b')/b of order T^(-4): surface against volume, so this route stops at T^3.

## 4. Question 2: mean plaquette and jump

**Theorem 3. PROVED, numbers CERTIFIED.** SU(2), d = 4, Wilson. Let m >= 1, n >= 2m+2, x >= 3/2, rho = (2x/b)^(1/2), and
  eps = 3 m^(-1/2) + 14.4 m rho,  del = 5.3 m/b,  e_1 = 14.7/b + 41.5 b^(1/2) (x+1) e^(-x).
On the torus n^4:  **(3/2 - e_1)/(1 + eps + del) <= 2 b s-bar <= (3/2 + 1/(2m) + e_1)/(1 - eps)**  (upper bound if eps < 1).
Hence for b >= 10^12 and n >= (b/log b)^(1/3), and in infinite volume:  **|b s-bar - 3/4| <= 21 (log b/b)^(1/6)  and  J(b) <= 21 b^(-7/6) (log b)^(1/6).**
*Step 1, gauge.* Box of M^4 sites, M = 2m+1, coordinates |x_i| <= m. Comb gauge: U = 1 on the 4-links, on the 3-links with x_4 = 0, the 2-links with x_3 = x_4 = 0, the 1-links with x_2 = x_3 = x_4 = 0. This is a spanning tree; N = 3M^4 - 4M^3 + 1 links of the box remain.
Such a link in direction mu is a product of at most 3 holonomies of rectangles 1 x |x_i|, i > mu. For a rectangle of height k let W(k) be the mean of its Re. In the direction of the height W(k) = sum of (non-negative) lambda_i^(n-k) lambda_j^k, so log W is convex, W(0) = 1, and 1 - W(k) <= k (1 - W(1)) = k s-bar. With q_l = |1 - U_l|:
  (E q_l^2)^(1/2) <= (2 s-bar)^(1/2) R_l,  R_l = sum_(i>mu) |x_i|^(1/2).                                                                    (1)
*Step 2, integration by parts.* a_l = Vec U_l. For the N links let X_l move U_l by U_l a_l: the angle moves with speed sin(theta), so div X_l = 3 cos(theta_l) = 3(1 - s_l). X_l depends on U_l only, hence  b E sum_l X_l S = 3 sum_l E(1 - s_l).
For a plaquette p inside the box, sum_(l in p) X_l s_p = Sig_p . F_p, F_p = Vec U_p, Sig_p = the signed sum of the four a_l, transported along p. As U_p is the product of four conjugates of its links, |F_p - Sig_p| <= e_2(q) = sum over pairs in p of q_l q_l'. A plaquette that sticks out contains exactly one link of the box and gives at most q_l |F_p|. And |F_p|^2 = 2s_p - s_p^2.
*Step 3, errors.* Put Y = 2 b s-bar and let N_p = 6M^2(M-1)^2 be the number of plaquettes inside.
 (i) Sticking out: at most Y sum R_l <= 36 M^2 (M-1) m^(1/2) Y = 3 m^(-1/2) N_p Y, by (1).
 (ii) b sum E |F_p| e_2(q) <= b rho sum E e_2(q) + 24 b N_p E(|F_p| - rho)_+. The first part is <= 14.4 m rho N_p Y by (1) (the sum over the six planes of e_2(R) is <= 86 m). For the second use **Theorem A**: P(s_p >= s) <= (2 e b s/3)^(3/2) e^(-b s), so E(|F_p| - rho)_+ <= (2b)^(-1/2) (2e/3)^(3/2) (x+1) e^(-x).
 (iii) b E s_p^2 <= (8/b)(2^(3/2) - 1), Theorem A at nu = b/2.   (iv) 3 sum E s_l <= (3/2) sum E q_l^2 <= 5.3 (m/b) N_p Y.
So Y N_p = 3N + errors, and 3N/N_p lies between 3/2 and (3/2)(1 + 1/(3m)). Solve for Y. *Choice:* x = log b, m = smallest integer >= 0.17 (b/log b)^(1/3); all error terms divided by (log b/b)^(1/6) decrease with b, and at b = 10^12 the sum is below 21 (CERTIFIED: 19.93).
*Jump:* the free energy is convex in b, so the one-sided means at b are limits of torus means at b' -> b, and both lie in the same interval. QED
Numbers with the exact lattice sums, boxes (2m_1+1) x ... x (2m_4+1), CERTIFIED:
| b | 10^8 | 10^9 | 10^10 | 10^12 | 10^14 |
|---|---|---|---|---|---|
| 2 b s-bar between | 1.005, 2.980 | 1.122, 2.282 | 1.217, 1.961 | 1.350, 1.688 | 1.425, 1.583 |
| **b J(b) <=** | 0.99 | 0.58 | 0.37 | 0.17 | 0.079 |
| before: b (r(6b) - r(b)), WILSON_FORM Theorem 4 | 1.25 | 1.25 | 1.25 | 1.25 | 1.25 |

**Corollary 4 (large deviations on both sides). PROVED.** Let b >= 2 x 10^12, n as in Theorem 3 at b and 3b/2, eta = 21 (2 log(b/2)/b)^(1/6), eta < del <= 3/4. Then P(|S/(6V) - 3/(4b)| >= del/b) <= 2 e^(-V (del - eta)^2).
Proof. log E e^(xbS) = 6V int_((1-x)b)^b s-bar db', log E e^(-xbS) = -6V int_b^((1+x)b) s-bar db', 0 <= x <= 1/2. Insert Theorem 3, -log(1-x) <= x + x^2, log(1+x) >= x - x^2/2, and choose x. QED
So two phases whose actions differ by more than 2 eta/b per plaquette are excluded at large b. Theorem A alone excludes only s-bar > (3/2)/b.
**What it says on (K).** For the same n, int_b^((1+del)b) c_n db' <= [(3/4) del + 2 eta]/b: the specific heat is O(1/b^2) on average over every window of relative width >= eta, uniformly in n. (K) asks for o(n) at EVERY b. A jump of size eta/b, with c_n of order n^4 in a window n^(-4), is compatible with everything here. **(K) stays OPEN.**
**For which other actions? PROVED, constants not computed.** *Theorem 3'.* G a compact Lie group of dimension D >= 1, d >= 2, weight e^(-b s), s = 1 - phi, phi a smooth class function of positive type, phi(1) = 1 its only and non-degenerate maximum, scaled so that 2s = |A|^2 + O(|A|^3) in an invariant norm. Then b s-bar = D/d + O((log b/b)^(1/6)) and J = O(b^(-7/6) (log b)^(1/6)).
Changes in the proof: a_l = projection of the antihermitian part of U_l to the Lie algebra; div X_l = D + O(q^2); s and |1-U|^2 are comparable on all of G; F_p = gradient of s; log-convexity for each representation in phi; Corollary 2 gives P(s_p >= s) <= C b^(D/2) e^(-b s), enough for (ii); s-bar cancels from the other errors, so no prior bound on it is needed.
*Filters.* It covers SU(2) in d = 5, SU(N) for N >= 5, U(1), and phi_P in the exponent, all with transitions (QUOTED or numerical) at moderate b. No conflict: the constants depend on G, d, P, and the bound begins at couplings like 10^8. For phi_P the tail bound is empty until B > (3/2) log P (as zeta(B) is about (BP)^(-3/2)), while the transition is expected near B = (3/4) log P (MODEL, energy against entropy).
Finite groups: Corollary 2 gives s-bar <= 2|G| e^(-b s_1), s_1 = smallest non-zero value of s, so again no jump above this size. For Potts weights this begins at b = log q, the transition is expected near (1/2) log q (MODEL). U(1) satisfies Theorem 3', so it is no source of a gap.
**Prior art.** P. A. Faria da Veiga and M. O'Carroll, arXiv 2005.00899 and 2205.07376 (read as machine summaries of the HTML versions; the second only in part): U(N), SU(N), d = 2, 3, 4. Stability bounds z_l^(bonds) <= Z <= z_u^(bonds) with one-bond integrals, and a bound for the generating function of r plaquette fields on the even periodic lattice, uniform in volume, coupling and position, by the multi-reflection method, of the form prod_j |z_u(rJ_j)/z_l|^(2^d (d-1)/r).
Different here: numerator and denominator are not bounded separately, so the constant is the exact one-plaquette ratio (it tends to 1 as nu -> 0, and is an equality in d = 2), for all plaquettes at once, any sides, no reflections. Their bounds contain complex sources; ours does not. The mean 3/4 is not in the summaries.
S. Chatterjee, arXiv 1602.01222 (search summary): leading term and constant of the free energy for U(N), d = 3, and d = 4 at weak coupling. By convexity this gives the limit of b s-bar for U(N). Theorem 3 adds a rate, finite volumes and numbers by another route; a later paper, arXiv 2511.07297, was not opened. The scaling identity is the usual equipartition argument.

## 5. Questions 3 and 4

**(G1) to (G3) of SHIFT, Revision 1: no.**
(a) *Number of plaquettes.* The hypotheses are needed for M >= 1 in units of the physical length, so n = M/a >= e^(2.69 b), and the box has more than e^(10.7 b) plaquettes. Theorem A bounds the probability that a given one has s_p >= s_0 by about e^(-b s_0), s_0 <= 2. So "no large field in the box" is not available, for any threshold. It is available for n <= e^(b s_0/4 - o(b)), i.e. M <= e^(-2.19 b): no part of the range M >= 1.
(b) *Scale.* The gas in (G) lives at the unit scale, where the coupling is of order one and the cap w does not fall with K. Theorem A has the bare b in the exponent; after one block step there is Theorem C of ENERGY, after j steps nothing for SU(2). At coupling one there would be nothing to gain even from the true tail.
(c) *Signs.* For signed w_p the proof works with |w_p| in the slices, and the first-order terms of (G2), (G3) are differences that disappear under absolute values.
(d) *First order.* Used for E_K(M), Theorem 1 gives E_K <= C delta M^4, because its constant is not the true mean: the old exponent 3/2. With Corollary 4 (uniform sums only) it is C eta delta M^4, still first order in delta. A bound of order delta^2 needs the exact mean at the scale of the box, which is hypothesis (E) of SHIFT again.

**Strong coupling.** *Comparison.* CERTIFICATE Lemma 4 bounds from above the weight of surfaces touching a link, 1 - Z(without its plaquettes)/Z. Corollary 1 says only that this is >= 0. No gain. Used directly at T = 2, Proposition 2 passes the box test only for b < 0.022 (it is of second order in b, the truth of order u^8, u = I_2(b)/I_1(b)).
*Activities.* **Proposition 5. PROVED.** gamma = H + I as in CERTIFICATE section 3, f_h, f_i the odd and even parts of the weight, v = I_3(b)/I_1(b), S_h, S_i the suprema of |f_h|, |f_i|. For a direction e let h_e, i_e be the numbers of plaquettes of H, I that contain e. If some time step in direction e contains no such plaquette (true if |gamma| < T), then
  |z(H,I)| <= u^(h_e) v^(i_e) S_h^(|H| - h_e) S_i^(|I| - i_e).
Proof. Start at the empty step: z is an integral over the time links of <1, F_1 K_1 F_2 K_2 ... 1>. K_t is a product of convolutions by f_h, f_i (norms = largest multiplier u, v), projections on constants (norm 1) and unitary translations; F_t is bounded by its supremum. QED
At b = 0.515, S_h = 4.09 u. The geometric mean over the four directions is 2.02 u per plaquette, worse than the star bound 1.83 u. **But plaquettes containing e cost exactly u, with signs kept.** So the bound is better when more than 57 per cent of the plaquettes contain one direction; every polymer inside a three-dimensional sublattice has a direction with at least 2/3. For a cube: exact 4.0 u^6, here 16.7 u^6, star bound 37.6 u^6 (CHECKED).
To move 0.515 with it, Lemma 3 of the certificate must accept weights that depend on the shape: only truly four-dimensional polymers would carry 1.83 u. Not done; offered to certificate/v2.

## 6. Where Theorem 1 fails

| Case | What breaks |
|---|---|
| kappa^(r) < 0 for some r: ((1+s')/2)^P in the exponent with P not an integer (coefficient -4 x 10^(-5) at P = 3/2, B = 0.05); mixed actions with negative adjoint coupling; staggered signs | K is not positive. On the group S3 cutting a time step then raises Z by a factor 73 (CHECKED) |
| Improved actions with 2 x 1 loops | not a product of one-plaquette weights; one step is not a convolution |
| Raising couplings (nu < 0) | the ratio of multipliers grows without limit in r: C_p infinite. Only lowering is allowed |
| Largest ratio not at the trivial representation | true with C_p = largest ratio, false with the mean (S3: 29 of 60 random arrays violate it, CHECKED) |
| Reference coupling that depends on position | Hoelder no longer returns the reference. True for abelian groups (Ginibre); non-abelian: OPEN |
| Indicator functions | their coefficients fall slower than kappa^(r); use exponentials and Chebyshev |

## 7. Self-review and next attacks

Referee first: Theorem 3, step 2 (which plaquettes contain exactly one link of the box; sign and transport in Sig_p) and the use of (1) on tori (the rectangle height is at most m < n/2). Then Theorem 1 with P for sides 1 and 2. Theorem 3' is a list of changes, not a full text. One author for text and program. The numbers 10^8 and 10^12 are large because all errors are bounded by absolute values.
1. *Better rate.* The loss m^(-1/2) comes from plaquettes sticking out. For the faces at the end of the comb direction E a_l . F_p is a difference of two rectangle means and telescopes when m is averaged; the same for the other faces would give b^(-1/4) in place of b^(-1/6).
2. *All powers.* With a box of side b^theta and remainder control of any order one would get J <= C_k b^(-k) (MODEL). It needs smallness of the field in a gauge without the growth m^(1/2), i.e. averaged fluxes with frames, inequality (D) of ENERGY (Revision 1). A jump at b of order one is out of reach of this method.
3. *Sparse sets with the true mean:* reflection positivity reduces them to one orientation with lowered coupling; the scaling identity gives only the sum over orientations. A second identity, scaling one component of A, is the missing piece.
4. Shape-dependent weights in the certificate (section 5).

## 8. Checks

check.py (about 40 s, log check.log, RESULT OK): Theorem 1 by exact traces for S3 on tori n x 2 x 1 (largest quotient 0.94); monotone ratios; the scaling identity by Monte Carlo on 6^4 at b = 24 (3877.7 against 3870.0, error 10.9; b s-bar = 0.757); |F - Sig| <= e_2 on 2 x 10^5 random plaquettes; rectangles; lattice sums against enumeration; the table of section 4 in ball arithmetic; strong-coupling numbers.
Planted and refused: constant from the trivial representation only; cutting without positive type; e_2/4; divergence 2 cos(theta); 1 - W(k) <= k^(1/2) s-bar; the constant 21 at b = 10^9; cube <= u^6. Nothing running, nothing committed.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md). This replaces the earlier text where they differ.
Referee 1 (internal AI, own programs): no error in any proof (Theorem 1, Corollaries 1, 2, 4, Theorem 3, Theorem 3' as a list of changes, Propositions 2 and 5, P <= 48 T^3 log(1/zeta(b))). Exact texts R1 to R9 are in the report. Corrections:
1. **"Uniformly in the volume" (section 0) needs the condition n >= (b/log b)^(1/3)**, as stated in Theorem 3. For fixed n, b s-bar tends to 3/4 - 1/(4n^4).
2. **Credit.** S. Chatterjee's theorem on the leading term of the Yang-Mills free energy (read as restated in arXiv 2511.07297v2) covers U(N) in every d >= 2 with error o(1); by convexity J = o(1/b) for U(N) is already his. The comparison value 5/(4b) is only our own earlier bound. What we did not find elsewhere in two searches: SU(2), an explicit rate, finite tori, numbers.
3. The table labelled CERTIFIED: two columns were rounded inwards (b J at 10^9: 0.3723, not 0.37), torus sizes were missing, and the sentence that covers all b >= 10^8 is supplied in the report.
4. For (E) and (G) the figure e^(-10.7 b) is a one-loop estimate, not an exact reason. For (G) the referee proves instead that "no large plaquette in the box" has probability tending to 0 for thresholds below 1.79, given that box size.
5. For (K) the reason given does not prove that the tool cannot work; (K) stays open. The Ising argument (d >= 5) excludes only bounds uniform in the coupling.
6. The T = 2 box test passes by this bound only for b < 0.0213. Section 6 mixes proofs with finite-group examples; the report labels each row.
