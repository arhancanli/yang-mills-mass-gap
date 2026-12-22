# CERTIFICATE: the box test for 4D SU(2) at couplings up to 0.515

Lane certificate, 22 Dec 2026 (+04). PROVED = full argument here plus the finite checks of two programs; refereed once by an internal AI referee (referee1/REPORT.md), no outside review. QUOTED = theorem of others. CHECKED = floating point or Monte Carlo, evidence only. OPEN. No novelty is claimed.
[BH] = preprints.org 202611.1282 v4 (not peer reviewed). Lean = ../step-a/final. b = 4/g^2, weight exp(b s_p), s_p = (1/2) Re tr U_p, each plaquette once.
**Nothing here concerns the continuum or large b. The range from 0.515 to the crossover near 2.2, and everything above it, is open.**

## 0. Result

**Theorem 1.** For every 0 <= b <= 0.515 and T = 65536:  |16 log Z(T^4;b) - log Z((2T)^4;b)| <= 2 x 10^-8 < 1/46.
Here Z(T^4;b) is the integral of the product of exp(b s_p) over the torus of side T with normalised Haar measure, D(T;b) = 16 log Z(T^4;b) - log Z((2T)^4;b), P(T;b) = 2 log Z(T,2T,2T,2T;b) - log Z((2T)^4;b), and x_1 >= x_2 >= ... are the transfer weights of the spatial cube. Lean uses the weight exp(-b(1 - s_p)); the extra factor cancels in D and in P.
With `gap_of_two_cubes` (Lean) this gives the lattice gap on all cubes of side 2^(k+1) T: x_i <= exp(-0.0109/T) x_1 for i >= 2. Also P(T;b) <= 1/46, since P <= D.

**Corollary (found by the referee, re-derived by the coordinator).** For 0 <= b <= 0.515 and every integer T >= 65536, on the spatial cube of side 2T: log(x_1/x_2) >= d - log(1.01 x 384 A T^4)/T >= 2.7 x 10^-4, and the bound tends to d = 10^-3.
Proof. C1 to C8 hold for every side T >= 65536 (T^4 e^(-dT) decreases for T > 4000). Let s_n be the sum over i >= 2 of (x_i/x_1)^n. Then P(T) = 2 log(1 + s_T) - log(1 + s_2T) >= log(1 + s_T), as s_2T <= s_T. So (x_2/x_1)^T <= s_T <= e^(D(T)) - 1 <= 1.01 x 384 A T^4 e^(-dT). The bound increases with T. QED
**Not the largest known range (added 22 Dec 2026).** Larger ranges are claimed in unrefereed preprints: the same box test for b <= 0.6246 (J. C. da Silva Junior, Zenodo 25303933, 16 Dec 2026), a lattice gap in infinite volume for b <= 0.672487 (Y. Yan, Zenodo 24245672, Nov 2026) and, for the state with free boundaries, for b <= 0.81379 (H. T. Rajabu, Zenodo 25434121, Dec 2026). We found these only after this certificate was made and have not checked their proofs. The range we had known before was 0.3626 ([BH] Prop. 41, Cor. 34). [BH] also treats the range up to 0.600203, but conditionally (its Thms. A15, A16, A18, Cors. A4 to A8).

**Idea.** The strong coupling expansion is a sum over closed surfaces. Earlier bounds lose in two places: the size of one surface, and the number of surfaces.
(i) Size: the six plaquettes that start at a site form a complete graph K4 on four links. Integrating them together costs 1.83 u per plaquette, u = I_2(b)/I_1(b), against 2.64 u for an L^6 bound and 4.09 u for the maximum, all at b = 0.515.
(ii) Number: the surfaces are not counted. Their sum is bounded by a probability in 4D Z2 gauge theory with positive weights, and that probability by one eigenvalue of a finite matrix (2^25 states).

**Credit.** The polymers, the split into half-integer and integer spin and the form of the criterion are those of [BH] (Lemmas 86, 88, 115), who bound activities by L^6 norms or a vertex inequality and count surfaces by exploration. Different here: Lemmas 1 and 2, and the comparison with a Z2 probability (Lemmas 3 and 4). We have not searched the literature for these.

## 1. The estimate for T = 2 (asked first)

At leading order the levels on a slice 4^3 are 3 x 64 = 192 loops around a plaquette and 48 straight lines of length 4, each with factor u^4 per time step. So t(2;4^3) = 240 u^8 and P(2;b) = 480 u^8, equal to 1/46 at **b = 1.21**; P(2;1.1) = 0.0107.
CHECKED by Monte Carlo: the difference of the mean plaquettes on 2 x 4^3 and 4^4 is 3.1(3.6) x 10^-5 at b = 1.1 and 14.8(4.3) x 10^-5 at b = 1.3; the leading order gives 4.5 and 12 x 10^-5. The straight lines must be counted; without them the estimate would be 1.25.
For T = 1 the lines have length 2 and P = 24 u^2 + ..., so T = 1 passes only up to b = 0.12. The claim "about 1.1 for T = 2" is right at this level of evidence.

## 2. The four certificates compared

| Certificate | What it needs | Verdict |
|---|---|---|
| 1. Z(2 x 4^3)/lambda_1^2 - 1, trial state below, bound on Z above | both logarithms to 0.005. At b = 1.1, log Z is about 111 (768 plaquettes), so a relative error 5 x 10^-5 | The lower side is only a matter of work. The upper side fails: reflection positivity bounds Z(2 x 4^3) by Z(2^4)^8, whose surfaces wound around side 2 add 192 u^4 at leading order. That is below 0.011 only for b < 0.35 |
| 2. Mean plaquettes from loop equations with positivity | P(T;b) <= 96 T^4 x (integral of the window width), so an integrated width of at most 1/(4416 T^4): 1.4 x 10^-5 at T = 2, 1.7 x 10^-7 at T = 6 | Not usable at intermediate b, see below |
| 3. Convergent expansion, enumeration, explicit tail | a bound on the sum of absolute activities of closed polymers through a link | **Pursued.** The tail bound, not the enumeration, decides the range |
| 4. One-torus test with a trial law | a trial vacuum with fidelity 0.993 on the whole slice (INFORMATION, Theorem 2) | Same as 1: Rayleigh-Ritz, at most a factor 2 better |

**On certificate 2** (the remark in ../wilson-form that windows are too wide): that is right. Published windows for SU(2) (Kazakov-Zheng, arXiv 2404.16925, loops up to length 24) are quoted at about 0.1% of the free energy per plaquette.
A window valid on both boxes is never narrower than the true difference of the two means, so it can help only at sizes T where the test already holds with room. And differences do not rescue it: the difference of two expectation functionals satisfies the same linear equations, except for wound loops, but it is not positive, so the
semidefinite constraint is lost and common errors do not cancel. In certificate 3 they cancel exactly, because clusters that do not wind are the same in both boxes.
The simple bounds r(b) <= mean plaquette <= r(6b) quoted there have width about 5b/4; they pass the test at T = 1 only up to b of about 0.02.

## 3. Set-up

Lambda = torus of side L (L = T or 2T), P its plaquettes. c(b) = 2 I_1(b)/b = int exp(b s). exp(b s_p) = c(b)(1 + f_h + f_i), f_h = sinh(b s_p)/c(b), f_i = cosh(b s_p)/c(b) - 1; both have mean 0.
Polymer = link-connected set of plaquettes gamma, activity z(gamma) = int prod_{p in gamma} (f_h + f_i). Polymers without a common link are compatible, and Z = c^|P| Xi, Xi = sum over compatible families. z(gamma) = sum over gamma = H + I (disjoint) of z(H,I) = int prod_H f_h prod_I f_i.
z(H,I) = 0 unless every link of gamma lies in at least two plaquettes of gamma (**closed**) and in an even number of plaquettes of H (**even**): use mean 0, and U -> -U. For closed gamma the number of links is |E(gamma)| <= 2|gamma|.

**Lemma 1 (one site).** Let g_e >= 0, e an edge of K4 = {1,2,3,4}, be class functions on SU(2), even under U -> -U, and M_e in SU(2). Write m_e = int g_e, r_e = g_e - m_e, rho_e = ||r_e||_2, c_e = |int r_e chi_1|, sigma_e = max(c_e/3, rho_e/5), S_e = sup |r_e|. For every G inside K4
  int prod_{ij in G} g_ij(U_i M_ij U_j^-1) dU <= sum_A prod_{e in G, e not in A} m_e x B(A),
A over the empty set (B = 1), triangles, 4-cycles, K4 minus an edge, and K4, as far as they lie in G, with B(triangle) = rho rho sigma, B(4-cycle) = rho rho sigma sigma, B(K4 minus edge) = S_hub (rho sigma)(rho sigma), hub = the edge joining the two vertices of degree 3, B(K4) = product of the six rho.
Where edges differ, any choice of which edge gets sigma is allowed.
Proof. Expand g = m + r. If a vertex has degree 1 in A, integrating it gives 0. The remaining A are those listed. The kernel r(U M V^-1) has Hilbert-Schmidt norm rho, and operator norm max over j of |int r chi_j|/(2j+1); j = 0 gives 0, half-integer j give 0 by evenness, j = 1 gives c/3, j >= 2 at most rho/5.
A triangle is the trace of a product of three kernels, a 4-cycle of four. For K4 minus an edge integrate the two vertices of degree 2; this gives two kernels of Hilbert-Schmidt norm at most rho sigma, multiplied pointwise by the hub.
For K4: a uniform spanning tree contains each edge with probability 1/2, so prod |r_e| = prod over trees of (prod_{e in tree} r_e^2)^(1/16); Hoelder, and for one tree integrate leaf by leaf. QED

**Lemma 2 (size of an activity).** Suppose sup g_h, sup g_i <= 1 for g_h = |f_h|, g_i = |f_i|, and that the bound of Lemma 1 is at most kappa_h^(#h) kappa_i^(#i) for all 3^6 - 1 assignments of {none, h, i} to the edges of K4, with kappa_h, kappa_i < 1. Then |z(H,I)| <= (kappa_h^|H| kappa_i^|I|)^((1 - 1/L)^2).
Proof. Cut the torus at one coordinate in each direction (L^4 choices, equal weights). A plaquette (v;i,j) with corners v, v+e_i, v+e_j, v+e_i+e_j is lost if v_i or v_j is the last coordinate; it survives a fraction (1 - 1/L)^2 =: 1/q of the cuts. So prod g_p = prod over cuts of (prod_{surviving} g_p^q)^(L^-4), and Hoelder leaves one cut at a time; g_p^q <= g_p.
For one cut take the sites in the order of increasing coordinate sum. When v is reached, the surviving plaquettes not yet integrated that contain one of the four links (v,i) are those based at v, and U_p = U_(v,i) M U_(v,j)^-1 with M made of later links. Integrate the four links with Lemma 1. QED

## 4. The sum over polymers

**Z2 surfaces.** For a set Q of plaquettes let W_t(Q) = sum of t^|H| over even H in Q; up to a factor this is the partition function of Z2 gauge theory with tanh K = t. Let h be a number with: for the full torus Lambda and every link e, (sum over even H that touch e of t^|H|)/W_t(Lambda) <= h.
The same holds for every subset Q, because 1/(1 - probability) = W_t(Q)/W_t(Q without the plaquettes at e) = <prod_{p at e} (1 + t s_p)> is a sum of correlations with coefficients >= 0, which increase with Q (Griffiths-Kelly-Sherman).

**Lemma 3 (closed polymers as events).** Let L >= 3, Y > 0, pi = Y/(1+Y), X = t(1+Y), and suppose 1 - n pi^2 >= (1-pi)^(n pi) for n = 1..5. Put C = (1+Y) max{ (1+Y)^2, (1-pi)^(-8(h + 5 pi)) } (1-h)^-2. Then for every link e of Lambda
  **sum over closed link-connected gamma = H + I, H even, gamma touching e, of (X/C)^|H| (Y/C)^|I| <= S := h + 15 pi^2 (3h + 125 pi^3).**
Proof. Let mu be the probability measure on pairs (w_H, w_I) of disjoint sets, w_H even, with weights X^|w_H| Y^|w_I|. Then w_H has weights t^|w_H|, and given w_H the other plaquettes are in w_I independently with probability pi. The *core* is w_H together with the largest J in w_I such that w_H + J is closed. Its link-connected components are closed pairs (H,I) with H even.
(a) *Claim: mu((H,I) is a component of the core) >= (X/C)^|H| (Y/C)^|I|.* Let N_0 be the plaquettes outside gamma with all four links in E(gamma), N_1 the others that share a link with gamma, Q the rest. Counting links, 4|N_0| + |N_1| <= 6|E(gamma)| - 4|gamma| <= 8|gamma|. Choose for each p in N_1 a link l(p) of p outside E(gamma).
Take configurations gamma + J + w', J in N_1, w' in Q, such that for p in J no other plaquette of J + w' contains l(p). Then all p in J are outside the core, w' has no link in common with gamma, and (H,I) is a component. Their weight is X^|H| Y^|I| (1+Y)^|N_1| Z_mu(Q) Prob(good), with J independent (probability pi) and w' distributed by mu on Q.
Given w', the condition on J is an intersection of decreasing events, so by Harris its probability is at least (1-pi)^|A(w')| prod_p (1 - n_p pi^2); A(w') = the p with l(p) touched by w', n_p = number of other plaquettes of N_1 at l(p). By Jensen the mean over w' is at least prod_p (1 - n_p pi^2)(1-pi)^(h + m_p pi), m_p = number of plaquettes of Q at l(p), n_p + m_p <= 5.
Each factor is at least (1-pi)^(h + 5 pi). Finally Z_mu(Lambda) = (1+Y)^|Lambda| W_t(Lambda) and W_t(Q)/W_t(Lambda) >= (1-h)^|E(gamma)| (remove the links of gamma one at a time). Collect, and maximise (1+Y)^|N_0| (1-pi)^(-(h+5 pi)|N_1|) over 4|N_0| + |N_1| <= 8|gamma|.
(b) At most one component contains e, so the sum is at most mu(the core touches e). Either w_H touches e: at most h. Or two plaquettes q_1, q_2 of w_I contain e (15 pairs) and each of the three other links of q_1 lies in a further plaquette, different from q_2, and different for the three links, because two plaquettes share at most one link.
Either one of these is in w_H: at most 3 h pi^2; or all are in w_I: at most 125 pi^5. QED

**Lemma 4 (the number h).** Let t < t_1 < 1 and let M be the layer matrix of Z2 gauge theory on the slice 2 x 2 x 3, acting on its 2^25 mod-2 one-cycles: (Mv)(S) = t_1^|S| sum over sets A of slice plaquettes of t_1^|A| v(S + boundary of A). Then for L >= 3 one may take
  h = 3 [ (log lambda_max(M))/72 + 25 log 2/(72 L) - (1/6)(1 - 1/L)^4 (log(1 + 3 t^6) + log(1 + t^6)) ] / log(t_1/t).
Proof. psi(t) = log W_t(Lambda)/(6 L^4) is convex in log t, and its derivative there is the probability P_p that a given plaquette is in H (all plaquettes of a cube are equivalent). So P_p <= (psi(t_1) - psi(t))/log(t_1/t). A touched link lies in at least two plaquettes of H, so its probability is at most (1/2) 6 P_p.
*Upper bound for psi(t_1).* W is Tr of a power of a positive operator in each of the four directions, and (Tr A^n)^(1/n) decreases in n. So the sides may be reduced one after the other from L to 2, 2, 3: W_{t_1}(L^4)^(1/L^4) <= W_{t_1}(2,2,3,L)^(1/(12 L)), and W(2,2,3,L) = Tr M^L <= 2^25 lambda_max^L.
*Lower bound for psi(t).* Remove links one at a time, first direction 1, then direction 2, in order of the coordinate sum. The ratio W(Q)/W(Q without e) is at least 1 + (number of unit cubes in Q that contain e) t^6, since two faces of a cube at e have correlation at least t^4 through its other four faces. At each site away from the cut this number is 3, then 1. QED
Collatz-Wielandt: lambda_max(M) <= max_S (Mv)(S)/v(S) for every v > 0. This is what the programs evaluate.

**Proof of Theorem 1.** Constants (params.json): t = 0.29, t_1 = 0.328, lambda_max <= 1.137901, h = 0.0347, Y = 0.0375, A = 0.07375, d = 0.001, kappa_h = 0.2325, kappa_i = 0.0290, T = 65536. The programs check (C1) the eigenvalue; (C2) Lemma 4 <= h; (C3) the condition on pi; (C4) Lemma 2 at b = 0.515;
(C5), (C6) C kappa_h^((1-1/T)^2) e^(A+d) <= X and C kappa_i^((1-1/T)^2) e^(A+d) <= Y; (C7) 2S <= A; (C9) Lemma 2 with the same kappa for all smaller b. The programs take L = T. The left sides of C2, C5 and C6 decrease when L grows, so they hold for L = 2T, and for every larger side.
Then for each link e, sum over gamma touching e of |z(gamma)| e^((A+d)|gamma|) <= S <= A/2, and since gamma has at most 2|gamma| links, sum over gamma' incompatible with gamma of |z(gamma')| e^((A+d)|gamma'|) <= A |gamma|. This is the criterion of Kotecky and Preiss (1986, QUOTED) with a = A|gamma|, d(gamma) = d|gamma|.
So log Xi = sum of cluster weights phi(X), and adding one-plaquette sets of activity 0 (with a = 2A): sum over clusters X containing p of |phi(X)| e^(d||X||) <= 2A, ||X|| = total number of plaquettes.
A cluster with ||X|| < T leaves in each direction one of the T unit intervals unused, so it lies in a cut box. A cluster is link-connected, so its projection to each axis is a point or an arc that is not the whole circle; therefore no translation of the torus maps it to itself, its lift to Z^4 is unique up to translation, and links and incompatibilities are the same for the lift. Its weight is that of the lift, and it has exactly |Lambda| translates. Hence these clusters give |Lambda| times the same number for both cubes and cancel in 16 log Z(T^4) - log Z((2T)^4), as do the factors c^|P|.
The rest is at most (16 x 6 T^4 + 6 (2T)^4) 2A e^(-dT) = 384 A T^4 e^(-dT) < 2 x 10^-8 (C8). QED

**Smaller b (C9).** Up to b = 0.23 the suprema of g_h, g_i are at most sinh b and cosh b - 1 (note 1 - 1/c <= c - 1 <= cosh b - 1), which is below kappa_h, kappa_i, so the conclusion of Lemma 2 is trivial. From 0.23 to 0.515 the programs cover the interval by finitely many short intervals and bound the data on each. Both programs use that these increase with b: sinh(b|s|)/c(b), because |s| coth(b|s|) >= 1/b > c'/c for b < 2; ||f_i||_2, because I_(2j+1)(b)/I_1(b) does: the coefficients of (b/2)^(2m+1) are 1/((m-j)!(m+j+1)!) (0 for m < j) and 1/(m!(m+1)!); their quotient, the product over i = 1..j of (m-i+1)/(m+i+1), increases with m, and a quotient of two power series with coefficients >= 0 increases when the quotient of the coefficients does; and int |f_i| = 2 max_u [mu_b(|s| > u) - mu_0(|s| > u)],
mu_b = cosh(b s) dU/c(b), because cosh(bs)/cosh(b's) increases in |s| for b > b'.

## 5. The two programs

| | A: cert_a.py + z2_layer.c | B: cert_b.py |
|---|---|---|
| eigenvalue | cycle space; only additions and products of numbers >= 0, so rounding is a relative error below 10^-12 | spin space, gauge fixed; Walsh-Hadamard transforms, a priori rounding bound 4 x 10^-13 |
| result, bound on lambda_max | 1.137899497493 | 1.137899500385 (other test vector, 7 steps; both are upper bounds) |
| inequalities | ball arithmetic, 200 bits (python-flint) | rational numbers; series for exp, log, Bessel with remainders; integrals by upper and lower sums |
| Lemma 1 | generic enumeration of subsets | explicit lists of triangles, cycles, hubs |

Both end in RESULT PASS b = 103/200 (out/run_all.log). Margins: C2 0.034151 < 0.0347; C4 0.00015742 < 0.00015796 (full star); C5 0.28944 < 0.29; C6 0.037458 < 0.0375; C7 0.073711 < 0.07375; C8 1.8 x 10^-8; C9 14 intervals each.
Seven planted wrong inputs are rejected by both programs: b = 0.53; h = 0.0300; kappa_h = 0.2255; kappa_i = 0.0270; Y = 0.0340; lambda = 1.1370; one plaquette of the slice with doubled t_1 (eigenvalue 1.1667 in both).

Lemma tests (code/check_lemmas.py, CHECKED): Lemma 3 by complete enumeration on two sets of three cubes (15 and 16 plaquettes, 40 and 46 polymers), three values of (X,Y): smallest ratio in the claim (a) is 1.04; with C replaced by 1 (planted) it is 0.57.
The integral of |chi_(1/2)|, six factors on K4, is 0.512 (Monte Carlo; at most 0.44 in 20 random choices of the M_ij); Lemma 1 gives 0.577, the plain L^2 bound 1, and the false bound by the product of the means 0.374.
Re-run: see code/run_all.sh; about 5 minutes, 1.8 GB.

## 6. What limits the range, and what survives at medium coupling

**What would extend it (CHECKED, same formulas in floating point).**
| Change | b reached |
|---|---|
| as certified (best parameters) | 0.516 |
| star constant 2% better (true K4 value 0.512 in place of 0.577) | 0.527 |
| h three times smaller | 0.588 |
| both | 0.599 |
| h = 0 and the better star constant | 0.74 |

The largest loss is Lemma 4: at t = 0.29 it gives h = 0.034, while the leading order is 12 t^6 = 0.007. The loss comes from the difference quotient and from surfaces wound around the sides 2, 2, 3. The slice 2 x 3 x 3 would need 2^37 states (2^34 in the trivial winding sector), 2 x 2 x 4 needs 2^30 in that sector, about 8 GB per vector.
- **End of this method.** Its Z2 comparison needs kappa_h(b) < 0.4142, where the self-dual point of 4D Z2 gauge theory lies. With the present star bound this means b < 0.94, with all other costs put to zero. More generally the criterion used here, sum over polymers at a link of |z| e^((a+d)|gamma|) <= a/2 with one constant a, fails from b = 1.21 on for every a > 0 and d >= 0 (CHECKED: the lower bound 12 c_6 e^(6(a+d)) + 180 c_10 e^(10(a+d)) of [BH] Prop. 121(a) exceeds a/2 there). The proposition itself states 1.205 for a <= 1/2 and 1.28 for every a > 0, both with d >= 13/2500. Criteria with other weights are not excluded by this.
  So **this expansion, with one constant a, does not reach the crossover near 2.2.** Between about 1 and 2.2 the certificate has to use signs or positivity of the real SU(2) measure.
- **T = 2 at b near 1.1.** Not done. By 2. it needs the logarithms of Z on 2 x 4^3 and 4^4 (768 and 1536 plaquettes) with absolute error 0.01, where u = 0.26. Enumeration of all closed clusters up to about 16 plaquettes would be accurate enough (MODEL), and it is feasible; what is missing is a bound for the rest of the series at that coupling.
- **Effect on the ladder.** The base of (Tr) moves from 0.3626 to 0.515, that is (0.515 - 0.3626)/0.172 = 0.9 of a rung. The count of rungs in LADDER section 4 does not change in any useful way.

## 7. Self-review

- First points for a referee: Lemma 3 (a), the choice of l(p) and the Jensen step; Lemma 2, the order of integration on the cut torus; Lemma 4, the use of sides 2 and 3 (two different links join the same two sites when a side is 2; both programs keep them apart); Lemma 1, K4 minus an edge.
- The test needs cubes only; the unequal box P is covered through P <= D. The translation argument in Lemma 4 uses equal sides.
- T = 65536 is a convenience: d = 0.001 makes it large. A smaller T costs range.
- QUOTED facts used: Kotecky-Preiss, Griffiths-Kelly-Sherman, Harris, Collatz-Wielandt, positivity of the Z2 transfer matrix. The Lean theorem is used only to turn the test into the gap.
- Not used: the loop-equation bounds of ../wilson-form.
