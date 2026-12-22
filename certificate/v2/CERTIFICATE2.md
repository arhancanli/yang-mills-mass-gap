# CERTIFICATE 2: the box test for 4D SU(2) on large periodic boxes, up to 0.685, and what stops each method

Lane certificate/v2, 22 and 23 Dec 2026 (+04). PROVED = argument here plus finite checks by two programs. **NOT refereed.** QUOTED = theorem or claim of others. CHECKED = floating point or Monte Carlo, evidence only. ESTIMATE = rough. b = 4/g^2, weight exp(b s_p), s_p = (1/2) Re tr U_p. [C1] = ../CERTIFICATE.md, whose notation and Lemmas 1 to 3 are used. No novelty is claimed.
**Nothing here concerns the continuum or large b.** The lane stopped here on purpose: its method cannot reach 0.8138 (section 6), and that is the range others already claim.

## 0. Result

D(T;b) = 16 log Z(T^4;b) - log Z((2T)^4;b), P(T;b) = 2 log Z(T,2T,2T,2T;b) - log Z((2T)^4;b) <= D(T;b). The test asks for D <= 1/46.

**Theorem 1.** For every b in the range, and for T as given and every larger power of 2:

| T | range | bound on D at this T |
|---|---|---|
| 2048 | 0 <= b <= 0.63 | 0.0072 |
| 4096 | 0 <= b <= 0.65 | 0.0052 |
| 131072 | 0 <= b <= 0.685 | 5.4 x 10^-7 |

Consequence, as in [C1]: on the spatial cube of side 2T, log(x_1/x_2) >= -log(e^D - 1)/T, that is 0.0024, 0.0012 and 1.1 x 10^-4; `gap_of_two_cubes` (Lean) then gives a gap on all cubes of side 2^k T.

**Place among other results** (read as texts, none refereed, no code of theirs was run).

| Source | Statement | Range |
|---|---|---|
| J. C. da Silva Junior, Zenodo 25303933, 16 Dec 2026 | the same test on periodic boxes, below 10^-4 for sides at least 4 x 10^7 | b <= 0.6246 |
| Y. Yan, Zenodo 24245672, 15 Nov 2026 | unique infinite-volume state, decay, gap; area law | b <= 0.672487 |
| H. T. Rajabu, Zenodo 25434121, 11 Dec 2026 (supplement read, earlier parts not) | gap in the state with free boundaries; not for periodic boxes | b <= 0.81379 |
| ../../seeds/SEEDS.md (this project, not refereed) | the test on 2 x 4^3 | b <= 0.77 |
| here | the test on periodic boxes from side 2048 | b <= 0.63 to 0.685 |

So Theorem 1 has a larger b, and boxes 300 to 20 000 times smaller, than the periodic result of da Silva Junior. It does **not** have the largest b for a lattice gap: Rajabu and SEEDS go further.

## 1. What is new against [C1]

1. No Kotecky-Preiss criterion. The partition functions of all sub-regions are positive, and this gives a recursion for their ratios (section 5). It needs sum |z| x (number of links) < 1 in place of sum |z| e^(a x size) <= a/2.
2. The free energy of the Z2 comparison model comes from a helical torus with 2^23 states in place of the slice 2 x 2 x 3 with 2^25; its error at t = 0.39 is more than ten times smaller (CHECKED).
3. A growth inequality replaces the plain difference quotient.
4. All costs are charged site by site, by the type of the corner at the site.
5. Integer plaquettes whose links are already used by half-integer ones are summed, not bounded one by one.

Credit: ratio recursions are standard for hard-core gases; da Silva Junior uses one for a gas of loops, with positivity of the backtracking loops. The polymers and the split into spins are those of Bhattacharjee et al. (preprints.org 202611.1282 v4).

## 2. The Z2 comparison model

W_t(Q) = sum of t^|H| over even H in Q (each link in an even number of plaquettes of H) = average over spins of prod (1 + t s_p). For the torus Lambda of side L (L = T or 2T): P(t) = probability that a given plaquette is in H, psi(t) = log W_t(Lambda)/(6 L^4). QUOTED: Griffiths-Kelly-Sherman (GKS): correlations are >= 0 and increase with t and with Q. So all probabilities below only decrease when Lambda is replaced by a subset.

**Lemma 1 (double covers).** If X' is a double cover of X, then W(X') <= W(X)^2.
Proof. Write the spins on the two lifts of a link e as s_e and s_e n_e. The two lifts of a plaquette p carry s_p n(A) and s_p n(A^c), A a set of links of p. Their product of factors is 1 + t^2 n(p) + t s_p (n(A) + n(A^c)): equal to 1 + t^2 + 2 t e_p s_p with a sign e_p if n(p) = 1, and to 1 - t^2 if n(p) = -1. For two separate copies the same holds with e_p = 1. At fixed n the average over s is a sum over even sets, largest when all e_p = 1. QED

**Lemma 2 (helical torus).** Let T be a power of 2, g = (6,9,10,11), and let Z_T be the complex with sites Z/T and links n -> n + g_i. Then psi(t) <= (1/6)[log lambda_g(t) + 23 (log 2)/T], where lambda_g is the spectral radius of the one-site transfer matrix M on the 2^23 mod-2 cycles of the link window.
Proof. x -> g.x maps the torus onto Z_T; the kernel is a finite abelian 2-group, so the map is a tower of double covers. By Lemma 1, W(Lambda) <= W(Z_T)^(T^4/T), and W(Z_T) = Tr M^T <= 2^23 lambda_g^T since M >= 0. The side 2T is treated with Z_2T. QED
log lambda_g <= (1/G) log max (M^G v)/v for every v > 0 (Collatz-Wielandt).

**Lemma 3 (lower bound).** psi(t) >= (1 - 4/T)^4 (1/6) log R(t), R(t) = W_t(26 cubes)/W_t(22 cubes): the four cubes with smallest corner 0 and the 22 later cubes that share a plaquette with one of them; the 22 cubes are the later ones alone.
Proof. Remove the sites in lexicographic order. The ratio at a site is an average of a product of factors with coefficients >= 0, so by GKS it is at least its value for the finite set. QED

**Lemma 4 (growth).** d log P/d log t >= (1 - P)(5 - 20 P).
Proof. P = t m/(1 + t m), m = <s_p> without p. d log m/d log t is the sum over q of [prob(q in H given boundary dp) - prob(q in H)], and every term is >= 0 by GKS. Keep the 20 plaquettes that share a link with p. The first probabilities add up to at least 4, because each of the four links of p lies in an odd number of plaquettes of H; the second ones to at most 20 P. QED
Hence, if Y = Pbar (t_1/t)^5 < 1/4, k = (1 - Y)(5 - 20 Y), and psi(t_1) - psi(t) < Pbar ((t_1/t)^k - 1)/k, then P(t) < Pbar. (Otherwise P(s) >= Pbar (s/t)^k on [t,t_1].) This is check **E2**.
Write h = 3 Pbar: a touched link lies in at least two plaquettes of H, so prob(link touched) <= h.

## 3. Polymers and their size

exp(b s_p) = c(b)(1 + f_h + f_i) as in [C1]. For a set Lambda' of links let Xi(Lambda') = int of the product of e^(b s_p)/c(b) over the plaquettes with all links in Lambda'. **Xi(Lambda') > 0.** Expanding, Xi is a sum over families of link-disjoint closed connected gamma = (H,I), H even.

**Merging.** Fix (H,I). Let N* be the plaquettes outside H whose four links all lie in links of H. Let I_1 = I minus N*, and K_1..K_m the link-connected parts of (H,I_1). A plaquette of N* is *joining* if its links lie in different K's. Go through the joining plaquettes in a fixed order and keep in T those of I that join two parts not yet joined. The sets J in N* for which (H, I_1 + J) is connected are the disjoint union, over T, of the intervals from T to T + R(T): all J that contain T and no plaquette of X(T), where X(T) = the plaquettes not in T that would have joined at their turn. So the polymers become gamma = (H, I_1, T) with activity
  z(gamma) = int prod_H f_h prod_(I_1 + T) f_i prod_R(T) (1 + f_i),
where R(T) is everything else in N*. The set of links E(gamma) does not change. Put |gamma| = |H| + |I_1| + |T|. As H + I_1 + T is closed, |E(gamma)| <= 2|gamma|.

**Lemma 5 (size).** Let K(ty) be the bound of [C1] Lemma 1 for an assignment ty of labels to the edges of K4: h (|f_h|), i (|f_i|), m (cosh(b s)/c: mean 1, fluctuation f_i). At a site v let G_v be the labelled corners of gamma; every other corner whose two links both carry h also gets the label m. Then
  |z(gamma)| <= e^(38 |gamma| log cosh(b)/L) prod_v [prod over the 16 orthants o of K(G_v in o)]^((1 - 1/L)^4/16).
Proof. As [C1] Lemma 2, for each of the 16 orientations, then the geometric mean. A cut leaves a site intact in a fraction (1 - 1/L)^4 of cases; there Lemma 1 of [C1] is used. At the other sites the integral is at most cosh(b)^6, because |f_h|, |f_i| <= 1. The merged factor may exceed 1; Hoelder costs at most cosh(b)^(3/L) for each such plaquette. There are at most 2|gamma| of them and at most 4|gamma|/3 sites: 3 x 2 + 24 x 4/3 = 38. The extra labels m only increase K. QED
Any label i on a corner between two h-links is allowed. The data (mean, rho, sigma, sup) at the top interval [b - 1/4000, b] dominate those of all smaller couplings (**E8a**), so one table serves for all of them.

## 4. Comparison

Given w_H with weight t^|w_H|, let every other plaquette be in w_I independently, with probability pi_d if all its links are touched by w_H, and pi >= pi_d otherwise. mu, *core* and components are as in [C1] Lemma 3; the choice of pi_d does not affect which sets are closed.

**Lemma 6.** l = -log(1 - pi), l_d = -log(1 - pi_d), B = 1 - (1 - pi)^5, x_k = B^k + h(1 - B^k). Then
  mu(gamma is a component of the core) >= t^|H| pi^|I_1| pi_d^|T| exp(- sum_v cost_v),
  cost_v = -(1/2) log(1 - min(3d, n/2, 8) Pbar) + a_H #(open, both links h, connected by h-corners at v) + a_D #(open, both h, not connected at v) + a_X #(open, a link without h) + a_B #(half corners).
Here F_v = links of gamma at v, d = |F_v|; an open corner has both links in F_v and is no corner of H, I_1, T; a half corner has exactly one link in F_v; n = number of corners at v that meet F_v. The numbers a must satisfy
  2a_H + 2a_B >= l x_1, a_H + 2a_B >= l x_2, 4a_B >= l x_2, 2a_B >= l x_3; 2a_X + 2a_H, 3a_X + a_H, 4a_X >= l; 2a_D + 2a_H, 3a_D + a_H, 4a_D >= l_d; a_D, a_X >= a_H (**E3**).
Proof. (i) w_H = H + H' with H' away from E(gamma): the factor is W(Q)/W(Lambda) = exp(-tau(E(gamma))), tau(F) = -log prob(no link of F touched). By GKS the increments of tau decrease, so tau is submodular, and since each link has two ends, tau(E) <= (1/2) sum_v tau(F_v). A touched link of F_v gives at least two corners of H that meet F_v, and a touched site at least three corners: prob <= min(3d, n/2, 8) P.
(ii) Plaquettes outside gamma with all links in E(gamma), not merged, must be absent. If one of the four links carries no h, the cost is l, and at least two corners contain such a link. If all carry h, the plaquette is in X(T), costs l_d, and its links lie in at least two different parts, so at least two corners have links that are not connected at their site.
(iii) A plaquette p with 1 <= 4 - k <= 3 links in E(gamma) must not be in the core. If it is, p is in w_I and each of its k outer links is touched by H' or lies in one of five other plaquettes of w_I, different for different links. So the conditional probability is at most pi X, X = prod (1 if touched, else B), with mean <= x_k. The events "p not in core" are decreasing: Harris, then log(1 - pi X) >= X log(1 - pi) and Jensen. The cost is l x_k. Counting corners: k = 1: 2 open, 2 half; k = 2: 1 open, 2 half, or 4 half; k = 3: 2 half. QED

**Lemma 7.** mu(core touches e) <= S := h + 15 pi^2 x_3. (As [C1] Lemma 3 (b).) For the sum over all polymers through e other than cubes, S may be replaced by S_n := S - 12 t^6 (1 - 25 Pbar - 48 pi x_3).
Proof of the second part. A cube with H = its six faces is a component with probability at least t^6 (1 - 25 Pbar)(1 - 48 pi x_3): no plaquette of N* exists, 48 plaquettes share one link with it, and every even set that meets its links has weight >= 1 if these 48 get weight 1/2 and the faces 1/6. QED
Closed connected sets with at most 9 plaquettes are cubes (**E7**, enumeration), so every other polymer has |gamma| >= 10.

**Site inequality (E8b).** For each of the closed site types (22.6 million up to symmetry): log of the bound of Lemma 5 at the site + cost_v + (d/2) log r + (|G|/4)(38 log cosh(b)/L - log rho) <= [n_h log t + n_i log pi]/4, with log pi_d in place of log pi for corners i between two h-links. Multiplying over the sites gives, for every polymer,
  **|z(gamma)| r^|E(gamma)| <= rho^|gamma| mu(gamma is a component of the core).**  (1)

## 5. From (1) to the test, without a cluster expansion

For e in Lambda' put r_L'(e) = Xi(Lambda' minus e)/Xi(Lambda') > 0. Then
  1/r_L'(e) = 1 + sum over gamma through e, E(gamma) in Lambda', of z(gamma) prod_(j>=2) r_(L'_j)(e_j),  (2)
where e = e_1, e_2, ... are the links of gamma and L'_j = Lambda' minus e_1..e_(j-1).

**Lemma 8.** If r - 1 >= rho^10 S_n (**E4**), then r_L'(e) <= r for all Lambda', e.
Proof. Induction on the number of links. In (2) all products are > 0, and cubes have z = sum over n of the same parity of (n+1)^2 (I_(n+1)/I_1)^6 > 0. By (1) the rest is at least -rho^10 S_n/r >= -(1 - 1/r). QED

**Lemma 9.** Let q = 132 Z_c r^12 e^(3 nu/2) + S_n max_(m>=10) (2m-1)(rho e^(nu/4))^m < 1 (**E5**), Z_c = sum_(n>=1) (n+1)^2 (I_(n+1)/I_1)^6. If two regions, possibly in different tori, agree in the box of radius n around e, then |1/r - 1/r'| <= M e^(-nu n), M = 2S/(1 - q).
Proof. In each unit slab [k,k+1] of direction i that a closed set meets, its i-links have degree >= 2 in the graph formed by its plaquettes, so it has at least 4 plaquettes there. So a polymer through e that leaves the box has |gamma| >= 4(n+1), and another link e_j of gamma has distance at most |gamma|/4 from e. Compare (2) for the two regions term by term: |prod r_j - prod r_j'| <= r^(k-2) sum_j |r_j - r_j'| and |r_j - r_j'| <= r^2 |1/r_j - 1/r_j'|. By (1) this gives d_n <= sum |z| r^|E| sum_j d_(n - floor(|gamma|/4)) + 2S e^(-nu n) <= (q M + 2S) e^(-nu n) = M e^(-nu n). For n <= 0, d_n <= 2S. QED

**Proof of Theorem 1.** Remove the links of the torus in the order of independent uniform times. So log Xi(torus)/L^4 = sum over 4 directions of the mean of -log r_L'(e), Lambda' random. For the sides T and 2T couple the times in the box of radius T/2 - 1 around e: the difference is at most 4 r M e^(-nu(T/2 - 1)). The powers of c(b) cancel. So |D| <= 64 T^4 r M e^(-nu(T/2 - 1)) (**E6**). All conditions improve when T is doubled, since nu T > 8. QED

## 6. What limits each method, and the best combination

| Method | Where it stops, and why |
|---|---|
| da Silva Junior | **b = 2/3.** Loops with backtracking on a six-regular graph need 6b/4 < 1, and so does his single-link step (his Remark 4.2). Actual end 0.6246: the sum over the second colour of links reaches 0.994 |
| Yan | **b = 0.6725**, where the edge-pair row for six neighbours is 1. Larger blocks move it. But the criterion is uniform in the transports, and these include the identity, so it cannot pass the transition of the O(4) ferromagnet on that graph (for Z^3 near 0.93 to 0.94, value from memory, not checked) |
| Rajabu | **b = 0.822**, where u = I_2(b)/I_1(b) = 1/5. One loop is counted by non-backtracking walks, growth 5 per step, before the balance of the third colour is used. The published end 0.81379 has u = 0.198 |
| Here | (a) absolute values: a half-integer plaquette costs at least int |f_h| = 1.68 u, while a cube has only 1.26 u (4u^6). (b) The comparison needs about t (1 - h(t))^2 <= 0.34 even with the true h (Monte Carlo): so **b < 0.83 without any other cost, about 0.80 with them** (ESTIMATE), and 1.04 if h were 0 (int |f_h| = 0.4142 there). (c) Dense site types cost about 1.8 u. We are at 0.685 |
| Any sum of |z| with (2) | cubes and pairs of cubes give 528 u^6 + 13680 u^10 < 1, so b < 1.46. The older criterion with one constant stops at 1.21 |

**Our method cannot reach 0.8138.** With the exact h and a better K4 constant it would end near 0.80.

**The combination that goes furthest (ESTIMATE, not proved).** Integrate two of the four colours of links exactly, with signs, as all three authors do, but do not count walks: count with the Z2 comparison, which knows the balance of the other colours.
- For plaquettes of spin 1/2 the exact integral over two colours is u^|H| times a sum over pairings at the links, each loop giving at most 4. Averaged over the pairs of colours this gives |z(H)| <= (k_0 u)^|H| prod over links of c(k)^(1/2), k = number of plaquettes at the link, c(2), c(4), c(6) = 1, 2, 5 (Catalan numbers), k_0 = 4^(1/6) = 1.26 for cubes; for flat pieces up to 1.36 may be needed.
- c(k)^(1/2) <= 5^((k-2)/8), so |z(H)| <= (5^(1/2) k_0 u)^|H| x 0.669^|E(H)|. That is a **Z2 gauge theory with links present with probability 0.669**, at t = 2.8 u. GKS holds for it, and its presence variables satisfy the FKG condition.
- Comparing energy and entropy, this model leaves its small-coupling phase at t about 0.75 to 0.85, that is u about 0.25 to 0.30: **b about 1.0 to 1.2**. The slack is large at sparse surfaces, where the cost is the true 1.26 u.
- Missing: (i) the same bound with spins 1 and higher; (ii) a certified touching probability for the diluted model (Lemma 1 has to be extended to it); (iii) site types as in Lemma 6.

**Between about 1.2 and 2.2** no expansion with absolute values can work: at 1.46 the ratio criterion fails on cubes alone with their exact activities. The test at T = 2 is false above 1.3 to 1.4 (SEEDS). What must replace it is a certified computation on a slice of side 3 or 4 with the signs kept: an upper bound for Z by a truncated transfer matrix (seeds/), where a large-box expansion can at best supply the bound for the discarded states.

## 7. Programs

Program A (cert2_a.py; ball arithmetic; helical_a.c on cycles; star_max_a.c). Program B (cert2_b.py; rational numbers; helical_b.c on spins; star_max_b.c, another enumeration, 131.9 million types; even sets counted by another route). Three parameter files.

| Check, T = 131072 | A | B |
|---|---|---|
| E1 (1/6) log lambda at t_1 = 0.37 | 0.002143040500 | 0.002143040632 |
| E2 | 0.00079935 < 0.00080418 | same |
| E4 | 0.0217063 < 0.0218 | same |
| E5 q | 0.90455 | same |
| E6 | 5.3846 x 10^-7 | same |
| E8b | -0.0272731 < -0.0226157 | -0.0271432 < -0.0226157 |

On equal input the two site maxima agreed to 12 digits (before pi_d and a_D were added), and the two free energies to 11 digits on small windows, also with a planted defect. All three parameter sets: RESULT PASS in both. Eleven planted wrong inputs (b = 0.70; smaller pi, pi_d, P, psi_1, r, a_H, nu, T; larger rho; one plaquette with doubled t) are rejected by both.
CHECKED (check_lemmas2.py): Lemma 6 by complete enumeration on two sets of three cubes, smallest ratio 1.40; without the site costs 0.952, so the costs are needed. These sets are too small to contain a joining plaquette. The partition into intervals: 2875 intervals in 300 random hypergraphs, none wrong. Lemma 1: 44 cases, no violation. One cube at b = 0.69: int prod |f_h| = 5.38 x 10^-4, bound 5.81 x 10^-4. Monte Carlo (8^4): P(0.35) = 0.0096, against Pbar = 0.0116 at t = 0.3484.
Re-run: `PY=... BIN=some temporary folder sh code/run_all.sh`, about 15 minutes, 1 GB.

## 8. Self-review: where a referee should look first

1. **The joining plaquettes.** A first version of this file merged them silently and passed at b = 0.69. That was wrong: an integer plaquette can connect two half-integer parts. The interval partition, pi_d and a_D repair it, and the range fell to 0.685. No numerical test covers this part.
2. Lemma 6 (i), submodularity and "each link has two ends"; (iii), the use of h for H' in the region Q.
3. Lemma 2: the kernel is a 2-group only for T a power of 2; hence the restriction in Theorem 1.
4. Lemma 9: the slab count, and that both tori use the same constants.
5. Lemma 5: the factor for the merged label.
6. QUOTED: GKS, Harris, Collatz-Wielandt, [C1] Lemmas 1 and 2 (refereed there).
