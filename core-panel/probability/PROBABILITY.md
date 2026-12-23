# PROBABILITY: averaged curvature, sharp thresholds, response in b

Panel member "probability", 23 Dec 2026, 10:38 (+04). PROVED = full argument here, NOT REFEREED. QUOTED, CHECKED (floating point), MODEL, OPEN as marked. No novelty is claimed.
Weight exp(b S), S = sum of s_p, s_p = tr U_p/2; P_T(b) = 2 log Z(T;(2T)^3) - log Z(2T;(2T)^3); ' = d/db; T dyadic. In 2D: boxes T x 2T and 2T x 2T, S = sum of s_x.s_y.

## 0. Verdict

1. **None survives as a method for the open statement.** Averaged curvature dies by an exact mean value. Sharp thresholds push in the wrong direction: a gap at every b is the ABSENCE of a sharp threshold.
2. **One statement is left, (S): b P_T'(b) >= s_0 as long as P_T(b) >= 0.058.** With a bound the text already gives (P bounded at one physical size) it implies a lattice gap at every large b (Theorem 3, PROVED). Photons satisfy (S), so (S) alone is not a gap. It is proved here only for the O(N) model at N = infinity.
3. The hard region of (S), sizes from 1/m upwards, is the old wall, and (S) does not give the exponent that form 2 needs. I have no method for it.

## 1. Idea 1: curvature averaged along the Langevin path

*Statement.* Langevin dynamics on SU(2)^links relaxes at least as fast as E exp(-int c(X_s) ds) decays, c = local curvature term, X = the path: an average where Shen-Zhu-Zhu ask a supremum.
*Uses* the positive Ricci curvature of S^3. *Not the open statement:* one scalar mean decides. *Filter at risk:* rare fields.

**1.1 Without absolute values it is the gap itself. PROVED (Hodge).** With L = Delta + b grad S.grad and Box its operator on 1-forms, the eigenvalues of -L are those of Box on exact forms. On U(1)^links Box has bottom 0 at EVERY b, also b = 0, because H^1 is not 0: U(1) is excluded by topology, the wrong reason.

**1.2 With absolute values it fails at weak coupling. PROVED.** |exp(-t Box) w| is bounded by a scalar semigroup of (field, walker) with potential c. That process is reversible for (Gibbs) x (counting measure), so the bottom of its generator is at most mean(c). Hence **mean(c) > 0 is necessary**, and it is one local observable (u = mean of s):

| | c | mean of c | pointwise range | averaged range at most | b -> infinity |
|---|---|---|---|---|---|
| O(3), 2D | 1 - b sum_y (1 - s_x.s_y) | 1 - 4b(1-u) | b < 0.125 | b < 0.276 | -1 |
| SU(2), 4D | 2 + b sum_(p at l) s_p - 18b | 2 + 6bu - 18b | b < 1/12 = 0.0833 | **b < 0.1122** | -2.5 - 12b |

(CHECKED, curv.py.) The gain in 4D is a factor 1.35, far below the certified 0.91. Reason: by equipartition b sum_y(1 - s_x.s_y) -> n on S^n, against the Ricci curvature n - 1. The thermal energy cancels the curvature of the group at leading order; what separates S^1 from S^2 appears only after a sum over scales.
The term -12b is the curl-curl operator taken in absolute value; a gauge-fixing drift should reduce it to -const b^(1/2), same sign (MODEL).

**1.3 Typical contraction proves nothing. PROVED.** 2D XY driven by projected planar noise: a small displacement has a drift of sum zero and a martingale part, so E sum_x delta_x(t) is constant at every b, massive or not, although a single rotor contracts almost surely at rate 1/2.

**1.4 What replaces the susceptibility?** No susceptibility of a fixed local gauge-invariant field. Photons on L^4: the covariance operator of F has norm 1/b for all L, the relaxation time is 1/(4b sin^2(pi/L)) (0.50, 1.71, 6.57, 104 over b at L = 4, 8, 16, 64).
Bauerschmidt-Dagallier can use one scalar because a correlation inequality puts the worst covariance at zero field. The exact averaged identity for two slices is in the literature (Gounder-Schmidt, PAPER 7.1) and equivalent to form 1. New in the last three months: a log-Sobolev inequality at every b in TWO dimensions (Piazza-Shen, arXiv:2610.35286; abstract read). **Closed.**

## 2. Idea 2: P as the probability of an event, and sharp thresholds

*Statement.* e^(-P) is the probability that two independent copies of the thermal slice system are in the same level; sharp-threshold theorems turn "not small" into "small" in a narrow window of b.
*Uses* positive weights (theta = 0). *Not the open statement:* the input would be weak. *Filter at risk:* any model with a transition.

**2.1** Sharpness (decay at every b < b_c is exponential) is already the doubling theorem of the paper. Open is b_c = infinity, which sharpness theorems do not decide.

**2.2 Proposition 1. PROVED.** Let [0,b_c) be the largest interval on which P_T -> 0. (i) If b_c is finite, the slopes P_T'(b) at points with P_T(b) in [0.029, 0.058], b < b_c, are unbounded. (ii) If these slopes are bounded for b <= B, uniformly in T, then b_c > B. (iii) If b_c > B, no point with b <= B lies in the band once T is large.
Proof. (i) If P_T(b_c) < 0.058 for one T >= 256, continuity and the criterion give P -> 0 near b_c, a contradiction. So P_T(b_c) >= 0.058 for all large T, while P_T(b_0) < 0.029 for b_0 < b_c and T large. The mean value theorem gives a slope >= 0.029/(b_c - b_0) in the band; let b_0 -> b_c. (ii) follows. (iii) Compactness. QED
**So a gap at every b is a coarse threshold,** and theorems that produce large slopes (Russo-Talagrand, Friedgut-Kalai, OSSS) can only argue for a finite b_c. The upper bound on slopes that is needed is (V)/(F) of ../variance and ../gap-flow: open, a restatement.

**2.3 Proposition 2. PROVED relative to the text.** No inequality P_T' >= k_T phi(P_T), phi > 0 continuous, k_T -> infinity, holds for all large T and b.
Proof. At a fixed physical size where the box does not pass, P_T tends to a finite, continuous, positive function of the unit-scale coupling. Between two points b_1 < b_2 of its window int dP/phi(P) stays bounded, but k_T (b_2 - b_1) does not. QED   In particular a gain log T is false: b is marginal, and sharp thresholds are the mark of a relevant parameter.
**2.4** The OSSS form P' >= const is false too: at fixed T, P_T = (3/2) log b + log log b + O(1) (BOXNUMBER Theorem 3), so a lower bound s(b) for all b has int^b s <= (3/2) log b + log log b + C. The strongest possible weight is of order 1/b. This leads to section 3.

**Test: slope P' at P = 0.058.** 2D Ising, exact, T = 4 to 64: 1.23, 1.99, 3.63, 6.98, 13.9 (sharp, like T). O(3), T = 2, 4, 8: 0.79, 0.48, 0.63; O(2): 0.96, 0.64, 1.83 (Monte Carlo, coarse grid, errors up to 0.3 at T = 8). 4D SU(2) at P = 1 (response-mc): 8.4(1), 18.2(7), 25.9(2.0) at T = 2, 3, 4, still growing; it must level off if the gap stays open. Nothing at these sizes shows that it does. **Closed.**

## 3. Idea 3: does the running exclude the plateau on average? The response bound (S)

> **(S)** There are s_0 > 0, B_0, T_0 such that for T >= T_0, b >= B_0:  P_T(b) >= 0.058 implies b P_T'(b) >= s_0.
> **(U)** There are sigma, C, B_1: for every b >= B_1 some dyadic T(b) <= e^(sigma b), T(b) -> infinity, has P_(T(b))(b) <= C.

(U) is one physical size in an asymptotically free theory. At the bare couplings of the construction it follows from the finite limit of P at one R_0, for every sigma > 2.692 (relative to the text; that these couplings fill all large b I did not check). C may be huge.

**Theorem 3. PROVED.** (S) and (U) imply, with r = exp(-(C - 0.058)/s_0), C > 0.058: for all large b' some box T <= e^((sigma/r) b') has P_T(b') <= 0.058, hence a lattice gap at every large b' with length at most const e^((sigma/r) b').
Proof. Put b = b'/r, T = T(b) and suppose P_T(b') > 0.058. By (S) P_T increases wherever it is >= 0.058, so it stays above 0.058 on [b',b]. Integrating, P_T(b) >= P_T(b') + s_0 log(b/b') > C, against (U). QED
*Weaker hypothesis, same proof:* P_T(b) - P_T(b') >= s_0 log(b/b') - K for b > b' with P_T(b') > 0.058 (then C + K for C). Intervals with the wrong sign are allowed.
*Extremal example:* U(1) without monopoles, P_T = (3/2) log b + c(T): (S) with equality, no gap, because (U) fails. (U) is the only place where asymptotic freedom enters. *The weight 1/b is the border:* with s(b), int^infinity s < infinity, P may stop at a plateau.
*In scales:* from b to rb at fixed T the physical size doubles about 3.9(1-r)b times, and P must fall by a constant. A mean fall of order 1/b per doubling is enough for a gap at every b. *Limit:* form 2 needs sigma/r < 4.0376, that is C < 0.058 + 0.405 s_0 (0.67 at s_0 = 3/2); otherwise the open statement is NOT reached.

| Theory | (S) | (U) | gap |
|---|---|---|---|
| U(1), 2D XY, large b | true, s_0 up to 3/2, 1/2 (MODEL, agrees with the tests) | false, P ~ log b | no |
| Z_2 gauge, 2D Ising below T_c | **false**: slope -> 0 or negative | - | no |
| SU(2) with massless adjoint matter, infrared fixed point | false (plateau) (MODEL) | true | no |
| SU(2) x U(1), U(1) at a fixed charge | false (P >= photon part, slope -> 0) | true | no |
| 5D, massless phase | true at large b (MODEL) | false | no |

*Most dangerous filter: a massless spectator* (line 4). There the coupling runs and P still has a plateau. So running alone excludes nothing, and any argument for (S) that survives multiplication by a factor independent of b is wrong.
*Earlier files:* (E) of BOXNUMBER asks a sign along the trajectory; (S_q) of TARGET a fixed fall per doubling, equivalent to the open statement. (S) lies between them. Its sign part belongs to those files and is not attacked here.

**Test: b P'(b), Monte Carlo (one author, two exact zero-mean checks).**
- O(3), T = 8, b = 1.2, 1.6, 2.0, 2.4, 4, 6: 5.04(10), 3.15(15), 1.89(13), 1.38(12), 1.35(14), 1.00(15); limit 1.
- O(2), massless above b = 1.12, same b: 0.91(6), 0.63(7), 0.54(8), 0.51(7), 0.38(9), 0.60(10); limit 1/2. **(S) holds in a massless phase.** Near P = 0.058 both models give only 0.12 to 1.2.
- 2D Ising, exact, 1.1 K_c, T = 2, 4, 8, 64: -0.28, -0.52, -0.70, 0.00. (S) fails, as it must.
- 4D SU(2), T = 2, b = 1.6, 2.3, 2.8, 3.5, 5, 8: 1.93(30), 26.3(6), 7.7(4), 4.8(3), 4.1(3), 3.4(3); limit 3/2 from above. No contradiction; the box is too small to test sizes 1/m at large b.
- 4D U(1), T = 2, b = 0.9, 1.05, 1.3, 2, 4: 61.3(1.4), **-8.6(6)**, 1.34(32), 1.79(17), 1.57(18); limit 3/2. Just above its transition (b near 1.01) the sign FAILS: a homogeneous coupling, reflection positivity and positive weights do not give it.

## 4. The first lemma, in the one asymptotically free model where I can prove it

**Lemma 4. PROVED.** O(N) model at N = infinity, d >= 1, boxes T x W and 2T x W, W = (2T)^(d-1), p = lim P/N. Let m_1, m_2 be the saddle masses (b = G_i(m_i^2), G_i the lattice propagator at 0), 2 sinh(w_q/2) = (m_1^2 + q^2)^(1/2), q^2 the lattice momentum square, w = w_0, y = Tw. Then p' = TW (m_1^2 - m_2^2) and
> **b p' >= (m_2/m_1)^2 (2 tanh(w/2)/w) y/(2 sinh y).**  Also p <= sum_q log coth(T w_q(m_2)/2).

Proof. The mean bond is 1 - (1/b - m_i^2)/(2d), which gives p'. Summing over time momenta, G_1(m^2) = W^-1 sum_q coth(Tw_q/2)/(2 sinh w_q); G_2 has coth(Tw_q). As coth(x/2) - coth(x) = 1/sinh x, G_1 - G_2 = D := W^-1 sum_q 1/(2 sinh w_q sinh Tw_q) > 0. So G_2(m_2^2) - G_2(m_1^2) = G_1(m_1^2) - G_2(m_1^2) = D(m_1^2).
G_2 is convex and decreasing with |G_2'(m^2)| <= G_2(m^2)/m^2, so D(m_1^2) <= (m_1^2 - m_2^2) b/m_2^2. Keep q = 0 in D and use m_1^2/(w sinh w) = 2 tanh(w/2)/w. Last claim: log Z_i/N = const V_i + min over m^2 of f_i, f_i = b V_i m^2/2 - (1/2) sum_k log(m^2 + k^2); insert m_2 in 2f_1 - f_2. QED

*Consequence.* p >= theta bounds T m_2 (up to lattice corrections), and then the lemma gives a positive constant if m_2/m_1 is bounded below. (m_2/m_1)^2 >= 1/4 holds whenever A := m_1^2 sum_(q not 0) T/(sinh w_q sinh Tw_q) <= 2 (compare the momentum sums of the two boxes at masses m_1^2/4 and m_1^2; the zero modes leave 2/m_1^2).
CHECKED, d = 2, 3, 4, 12 sizes, b = 0.05 to 30: A <= 1.56, (m_2/m_1)^2 >= 0.475, the lemma holds with a factor 2.02 to spare; smallest b p' where p >= 0.1 in d = 2, T >= 16: 0.51.
*Extremal example:* b -> infinity, one global mode, b p' = 1/2. *What does the work:* the field sees the box only through one mass, and a shorter box has a larger mass. (The sign alone is ROUTES2 Proposition 4.) In d = 3 the lemma also holds in the ordered, massless phase, where (U) fails.

**Missing step for SU(2), exact.** (S) for T between e^(2.692 b) and e^(c b), c > 2.692: wherever the torus still has more than one important level, 2<S>_T - <S>_2T >= s_0/b, a difference of two sums of order T^4. At N = infinity one mass carries this response. For SU(2) I know no such carrier: on a plateau the light levels would not depend on b at all, and nothing I have excludes that.

## 5. Verdict in three lines

Averaged curvature: closed, the mean itself is negative from b = 0.1122 on. Sharp thresholds: closed, they argue against a gap, and every gain that grows with T is false.
(S) with (U): correct as an implication and excludes U(1) for the right reason (no asymptotic freedom), but proved only at N = infinity; it gives a lattice gap, not form 2, and its hard region is the wall.
None of the three reaches the open statement.

Files: curv.py; exact2d.py (Ising, checked by enumeration); ninf.py (Lemma 4); on_mc.c, on_mc.log, tab.py, check_haar.py (2D O(N)); gauge_mc.c, gauge_mc.log (4D). No jobs running.
