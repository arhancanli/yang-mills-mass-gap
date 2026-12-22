# Referee 1 on LADDER.md (22 Dec 2026)

One internal (AI) adversarial referee, one reading. "The text" = OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026, cited [p.N]; its estimates are taken as given.
Opened: text pp. 36-47, 193-197, 339-343; [BH] pp. 111, 112, 117, 248, 249, 252; ../../two-cutoffs (with its report), ../../two-periods/ML1_PROOF, ../../paper (sections 1-3), ../../weak-target, ../../box-number, ../../gap-flow/FLOW, ../../one-observable/OBSERVABLE, ../../prior-art/COMPARISON (Revision 1) and its report.
Marks: PROVED = argument written here. CHECKED = check_ref1.py, check_ref1.log (floating point and Monte Carlo, 40 s, planted wrong statements rejected).
**The mass gap is not proved by the document, and the document says so.**

## 0. Verdict

**First false step: Lemma 4, step (4), second sentence.** "An unflagged field is, up to gauge, within M^C t of a flat field" is false near the central flat fields: the distance there can be of order t^(1/2). The lemma is true; repair in section 1.
**First statement that goes beyond its proof: the range of Theorem 1** ("all interior N with a_N <= bbar^(-C_1)", "uniformly in the cutoff"). The proof needs u <= log bbar, but u grows without bound with N (section 3).
**The final statement (Tr) is not sufficient as printed.** Two conditions are missing (section 7). Both can be added.

| Item | Verdict |
|---|---|
| Lemmas 1, 2, 3 | certified |
| Lemma 4 | statement correct for h in the disc of Prop. 34.1; step (4) repaired |
| Lemma 5 | certified, with L = L_(N+1) on the plateau of N and N+1 |
| Use of Theorem A on boxes of side (log bbar)^p | certified, with the extra error and rate as the document says |
| Theorem 1 | correct for (c1(1+r) - kappa) log L_(N+1) <= log bbar; not proved beyond. D only |
| Corollary 2 | certified along the couplings beta_N(M;h); does not use Theorem A |
| Theorem 3 (i)-(iv) | certified, same range of u as Theorem 1. The remark "where a chain breaks" says too much |
| Section 4, lower bounds on the number of rungs | correct as lower bounds |
| Section 4, "no path shortens this" | **false as stated**: counterexample in section 6 |
| (Tr) implies the gap | true after two additions |
| (Tr) "equivalent content: log l(b) rises by less than 4.0376 b_K" | **false**: (Tr) implies this for K large, not conversely |
| Against OBSERVABLE Theorem 5 | independent in both directions |

## 1. Lemma 4

**Counterexample to the sentence. PROVED.** Constant links exp(x_mu), x_1 = s e_1, x_2 = s e_2, x_3 = x_4 = 0. Every plaquette has r <= 2 s^2, so the field is unflagged for 2 s^2 <= t. The two holonomies have orthogonal axes. A flat field has commuting holonomies, so one link at least is at distance >= c s, about (t/2)^(1/2), from every flat field in every gauge.
CHECKED: distance/t = 35, 354, 3540 at t = 2e-4, 2e-6, 2e-8. The document contradicts itself here: Lemma 3 integrates over |x| of order h^(-1/4), far larger than M^C t = h^(-1/2+o(1)).

**Repair. PROVED.** Let H_mu be the holonomies at a base point. All commutators are within M^C t of 1.
- *Some H_mu is at distance >= M^(-C') from +1 and -1.* The commutator of H_mu and H_nu is at least c dist(H_mu, centre) dist(H_nu, torus of H_mu). So all four are within M^C t of a commuting 4-tuple, and the sentence is true in this region.
- *All H_mu are within M^(-C') of +1 or -1.* Tree gauge makes all links small (up to the central signs) and the implicit function theorem gives Coulomb form: links +-exp(x_mu) exp(xi_mu(z)), |x| <= M^(-C''). The mean-free part of the curvature gives |xi| <= M^C (t + |x||xi| + |xi|^2), hence |xi| <= 2 M^C t. The mean part gives |x_mu cross x_nu| <= M^C t. Nothing more is true for x, and nothing more is needed.
Replace the sentence by these two cases. The rest of step (4) then stands:
- The linear term vanishes: with links exp(x) exp(xi) translations act on xi alone.
- On |xi| <= M^C t the exponent differs from h B(x) + (h/2)(xi, K_x xi) by at most V M^C h t^3 + V Upsilon t^2 = bbar^(-1/2+o(1)), uniformly in N, because only C_J, Upsilon and the lower bound of B enter.
- Field configurations left out cost exp(-c varpi^2 M^(-C)), to be compared with the size exp(-C V log h) of the integral. varpi_0^2 = exp(2 (log log bbar)^2) beats every fixed power of log bbar, but the power 45 of (s5) may not be enough here: **H_1 is larger than the threshold of (s5).**
- Dimensions 9V-9 and 12, 16 central points, codimension 9V-3 elsewhere: correct.

**Other steps.** (1) Proposition 8 with a zero second gas: correct; Xi~ is then the indicator of "no flag", and the sum of |K| e^(2s) is <= V w. (2) correct: |sum E_i| <= V bbar^(-11/10), and the kernels, thresholds and domain do not contain h [p.39, 340]. (3) correct. (5) correct; F(h) is defined for every real h, so the auxiliary step s = h^(1-alpha_0/2) needs no trajectory.
**Lemma 3** re-derived, exponent 1/5 included. CHECKED by another quadrature (x_4 integrated exactly): mean of h q = 3 - 1/(log h + b/a) to 1e-4 at h >= 10^7; one-site slope 0.012663.
**Test on a real torus.** 4D SU(2), 2^4, V = 16, heat bath: b x (mean action) = 70.56(4), 70.45(4), 70.38(4) at b = 60, 120, 240; with the 1/b term removed 70.32(10). Lemma 4 predicts 70.5 minus about 0.1 to 0.3. Counts 9V-9 (67.5) and 9V (72) are excluded.

**Window.** The lemma allows |h - bbar| <= bbar/8, Theorem 1 bbar/16. The text gives trajectories for |h - bbar| < c r_1, r_1 = c_* b_1^(1-e) [p.341-342]: a smaller disc. Theorem A is stated for eps(M) only.
Repair: take h itself as the reference value (h >= H_1 is all that is used); then only 0 <= u <= c bbar^(1-e) is needed. Theorem A holds there with the same proof, since every one-step estimate holds on the whole band.

## 2. Lemma 5 and Theorem A on boxes of side a power of log bbar

**Lemma 5: certified.** Below k both depths end at h and differ by a power of a_N/a_k. Above k the shifts of (7.2) depend only on the rules between the level and the top, so they are equal at equal distance from the top. One shift is left over, with |alpha + c1 log L| <= c_beta(J) <= (log L)/J^2 [p.195, 197]. Levels N and N+1 must lie on the same plateau.
**Theorem A for M = (log bbar)^p.** M >= C s_N fails here, so the plain statement does not apply. The version of TWO_CUTOFFS section 8 does, with extra error C_h M^4 e^(-c_h M). Points checked:
- *Rate.* ML1 displays c_m = min(a/(60 r_(m-1)), c_(L_m)), so the first level gives exp(-c M/(log bbar)^2), smaller than any power of bbar for p >= 3. The majorant K bbar would be useless, as the document says. On later plateaus the majorant is enough once 1/a_m >= bbar_m^2.
- *Tiling.* T_0 >= C (log bbar)^9 and p >= 10: consistent.
- *Exponent.* Only some D > 0 is needed. Take D below the exponent of the first plateau; for D near 2 the constant C(D) may contain a_(m_*)^(-D), which is not a power of bbar.
- *Slope of beta_N(M;.).* |z_m(h) - z_m(h')| <= (1 + o(1))|h - h'| at every level, because X_i depends on z_j with j >= i only and r_j increases; the sum of d_i/r_i is o(1) [p.341]. Correct.

## 3. Theorem 1: exact range

The algebra is right: D(LT;b) - D(T; b - kappa log L) = [D_(N+1) - D_N](M;h) - [D_N(M;h+u) - D_N(M;h)], weights 16 and -1, constant 45/2, errors o(1/h).
**The range is not.** u = (c1(1+r) - kappa) log L_(N+1). The text requires (c_beta(j)+1)/log L(j) <= j^(-2) [p.195, 197], so log L(j) >= j^2, and J_m -> infinity [p.196]. So at fixed bbar, u -> infinity as N -> infinity. It leaves the range u <= log bbar of Lemma 4, and later the disc on which beta_N(M;h+u) is defined.
What is proved: the rung for interior N with a_N <= bbar^(-C_1) **and (c1(1+r) - kappa) log L_(N+1) <= log bbar.** Lemma 4 in the form (45/2) log(1 + u/h) extends this to u <= c bbar^(1-e). For fixed bbar only finitely many N are covered. On the first plateau the condition holds, by L^4 <= bbar^(1/8).
Consequences: "uniformly in the cutoff" in section 0, item 1 and in section 6 must be restricted. Remark (a), the limit N -> infinity at fixed u, is not affected. Corollary 2 is not affected.
*Two further corrections.* (i) Sections 0 and 6 say "at least a fixed power of H_1 times the box". The proof needs a power of bbar, the coupling at the scale of the box. (ii) For P the document says "not written out". So for the quantity in the rung and in (Tr), Theorem 1 is not proved.
"False for P from T = 1 to 2" at b -> infinity: confirmed, +2.002 per colour. For T = 2 to 24 the free values fall (7.665, 5.345, 4.254, 4.075, 4.046).

## 4. Corollary 2: certified

- *Gaussian constant.* The one point left open in the self-review is fine. **PROVED:** log det of K on transverse fields is 3 log|p^|^2 + g_N(p), g_N(0) = 0. Since the metric is I at p = 0 and analytic in a strip uniformly in N [p.40], |d^k g_N| <= C_k |p|^(2-k) for k <= 7. So its Fourier coefficients are O(|n|^(-6)), and 16 (sum over side M) - (sum over side 2M) of g_N is O(M^(-2)), uniformly in N.
  CHECKED: with a metric of this kind the term falls like 1/M^2; a planted metric with a logarithm at p = 0 drifts with log M. No power of M is left: determinant M^(-6), measure M^(18), zero modes M^(-12). Photon value 25.60 per colour at T = 24. Even an error C log M would be harmless, since log M is of order log log h.
- *Contradiction.* t(S;b) <= 1/180 gives D <= 30 x 36 x 2^(-32) = 2.6e-7 for sides from 32 S on. Correct. (The displayed envelope 1080 x 2^(-m/2S) of the cited lemma gives only 0.016 at m = 32 S; use its proof.)
- *Constant.* b = c1 log(1/a_N)(1 + o(1)) [p.197], so log l(b) >= (2.6917 - o(1)) b. Correct.
- *Scope.* Only for b = beta_N(M;h), N -> infinity, schedule S*. This gives limsup log l(b)/b >= 2.692. A liminf over all b is not proved, because the steps c1 log L_(N+1) end up longer than the window. "Slope in [2.692, 4.038)" means: the limsup is at least 2.692, and form (c) asks that it be below 4.038. "Any chain with mean drop above c1 log 2 contains a false rung" holds for large b on these sequences.

## 5. Statement (M) and Theorem 3

(M) is not a gap statement and is not needed: both correct (free photons satisfy it; (iv) is Corollary B of TWO_CUTOFFS). Corrections:
1. u depends on N and is unbounded (section 3). (M) must be asked for each u that occurs, inside the disc. It is then a statement for finitely many N at fixed bbar.
2. "Then all pairs with b >= b_K ... have D >= 1/46 - 1/100" does not follow. (iii) gives, for each M, *some* h in the window with D_oo >= 1/46. Write "for each M some pair", or assume no gap at every reference value in the window.
3. "A compact range" for the strict form is a heuristic: Theorem 1 covers one range of M for each h, not all M.

## 6. Count of open rungs, and other base points

*Count.* 2 y^2 >= 45 y gives log log bbar >= 22.5 and bbar >= 10^(2.57 x 10^9): correct, constants put to 1. The second row can be improved: log L(j) >= j^2 and J_0 >= 5 give L >= e^25, so L^4 <= bbar^(1/8) already forces bbar >= 10^347, not 10^15.
With the drop 0.172 the coupling b_K must in addition be at least about 528 bbar (section 7).
*Other base points.* The table is right about what is known, but the sentence "Only the ends count: log l must rise from its base value ... No path shortens this" is **not true for the anisotropic family it names.** Counterexample: coupling b' on the plaquettes of one plane, zero on all others. This is a stack of independent 2D SU(2) theories, exactly solvable, and the box test passes at size about 2 to 2.7 times (b')^(1/2) for every b' (time direction in the plane; the other time directions are trivial; CHECKED: 20, 237, 2690 at b' = 10^2, 10^4, 10^6).
So there are proved base points with log l as large as one likes, for example log l = C_0 b_K. A path from there to the uniform coupling b_K at fixed box size has no rise of log l at all.
This does not help by itself: every point of that path must pass, it leaves the exactly solvable line at once, and patterned couplings are known to fail in places. But the claim that every start carries the same total is refuted. It holds for paths whose base has log l = O(1).

## 7. The final statement (Tr)

**7.1 Two missing conditions.**
(a) *First step.* The orbits start at b_0 in (0.1613, 1/3], but (Tr) is stated for b' >= 1/3. So the step from b_0 to b_0 + 0.172 is not covered unless b_0 = 1/3 exactly. With [BH] Corollary 34 (up to 0.3626) the uncovered b' are (0.1906, 1/3), 83% of a period of the orbit. Write "for every b' in (1/3 - 0.172, b_K - 0.172]".
(b) *Which K.* "Fix one K >= K_1 and one M as in Theorem 3 (iv)" is not enough. One also needs M/a_K >= 2^11 S_n, S_n = the top of the orbit. With C M^4 a_K^D <= 1/100 this asks 4.030 b_K + O(1) <= (1 + D/4) s_K. As b_K = bbar + c1 s_K (1 + rho), this means:
   D > 1.9886; |rho| < 0.0019; s_K >= about 1420 bbar, b_K >= about 528 bbar.
   Such K exist, since rho -> 0 [p.197] and D may be any number below 2. From the displayed bound |r| <= 1/(c1 J^2) alone, J must be at least 38 on most levels.
   So 0.172 uses all but 0.19% of the margin, and it rests on the sharpened contraction (Lemma 4 of TWO_CUTOFFS). With the printed contraction (D < 1) the drop must exceed 0.206. Drop 0.18 would leave 4.9% and need only D > 1.72.
**With (a) and (b), (Tr) implies the gap relative to the construction.** The window, the ten further doublings and Theorem 3 (iv) are used correctly.

**7.2 Error budget.** 3.355e-5 + 0.0217 <= 1/46: correct, and [BH] Theorem 57 does bound P itself (its proof bounds psi). The budget belongs to additive chains. (Tr) has no budget and needs none: each step gives back the threshold.

**7.3 What (Tr) is. PROVED.** Let b*_P(T) = sup{b : P(T;.) <= 1/46 on [0,b]}, S_j = 2^j S_0. *(Tr) on all orbits (range as in (a)) holds if and only if b*_P(S_j) >= min(1/3 + 0.172 j, b_K) for all j.*
Proof. Let b <= min(1/3 + 0.172 j, b_K) and i <= j least with b <= 1/3 + 0.172 i. If i = 0 the base box passes. Otherwise induction along the orbit through (S_i,b) gives a pass there. At fixed b a pass survives doubling: P <= 1/46 gives t <= 0.01099, then t(2T) <= 90 t^2 <= 0.01088 and P(2T) <= 0.02163 < 1/46. So (S_j,b) passes. The converse is immediate. QED
So (Tr) is a bound on the length at **every** coupling up to b_K, with slope 4.030 and one prefactor. The end-point form asks only for the bound at b_K.
Hence "Equivalent content: log l(b) rises between 1/3 and b_K by less than 4.0376 b_K" is wrong in two ways: it is weaker than (Tr) (l may exceed the line in between), and at one fixed K it does not give the gap unless s_K is large against bbar as in 7.1 (b). (Tr) is also more than the gap needs: only b' in I - 0.172 i matters, I the short interval of couplings at b_K.

**7.4 Against OBSERVABLE Theorem 5 and FLOW.** Theorem 5 asks that the sum of 1/K_k be infinite, K_k the largest slope of D below the border. **Neither implies the other** (toy families, CHECKED).
- *Theorem 5 without (Tr):* l(b) = e^(10 b). K_k is bounded, the border moves for ever, there is a gap at every b, but the rate is too slow and (Tr) fails.
- *(Tr) without Theorem 5:* l(b) a staircase under the line whose steps get steeper like 4^k. The border moves by 0.172 per doubling, but K_k grows like 4^k and the sum converges.
- *Numbers.* Theorem 5 yields 0.172 per doubling only if K_k <= 5.0e-4 = 4.1 eta. Asymptotic freedom predicts K_k of about 24 eta, for which it yields 0.029. So it cannot supply (Tr) even in the expected case. The logarithm in (F) of FLOW is what repairs this.
- *FLOW.* (F) with int C <= (3/2 - e) C_0 b_K gives the end-point form through FLOW Theorem 2, for K large. It gives (Tr) only if the bound on C holds along the whole range and not just in the mean. (Tr) does not give (F). So "Local form" should read "a sufficient local form of the end-point statement". The sentence on the action deficit (4.03 against 2.69 times the mass) has the right sign.

**7.5 Against COMPARISON, Revision 1.** Consistent: threshold (2/3) c1, mean drop 0.1717, end-point form equal to form (c), bullets 3 and 4 about boxes no chain visits, Theorem A silent below bbar. The allowance 1.6e-4 there is replaced correctly by 0.0110 (X) and 0.0217 (P). (Tr) is not weaker than form (c); in the sense of 7.3 it is stronger.

## 8. Changes to make
1. Lemma 4 (4): the two cases of section 1; H_1 beyond (s5); window as in section 1.
2. Theorem 1, section 0 item 1, section 6: add (c1(1+r) - kappa) log L_(N+1) <= log bbar; "power of bbar" for "power of H_1"; D only.
3. (M), "where a chain breaks": section 5.
4. Section 4: withdraw "no path shortens this", or restrict it to bases with log l = O(1).
5. (Tr): range of b', the condition on K and M; replace "equivalent content" and "local form". Preferably raise the drop to 0.18.

## 9. Not covered
The text's estimates; [BH] Prop. 41, Theorem 23 and Corollary 34; the table of section 5 except the 2D SU(2) entry (0.6256, 0.6215, planted +0.372 confirmed); O(N), Ising and Monte Carlo rows not recomputed. In my test file two of my own pass conditions were wrong in the first run and the 2^4 run was not thermalised along the constant fields; both were corrected before the numbers above were taken.
