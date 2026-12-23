# TOLERANCE: how much may the action of 4D SU(2) change before the box test notices?

Lane response-mc, 23 Dec 2026, 10:29 (+0400). **Monte Carlo evidence, not a proof. One author, not refereed.** T = 2, 3, 4 only, that is strong coupling and crossover (b = 1.1 to 2.27), far from the scaling region.
P(T) = 2 log Z(T;(2T)^3) - log Z(2T;(2T)^3), weight exp(b sum tr U_p/2). A term with coefficient k is put into the exponent: exp(+k E), E = sum_x e_x. Then **dP/dk = 2<E>_T - <E>_2T** (the identity of leads/referee_response with the sign of e reversed) = 2 V_T (density in the T-box - density in the 2T-box), V_T = 8 T^4.

## 0. Verdict

1. **Tolerance per site, first order, for P from 0.03 to 0.058** (a change of log P by 0.66), over all terms that contain time planes:
   | norm of e_x | T = 2 | T = 3 | T = 4 | measured remainder (REMAINDER.md, 43 terms, b = 2.3) |
   |---|---|---|---|---|
   | half oscillation per site (sup) | 0.08 to 0.9 | 0.08 to 0.25 | 0.08 to 0.17 | 0.18, a lower bound: **0.2 to 2.4, 0.7 to 2.2, 1.0 to 2.4 times the tolerance** at T = 2, 3, 4 |
   | rms change when one link is drawn afresh | 0.03 to 0.24 | 0.024 to 0.057 | 0.016 to 0.037 | 0.26(6): **1 to 9, 5 to 11, 7 to 16 times too large** |
   | rms of e_x at one site | 0.02 to 0.19 | 0.02 to 0.05 | 0.013 to 0.035 | not measured there, cannot be converted |
2. **So the measured errors are not below the tolerance.** In the sup norm they are at it, in the one-link norm clearly above it. A remainder known only by its size is too large at T = 3 and 4.
3. The real theory tolerates far more than the theorems: at T = 4, 0.08 to 0.17 against 10^-5 to 10^-6 (Theorem J with the simplest comparison: factor 10^4 to 10^5) and against about 0.0008 (TWO_ENDS Theorem 3, short-range terms, solvable example: factor 100 to 200).
4. **The response has no volume factor here.** d log P/db = 6.9(1), 15.7(1.9), 23(5) at P = 0.3 and 8.4(1), 18.2(7), 25.9(2.0) at P = 1 for T = 2, 3, 4: between T and T^2, never T^4. No sign of a second phase.
5. **Variance form** (RESPONSE.md, Theorem V refined): A^2 = (2 Var_1 - Var_2)/P equals (d log P/dk)^2 within a factor 0.8 to 1.7 wherever P is above 0.2, all terms, all T. It is 6 to 50 times smaller than the volume value 2 Var_1/P. One exception, at T = 2 only (section 4).
6. **Direction matters more than size.** Terms in space planes do almost nothing at T = 2. The adjoint term minus its plaquette part does almost nothing at any T. Six-link loops do not become harmless when their plaquette part is removed.

## 1. Intuition

- *Why no volume factor.* P is a sum over excited states, about 2 sum exp(-T E). A term changes P only through the energy it gives to an excited state above the vacuum. The vacuum part, which is extensive, is the same in both boxes and cancels.
- *Extremal case at strong coupling.* The lightest state is a tube of 4T time plaquettes, weight u^(4T), u = I_2(b)/I_1(b). Only time plaquettes occur, so d log P/db = 4T u'/u = 5.5 at T = 2, b = 1.27. Measured: 5.9(1) in all, 6.2(2) from time planes, -0.3(2) from space planes.
- *Why loops of 6 links are stronger than plaquettes.* One 1x2 loop pays for two plaquettes of the tube at once, a factor 1/u.
- *Why growth with T at fixed P is milder than a string law suggests.* At fixed P the product T E hardly changes. d log P/db is then T E times d log E/db, and the second factor stops growing once the scaling region is reached.
- *Units.* C = d log P/dk scales like 1/k. C times the size of e_x is a pure number. Tolerance = 0.659/(C per unit of size).
- *Limits.* Free of charge for a term proportional to the identity; T^4 only with a second phase.

## 2. Method

box.c: 8 independent copies at once, heat bath plus over-relaxation, 16 classes of terms (plaquette, its square = adjoint, 1x2 loops, bent 6-link loops, products of two plaquettes that share a link; each split by its position relative to time). dP/db is measured at 9, 8, 6 couplings for T = 2, 3, 4 and fitted by P = (leading strong-coupling term) x exp(c1 u^2 + c2 u^4 + c3 u^6). The response of another term is fitted as a smooth ratio to the plaquette response, with the measured correlation of the errors.
Fields per coupling and box: 1 to 3 x 10^6 (T = 2), 0.5 to 2 x 10^6 (T = 3), 0.4 to 1 x 10^6 (T = 4); one cycle already decorrelates them (integrated time below one cycle for the energy).
Errors in brackets: statistical, and for T = 3, 4 half the difference between the fits with 2 and 3 coefficients added in quadrature.
Sizes of e_x from a second program (ref.c) near the coupling with P = 0.03. "One link" = rms change of E when one link is drawn afresh from its conditional law.

## 3. Response d log P/dk

| term | half osc. | T = 2: P = 0.03 | 0.06 | 0.3 | 1 | T = 3: 0.3 | 1 | T = 4: 0.3 | 1 |
|---|---|---|---|---|---|---|---|---|---|
| plaquette, all planes | 6 | 5.9(1) | 5.8(2) | 6.9(1) | 8.4(1) | 15.7(1.9) | 18.2(7) | 23(5) | 25.9(2.0) |
| plaquette, time planes | 3 | 6.2(2) | 5.8(2) | 6.1(1) | 6.9(1) | 10.7(1.3) | 11.6(4) | 14(6) | 15.1(1.3) |
| plaquette, space planes | 3 | -0.3(2) | 0.0(1) | 0.8(1) | 1.5(1) | 5.1(7) | 6.6(3) | 9(5) | 10.9(1.0) |
| adjoint (w_p^2), all | <= 3 | 2.3(1) | 2.4(1) | 3.2(1) | 4.3(1) | 10.0(1.3) | 12.0(4) | 16(9) | 19.1(1.7) |
| 1x2 loop, all | 12 | 34(1) | 31(1) | 29.3(5) | 32.2(2) | 54(7) | 62(2) | 78(24) | 91(9) |
| 1x2 loop, 2 in time | 3 | 26(1) | 22(1) | 18.8(3) | 18.8(1) | 24(3) | 23.8(7) | 26(8) | 29(3) |
| bent 6-link loop, all | <= 36 | 45(1) | 47(1) | 64(1) | 85(1) | 184(23) | 216(8) | 279(65) | 322(32) |
| two coplanar neighbours w_p w_q | 12 | 13.5(4) | 12.8(4) | 14.5(3) | 17.6(2) | 36(4) | 42(2) | 54(14) | 63(6) |
| the same, stacked in time | 3 | 8.8(4) | 7.9(4) | 7.6(1) | 8.2(1) | 13(2) | 13.9(4) | 17(5) | 18.5(1.8) |
| two perpendicular neighbours | <= 36 | 33(1) | 35(1) | 47.6(9) | 62.6(5) | 137(17) | 162(6) | 210(62) | 244(25) |

(half osc.: count of loops per site; "<=" = upper bound, so the sup tolerance of these terms is an upper value.) Couplings where P = 0.3 and 1: b = 1.638(3), 1.796(1); 2.076(7), 2.147(2); 2.23(1), 2.278(3). P = 0.03 at T = 2: b = 1.260(12).
**Largest coefficients in REMAINDER.md** (hard kernel, b = 2.3): plaquettes 1.40 and 1.41, coplanar pair stacked in the blocked direction 0.39, 1x2 loop long in the blocked direction -0.35. All are in the table (blocked direction = time). The twisted hexagon, powers w^3 to w^5 and longer loops were not measured.
**Not resolved: P = 0.03 and 0.06 at T = 3 and 4.** Fits give d log P/db = 4 to 16 at T = 3, P = 0.03, and 23(6) at T = 4 by extrapolation only. The tolerances for T = 3, 4 therefore use the value at P = 0.3. C grows with P in every fit that describes the data, so these tolerances are probably on the small side, at T = 3 by up to a factor 4.
**Expectation of RESPONSE.md (7, 14, 18):** compatible: 5.9(1) at T = 2 (a little lower), 10(6) at T = 3, 23(6) at T = 4. Where it is resolved (P >= 0.3) T = 4 lies above 18.

**Tolerances term by term** (0.659/C times the size; T = 2 with C at P = 0.03, T = 3, 4 with C at P = 0.3; relative errors 2 to 5, 12, 25 to 50 per cent):
| term | sup: T = 2 | 3 | 4 | one link: T = 2 | 3 | 4 |
|---|---|---|---|---|---|---|
| plaquette, all | 0.67 | 0.25 | 0.17 | 0.126 | 0.036 | 0.022 |
| plaquette, time planes | 0.32 | 0.19 | 0.15 | 0.091 | 0.040 | 0.027 |
| adjoint, all | 0.86 | 0.20 | 0.12 | 0.24 | 0.052 | 0.031 |
| 1x2 loop, all | 0.23 | 0.15 | 0.10 | 0.047 | 0.026 | 0.017 |
| 1x2 loop, 2 in time | 0.076 | 0.083 | 0.076 | 0.031 | 0.027 | 0.022 |
| bent 6-link loop | 0.54 | 0.13 | 0.085 | 0.097 | 0.024 | 0.016 |
| coplanar pair | 0.58 | 0.22 | 0.15 | 0.087 | 0.032 | 0.022 |
| coplanar pair, stacked in time | 0.22 | 0.15 | 0.12 | 0.066 | 0.035 | 0.026 |
| perpendicular pair | 0.72 | 0.17 | 0.11 | 0.118 | 0.032 | 0.021 |
| **measured remainder** | **0.18** | | | **0.26** | | |
**Largest response per unit of oscillation:** the 1x2 loop with 2 links in time, 8.8(5), 3.0(3), 2.3(8) times the all-plane plaquette at T = 2 (P = 0.03), 3, 4 (P = 0.3). At T = 2 this loop closes around the box (two Polyakov lines), so T = 2 is not typical for it. Next at T = 4: bent 6-link loops, 2.0 times.

**What the two numbers of REMAINDER.md mean, and the conversion.**
- *0.18* = smallest possible maximum, over 64 block fields and over all 43 coefficients and a constant, of |remainder of -log(block density)| per block site. That is the half oscillation of the box sum per site, the sup norm used here. It converts without change. It is a lower bound of the true sup.
- *0.26* = rms change of the whole remainder (not per site) when ONE block link is drawn afresh by a thermal step, 36 moves, with coefficients fitted to the force. For a term k E it is k times the one-link size used here. It converts, up to the difference between the block field at b = 2.3 (plaquettes 0.52 and 0.68) and the Wilson fields at P = 0.03 (0.31, 0.47, 0.54).

**Force fits do not protect the box number.** Take from each term the part that a fit of the two plaquettes in the one-link norm removes. What is left has, per unit of one-link size (T = 4, P = 0.78, plaquette itself 35): 1x2 loops 32, bent loops 38, coplanar pair 12, perpendicular pair 15, adjoint -1.2. At T = 2 (P = 0.23): 11, 7, 5, 6, 1 against 6. The one-link norm weighs short distances, P sees the effective coupling at long distance. This agrees with truncation-test/TRUNCATION.md, where lists fitted to the force miss P.
**Worst direction among the 16 classes**, one-link norm: C = 20, 42, 60 at T = 2, 3, 4 (P = 0.23, 1.07, 0.78), tolerance 0.033, 0.016, 0.011. A true worst local term can only be worse.

## 4. Growth with T, flux sectors, variances

Effective power of T in d log P/dk at fixed P (T = 2 to 3; 3 to 4), P = 1: plaquette 1.9(1), 1.2(3); time plaquette 1.3(1), 0.9(4); adjoint 2.6(1), 1.6(4); 1x2 loop 1.6(1), 1.3(4); bent loop 2.3(1), 1.4(4). A phase would give 4. The couplings differ from T to T, so this is growth along the line of fixed P, which is what the test needs. Space planes grow fastest (3.7(1), 1.7(4)) because they start from nearly zero.
**Flux sectors** (centre twists in the time planes, T-box only; weight p of nonzero electric flux; the flux in the 2T-box is neglected). Part of P carried by flux, -2 log(1-p):
| | T = 2: P = 0.038 | 0.12 | 0.23 | 0.47 | 1.03 | T = 3: 0.13 | 0.23 | 0.46 | 1.07 |
|---|---|---|---|---|---|---|---|---|---|
| share of flux | 0.19(5) | 0.34(3) | 0.44(2) | 0.54(1) | 0.62(1) | 0.18(8) | 0.34(6) | 0.52(4) | 0.66(2) |
| d log p/db | 11(2) | 9.2(6) | 8.3(2) | 8.6(1) | 8.2(1) | 27(5) | 22.6(2.0) | 20.5(1.0) | 17.8(3) |
At P near 0.47 the flux part has 8.6(1) and 20.5(1.0), power 2.1(1); the rest of P has 5.4(3) and 9.4(1.8), power 1.4(5). This fits "string T^2, particle T", on two sizes only.

**A^2 = (2 Var_1 - Var_2)/P**, E summed over the box; in brackets after it the ratio to (d log P/dk)^2:
| T, b, P | plaquette | time plaquette | 1x2 loop | coplanar pair | 2 Var_1/P, plaquette |
|---|---|---|---|---|---|
| 2, 1.3, 0.038 | 9(22) | 32(10) [0.9] | 1563(77) [1.6] | 884(46) [5.5] | 9700 |
| 2, 1.4, 0.068 | 37(14) [1.1] | 31(7) [0.9] | 1190(47) [1.3] | 584(31) [3.6] | 5500 |
| 2, 1.6, 0.23 | 53(3) [1.2] | 34(1) [0.9] | 880(13) [1.0] | 326(9) [1.7] | 1750 |
| 2, 1.8, 1.03 | 80(1) [1.1] | 50(1) [1.0] | 1098(9) [1.1] | 379(5) [1.2] | 500 |
| 3, 2.0, 0.13 | 225(93) [1.9] | 94(33) [1.4] | 2180(560) [1.5] | 1080(390) [1.8] | 20000 |
| 3, 2.05, 0.23 | 246(49) [1.5] | 80(16) [1.0] | 2680(280) [1.4] | 1280(220) [1.5] | 11600 |
| 3, 2.15, 1.07 | 317(14) [1.0] | 125(5) [0.9] | 3880(110) [1.0] | 1770(70) [1.0] | 2900 |
| 4, 2.24, 0.35 | 680(150) [1.0] | 218(39) [0.9] | 9100(1300) [1.2] | 4100(800) [1.1] | 24000 |
| 4, 2.27, 0.78 | 585(66) [0.8] | 197(20) [0.8] | 7300(600) [0.8] | 3500(370) [0.8] | 10800 |
So the hypothesis |2 Var_1 - Var_2| <= A^2 P holds with A about C, without the volume, for the plaquette and for all terms at P >= 0.2.
**Exception, T = 2 only:** the coplanar pair at small P. There 2 Var_1 - Var_2 stays between 33 and 40 while P falls from 0.068 to 0.011, so A^2/C^2 rises to 3.6, 5.5, 10, 20. Reason: at T = 2 the time neighbours of a plaquette on both sides are the same plaquette, so the stacked pair is counted twice in the T-box and not in the 2T-box. This alone gives 2 Var_1 - Var_2 = 48 at b = 0, where P = 0. It is a wrapping effect of T = 2. The 1x2 loop shows a weaker rise (3.6 at P = 0.011).
Not resolved: the variance form at P = 0.03 for T = 3 and 4, and at 0.06 for T = 4. P itself is uncertain at T = 3 below 0.2 (0.08 or 0.13 at b = 2.0 in the two fits), and with it the ratios there.

**Nonlinear check, T = 2** (response measured at the changed action and integrated):
| b, term | k | P directly | first order in log P |
|---|---|---|---|
| 1.3, adjoint | 0.15, 0.3 | 0.057(2), 0.082(4) | 0.055, 0.076 |
| 1.6, adjoint | -0.2, 0.2 | 0.138(3), 0.456(3) | 0.130, 0.428 |
| 1.6, time plaquette only | 0.1, 0.2 | 0.426(2), 0.801(4) | 0.426, 0.768 |
First order in log P is right to 10 per cent for factors up to 3.4 in P; first order in P itself is not (0.514 for 0.801). At b = 1.3 the adjoint term reaches P = 0.058 at k = 0.155(10), first order 0.18. T = 3, 4: not done.

## 5. Checks

| Check | Result |
|---|---|
| Identity, 2D SU(2) on 2 x 4 and 4 x 4, exact by characters, b = 4 | plaquette 0.05920550 both ways; adjoint 0.05521942 both ways |
| **Planted wrong sign** | exact: -0.0592 against +0.0592; in the simulation 465 to 533 standard errors off |
| box.c on the same 2D boxes (4 layers), four terms | 0.2365(9), 0.2207(8), 0.3386(15), 0.3379(14); exact 0.2368, 0.2209, 0.3386, 0.3386; 2 Var_1 - Var_2 = 0.078(4), exact 0.082 |
| Plaquette, 8^4, b = 2.2986 | 0.60186(4); EVIDENCE.md 0.60176(6); published 0.601826(5) |
| dP/db against EVIDENCE.md | T = 2, b = 1.6: 1.54(3), there 1.64(10); T = 3, b = 2.1: 7.36(34), there 7.4(6); T = 4, b = 2.2 and 2.24: 3.4(6), 9.1(6), there 4.3(1.1), 9.8(2.3) |
| Second program ref.c (other update, other measurement, double precision), 16 densities, 2 x 4^3, b = 1.6 | ref.c is higher by 0.7 to 2.1 of its standard errors (0.05 to 0.3 per cent) in all terms, which are strongly correlated; the mean plaquette of box.c, 0.38863(4), agrees with EVIDENCE.md, 0.38861(5) |
| Closed path: from (1.6,1.6) to (1.8,1.8) in (b_time, b_space) | 1.032 - 0.801 = 0.230(5); direct trapezoid 0.242(4), which lies above the integral of a convex function |

**A fault found on the way.** The first runs used one seed for all couplings of a series. Runs with equal seeds at couplings 0.1 apart share noise (correlation 0.27, seedtest.py), so their errors do not average out. The fits now carry this correlation (0.35), and 10 runs with new seeds were added.
**Still open:** at T = 3 the three lowest couplings (1.85 to 1.95) lie above the fit with 2 coefficients (chi^2 38 for 11; 24 for 10 with 3), mostly one series of runs. Either a fluctuation of about 3 standard errors or a slower fall of P than the fit allows. It affects T = 3 below P = 0.1 only.

**Weak points.** (a) First order, and for T = 3, 4 the slope at P = 0.3 stands in for the slope at 0.03. (b) 16 classes of terms with at most 6 links or two plaquettes; the remainder of a list of 43 terms lies outside most of them. (c) T <= 4; T = 2 is special because loops close around the box. (d) The one-link and site sizes come from Wilson fields, not from block fields. (e) P comes from integration; the constant is the leading strong-coupling term. (f) One author.

## 6. Next

(1) The response to the remainder itself instead of its size: record the block density remainder of REMAINDER.md on the two block boxes, at T = 3. (2) A fit norm that sees P: match the long-distance coupling (one number), then ask how large the orthogonal rest may be; the adjoint term shows that such directions exist. (3) T = 3 at b = 1.8 to 2.0 with 10 times more samples for P = 0.03 (about 3 hours on one core); T = 4 at P = 0.03 needs about 100 times more samples or a two-level method.

## 7. Files
box.c (main program), ratio_fit.py (Bessel ratio for it), ref.c (second program), pair.sh, twist.sh, run_all.sh (all runs), common.py, analyse.py, final.py (main table), twist.py, nonlin.py, exact2d.py, seedtest.py, perseed.py, look.py, results.log (all numbers). Raw data (about 25 MB) stay in the scratch folder of the session. Nothing running.
