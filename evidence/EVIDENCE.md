# EVIDENCE: published SU(2) lattice data against the transport inequality (Tr)

Lane evidence, 22 Dec 2026, 20:01 (+04). **Evidence only. Nothing here is a proof, and the mass gap is not proved.** One program for the analysis; Monte Carlo compared with a second program at one box size. Not refereed.
QUOTED = number from a source. MC = our Monte Carlo (statistical errors). MODEL = free glueballs plus wound flux tubes, or two-loop running. FIT = interpolation.
Statement tested: ../ladder/LADDER.md, **Revision 1**. P(T;b) = 2 log Z(T,(2T)^3) - log Z((2T)^4), b = 4/g^2, threshold 1/46.
(Tr): for b' > 1/3 - 0.172 = 0.161 and T on dyadic orbits, P(T;b') <= 1/46 implies P(2T;b'+0.172) <= 1/46. Also tested with 0.18.
T*(b) = size where P = 1/46. b*(T) = its inverse. "Drop at T" = b*(2T) - b*(T). (Tr) at T says: drop >= 0.172.

## 0. Answers

1. **No conflict.** Every drop we can estimate, T = 2 -> 4 up to 16 -> 32, exceeds 0.172 and 0.18.
2. **Tightest place: T = 10 -> 20, b' = 2.45: drop 0.220.** Statistical error 0.001; common spectrum error 0.001; with the spectrum error taken in opposite directions at T and 2T, 0.199. Margin 0.048 over 0.172 and 0.040 over 0.18 (0.027 and 0.019 in the worst case).
   The string tension alone, as a stand-in for P, gives a smaller minimum: 0.201(1) to 0.204(1) at b = 2.30 to 2.36.
3. **Length form** (equivalent to (Tr) on all orbits): T*(b) <= S0 2^((b-1/3)/0.172) holds over the whole range with **S0 = 2**, the smallest size that passes at b = 1/3. It is saturated only there; the room is 5.5 doublings at b = 1.28, 9.9 at 2.37, 10.5 at 2.84. For 0.18: 5.3, 9.3, 9.9. S0 = 1 fails at the first point.
4. **Mean drop** (what the gap needs): 0.73 from b = 2.6 down to 1/3 and 0.62 from 2.85, against 0.1717. Without the strong-coupling part: 0.233 over 8 -> 32.
5. **The full one-loop drop 0.2575 is contradicted by the data at small sizes** (T = 6 to 12, b' = 2.25 to 2.51): there P(2T) would be 1.1 to 3.5 times 1/46. A step inequality with that drop at every size is false if the data are right.
6. **The data do not reach the orbits that start at the proved base S0 = 1012.** Those sit at b* of about 4.2 or more, where only small-box running and two-loop running speak. In the data range these orbits are 9 or more doublings inside the passing region.
7. An exact computation cannot test (Tr) at T = 1 -> 2 -> 4: see section 6. Monte Carlo can, and T = 2 -> 4 holds by a very large margin.

## 1. Why the test looks where it does (intuition)

P is about 2 sum exp(-T E) over excited states on the box (2T)^3. Two kinds count: glueballs with momentum, and flux tubes wound once round the box, energy about sigma 2T. At P = 1/46 they contribute 0.0124 and 0.0093 (MODEL, continuum).
So T* sqrt(sigma) = 2.13 (2.06 to 2.19 if the sum is off by a factor 0.7 to 1.4), box side 4.25/sqrt(sigma), temperature 1/T* = 0.66 T_c. Where a sqrt(sigma) sets every scale, T* cancels from the drop, and the drop is the change of b that halves the lattice spacing.
On coarse lattices the lightest glueball is lighter in units of the tension (3.3 at b = 2.30, 3.75 at 2.70), so T* is larger there and the drop is *larger* than the one from the tension. This is why P is less tight than its stand-ins.

## 2. Published data used

Opened (source text read): [AT] arXiv:2106.00364; [BC] arXiv:1612.07347; [T] hep-th/9812187 (review; tables collect several groups); [CNP] arXiv:1505.01106; [SF] hep-lat/9207010.
Search summary only: hep-lat/9710076 (N_t = 1); hep-lat/9208012 and hep-lat/9501036 (N_t = 5, 6, 8, 16, agree with [T]); hep-lat/0307017 through [CNP] (T_c/sqrt(sigma) = 0.7091(36)).

**String tension and lightest glueball (lattice units).**
| b | a sqrt(sigma) | a m(0++) | source |
|---|---|---|---|
| 2.0, 2.1, 2.2 | 0.69(5), 0.608(16), 0.467(10) | 1.76(16), 1.74(13), 1.44(8) | [T] |
| 2.2986 | 0.36778(69); 0.36590(93) | 1.224(16) | [AT] box side about 4; 3 (in 1/sqrt(sigma)) |
| 2.3714 | 0.29023(50); 0.28779(71) | 1.025(12) | [AT] |
| 2.427 | 0.24013(41); 0.23750(56) | 0.8469(76) | [AT] |
| 2.509 | 0.18011(22); 0.17857(26) | 0.6563(56) | [AT] |
| 2.60 | 0.13283(30); 0.13279(29) | 0.5001(41) | [AT] |
| 2.70 | 0.09737(23); 0.09698(24) | 0.3652(35) | [AT] |
| 2.75, 2.80 | 0.08375(21), 0.07242(28) | | [AT] |
| 2.85 | 0.0636(12) | 0.229(12) | [T] |

[CNP], sigma a^2: 2.27 0.157(8); 2.30 0.131(4); 2.35 0.095(3); 2.40 0.068(1); 2.45 0.0482(2); 2.50 0.0341(2); 2.60 0.0175(16). Continuum masses in sqrt(sigma) [AT]: 0++ 3.781(23), 2++ 5.35(3), 0-+ 6.017(61), and 16 more levels, all used.

**Deconfinement coupling.**
| N_t | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 10 | 12 | 16 |
|---|---|---|---|---|---|---|---|---|---|---|
| b_c | 0.8730(2) | 1.880(3) | 2.1768(30) | 2.29919(6) | 2.3726(45) | 2.42637(5) | 2.51036(7) | 2.5783(1) | 2.6363(4) | 2.740(10) |
| source | summary | [T] | [T] | [BC] | [T] | [BC] | [BC] | [BC] | [BC] | [T] |

**Gradient-flow length L1/a [BC]:** 2.30 1.359(3); 2.43 2.102(3); 2.51 2.759(7); 2.574 3.410(7); 2.62 3.954(10); 2.67 4.622(17); 2.71 5.199(22); 2.751 5.909(34); 2.816 7.092(48); 2.875 8.510(64).
**Running coupling in small boxes [SF]:** couplings b with the same renormalized coupling at L/a = 5 and 10: (3.4564, 3.7425), (3.1898, 3.5000), (2.9568, 3.2433), (2.7124, 3.0071); at 6 and 12: (2.5752(28), 2.8485(32)); at 7 and 14: (2.6376(20), 2.9102(62)).
**Pressure p/T^4 below T_c [CNP], read off the figure (large volume; which colour is which N_t is inferred from the number of points):** N_t = 6: 0.00109(11) at 0.683 T_c, 0.00179 at 0.728, 0.00294 at 0.777, 0.00471 at 0.830, 0.0127 at 0.951. N_t = 8: 0.00271(7) at 0.797, 0.0178 at 0.993. No table above T_c was opened.

## 3. Drop per doubling from the published scales

| Quantity | Drops (at the smaller size or larger spacing) | Smallest |
|---|---|---|
| Tension [AT], box about 4 | 0.205 (b = 2.30), 0.201 (2.36), 0.203 (2.42) | 0.2013(6) at 2.36 |
| Tension [AT], box about 3 | 0.204 (2.30), 0.205 (2.40), 0.218 (2.50) | 0.2023(7) at 2.34, quartic fit |
| Tension [CNP] | 0.205(3) (2.30), 0.201(3) (2.36) | 0.201(3) |
| Tension [T] + [AT] | 0.34(1) (2.0), 0.257(5) (2.1), 0.218(2) (2.2) | |
| Gradient flow [BC] | 0.206 (2.30), 0.209 (2.42), 0.226 (2.56) | 0.2046(8) at 2.34 |
| Deconfinement N_t -> 2N_t | 1.007 (1), 0.419 (2), 0.250 (3), 0.2112(1) (4), 0.206(5) (5), 0.2099(4) (6), 0.229(10) (8) | 0.206(5) at N_t = 5 -> 10 |
| Small-box coupling [SF] | 0.273(4) (6 -> 12, b = 2.58), 0.29 to 0.31 (5 -> 10, b = 2.7 to 3.5) | 0.273 |
| Two-loop bare running | 0.272 (2.6), 0.267 (4), 0.2615 (10); limit 0.2575 | |

Three different observables (tension from two groups, gradient flow, deconfinement) put the slowest running at b = 2.3 to 2.4 with a drop of 0.20 to 0.21: 0.029 above 0.172 and 0.021 above 0.18. Cubic fits have chi^2/dof up to 17/6, quartic ones 5/5 and 1/5; the minimum moves by 0.002.

## 4. From the data to P

**Near T_c.** With large-volume pressure, P = 16 p(theta)/theta^4 - p(theta/2)/(theta/2)^4, theta = 1/T. At 0.683 T_c the published value gives 0.017, just below 1/46 = 0.0217, before wound tubes are added; at T_c it gives about 0.3; for free gluons 9.9. So the passing sizes lie below 0.7 T_c, never near or above T_c.
The free glueball sum with the [AT] masses reproduces the published pressure within 10 to 20 percent at 0.68 to 0.73 T_c; nearer to T_c it is too low, by a factor 1.5 to 2 at T_c.

**Model against direct Monte Carlo** (dP/db = 96 T^4 [u(T x (2T)^3) - u((2T)^4)], u the mean plaquette; lattice dispersion, measured masses, no free parameter):
| T, b | 3, 2.0 | 3, 2.1 | 3, 2.2 | 4, 2.2 | 4, 2.24 | 4, 2.28 |
|---|---|---|---|---|---|---|
| Model | 1.6 | 7.9 | 37.4 | 5.4 | 12.2 | 25.9 |
| MC | 0.4(6) | 7.4(6) | 41.0(8) | 4.3(1.1) | 9.8(2.3) | 24.1(2.6) |

The model is right to about 20 percent where P is 0.3 to 2.5, and somewhat high at the lower end. All dP/db are positive or compatible with zero, so b*(T) is a single crossing as far as seen.

**b*(T).** T = 1, 2, 3: Monte Carlo dP/db integrated with the leading strong-coupling term (24 u^2, 480 u^8, 1296 u^12; u = I_2(b)/I_1(b)) times a fitted exponential correction. The leading terms alone give 0.120, 1.21, 1.80. T = 4: mean of model (2.04) and Monte Carlo fit (2.13(3)). From T = 6: model with measured masses; from b = 2.75: T* sqrt(sigma) = 2.13.
| T | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 10 | 12 | 16 | 20 | 24 | 32 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| b*(T) | 0.119 | 1.28(1) | 1.90(4) | 2.08(7) | 2.18(4) | 2.257(17) | 2.371(12) | 2.448(12) | 2.506(11) | 2.597(10) | 2.668(10) | 2.729(11) | 2.837(13) |

Errors include the model range 0.7 to 1.4. The T = 2 fit with one more coefficient gives 1.21(6).

**Drop of P itself.** Worst case = opposite ends of the ranges at T and 2T.
| T -> 2T | 1->2 | 2->4 | 3->6 | 4->8 | 5->10 | 6->12 | 8->16 | **10->20** | 12->24 | 16->32 |
|---|---|---|---|---|---|---|---|---|---|---|
| Drop | 1.16 | 0.80 | 0.35 | 0.29 | 0.27 | 0.249 | 0.225 | **0.220** | 0.223 | 0.240 |
| Worst case | 1.15 | 0.73 | 0.29 | 0.205 | 0.212 | 0.222 | 0.203 | **0.199** | 0.202 | 0.218 |
| Margin over 0.172 | 0.99 | 0.63 | 0.18 | 0.115 | 0.093 | 0.077 | 0.053 | **0.048** | 0.051 | 0.068 |
| Margin over 0.18 | 0.98 | 0.62 | 0.17 | 0.107 | 0.085 | 0.069 | 0.045 | **0.040** | 0.043 | 0.060 |
| P(2T;b*+0.172) x 46 | | <10^-3 | | 0.03 | 0.05 | 0.09 | 0.17 | **0.20** | 0.20 | |
| same, drop 0.18 | | <10^-3 | | 0.04 | 0.06 | 0.11 | 0.21 | **0.26** | 0.26 | |
| same, drop 0.2575 | | | | 0.20 | 0.42 | 1.10 | 3.3 | 3.5 | 2.7 | |

In the last three rows, 1 is the threshold. At the tightest place P(2T) stays a factor 4 to 5 below it. T = 1 fails the test for every b' > 0.119, so (Tr) says nothing at T = 1.
Over the tightest doubling log T* rises like 3.15 b on average, against 4.03 allowed by 0.172, 3.85 by 0.18, and 2.69 for one loop.

## 5. The length form and the mean drop

**Length form** ([REF] 7.3: size S_j = 2^j S0 passes for all b up to 1/3 + 0.172 j). Exact on the grid points: log2(T*(b)/S0) <= (b - 1/3)/0.172. (With "+1" on the right it is the weaker form that covers all b between grid points.)
- S0 = 1: P(1;1/3) = 0.18, so size 1 fails at j = 0. S0 = 2: P(2;1/3) = 1e-6 (FIT), passes. **S0 = 2 is enough**, for 0.172 and for 0.18.
- Room in doublings, S0 = 2, at b = b*(T):
| T | 2 | 3 | 4 | 6 | 8 | 10 | 16 | 32 |
|---|---|---|---|---|---|---|---|---|
| 0.172 | 5.5 | 8.6 | 9.2 | 9.6 | 9.9 | 10.0 | 10.2 | 10.5 |
| 0.18 | 5.3 | 8.1 | 8.7 | 9.1 | 9.3 | 9.4 | 9.6 | 9.9 |
- The room never shrinks along the table, because every local drop exceeds 0.18. S0 = 1012 adds 9 doublings. With two-loop running from b = 2.80 the room grows further (13 at b = 4, 25 at b = 10; MODEL).
- Reading: nearly all the room is gained between b = 1/3 and 2, where T* only goes from 2 to 4. **For the length form the dip at b = 2.3 to 2.6 is harmless**: T* could be several hundred times larger there without crossing the line.

**Mean drop from b down to 1/3** (threshold 0.1717; S0 = 2): 1.09 (b = 2.3), 0.73 (2.6), 0.62 (2.85); continued with two loops: 0.44 (4), 0.36 (6), 0.31 (10), 0.263 (100), limit 0.2575 from above (MODEL). With S0 = 1012: T*(b) stays below 1012 up to b of about 4.2, then the mean falls from large values to the same limit.
Mean over parts of the data: 0.25 (4 -> 32), 0.236 (6 -> 24), 0.233 (8 -> 32).
**The limit is set by asymptotic freedom, not by the crossover.** The data below b = 2.85 change a bounded prefactor only. So the end-point form would fail only if the running stayed below two thirds of its one-loop rate for ever; no data can exclude that, and nothing seen points to it.

## 6. Small boxes: exact or Monte Carlo

- T = 1 -> 2: empty in the range of (Tr), since P(1;0.161) = 0.04 > 1/46.
- T = 2 -> 4: needs P(4;b) <= 1/46 up to b = 1.28 + 0.172 = 1.45 (or 1.46). MC fit: below 10^-3 of the threshold. T = 1 has 32 links; T = 2 needs 2 x 4^3 and 4^4 (512 and 1024), T = 4 needs 4 x 8^3 and 8^4 (8192 and 16384).
  No exact method is known to us for these. The strong-coupling bounds quoted in LADDER end at b = 0.3626. A certified proof of T = 2 -> 4 would need such bounds up to b = 1.45. **So: no exact test; and where strong coupling applies there is nothing at stake.**
- Monte Carlo: errors on dP/db after one minute on one core are 0.1, 0.6, 2.4 at T = 2, 3, 4, growing about like T^4.6. T = 3 -> 6 and 4 -> 8 look feasible on graphics processors (estimate: of order 200 core-days per coupling at T = 8 for an error of 0.1); at the tightest place, T = 10 -> 20, the plaquette method is too costly.
  Better there: measure the glueball and wound-tube energies on boxes of side 20 and 40 at b = 2.45 and 2.62 (this is what [AT] do) and sum the spectrum.

## 7. What the data do not cover

1. b between 1/3 and 1: P(2;b) and P(3;b) come from the leading series term and a fit; no published data. The room there is 4 doublings or more, except at b = 1/3 itself.
2. b between 1.3 and 2.2: T* is 3 to 5 and rests on our Monte Carlo and on old coarse data; model and fit differ by 0.08 at T = 4 (two standard errors).
3. P has not been measured at 1/46 for T >= 4. There the spectrum model is used below the region where it was checked.
4. b above 2.875: no scale data here; only the small-box coupling to b = 3.74 (drops 0.27 to 0.31 at L/a = 5 to 7, with lattice effects) and two loops. Between 2.6 and 2.84 the measured drop is 0.24, still below the two-loop 0.27.
5. **Hence the orbits with S0 = 1012 are not tested where they are tight** (b' of about 4.2, taken with an uncertainty of about 0.2). There even the drop 0.2575 agrees with two-loop running (0.267). The conflict of BH's full one-loop ladder with the tension data, noted in COMPARISON 3.2, concerns sizes 6 to 24, not sizes from 1012 on.
6. Errors are those of the sources; correlations between tension and masses are ignored. The analysis is one program.

## 8. Files, checks

evidence.py + evidence.log (about 10 s): all tables. mc_step.c + run_a.log: Monte Carlo, about one minute per run.
Checks: plaquette at b = 2.2986, 8^4: 0.60176(6), published 0.601826(5) on 12^3 x 16. dP/db at T = 1, b = 0.1: 0.308(12), series 0.30. T = 4 compared with ../box-number/check_mc.log.
A mistake was found and repaired on the way: on one time slice a spatial link enters its time plaquette twice, so the ordinary heat bath is wrong there and gives dP/db < 0 at T = 1. The wrong update is kept as a planted case (second T = 1, b = 0.35 line of run_a.log) and is told apart from the series.
Planted wrong inputs, all caught: drop 0.2575 on T = 4 to 12; sigma instead of its square root; a scale falling 1.25 times too fast; lightest mass 20 percent too large against the published pressure; 1 percent wrong b in one of two boxes (dP/db = -4.8(2) instead of 0.8(1)).

**Next:** (1) a second program for sections 3 to 5; (2) masses and wound-tube energies at b = 2.45 and 2.62 to replace the model at the tightest place; (3) P(3;b) and P(4;b) by Monte Carlo down to 1/46.
