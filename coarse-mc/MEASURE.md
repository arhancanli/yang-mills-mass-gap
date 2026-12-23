# MEASURE: how much of the box number P is carried by block variables? 4D SU(2), L = 2, 3, 4

Lane coarse-mc, 23 Dec 2026, 08:08 to 09:25 (+04). **Monte Carlo evidence, not proof. One author, not refereed.**
Uses coarse/COARSE.md (Theorems A, B), leads/referee_coarse/REPORT.md (Theorem 4), sources/claims-20261223/CLAIMS.md part D.
Weight exp(b sum tr U_p/2), b = 4/g^2, slice (2L)^3, P = 2 log Z(L) - log Z(2L), F = P - Dc = fine part.

## 0. Verdict

1. **L = 2: the fine part is not small.** Where P is about 0.06 to 0.08 (b = 1.4), all block variables with blocks of side 2 (half the box side) carry about a fifth of P. The fine field carries the rest.
2. **The fine share falls when the block becomes a smaller part of the box.** Blocks of side 2, P (or its measured part T) near 0.05: coarse share 22(2) per cent at L = 2, 29(9) to 47(14) at L = 3, 77(6) at L = 4. At weak coupling (b = 2.6) the rise is not resolved: 26(3) at L = 2, 34(6) at L = 3.
3. **At a fixed ratio block/box = 1/2 there is no such trend:** 22(2), 10(4) to 18(6), 26(2) per cent at L = 2, 3, 4. Blocks of half the box side never suffice in these data. A quarter of the box side is the first useful size, and it still leaves about a quarter of the measured part to the fine field.
4. **Flux.** Contractible loops alone miss a part of P. Near P = 0.05 that part is about a third at L = 2, not resolved at L = 3 and 10(2) per cent at L = 4. This is less than the "half to two thirds" of the referee's MODEL. It then grows fast: 75 per cent of the measured part at L = 4, b = 2.3.
5. **What these sizes cannot show:** the coupling where P = 0.06 at L = 2, 3, 4 (about 1.4, 1.95, 2.17) lies in the strong-coupling and crossover region, not in the scaling region. Nothing here tests uniformity in the cutoff.

## 1. Intuition, units, limits

- For small P, k = |0><0| + sum e_i |i><i| relative to the top level, and P = 2 sum e_i to first order. A coarse variable u sees the part 2 sum e_i Var(E[f_i | u]), f_i = psi_i/psi_0. So P counts states, and u catches the states that are visible at block resolution.
- At strong coupling the states are 192 single plaquettes and 48 straight winding lines on 4^3, all at the same level u1^8, u1 = I_2(b)/I_1(b). Nothing prefers long wavelengths, so blocks of 8 sites see about an eighth. This is the bad case for block variables.
- When the correlation length is several lattice units, exp(-L E(q)) suppresses short waves and the coarse share rises. The ratio block/box is what matters then.
- P is a number without units. It is extensive in the slice volume when small.

## 2. Two estimators

**E1 (swap.c), an exact identity, any size of P.** Read u on a slice with Gaussian noise of precision t: z = u(x) + noise, k_z(x,y) = w(z|x)^(1/2) k(x,y) w(z|y)^(1/2). Then

    P - D_t = -2 log E_z exp(-P_z/2),   z drawn from a slice of the torus of time side L,   P_z = 2 log Tr k_z - log ||k_z||_2^2.

P_z is measured by regluing. Cut the torus of time side 2L in two places and turn the open time plaquettes over with weights 1 - lam and lam. Then P_z = int_0^1 b <S' - S> dlam (Gauss points), with the SAME z on slices 0 and L. Without a reading this gives P itself.
*Direction of the error:* D_t <= Dc <= P, so P - D_t is an UPPER bound on the fine part of these variables (up to statistics). D_t rises to Dc when the noise goes to zero. R = variance of u / variance of the noise.

**E2 (twolevel.c, analyse.py), for small P.** T = trace of Sigma^-1 C, where Sigma and C are the covariance on one slice and across the two slices, for a list of operators. T is a trace over a subspace: it is never larger than the full sum of correlations S = int p(x,x)/q(x) dx - 1 (q = law of one slice), and D <= log(1 + S) always, D = S to first order.
Noise is beaten by freezing the slices half way: slices 0 and L are then independent, and long inner averages multiply.
*Direction:* T is a LOWER bound on S. T(all operators) can miss states, so "share = T(block)/T(all)" can be too large. T(block) misses nonlinear functions of u, so it can also be too small. Flux 0 and flux e_i are orthogonal: T adds.

**Block variables** (all functions of ONE slice). Contractible: averages of plaquettes over the block, for links with 0, 2 (and 4) smoothing steps, and plaquettes of smoothed block links. Winding: straight closed lines averaged over the block cross section, same smoothing levels, and lines of smoothed block links. Per block about 15 numbers of the first kind (24 plaquettes per block exist). In E1: plain averages ("type 3"), plus covariant block links averaged over the 4 parallel two-link paths, transported to the corner ("type 7").

**Flux (twist.c).** Z_z/Z_0 by turning one plane of time plaquettes from weight 1 to -1. This gives p0 and H_2 = -log sum p_e^2.

## 3. Validation on solvable cases

| Case | Exact | Measured |
|---|---|---|
| ring of 2 links in 2D SU(2), b = 4, L = 2: P by E1 | 0.33263 | 0.33178(89) |
| same, second route: integral of the action over b (bpath.c) | 0.33263 | 0.3332(72) |
| same, fine part, line read with R = 1; R = 10 | 0.17479; 0.03441 | 0.1710(40); 0.0342(26) |
| **planted:** z on one slice only, R = 10 | 0.3355 (right would be 0.0344) | 0.342(12): seen |
| one open plaquette in 2+1 dimensions (weights 0.3 and 2, b = 4): P | 0.16579 | 0.1649(83) |
| same, fine part, plaquette read with R = 1; R = 10 | 0.08314; 0.01537 | 0.087(15); 0.004(14) |
| **planted** as above, R = 10 | 0.1714 | 0.137(20): seen |
| E2, ring of 2, b = 4; ring of 4, b = 3: correlation of the line | 0.35506; 0.02164 | 0.3588(51); 0.02169(27) |
| **planted:** both inner means from the same slab, ring of 4 | 0.02164 | 0.02668(31): seen, 16 sigma |
| p0, ring of 2, b = 4; ring of 4, b = 3 | 0.84358; 0.98929 | 0.8404(21); 0.9907(20) |
| 4D, L = 2, b = 1.0: T(all sites) against 480 u1^8 | 0.0053 (leading order) | 0.0049(4) |
| 4D, L = 2, b = 2.0: P by E1 and by the integral over b | | 5.48(7) and 5.29(19) |

- The identity of E1 is confirmed by quadrature to all printed digits (exact.py). A planted "z from the torus 2L" changes the result by only 3 per cent there and would NOT be noticed by the Monte Carlo.
- E1 with the first two starting runs of the ring gave 0.3396(45) and 0.3359(17), 1.6 and 1.9 sigma high. The longer run is right.
- The two E2 runs of the ring of 4 were 2.2 sigma low and 1.8 sigma high.

## 4. Small P: which share do the blocks carry? (E2; P direct from E1)

Errors in brackets. "Outer" = independent frozen configurations. Shares are relative to T(all); at L = 2 also to P.
| L | b | P direct | T(all operators, all sites) | of it winding (flux) | block 2 | block L (half the side) | whole slice | outer x inner |
|---|---|---|---|---|---|---|---|---|
| 2 | 1.0 | | 0.0049(4) | 0.0012(2) | 0.0006(2) = 13(4)% | same | 0.0001(1) | 150 x 3000 |
| 2 | 1.4 | 0.081(13) | 0.062(5) | 0.022(3) | 0.0135(6) = **22(2)%**, of P 17(3)% | same | 0.0021(3) = 3% | 240 x 900 |
| 2 | 1.5 | | 0.102(4) | 0.033(2) | 0.0257(8) = 25(1)% | same | 0.0038(7) = 4% | 120 x 800 |
| 2 | 1.6 | 0.244(18) | 0.203(5) | 0.088(3) | 0.0472(10) = 23(1)%, of P 19(2)% | same | 0.0088(4) = 4% | 240 x 900 |
| 3 | 1.9 | | 0.044(8) | 0.001(2) | 0.013(3) = 29(9)% | 0.005(2) = 10(4)% | 0.0008(6) | 100 x 1200 |
| 3 | 1.95 | | 0.047(10) | 0.000(3) | 0.022(4) = 47(14)% | 0.008(2) = 18(6)% | 0.002(2) | 70 x 1000 |
| 3 | 2.0 | | 0.100(9) | 0.011(3) | 0.044(4) = 44(5)% | 0.018(2) = 18(3)% | 0.005(2) = 5% | 90 x 1200 |
| 4 | 2.1 | | 0.020(13) | below 0.004 | 0.015(3) | 0.005(1) | 0.001(1) | 38 x 1200 |
| 4 | 2.15 | | 0.048(3) | 0.005(1) | 0.037(1) = **77(6)%** | 0.0124(6) = 26(2)% | 0.0034(6) = 7% | 78 x 1500, 36 x 3600 |
| 4 | 2.3 | | 0.549(34) | 0.414(31) | 0.520(31) = 95% | 0.260(24) = 47% | 0.118(20) = 21% | 24 x 1300 |

- **Completeness of T(all).** At L = 2 the list includes lines with one detour and bent 6-link loops. They matter: at b = 1.6, T goes from 0.159 to 0.203, and P is 0.244(18). At b = 1.4, 0.062(5) against 0.081(13).
- At L = 4, b = 2.15 the bent loops add 0.004(6), and the winding lines with detours give -0.001(12) in place of 0.005. So a missing part up to about 0.02 is not excluded there; the share of block 2 could be as low as about 55 per cent.
- At b = 2.3, L = 4, T is no longer small. The entries are sums of correlations, not P and Dc.
- Block 2 numbers at L = 2, b = 1.4 and 1.6 are means of two runs (120 x 800, 120 x 1000); T(all) there is from the second run only. At b = 1.0 and 1.5 the list has no detours, so T(all) is a little low.
- Contractible block variables alone at L = 4, b = 2.15: 0.033(1), which is 67(5) per cent of T(all).
- Plain plaquette averages without smoothing (3 numbers per block) at L = 4, b = 2.15: 0.017(1) = 35 per cent. Smoothing doubles the coarse share.

## 5. Middle and weak coupling (E1; upper bounds on the fine part)

nz = number of independent readings z. Coarse share = 1 - F/P.
| L | b | P | F, averages, R = 4 | F, averages, R = 16 | F, averages and block links | best coarse share | nz |
|---|---|---|---|---|---|---|---|
| 2 | 1.75 | 0.55(5) | 0.54(5) | 0.59(6) | 0.59(7) | not resolved, below about 20% | 12 each |
| 2 | 2.0 | 5.48(7) | 5.25(11) | | 4.82(16) | 12(3)% | 12 |
| 2 | 2.3 | 14.74(13) | 13.02(26) | 11.91(48) | 10.67(39); long 10.70(52) | 28(3)% | 18, 12, 12; 8 |
| 2 | 2.6 | 16.06(16) | 14.05(49) | | 11.94(41) | 26(3)% | 12 |
| 3 | 2.3 | 7.54(24) | | | long 5.71(51); short 3.07(54), discarded | 24(7)% | 5; 6 |
| 3 | 2.6 | 12.13(26) | 11.7(7), plaquettes only | | long 7.95(67); short 7.22(49) | 34(6)% | 6; 18 |

- Reading all 240 plaquettes and lines of the 4^3 slice (R = 4, b = 2.3) gives F = 11.7(6): with this noise even the full set of local traces catches only a fifth of P. Traces are quadratic in the field at weak coupling; the covariant block links are linear and do better.
- **Lag check, one failure.** "Short" = 60 to 100 sweep pairs after each step in lam, "long" = 600 to 1000. With block links read, L = 2 does not change. At L = 3, b = 2.3 the short runs were wrong by 3.5 sigma: they would have given a coarse share of 60 per cent instead of 24(7). Only the long runs count at L = 3. At b = 2.6 short and long agree (0.9 sigma).
- Not checked with long runs: P at L = 3, b = 2.6, and the runs with averages only. The three runs for P at L = 3, b = 2.3 (8.01(20), 7.37(21), 7.24(21), the last one long) scatter more than they should (probability 2 per cent); the error 0.24 is from the scatter.
- Block links with less noise (RV = 20, 15) gave F = 12.2(9) (L = 2, b = 2.3) and 9.8(2.7) (L = 3, b = 2.6), too noisy to use.
- **Free scalar fields, exact (freefield.py), blocks of side 2, massless, zero mode left out:** coarse share 23, 48, 69, 92, 97 per cent at L = 2, 3, 4, 6, 8. Blocks of half the side: 23, 20, 23, 28, 30, 32 per cent at L = 2, 3, 4, 6, 8, 12. The data at b = 2.6 (26(3) and 34(6) per cent) show at most a weaker rise from L = 2 to L = 3. The two are not the same quantity (torons and flux are left out in the free field).

## 6. The flux part (test of Theorem 4)

| L = 2, b | Z_z/Z_0 for one twist | -log p0 | H_2 | P | H_2/P |
|---|---|---|---|---|---|
| 1.4 | 0.997(10) | 0.007(6) | 0.014(12) | 0.081(13) | not resolved |
| 1.6 | 0.944(14) | 0.072(10) | 0.144(19) | 0.244(18) | 0.59(9) |
| 1.75 | 0.806(22) | 0.245(19) | 0.475(32) | 0.55(5) | 0.86(10) |
| 2.0 | 0.123(5) | 1.595(13) | 2.020 | 5.48(7) | 0.37 |
| 2.3 | 0.0006 | 2.077 | 2.079 | 14.74(13) | 0.14 |
| 2.6 | 0.00003 | 2.079 | 2.079 | 16.06(16) | 0.13 |

- -log p0 reaches log 8 = 2.0794 as the report says. All measured fine parts are above -log p0, but far above it, so they do not test the inequality sharply.
- Near P = 0.06 the flux part is smaller than the MODEL. Winding share of T: 35(5) per cent at L = 2 (b = 1.4), 0(6) at L = 3 (b = 1.95), 10(2) at L = 4 (b = 2.15). It rises to 75(7) per cent at L = 4, b = 2.3, where P is far above the threshold.
- Likely reason: the scalar glueball is unusually light in lattice units in the crossover region, which a string picture does not know (not checked here). At larger L the model may still be right.

## 7. What is not covered

- No scaling region at P = 0.06. That needs L of 6 or more at b of 2.4 and higher.
- P itself could not be measured directly at L = 3 near 0.06, nor at L = 4 at all: E1 has noise of about 60 (L = 3) and 100 (L = 4, estimate) divided by the root of the number of sweeps.
- The middle and weak coupling rows at L = 3 rest on 5 and 6 long readings. More are needed before the trend with L there means anything.
- L = 4 at weak coupling: not measured, for the same reason. L = 3 twist (b = 2.0): p0 = 0.999(24), useless.
- E2 does not contain nonlinear functions of the block variables. E1 does contain them, but where P is small it is too noisy (b = 1.75).
- Theorem B's conditional variance was not measured. It may give a better upper bound on F at small P than E1.
- The block-link reading averages over the block cross section, not along the link. The smoothed links in E2 reach over the block edge.
- Shares of T(all) are ratios of two numbers from the same runs; the errors are combined as if independent.

## 8. Files and re-running

lat.h (update, regluing), swap.c (E1), twolevel.c (E2), twist.c (flux), bpath.c (second route to P), exact.py (solvable cases), freefield.py and .log, analyse.py (E2 tables), extra_ops.py (E2, L = 4 with the extra operators), logs/ (output of all runs; E2 tables in logs/e2_tables.log).
`clang -O2 -o swap swap.c -lm`, same for the others; usage in the first lines of each file. Example: `swap 3 4 2 2.3 7 4 5 12 100 4000 6 2 0 0 2` (L = 2, b = 2.3, block links and averages). `twolevel 3 8 4 2.15 26 5 1500 3 2 11 out.bin`, then `analyse.py out.bin`. The binary files of E2 (about 1 GB) are in the scratch folder and are not kept.
