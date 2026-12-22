# REMAINDER: how far is the exact block action from a short list of local terms?

Lane two-ends/remainder, 23 Dec 2026, 00:18 (+04). Uses ../TWO_ENDS.md (Theorems 1, 3, J; section 6, piece 1), ../../explicit-step/kernel/KERNEL.md with Revision 1, ../../evidence/EVIDENCE.md.
**Numerical evidence, not proof.** One author, one simulation program with internal cross-checks; not refereed. MEASURED = Monte Carlo with statistical errors. ESTIMATE, EXTRAPOLATION as marked. b = 4/g^2, SU(2), four dimensions.

## 0. Verdict

1. **At b = 2.3 the plan of TWO_ENDS fails in its present form** (local list plus a remainder that is small on all fields). After ONE sub-step the remainder per block site is at least **0.18** (noise 0.01) with 43 terms and any coefficients whatever. The limit set in advance was 10^-2; Theorem 1 needs 10^-6 to 10^-5.
2. **It fails on typical fields too, not only on rare ones.** Moving ONE block link by a thermal step changes the remainder of log(block density) by 0.26 (rms, 43 terms, b = 2.3) and 0.07 (b = 10). Theorem 1 allows 0.011 for the whole box together.
3. **Longer lists do not repair it at b = 2.3.** The relative force remainder is 20 per cent with 2 terms, 13.4 with 10, 12.8 with 43, 12.3 with 74 (loops of 8 links, cubes, products of squares). It has levelled off.
4. **No b up to 40 passes.** The remainder falls only about like b^(-1/2) (12.3, 2.5, 1.7, 1.3 per cent at b = 2.3, 10, 20, 40 with 74 terms), while the box the test needs grows exponentially in b.
5. **What does survive:** for the hard midpoint kernel at b = 2.3 a list of 16 terms reproduces a long-distance observable as if b were shifted by -0.011 +- 0.012; the box tolerates about 0.04. So a short list looks good enough *for the box number*. The obstacle is the way the error is measured in Theorem 1 (sup norm times volume), not the physics.
6. **Best kernel:** for the action, a little noise, kappa/b = 16 to 32, at b <= 4, and none at b = 10. For long-distance observables noise kappa/b = 8 is clearly worse than none.

## 1. Intuition

- *Why there is a remainder.* One sub-step integrates out 9 real variables per block site. The result is the logarithm of integrals like the one-link integral, a function of sums of staples. It is not a polynomial in loops. For small angles it can be expanded, and the error of a fixed list is then a relative amount of order b^(-1/2) in the force, plus what the finite size of the loops leaves out.
- *Why it does not shrink with the list at b = 2.3.* Typical block plaquettes have mean 0.52 and 0.68 (plane with and without the blocked direction). Nothing is small, so the next order is as large as the last one kept.
- *Extremal fields.* Fields with many plaquettes near -1. There the block action grows in proportion to b with a different shape, and the lists miss by order b.
- *Which hypothesis does the work.* (A2) of TWO_ENDS asks for a bound on all fields and multiplies it by the volume. The box number itself only sees the difference of mean values in two shapes.
- *Units.* The action is extensive. "Per site" = per block site. The force is the gradient of log(block density) with respect to one block link, unit sphere metric.

## 2. What is measured

Let rho' be the exact block density of the midpoint step and log rho' = const + sum k_i O_i + R. Theorem 1 asks 32 T^4 eps + (wrapping and bad-field terms) <= m = 1/92 with |R's local terms| <= eps. Hence, for every two allowed fields, |R(V) - R(V')| <= 2 |B| eps. Three measurable consequences:
- **D1, all fields.** eps >= min over v and k of the largest |log rho'(V)/|B| - v - sum k_i O_i(V)/|B|| over any chosen set of fields V. This is a lower bound for every choice of coefficients. (Terms that wrap round the box are included on the right; they are paid from the same budget m.)
- **D2, typical fields.** phi_n = rms of grad R divided by rms of grad log rho', best coefficients. A thermal move of one link changes R by about sqrt(3) phi_n (ESTIMATE from the curvature; also MEASURED directly, section 4). Theorem 1 needs that change to be below 0.011, so phi_n <= 0.6 per cent. This is the weakest demand: all other links use the same budget.
- **D3, the box number.** The shift of b that would move a long-distance observable from its exact block value to its value under the list. Near P = 1/46 at T = 4 the box allows a shift of about 0.04 (TWO_ENDS, section 3); there d log P/db is about 18.

**Method.** The step has an exact product fibre (KERNEL, Theorem 1). So for a block field V taken from the true block measure, the fluctuations u can be simulated at FIXED V, and grad log rho'(V) = E[-b grad_V S(V,u) | V]. The start value of u is an exact draw, no thermalisation is needed. Two separated halves A, B of the chain give <G_A . G_B> = <|grad log rho'|^2> without bias. The coefficients come (REG) from least squares against this exact force and (SD) independently from the Schwinger-Dyson identities k = -M^(-1) <Laplacian O>, M_ij = <grad O_i . grad O_j>. For D1, -log rho'(V) = integral from 0 to b of E_b'[S | V] db'.
Kernels: hard midpoint in direction 0; the same with independent noise exp(kappa Re h) on every block link, kappa/b = 4, 8, 16, 32.
**Lists.** Orbits under rotations that keep the blocked direction. 43 terms: w to w^5 for plaquettes in both classes (w^2 is the adjoint term), rectangles, chairs and twisted hexagons with their squares, 2x2, 3x1 and L-shaped loops, products of two plaquettes: coplanar, perpendicular, facing, and orthogonal at a site. 74 terms: also cubes, w_p^2 w_q, w_p^2 w_q^2, bent loops of 8 links. "E" = plane contains the blocked direction, "M" = it does not.

## 3. Force remainder phi_n in per cent (MEASURED; fine 8^4, block 4 x 8^3; statistical error 0.03 to 0.15)

Terms are added in the best order one by one, starting from the two plaquettes.
| kernel | b | n = 2 | 3 | 4 | 8 | 10 | 20 | 43 | 74 |
|---|---|---|---|---|---|---|---|---|---|
| hard | 2.3 | 20.0 | 17.6 | 16.1 | 13.8 | 13.4 | 12.9 | 12.8 | 12.3 |
| | 3 | 14.3 | 10.1 | 9.5 | 8.3 | 8.2 | 7.7 | 7.7 | |
| | 4 | 12.5 | 7.1 | 6.7 | 6.0 | 5.9 | 5.5 | 5.5 | |
| | 6 | 11.5 | 5.1 | 4.8 | 4.2 | 4.2 | 3.9 | 3.9 | |
| | 10 | 11.1 | 3.8 | 3.3 | 3.1 | 3.0 | 2.8 | 2.8 | 2.5 |
| | 20 | 10.9 | 3.1 | 2.4 | 1.9 | 1.8 | 1.7 | 2.1 | 1.7 |
| | 40 | 10.8 | 2.9 | 2.0 | 1.4 | 1.4 | 1.3 | 1.8 | 1.3 |
| noise 32 | 2.3 | 19.9 | 18.1 | 16.7 | 12.8 | 12.4 | 11.6 | 11.7 | 11.3 |
| | 4 | 14.1 | 11.5 | 8.8 | 5.8 | 5.3 | 4.5 | 4.7 | 4.3 |
| noise 16 | 2.3 | 23.8 | 20.5 | 17.8 | 13.3 | 12.7 | 11.5 | 11.2 | |
| | 4 | 18.2 | 14.9 | 12.2 | 6.8 | 6.1 | 5.1 | 4.9 | |
| | 10 | 15.9 | 12.3 | 10.1 | 4.2 | 3.6 | 3.2 | 3.1 | |
| noise 8 | 2.3 | 33.3 | 28.5 | 24.2 | 18.1 | 16.9 | 14.5 | 14.1 | 12.9 |
| | 4 | 25.4 | 20.9 | 17.0 | 10.7 | 9.5 | 7.4 | 7.0 | |
| | 10 | 20.8 | 15.7 | 12.0 | 6.6 | 5.7 | 4.9 | 4.8 | |
| noise 4 | 2.3 | 49.1 | 43.2 | 38.0 | 30.6 | 29.0 | 26.6 | 26.3 | |
| | 10 | 27.0 | 21.3 | 15.4 | 9.7 | 9.0 | 8.0 | 7.9 | |

(Rows b = 20, 40 and noise 32: greedy order taken from the 74 terms, so n = 20 can lie below the column 43.)
**Needed: 0.6.** Not reached anywhere in the table. EXTRAPOLATION: from b = 10 to 40 the 74-term value falls like b^(-0.47). If that went on, 0.6 per cent would be reached at b of about 170. A box for that b has a side of more than 10^190 sites (two-loop running), and the demand for the whole box is stricter by the number of links. **So on this route there is no meeting point.**

**How fast the coefficients fall with the size of the term.** Weight = |k_i| x rms grad O_i / rms force, 43-term fit.
| | hard b = 2.3 | hard b = 4 | noise 16, b = 2.3 | noise 8, b = 10 |
|---|---|---|---|---|
| plaquette E, M | 0.41, 0.37 | 0.40, 0.43 | 0.50, 0.64 | 0.56, 0.63 |
| largest 6-link loop | 0.15 | 0.20 | 0.19 | 0.31 |
| largest 8-link loop | 0.015 | 0.030 | 0.015 | 0.057 |
| largest product of two plaquettes | 0.19 | 0.28 | 0.11 | 0.21 |
About a factor 2 to 3.5 from plaquette to 6 links and 5 to 13 from 6 to 8 links: loops do fall fast. What does not fall is the dependence on the *size of the fields*: products and powers have weights 0.1 to 0.3 and alternate in sign. Hard midpoint, b = 2.3: plaquettes 1.40 (E), 1.41 (M), long rectangle -0.35 (E), coplanar pair 0.39.

## 4. The same in the units of the joining theorem

**One link moved (hard, block box 4^4, 36 moves at each b, rms angle 0.70 and 0.29).** Exact change of log rho' by integrating the exact force along the path, minus the change of the list:
| b | n = 2 | 4 | 8 | 16 | 43 | largest of 36 | budget of the whole box |
|---|---|---|---|---|---|---|---|
| 2.3 | 0.39(5) | 0.30(5) | 0.25(6) | 0.26(6) | 0.26(6) | 0.97 | 0.011 |
| 10 | 0.36(10) | 0.09(2) | 0.08(1) | 0.07(2) | 0.07(1) | 0.25 | 0.011 |
(The full change is 1.9 and 1.5.) These are ordinary moves of ordinary fields, so "rare bad fields" is no way out.

**All-fields test D1: smallest possible maximum of the remainder per site** (hard; block lattice 4^4; noise floor 0.01 to 0.02). Fixed lists for n <= 20, coefficients free.
| b | 40 fields: n = 2 | 8 | 12 | 20 | 64 fields: n = 43 | 36 mild fields: n = 4 | 8 | 12 |
|---|---|---|---|---|---|---|---|---|
| 2.3 | 2.8 | 1.06 | 0.72 | 0.56 | **0.18** | 0.17 | 0.069 | 0.033 |
| 4 | 5.7 | 2.1 | 1.3 | 0.89 | **0.42** | 0.47 | 0.22 | 0.10 |
| 10 | 14.7 | 5.4 | 3.5 | 2.2 | **1.5** | 1.7 | 0.80 | 0.35 |
Noise 8 (40 fields): 1.4, 0.74, 0.62, 0.47 at b = 2.3; 9.1, 4.2, 3.6, 2.2 at b = 10. Fields: thermal ones of couplings 1 to 10, Haar random, constant links, and all of these with signs that turn chosen planes to plaquette -1. "Mild" = mean plaquettes above 0.3 in both classes, no signs. The numbers fall with n partly because few fields are fitted by many coefficients; more fields can only raise them.
On thermal fields of nearby couplings alone (43 terms, force fit) the mean remainder per site is within 0.025 of a constant at b = 4 (fields from b = 3 to 7) and within 0.015 at b = 10 (fields from 5 to infinity, flat field included); the noise is 0.012 to 0.015; at b = 2.3 it runs up to 0.05 to 0.19 between b = 3 and flat.

**D3, long-distance observable** (block box 4^4, b = 2.3; mean square of the block Polyakov loop, exact 0.2676(5) hard, 0.2573(3) noise 8). Shift of b equivalent to the error of the list; tolerance about 0.04:
| coefficients | kernel | n = 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| least squares on the force | hard | -0.032(12) | -0.091(7) | -0.109(8) | **-0.011(12)** |
| | noise 8 | -0.128(10) | -0.117(9) | -0.138(9) | -0.132(12) |
| expectations of the listed terms matched | hard | -0.037(12) | -0.051(14) | -0.036(10) | |
| | noise 8 | -0.119(10) | -0.113(11) | -0.093(12) | |
All shifts are negative: the list looks more strongly coupled than the truth, so its box number is too SMALL. This is the unsafe direction. A shift of -0.04 means a factor of about 2 in P. (ESTIMATE: one observable, one small box; the box number itself was not compared, the noise would have been larger than 1/46 in the time available. Matching for n = 8 and for noise 8, n = 4 had not fully converged.)

**One complete factor-2 step** (fine 8^4 to 4^4, Schwinger-Dyson only; lower bounds: what lies outside 43 terms is not seen). Two plaquettes leave at least 26, 25, 26 per cent (hard, b = 2.3, 4, 10) and 31, 22, 18 (noise 8 at the end). One coefficient per shape, 4 shapes: at least 7.6, 4.0, 1.7 (hard) and 8.6, 3.8, 1.8 (noise 8). A complete step is therefore not closer to a short list than one sub-step. One coefficient per shape in place of one per orientation class costs at most about 3 per cent at b = 2.3 (hard).

## 5. What this says about the plan

- **b near 2.3:** out, by a factor 18 against the 10^-2 rule and by 10^4 to 10^5 against Theorem 1. The numbers for ONE sub-step already decide it; the plan needs about 150 such sub-steps below b = 12.
- **Theorem 3 with the conditional tolerance 2 to 5 x 10^-4:** out as well at b = 2.3 and 10, on the mild fields (0.03 and 0.35 per site with 12 terms).
- **A larger b:** mean remainders of 1 to 2 x 10^-2 per site on typical fields, the size of our noise, start at b of about 4 with about 40 terms. This would be useful only together with device 1 of TWO_ENDS (response proportional to the box number, tolerance about 10^-2, OPEN), and the box at b = 4 has T of about 640 (10^13 links); at b = 10, T of about 5 x 10^9. No End A of that size is known to us.
- **What is not excluded:** a proof that controls the *response* of the box number to the remainder instead of its size. D3 shows room for it: the hard midpoint with 16 terms is inside the tolerance.

**Repairs tried here:** longer list with cubes, mixed powers and longer loops (12.8 to 12.3 per cent); five kernels; coefficients matched to expectations in place of forces. None changes the verdict.
**Next attacks, in order.** (1) A list that is not polynomial: carry the one-link integral of the staple sum exactly as one term, then loops; measure phi with the same program. (2) Keep the last fluctuation field u in the class, so that the action stays exactly local with one coefficient, and ask what End A would need for the pair (V,u). (3) D3 on the two box shapes with 16 to 30 terms and noise 16 to 32, to see whether the response stays inside 0.04. (4) Device 1 of TWO_ENDS.

## 6. Checks and planted cases

| Check | Result |
|---|---|
| Planted action with 9 known coefficients on 4^4 (hybrid Monte Carlo), recovered by SD | 1.992(10), 1.513(12), 0.097(4), -0.047(2), 0.098(3), 0.195(14), 0.049(2), 0.055(12), 0.029(1) for 2, 1.5, 0.1, -0.05, 0.1, 0.2, 0.05, 0.05, 0.03; chi^2 per term 0.87 |
| Planted wrong lists on the same data | right list: remainder 0; list of 43 without three of the planted terms: 3.31(2) per cent; plaquettes only: 14.1; w^2 and one rectangle only: 42; four unrelated terms: 19 |
| SD against REG (independent routes), plaquette coefficients, 16 runs | differences of the usual statistical size, largest 2.5 standard errors |
| Force route against integration over b (no force used): A(thermal) - A(flat) per site | 4.650 against 4.643(15) at b = 10; 4.682 against 4.605(12) at 4; 5.72 against 5.54(1) at 2.3. The differences are the remainder of the 43 terms |
| sqrt(3) phi against the direct one-link test | 0.22 against 0.26(6); 0.048 against 0.072(14) |
| Second seeds, larger gap between the halves (50 sweeps for 10), 74-term table | 43 terms: 12.6(1) against 12.8(1); 2.76(5) against 2.76(4) |
| Hybrid Monte Carlo, mean of exp(-dH) | 1.006 for the planted run; 0.975 to 1.05 elsewhere |

**Weak points.** (a) D1 uses 40 to 64 fields on a 4^4 block lattice chosen by hand; it is a lower bound up to a noise of 0.01 to 0.02, and lists for n <= 20 were fixed, not optimised for the sup norm. (b) Terms outside the 74 could lower phi; at b = 2.3 the levelling off speaks against loops and powers of this kind, not against every function. (c) The one-link test has 36 moves. (d) D3 rests on one observable in one box. (e) The law b^(-1/2) comes from three couplings. (f) The complete step has lower bounds only. (g) Single powers of the plaquette are nearly dependent; their separate coefficients mean little, their sum is stable.

## 7. Files
block.c (simulation: exact force at fixed block field, complete step, list action, all-fields test, one-link moves), terms.py (tables of 43 and 74 terms), fit.py, coef.py, matched.py, analyse.py, run.sh (all runs, into a directory given by the user), results.log (all tables). No compiled program is kept here. Nothing running.

## Revision 1 (23 Dec 2026, coordinator, after recheck/RECHECK.md)
An independent program, written on another model from the definitions only, confirms the size of the typical-field numbers at b = 2.3: relative force remainder 18.8% with 2 terms (here 20.0%), change of the remainder under one link move 0.35 +- 0.05 with 2 terms (here 0.39) and 0.32 with 4 terms. **Not re-measured:** the values with 43 terms (0.26) and the all-field value 0.18.
**Unexplained:** the full change of log rho' under one link move is 1.24 there and 1.9 here. The verdict on the plan does not rest on this number, but the difference is open.

## Revision 2 (23 Dec 2026, coordinator)
The difference between 1.24 (recheck) and 1.9 (here) for the full change of log rho' was examined. Both programs move the link in the same way (recheck, addendum). On our 36 moves at b = 2.3: rms change of log rho' 1.89 (95% bootstrap 1.34 to 2.40), of the two-term list 1.84, of the remainder 0.39; mean of exp(change of R) = 0.96 (0.85 to 1.08), where the exact value is 1. The recheck has 1.24 (0.93 to 1.54), 1.37 and 1.04(8). So both data sets pass the exact identity, and the difference is already in the change of the list action, that is in the fields and draws: a few large moves dominate (without the two largest ours is 1.51), and the ranges overlap. It is consistent with small samples; it was not removed by a longer run.
