# The one-plane theory: does the box test survive when the other planes are switched on, and where does it fail?

Lead, 22 Dec 2026, late evening (+04). **Verdict: PROVED (small couplings: exact structure of the expansion; the corner identity), CHECKED (all numbers; Monte Carlo of the mechanism), GUESSED (the location of the failure). Nothing here is refereed. The mass gap is not proved here.**
PROVED = full argument written here, NOT REFEREED. QUOTED = theorem of others. CHECKED = floating point or Monte Carlo (one_plane/exact.log, one_plane/analyze.log). GUESSED = not proved.
Starting point: ladder/LADDER.md, Revision 1, item 5, and ladder/referee1/REPORT.md, section 6. Coupling b' on the (1,2) plaquettes and zero elsewhere is a stack of independent 2D SU(2) theories, and its box test passes at a size of about 2 to 2.7 sqrt(b'), for every b'.

## 0. Answers

1. **Small couplings: the test keeps passing, and the effect is tiny.** Switch on eps on the four mixed planes (and, if wished, on (3,4)). On every box with time side T >= 3 and at every b, the first three derivatives of the box number in eps vanish at eps = 0. The first term is Q eps^4 with an exact 2D formula (Theorem 2). Q > 0, so the test gets *worse*, and along the base Q/P(0) is about 1/b (CHECKED: b Q/P(0) = 0.75, 1.05, 1.36 at b = 10^2, 10^4, 10^6). The quartic term would double P only at eps = 3.4, 9.9, 29. So perturbation theory in eps sees nothing up to where the test actually fails.
2. **Where it fails (GUESSED, from an exact model): at eps of about (1/(2 pi)) log b, far below the uniform point eps = b.** The mechanism is not perturbative. The links in directions 3 and 4 are SU(2)-valued fields along the (1,2) layers, coupled through the layer links. When the layers are flat they are exactly 2D O(4) models of coupling eps (Theorem 3), with correlation length about e^(pi eps). The box test fails once that length is within a factor of about 20 of the box. For boxes 1.25 to 2 times the least passing size this gives eps_c = 1.24 to 1.48 (b = 10^2), 2.21 to 2.35 (b = 10^4) and 2.95 to 3.10 (b = 10^6) (table, section 5).
3. **The mechanism is CHECKED by Monte Carlo** (section 6), with one failed check reported. In the full anisotropic theory at b = 10, 40, 160, the decay rate of 1 x r loops in the mixed planes approaches the exact O(4) (flat-layer) value as b grows. At eps = 1.0 and 1.4 it agrees within 1 to 2% at b = 160. At eps = 1.8 it is still 14% above, and the approach is slower than 1/b. A planted 1D-chain model is rejected everywhere; a second planted model is rejected at two of three points.
4. **For the route (LADDER Revision 1, item 5).** Near the one-plane line the passing region is a thin sliver: eps up to about (1/pi) log T at box size T. Inside the corner, raising eps by about 0.20 per doubling of the box keeps the test passing. That is the one-loop (log 2)/pi = 0.221, less about (1/pi)(2 log 2)/x = 0.02, because the threshold for each O(4) column is 1/(368 T^2) and shrinks with T, so O4.md Theorems 4 and 5, which have a fixed threshold, do not apply verbatim. GUESSED, from (Q1) and (Q4) via O4.md. That rate is above the 0.172 the project needs, so this stretch of path obeys a ladder. But the corner description holds only while e^(pi eps) is below about sqrt(b), and the endpoint eps = b is far outside it. So the one-plane base point gives a stretch of path of length about (1/(2 pi)) log b in the mixed coupling for free, and nothing beyond. GUESSED: no saving for (Tr).
5. **Prior art.** H. Shen, arXiv:2611.39042 (28 Nov 2026), proves a volume-uniform gap for anisotropic Wilson SU(N) with beta_12, beta_34 arbitrary and the mixed couplings below an explicit b_*(4). For SU(2) that is about 7e-12 by the arithmetic of a related-work page (sources/watch). That page was read; Shen's paper itself was not opened here. Its regime is the start of item 1. It is a gap statement, not the box test with the threshold 1/46. The rStation note on flat tubes (same source) answers Shen's Remark 4. Neither, as summarised there, contains Theorems 2 and 3 or the location of the failure. No novelty is claimed.

## 1. Setting

4D SU(2) Wilson theory with one coupling per plane, weight exp(sum_p beta_p (1/2) tr U_p): beta_12 = b, beta_13 = beta_14 = beta_23 = beta_24 = eps, beta_34 = e34 (0 or eps). Box T x (2T)^3, time direction 1, which lies in the plane. P(T) = 2 log Z(T;(2T)^3) - log Z(2T;(2T)^3), and the test is P <= 1/46 (paper/SUMMARY.md).
If the time direction is 3 or 4, then at eps = 0 the box number is exactly 0, because the transfer matrix in that direction has rank one on gauge-invariant states. The referee's 20, 237, 2690 are for time in the plane, and so is everything below. That is the nontrivial case.
2D SU(2) on a torus of area A: Z_2(A) = sum_n r_n^A, with r_n = I_n(b)/I_1(b) for dimension n = 1, 2, ... and r_1 = 1.

## 2. The base line (eps = 0)

**Theorem 1. PROVED.** At eps = 0, P(T) = 4T^2 [2 log Z_2(2T^2) - log Z_2(4T^2)].
Proof. Links in directions 3 and 4 lie in no plaquette with nonzero coupling, so they are free Haar variables. The (1,2) layers at fixed (x_3,x_4) are independent 2D theories on tori of area T x 2T (box T) and 2T x 2T (box 2T); there are (2T)^2 of them in both boxes. The normalising constants are extensive and cancel, since 2 T (2T)^3 = (2T)^4. QED
CHECKED: least passing T = 20, 237, 2690 at b = 10^2, 10^4, 10^6 (the referee's numbers), computed with Bessel functions by a separate method (power series and Hankel expansion, which agree to 1e-12).

## 3. Small couplings

**Theorem 2. PROVED.** For every T >= 3, every b and every e34, P is analytic in eps near 0 and
   P(eps) = P(0) + Q eps^4 + O(eps^5),   Q = (T^4/8) [ g(2T^2)^2 - g(4T^2)^2 ],
where g(A) = <chi_1/2(U_p)> is the mean fundamental character of one plaquette on the 2D torus of area A at coupling b. e34 does not enter at this order. (For T = 1, 2 the statement is false as written: see (iv).)
Proof. log Z is analytic in eps on a finite box (it is the log of a positive entire function). Expand in joint cumulants of the transverse plaquettes s_p = (1/2) tr U_p under the eps = 0 measure, in which the transverse links are Haar and independent of the layers.
(o) *Two symmetries of the eps = 0 measure.* Flipping the sign of a single transverse link is a symmetry, so a moment of transverse plaquettes vanishes unless every transverse link occurs an even number of times in it. Flipping the sign of the direction-1 links of one layer on one slice x_1 = c is a symmetry of that layer (its centre symmetry), so any layer expectation that is odd in the layer's Polyakov loop in direction 1 vanishes.
(i) *Orders 1 and 3.* A single plaquette or a set of three cannot cover every transverse link an even number of times, except a strip of T = 3 mixed plaquettes around the time circle in one layer pair. After the transverse integrals that strip is a multiple of chi(P_a) chi(P_b), the two layers' Polyakov loops, whose expectation is <chi(P_a)> <chi(P_b)> = 0 by (o).
(ii) *Order 2.* For T >= 3, two distinct plaquettes never share both transverse links, so <s_p s_q> = delta_pq/4. The second cumulant is N/4, with N the number of transverse plaquettes; 2 N(T) = N(2T), so it cancels in P.
(iii) *Order 4.* The sets of at most four transverse plaquettes with even multiplicities are p^4, p^2 q^2, "tubes" (four distinct (1,nu)/(2,nu) plaquettes around one layer plaquette, joining layer x_nu to layer x_nu + 1), and, when T = 4, a strip around the time circle; the strip again gives <chi(P_a)> <chi(P_b)> = 0. For p^2 q^2, integrating a link that occurs only in p gives int (tr XV)^2 dV = int (1 + chi_1(XV)) dV = 1 whatever X is. So these moments are constants independent of the layers, their cumulants are extensive, and they cancel in P. For a tube, the transverse integrals int chi(AV) chi(V^-1 B) dV = chi(AB)/2 (three times) and int chi(A V B V^-1) dV = chi(A) chi(B)/2 give (1/16)^2 chi(U_p^a) chi(U_p^b). The layers are independent, which gives g^2/256. Each tube occurs 4! times in the fourth moment and in no subtracted product, so log Z gains eps^4 g(A)^2/256 per tube. Count: (layer plaquettes) x (layer pairs) = 2T^2 x 8T^2 in box T and 4T^2 x 8T^2 in box 2T. A (3,4)-plaquette carries two U_3 and two U_4 links at two different (x_3,x_4); with at most three further plaquettes only p^2 q^2-type sets close, so e34 drops out. Collecting terms gives Q. QED
(iv) *Why T >= 3.* For T = 1 or 2 two distinct mixed plaquettes share both transverse links (the time circle has length 1 or 2). Then <s_p s_q> and order-four products of two strips are multiples of <chi(P_a) chi(P_a')> <chi(P_b) chi(P_b')>, Polyakov-loop correlators of the layers, which are nonzero and depend on T. Every box that matters here has T >= 20.
CHECKED: the tube integral by Monte Carlo over Haar links (1.104e-2 against 1.104e-2; a PLANTED 1/64 in place of 1/256 is rejected at more than 5 sd); the torus formula for g by direct integration on the 1 x 2 torus (0.9 sd; a PLANTED formula with sphere weights d_n^2 is rejected at 243 sd).
**Numbers (CHECKED; computed without cancellation, writing r_n = 1 + expm1):**

| b | T | P(0) | Q | Q/P(0) | eps at which Q eps^4 = P(0) |
|---|---|---|---|---|---|
| 10^2 | 20 | 1.85e-2 | 1.38e-4 | 7.5e-3 | 3.4 |
| 10^4 | 237 | 2.16e-2 | 2.27e-6 | 1.05e-4 | 9.9 |
| 10^6 | 2690 | 2.16e-2 | 2.93e-8 | 1.36e-6 | 29 |

Q > 0 at all six points computed (also at 1.5 T). Reason, at the level of a heuristic: a tube is an extra coupling between neighbouring layers' plaquettes, which raises the effective b of each layer, and a larger b needs a larger passing box. Size: the leading parts of g(A) - g(infinity) cancel to order 1/b^2, so Q/P(0) is of order T^2/b^2, about 1/b along T of order sqrt(b).
*Limits of Theorem 2.* It is a statement about Taylor coefficients at fixed T and b. The remainder is not controlled uniformly in T, b, and the radius of convergence of P on a large box is not known. Uniform control would need a cluster expansion; for the gap (not the box test) that is Shen's theorem, with a tiny threshold.

## 4. The mechanism of the failure

**Theorem 3 (corner identity). PROVED.** Let M(eps) be the theory with U_1 = U_2 = 1 imposed and e34 = 0. Then the box number of M is exactly
   P_M(T;eps) = 8 T^2 P_O4(T;eps),
where P_O4(T;b) = 2 log Z(T,2T) - log Z(2T,2T) is the box number of the 2D O(4) model exp(b sum s.s') in the notation of ladder/o4/O4.md.
Proof. By (P1) of STIFFNESS_4D.md each pair (nu; x_3, x_4), nu = 3 or 4, carries an independent O(4) model on the (1,2) torus, of sides T x 2T in box T and 2T x 2T in box 2T. There are 2 (2T)^2 = 8T^2 such pairs in both boxes. QED
*Consequence, relative to [S] (QUOTED via O4.md, Theorem 3 and (Q1)).* P_M(T;eps) <= 1/46 needs P_O4 <= 1/(368 T^2), so T m(eps) must grow like 2 log T, with m(eps) of order eps^(1/2) e^(-pi eps). So the least passing size of M is e^(pi eps + O(log eps)): the corner has length slope pi per unit of mixed coupling.
*Relation to the real theory (GUESSED).* At large b the layers are nearly flat over areas small compared with b. In axial gauge their links carry independent plaquette variables of spread b^(-1/2). The transverse fields are then O(4) spins in a random SO(4) background, acting on the left from one layer and on the right from the next, which is close to M on scales below about sqrt(b). The flat-layer limit also has nontrivial layer holonomies, which twist the O(4) boundary conditions; M keeps only the trivial ones.
**Decoupled-column estimate (GUESSED):** P(T;b,eps) ~ P_layer(T;b) + 8T^2 P_O4(m(eps) T). P_O4 is taken from the continuum table of O4.md 4.1 for x = mT <= 6 and the one-particle form 8 e^(-x) (2x/pi)^(1/2), matched at x = 6, beyond; m(eps) is taken from O4.md 4.2 (m = 4/T at the level x = 4), extended by (Q4) with the measured 11% factor.

## 5. Where the test fails (GUESSED; arithmetic CHECKED in exact.log)

| b | T | P_layer | x = mT needed | m needed | eps_c | (1/(2 pi)) log b |
|---|---|---|---|---|---|---|
| 10^2 | 25 | 3.3e-5 | 15.6 | 0.625 | 1.24 | 0.73 |
| 10^2 | 40 | 1.4e-17 | 16.6 | 0.415 | 1.48 | 0.73 |
| 10^4 | 296 | 2.7e-6 | 20.7 | 0.070 | 2.21 | 1.47 |
| 10^4 | 474 | 1e-23 | 21.7 | 0.046 | 2.35 | 1.47 |
| 10^6 | 3362 | 1.7e-7 | 25.7 | 0.0076 | 2.95 | 2.20 |
| 10^6 | 5380 | 4e-30 | 26.6 | 0.0050 | 3.10 | 2.20 |

The required x grows like 2 log T + 6, so eps_c = (1/pi)(log T - log(2 log T)) + O(1). Along T of order sqrt(b) this is (1/(2 pi)) log b - (1/pi) log log b + O(1). The fitted slope of eps_c against log T over the three b is 0.35, against 1/pi = 0.32.
**In words:** the one-plane box passes while the O(4) correlation length e^(pi eps) of the transverse fields is below about 1/20 of the box. On the straight path from (b, 0) to the uniform point (b, b), the test fails at eps of about 1 to 3 for b from 10^2 to 10^6, nowhere near eps = b.
Is the failure real, and not an artefact of the estimate? At fixed T and eps -> b, the box is a small box at weak uniform coupling, where P grows like (3/2) log b (../box-number result 2, confirmed in ladder/LADDER.md 2.6). So the test certainly fails somewhere on the path. Where exactly is GUESSED.

## 6. Monte Carlo check of the mechanism (CHECKED; one program, aniso_mc.c; analysis analyze.py, analyze.log)

Heat bath plus over-relaxation, validated on the isotropic theory: plaquette 0.6021 at beta = 2.3 and 0.6526 at beta = 2.5 (8^4), against the literature values of about 0.602 and 0.652 (from memory), and 0.1963 at beta = 0.8, against the strong-coupling value I_2/I_1 = 0.196.
Lattice 48 x 48 x 2 x 2, e34 = 0, 300 thermalisation sweeps and 1600 measurements 2 sweeps apart (each sweep: heat bath plus 3 over-relaxation passes), jackknife over 20 blocks. Observable: 1 x r loops with the short side in direction 3 or 4. In M (flat layers) this is exactly the O(4) two-point function at distance r. Effective mass at a fixed r* per eps:

| eps | r* | M (flat layers) = O(4) | b = 10 | b = 40 | b = 160 | 1D chain (PLANTED) | O(4) corr. length 1/m | ((b=160) - M) x 160 / (((b=10) - M) x 10) |
|---|---|---|---|---|---|---|---|---|
| 1.0 | 3 | 1.0908(53) | 1.2532(113) | 1.1502(80) | 1.1015(99) | 1.426 | 0.92 | 1.05 |
| 1.4 | 5 | 0.5927(42) | 0.8227(105) | 0.6869(60) | 0.6056(47) | 1.125 | 1.69 | 0.90 |
| 1.8 | 7 | 0.2735(16) | 0.5797(93) | 0.4012(27) | 0.3111(8) | 0.918 | 3.66 | 1.96 |

Checks (analyze.log): **10 of 12 passed.**
- Passed at every eps: the full theory moves towards M as b grows (b = 10 -> 160), and the PLANTED model "the transverse links are 1D chains, m = -log I_2/I_1" is rejected by 50 to 400 sd.
- Passed at eps = 1.0 and 1.4: at b = 160 the rate agrees with M within 4 sd or 5% (1% and 2% off).
- **Failed at eps = 1.8:** at b = 160 the rate is still 14% above M. The excess times b is 1.6, 2.4, 1.7 at eps = 1.0; 2.3, 3.8, 2.1 at eps = 1.4; and 3.1, 5.1, 6.0 at eps = 1.8. So for eps <= 1.4 the excess falls like 1/b within the noise (excess times b between 1.6 and 3.8), while at eps = 1.8, where the corner correlation length is 3.7, the excess times b still grows with b.
- **The second PLANTED model** ("1D chain at coupling 2 eps") is rejected at eps = 1.0 and 1.8 but not at 1.4, where it happens to give 0.607 against 0.593 (3.4 sd). It is a poor discriminator at that point. I report this as a failed check of the test design and did not change it.

Reading. The transverse fields of the anisotropic theory are the O(4) fields of M, up to a correction that adds to their decay rate and grows with (correlation length)^2/b. The correction has the sign that makes the transverse sector *more* disordered than M. So M overestimates the transverse part of the box number, and the eps_c of section 5 is, if anything, slightly low. At the failure points of section 5, (corner length)^2/b = (T/(x sqrt b))^2 lies between 0.02 and 0.06, compared with 0.08 at eps = 1.8, b = 160. With a rate excess of up to about 15% there, eps_c rises by at most about (1/pi) log 1.15 = 0.05. GUESSED, extrapolated from b <= 160.
Side remark: the correlator masses of M are 15 to 20% above the O(4) masses read from box levels in O4.md 4.2 (1.09 against 0.89 at eps = 1.0, 0.59 against 0.49 at 1.4). The two are different definitions at small sizes. This moves eps_c by about 0.06, as noted in section 7.

## 7. Self-review: where I looked for my own mistakes

- *Theorem 2, the list of fourth-order terms.* The risk is a missed layer-dependent term. My first version claimed the result for every T; it is false for T = 1, 2, where plaquettes wrap the short time circle (now (iv)). I then checked the possible supports again: p^4; p^2 q^2 with shared links (constant by the chi_1 integral); tubes; strips around the time circle for T = 3, 4 (zero by the layer centre symmetry); anything containing a (3,4)-plaquette (only p^2 q^2-type at this order). Strips around the direction-2 circle need 2T >= 6 plaquettes. Not machine-checked. A brute-force check of the eps^4 coefficient on a tiny anisotropic lattice was not done; the two ingredients were checked separately.
- *Sign of Q.* CHECKED only at six points; not proved.
- *Theorem 3* is exact for M, but M is not the theory along the base. The link from M to the real theory at finite b is GUESSED, and section 6 tests it only at b <= 160, eps <= 1.8, on one lattice shape with 2 x 2 transverse extent.
- *Estimate of eps_c.* It adds the layer and O(4) box numbers, neglects the layer holonomies, and uses lattice O(4) masses read from box levels (O4.md), which are 15 to 20% below the correlator masses measured in section 6 at eps = 1.0 and 1.4. That moves eps_c by about (1/pi) log 1.2 = 0.06. The (3,4) coupling, if switched on, couples the O(4) columns. Once the O(4) correlation length is large it is not weak (it acts over correlated blocks), so with e34 = eps the failure could come earlier. Not computed.
- *Time direction.* Only time in the plane. With time along 3 or 4, at eps = 0 the number is 0; for eps > 0 that case was not computed.
- *Units.* b and eps are plaquette couplings in the normalisation exp((beta/2) tr U); for the O(4) fields this is exp(eps s.s'), the normalisation of O4.md. T counts lattice steps. eps_c is a pure number.

## 8. Files

one_plane/exact.py, exact.log (2D exact quantities, quartic coefficient, estimate; 8 checks, 3 planted; about 30 s). one_plane/aniso_mc.c (cc -O3 -o aniso_mc aniso_mc.c -lm), run_all.sh, runs/*.txt (12 runs, about 2 to 4 minutes each on the loaded machine), analyze.py, analyze.log. Nothing committed, nothing published, nothing left running.
