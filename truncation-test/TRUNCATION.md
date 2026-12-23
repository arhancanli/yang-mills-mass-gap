# TRUNCATION: does a short list of local terms reproduce the box number of the exactly blocked theory?

Lane truncation-test, 23 Dec 2026, 09:47 (+0400). A **measurement on tiny boxes, not a proof**; one author, one new program (pbox.c), not refereed. 4D SU(2), b = 4/g^2, P(T) = 2 log Z(T;(2T)^3) - log Z(2T;(2T)^3). MEASURED = Monte Carlo with statistical errors.

## 0. Verdict

1. **The plan of TWO_ENDS is not revived.** The hoped-for result, a difference well below 0.08 in b already for a short list and falling with its length, was not found.
2. **Up to 4 terms: out.** One complete step at b = 2.3, T = 2: P_exact = 2.1(2); lists of 1, 2, 4 terms fitted to the action give 14.3, 13.8, 13.7. One coupling fitted to the block plaquette (b' = 2.127) gives 10.4. Each is a shift of b by more than +0.2; the chain can afford 0.08.
3. **8, 16, 43 terms at b = 2.3 are inside 0.08, but do not converge:** shift -0.002(9), +0.024(10), +0.046(10). The list of 43 is not better than the list of 8, whose agreement must be read as chance.
4. **At b = 2.5 they fail:** P = 3.6(4) and 4.7(5) for 16 and 43 terms, exact 8.7(5); shift -0.165(9) and -0.145(11).
5. **One sub-step, b = 2.3** (fair share of the budget about 0.02): 4 terms -0.039(12); 16 and 43 terms more than +0.1. The Polyakov loop had suggested -0.011(12) for 16 terms (REMAINDER, D3): that stand-in was too optimistic.
6. **Not decided:** the region the plan really uses, P near 1/46. The only point near it (b = 2.1, 16 terms) gives P = 0.16(12) against 0.03(2), shift +0.027(21): compatible with zero and with most of the budget. T = 3 was started and not finished. At T = 2 many loops of the lists close around the box, so this T is unfavourable to the lists. "Dead for good" is therefore shown for lists of at most 4 terms, not for 8 to 43 terms at larger T.

## 1. Intuition

- P compares two shapes. A constant per site cancels; what is left is what the two shapes see differently: excited states winding round the short direction. A remainder R changes P only through the difference of its mean values in the two shapes.
- *Why a list could work:* that difference is much smaller than the size of R. *Why it need not:* the fit minimises the error of the local force, and P depends on a nearly flat direction of that fit, the effective coupling at long distance.
- *Extremal case:* one coupling. The hard midpoint smooths the block plaquette, so a coupling fitted to it (2.127) is far above the coupling that has the right P (about 1.87 to 1.9 at T = 2).
- *Units.* The fine theory at b with 2T sites corresponds to the block theory with T sites. A shift is measured on the fine b.

## 2. The exact relation used

KERNEL Theorem 1: with normalised Haar measure, (V,u) are independent and the integral of rho' over V is Z of the fine box. No constant per site appears at all; one in the list would cancel, since 2|B_1| = |B_2|.
- **Complete step (four sub-steps):** P_block(T) = P_Wilson(2T; b). T = 2 needs fine 4 x 8^3 and 8^4.
- **One sub-step, blocked direction = time:** P_block(T) = 2 log Z_W(2T x (2T)^3) - log Z_W(4T x (2T)^3). **This is not P_Wilson(2T; b):** the spatial side stays 2T, so the statement for a factor 2 does not carry over. T = 2 needs 4 x 4^3 and 8 x 4^3; P levels off there because the spatial box is small.
- One sub-step, blocked direction in space: fine T x 4T x (2T)^2 and 2T x 4T x (2T)^2. Not run.

## 3. Method

(i) *Slopes:* dP/d(lam) = 2<S>_(B_1) - <S>_(B_2) when all coefficients are scaled by lam. Used for the exact side, integrated in b with a spline from b = 2.1, where P = 0.03(2) from EVIDENCE.
(ii) *Regluing:* one field on the links of B_2, action (1-s) S(two boxes B_1) + s S(one box B_2). Then P = int_0^1 <S_A - S_B>_s ds, at the target coupling only. Used for the lists, eight nodes in s = u^2(3-2u).
Updates: one link at a time; all loops through the link collected, exact heat bath for the linear part, accept/reject for powers and products.
Coefficients: least squares on the force. Sub-step: block.c of REMAINDER rerun (43 terms: plaquettes 1.413 and 1.384, published 1.406 and 1.400). Complete step: Schwinger-Dyson, 1500 configurations, fine 8^4. The published lists of 4 and 16 terms have no printed coefficients, so they were refitted.

## 4. Validation

| check | result |
|---|---|
| 2D SU(2), 2 x 4 torus, exact by characters: plaquette action b = 3; action 2w + 0.8w^2 - 0.3w^3 | 0.0205(23) for 0.0214; 0.0052(24) for 0.0044 |
| dP/db at T = 2, b = 1.75 and 1.9, against EVIDENCE | 5.40(14) for 5.55(12); 21.53(21) for 21.39(17) |
| dP/db at T = 4, b = 2.2, against EVIDENCE (mean of its four runs) | 4.5(2.8) for 4.3(1.1) |
| P(T = 2; b = 1.9): regluing against slopes | 2.485(43) for 2.448(45) |
| change of the action under a one-link update against full recomputation, lists of 4, 16, 43, all s | largest error 1.5e-11 |
| 16-term list on 4^4: expectations of all terms against block.c (hybrid Monte Carlo, other program) | largest deviation 1.7 standard errors |

**Repaired on the way.** With five Gauss points in s the regluing was biased, since the integrand is steep near s = 0 and 1: 2.58(5) at b = 1.9, and 1.81(11) for the small box at b = 2.5, where slopes give about 2.7. Those values are not used for any comparison. (The 2D rows used five points; there P is small and the integrand is smooth.)

## 5. Results

"force" = coefficients fitted to the action; "matched" = coefficients chosen so that the listed terms have their exact block expectations on 4^4. Samples = independent samples, all nodes. Shift = b_eq - b, with P_exact(b_eq) = P_list. Positive: list too weakly coupled, P too large. Negative: P too small, the unsafe direction. Either sign costs its size in the chain.

**Complete step, T = 2, b = 2.3. P_exact = 2.08(20), dP/db = 33(3).**
| list | P | ln(P/P_exact) | shift of b | samples |
|---|---|---|---|---|
| 1 coupling, force (2.261) | 14.27(12) | +1.93 | > +0.2 | 77000 |
| 1 coupling, matched to the plaquette (2.127) | 10.44(8) | +1.61 | > +0.2 | 165000 |
| 2, force | 13.77(11) | +1.89 | > +0.2 | 93000 |
| 4, force | 13.70(13) | +1.89 | > +0.2 | 62000 |
| 8, force | 2.03(19) | -0.03(14) | -0.002(9) | 27000 |
| 16, force | 3.04(42) | +0.38(17) | +0.024(10) | 11000 |
| 43, force | 4.20(47) | +0.70(15) | +0.046(10) | 8000 |
| 2 shapes (plaquette, rectangle), matched | 0.56(19) | -1.3(3) | -0.11(4) | 31000 |
| 4 shapes (and twist, coplanar pair), matched | 0.93(22) | -0.8(3) | -0.056(31) | 20000 |

Errors of the coefficients add 0.15 to the error of P for 43 terms; for 16 terms this was not evaluated.

**Complete step, T = 2, other couplings.**
| b | P_exact | list | P | shift |
|---|---|---|---|---|
| 2.1 | 0.030(20), from EVIDENCE | 16, force | 0.16(12) | +0.027(21) |
| 2.5 | 8.7(5), other spline 9.6 | 16, force | 3.58(39) | -0.165(9) |
| 2.5 | same | 43, force | 4.71(54) | -0.145(11) |

At b = 2.5 the 43-term list has dP/dlam = -0.3(2.0): its P no longer grows when all coefficients are scaled up. So no common rescaling repairs it. P is 400 times the threshold there; the plan never works in that region.

**One sub-step, time = blocked direction, T = 2, b = 2.3. P_exact = 1.67(8), dP/db = 8.7(4).**
| list | P | shift | samples |
|---|---|---|---|
| 4, force | 1.31(9) | -0.039(12) | 82000 |
| 16, force | 3.33(29) | > +0.1 | 11000 |
| 43, force | 3.17(32) | > +0.1 | 9000 |

The exact P reaches only about 2.3 at b = 2.4, the end of our range; hence the bounds.

**T = 3.** Exact side at b = 2.5 (fine 6 x 12^3 and 12^4): 4.3(1.1), slope 65(9). The lists were not finished: **no T = 3 comparison exists.**

## 6. How does the difference fall with the length?

It falls sharply between 4 and 8 terms (the 8 are the first to contain rectangles of all three orientations) and then not at all: 0.00, 0.02, 0.05 at b = 2.3; -0.165, -0.145 at b = 2.5. The force error of the same lists does fall steadily (0.19, 0.10, 0.04 of the part seen by 43 terms). **So a better fit of the action does not mean a better box number.** Matching expectations is no better: errors of -0.11 and -0.06 with 2 and 4 shapes.
A possible cause, not tested: at T = 2 rectangles of length 2 and longer loops close around the box. The exact theory has its own wrapping terms, which a bulk list does not know.

## 7. What it means for the plan

**In which norm the remainder would have to enter.** Let R = sum_x r_x = log(list density) - log rho', and let <.>_s be the mean with weight rho' e^(sR). Then exactly
  P_list - P_exact = int_0^1 (2<R>_(B_1,s) - <R>_(B_2,s)) ds = |B_2| int_0^1 (<r>_(B_1,s) - <r>_(B_2,s)) ds, <r> = mean per site.
The norm needed is **sup over s of |<r>_(B_1,s) - <r>_(B_2,s)|**, the difference of one local mean value in two shapes, not the sup norm or the rms of r.
- Measured with 43 terms at b = 2.3: 2.1/256 = 0.008 per site (complete step), 1.5/256 = 0.006 (sub-step). The sup norm of the sub-step remainder is at least 0.18. So the gentler norm gains a factor of about 30 at P of about 2.
- Needed at the threshold, margin 1/92 on 256 sites: 4 x 10^-5 per site. The difference must therefore also shrink in proportion to P. Our point at b = 2.1 gives 0.0005(5) and cannot confirm this.
- A response bound without a volume factor is false in general (leads/referee_response): a theorem needs the extra hypothesis that P is carried by local excitations.
- *Correction to the background:* the tolerance factor 360 to 770 of COARSE is against TWO_ENDS Theorem 1. Against its Theorem 3 (0.0008 per site, short-range terms) it is 50 to 100 (coarse/referee1, finding 8).

**Consequence.** It is not true that only a theorem in a gentler norm is missing. Even as a measurement, the truncated theory misses the box number by an amount comparable with the budget of a step or larger, and we have no list that improves with its length.

## 8. Weak points

(a) T = 2 only. (b) P is about 2 at b = 2.3, near 100 times the threshold; the shift there is a stand-in for the shift at 1/46. (c) P_exact at T = 4 starts from 0.03(2) taken from EVIDENCE and uses its slopes as extra data; the spline error is included, the choice of spline moves P by 0.05 at 2.3 and 0.9 at 2.5. (d) Coefficients of the complete step come from one run per coupling on a block box 4^4, the same size as B_2. (e) First step from the Wilson action only; later steps start from another action. (f) Hard midpoint only.

## 9. Next attacks, in order, with cost

1. **T = 3 with P below 0.5** (b about 2.35 to 2.4), lists of 8, 16, 43: decides whether the scatter at T = 2 is wrapping. ESTIMATE from our error rates: 4 core hours for the exact side, 1 for 8 and 16 terms, 3 to 4 for 43 terms (error 0.1 on P).
2. b = 2.1, T = 2, lists of 8, 16, 43 to an error of 0.03 on P: about 0.3, 0.5 and 5 core hours.
3. A list fitted to P itself (one common factor on all coefficients chosen at T = 2), tested at T = 3: if one factor works at both sizes, the error is only a change of coupling and can be absorbed.

Used here: 0.80 core hours for pbox, about 0.3 for block.c. Nothing running.

## 10. Files
pbox.c (box number of a list; self test with ntherm = -1), an.py, exact.py, compare.py (tables), valid.py (2D and Wilson checks), coefs.py, match.py (fits), run.py (two jobs at a time, memory gate), mk1, mk_exact, mk6, mk9, mk10 (job lists), results.log (tables, coefficients, one line per run). Terms and exact block runs: ../two-ends/remainder/terms.py, block.c.
