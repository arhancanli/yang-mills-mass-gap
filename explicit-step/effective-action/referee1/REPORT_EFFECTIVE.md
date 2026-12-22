# Referee 1 on ../EFFECTIVE.md

23 Dec 2026. Internal AI referee with own programs (nothing imported from the document's programs; the list of loops, the counts, the resolvent, the caps, the determinants and the Hessian were built again). Read with it: KERNEL.md with its Revisions, ENERGY.md with Revision 1.

## 1. Verdict

**One real gap, in Theorem 3; it can be closed and all table entries survive. Two one-loop numbers are wrong by one per cent because values at momentum pi/4 are labelled p -> 0. Theorems 2, 4 and 5 and the equality of the six couplings are confirmed.**

| Item | Verdict |
|---|---|
| Lemma 1, Lemma 2 | correct |
| Theorem 2 | correct; 0.7062, 40.93 and the four rows recomputed |
| **Theorem 3, decay e^(-0.2 d)** | **first unjustified step: the boundary term has no decay in the proof given (E1). Closed by R1; the caps without decay and the first derivatives are proved as printed** |
| Theorem 3' and the flat-field paragraph | correct (finite volume; subsequence of tori) |
| Theorem 4 | correct, constant 1.636 x 10^5 |
| Theorem 5 | correct; own constants are slightly better than the printed ones |
| Six couplings: -0.7071 for all planes | confirmed by determinants at finite field, first complete step from the Wilson action, one loop (section 4) |
| **"+0.021, -0.938 for p -> 0"** | **wrong label and value: +0.0215 and -0.9286 (E2)** |
| Labels | mostly right; "CERTIFIED" is too strong for parts of flat.py (E4) |

## 2. Findings, most serious first

**E1. Theorem 3, step (4), "Weights": the boundary term.** Integration by parts on the product of balls gives b^2 sum_l (a_j)_l x (flux through |xi_l| = r, weighted with f_k - E f_k). The document bounds the last factor by sup |f_k - E f_k| <= 20. This is right for the caps without decay. For the weighted caps the sentence "each local tensor moves by at most 1, so the same estimate holds with e^(0.2 d)" does not apply: l stays near j, f_k sits at distance d from l, and sup |f_k - E f_k| does not become smaller with d. caps.py adds the same undecayed number to the weighted cap. As proved, the bound E2 e^(-0.2 d) fails to follow for d > 18 at b = 50000 and d > 146 at b = 10^5 (m-links, delta = 0.005). The same holds for the second boundary term, with r_j.
*Repair.* The expectation of f_k under the law with xi_l held on the sphere differs from E f_k by a covariance, which decays (Theorem 3 (ii) of KERNEL.md for the conditional law). This costs a factor smaller than 20 for the first term and a larger one for the second, so that at b = 50000 the three entries would grow to 6.4, 9.7, 18.1 x 10^4; but if the radial field starts at 0.9 r in place of 0.8 r, the flux falls from 1.1 x 10^(-4) to about 5 x 10^(-9), and the boundary term disappears from every row. Own numbers with the repaired term: 5.5, 7.7, 13.9 x 10^4 at b = 50000 (printed 6.2, 9.1, 16.5), 4.9, 6.4, 11.4 at 10^5, 3.9, 4.7, 8.0 at 10^6, 1.7, 1.9, 3.4 and 0.9, 0.9, 1.9 in the last two rows. Text: R1.

**E2. The values "for p -> 0" of the first sub-step.** 0.0423/2 = 0.021 and -0.4692 x 2 = -0.938 are the entries of oneloop.log at the smallest momentum of a box of 8 blocks, p = pi/4. The limit is **0.0430 and -0.4643** (relative), +0.0215 and -0.9286 (additive): own determinants on 12^3 x 16 and 12^3 x 24, both polarisations of the plane (0,1) agree to 10^(-4). oneloop_exact.log contains the first sub-step only at p = pi/6 (0.0315, -0.4663), so "CHECKED twice" is not right for the limit. This also changes answer 3 and the row "part of the shift depending on p".

**E3. Exact step against replacement (section 6).** "-0.996 against -0.707" compares p = pi/4 with p -> 0. At p -> 0 the replacement gives -0.952, -1.025, -1.033, -0.946, -0.955, -0.888 (planes 01, 02, 03, 12, 13, 23): mean -0.966, spread 0.146. So the conclusion stands (the splitting and most of the excess come from the replacement); the error of the mean is 0.26 per first step, not 0.29.

**E4. Labels and scope.**
 (a) flat.py: only the residual H_0 G - 1 is exact integer arithmetic. The weighted sums, the areas and the constants 0.7062, 1.1194, 40.93, 83.95 are double precision sums (margin 10^(-9)). The weighted residual 1.5 x 10^(-4) is not included in 83.95 x delta; with 84.22 in place of 83.95 it is, for all delta >= 0.0005, and no entry changes.
 (b) Answer 4 says "the exact step does not generate it at one loop". Checked is the first complete step from the Wilson action; for the second step only a spread of 0.004 at p = pi/4. "p -> 0" is an extrapolation in 2 - 2 cos p from two momenta; with p^2 as variable the common value moves to -0.7072, so the fourth digit is not certain, the equality of the planes is.
 (c) "1 per cent of the action at b = 10^5" is the entry (m,m) without decay factor. With the factor e^(-0.2 d) the same cap is 5 per cent, and for two e-links it is 3 and 27 per cent of the diagonal value 4.25 b.

## 3. Theorems 2, 3, 4, 5: what was recomputed

*Counts* (effective_caps.py, read off a list of all loops): entries of the second and third derivative 136, 24 and 528, 48; fourth order 544, odd third order 8; half fourth order 264 and pins 8; row norm 45.52; |grad f_j|_2^2 = 150; 26 neighbours. All as printed.
*Theorem 2.* Own resolvent on 28^4: 0.7061 and 1.1191; transport areas 40.920 and 83.914; |xi*| <= 1.473, 1.542, 1.814, 2.932 delta; inverse 0.737, 0.771, 0.907, 1.466. Refused: 0.70, 40.0, delta = 0.012. The rule "entry = rotation along the loop up to c_p" and the area rule for the comb path are correct.
*Theorem 3, without decay* (own / printed upper bound), delta = 0.005: b = 50000: first derivatives 110, 66 / 111, 69, second 12500, 13600, 19900 / 12600, 13700, 20000; b = 10^5: 109, 63 and 10200, 9500, 13000; b = 10^6: 106, 58 and 9000, 7760, 10500. The other rows also lie below the print. The continuity argument for M_1 is correct. b = 5000 refused.
*Irregular links.* The exact action is A_reg + log P_V, the derivative formula, the count 27^2 and the three hops e^(0.6) are right. The frozen links next to I have t <= r, so the constant Lambda is kept. As the document says, nothing is claimed for a single V, for second derivatives, or near an irregular block plaquette.
*Theorem 5* (second_step.py). The splitting of the one-loop form (largest eigenvalue 1 on sum zero, mixed part sqrt 5) is right. Own count of the rotation errors between the two copies: angles giving 2, 6, 10, 14 times r_1, so 672 in place of 4 x 288 = 1152 in the program; the document's constant is on the safe side. Own pairs (D_0; D_2; joint): (1.77; 2.86; 1.03), (1.24; 1.67; 0.72), (0.80; 1.07; 0.46), (0.62; 1.38; 0.35), (0.36; 1.12; 0.20), all above the table. Passing the bound through the first integration needs the fluctuation region of the first links to be convex and independent of w: true. Local search over 338 fields on the edge of the region with 432 variables: Schur complement minus bound at least 0.77 and 1.69, joint eigenvalue at least 1.52. Flat values 2, 8, 1.528. Refused: delta = 0.02 with angles 0.015. The claim "4 becomes 2 and 8; 1.23 and 1.64 at angles <= 0.003, delta = 0.005" is confirmed.

## 4. The six couplings, by a different method

oneloop_logdet.py builds the 45 variables per block as words of links, puts a wave of amplitude 0.02 into V_m on a ring of blocks, and takes the logarithm of the determinant of the full Hessian (charged and neutral part) by Cholesky; no expansion in the background, no momentum along the wave.

| | planes 01, 02, 03, 12, 13, 23 |
|---|---|
| after 1, 2, 3 sub-steps, p = pi/6 | agree with the table of section 6 in all 18 entries to 10^(-4) |
| complete step, 6^3 x 12 | -0.7444, -0.7447, -0.7449, -0.7442, -0.7444, -0.7440 |
| complete step, 8^3 x 16 | 01: -0.72804, 02: -0.72822, 03: -0.72831, 23: -0.72786 (10^3 x 16: -0.72786) |
| complete step, 8^3 x 24 | 01: -0.71645, 23: -0.71637 |
| p -> 0 | **01: -0.70706, 23: -0.70706**; the other four planes from the document's sums, which my program reproduces on common grids to 2 x 10^(-5) |

So the six couplings do not split at one loop in the first complete step from the Wilson action, abelian background, quadratic order. The statement carries the right label (CHECKED), not more.

## 5. Exact replacement texts

**R1.** Theorem 3, step (1): "*(1) Boundary.* With the radial field that is 0 for t <= 0.9 r and 1 at t = r: phi <= (12.3/r + b(4r + 2 X_o + 8X)) P(t_l >= 0.9 r), and Gaussian concentration with constant b Lambda bounds the probability (5 x 10^(-9) at b = 50000).
*(1') Decay of the boundary terms.* Let E^x be the law given xi_l = x. The remaining links have a density with Hessian >= b Lambda on a product of balls, so with m = 0.2: d/dx E^x F = E^x d_l F - b Cov^x(F, d_l S), and |x - x'| <= 2r gives, with h = e^(0.2),
   |E^x f_k - E f_k| <= e^(-0.2 d(l,k)) 2r [10 h + h^2 |grad f_k|_2 sqrt(50)/Lambda_m] <= 6.2 e^(-0.2 d(l,k)),
   |E^x d_l' S - E d_l' S| <= e^(-0.2 d(l,l')) 2r [14.1 + 15.8 h^2 sqrt(50)/Lambda_m] <= 7.9 e^(-0.2 d(l,l')) (delta = 0.005)
(26 partners with squared multiplicities 50, diagonal entry at most 14.1). In the weighted estimate the two boundary terms are therefore at most b phi |alpha_j| 6.2 and b phi |alpha_k| (6.2 + 7.9 |alpha_j|), weighted l1 norms, plus a term of order phi from U."
Step (4), last sentence: "*Weights:* each local tensor moves by at most 1, so the same estimate holds with e^(0.2 d) if the weighted norm 1.12 of H_0^(-1), Lambda_m, one factor e^(0.2) per tensor, and (1') for the boundary terms are used." In caps.py replace 0.8 by 0.9, 7.5 by 12.3 and, for decay=True, the numbers 20 and 2(G+3r) in Td by 6.2 and 7.9. The table stays (its first row can be lowered to 5.5, 7.7, 13.9 x 10^4).

**R2.** Section 0, item 3: "coefficients (b + 0.043)/2 for the planes (0,m) and 2(b - 0.464) for the planes (m,n)". Section 4, table: "one-loop shift, p -> 0 | +0.0215 | -0.929 | CHECKED (referee1/oneloop_logdet.py; at p = pi/4 the values are +0.021 and -0.938, oneloop.log)"; next row: "part of the shift depending on p | up to 0.16 | up to 0.06".

**R3.** Section 6, last bullet of "Marginal": "The mean is wrong as well (-0.966 against -0.707, both for p -> 0), so b itself is carried with an error of 0.26 in the first step." After the sentence on KERNEL.md: "KERNEL.md's values are for p = pi/4; for p -> 0 the replacement gives -0.952, -1.025, -1.033, -0.946, -0.955, -0.888."

**R4.** Section 0, item 4, fourth sentence: "A plaquette coefficient that depends on the orientation is marginal, but the first complete step from the Wilson action does not generate it at one loop; for the second step a spread below 0.004 at p = pi/4 was found, and later steps were not computed."

**R5.** Header, label line: "CERTIFIED = finite part in ball arithmetic, with inputs from flat.py, where the residual is exact and the sums are double precision with a margin." In flat.py's output and caps.py use 84.22 for 83.95.

**R6.** Section 0, item 1, last part: "Without the decay factor the cap for two m-links is 1.03 x 10^4, that is 1 per cent of the action at b = 10^5 and 0.1 per cent at 10^6 (3 and 0.3 per cent for two e-links; with the factor e^(-0.2 d) about 5 times more for m-links and 9 times more for e-links)."

## 6. Scope, and what was not checked

Theorems 2 to 5 are for SU(2), d = 4, tori with block sides above 24 (Theorem 5: every volume), the Wilson action before the first sub-step, and block fields with *every* plaquette within 0.005 (0.001 to 0.01 where stated). For fixed b a large volume always contains worse plaquettes; the document says so. Nothing is proved about a complete repeated step, and the document says so.
Not re-run: the two-step sums and the response to an anisotropy (section 6), the U(1) and two-dimensional controls (section 8), the list of orders. The arguments "Why" and "To be proved beyond one loop" were read as arguments. The covariance decay in Theorem 5 is right with a rate that is not given.
Programs: effective_caps.py/.log, oneloop_logdet.py/.log, second_step.py/.log. One reader wrote all of them.
