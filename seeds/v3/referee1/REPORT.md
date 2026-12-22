# Referee report on SEEDS3.md (P(2;b) <= 0.0445 on [0.85, 0.91], overlaps on the slice 2^3 by layer tables)

23 December 2026. Read: SEEDS3.md, layer.c, slice3.py, boxes3.py, cert3.py, verify3.py, test3.py, all logs, SEEDS2.md (Revision 1) with its report. SEEDS3.md was not changed. Internal AI referee, no outside review. The rounding of the double precision tables is outside this report: everything below is under the allowance stated in section 0 of SEEDS3.md.

## Verdict

- **No false step found in the proof of P(2;b) <= 0.0443 on [0.85, 0.91].** The layer formula, the tail bounds, the Temple step, the recovery of the doubling loss, the shifted lower bound, the chord between the nodes and the join at 0.85 are right. Items 3 to 6 are small gaps in the text; they change no number shown.
- **First false statement: section 0, item 4 (with section 6 and section 8, next step 3).** The bound for E >= 6 is not the only limit. Explicit blocks (6;6), (6;8) cannot reach b = 0.95 as claimed: with these parts set to zero the program still gives 0.0643, and 0.0489 if also the tables at 2b had no truncation error. At b = 1.0 the program gives 0.19 without any bound for E >= 6 (item 1).
- **Second: the Z_2 test of section 5 proves nothing about states with vertical links.** The test program keeps the SU(2) factor d_p = 4, where Z_2 needs 1. So all these overlaps are wrong by a factor 2. The test passes only because it replaces the shell sums by a constant 10^5 times too large. The quoted "0.45" is this factor 2 (item 2). The factor d_p for SU(2) is right, and with a corrected test the program passes with a sharp bound.

## Required changes, with exact text

**1. What stops the bound.** `limit.py` switches off single losses in cert3.py (diagnosis, not certificates):

| P(2;b) | 0.90 | 0.91 | 0.92 | 0.95 | 1.0 |
|---|---|---|---|---|---|
| as in the document | 0.0316 | 0.0441 | 0.0638 | 0.2527 | 4.11 |
| truncation error at 2b set to 0 | 0.0291 | 0.0392 | 0.0539 | 0.1703 | 1.67 |
| E = 6 removed from the supremum bound | 0.0181 | 0.0218 | 0.0265 | **0.0643** | 1.24 |
| E = 6 removed, no error at 2b | 0.0178 | 0.0211 | 0.0249 | **0.0489** | 0.40 |
| E = 6 and 8 removed, no error at 2b | 0.0174 | 0.0206 | 0.0240 | 0.0443 | 0.33 |
| all of E >= 6 against E >= 6 removed | 0.0169 | 0.0197 | 0.0227 | 0.0371 | **0.19** |
| the same, no error at 2b | 0.0168 | 0.0195 | 0.0223 | 0.0348 | 0.10 |

Section 0, replace item 4 by:
> 4. **b = 0.95 and 1.0 are not reached.** The largest loss is the crude bound (supremum of s^2) x int W^2 for the states with E >= 6. It is not the only one. At 0.95 the shell E = 6 alone does not decide: without it the bound is still 0.064. At 1.0 the bound is 0.19 even without any loss from E >= 6. A second loss is the cut E = 8 of the closed tables at the doubled coupling 2b: its stated error is 9 per cent of the bound of int W^2 at b = 0.91, 19 per cent at 0.95 and 38 per cent at 1.0. Without this error 0.0441 at b = 0.91 would be 0.0392.

Section 6, after the first table add:
> The cut in this table is the cut of the column at b. The closed tables at 2b were cut at E = 8 in all runs; a larger cut there does lower the bound (section 0, item 4).

Section 6, second table, replace the rows 0.95 and 1.0 by:
> | 0.95 | E >= 6 against E >= 6, charged sectors: 0.22 of the 0.253 | not known: explicit blocks (6;6), (6;8) (about 3400 states s, 1 to 10 core hours, ESTIMATE) are not enough. With E = 6 removed completely the program gives 0.064, and 0.049 if also the error at 2b is 0. A better bound for E >= 8 is needed too | 2 GB per piece |
> | 1.0 | the same, int W^2 s^2 for E = 4, and the error at 2b | not known: without any loss from E >= 6 against E >= 6 the program still gives 0.19 | - |

Section 8, replace "(3) blocks (6;6), (6;8) and better int W^2 s^2 at 2b, for 0.95" by:
> (3) closed tables at 2b to E = 10; (4) for 0.95: blocks (6;6), (6;8) together with a better bound for E >= 8 against E >= 8 (for example a cut-off layer by layer). Neither of the two is enough alone.

**2. The Z_2 test.** In the function z2 of test3.py replace `S3.cert2.shell = lambda *a: arb(64)` by
> `S3.cert2.shell = lambda n, x, c, E, p: {6: 4, 8: 1}.get(E, 0)*tt(x)**E`

(a 2 x 2 layer has 4 closed Z_2 states with E = 6 and 1 with E = 8) and in the loop "K and x again with the exact weights" replace `c = s.c; L.KK` by
> `c = s.c; L.dp = 1.; L.KK`

`z2stated.py` does the same with own exact numbers:

| error / stated error | E = 4 | E = 6 | E = 8 | derivative columns | blocks |
|---|---|---|---|---|---|
| as in test3.py | 0.0001 | 0.45 | 0.27 | - | - |
| true shell sums, d_p = 4 | 0.51 | **140** | **36** | **20** | **65** |
| true shell sums, d_p = 1 | 0.51 | 0.29 | 0.16 | 0.10 | 0.08 |

Section 5, replace the item "Z_2 gauge theory on 2^3, exact" by:
> - **Z_2 gauge theory on 2^3, exact:** Z_3, columns, derivative columns and all blocks, 8 twists: true error at most 0.51 of the stated error. In the first version of this test the factor d_p had the SU(2) value 4 in place of 1, so overlaps with vertical links were wrong by a factor 2; this was hidden because the shell sums in the stated error had been replaced by a constant 10^5 times too large. Found by the referee. With the true shell sums the wrong factor gives 140 times the stated error. The factor d_p for SU(2) is not tested by Z_2; it is tested by the Monte Carlo values, the strong-coupling orders and the comparison of axes in referee1/.

test3.log must be made again after the change. (test3.py itself was not run here: it needs about 1 GB.)

**3. Section 5, item "verify3.py", and cert3.py.** The second chain is not weaker everywhere: at 0.905 and 0.91 its bound is lower (0.0437 against 0.0441). Cause: for two fluxes and E = 4 the first program uses only the table value at 2b, the second only the proved bound 8(cr + DD + 4 int W^2), which is smaller there. Add:
> At b = 0.905 and 0.91 the second program is lower, because for the two-flux states with E = 4 it uses the bound of SEEDS2 for int W^2 s^2, and the first program the table value with its error at 2b.

Optional, in cert3.py: `s4d = cert2.mn(dia(4, (1, 1, 0)), 8*(hi(pre*C2.cr)+g['DD']+4*G))`. The first program then gives 0.0312, 0.0434, 0.0624 at 0.90, 0.91, 0.92.

**4. Section 3, "Face labels above n = 9".** From W' >= W(1 - eps) follows W <= W'/(1 - eps), not W <= W'(1 + eps). The programs use 1 + eps (slice3.py: ncut2; both final programs: (1 + ncut)^4 and int W^2), and 8 times the error of one face in place of (1 + x)^8 - 1. Effect: a relative 1e-15 for the traces at b; at 2b, where eps for V^2 is 0.008, the upper end of Z_3 grows by 6e-6 (`facelabel.py`). Replace the last clause by:
> W(1-eps) <= W' <= W(1+eps) holds for the operators, so eigenvalues of T are at most 1/(1-eps) times those of the cut operator (in the same way for V^2 and int W^2 at 2b).

and use 1/(1 - eps) in the programs.

**5. Section 3, "Derivatives in b of a tail".** For open ends the program also uses the case E_I >= r + 2, E_I' >= 6 with r + 2 up to 8, but the constant is 6 + 6.2 s_6(1.2b)/s_6(b), written for E_I >= 6. Add:
> In the case E_I >= r + 2 <= 8, both large, the constant needed is 8 + c s_6(1.2b)/s_6(b) with c = max E (K_I(b)/K_I(1.2b)) <= 2.7 for b <= 1.82; this is below the constant used (15.6 against 27.7 at b = 0.9).

**6. Section 2, "All states".** The sentence covers neutral states only. Add:
> For the blocks a pair (s, t) needs one common axis with flux 0 on which s or t has energy 0 and the other at most 2. Such an axis exists for all pairs used, also in the charged sectors; the program stops if a pair has none, and the numbers of pairs are tested.

**7. Section 8, "in the version of 23 December, 02:07".** cert2.py was changed at 02:26, before the data were made. Replace by: "cert2.py in the version of 23 December, 02:26, check2.py of 02:07" (better: SHA-256 sums).

## What was certified, step by step

**(1) Layers.** The kernel of a bond is sum over I of K_I phi_I(U) R(h) phi_I(U'); the integral over the vertical links gives 1/d_p, the unit norms give d_p and d_p^(1/2); result d_p^(1/2). The unit invariants of type p are a complete orthonormal set of the invariant vector-valued functions, so sum over I of x^2 = int V^2 |a phi_I'|^2, and with fixed I it is int V^2 (a . phi_I)^2. Multiplicities at the vertices are the pairs (j, j') of the coupling tree. On sides of length 2 all eight links of a layer and all 24 plaquettes are distinct. The twists xz and yz act by the flux of I' alone when the twisted stack lies in the bond without vertical links; its position is irrelevant. Images: 4, 4, 4, 8.
**(2) Truncation.** All missing pairs are covered (E_I' <= 4; E_I <= r with E_I' >= 6; both large). Parities and first missing energies (10, or 9 for neighbouring ends) are right. Suprema 1, 16, 260 are right (own count 260). E >= 6 against E >= 6: K_s K_t <= (K_s^2 + K_t^2)/2, then sum K_s^2 sup s^2 int W^2. No monotonicity of the overlaps in b is used: between the nodes the unnormalised log Z(2,4,4,4) is convex (768 plaquettes), the chord minus 768 log c_0 is concave, and the normalised Z(4^4) is nondecreasing.
**(3) Upper bound.** int W Y and int W Y^2 from the derivatives are right, also with twists. The Temple bound is increasing in mu and in <T^2>, decreasing in rho when <T^2> > mu^2; both conditions are asserted. mu = |J|_HS >= lambda_2 by interlacing. Lemma 3 of SEEDS2 is used correctly; every (E_s; E_t) appears once, tails in both orders. Three fluxes start at E = 6. **Loops t of SEEDS2, Revision 1:** the old number of a straight string is not used anywhere. The first program computes every state with E = 4 by itself (counts 54, 16, 32; for one flux the smaller of this and 16 x 4 int W^2); the second uses sup t^2 = 4, that is 4 int W^2, for each loop t. Recovery: e_2 by interlacing and Cauchy-Binet is right; the sets S are different; signs of the twists are right.
**(4) Lower bound.** Own derivation gives the same couplings and exponents: I^4 at b+2d, I^3 at b+3d, I^2 x 4 with b+2d and b+3d, I x 4^2 with b+3d for the long plane, 4^3 at b+2d; plaquettes 24, 6, 4+16, 32+32, 192, 1536. |J|^2 = Z(4,4,2) - a^2 - 2|c|^2 is exact.
**(5) Join.** The first cell starts at 0.85, where SEEDS2 ends. The 1200 cells were run again from the stored sums: 0.0442366.
**(6) Changed tests.** Both changes are legitimate. A planted sign that the program never reads tests nothing, and the new one is seen (asymmetry 0.43). Two approximate numbers can agree only within the sum of their errors. The test with a real defect is the Z_2 test (item 2).
**(7) Limit of the method.** Not as claimed, see item 1.

## Tests of the formulas (`run_all.sh`)

| Test | Result |
|---|---|
| `z2ref3.py`, own code, exact Z_2, 8 twists, u = 0.2 and 0.3: layer formula, all 2048 neutral states per twist with vertical links in one bond | equal to 1e-14 |
| the same: cut and tail bound, state by state | holds; largest error/bound 0.99, so the bound is sharp |
| `z2ref3.py`, slices 2 x 2 and 4 x 2 in 3D: Temple bound, derivative formula, recovery by minors; box 4 x 4 x 2: shifted open blocks | no violation |
| `tailref3.py`, SU(2), b = 0.9: cut 3 to 6 against the larger cut, 4 kinds of ends, all pairs (a, b), 8 twists | tail bound holds, at most 0.20 of it |
| `ovref3.py`: strong coupling, own count of surfaces: 2u + u^3/2 (horizontal and vertical plaquette), 2u^2 + 3u^4, 4u^3 + 3u^5, 3^(1/2) u^2, 2u^2 | both orders agree; the rest scales with the next power |
| `ovref3.py`: the same classes of states (E = 4, 6) read along different axes, 8 twists, 192 comparisons | agree to 6e-5 (cut 5 for neighbouring ends in this test) |
| `boxref3.c` with the values at 0.85 of v2/referee1: log Z(2,4,4,4) and log Z(4^4) at b = 0.91 | 0.234(4) <= 0.2567; 0.473(7) >= 0.4692 |
| the same: log Z(4,4,2) at 0.91 | 0.0121(19), table 0.0147, bound 0.0242 |

Monte Carlo of single overlaps at b = 0.9 (`mcref3.c`, own heat bath, 1.2e7 sweeps), divided by Z_3:

| | sampled | program |
|---|---|---|
| plaquette, horizontal / vertical | 0.44235(6) | 0.44238 / 0.44232 |
| bent hexagon | 0.10248(6) | 0.10246 |
| corner hexagon | 0.04328(6) | 0.04318 |
| two strings joined by a vertical link with label 2 | 0.08268(5) | 0.08264 |
| W_st, string and deformed string | 0.22977(5) | 0.22981 |
| straight string squared; adjacent strings | 1.00472(8); 0.09683(9) | 1.00467; 0.09691 |

**Planted errors, detected:** d_p in place of its root (factor 2); centre signs left out; exponent e + 4 in place of e + 2 in the tail (Z_2; in SU(2) for three of the six cases); mu = 0; twice the recovered part; b + d in place of b + 2d in a denominator.
**Not detected:** a tail bound without its factor d_p^(1/2) (in SU(2) the bound is too far above the error). There the proof decides.
**Two of my own tests were changed after a first failure:** in z2ref3.py the twisted stack was first put in the bond with the vertical links (a gauge choice different from the text); in ovref3.py the comparison of vertical plaquette and sample first had no allowance for my smaller cut 5. With the author's cut 7 the vertical plaquette agrees without it.

## Scope

Not checked: rounding of the tables and matrix products; the tables of label sets, tails and correlators taken from versions 1 and 2 (earlier reports); the runs with closed tables to E = 10 (1.3 GB, above the limit of this review), so the stored sums were tested only through smaller tables, their stated errors and the second program; log Z in the twisted classes by sampling; the cost tables, pieces.py, guard.sh and section 7. run_all.sh was not run as a whole; every part was run once by hand. Sampling and Z_2 are evidence about the formulas, not part of the proof.
