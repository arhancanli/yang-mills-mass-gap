# Referee report on SEEDS2.md (P(2;b) <= 0.0444 on (0, 0.85], gap >= 0.0123 for periodic slices with sides >= 4)

23 December 2026. Read: SEEDS2.md, cert2.py, check2.py, z2test.py, mc2.c, all logs, version 1 with its report. SEEDS2.md was not changed. Internal AI referee, no outside review.

## Verdict

- **First unjustified step: section 4, "One flux" and "Two fluxes".** The bounds of W_LL and int W^2 L^2 for a *straight* string are used for the 16 *deformed* strings and the 8 *staircases*. Since this version the straight-string bound contains explicit terms that belong to L only, so it does not apply to other loops. The text does not say that this is done. Item 1 closes the gap. **The theorem stands:** the largest cell becomes 0.0441119 in the first program (0.0441113 before) and 0.0443828 in the second (0.0443822 before), both below 0.0444.
- **Second: the statement for (0, 0.8] rests on one program.** check2.py never reads cover2_080.log. On those cells it gives up to 0.0217042, not 0.02157. So the constant 0.519 is not confirmed by the second program; 0.517 is (item 2).
- **No false inequality found** in sections 2, 3, 5 and 6, in the hexagon remainder, in Lemma 4, or in the covering of (0, 0.85]. The signs are right. Items 3 to 8 are missing reasons and wording; they change no number.

## Required changes, with exact text

**1. Section 4. In the item "One flux" replace "delta = (16u^4 W_LL)^2 + 32u^10 int W^2 L^2 + (E >= 6)" by "delta = (16u^4 W_tt)^2 + 32u^10 int W^2 t^2 + (E >= 6), t a deformed string". After the item "Two fluxes" add:**
> - The 32 states with two fluxes are 8 pairs of crossing strings with two states each, 8 pairs of perpendicular strings in different layers (W_ss = int W L^2 L'^2), and 8 staircases.
> - **Loops t of length 4 with flux (deformed strings, staircases).** W_tt and int W^2 t^2 are not the numbers of a straight string. Read t in one layer and use section 3 with A = t^2, B = 1. The layer cut along t is an annulus of area 4, so int V t^2 = I(L^2), int V t^2 p = I(L^2 p) for each of the 4 plaquettes, and int V^2 t^4 = int V^2 L^4. Other explicit terms, t a deformed string, L_0, L_1 the parallel and M_0, M_1 the perpendicular straight strings: int V t^2 L_i^2 = y := sum over n,m of u_n u_m^3 ((N^2)_nm)^2 (t and L_i bound one plaquette); |int V t^2 L_0 L_1| <= y (Cauchy-Schwarz); |int V t^2 chi_2(L_i)| <= max(y, I(L^2)); int V t^2 M_i^2 and |int V t^2 M_0 M_1| <= D(4); |int V t^2 chi_2(M_i)| <= 2^(1/2) D(4). The last three hold because each of t and M_i has a link that the other has not, and the layer cut along both is a disc. For a staircase they hold for all four straight strings. The rest is (34u^6 + s_4) int V^2 L^4, as for every neutral A.

Both programs need this change (`de`, `s2`, `G2` in cert2.py; `D2`, `T2` in check2.py). The function `TL` in series_gap.py does it. Note:
- At coupling b the new bound is below the one used at every b2 of the 21 cells (1.02049 against 1.02083 at 0.85).
- At coupling 2b it is above it near the end (2.5138 against 2.5059 at 1.70). So the number now in the programs is not proved there. Sampled value: 1.335.
- The shorter argument with only the mean and the square of t^2 is **not** enough for the second program: its worst of the four largest cells becomes 0.0445536 > 0.0445.

**2. Section 0, item 1. Replace the last sentence by:**
> For every b in (0, 0.8]: P(2;b) <= 0.02157 in the first program and 0.02171 in the second, on the same 24 cells; both are below the older threshold 1/46 = 0.021739.

**Section 0, item 2, and the corollary: replace "gap >= 0.519" by "gap >= 0.517".** (From P <= 0.0218. From 0.02157, one program only, it is 0.523; from 0.0217 it is 0.5197.) Let check2.py read cover2_080.log too, or shorten the one cell where it exceeds 0.0217.

**3. Section 0, item 3 (comparison). Replace by:**
> For comparison: H. T. Rajabu (Zenodo 25434121, December 2026, unrefereed; we opened only part of the supplement) claims a gap for b <= 0.81379 for the transfer operator in the infinite-volume state built with free boundaries. Our statement is a different one: a gap, uniform in the size, on finite periodic slices with sides >= 4, for b <= 0.85, checked only by internal AI referees. We do not derive either statement from the other. The range of b is larger here; the results are not the same theorem. No claim of novelty.

The present wording ("the largest b with a proved lattice gap that we know of is 0.81379 ... The number 0.85 is larger") ranks two different statements by one number and calls an unrefereed claim "proved".

**4. Section 3, "Exact 2D integrals". After "and then Haar integrals are exact." add:**
> For two parallel strings M_0, M_1 crossing a single string the cut torus is two discs, not one. There we use first |V A M_0 M_1| <= V |A| (M_0^2 + M_1^2)/2 (V >= 0, also with a twist), and then one disc for each term, D(4).

**5. Section 3, "W_0p". Add:**
> The lower bound of W_0p needs the signs of the explicit terms. Put the twisted plaquette outside p (its position is irrelevant). Then every product (V_p)_ij V_ij in the explicit list is >= 0: both factors have the sign of their term with the smallest labels. For the pair (L_0, L_1) the second factor vanishes when the layer is twisted.

**6. Section 4, item "c^T J c". Add:**
> In a twisted class the W_0p have the signs of the twist and two sizes. With sigma_p the sign of p in W^(m) and w the largest |W_0p|: c_P^T J c_P = u^8 int W (sum_p |W_0p| sigma_p chi_p)^2, so its root is at most 2u^4 w (int W Y^2)^(1/2) + u^4 sum_p (w - |W_0p|) W_pp^(1/2), with Y = sum_p sigma_p chi_p/2.

**In the item "Block" add after "for any partition of the states":**
> (M >= 0 gives M_gh = M_gg^(1/2) C M_hh^(1/2) with |C| <= 1, hence |M_gh|_HS^2 <= |M_gg|_HS |M_hh|_HS.)

**7. Section 5. After "E = 4 and 6 explicit" add:**
> (On both graphs every cycle has length at least 4. So a state with a label 2 or with two cycles has E >= 8, and the states with E = 6 are the simple cycles of length 6.)

**8. Wording and rounding.** Section 0: "0.04438 in the second" -> "0.04439" (the value is 0.0443822, or 0.0443828 after item 1; bounds are rounded up). Section 7, last list, first item: after revision replace "Not independent: ..." by:
> Both programs use the formulas of sections 2 to 5. referee1/ tests the formulas themselves: own Monte Carlo in the twisted Gibbs measures, own sampling of the 2D integrals, exact Z_2 gauge theory, an own count of the series to order u^8.

## What was certified, step by step

**(1) Signs.** Lemma 1: W^(m) > 0 commutes with the centre transformations; the twists in (x,y), (x,z) insert C_y, C_z; the sector traces are >= 0; both Parseval identities and the formula with k = 0, ..., 3 are right. Lemmas 2 and 3 are right, also the monotonicity in a, which is asserted in the program. In the slice s_i is the flux sign of one of the two bonds. In Z_3 all quantities multiplied by a sign have a lower and an upper bound used on the right side (checked for k = 2, 0, -2 and both signs of q). Neutral states always enter with sign +. After the signs are used, only absolute values or squares of (V_A)_ij enter.
**(2) Hexagon.** All six groups (E_j; E_i) are covered once: (0;2), (0;>=4), (2;2), (>=4;2), (2;>=4), (>=4;>=4). Of the 8 paths only two close to flux 0 with A. The terms I(L^2)^2 + I(LL')^2 + 2I(Lt)^2, 16u^6, 8u^6 and 2u^4 are right. The corner hexagon is right.
**(3) Lemma 4.** Right. 32u^6 = 2 u^2 u^4 x 4 strings x sup L^2 = 4.
**(4) Open blocks.** No plaquette is dropped by hand: each step is a trial vector, Z(4 x w) >= [Z(I x w)/Z(w)]^4. The exponents 256, 256, 64, 16, 4 are right. Z(I^4) is bounded below, the other pieces are exact or bounded above. Loop counts on the cube 6, 6, 12, 4, 3, 6 are right. Series: 4096u^6 + 18432u^10 against 4096u^6 + 36864u^10 (own count).
**(5) W_a <= R_L.** Right; both readings of the pair are valid, so the smaller one may be used.
**(6) Covering.** Only the monotonicity of the two normalised Z is needed; every other quantity is evaluated at the end point b2 or b1 itself. The 21 cells join up from 0 to 0.85.
**(7) Gap constants.** Own iteration: 0.012306 from 0.0444, 0.5197 from 0.0217; 0.0446 is rejected. 0.0123 stands; for 0.519 see item 2.
**(8) Comparison.** See item 3.

## Tests of the formulas (`run_all.sh`; `run_all.sh mc` draws the samples again)

| Test | Result |
|---|---|
| `series_gap.py`: order u^8 of log z_k, own count with 24 flat tori, tubes, staircases, crossing pairs, against the bound at b = 0.01 | 849.32, 337.32, -46.68, -302.67 against 849.28, 337.28, -46.72, -302.72 (true coefficient plus the known loss 28.54). The dependence on the twists is exact |
| the same: log Z(2,4,4,4) and log Z(4^4) | bounds 1735u^8 and 18418u^10, true 240u^8 and 36864u^10; right side in both |
| `layer.c`: 29 exact 2D integrals, for V and V^2, plain and twisted, b = 0.85 | 116 values, largest deviation 2.6 standard errors |
| `ov2.c`: overlaps in the Gibbs measures of the twist classes, b = 0.80, 0.85, 1.70 | no violation in 27 bounds; errors 0.0006 to 0.0012 at 0.85 |
| `z2ref2.py`: exact Z_2 on 2^3, all twist classes; W_0p, corner hexagon, group bound, c^T J c, E >= 8, traces, z_k | 83 statements hold |
| `cells080.py`: the 24 cells up to 0.8 in the second program | 0.0217042 (item 2) |

| | sampled | bound |
|---|---|---|
| log Z(4,2,2,2), k = 0, 1, 2, 3, b = 0.85 | 0.0856(11), 0.0550(10), 0.0263(11), -0.0053(10) | <= 0.0901, 0.0591, 0.0288, -0.0009 |
| log Z(4,4,2,2), plain, twisted, b = 0.85 | 0.1105(16), 0.0505(15) | <= 0.1195, 0.0588 |
| log Z(2,4,4,4), b = 0.85; 0.80 | 0.159(3); 0.119(4) | <= 0.1801; 0.1217 |
| log Z(4,4,4,4), b = 0.85 | 0.325(6) | >= 0.3176 |
| adjacent strings, plain / twisted plane | 0.0893(7) / 0.0021(7) | 0.0961 / 0.0097 |
| bent, corner hexagon | 0.0929(6), 0.0382(7) | 0.0989, 0.0453 |
| W_tt deformed string, staircase | 1.0166(6), 1.0157(6) | 1.0205 (item 1) |

The overlaps are the largest over twists and orientations, so they lean upward.
**Planted errors, detected:** twists k -> 3-k; only the class k = 3; each of the four subtracted terms of section 5 halved; adjacent strings without 2u^2; half of the vacuum term of the hexagon; plain plaquette in a twisted class; sign of the staircase term; 8 for 16 in the term k u^6; half of the adjacent pairs; a twisted plane treated as plain.
**Not detected:** the product of the two classes in place of the average of their squares (0.1783 against 0.1801, sampled 0.159(3)). Sampling cannot separate the two; there the proof of Lemma 1 decides.

## Scope

Not checked: the full rerun of the author's programs (done separately; here only the 21 cells in the first program, four in the second, and the 24 cells up to 0.8 in both), the tables of label sets and Lemma 2 of version 1 (previous report), the ESTIMATE entries, the state counts and cost tables of sections 8 and 9, the sampling of M(S), and the texts of other authors. log Z(4^4) was not sampled at b = 0.80. The sampled P(2;0.85) = -0.006(9) cannot see an error in P below about 0.02. Sampling and Z_2 are evidence about the formulas, not part of the proof.
