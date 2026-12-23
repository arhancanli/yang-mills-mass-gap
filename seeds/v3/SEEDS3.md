# SEEDS3: overlap code for the slice 2^3, and the test P(2;b) <= 0.0445 up to b = 0.91

23 December 2026. Continues ../v2/SEEDS2.md (stage 2) and ../SEEDS.md. Wilson action, G = SU(2), b = 4/g^2, same notation. NOT refereed. Fixed b only: nothing here is about the continuum limit.
Credit: the method (criterion on one box, slices, K^(1/2) W K^(1/2) with a spin cut-off) is A. Francescato's; other sources in SEEDS.md. No claim of novelty.

## 0. Results

1. **Status of the largest b.** Every truncation error below has a paper proof and the final inequality is in ball arithmetic, in two programs. **One link is not a certificate yet: the layer tables are double precision numbers.** Their rounding error is covered by an allowance (1e-9 relative, 1e-12 absolute) that is far above every measured error (3e-15 to 7e-15), but it is not proved by interval arithmetic. So, with full certificates only, the largest b is still 0.85 of SEEDS2.
2. **With that allowance: P(2;b) <= 0.0443 < 0.0445 for every b in [0.85, 0.91]** (1200 cells). Second program: 0.0440 with 600 cells, same nodes. Together with SEEDS2 (0 < b <= 0.85) this is the range (0, 0.91]. b = 0.92 is not reached (0.0638).
3. The overlap code exists, is validated (section 5) and is cheap: 2 to 2.5 minutes and 1.8 GB for one b, column to E = 10 (81 557 states).
4. **b = 0.95 and 1.0 are not reached.** The reason is not the overlaps and not memory: it is the crude bound (supremum of s^2) x int W^2 for the states with E >= 6 (section 6).

| b | 0.85 | 0.865 | 0.88 | 0.89 | 0.90 | 0.905 | 0.91 | 0.92 | 0.95 | 1.0 |
|---|---|---|---|---|---|---|---|---|---|---|
| SEEDS2 | 0.0427 | - | - | - | - | - | - | - | - | - |
| P(2;b) <=, first program | 0.0091 | 0.0125 | 0.0179 | 0.0236 | 0.0316 | 0.0371 | 0.0441 | 0.0638 | 0.2527 | 4.1088 |
| second program | 0.0111 | 0.0142 | 0.0191 | 0.0242 | 0.0316 | 0.0369 | 0.0437 | - | - | - |

## 1. Intuition

A 2 x 2 layer is a two-dimensional gauge theory, so all its integrals are finite sums. Its four faces form a chessboard: the two even faces share no link, and neither do the two odd ones. At a site the even faces act on the leg pairs (k0,k1) and (k2,k3), the odd ones on (k2,k1) and (k0,k3). In the coupling tree ((k0 k1)j,(k2 k3)j') the even half does not change j and j'. So <c|V|a> = sum over d of <c|even|d><d|odd|a> is a product of two very sparse matrices, and d needs only the small couplings of c. This is exact; nothing is dropped. It made the tables 90 times faster than the first version (1 second for all states with E <= 8).
Two layers are joined by the states I, I' of the two bonds, with weights K_I K_I'; the tail in I, I' has the small constant int V^2 (about 2.4 at b = 1), not int W^2 (about 350).

## 2. The formula

A state t of the slice whose vertical links lie in one bond is a pair (a, b; p): layer states with outer spins p_x at the sites. With unit invariants
W_0t = d_p^(1/2) sum over I, I' of eps(I') K_I K_I' x_II'[a] x_II'[b], x_II'[a] = int V a phi_I phi_I', d_p = prod (p_x + 1),
I with outer spins p, I' closed, eps = signs of the centre for twists in the planes xz, yz. Proof: expand the eight vertical plaquettes of each bond, sum K_I phi_I(U) D(h) phi_I(U'), and integrate the vertical links. For s without vertical links W_st is the same with s_0 a, s_1 b in place of a, b.
**All states.** The flux through a bond is even or odd for both bonds together. If E_t <= 10, some direction carries at most 2 units; after a permutation of the axes the outer spins are none, 1/2 at two sites, or 1 at one site. The twists are permuted along. Checked by the exact counts 54, 368, 6423, 74 712.

## 3. Errors of the truncations. PROVED (paper)

- **Pairs (I, I') with E_I + E_I' > e** (e = 8, or 7 for neighbouring ends). By Cauchy |error of W_0t| <= d_p^(1/2) (tau_a tau_b)^(1/2), tau_a = sum over the missing pairs of K_I K_I' x^2. For fixed I' the completeness of the phi_I gives sum_I x^2 = int V^2 |a phi_I'|^2, computed exactly from the table at 2b; subtract the explicit part and multiply by u^(e+2). For I small and I' large the same with the roles exchanged. Both large: u^6 (sum over E >= 6 of K sup phi^2) int V^2 a^2.
- **Z_3**: all pairs with both E <= 10; the rest is at most 2u^12 (...) , 4e-8 at b = 0.91.
- **Derivatives in b** of a tail: |(K_I K_I')'| <= (E/b) K_I K_I' and |V'| <= 4(1+u) V; E u^E decreases, and E K_I(b) <= 6.2 K_I(1.2b). Factors C1, C2 in the program.
- **Face labels above n = 9**: W changes by a relative amount at most eps (1e-8 or less); W(1-eps) <= W' <= W(1+eps) holds for the operators, so eigenvalues change by at most the same factor.
- **Rounding**: an allowance, see section 0. Not proved.

## 4. The upper bound for Z(4,2,2,2)

- **Top eigenvalue without the block J (Temple).** For v in the neutral sector with rho = <v,Tv>/|v|^2 > mu >= lambda_2: lambda_1 <= (<v,T^2 v>/|v|^2 - mu rho)/(rho - mu), because <(T - lambda_1)(T - lambda_2)> >= 0. Take K^(1/2) v = 1 + alpha Y, Y = sum of the 24 plaquette characters (with the twist signs). Since d/db W = (Y/2 - 24u) W, everything follows from the vacuum column and its derivatives in b: <v,T^2 v> = sum_t K_t (int W (1 + alpha Y) t)^2, explicit to E = 10, rest at most u^12 (1 + 48 alpha)^2 int W^2. mu = |J|_HS is enough. This replaces c, c^T J c and the states with E = 6 of SEEDS2.
- **Neutral rest and charged sectors** as in SEEDS2 (Lemmas 2 and 3), with explicit blocks (4;4), (4;6) in all sectors and (2;4), (2;6), (2;8) for one flux. The 4 x 4 block of single strings enters through |A^2|_HS. States with E >= 6 against E >= 6: still the supremum bounds of SEEDS2.

**What the doublings lose, recovered from below. PROVED (paper).** For T >= 0 on a sector: Tr T^4 = (Tr T^2)^2 - 2 e_2(T^2), e_2 = second elementary symmetric function of the eigenvalues of T^2. For the compression M of T to any finite set of states the eigenvalues interlace, so e_2(T^2) >= e_2(M^2) = sum over pairs S, S' of states of det(M_SS')^2 >= sum_S det(M_SS)^2 (Cauchy-Binet). So Z(4,4,2,2;m) <= (average of squares) - R1(m), with S = {vacuum, s} for pairs of parallel strings, label 2 and plaquettes, and S = {string, string'} in the charged sectors. The numbers come from rings of layers, with a proved error. R1 is about 265u^8 of the 334u^8 lost in the first doubling. For the second doubling (710u^8) the ring of 4 x 2 layers is cut at E = 4 and gives little: 336u^8 at b = 0.85, 18u^8 at 0.90, 0 from 0.91 on.

**Between the nodes.** log of the unnormalised Z(2,4,4,4) is convex in b, so it lies below the chord of the bounds at the nodes; the normalised Z(4^4) is nondecreasing. The chord costs about 45w^2 in P for a node distance w.

## 5. Lower bound for Z(4^4), and the tests

Open blocks as in SEEDS2, section 5, with the trial vector W_B W^(-1/2), B = b + d in place of b: Z(4 x w) >= [Z(I x w; slice plaquettes at B)/Z(w; 2B - b)]^4. After four directions, with L = log of the unnormalised Z,
L(4^4; b) >= 256 L(I^4; b+2d) - 256 L(I^3; b+3d) - 64 L(I^2 x 4) - 16 L(I x 4^2) - 4 L(4^3; b+2d),
where in I^2 x 4 the plane of the two short directions has the coupling b+2d and the other planes b+3d, and in I x 4^2 the plane of the two long directions has b+3d and the other planes b+2d. Valid for every d; d = 4u^5 is used. Gain 0.004 at b = 0.9 (P goes down by the same amount). For 4^3 the block off the vacuum is |J|^2 = Z(4,4,2) - a^2 - 2|c|^2 exactly.

Tests (`test3.py`, all ok; `verify3.py`):
- exact 2D integrals (character formulas), plain and twisted, at b and 2b: difference 7e-15; tables symmetric to 3e-15; derivatives against differences.
- strong coupling: Z_3 = 1 + 6u^4 + 32u^6 + O(u^8) at b = 0.1.
- **Z_2 gauge theory on 2^3, exact** (all 2^24 numbers W_0t): Z_3, columns, derivative columns and all blocks, 8 twists: true error at most 0.45 of the stated error.
- SU(2), b = 0.85: Z_3 = 1.013809 in the refereed interval [1.01376, 1.01396]; four overlaps within 4 standard errors of the Monte Carlo values of SEEDS2 (for example plaquette squared 1.1039, sampled 1.1033(10)).
- a twist inside a layer and a twist between layers use different parts of the code; results agree within the stated errors.
- planted errors, all seen: wrong sign of {1/2 1/2 1; 1/2 1/2 1} (table no longer symmetric, 0.43); a dropped class of states (6135 in place of 6423); a missing state, a column changed by 2 per cent, Z_3 changed by 1e-4.
- Two of these tests failed in the first run and were changed: the first planted sign sat in a 6j symbol that the program never uses; and the comparison of equivalent twists asked for 1e-9, below the stated truncation error (it now asks for agreement within that error).
- `verify3.py` shares no code with `cert3.py` (mpmath intervals; Bessel functions, tails and correlators of check2.py; own shifted lower bound; no R2). It does take the sums of slice3.py as data. So **the overlap sums have one program**, tested but not repeated independently.

## 6. Cost, measured, and what stops the bound

One core of a shared, loaded laptop. "b reached": where the bound crosses 0.0445 with the column cut at E (interpolated).

| Cut E of the closed tables | layer states | sparse entries | seconds | memory | states in the column | b reached |
|---|---|---|---|---|---|---|
| 6 | 147 | 7.3e4 | 0.08 | 0.08 GB | 422 | 0.89 |
| 8 | 617 | 8.1e5 | 1.2 | 0.27 GB | 6845 | 0.909 |
| 10 | 2093 | 6.9e6 | 14 to 18 | 1.34 GB | 81 557 | 0.910 |
| 12 | 6663 | 6e7 (ESTIMATE) | 200 (ESTIMATE) | 10 GB, or 8 pieces of 1.6 GB (ESTIMATE) | 961 221 | 0.910: no gain |
| 4 x 2 layer, 6 | 205 | 2.8e5 | 1.3 | 0.37 GB | | |
| 4 x 2 layer, 8 | | | | stopped by the cap: 6.1 GB wanted | | |

Whole run for one b (column to 10, blocks, value at 2b): 2 to 2.5 minutes, 1.8 GB at most.

| b | leading loss | core hours (ESTIMATE) | memory |
|---|---|---|---|
| 0.90 | done | 0.05 measured | 1.8 GB |
| 0.95 | E >= 6 in the charged sectors: 0.22 of the 0.253 | 1 to 10: explicit blocks (6;6), (6;8), about 3400 states s, 3 to 10 s each for all twists; one new case, both states with vertical links | 2 GB per piece |
| 1.0 | the same, and int W^2 s^2 for E = 4 | not known: with the bounds for E >= 6 divided by 30 the program still gives 0.215 | - |
| 1.1 | the same | no estimate from these measurements | - |

If the bounds for E >= 6 were 10 times smaller (ESTIMATE, not a certificate): 0.0176 at 0.90, 0.0237 at 0.92, 0.0418 at 0.95, 0.30 at 1.0. So SEEDS2's estimate "about 1.0" for this slice is **not confirmed**.
**Splitting.** `pieces.py` (plan, run, join): one piece = every n-th label set c; manifest, checkpoint, SHA-256; plain C, no network. The checker does not trust the workers: rows exactly once, <c|V|a> = <a|V|c> from different pieces, Bessel's inequality, the exact vacuum element. Tested with 4 pieces at cut-off 8. Nothing was submitted anywhere.

## 7. T = 3 on 3 x 6^3 (threshold 0.0499): not pursued

By routes-v2/ROUTES2.md the slice 3^3 needs about 10^8.6 to 10^11.7 states at b = 1.3, and a contraction layer by layer a bond of about 10^11.6 at b = 1.5. The code here does not change that; in addition a 3 x 3 layer is not a chessboard, so the factorisation of section 1 fails there.

## 8. Self-review and next steps

Read first: the factor d_p in section 2, the tail tau (section 3), the Temple step with mu, and the e_2 argument. Limits: at b = 0.85 the bound is 0.0091, above the leading term 480u^8 = 0.0016. Units: P and log Z are numbers. The programs import U, the table shells.json, tails and the correlators at 2b from ../v2, in the version of 23 December, 02:07.
Next: (1) interval arithmetic for layer.c and for the matrix products of slice3.py: this alone decides whether 0.91 is a certificate; (2) a second program for the overlap sums; (3) blocks (6;6), (6;8) and better int W^2 s^2 at 2b, for 0.95.

## 9. Files

layer.c (tables), slice3.py (overlaps and sums), boxes3.py (lower bound, doubling correction), cert3.py (certificate), verify3.py (second program), test3.py (tests), pieces.py (splitting), guard.sh (one run at a time, memory limits), check_all3.sh (everything, about 45 minutes); data/ (sums, small JSON files); cert3.log, cover3.log, verify3.log, test3.log, table3.log, pieces.log.

## Revision 1 (23 Dec 2026, coordinator, after referee1/REPORT.md). This replaces the earlier text where they differ.
Referee 1 (internal AI, own programs: exact Z_2 theory, strong-coupling orders, Monte Carlo of 7 overlaps): no error found in the proof of P(2;b) <= 0.0443 on [0.85, 0.91], given the rounding allowance; the 1200 cells were rerun from the stored sums (0.0442366). The loop bounds corrected in SEEDS2 Revision 1 are respected. **Rounding was not examined, so the range is still not a certificate** (see interval/). Exact texts for 7 changes are in the report. The two that matter:
1. **The limit of the method (sections 0 item 4, 6 and 8) was stated wrongly.** It is not only the crude bound for states with E >= 6: with E = 6 removed entirely the program still gives 0.0643 at b = 0.95 (0.0489 with no truncation error at coupling 2b), and 0.19 at b = 1.0 without any loss from E >= 6. The cut at E = 8 at coupling 2b also costs (0.0441 would be 0.0392 at b = 0.91). New blocks (6;6), (6;8) alone cannot reach 0.95.
2. **The Z_2 test of section 5 had no power for states with vertical links:** test3.py kept d_p = 4 where Z_2 needs 1. With the correct factor columns and blocks pass (at most 0.51 of the stated error). The SU(2) factor is right.

## Revision 2 (23 Dec 2026, coordinator)
The bound on [0.85, 0.91] is now a certificate: see interval/INTERVAL.md (proved rounding errors, a second program for the overlap sums, refereed once, corrections applied, complete rerun). The programs of the present folder are the earlier version. Known difference: boxes3.py counts 2 layers for the face-label cut of a ring where 4 is right; interval/ uses 4, which changes P by 2 x 10^-7.
