# Referee report on INTERVAL.md (rounding errors of the bound P(2;b) < 0.0445 on [0.85, 0.91])

23 December 2026. Internal AI referee, no outside review. Read: INTERVAL.md, all programs, logs and data of this folder, and layer.c, slice3.py, boxes3.py, cert3.py, verify3.py as far as they are used here. Question: does this folder turn the numbers into a proof? The method itself (SEEDS3.md) was refereed in ../../referee1 and is not judged again. No file outside this folder was changed.

## Verdict

- **No error found in the rounding bound, in the programs that evaluate it, or in the join. No bound used in the proof is violated.** The tests that "FAILED" in tailtest.log do not concern the certificate (item 1).
- **One missing factor in the written proof** (item 2): the tail bounds use tables with cut face labels, and the factor (1 + x)^8 for this cut is absent. It is at most 1 + 2.5e-8 at b and 1 + 5e-7 at 2b. With the factor, P(2;0.91) grows by less than 1e-8. The margin is 2.6e-4. It should be put in, because the claim is "proved".
- Items 3 to 8 are statements in the text that are false or imprecise. No number of the certificate changes.
- After item 2 the statement is a computer-assisted proof under the assumptions of section 2.8 as completed in item 4, and under the formulas of SEEDS3.md.

## Required changes, with exact text

**1. tailtest.log, "3 FAILED": a planted input that is not noticed, not a violated bound.** Each sharp case counts as passed only if (i) error <= bound and (ii) error > bound without the factor d_p^(1/2). In the three cases (i) holds, with error/bound 0.4655, 0.2879, 0.4236; only (ii) fails. All 18 cases, all 8 cases of part 1 (at most 0.126) and all 6 comparisons of the full cut satisfy the bound. No program of the certificate reads this test or the quantity "plain".
The reason given in section 5 is not right: not the terms above the cut dominate, but the proved allowance for them. From the printed numbers:

| b = 0.91 | explicit missing terms | true remainder above the largest cut | allowance |
|---|---|---|---|
| vertical plaquette, cut 5 | 2.9e-4 | 6.6e-5 | 4.8e-4 |
| bent hexagon, cut 6 | 5.5e-5 | 7.2e-6 | 1.6e-4 |
| two strings and a link of spin 1, cut 6 | 6.2e-5 | 1.1e-5 | 1.1e-4 |

Section 5, item 3, replace from "**In 3 cases" to "was not changed." by:
> **In 3 cases (b = 0.91, third cut) the missing factor is not noticed.** There the proved allowance for the terms above the largest cut is larger than the explicit missing terms, so the bound without d_p^(1/2) is still true. No bound is violated in any case. The log now counts the two things apart.

tailtest.py: replace `bad = 0` by `bad = dull = num = 0`; replace `ok = q <= 1+1e-9 and plain > 1; bad += not ok` by `num += 1; bad += not q <= 1+1e-9; dull += not plain > 1`; replace the last line by
> `print('RESULT tail test: %d violations of the bound (part 1, %d sharp cases, full cut); the planted bound without d_p^(1/2) is not noticed in %d of the %d sharp cases' % (bad, num, dull, num)); sys.exit(1 if bad else 0)`

run_all.sh: with `|| true` a real violation would not stop the script. Replace `$G tailtest.py $T/second.so > $D/tailtest.log 2> $D/tailtest.err || true; tail -1 $D/tailtest.log;` by `one tailtest $G tailtest.py $T/second.so;`

**2. The cut of the face labels in the tail bounds.** The tables contain the cut weight V'. The final factor (1 + ncut)^4 leads from W' to W, so every earlier bound must hold for W'. The tail needs an upper bound of int V'(b)^2 |a phi|^2. The program uses pre (1 + ncut2) int V'(2b) |a phi|^2, which bounds int V(b)^2 |a phi|^2. With V' <= (1 + x)^4 V, x = x(b), the factor (1 + x)^8 <= 1 + ncut is missing. `checks.py`: on a grid of 4001 angles the inequality holds without the factor, because 1 + ncut2 is too large by more than what is missing (per face 1.4e-6 against 6e-9 at b = 0.91). A grid is not a proof.
islice.py, in `prepare` and in `Z`: replace `s.pre*(1+s.ncut2)*UP` by `s.pre*(1+s.ncut2)*(1+s.ncut)*UP` (two places). second.py: in `s.pre = ...` replace `*(1+nc2)*AL` by `*(1+nc2)*(1+s.ncut)*AL`. iboxes.py needs no change: it uses 1 + 2 nc2 where 1 + nc2 is enough, and nc2 is far larger than the missing factor.
Section 5, item 1, add:
> The tables contain the cut weight V'. Since V'^2 <= (1 + x)^(2n) V^2 with x = x(b), n = 4, the tail bounds carry the further factor 1 + ncut.

Tried on a copy at b = 1.82: values unchanged, stated errors larger by the relative amount 5e-7. All errors at b = 0.91 and 1.82 multiplied by 1 + 1e-6, which is more than the change: P(2;0.91) goes from 0.044093876 to 0.044093881. The certificate has to be run again with the new files.

**3. Radius of the table entries.** "At most 5.6e-12 for a table entry" (section 0, item 2) holds for b = 0.91 only. The tables made at b = 1.82 (E <= 8, face labels to 11) have radii up to 8.5e-12. Also the truncation error of Z_3 is not 1e-8. Replace item 2 by:
> 2. The rounding errors are far below the truncation errors: 6.2e-12 for Z_3 (truncation 1.5e-8 to 3.8e-8), at most 5.6e-12 for an entry of the tables at b = 0.91 and 8.5e-12 at 2b = 1.82. The old allowance of 1e-9 was sufficient, and it is still added in cert3.py and verify3.py.

**4. Libraries.** Sections 2.4 and 2.8 say that no library is used for matrix products. islice.py (function `Z`) and iboxes.py (`s.K @ dg[t]`) use numpy's `@` with a vector, which calls the BLAS of the machine. The bound covers this for every order of summation, and g has room for it (2n + 400), but it is an assumption about the library. Section 2.4, replace "The matrix products are plain loops in kern.c, not a library" by "The products of two matrices are plain loops in kern.c; products of a sparse matrix with a dense one are those of scipy; vector times matrix (Z_3) and scalar products are those of numpy, that is of the BLAS". Section 2.8, first sentence, replace by:
> IEEE arithmetic of the processor with correctly rounded square root and correctly rounded conversion of 128 bit integers, the C compiler without value-changing options, numpy, scipy and the BLAS behind numpy in this sense only: every product and sum is formed by at most as many roundings per term as counted (any order, fused or not, no algorithm of Strassen type), correct balls from python-flint. The sums are stored as JSON with the shortest decimal that returns the same double, so nothing is rounded on the way.

**5. The count for the 9j symbol.** With 40 units for each 6j symbol and 32 terms the count is 3 x 40 + 3 + 31 = 154, not 140. The bound is right for two reasons: labels are at most 15, so there are at most 16 terms (138), and the true count of a 6j symbol is 27. Table 2.3, first row, replace by "9j symbol (labels at most 15, so at most 16 terms: 3 x 40 + 3 + 15) | 140". In the rows of the halves the products at a site (2 for the even, 1 for the odd half) are not listed; they are covered because the square root of the link factors needs only 2 NS + 1 of the 8 NS + 1. Add this sentence.

**6. Radius of the weights.** The program asserts an absolute radius of 1e-25; the count needs a relative one, and the smallest weights are about 1e-13. The true relative radii are at most 3e-36 (`checks.py`). islice.py, replace `float(x.rad()) <= 1e-25` by `float(x.rad()) <= 1e-25*abs(float(x.mid()))`; section 2.2, replace "balls of radius below 1e-25" by "balls of relative radius below 1e-25".

**7. What the comparison tests.** "All inside the enclosures" is not exact: compare.py widens them by 2.1e-9, because the first program rounds sums up by 1e-9. The agreement is much better than stated. Section 4, item "Sums", replace "all inside the enclosures at every coupling" by "all inside the enclosures widened by 2.1e-9 (the first program rounds its sums up by 1e-9). Without this rounding up the two programs agree to 1.2e-14 (Z_3 and derivatives), 4.5e-14 (columns), 2e-16 (blocks) and 3.5e-13 (diagonal sums)". Item "Entry by entry", add: "The old program is the source of ilayer.c, so this compares roundings, not formulas. An independent comparison of entries is in referee1/."
Section 3, "Not independent", add: "the cut-offs, the list of cells and the chord step in final.py, python-flint in the bounds of the rings, numpy and scipy."

**8. Planted inputs.** All nine are rejected for the stated reason, with three descriptions to correct:
- First row: the sign is changed in one entry of the recoupling matrix of a closed site (first program) and in one recoupling number (second program), not in the function for the 6j symbol. Replace by "sign of the recoupling number that is 3 {1/2 1/2 1; 1/2 1/2 1}, at closed sites".
- Second row: what is dropped is one state of a layer, that is 160 states of the slice in A and 224 in B. Replace by "one layer state with an outer leg of spin 1 dropped (160 and 224 states of the slice)".
- No planted input tests the subject of this document, a wrong enclosure. Add: "Wrong enclosures (an entry or Z_3 moved by 2 or 3 radii) and a table made with the wrong sign are planted in referee1/own.py; all are seen."

Also: ../boxes3.py still counts 2 layers. Replace there `s.nc = float((nf*eta(s.b)/wm(s.b)).upper())` by `s.nc = float(((1-eta(s.b)/wm(s.b))**(-4*nf)-1).upper())/2`. Section 7, first item: "Referee: referee1/REPORT.md; both programs follow ...".

## What was checked

**Rounding bound.** Own count, term by term: 6j symbol 26.5 units; corner and recoupling matrix 142 to 143; even half 296 NS + 1, odd half 654 NS + 1, both plus face weights and sums, below the numbers used; products 434 NS + 1; x, overlap, ring traces and tails as stated. The integer sums: formula right, ranges of the binomials and factorials right (34! fits in 128 bits), every product and sum has an overflow test. Section 2.4 (Cauchy, absorption into tau), 2.5 (D + 1 <= C1 is asserted) and the lower bound of the subtracted part (factor 2.1 g) are right. The second run without signs has the same loops and covers cancellation everywhere, also in the products of layer states (value and majorant in one run). Compiler: no option that changes values; the bound does not depend on the order of summation or on fused operations. Couplings: decimal strings become balls; the file for 2b belongs to exactly 2b for all nodes.

**Faces cut in the rings.** Rings have 2 or 4 layers; 4 is the largest number and is used for all of them, in iboxes.py and second_rings.py. At 2b only one layer enters (int V^2), so the exponent n = LX LY is right there. In the slice: 2 layers for W (power 8), one layer for V^2 (power 4), both right. The change of Z(4,4,2) at 0.91, from 1.024485 to 1.024505, is 16 x 1.1 x 1.126e-6, as it must be.

**Join.** The old cells are exact multiples of 1e-4 from 0 to 0.85, closed at 0.85; the new ones start at 0.85 with step 1/20000 or 1/10000; both lists are checked in exact arithmetic. P(2;b) is the same quantity. Inside a cell: chord of a convex function minus 768 log c_0, tangent at the left end with the positive part of the derivative; lower bound of log Z(4^4) at the left end. Right in A and B. For the shifted coupling (up to about 0.914) the next larger table (0.92) is used.

**Own recomputation** (`own.py`, `own.c`, `checks.py`, logs beside them): recoupling numbers from Clebsch-Gordan numbers summed over magnetic numbers, exact rationals and integer square roots, products summed in 128 bit integers; good to about 1e-14. It uses the chessboard, but no 6j or 9j symbol and no code of the folder.

| | entries | largest difference | proved radius |
|---|---|---|---|
| tables at 0.91, E <= 6, closed / outer spins 1100 / 2000, with and without twist | 2 x 87 562 | 8.4e-15 | 7.0e-13 / 1.6e-12 / 1.2e-12 |
| table at 1.82, E <= 8, 83 rows (all rows up to symmetry) | 2 x 51 211 | 7.5e-15 | 3.3e-12 |
| Z_3 at 0.91, cut 10, twists 000, 100, 011, 111 | 4 | 1.4e-15 | 6.2e-12 |
| Z_3 at 1.82, cut 8, the same twists | 4 | 3.3e-15 | 5.1e-12 |
| overlap W_ss of a plaquette (E = 4), cut 8, b = 0.91 | 1 against 8 stored | 3.2e-15 | - |
| weights, value and two derivatives, 16 couplings | all | 0.96 x 2^-53 relative | 1 x 2^-53 |

For example Z_3(0.91) = 1.018462573318767433 against the stored 1.0184625733187676. The majorant of the author equals the own sum without signs times 1 + 1e-9 for closed layers, and is never smaller for outer spins. Planted: an entry moved by 3 radii, Z_3 moved by 2 radii, a table with the wrong sign: all seen.

## Not checked

The method (SEEDS3.md) and the shell sums of versions 1 and 2. The complete rerun (done elsewhere); of the final programs only P(2;0.91) in program A was evaluated again (0.0440939). Stored sums other than those in the table were compared only between the author's two programs, in particular single overlaps with vertical links, blocks and ring traces. The derivative tables (first and second) and the 2b pieces have no independent entry check here, only the comparison of the author's two programs.
