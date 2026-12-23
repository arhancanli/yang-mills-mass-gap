# INTERVAL: the bound P(2;b) < 0.0445 on [0.85, 0.91] with proved rounding errors

23 December 2026. Continues ../SEEDS3.md (with its Revision 1) and ../../v2/SEEDS2.md; same notation. Wilson action, G = SU(2), b = 4/g^2, box 2 x 4^3. Refereed once by an internal AI referee (referee1/REPORT.md); the required changes are applied and everything was run again on 23 December 2026; the referee has not seen the revised version; no outside review. Fixed b only: nothing here is about the continuum limit. Credit for the method: SEEDS3.md. No claim of novelty.

## 0. Results

1. **For every b in [0.85, 0.91]: P(2;b) <= 0.04424 < 0.0445**, now with a proved bound for every rounding error of the layer tables and matrix products. Joined to the refereed cells of SEEDS2: **every b in (0, 0.91]**. No cell failed.
2. The rounding errors are far below the truncation errors: 6.2e-12 for Z_3 (truncation 1.5e-8 to 3.8e-8), at most 5.6e-12 for an entry of the tables at b = 0.91 and 8.5e-12 at 2b = 1.82. The old allowance of 1e-9 was sufficient, and it is still added in cert3.py and verify3.py.
3. A second program with another algorithm confirms all overlap sums, at the cut-offs of the certificate (E = 8 and 10) and at all 16 couplings used.
4. b = 0.92 is not reached: with this node added, the first cells above 0.91 already fail (section 4).

| | program A | program B | program B1 |
|---|---|---|---|
| final inequality | cert3.py, boxes3.py (balls) | verify3.py (mpmath intervals) | verify3.py |
| overlap sums from | islice.py, iboxes.py: **proved rounding** | second.py, second_rings.py: double precision, allowance 1e-9 | islice.py, iboxes.py: **proved rounding** |
| cells | 1200 | 600 | 600 |
| P(2;b) <= | 0.044237 | 0.043962 | 0.043965 |

The proof is A, or B1. B is the independent confirmation. SEEDS3 had 0.0442366 and 0.043964. The margin below 0.0445 is 2.6e-4.

| nodes b | 0.85 | 0.865 | 0.88 | 0.89 | 0.9 | 0.905 | 0.91 |
|---|---|---|---|---|---|---|---|
| A, P <= | 0.0091 | 0.0125 | 0.0179 | 0.0236 | 0.0316 | 0.0371 | 0.0441 |
| B, P <= | 0.0111 | 0.0142 | 0.0191 | 0.0242 | 0.0316 | 0.0369 | 0.0437 |

## 1. Idea

An alternating sum of doubles can lose digits, but it cannot lose more than (number of roundings) x 2^-53 x (the same sum without signs). So one runs the same program a second time without signs. The only place where the data themselves have cancellations is the 6j symbol, and there the sum is an integer. The rounding error of an overlap has the same product form as its truncation error, so it is added to tau and the rest of the proof does not change.

## 2. The rounding errors (first program: ilayer.c, islice.py, iboxes.py). PROVED (paper), constants evaluated by the programs

**2.1 Principle.** u = 2^-53. Every operation gives (exact)(1 + d), |d| <= u (IEEE double, round to nearest, no reordering by the compiler; a fused multiply-add only saves a rounding; all numbers lie between 1e-160 and 1e120, so there is no underflow). Every table entry and every overlap is a polynomial in elementary data: 6j symbols, square roots of integers, weights. If each term of the polynomial goes through at most N roundings (relative errors of the data counted as roundings), then

|computed - exact| <= g_N Maj, g_N = N u/(1 - N u),

where Maj is the same polynomial with every datum replaced by its absolute value and every sign by +. This holds for every order of summation. So the program is run twice with the same loops: once with the signs, once as majorant (MAJ=1). The computed majorant is too small by at most the factor 1 - g_N; the factor 1 + 1e-9 covers this. No assumption about cancellation is made.

**2.2 The data.** The alternating sum in a 6j symbol is an integer: with binomials it is sum over t of (-1)^t C(t+1, t1+1) C(q1-t2, t-t2) C(q2-t3, t-t3) C(q3-t4, t-t4); it is computed in 128 bit integers, and an overflow stops the program. The rest is a square root of a quotient of factorials (each correctly rounded). Relative error at most 27u, counted as 40. The weights (n+1)u_n(b), their first and second derivatives in b and (n+1)u_n(2b) are rounded from balls of relative radius below 1e-25. (../slice3.py took the second derivative as a difference quotient; here it is the exact formula.)

**2.3 Number of roundings.** NS sites, NF = NS/2 faces in each half of the chessboard, face labels to NM.
| object | N |
|---|---|
| 9j symbol (labels at most 15, so at most 16 terms: 3 x 40 + 3 + 15) | 140 |
| corner, recoupling matrix | 146 |
| even half | 8 NS + 1 + 292 NS + 5 NF + 2 |
| odd half | 8 NS + 1 + 651 NS + 5 NF + 2 + (NM+1)^NF |
| table V | even + odd + 5 + (largest number of terms of a row, counted by the program) |
| product a b -> d | 446 NS + 8 NS + 2 |
| x_II'[a] | N(product) + N(V) + (longest row) + 4 |
| overlap | 2 N(x) + (number of pairs) + 200 |

In the rows of the halves the products at a site (2 for the even, 1 for the odd half) are not listed; they are covered because the square root of the link factors needs only 2 NS + 1 of the 8 NS + 1.

**2.4 Overlaps.** W_0t = d_p^(1/2) sum K K' eps x[a] x[b]. By Cauchy the majorant is at most d_p^(1/2) h_a h_b with h_a^2 = sum over the pairs of K K' Maj(x[a])^2. The truncation error is at most d_p^(1/2) (tau_a tau_b)^(1/2). Since (tau_a tau_b)^(1/2) + g h_a h_b <= ((tau_a + g h_a^2)(tau_b + g h_b^2))^(1/2), **the rounding error is absorbed by replacing tau_a by tau_a + g h_a^2.** Nothing else in the proof changes, and the file format of ../slice3.py can be kept. The products of two matrices are plain loops in kern.c; products of a sparse matrix with a dense one are those of scipy; vector times matrix (Z_3) and scalar products are those of numpy, that is of the BLAS. For the blocks, x is taken at phi_i a; this extra product adds 2 (N(product) + longest row + 4) roundings.

**2.5 Derivatives.** The derivative of the overlap has the terms K' x x, K (x' x + x x') and 24u K x x. With D = largest logarithmic derivative of K K' among the pairs, h_a, k_a the norms for x and x', the majorant is at most 2 d_p^(1/2) (D + 24u + 1) ((h_a^2 + k_a^2)(h_b^2 + k_b^2))^(1/2). D + 1 <= C1 is asserted, so tau0_a + g (h_a^2 + k_a^2) is enough.

**2.6 The rest.** In the tails, int V^2 |a phi|^2 is taken with its upper end and the subtracted explicit part with its lower end. Sums over states of nonnegative numbers have fewer than 4.4e6 terms, so their relative error is below 5e-10; they are multiplied by 1 + 1e-9. The mixed sum (value times derivative) is raised by 1e-9 times the root of the product of the two square sums. Z_3 and its derivatives: g times the same quadratic forms of the majorants. Ring traces (iboxes.py): g times the trace of the product of the majorants.

**2.7 Gates.** The program stops if a table is not symmetric within the proved radius (the two orders are different sums), or if the vacuum element of a closed table is not the exact sum of u_n^4.

**2.8 What this proof uses.** IEEE arithmetic of the processor with correctly rounded square root and correctly rounded conversion of 128 bit integers, the C compiler without value-changing options, numpy, scipy and the BLAS behind numpy in this sense only: every product and sum is formed by at most as many roundings per term as counted (any order, fused or not, no algorithm of Strassen type), correct balls from python-flint. The sums are stored as JSON with the shortest decimal that returns the same double, so nothing is rounded on the way. The maxima in cert3.py compare numbers rounded to double; this can matter in the 16th digit only, and the margin is given in section 0.

## 3. The second program (second.c, second.py), written from the text

Other algorithm at every stage:
1. **No 6j and no 9j symbol.** Clebsch-Gordan numbers from the highest vector and lowering operators; recoupling numbers as sums over magnetic quantum numbers.
2. **No chessboard.** The weight of a layer is expanded once in closed spin networks, X_d = int V d. At a site four faces meet; the coefficient is one product of recoupling numbers. The two faces of a link are fused in opposite order at its two ends, which gives the sign (-1)^((n + n' - d)/2) for each link. (The first version missed this sign and failed the comparison.)
3. **Every table is a fusion:** int V c a = d_J^(-1/2) sum over d of F(c a -> d) X_d, also for open ends. For E = 10 this needs the 281 442 closed networks to E = 20.
4. **Another basis:** the same tree at every site; ../layer.c uses another tree at the odd sites. So single entries differ, and the comparison uses norms over label sets and the final sums.
5. **Another order of summation** for the column of the closed pattern: sum over t of K_t W_0t^2 = sum over pairs P, Q of bond states of (Gram matrix of a)_PQ (Gram matrix of b)_PQ. No W_0t is formed.
6. **Tails, derivatives, Bessel functions (mpmath), sums over the axes:** own code. The constant for the states with E = 4 is 196 = 16 + 36 + 32 + 64 + 48 (plaquettes, label 2, parallel strings, crossing strings, 12 loops with flux) in place of 260.
The second program works in double precision with the allowance 1e-9. It confirms; the proof of the rounding is that of the first program.
**Not independent:** the text of SEEDS3.md (both follow its formulas), the shell sums for E >= 6 (table t2 of check2.py), and for the rings the formulas of ../boxes3.py (only the tables are independent there), the cut-offs, the list of cells and the chord step in final.py, python-flint in the bounds of the rings, numpy and scipy.

## 4. Comparison and certificate

- **Entry by entry** (tables.log, b = 0.91, all five types of outer spins, 8 tables each, up to 2093 x 2093): the old double precision tables differ from the new ones by at most 2.3e-15; the proved radius is at most 5.6e-12; no entry is outside its radius (largest difference/radius 0.11). The old program is the source of ilayer.c, so this compares roundings, not formulas. An independent comparison of entries is in referee1/.
- **Second program against first, tables:** norms of all label blocks (1230 x 1230 for the closed table to E = 10) agree to 1.8e-14.
- **Sums** (compare.log): Z_3 and two derivatives, columns E = 4 to 10 with derivatives, 208 blocks, strings, diagonal elements, for 8 twists: all inside the enclosures widened by 2.1e-9 (the first program rounds its sums up by 1e-9). Without this rounding up the two programs agree to 1.2e-14 (Z_3 and derivatives), 4.5e-14 (columns), 2e-16 (blocks) and 3.5e-13 (diagonal sums). The counts of states and pairs agree.
- **Other vertical axis:** where a state has two possible vertical axes, the second program computes both. The sums then differ by the truncation only: at most 0.022 of the stated error.
- **Join.** The list of cells is an explicit list and is checked for gaps from 0.85 on. The 21 old cells are read, chained from 0 to 0.85, and were evaluated again by both programs of version 2 (0.0441119 and 0.0443828).

**Wrong inputs** (planted.log), all rejected:

| planted error | first program / A | second program / B |
|---|---|---|
| sign of the recoupling number that is 3 {1/2 1/2 1; 1/2 1/2 1}, at closed sites | table not symmetric (0.92) | recoupling matrix not orthogonal (0.87) |
| one layer state with an outer leg of spin 1 dropped (160 and 224 states of the slice) | count at E = 10: 74552, not 74712 | 74488, not 74712 |
| the cell at 0.88 left out | gap found | gap found |
| b up to 0.92, same threshold | cell [0.91005, 0.9101]: 0.04461 | cell [0.9101, 0.9102]: 0.04469 |
| factor d_p missing in the squared tail bound of the first program | seen by the comparison with the second: ratios 2.9 to 3.9 in place of 0.94 to 1.00 | |

(The failure just above 0.91 uses the chord to the node 0.92, so 0.91 is the last node that was certified, not a sharp limit of the method.)

Wrong enclosures (an entry or Z_3 moved by 2 or 3 radii) and a table made with the wrong sign are planted in referee1/own.py; all are seen.

## 5. The points of ../referee1/REPORT.md

1. **1/(1 - eps).** The stored error of the cut of the face labels is now (1 - x)^(-n) - 1 for n faces, for W, V^2 and the traces. Both final programs multiply by 1 + (stored error), so they use the right factor without a change.
   In addition ../boxes3.py counts the faces of 2 layers in every ring trace, but the rings have up to 4. Here 4 are counted: the bound of Z(4,4,2) at 0.91 goes from 1.024485 to 1.024505, and P by 2e-7.
   The tables contain the cut weight V'. Since V'^2 <= (1 + x)^(2n) V^2 with x = x(b), n = 4, the tail bounds carry the further factor 1 + ncut.
2. **Derivative constant:** the largest of 10, 6 + 6.2 r, 8 + 2.7 r with r = s_6(1.2b)/s_6(b). The second value stays the largest, as the referee says, so no number changes.
3. **The factor d_p^(1/2) in the tail bound** (tailtest.py, tailtest.log). A test of the bound itself cannot see this factor: the bound is 6 to 14 times larger than the error (this was the first version of the test, and it failed for that reason). The sharp version compares an overlap with vertical links with the same loop seen along another axis, and takes for tau the sum of the missing terms. The bound holds in all 18 cases. Without d_p^(1/2) it is rejected in 15 of 18, for d_p = 4 and d_p = 3, with error/bound 0.75 to 1.00 with the factor. **In 3 cases (b = 0.91, third cut) the missing factor is not noticed.** There the proved allowance for the terms above the largest cut is larger than the explicit missing terms, so the bound without d_p^(1/2) is still true. No bound is violated in any case. The log now counts the two things apart. The comparison of the stated errors of the two programs sees the factor at every coupling.
4. test3.py is not used.

## 6. What failed on the way

- First comparison at 0.91: 104 sums differed. Cause: the two programs chose different vertical axes when two were possible, so the truncated sums were different sums. Both choices are now computed and tested.
- A first gate of the second program had a guessed limit (0.05) and refused correct data (0.087 at b = 0.91). It was replaced by an exact identity (orthogonality of the recoupling matrices).
- The first run of program A stopped because log files had names that ../boxes3.py reads as data; the logs were renamed and the certificate and all wrong inputs were run again.

## 7. Limits

- Referee: referee1/REPORT.md; both programs follow the formulas of SEEDS3.md; an error there would be in both. The parts that are not independent are listed at the end of section 3.
- The tables of label sets for E >= 6 (shell sums) and the correlators at 2b are those of versions 1 and 2.
- The planted d_p error was put into the stored numbers of the first program, not into a new run.

## 8. Files

`run_all.sh` repeats everything (about 70 minutes on a loaded laptop, at most 2 GB, one process at a time). First program: mk_ilayer.py (writes ilayer.c from ../layer.c), kern.c, islice.py, iboxes.py, first.log. Second program: second.c, second.py, second_rings.py, second.log. compare.py, compare.log, tables.py, tables.log, tailtest.py, tailtest.log. Certificate: final.py, check_old.py, final.log, planted.log. data/: the sums (first program: sums_, corr_, z442_; second program: second_, s2/).

## Revision 1 (23 December 2026, after referee1/REPORT.md)

1. Tail test: violations of the bound and unnoticed planted factors are counted apart (tailtest.py, section 5); run_all.sh stops on a violation.
2. The missing factor 1 + ncut for the cut of the face labels is in the tail bounds (islice.py, second.py, section 5).
3. Section 0: the rounding and truncation errors are stated separately for b and 2b.
4. Sections 2.4 and 2.8: the use of numpy, scipy and the BLAS is stated as it is.
5. Table 2.3: the count for the 9j symbol is corrected, and the products at a site are explained.
6. The radius asserted for the weights is relative (islice.py, section 2.2).
7. Sections 3 and 4: what the comparisons test and what is not independent is stated more exactly.
8. Section 4: the descriptions of the planted inputs are corrected; section 7 names the referee.
