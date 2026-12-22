# Referee report 1 on SEEDS.md (P(2;b) <= 0.044423 for b in (0, 0.77], and the gap for sides >= 4)

23 December 2026. Read: SEEDS.md, cert.py, check.py, threshold.py, shells.py, enum.c, all logs. SEEDS.md was not changed.

## Verdict

- **No false inequality found** in 4.2 to 4.7, in the covering, or in section 2. The number 0.044423 and the gap constants 0.0111 and 0.266 stand, once items 1 and 2 are written down.
- **First unjustified step: section 4.6, "Charged A: ... then the same".** Read literally, the text gives P(2;0.77) <= 0.04489, above the threshold 0.0445. Both programs use a smaller term, 32 u^6 in place of 16 u^4. That term is correct, but the reason (a flux rule) is not in the text. So the paper proof as written does not give Theorem 2 at the end of the interval. Item 1 closes this.
- **Second gap: section 2, "Time step"** has no proof in the document. It is true; item 2 is a complete short proof.
- Items 3 to 9 are missing justifications or wording. None of them changes a number.

## Required changes, with exact text

**1. Section 4.6. Replace "Charged A: explicit terms for the two parallel strings (K = u^2), then the same." by:**
> Charged A of flux e (A = L a straight string, or A = t, the string deformed over one plaquette): the entry i = j = 0 vanishes. The entries with i = 0 or j = 0 give at most, for L, 2u^2 (m^2 + a^2) + 2u^4 (int V^2 L^2 - m^2 - a^2) with m = int V L^2, a = int V L L'; for t, 4u^2 k^2 + 2u^4 (int V^2 t^2 - 2k^2) with k = int V L t. For i, j != 0 the product phi_i phi_j must have flux e. Two states with E = 2 have together flux 0 or (1,1), so (V_A)_ij = 0 if both have E = 2, and no term of order u^4 appears. The rest is at most 32 u^6 int V^2 A^2 (one of the four strings, sup L^2 = 4, against E >= 4, in both orders) + s_4 int V^2 A^2, with s_4 = sum over E_i >= 4 of K_i^2 sup rho_i.

**2. Section 2. After "Time step" add:**
> Proof. Let S_p = sum over i >= 2 of x_i^p and define r(q) <= 1/4 by D(qn;w) = d(r(q)). It is enough that log r(q)/q does not increase; replacing x_i^q by x_i, it is enough to show r'/r <= log r at q = 1. Put R = S_1, P = S_2, r = r(1). By purity x_i <= R <= r, and x_i/(1+P) < 1/(1+R), so
> -(1/2) dD/dq = sum x_i log(1/x_i) [1/(1+R) - x_i/(1+P)] >= log(1/r) [R/(1+R) - P/(1+P)].
> With v = 1/(1+R) and k = (1+r)^2/(1+r^2), D = d(r) says 1/(1+P) = k v^2, so the last bracket is k v^2 - v. It increases for v >= 1/(1+r), since 2k/(1+r) = 2(1+r)/(1+r^2) > 1; hence it is at least its value at R = r, which is r/(1+r) - r^2/(1+r^2) = r d'(r)/2. So d'(r) r' = dD/dq <= r d'(r) log r. QED

**3. Section 2, "Purity". Replace the line by:**
> - **Purity.** D(t;w) <= d(r), r <= 1/4, gives R_t(w) <= r. (If R <= 1, then D >= d(R) and d increases on [0,1]. If R > 1, then x_i <= 1 gives sum x_i^2 <= R and D >= log(1+R) > log 2 > d(1/4).)

**4. Section 2, "Transverse step". Replace "Then (C)." by:**
> By (C), 2 log(1+R) <= d(r) + log(1 + sum x_i^2) <= 2 log(1+r) - log(1+r^(2q)) + log(1 + sum x_i^(2q)). Add 2(q-1) log(1+R) <= 2(q-1) log(1+r). Also T_q(r) increases in q, so q = 1 + 1/n covers the sides 2n+1 and 2n+2.

**5. Section 2, "Beyond N". After "increasing" add:**
> (T_q is concave in q, and d(e^y) is convex in y for e^y <= 1/4; this gives the first inequality. B increases: the logarithmic derivative of (1+r)/(1-r) is at least 2, that of the other factor is above -1 on (0,1/4].)

**6. Section 4.2. After "K has eigenvalue prod u_{n_l} <= u^E" add:**
> (Facts on u_n. w_v = x I_v'/I_v satisfies x w_v' = x^2 + v^2 - w_v^2. For m > v, w_m > w_v near 0, and at a first equality x (w_m - w_v)' = m^2 - v^2 > 0, impossible; so I_m/I_v increases in x. Hence w_v = v + x I_{v+1}/I_v increases, w_v^2 < x^2 + v^2, that is I_{v+1}/I_v < I_v/I_{v-1}. So u_n increases in b and u_n <= u^n.)

**7. Section 4.4. Replace "(convex function on a simplex; the other corners are smaller)" by:**
> (convex function on a simplex; with S = Z - sum a_e >= 1, the corner at e != 0 is smaller by at least (S-1)(2-2a_e) >= 0, since a_e <= 1)

**8. Section 4.5. After "(increasing in a, asserted in the program)" add:**
> The program takes the smaller of this and a + |c|^2/(a - |J|), which increases in a because |c|^2 < (a - |J|)^2 (the ratio is 0.0056 at b = 0.77).

Add the same assertion to both programs: `assert cc/(zl-j)**2 < 1` in cert.py, and the matching line in check.py. It is not tested there now.

**9. Section 4.6 and 4.7, two bounds used without proof.** Add to the "joined" item:
> With a, b the vector parts of the two strings, t = a.b/sqrt 3 and a.b = 2 chi_1(AB^-1) - LL'. One annulus between the strings, cut by the link, has the weight sum (n+1) u_n^2 chi_n(AB^-1), the other sum u_k^2 chi_k(A) chi_k(B). The term k = 0 is (4u^2 - u^2)/sqrt 3 = sqrt 3 u^2; for k >= 1 the term n = 0 vanishes, |a.b| <= 4, and int |chi_n(AB^-1) chi_k(A) chi_k(B)| <= 1.

Add to the last sentence of 4.7:
> In a layer, int V L^2 L'^2 <= sum (n+1)^2 u_n^4 (cut the torus along both strings), int V^2 L^4 L'^4 <= 4 times the same sum at 2b, and int V^2 L^2 >= int V^2, int W^2 L^2 >= int W^2 (positivity of <chi_2>). So the pair gives at most (4 int L^2 L'^2 + 8 int 1)/3 with the weight V^2 or W^2.

**10. Section 3, table header.** Replace "states up to E" by "states with total doubled spin exactly E". The numbers 54, 368, 6423, 74 712 and 605 772 are per value of E, not cumulative (all recounted here).

**11. Section 5, last item.** After a revision, replace "Not independent: ..." by:
> Both programs use the same formulas of section 4. referee1/ tests the formulas themselves: Monte Carlo truth for every overlap and trace, exact Z_2 gauge theory, spin networks built from vertex invariants, a third count of the tables.

## What was certified, step by step

**4.2, 4.3.** Lemma 1, the trial vector and its powers are correct: 192 and 16 plaquettes, exponents 4, 4, 16. The leading terms are exact: 4096 u^6 for 4^4, 2048 u^6 + 240 u^8 for 2 x 4^3, so P = 480 u^8 + ...
**Double links.** On a side of length 2 the two links between neighbours are different variables, and a 2 x 2 plane has 4 plaquettes. So 2 x 4^3 has 768 and 2^3 has 24 plaquettes, the usual periodic action with one plaquette per site and plane. Both programs, the state counts and Theorem 1 use this same definition. Counting only 12 plaquettes on 2^3 is excluded by measurement.
**4.4.** Sector traces are positive and Tr T^4 <= (Tr T^2)^2 in each. String counts are right: 8, 8 and 4 on (4,2,2); 16, 8 and 8 on (4,4,2). All directions of the inequalities are right.
**4.5.** The resolvent identity, the trace remainder, the split of c^T J c, the convexity bounds and the subtraction for E >= 8 are correct.
**368 states.** 96 bent + 32 corner + 96 pairs + 48 joined + 96 fused, each of multiplicity one. The list is complete (hand count, `tables.c`). The explicit joined and fused states equal the constructed spin networks to 1e-14. The two hexagon formulas are correct, including the four-link terms V_0p^2/2 and V_00 V_0p.
**Lemma 2.** Proof correct. Numerical search over the links reaches the bound for 7 of the 11 classes on 2 x 2 with E <= 6 and never passes it, nor on 60 sampled sets on 2^3. The factor for even chains is needed.
**4.6, 4.7.** Correct with items 1 and 9. The ordered pairs 4, 8, 4, the 16 states with E = 4 (8 + 8) and the 32 states of two fluxes are right.
**Covering.** Both boxes have nondecreasing normalised Z, so 2 up(b2) - low(b1) bounds the whole cell. The 15 and 18 cells join up; the values were recomputed.
**Section 2.** Theorem 1 holds for all integer sides >= 2s, also odd ones, and for the full trace, that is all flux sectors. Francescato's (C) is correct. Recomputed with other code: 0.0445 passes, 0.0446 fails; gap > 0.01119 from 0.044423, > 0.2711 from 0.03278, > 0.2666 from 0.0330.

## Third program (from scratch; `run_all.sh`, about 2 minutes; `run_all.sh mc` repeats the Monte Carlo)

| Test | Result |
|---|---|
| `bounds_ref.py`: all bounds re-derived, quadrature in place of fusion rules, own tables | same values as cert.log at six couplings within 3e-9; both lists of cells reproduced |
| `tables.c`: third count of label sets and sup bounds | all 169 classes agree |
| `ov.c`: 24 expectation values on 2^3 at b = 0.4, 0.77 and 2b = 1.54 | every bound holds; at b = 0.4 the bounds for the adjacent pair, bent hexagon, joined state and W_Lt are within 1 to 15 percent of the truth |
| `lat.c`: log Z by integration of mean plaquettes, b = 0.77 | see below |
| `z2.py`: Z_2 gauge theory solved exactly, slices 2^3, 2x2, 4x2, 4x4, u = 0.12, 0.2, 0.3 | every lemma holds, exact counts agree |
| `lemma2.py`, `threshold_ref.py` | no violation; 351 365 spectra |

| b = 0.77 | Monte Carlo | bound in SEEDS.md |
|---|---|---|
| log Z(2,2,2) | 0.00907(11) | between 0.00901 and 0.00913 |
| c^2, all neutral states | 0.00435(17) | <= 0.00478 |
| one-flux trace on 2^3 | 0.00530(5) | between 0.00508 and 0.00843 |
| log Z(4,2,2,2) | 0.0535(5) | <= 0.0562 |
| log Z(4,4,2,2) | 0.0670(12) | <= 0.0739 |
| log Z(2,4,4,4) | 0.0921(18) | <= 0.1103 |
| log Z(4,4,4,4) | 0.1841(36) | >= 0.1780 |
| flux weight subtracted on (4,2,2), (4,4,2) | 0.0110(3), 0.0219(5) | >= 0.0101, 0.0202 |
| P(2;0.77) | 0.000(5) | <= 0.0425 |

Errors are one standard deviation. Planted errors, all detected: half of the vacuum term in either hexagon bound; hexagons without corrections; 12 plaquettes in place of 24; 8 strings in place of 4 on 2^3; 16 in place of 8 on (4,2,2); 32 in place of 16 on (4,4,2); one string too many in three-dimensional Z_2; the missing even-chain factor in Lemma 2; the exponent 1.1 q in the time step.

## A free improvement

By symmetry the adjacent pair may be read across the two layers. Then W_a = sum K_i K_j (V_L)_ij^2 = R_L exactly, so W_a <= R_L: 0.0762 in place of 0.0875 at b = 0.77. This gives P(2;0.77) <= 0.0414 and P(2;0.775) <= 0.0447 (floating point only, not certified).

## Scope

Not checked: the descriptions of Francescato's numerical work in section 1 beyond (C), the ESTIMATE entries of section 3, the comparison with other authors in answer 5, and the internals of python-flint and mpmath. Monte Carlo and Z_2 are evidence about the formulas, not part of the proof. The Monte Carlo cannot see an error in P smaller than about 0.01.
