# Referee 1 on CORRIDOR.md

22 Dec 2026. Independent, adversarial. Judged RELATIVE to the text (cym.txt) and to H1, both taken as given. Not re-derived: the text's own estimates.

## 0. Verdict

**No false step in the lattice theorem (sections 1-6).** Gap Lemma 3 is provable (section 2 below). Gap Lemma 2 is provable from the text's own patch, row-sum and tree arguments (section 1 below). So the main theorem rests on the text and H1 only.
**One sentence is too strong: the last claim of Corollary 7.1 ("every continuum limit law ... clusters").** As proved it holds for one order of limits, for separation in direction 2 only, and not for limits of square boxes with a = 0. Repair in section 4.
Three wording repairs (section 5). No other correction needed.

| Step | Verdict |
|---|---|
| (1.1), quotes p.39, 196 | correct |
| Schedules, S'', Lemma 1.1 | correct; S'' proved below |
| Use of H1 | only what UNEQUAL Def. 1.2, Prop. 2.2, 3.1, Theorem U say; theta_m is copied exactly. S' and S'' are both needed (stated in section 8 there) |
| Lemmas 2.1-2.3 | correct. Lemma 2.3 (i) for non-scalar rho(-1) is right because z_p U_p is a group element |
| Section 3 table, 3.1, Theorem 3.2 | correct, with section 1 below as proof of Gap Lemma 2 |
| Lemma 4.1 | correct, uniform in N; volume cost n <= 64 (log bhat)^20 against w |
| Lemma 4.2, Prop. 4.3 | correct (each constant re-derived; the comb-tree loop needs 17M plaquettes, 24M allowed) |
| Lemmas 5.1-5.3, Prop. 5.4 | correct; the factor 4 x 1/2 x 1/2 = 1 is right; wording of S' (section 5) |
| Lemma 6.1 | correct; e_3 is a polynomial in K(p), e_3 - Delta^3 vanishes to order 7 at p = 0 because H~_N(0) = 1, so the derivative bounds hold uniformly in N [p.40, 199]. The remark in brackets after the proof is not used and not certified |
| Lemma 6.2 | correct; 3.2905e-4 reproduced twice |
| Prop. 6.3 | correct. At P = 1/88 the constants are 1.006, 2.023, 2.046, 12.42 against 1.01, 2.03, 2.06, 13. Uniform over cross-sections (R,R,2^j 4R) only, as stated |
| D_e <= 1/1000, gap 0.78/R | correct: Gamma <= 3.3e-4 + o(1), all errors o(1) uniformly in N; log(1/0.044)/4 = 0.7809 |
| Cor. 7.1 | first bound correct for the stated order of limits; last sentence too strong |
| Section 7, items 1-6 | honest and correct |

## 1. Gap Lemma 2: proof relative to the text

**Choice of signs.** Let z' be the coarse class and c' signs on the coarse cover links with dc' = z'. Put c = c'_b on a fine link crossing the bond b, c = 1 on internal links. Then dc = 1 except at plaquettes where two block faces meet, where it is z'_q. On the box dc is periodic with the
same section products as z, so z = dc.ds with periodic signs s, and U -> sU preserves Haar measure. So U~ = cU works for ALL tree tags at once, internal links need no sign, and lambda_mu is constant on blocks.

**(A) What the construction reads.** In p.36-38 and 110-217 the fields enter only through: Ad of transports; conjugation by transports; U~_p, V~_p; pair data h_x U~(gamma) h_x'^-1 and connectors on one patch; V~_b Q~_b^-1; U~_e V-bar_e^-1 (hence a_e, Z, the Haar ratio j(a));
and the incoming functions E, K, which are gauge invariant. A sign gauge transformation of the cover changes none of these (signs are central, so also when rho(-1) is not a scalar; the rooted minimizer and the set of eligible fallback frames are covariant [p.37]).
So every ingredient, winding paths included, is a strictly periodic function on the twisted box and does not depend on c. Shared tags are read through these same quantities [p.134].

**(B) Every estimate in p.110-169, 180-197, 211-217 is one of three kinds.**
 1. *Patch statements:* (8.37), (10.1)-(10.6), 10.2, the row, mismatch and defect bounds of 10.3 and 10.4, 10.5, 10.8, (11.5)-(11.8), the degree table of section 12, (13.6)-(13.13), (15.1)-(15.8). The patch lifts injectively; there U~ IS a lattice field on a patch of Z^4 and the
   statement is the text's. The flat identities (10.13), (10.28) are applied to logarithms extended from the patch by a cutoff, not to a global flat field [p.117, 130-131]. The result is summed with an overlap count or at a root.
 2. *Row sums of periodised kernels with orthogonal transports:* (10.8), (10.14), (10.17)-(10.28), long C-, base- and determinant chains, startup (16.2)-(16.5). Only |Ad| = 1, reversal of paths (adjoints) and finite matrix identities are used; the flat holonomy never enters.
   Large or winding E-supports: "separately at each coordinate ... This avoids requiring one gauge chart for the whole support" [p.162].
 3. *Set combinatorics:* component graph, (12.10), 12.1, (12.14), exclusions, attachments. No fields.
 p.113-115, 118 and 202-217, which the author only searched, contain nothing else: 113-115, 118 are kinds 1 and 2; 202-210 concern sources and limits N -> infinity at fixed period, not used by the main theorem; 211-217 repeat kinds 1-3 on complex disks.
 *The exception* is Lemma 14.1 [p.170-180]: jets at the trivial field, Fourier inversion and a variance over tags on an UNTWISTED torus. It need not be repeated: its only output is the l^1 bound of T (hence T_0), a finite cover array of short terms, and "the cover and torus coefficients agree" [p.180]. Import it from the cube.

**(C) All uses of E_i(1) = 0** (read, plus a word search of p.36-217):
| Page | Use | For labels outside D |
|---|---|---|
| 44, 47, 189, 207, 215 | definition of the class and of the spaces | replaced by the modified class |
| 162, 165-166 | Taylor cancellation, only if d_{M_f}(X) < L^(1/3) | no such label: d_r >= M/(15 r a_m), above L^(1/3) by the threshold |
| 160, 186 | constant moved to the scalar, forced correction | not done; correction absent |
| 186-187 | zero linear jet, affine Hessian, clover | nonwrapping labels only; these are in D |
| 187-188 | response clover minus atom | winding atoms: only the bound C|eps_kin|(t')^2 is used |
| 192-193 | startup, value and Hessian zero | winding terms: only (16.5) is used |
 Labels outside D contract by (13.5) and the spare weight, which cover E_i with a constant: (13.5) bounds every order j >= 0 by ||E_i||. Terms with two small factors use norms only (13.2). The output bound (15.6) is before any subtraction [p.186]. Leaving a constant in place costs nothing. Dropping the condition is harmless.

**(D) Empty good sets.** For a = 1 the set G_X can be empty when X contains a (2,3)-section. The norms are then vacuous and the exact regrouping "holds even if the intact sector had zero weight" [p.148]. The twist forces flags there and nowhere else; with U~ read, it creates no flag or seed for a = 0.
QED (relative to the text's patch statements and constants.)

## 2. Gap Lemma 3: proof

By the order of choices [p.194-196] stage data, L(j) and all fixed-L constants of every index j are chosen BEFORE beta-bar and the plateaus. Let c*(j) be the largest of C_L, 1/c_L, W and the period constant at j and its neighbours. Put K = max(1, c*(j_0)). Enter index j > j_0 only when s >= c*(j)/K, besides the text's
thresholds and S'. On the plateau of j every step has s_{m-1} >= the entry value, so S'' holds; on the first plateau it holds as s >= 0. Extending a plateau is allowed, keeps it finite, and keeps all earlier thresholds. S' follows: bh_m >= min(b,1)(1+s_m) for constants, and r_m, varpi_m^2 are bh_m^{o(1)}.
S and S_H concern rules, not scales. K does not depend on bhat; only the plateau lengths do. The period threshold is then sup_m C (1+s)(log bhat)^2 (1+s)^2 e^{-s} <= K_1 (log bhat)^2 < M for bhat >= bhat_0. QED
Growth of M: the step estimates are "uniformly in the admitted tori" [p.46]; no upper bound on M in terms of bhat is needed in the text. M <= (log bhat)^5 is used only in sections 4-6. Uniform in N: yes, every level is in one fixed schedule.

## 3. Laplace step, the points attacked

- Flags: sum over families <= exp(n w) - 1; the good part is >= e^{nv} exp(-C (log bhat)^21); n w <= exp(-(log bhat)^30). Safe.
- Remainder: bhat n rho^3 = M^C bhat^(-1/2) varpi^3, C a fixed number. The Hessian gap enters only as M^2 factors and in the tail exp(-c varpi^2/M^2). varpi beats every power of log bhat. Safe.
- Retained constants of winding labels are inside sum |I_i| <= eps_*. Safe.
- Four orbits: same colour momenta, same G_k, same scalar, trace invariants differ. Safe. For a = 1 only flagged terms. Safe.
- H~_N is used on half-shifted REAL momenta; the bounds are on the whole real torus [p.40]. Safe.

## 4. What the continuum statement is, and the repair of Corollary 7.1

Proved: at fixed bhat (so fixed M and R), for every N, the transfer matrices on (R,R,2^j 4R) have gap >= 0.78/R in each sector. This passes to laws of block fields at fixed levels. It is not a statement about Wilson loops of the bare field, normalised fields, or a constructed Wightman theory.
Problem: on a square box with a = 0 the law is a mixture of the sectors e = 0 and e = 1. Their weights are comparable (Z^1/Z^0 is tiny at 4R), and nothing shows that both give the same expectations in the limit. A mixture need not cluster. The corollary avoids this by taking direction 2 infinite first at fixed N, but then "every
continuum limit law" is wrong, and separation in direction 3 is not covered.

**Replacement (proved).** Let n = 2^j 4R, j >= 1, box (R,R,n,n), and mu_n = (Z^0 mu^0 + Z^1 mu^1)/(Z^0 + Z^1), a probability measure on gauge-invariant functions that do not wind around directions 2, 3. Let F, F' be such functions of level-m block fields, in slabs orthogonal to direction i, i = 2 or 3, at distance s, the
complementary distance (after widening by C a_m, C depending on J_m) being >= n/2. Then for all N >= m
 |Cov_{mu_n}(F,F')| <= ||F|| ||F'|| ( exp(-0.78 (s - C a_m)/R) + 4 eta_n ),   eta_n = 1.01 D_0(n/2) + D_0(n),   D_0(2^k 4R) <= (1/44)(0.044)^(2^k).
Proof. mu_n is the trace state of T_i on the sector C = +1, for i = 2 and for i = 3 (exchange). Normalise lambda_1 = 1. A slab function of thickness b gives K_F with kernel at most ||F|| times that of T^b, so ||K_F|| <= ||F||. Write T^(s') = P + X on the long side, s' >= n/2: ||X||_1 <= S(n/2;n) <= 1.01 D_0(n/2);
Tr T^n = 1 + S(n;n), S(n;n) <= D_0(n) (Prop. 6.3). So E[FF'] = <Omega, K_F T^s K_F' Omega> and E[F] = <Omega, K_F Omega> up to eta_n times the norms, and the part of T^s off Omega is <= exp(-0.78 s/R). QED
eta_n -> 0 uniformly in N. So EVERY joint limit N, n -> infinity of the mu_n, in any order, clusters at rate >= 0.78/R in directions 2 and 3 (bounded measurable F: approximate by continuous ones with the same bound and support). This is the statement section 7 should make.

## 5. Small repairs

1. "THE bare coupling beta_N(M;bhat)": Lemma 16.2 gives existence, not uniqueness. Say "a bare coupling"; the theorem holds for each.
2. Lemma 5.3: define S' = {A in S : |A| <= M^C t, e^A V* flagless}. Otherwise distant points of S (other vacua, gauge copies) are in S' and the outer inclusion is false. The proof already gives what is needed.
3. The quote "under the fine gauge action at the vertices ..." is on p.37, not p.38.

## 6. Numbers (ref_check.py, ref_check.log, own program, 43 s, floating point)

(6.4) = 3.290456e-4 by direct summation and by a heat-kernel integral. Planted errors caught: wrong shift of the third colour 4.90e-4; p_2 in Z 2.24e-4. Exact continuum limit of Gamma(l,4l): 3.27993e-4, below the bound. Gamma(l,4l) for l = 2, 3, 4, 6, 8 from the full 4D sum agrees with log A to all printed digits.
Lemma 6.1 on a synthetic positive metric with symbol 1 + O(|p|): error -8.5e-4, -4.7e-4, -2.9e-4, -1.9e-4 at M = 4, 6, 8, 10, within C/M. Planted H(0) not 1: it levels off (-2.7e-4, -2.3e-4 at 8, 10). An illustration only.
Lemma 4.2: 305,000 random cases, no violation. Prop. 6.3 constants as in the table. 1 x 1 twisted torus formula re-derived by hand and 1.000627 at 200.

## 7. Scope

Read in full: CORRIDOR.md; CORE 5, 9; core/referee1 section 3; ML1_PROOF with section 12; UNEQUAL.md; text p.36-48, 72-76, 110-197, 199-217. Word search only: p.49-71, 77-109, 198 (constructions of cover kernels; used through Theorems 8.1, 9.1, 17.1). Not checked: the truth of the text's estimates, H1, novelty.
