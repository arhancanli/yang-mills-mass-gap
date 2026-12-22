# Referee 1 on BOXNUMBER.md (22 Dec 2026)

Internal adversarial referee. Every step was re-derived. "Relative" means: the one-step estimates of the 15 Nov text and ML1, P1, B2, TWO_CUTOFFS Theorem A (Revision 1) and OBSERVABLE (1.1) are taken as given.
Source pages opened: 15 Nov text pp. 194-197, 205-207, 215, 266; [BH] pp. 80-83, 123, 226-228; Liu-Panis-Slade, arXiv 2405.17353, pp. 1-4 (all by text search and reading of the statements, not of the proofs).
Own program: ref_boxnumber.py, ref_boxnumber.log (from scratch, 25 s, one process, floating point, planted wrong statements caught). Not proofs.

## Verdict

**First unjustified step: the paragraph "Increment" in the proof of Theorem 5.** It uses the recursion z_(m-1) = z_m - b_1 log L_m + O(bh_m^(-1/10+nu)). The text does not have it. It has beta' = beta + alpha + eps_kin (15.10), |eps_kin| <= bh^(-1/10+nu) [p.215], and only
|alpha + b log L| <= c_beta(J) [p.195], so (16.8) [p.196] has an error c_beta(J_m) + 1 per step, which does not tend to 0. Over O(log bh) steps the displayed bounds give neither "b+ - b = b_1 log L + o(1)" nor the sign b+ > b. Repair in section 3: for a suitable K,
b+ - b = b_1 log L (1 + O(J^-2)) + o(1) > 0. The identity of Theorem 5, estimate (E) and Theorem 6 do not use the increment. Everything said "with the sign" does.

**One false sentence as worded: "8 is the best factor for positivity and symmetry alone" (verdict 3; "8 is sharp", section 2).** For ONE doubling the best factor is 27, not 8 (exact model below). 8 is the growth rate per doubling over many doublings. Theorem 2 itself is correct, and is attained exactly.

| Step | Verdict |
|---|---|
| Lemma 1 (i), (ii), (iii) | certified |
| Theorem 1, constants 16, 1, 1, 16 | certified; attained up to 15 of 16 |
| Theorem 2, growth R^3 | certified, and exactly sharp |
| "8 is the best factor" | false for one doubling, true as a rate |
| Finite couplings, P ~ 12 n^2 p_2D | certified |
| Theorem 3 (exponent and log log b) | certified, also numerically on 1 and 2 sites and by Hessians on 6 boxes |
| [BH] has "the lower half" | wrong: [BH] Prop. 99 (c) has both halves for SU(2) |
| Theorem 4 | certified |
| "P bounded if and only if bounded information ..." | true only if the affinity may depend on the bound; then information is not needed. False with 1/2 prescribed |
| "P stays bounded exactly when the stiffness does not grow" | not proved; MODEL |
| Theorem 5, identity | certified, relative |
| Theorem 5, increment and sign | not justified as written; repaired for suitable K |
| (E) implies sup D_oo, sup P_oo finite | certified, relative |
| Sufficiency of u_b(n) >= u_b(2n) for (E); "D_oo(M) <= D_oo(M/L) + O(M^-4)"; Corollary (c) | correct after the repair |
| Corollaries (a), (b), (d), (e) | certified ((e) does not use the increment) |
| Proposition 6 | certified given the quoted theorems; one missing line supplied |

## 1. Theorem 1 (priority 1): certified

*Lemma 1.* F(T,t)/t is an l^t norm, so it falls in t; e(t,w')/t = lim_M F(M,t,w')/(Mt) falls as well, so f' is an infimum and c >= 0. h(T;t) <= (t/a)(T c + h(T;a)). F(M,a) = a e(M) + h(a;M) = M e(a) + h(M;a) gives c = lim h(a;M)/M <= (T c + h)/a. (i), (ii), and the identity in (iii) were checked line by line.
*Bracket.* The three limits telescope: e(w) - f|w| = c_1 + w1 c_2 + w1 w2 c_3 with c_2 <= h/((w1-T)(w2-T)), c_3 <= h/((w1-T)(w2-T)(w3-T)); at w = (2T)^3 this is 7/T, so Phi(T;(2T)^3) <= 8X. The iterated limits agree because all are infima.
*D.* 15 terms 8+4+2+1, one of them P; the volume parts cancel, D = 16 Phi(T) - Phi(2T).
*Constants.* No coupling and no cutoff enter. Two precisions. (a) The equivalence moves the size by a factor 2: D(2T) and Phi(2T) are bounded by P(T); D at the smallest size is not bounded by any P. (b) T >= 0 is needed for every integer side; for the Wilson action it is on p.266.
*The constant 16 is nearly best:* in the corner model of section 2, Phi(2^4) = 15 X(1). Tested on 70 pairs (K,T) of the 2D Ising model (0.7 K_c to ordered), constants 4, 1, 1, 4: no violation.

## 2. Theorem 2 (priority 2)

*Proof correct:* p falls in the time side, then (iii) once per spatial side; X(T') <= 8 (T'/T)^3 X(T) from (ii) with a = 2T.
*Line model* (log Z = c x sum of products of three sides): T is a multiple of 1 on a space of dimension q^(w1w2w3); P(2T) = 8 P(T), Phi((2T)^4) = 4 X(T). Correct.
**But 8 is not an upper bound for one doubling. Corner model:** sigma(x) in Z_q on the sites, with the constraint that the alternating sum of sigma over the 16 corners of every unit cube vanishes (or finite coupling: weight exp(K cos(2 pi . /q)) of that sum, K > 0). It is homogeneous and isotropic; the one-step kernel is a positive definite function of
the difference of the alternating sums over the two time slices, so T >= 0. The number of solutions is q^(prod s_i - prod(s_i - 1)). Hence p(a;w) = log q x prod(w_i - 1) and
      **P(2^k) = (2^(k+1) - 1)^3 P(1) for every k: Theorem 2 is an equality at T = 1.**
P(2) = 27 P(1), and P(2T)/P(T) = (2 + 1/(2T-1))^3 = 27, 12.7, 9.84, 8.83 at T = 1, 2, 4, 8. (Solutions counted by rank over GF(2) on 50 boxes in d = 2, 3, 4; transfer matrices of width 2 to 4 built and found >= 0.)
Correct wording: "for k doublings the best constant is (2^(k+1) - 1)^3; the growth R^3, i.e. 8 per doubling in the long run, cannot be improved from positivity and symmetry." The infrared factor 27 is therefore exact for one step.
*Plane model:* 12 n^2 planes contain the time direction, space-like planes cancel in p; the five numbers are reproduced. The conclusion "no factor 1 + summable from reflection positivity, symmetry and positive couplings" holds.

## 3. Theorem 5 (priority 3)

*Identity, sign, interval.* n = M/a_K = (M/L)/a_(K+1): one lattice torus. D_(b+)(n) - D_b(n) = int_b^(b+) dD/db' = E, so D_oo(M;h) = D_oo(M/L;h') - E + O(M^-4). The interval runs from beta_K(M;h) to beta_(K+1)(M/L;h'), both of size b_1 log(1/a_K), not from 0. The sign is right.
*Conditions of Theorem A with D = 4/5* (printed contraction, so Lemma 4 of TWO_CUTOFFS is not needed): M^4 a_K^(4/5) <= M^-4; (M/L)^4 a_(K+1)^(4/5) is smaller; s_K <= 14 log M; M/L in 4B N since L divides M/(4B); L <= (log M)^(1/16) from (s3). A level K with M^10 <= 1/a_K <= M^14 exists. Uniform in h, h' in the window.
*Window 2 eps(M).* Allowed. The proof of Theorem A uses the window only through P1 and compactness of a fixed neighbourhood |h - beta-bar| <= r_b/2.
*Units.* b_1 = 11 C_A/(24 pi^2) = 0.3715 is with C_A = 8, the Casimir in the scalar product of the text, where b = 4/g^2; with C_A = 2 the formula gives 0.0929. Say so, since E is an integral in b = 4/g^2.

**The increment.** What is displayed: z^N_(m-1) = z^N_m + alpha^N_m + O(bh^(-1/10+nu)), |alpha^N_m + b_1 log L_m| <= c_beta(J_m), (c_beta(j) + 1)/log L(j) <= min(b_1/4, 1/j^2) (16.6). alpha^N_m is the zero-momentum jet of a determinant of prescribed data; it depends on the depth N, strongly near the top.
Allowed values that differ on six top levels give b+ - b = -2.25 b_1 log L (program, G). So neither value nor sign follows for an arbitrary K in the window.
*Repair.* Choose K so that J and L are constant on the levels k..K+1, K - k = C log bh. The window M^10..M^14 has about 4 log M/log L levels; ask in S* that every plateau be longer than (log bh)^2 levels (an admissible delay, [p.196]); then such a K exists.
On these levels alpha^N_m = A(N-m), the same function for both depths, because the prescribed data depend only on J, L and the number of steps already made (and on the common torus n). Lemma 5 gives |z^K_k - z^(K+1)_k| = o(1). Add the steps from k to the top: the sums of eps_kin are o(1), the sums of A differ by one term, so
      b+ - b = -A(K-k) + o(1), hence |b+ - b - b_1 log L| <= c_beta(J) + o(1), and b+ - b = b_1 log L (1 + O(J^-2)) + o(1) >= (3/4) b_1 log L - o(1) > 0. QED
"b_1 log L + o(1)" would need the statement that the stationary one-loop constant is exactly -b_1 log L. That is what universality says, but I did not find it displayed; it is not needed. K(M) in (E) must be this choice whenever the sufficient sign condition is used.

## 4. (E) and Theorem 6 (priority 4)

*Theorem 6: certified.* Checked: r = 4B floor(M/(4BL)), n~ a_(K+1) = r, n~ a_K in (M - 4BL, M]; slope bounds of Phi (upper e(w) - f|w| <= Phi(a;w)/a, lower -2 Phi(floor(a/2);w)/a, from convexity in one side); all boxes have sides between 2T and C L T, T = rho/a_K, 2 rho <= r, so Phi <= C L^4 X_b(T);
relative change of a side <= C B L/M; total C B L^5 X_b(T)/M <= C M^(-1/2) X_b(T); X_b(T) <= D_b(T) = D_K(rho;h'') <= D_oo(rho;h'') + 1; P1 needs no divisibility of periods; |h'' - beta-bar| <= eps(rho) + 2 eps(M) <= 2 eps(rho) since rho <= M/6. The recursion for G* closes because r and rho are <= M/3 and sum 3^(-j/2) converges.
The step uses the signed integral only, so it is not touched by the gap in section 3. Sizes below a fixed M_0 (where 2 eps(M) may leave the interval |h - beta-bar| <= r_b/2) must be excluded from the supremum: "admitted" should say so.
*Exact status of (E).* OPEN, nothing in the document proves any part of it. It is sufficient for sup D_oo < infinity and sup P_oo < infinity. Necessary is only the weaker statement (b): partial sums of -E along each chain M_j = L M_(j-1) bounded above. (E) with suprema over a shell is not shown to follow from boundedness; it does follow from the box test at one size.
The positive half along chains is free because D >= 0: correct. The pointwise condition u_b(n) >= u_b(2n) is stronger than (E), false in general (2D Ising, own value dD/dK = -0.196 at 1.03 K_c, n = 64), and supported here only by n = 2, 4.
*Verdict 1, "D does not increase from one size to the next":* only up to O(M^-4), only for M/L with L dividing M/(4B), only for the K of section 3.

## 5. Theorem 4 and the "if and only if" (priority 5)

*Theorem 4 and its corollary with m values: certified.* J >= pi J', kernel of T^(n/2) >= 0, <sqrt q, K sqrt r> <= lambda_1^(n/2). 400 random kernels with the best q, r: no violation; without pi: 60 violations.
*Equivalence.* (Bounded information, fixed affinity c) => P <= 2 log(2m/c^2): correct, also with c = 1/2. Conversely P bounded gives affinity (1+t)^(-1/2) with NO information, m = 1. So the equivalence is true only with a constant c that may depend on sup P, and then the word "information" has no content: it is Theorem 1 of INFORMATION, H = log(1+t).
**With c = 1/2 prescribed (total probability >= 1/2, as in the corollary) the converse is false in the class of positive kernels:** K = (1/n)(all ones) + kappa I on n states, n kappa^2 = 31. K >= 0 as a matrix and entrywise, 1 + t <= 32, so P <= 7. J is a product law with probability about 1/32, else it sits on the diagonal.
A value of U with probability >= 0.1/m has affinity <= (its product mass)^(1/2) + o(1), so the values with affinity >= 1/2 have total probability <= 0.1 + 4/32 + o(1) < 1/2 for every fixed m (program: 0.283 at n = 10^4, m = 8). Write "=>" for 1/2, and "if and only if for some c > 0".
Compared with INFORMATION, Revision 1: consistent; Theorem 1 (b) there, used in Proposition 6, was re-derived.
*The bold sentence "P stays bounded exactly when the stiffness of the block field at scale R does not grow with R" is not proved and carries no label.* Stiffness is not defined, and a bound m = (C/delta)^const gives an upper bound at most, if the conditional independence (which is (FL)-like and OPEN) holds. Mark it MODEL.

## 6. Theorem 3 (priority 6): certified

*By hand.* Flat fields 3V+3 dimensions, codimension 9V-3. Near a central point: 9V-9 Gaussian directions, no term linear in eta (translation invariance), quartic form 2V sum |y x y'|^2 in 12 variables, zero set of codimension 6 in the sphere, so b^-3 log b. Total b^(-(9V-3)/2) log b. P: exponent 3/2, one log log b; D: 45/2 and 15. The space of flat fields is connected (commuting quadruples in SU(2)), so no further component.
*Independently, Hessians* (boxes 1, 2, 4, 8, 16 sites and 3x2x1x1): rank 9V-3 at a generic flat field, 9V-9 at the central point, one gauge zero mode; orbit volume / sqrt(det' H) ~ |m|^-4 in the four moduli to 0.2 percent, which is the logarithm. This also gives the coefficient of log b for every box.
*Independently, direct integration:*
| Box | b^((9V-3)/2) Z at b = 10^2, 10^4, 10^6, 10^8 | slope in log b | predicted from the Hessians | c in slope x (log b + c) |
|---|---|---|---|---|
| 1 site | 0.1243, 0.1852, 0.2448, 0.3016 | 0.01265(10) | 0.012665 = 1/(8 pi^2) | 5.5 |
| 2x1x1x1 | 0.001239, 0.002511, 0.003826, 0.005140 | 2.855(30) e-4 | 2.843 e-4 | -0.4 |
"No logarithm" and "twice the slope" are excluded on both. On the smallest box, p(1;1^3) - 1.5 log b - log log b varies by 0.17 between b = 10^6 and 10^8, falling like 1/log b.
*Remark on the Monte Carlo check.* The derivative of log log b + o(1) is 1/(b(log b + c)) with a box constant c (5.5 and -0.4 above), so at b = 10 the term 15/(b log b) is uncertain by its own size. The agreement 3.00 against 2.90 tests 22.5/b, not the logarithm. For P the same formula gives 0.193 against the measured 0.27(3); the document does not mention it.
**Prior art.** [BH] Prop. 99 (c), p. 227: for SU(2), all sides >= 2 and c >= max(210, 16V), (3/2) log c + log log c - 35.24 V + 4.35 <= X <= (3/2) log c + log(1 + log c) + 41.4 V. So [BH] has BOTH halves up to O(1), with explicit constants. The document cites only Prop. 98 and says "the lower half" (verdict 5 and section 2). New here is at most o(1) in place of O(1). ../prior-art/COMPARISON.md already has it right.
[BH] Prop. 44, (55), integrates the plaquette difference from a coupling beta_1 > 0 with an exponentially small remainder, not from 0.

## 7. Proposition 6 (priority 7): certified given the quotations

*Quotations.* Liu-Panis-Slade: nearest-neighbour, every d > 4, chi_N ~ N^(d/2) at K_c - c N^(-d/2) (Corollary 1.3): confirmed at the source. Their Theorem 1.4 says the renormalised coupling does NOT vanish at that point, so the choice N^2 << chi_N << N^(d/2) is needed, not cosmetic. The infrared bound, the tree-diagram bound and Newman's theorem for Lee-Yang variables are used in the correct form (from memory).
*Missing line:* K(N) -> K_c. It follows from (1.9) of the same paper: chi_N(K) <= (1 + c_1) chi(K), finite and independent of N for K < K_c.
*Proof steps:* E X^2 >= N^(d-2) chi_N; E(X-Y)^2 <= C N^d from odd momenta only; normalised cumulant <= 2 chi_N^2/N^d; joint law -> diagonal; affinity -> m^(-1/2); 3h >= log m - o(1); P(N/2) >= h(N;N^(d-1)). All correct.
*Scope.* The coupling moves with the size. "P is unbounded" is a statement about sup over K < K_c, not about one theory at one K. Verdict 6 should say so.

## 8. Not covered

The estimates of the 15 Nov text, ML1, P1, B2 and Theorem A beyond their use here; the MODEL rows and the photon column of section 4; the Monte Carlo program (its numbers were read, not reproduced); the numbers quoted from lattice thermodynamics; the literature beyond the pages named above.
