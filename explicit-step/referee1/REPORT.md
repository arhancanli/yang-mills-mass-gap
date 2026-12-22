# Referee 1 on ../STEP.md (block-2 step, 4D SU(2), explicit constants)

22 Dec 2026, 20:1x (+04). Independent program: check_ref1.py, log check_ref1.log (23 s, written from the statements; RESULT OK, 6 planted wrong statements refused). Every proof in sections 2 to 4 was redone by hand.

## Verdict

- **No error found in:** Proposition 1; the cell structure; the Hessian; Theorems 1, 2, 3, 4; Corollaries 1, 2; all seven table rows; the stage gaps 6, 4, 2. These use nothing outside the file.
- **Proposition 2:** the inequality and the constant (1/2) log 2 are right. As printed the hypothesis lacks its range of l, the base lacks one quotation, and "below" must hold for the limsup. Repaired in R2.
- **False as printed:** the threshold "about 50" on its own condition (R1); the eigenvalue formula in section 1 (R3); "only for b < 1/6" in section 5 (R4).
- **Overstated:** what a "complete step" gives (R1), "controlled from b = 26 on" (R5), the shortened range (R6), "intrinsic" (R7), the comparison numbers (R8), the window 74 (R9).

First unjustified step in the order of the text (after the summary): Proposition 2, quantifier of (S_eta).

## Required changes, most serious first

**R1. The estimate "about 50" does not follow from the condition stated with it (0.4, 6, 7.1, 8(d)).**
(a) Section 6 allows the coupling to cost half of the gaps 4 and 2. At the h of the table Theorem 1 leaves only lambda_3(1) = 0.953 and lambda_2(1/2) = 0.227. A loss of 2 and 1 makes both negative. Even the numerically lowest eigenvalues (2.068 and 0.782) leave nothing at stage 3. To keep convexity h must fall below 0.587 and 0.216; the tail bound of Theorem 3 at the table's probabilities then needs b >= 54 and **b >= 110** (walls <= h/8).
(b) The "one named lemma" of section 7 covers stage 2 only. Stage 3 needs its own, with a room of 0.227 b, 11 per cent of the gap.
(c) Tails of the coupled stages are not covered by any lemma. A 3-cell borders two 4-cells; with Theorem 3 as the only tool their Z_W cost a factor e^(2 x 5.88) = e^11.8 or more in the tail.
(d) The row d = 3, b = 32 has the defect the text itself finds for the row "21": in the Gaussian field 18 per cent of the 3-cell walls at b = 32 have m(W) > 1/8. For 99.7 per cent coverage the bound needs b >= 35. The row d = 2, b = 48 covers 99.9 per cent.
(e) Three log-concave stages would still not give 2 e_1 - e_2 <= eps or (S_eta), by the document's own section 2.

Replace the first bullet of section 6 by:
> - *Stage 1:* 26 (PROVED, walls with m(W) <= 1/2). *Stages 2 and 3 as isolated cells,* the coupling through -log Z_W left out: 32 and 48 (PROVED, walls with m(W) <= 1/8 and 1/16); to cover 99.7 per cent of Gaussian walls stage 2 needs 35 (CHECKED). *All three stages log-concave:* about 50 (ESTIMATE) if three things hold: the coupling costs less than 0.95 b at stage 2 and less than 0.227 b at stage 3 (two lemmas, both OPEN), and the tails do not get worse through the neighbouring cells (OPEN). If the coupling costs half of the gaps 4 and 2, Theorem 1 needs h < 0.587 and h < 0.216, and the tail bound alone asks for b >= 54 and 110. None of this gives the inequality of section 2. The best any design of this kind can do is about 8 to 12 (ESTIMATE), set by the defect probability.

Replace the first two sentences of 0.4 by:
> 4. **Threshold (section 6).** Log-concavity of all three stages, outside rare cells: about 50 (ESTIMATE), if two coupling lemmas and a tail estimate hold; more than 100 if the coupling costs half of the free gaps. This would not yet be the inequality of section 2.

In 7.1 replace the last sentence by:
> This would give the convexity of stage 2 in any volume. Stage 3 needs the same with eta_0 < lambda_2(1/2) = 0.227, and both need tail bounds that include the factors Z_W of the neighbouring cells.

In 8(d) replace "rests on the coupling lemma" by "rests on two coupling lemmas and a tail estimate".

**R2. Proposition 2: complete the statement.** The proof uses (S_eta) at the transverse sides l_j = 2^j l_0 with l_0 = 2 e^(sum eta) T_0, which grows with J. For a fixed l nothing follows. "Doubling costs a bounded factor" is true but holds only while the box number stays small. ../paper needs a passing box as input; that input at b <= 1/3 is ../ladder Lemma 1 = [BH] Theorem 57 and is not quoted. The symbol X is used both for log(1+t) and for the length X(b) of Corollary B. A mean below (1/2) log 2 that tends to it gives limsup = 3/2, which is not enough. Corollary B holds for trajectories with schedule S* (its Revision 1, item 3).

Replace from "Along b_0 < b_1" to "QED" by:
> Let b_0 <= 1/3, b_j = b_(j-1) + 0.2575, eta_j >= 0, and let (S_eta_j) hold from (b_(j-1), l) to (b_j, 2l) **for every even l** (needed: the sides l = 2^(j-1) l_0 below, whose l_0 grows with J). Then one box (2T)^3 x T with P <= 1/46 exists at b_J with log T <= J log 2 + sum eta_j + O(log J). If this holds for every b_0 in (1/3 - 0.2575, 1/3], uniformly, and the **limsup** of the mean of eta_1..eta_J is below **(1/2) log 2**, then the length X(b) of TWO_CUTOFFS Corollary B exists with limsup log X(b)/b < 4.0376. That is enough for the continuum gap, relative to the construction with schedule S*.
> Proof. Insert (S_eta) in the sum and iterate; T is real and arbitrary, so the factors multiply: t(2^J e^(sum eta) T_0; b_J, 2^J l_0) <= t(T_0; b_0, l_0). *Base.* Let 2^m >= e^(sum eta) > 2^(m-1), T' an integer, l_0 = 2^(m+1) T', T_0 = 2^m e^(-sum eta) T' >= T'. The last box then has time side 2^(J+m) T' and transverse side twice that. QUOTED: P(1012;b) <= 3.4e-5 for b <= 1/3 (../ladder Lemma 1, from [BH] Theorem 57) and Theorem 3.0 of ../paper: S(T';(2T')^3) <= e^(-c T') for T' = 1012 x 2^k. By the exchange identity (B_PROOF section 2, (f)) p(n;2v,w') <= 2 p(n;v,w') + 2 S(n;2n,w')^(v/n) for v >= 2n, so m doublings of one side cost at most the factor 1.65 x 2^m as long as p <= 1/4 at the start of each side. Three sides: (1.65 x 2^m)^3 e^(-cT'), so T' = O(1+m) = O(J) is enough and costs O(log J). *All n.* One passing box of side L gives D_b(n) <= 30 x 2401 e^(-0.01095 n/(2L)) for n >= 2^10 L (../paper Lemma 3.1); for smaller n use D_b(n) <= 192 b n^4. This is the hypothesis of Corollary B with X(b) = 2L/0.01095. Last, (log 2 + eta)/(c_1 log 2) < (3/2)/c_1 is the same as eta < (1/2) log 2. QED

In 0.1 write "Weakest one-step statement we found" (it is shown to be sufficient, not necessary) and "with the limsup of the mean of eta below (1/2) log 2". In the "Sufficient local form" insert "normalised" before psi, and "discrete spectrum and a non-degenerate vacuum along the path".
In the first line of section 2 cite the corrected (Tr): "(Tr) of ../ladder, **Revision 1, item 3** (every b' in (1/3 - 0.172, b_K - 0.172] and T on the dyadic orbits)". The ladder withdrew the short form as not sufficient.

**R3. Section 1, "Extremal case" is false for 0 < h < 2.** If one plaquette carries h, the cross term lowers the smallest eigenvalue below 7 - h - sqrt(1+h^2): found 5.038 against 5.382 at h = 1/2, 4.276 against 4.586 at h = 1, 3.520 against 3.697 at h = 3/2; equal only at h = 0 and 2. For h = 1/2 and 1 one plaquette is not extremal either: 24 equal plaquettes give 4.691 and 4.068. Replace the sentence by:
> *Extremal case.* At h = 2 one plaquette with U_p = -1 carries the whole action; the smallest eigenvalue is then 7 - h - sqrt(1+h^2) = 2.764, and the search finds nothing lower. For h <= 1 the worst case found is the action spread evenly over all 24 plaquettes (4.07 at h = 1), through the cross term.

**R4. Section 5, row "Convexity itself".** 1/6 comes from the crude bound S'' >= -12. The lowest value found over all plaquettes is -9.798, which allows b < 0.204. Replace "rescues all configurations only for b < 1/6" by:
> rescues all configurations for b < 1/6 (PROVED: S'' >= -12), and not beyond about b = 0.204 (CHECKED: lowest eigenvalue found -9.80)

**R5. Header and 0.3: "controlled".** At b = 26 about 3 cells in 1000 have m(W) > 1/2, so every large box contains uncontrolled cells. Replace the last sentence of the header by:
> One of its three stages is controlled from b = 26 on, in the cells whose walls have m(W) <= 1/2 (about 99.7 per cent, CHECKED); for the other cells only the two-sided bounds of Theorem 3 hold.

In 0.3 write "for EVERY wall field with m(W) < 2" (otherwise the set {S <= 2} is empty or a null set).

**R6. Section 6, bold conclusion and 0.4.** No step that can be iterated is constructed, and section 5 says this one cannot be. Replace the bold sentence by:
> **An explicit step that can be iterated, with threshold near 50, would shorten the range from double exponential to a few hundred doublings; we do not have one. Even then the rest is not a finite computation that anyone can run.**

In "Iteration" replace "It can only raise the number 50" by "Its threshold is not estimated" (no argument is given). In "Cost" add: "This counts the function of stage 1 only; stages 2 and 3 and an iterated class of actions have more variables." The arithmetic is right: 193, 289, 10^58, 48 variables, 1.28 x 10^6 coefficients, 6.3 x 10^6 variables.

**R7. What "intrinsic" means (0.2 and section 5).** Add under the table:
> *Status of "Yes".* Volume factors: PROVED, but only for arguments that use nothing except a window per cell; they cannot give better than w |B_2|. Defects: that their density is positive at every b is trivial; the numbers are CHECKED, "8 to 12" is an ESTIMATE. Convexity: CHECKED. Thin-line decimation: ESTIMATE (free-field count). Large L: ESTIMATE. The entries "No" mean: not needed in stage 1.

In 0.2 replace "Intrinsic:" by "Apparently intrinsic (only the second item has a proof, for window arguments):" and "that no convexity argument sees" by "that the convexity used here does not see".

**R8. Comparison numbers (0.4).** All three are lower bounds or estimates of what the known flow needs at least; 50 is an optimistic value for one part of one step. No source is cited. Replace by:
> For comparison (../weak-end/CONSTANTS.md): the known flow needs a reference coupling of at least exp(exp(16)) as printed (DERIVED), 10^80 to 10^260 re-tuned (ESTIMATE), and 10^9 with every named loss removed (ESTIMATE). These numbers are not comparable with 26 or 50: they belong to a complete step that reproduces its class, ours to the log-concavity of the fibre in one step.

**R9. Windows (section 2, Consequence).** Replace "Theorem 4 below has w = 74 per coarse cell, Theorem 3 has 5.9" by:
> For large b Theorem 4 has w = 74 + b S_min(V)/N per coarse cell, Theorem 3 has 5.88 + b m(W) for b m(W) <= 10.5 (Corollary 2)

**R10. Small.** Section 1, Limits: U(1) has these theorems without the cross term **and without the Ricci term 2**, with exponents 1/2 for 3/2. Section 6, one shot: say that 14.5 = 6 cot(pi/8), six plaquettes per link times the largest eigenvalue of the ordered cross product (6 cot(pi/8) = 14.485).

## What was checked, step by step

1. **Proposition 1.** 2B_1 = (4n)^3 x 2n, 2B_2 = (4n)^4, 2|B_1| = |B_2| = 16 n^4; v cancels. The derivative formula has the right sign (E must be the same local function in both boxes, range below n).
2. **Cell structure.** Enumerated on 4^4, 2^4 and 2x4x6x2: 8, 24, 24, 8 links; 24, 48, 24 plaquettes; 6, 4, 1 cells of dimension 2, 3, 4; two links of class k (both at the centre) and two of class k-1; four distinct links per plaquette also at side 2; spokes of different cells distinct. For sides >= 4 the 48 wall links of a 4-cell are distinct, so the W_e are arbitrary.
3. **Hessian.** By hand, and against fourth-order differences with 2x2 matrices: 1.9e-8 over 60 cases, d = 2, 3, 4.
4. **Theorem 1.** Spectrum 0, (2d-2)^d, (2d)^(d-1); |A_i - A_j|^2 <= alpha because each value occurs twice; tr G^2 >= 1/3 gives sqrt(8h/3). Alternating minimisation (Y as lowest eigenvector, all 24 plaquettes optimal at fixed action), 15 pairs (d,h): no counterexample. At d = 4 the lowest values are 4.69, 4.07, 3.48, 2.76, 1.81, 0.84, 0.08, -0.11 at h = 0.5, 1, 1.5, 2, 3, 4, 4.8, 5. The zero is near 4.9, as stated.
5. **Theorem 2.** Q(z)/2 = S(U') - S(U) at critical points, to 7e-15; constants are in the kernel of the polar form because sum_j q_ji = a_i is real; 3/8 from tr G^2 >= 1/4. Smallest ratio to the bound 1.15. Connectedness: the minimum over a component is critical in both cases (below h, and equal to h); all such points lie on one orbit of SU(2). Correct.
6. **Corollary 1.** Correct. The full Hessian is not >= 0 (vertical-vertical entries are 0, mixed ones are not), but only gradients enter. For invariant u > 0 the Fisher information I of P_t u satisfies -I' = 2 int u Gamma_2(log u) + 2 int_boundary u II(grad log u, grad log u) with Gamma_2(phi) >= (Ric + b S'')(grad phi, grad phi). grad log u is horizontal everywhere and tangent at the boundary, so -I' >= 2K I and Ent(f^2) <= (2/K) E|grad f|^2. h is a regular value because m(W) < h and critical points in {S <= h} have S = m(W). Metric: |Y| is the angle, Ric = 2, and S'' is taken in the same metric, so K = 2 + b lambda. Suggested: add this formula to the proof.
7. **Theorem 3.** Tree weight n/E = 7/24, 5/12, 3/4; the terms in a cancel at kappa = (2d-2)b, also for c_e < 0; exponent and prefactor of the tail redone. For d = 2, Z_W is an exact character sum: both bounds hold for all holonomies, b = 0.3 to 100. Ball arithmetic: 0.003037, 0.003002, 0.009740, 4.592e-6, 0.002941, 0.003111, 0.000800 for the seven rows, all monotone beyond the stated b. With the exact zeta in place of g <= 1 the row b = 26 is 0.00258.
8. **Corollary 2, Theorem 4.** Widths 5.876 and 10.5(1 + log(b m/6)) from the optimal b_0; counts 7 + 20 + 18 = 45 = 60 - 15 (rank computed); width 73.97; a free link lies in 6 different plaquettes also at side 2.
9. **Free field.** Stage gaps 6, 4, 2 and one shot 0.7085 at 167 momenta, 150 of them random, so not an effect of the lane's grid. One spoke fixed: 0.8377. Mean of m(W) for 4-cells 7.49/b.

**Not checked:** the lattice simulation typical_mc (only against the Gaussian field: mean 0.288 against 0.292 at b = 26; P(m > 1/2) 0.0009 against 0.0031, 6 cells of 1920), the heat bath in cell_check, the value 0.1176, the proofs behind the quoted facts ([BH] Theorem 57, ../paper, ../two-cutoffs), the remark on Tomboulis, the 10/theta^2 rule.
