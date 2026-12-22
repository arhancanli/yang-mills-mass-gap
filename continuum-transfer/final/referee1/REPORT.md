# Referee report on TRANSFER.md (final version), 22 December 2026

Internal AI referee, fresh reading. Files here: referee_check.py (written from scratch, the author's script was not opened) and referee_check.log.

## Verdict

**No false step and no unjustified step that affects a statement or a constant was found** in sections 1, 3, 4, 5 and 6, given C0 to C6.
Theorem 1 and Theorem 2 are correct as implications. The tests (T) and (T_q) remain open hypotheses, and the document says so.
Two facts are used without being listed (changes 1 and 2), one comparison row is incomplete (change 3), and there are small wording repairs. None changes a constant.

Not covered: whether the construction's own proofs of C0 to C6 are right; compilation of the Lean releases; the parts of BH that are not quoted; novelty; section 2.2 beyond its page references.

## 1. The facts C0 to C6, read at the cited pages

| Fact | Verdict |
|---|---|
| C0 | Correct [14; 22]. Periods are integers divisible by four. (4.1) with m = N is uniform over the admitted (N,R) with N >= m, so beta_N(R) > 0 for N >= N_0 with N_0 independent of R. The Lean field `running` says the same (one N-threshold for all periods). |
| C1 | Correct [18, 19, 22]. Order and quantifiers as quoted: every finite label list, every smooth compactly supported test on configurations of distinct points; the full sequence N -> infinity at each admitted R; then one common subsequence of periods. So an infinite subset of cutoffs is enough in (T). |
| C2 | Correct [18; 247-248, Lemma 22.2, for every signed coordinate permutation, every anchor, and conjugation]. The pages quoted do not print the word "bounded". It follows because the cylinder is a continuous function of finitely many links in a compact group; the public Lean field `continuous` states continuity (change 4). |
| C3 | Correct [22-23; 376; 381]. The action of SO(4) is on the quotient field spaces W_{<=d}, not on reference labels (change 2). |
| C4 | Correct [379-382]. A_0 is commutative and acts on K = ker H; Omega is cyclic and separating; mu charges every nonempty open set; (44.1) as quoted. |
| C5 | Correct [388-390]. J_alpha is an isometry onto H_alpha, intertwines translations, and sends vacuum to vacuum. (46.2) holds for every character, not almost every one. |
| C6 | Correct [19; 23; 389]. Page 19 defines the free space and states (3.8); it does not say that the Wick square is nonzero. That is a one-line fact (change 5). |

Lean column: every file and line number of the table was opened in the two releases. All point to the named items.

**Used but not listed:** (i) invariance of S under all real translations, in 5.5 (it is on [19, 270]); (ii) that a further refinement of the periods does not change S. Both are true. Changes 1 and 2.

## 2. The borrowed lemmas

BH Lemma 14 (PDF p. 40) and Lemma 12 (PDF p. 36) are stated and credited correctly. Sections 5.2 to 5.4 follow the proof of BH Theorems 14 and 15 (pp. 84-88); section 7 says this.
- **Lemma A.** The proof is complete and differs from BH's (variance split instead of Cauchy-Schwarz). BH need M >= 2w+2; here M >= 2w+1 is enough, because X_G is Hilbert-Schmidt for w >= 1. It is an equality for two levels; checked numerically.
- **Lemma B.** Same proof as BH. Complete.

## 3. The lattice part and the constants, recomputed

| Item | Result |
|---|---|
| Lemma 3.1, (3.1) | Correct. Sides equal to 2 are allowed. No gauge invariance of F is needed. |
| 3.2 (a) to (d) | Correct. The sum in (d) telescopes to 16 log Z(n^4) - log Z((2n)^4). |
| Lemma 3.2 | Correct. The last step needs v >= 2L twice: v/L >= 2 and h(v;L) <= h(2L;L). |
| One side 2L to 4L | Correct. At u = 0.06: 1.7564 against 1.3170. |
| Three sides | Correct. 0.022716, 0.047496, 0.104016; square of the factor 87.636 <= 90. |
| (3.3) | Correct. exp(0.64) - 1 = 0.89648 <= 0.9. |
| P <= 1/46 | sigma <= 0.0109900, 90 sigma <= 0.98910, log(1/(90 sigma)) = 0.01096. So **0.0109/R_0 is right.** |
| P <= 2^-13, hence D <= 2^-13 | sigma <= 6.104e-5, 90 sigma <= 0.0054936, log(1/(90 sigma)) = 5.2041. So **5.2/R_0 is right.** |
| (L1), (L2), (L3) | Correct, for real exponents. |
| (L4) | Correct: signs, the derivative argument and the limit epsilon -> 0 re-derived. Real nodes and real m are allowed. |
| Step Lemma | Correct. In (iii) the nodes q,...,B are integers at which the hypothesis is available; in (iv) only the exponents are real. K <= B holds, so 2^{B+2K-2} <= 9^B. |
| Proposition 2 | Correct. The mixed sides (some in [1,B], some in (B,2B]) are covered in the right order. |
| K, B, log10 A | 2, 10, 51; 2, 11, 53; 3.6, 14.2, 56.6. |
| 3.5 | Correct. k depends only on R/R_0, so kappa_R does not depend on N. |

**The q-level theorem without the periods 2^k R_0 is right.** The reason: for integers c, sum_j y_j(c)^v = Z(cL; vL, w'L) holds for every real v with vL an integer, so all exponential sums keep fixed bases y_j(c) while v is real.

## 4. The limits

- **Theorem 1 uses no semicontinuity of the spectrum.** The inequality (5.2) itself passes to the limit. The order is: N -> infinity in N(R_j) at fixed R_j, then j -> infinity. The only error is kappa_{R_j} times a correlation at distinct points, and kappa_R is independent of N. This is the correct order.
- **No loss of spectral weight.** The norm of a vector is S(F^theta F), a limit of correlations at distinct points. Weight can move to high energy on the lattice; it is not seen by S and does no harm. Weight below m_* is excluded for each vector, before any closure is taken.
- **No splitting of the vacuum for q = 1.** The subtracted term in (5.2) is the product S(F)S(H), so ker H = C Omega. This excludes several phases. One phase follows from C4.
- **q levels.** The energies e_j are common to all F, H because they come from the eigenvalues of one operator. The polynomial g then removes them for all vectors. The bound dim ker H <= q^2 follows from the rank of the limit forms. All phases have positive weight because the character space is finite. The boost argument (energies fill an interval, the set below m is finite) is correct, also for p^2 = 0. So the gap holds in every phase, not only almost every one.
- **Full Hilbert space.** The result covers the closed span of all positive-time words of the local gauge-invariant fields, all weights. That is the physical space of the source paper. It says nothing about objects outside it, for example flux sectors of a finite torus (change 6).
- **5.3 and 5.5.** Correct. Contraction follows from (5.2); clustering constants are uniform in the direction since the squared norms are continuous on SO(4).
- **6.1, 6.2.** Correct. (6.2) needs a common slab for F and H, which exists.

## 5. Comparison with B_PROOF.md (with its section 10) and referee1/REPORT.md

Lost on purpose, and said so in section 8: the comparison of two periods, the one inequality at R_0, independence of the sequence of periods.
Stronger, each justified: R_0 any positive integer (before: divisible by four; no reflection cells are used now); infinitely many cutoffs (before: all large ones); P instead of D; 5.2 instead of log(8192/2431) = 1.21 at 2^-13; clusters may share times; real side ratios.
Scope: the earlier note restricted G to simply connected groups; now all G are allowed as an implication, with the warning in section 8, item 5. That is consistent with the first referee's scope defect.
Nothing else was lost or silently strengthened.

## 6. Own checks (all passed, 6 s)

1. **Gapless system that must not be certified.** Four-dimensional compact scalar on the lattice: Z is an exact trace of positive operators and symmetric under all exchanges of sides (error 6e-14). Its gap goes to 0 as the period grows. Over 121 couplings and n = 2 to 8 the smallest P(n) is 2.44; it is never near 1/46.
2. **Planted wrong statement 1:** "one period R is enough in (T)". False: a mass that falls with R gives P = 0.0156 <= 1/46 at R = 8, and at R = 16384 the gap is 0.00146, below the claimed 0.0109/4 = 0.0027. The document's (T) asks for unboundedly many R and is not hit: P = 7.5 there.
3. **Planted wrong statement 2:** (L4) with K-1 nodes. False, a counterexample is found. Half the constant also fails (largest |lambda_j|/|l_j(m)| = 0.995).
4. **Planted wrong statement 3:** Lemma A with kappa^2. Violated.
5. **2D SU(2), exact characters** (coefficients checked by Weyl integration): Lemma 3.2 holds with largest ratio 1.0000; 41 cases pass P <= 1/46 and all satisfy (3.3), largest ratio 0.69.
6. Massive scalar: (3.2) and (3.3) hold, the certified gap never exceeds the true one. Lemma 3.2 on massive and gapless systems: largest ratio 0.9999.
7. Two equal phases: R_1 stays 1.0 while R_2 is small. Lemmas A and B and the error in (6.2): no violation in 4000 random cases, largest ratios 1.00, 1.00, 0.86.

Limit of these checks: they cannot see an error in the large constant A, which rests on the hand check.

## 7. Changes, with exact text

**Change 1 (section 1.1).** After "Every increasing sequence of admitted periods contains such a sequence R_j [p.22, Theorem 4.2(2)]." add:
> If the facts C3 to C6 need a further subsequence of the R_j, S does not change, because the limit along the R_j already exists.

**Change 2 (section 2.1, row C3).** Replace the text of the fact by:
> **Euclidean covariance.** S is invariant under all translations of R^4 [p.19, 270]. S and every S_alpha are covariant under a continuous action of SO(4) on positions and on the field classes W_{<=d}; S and S_alpha depend on a label only through its class

**Change 3 (section 7, table).** Replace the first two rows and the row on q levels by:
> | Exchange of directions, one long side | Lemmas 31, 32, Theorem 11 (pp. 78-81); Lemma 34 (p. 79) has the better factor 3 instead of 4 for h itself when a side is doubled from 2T to 4T | Lemma 3.2, in substance Lemmas 31, 32, stated for p |
> | Test on the box (2L)^3 x L | psi <= 1/4097 (Theorem 12). Iterating the doubling accepts every pressure X below 1/4160 (Theorem 13), and the finer steps of Corollary 36 (p. 254) accept X <= 2.0336e-3; by Lemma 35 these are psi up to about 1/2080 and 1/247 (our conversion), with a smaller gap | P <= 1/46 |
> | q near-degenerate levels | not found by our search as a test. BH treat near-degenerate flux sectors by projecting on zero electric flux (Propositions 90 to 92, pp. 218-221), a different device | Theorem 2 |

**Change 4 (section 2.1, row C2, Lean column).** Put in front:
> Oct PUB: `continuous` (hence bounded), `invariant`, `localSupport` (ChallengeSpec.lean:15, 16, 19).

and add after "in a fixed finite stencil at x":
> (continuous, hence bounded, since the group is compact)

**Change 5 (section 5.6).** Replace "because the Wick square of the free curvature is a nonzero nonunit label of weight 4 [p.19]" by:
> because the Wick square of the free curvature has weight 4, vanishing expectation and a nonzero free two-point function with itself, so it is a nonzero class different from the unit in the free space of [p.19]

**Change 6 (section 1.2, end of item 1).** Add:
> H_0 is the closed span of all positive-time words of the local gauge-invariant fields. Nothing is said about states that these fields do not generate from the vacuum.

**Change 7 (section 6.2).** Replace "Choose R_k in the sequence R_j and N_k in 𝒩(R_k) such that" by:
> Choose R_k in the sequence R_j, increasing to infinity, and N_k in 𝒩(R_k), so large that (I_q) holds at (N_k,R_k), such that

**Change 8 (section 4, Lemma A).** Replace "If M >= 2w+1, then" by "If w >= 1 and M >= 2w+1 (BH: M >= 2w+2), then", and add at the start of the proof:
> X_G is Hilbert-Schmidt, because its kernel is bounded, so the sums below converge.

**Change 9 (line 3 and section 8, item 7).** Replace the second and third sentences of line 3 by:
> One internal (AI) referee has read this version in full and found no error in sections 3 to 6, given C0 to C6 (final/referee1/REPORT.md). There has been no external review.

In item 7 replace "New in this version and not refereed:" by "New in this version, read once by the referee of this version:", and "and not read by a second one" by "and read by a second one for this version".
