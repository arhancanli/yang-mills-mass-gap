# Referee report: the lattice side of the release (Purity, Growth, Rows, RowsData, OneBox, Wilson58, LargeBox, Ladder58)

23 December 2026, 07:49. Written by an AI referee who wrote none of the files. Line numbers are those of the release folder at that time.

## Verdict

**The Lean statements are right and say what the package needs.** No hypothesis is hidden, empty or impossible, and no statement in these eight files is true for a silly reason. The new file `LargeBox.lean` is correct: my own recursion, derived by hand from the trace formula, gives the rate 0.0955/L from P(L) = 0.058 on very large boxes, so 0.07/L is below what the method yields. It contradicts no family that I tried; there the true gap is at least 3.51/L. I found **1 ERROR** (a false sentence in the README, which claims too little) and **8 WORDING** points. None touches a theorem.

## 1. What the theorems say, read from the definitions

**Setting.** Sites are x in the product of {0,..,n_mu - 1}, mu = 0..3, periodic (YMFinal.lean:46-54). There is one group element per site and direction. U_p = U(x,mu) U(x+mu,nu) U(x+nu,mu)^-1 U(x,nu)^-1 (:61). The action is beta times the sum over all sites and the six pairs mu < nu of 1 - Re tr rho(U_p)/K, K the dimension of rho (:68). Z(n) is the integral of exp(-action) with one factor dU for each link (:74). So beta = 4/g^2 for SU(2) and beta = 2N/g^2 for SU(N) in the defining representation. The constant in the action cancels in P.

**Weights** (:87-93). For transverse sides w = (w0,w1,w2), x is a decreasing sequence of nonnegative numbers with finite sum and Z(T,w0,w1,w2) = sum over i >= 0 of x_i^T for every integer T >= 1. **Time is coordinate 0.** Such a sequence exists for every w (:183) and is unique (:175). So "for every x with IsTransferWeights" is neither empty nor ambiguous.

**Common assumptions.** G is a compact second countable topological group, dU a left invariant probability measure, rho a continuous homomorphism to U(K), beta >= 0. Put P(L) = 2 log Z(L,2L,2L,2L) - log Z(2L,2L,2L,2L): the time side is L in the first box and 2L in the second, and beta is the same in both and in the conclusion.

| Theorem | Assumption | Conclusion, for all integers w_j >= 2L |
|---|---|---|
| `gap_of_large_box_058` (LargeBox.lean:157) | L >= 10^6, P(L) <= 0.058 | x_i <= exp(-0.07/L) x_0 for every i >= 1 |
| `tail_of_large_box_058` (:170) | the same; T >= 25L and w_j <= 2T | the sum over i >= 1 of (x_i/x_0)^T converges and is <= exp(-0.07 T/L) |
| `gap_of_one_box_058` (Wilson58.lean:59) | L >= 20, P(L) <= 0.058 | x_i <= exp(-0.01/L) x_0 |
| `gap_of_one_box_058_17` (:68) | L >= 17, 0.058 | rate 0.001/L |
| `tail_of_one_box_058` (:78) | L >= 256, 0.058; T >= L, w_j <= 2T | the sum is <= exp(-0.01 T/L)/30 |
| `gap_of_one_box_055`, `_052`, `_049` (:89, :98, :107) | L >= 64, 4, 3 | rates 0.03/L, 0.01/L, 0.0075/L |
| `gap_of_box_two` (:117) | P(2) <= 0.04445 | rate 0.005 per lattice step (= 0.01/L), w_j >= 4 |
| `gap_of_one_box_030` (:125) | L >= 1, P(L) <= 0.030 | rate 0.03/L |
| `test_double_058` (:134) | L >= 256, P(L) <= 0.058 | P(2L) <= 0.058 |

`gap_of_transport_058` (Ladder58.lean:38): let kappa > 0, T0 >= 256, b0 = 1/(3311 T0^4). Assume that for all j >= 0 and b >= b0, if P(2^j T0; b') <= 0.058 for all b' in [0,b], then P(2^(j+1) T0; b') <= 0.058 for all b' in (b, b + kappa log 2]. Then for every b >= 0 the box T = 2^ceil(b/(kappa log 2)) T0 has T <= 2 T0 exp(b/kappa) and P(T;b) <= 0.058, and for w_j >= 2T, x_i <= exp(-(0.01/(2 T0)) exp(-b/kappa)) x_0.

The doc comments beside all these theorems agree with this, apart from the points in section 2. The sentences on x_i and on the sum in README.md:235 and the table rows README.md:259-260 are right.

## 2. Findings

1. **ERROR. README.md:166**, "In this package it is proved only for L = 1 and couplings from 0 to 1/8832, for the threshold 1/46". False: `boxNumber_small` (YMLadder.lean:76) proves the test with 1/46 for **every** L >= 1 and 0 <= beta <= 1/(8832 L^4), and `boxNumber_le` (:65) proves P(L) <= 192 beta L^4. The sentence also contradicts README.md:242 (at coupling 0 the test holds at every size). Replace by:
   > In this package it is proved only at tiny couplings: with the threshold 1/46 for 0 <= beta <= 1/(8832 L^4), for every L >= 1 (`boxNumber_small`).
2. **WORDING. README.md:235**, last sentence: "used once, with constants that work from L = 20 on, it gives the rate 0.01/L". The single use with fixed constants works from L = 256 on (OneBox.lean:138-142, D58 with L0 = 256). For 20 <= L < 256 tables of exact steps come first (OneBox.lean:216-243). And one use at L >= 10^6 already gives 0.0337/L, so the stages explain a factor 2 and not 7. Replace by:
   > used once, it gives 0.03/L on such large boxes. The rate 0.01/L from L = 20 on (`OneBox.lean`) has constants for L >= 256, and tables of exact steps for 20 <= L < 256.
3. **WORDING. LargeBox.lean:7-8**, the same point. Replace the first sentence by:
   > `one_box_058` has the rate `0.01/L`: it uses the closed form of `Growth.lean` once, with constants for `L ≥ 256`, and tables for smaller `L`. On a large box the closed form can be used several times:
4. **WORDING. LargeBox.lean:129, Growth.lean:208, OneBox.lean:14**: "the sum over all higher weights is at most ...". What is bounded is F.t n w, a sum of powers of ratios. Replace "the sum over all higher weights" by:
   > the sum over all higher weights of `(x i / x 0) ^ n`
   
   The same words are missing in LargeBox.lean:168 and Wilson58.lean:76 ("... of `(x i / x 0) ^ T`"). README.md:235 has it right.
5. **WORDING. YMFinal.lean:84-85**: "The operator is not named in Lean. On paper (`README.md`, section "The operator")". The README of this package has no such section, and the operator is in Lean here (ContinuumGap/Slab*.lean). Replace by:
   > The operator is not named in this file. For cubes, `ContinuumGap/Box.lean` compares the `x i` with the eigenvalues of the transfer operator. On paper: the nonzero `x i` are the nonzero eigenvalues, ...
6. **WORDING. README.md:263**: "if doubling a box extends the range of couplings where the test passes, there is a gap at every coupling". Too strong: the extensions could shrink and add up to a finite range. The Lean hypothesis asks for a fixed amount kappa log 2. Replace by:
   > if each doubling of the box extends the range of couplings where the test passes by at least one fixed amount, there is a gap at every coupling
7. **WORDING. Ladder58.lean:22-23**: the condition `b0 ≤ b` of the definition (:25) is not mentioned. Without it the hypothesis would be stronger. Replace "if the box `2^j T0` passes on all of `[0, b]`" by:
   > for every `b ≥ b0`, if the box `2^j T0` passes on all of `[0, b]`
8. **WORDING. Growth.lean:12-13**: "the constants only have to satisfy the two inequalities in `Data`". `Data` has five conditions (:87-92), and `closed` needs `ζ ≤ m s0 + 3C` too (:177). Replace by:
   > the constants have to satisfy the conditions in `Data` and `ζ ≤ m s0 + 3C`
9. **WORDING. Purity.lean:18-19**: `grow` also needs r < 1 and 2 r^(2/s) <= s (1 - r^(2/s)) (:363-364). Add at the end of line 19:
   > , if `r < 1` and `2 r^(2/s) ≤ s (1 - r^(2/s))`
10. **REMARK. OneBox.lean:15-26**: the table does not give the time s0 from which the bound on the sum holds. It is L in the rows `_058_large` and `055`, 64 in `one_box_two`, and L + 300 in the others. Add a column.
11. **REMARK. README.md:235**, "The transfer matrix ... has weights". In Lean the x_i are defined by the formula Z = sum x_i^T. Add: "In Lean this formula defines the x_i (`IsTransferWeights`)." README.md:10, "on all larger boxes": exact is "on all boxes with transverse sides at least 2L".
12. **REMARK. Ladder58.lean:13**: YMLadder.lean:24-26 says that for some groups and some kappa the transport hypothesis is false. The same warning belongs here. YMLadder.lean:25 cites `LADDER.md`, which is not in the package.
13. **REMARK.** Rows.lean:105 does not say that p_i is a lower bound for r_i^(2/s). RowsData.lean:3 should say `scripts/gen_rows.py`; the README does not list that script.
14. **REMARK.** L >= 10^6 is far more than needed. By the recursion the rate 0.07/L is reached somewhere between L = 28 (0.053/L) and L = 64 (0.078/L). Harmless, since L tends to infinity in the use.

## 3. The rate 0.07/L

**My derivation.** r_s is the ratio of a two-level system with the same purity, valid for all w in [2L,2s]^3. Replace one side 2s by m <= 2s+2 and put v = m/2s. Reading Z(s;m,w') with m as time gives log Z(s;m,w') <= v log Z(s;2s,w'), because power sums are monotone. The same exchange in Z(2s;m,w') gives a time m on the old section, so the leading weight cancels. This yields phi(r') = (1+1/s) phi(r) + r^2 (1/s + 1 - r^(2/s)), exactly the condition in Growth.lean:26-28. Three sides, then z = -log r is multiplied by (s+1)/s.

**Results** (`recursion.c`, `stages.py`; floating point, 40 digits for the stages):

| from P(L) = 0.058 | rate times L |
|---|---|
| recursion, L = 10^6 | **0.0955** (0.0960 with SYLforge's sharper step) |
| recursion, L = 256 / 64 / 28 / 20 / 17 | 0.091 / 0.078 / 0.053 / 0.030 / 0.0105 |
| recursion, L = 16 | fails: r grows |
| closed form used once, L to infinity | 0.0337 |
| the seven stages, best possible last value | 0.0704 (Lean: 0.07) |
| arbitrarily many stages | 0.0933 |

- All conditions of the seven stages hold; some are equalities by design.
- 0.07 is neither too good nor wasteful for this method. The method ends at P = 0.0594.
- The other rows are safe too: the recursion gives 0.061/L for 0.030 at L = 1 (proved 0.03), at least 0.65/L for L = 2 to 6 and L = 10, 0.0192/L for 0.04445 at L = 2 (proved 0.01), 0.075/L, 0.053/L and 0.206/L for 0.049 at L = 3, 0.052 at L = 4 and 0.055 at L = 64.

**No contradiction** (`families.py`):
- *Two levels, 1 and q.* The family Z = 1 + eps^(n0 n1 n2 n3) satisfies all axioms (`exF 1`, YMThreshold.lean:451). P(L) = 0.058 means q^L = 0.02988, so the gap on (2L)^3 is **3.5104/L**, and it is larger on larger boxes.
- *Free massive lattice scalar* at P(L) = 0.058: gap 5.85/L at L = 20 and 5.81/L at L = 40. The sum over higher weights was at most 3 per cent of the proved bound in every shape tried.
- *Massless fields* must fail the test, or the theorem would be false. They do: P is about 0.98 for one massless scalar without its zero mode and 1.97 for two photon polarisations (L = 24). So a massless phase is no counterexample. For SU(2) at fixed L and large beta I made no calculation.

## 4. Are the hypotheses satisfiable, and is anything true for a silly reason?

- **Satisfiable, with a gauge field.** `Check.lean` proves for SU(2), beta = 10^-28, L = 10^6 that the test holds (R1), and gets the conclusion on the box with sides 2000001, 3000017, 99999989 (R2). It compiles with the three standard axioms. This is a trivial region of coupling; it only shows that the statement is not empty.
- **Not close to sharp.** I know no family with P(L) <= 0.058 and a gap near 0.07/L. The smallest that I found is 3.51/L, a factor 50 above. The best constant for the threshold 0.058 lies between 0.07 and 3.5104.
- **Checked, no problem found.** Division: all rates are real divisions, and L >= 1 always. Fin 3 is not empty. log 0: Z > 0 for beta >= 0 (YMFinal.lean:165). x_0 > 0 (`first_weight_pos`). Sums: the tail theorems also state convergence, and the abstract F.t is used only at times >= 1 and sides >= 1, where it converges. `Inv` is empty for s < L, but every use has s >= L. beta = 0: Z = 1, P = 0, weights (1,0,0,...), a true case. SU(0), SU(1) and K = 0 are trivial true cases of `gap_SU_058`.

## 5. The condition on the transverse sides

It is what is proved: `∀ j, 2 * L ≤ w j`, for any integers, not only multiples (LargeBox.lean:160, Wilson58.lean:62). `Inv` runs over all integer w in [2L,2s]^3, and one step reaches 2s+1 and 2s+2 (Growth.lean:58-81). When a side and time are exchanged, a side s < 2L may appear. There only the monotonicity of power sums is used (`norm_mono`, Purity.lean:303), never the test, so this is correct. For the gap, the time n = 25L + w0 + w1 + w2 meets w_j <= 2n, and the n-th root is taken on one fixed box (LargeBox.lean:71-85). `Gap58.lean:210-230` uses it correctly: w_j = T = R_j n_N, R_j >= 25 R0, n_N >= 10^6.

The condition cannot be dropped: in the two-level family the gap on a cube of side below 0.54 L is smaller than 0.07/L.

## 6. Does the README claim more than the lattice theorems?

Only in finding 6 (the ladder files). Finding 1 claims too little. The rest that I read on the lattice part is covered by the Lean statements.

## 7. Not checked

- The ContinuumGap folder, except Gap58.lean:205-230 and the comparison lemmas in Box.lean:355-385.
- The proofs of existence of the weights and of the symmetry of Z (Wilson.lean, Trace.lean, Fock.lean, Lattice.lean, Reorder.lean). I read their statements in YMFinal.lean only.
- The numbers of RowsData.lean one by one. Lean checks them; I compared only the resulting rates with my recursion.
- The credits, the attribution to SYLforge, and the remarks on the transport hypothesis in YMLadder.lean:24-26.
- Whether the test holds at any coupling that matters. It is open.
- My programs use floating point; they are a comparison, not a proof.

## Files

`recursion.c`, `run_recursion.sh`, `recursion.log` (1 to 3 minutes); `stages.py`, `stages.log`; `families.py`, `families.log`; `Check.lean` (compile in the built package with `lake env lean -j1`).
