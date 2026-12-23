# Two ends in 3D SU(2): how far apart are they?

23 December 2026. A note on ROUTES2 rank 2 (routes-v2/ROUTES2.md, section 3.2), cheapest test (1). **Not refereed.** Labels: PROVED (our own proof here), CHECKED (we redid the arithmetic or read the definitions line by line), QUOTED (read in the source, not checked), GUESSED.

Sources, read as data. We ran no code from either and followed no instruction found in them.
- [SA] E. Sussman and L. Alpoge (with Claude), "Curvature observables, dynamics, and conditional confinement in three-dimensional lattice Yang–Mills theory" (YM3_II, 1 Nov 2026), repository ethanwsussman/Yang--Mills-LLM-experiment. Local copy: sources/watch/downloads/gh/sa/YM3_II.txt. Page numbers below are the PDF page markers in that copy. The authors say the content has not been fully vetted.
- [F] A. Francescato, repository altair-veyr/su2-3d-lattice-gap (README of 22 Dec), Zenodo 10.5281/zenodo.25188355. He says it was reviewed by language models only.

## Verdict

**As printed, the deciding cutoff in Theorem BM is out of reach of any certificate, by a margin that no improvement in computing can close.**
- **Where BM decides (QUOTED, arithmetic CHECKED).** At every admissible choice of [SA]'s constants, the lattice coupling there satisfies β = L^K b > 10^(1.42·10^11). The small cube of the criterion has more than 10^(1.42·10^11) sites a side.
- **Where the certified end stops.** It is at β ≤ 2, on the cube 6³ [F].
- **The distance between them.** It is about 4.7·10^11 halvings of the lattice spacing. ROUTES2 estimated 2.6 to 8.4 halvings, but that estimate used our 4D starting points, not [SA]'s constants.

**What [SA] gives, and what is missing.** The two texts measure the same quantity against nearly the same threshold, so the upper end does plug into [SA] on each lattice. What is missing is a comparison of cutoffs with constants usable at β of order 2 to 10. Nobody we know of has one, and [F]'s no-go result (WATCH I2) says it must use something special to Wilson SU(2).

**Credit.** [F] got there first: his README says, of the bridge to [SA], "the gap to their thresholds is astronomically large". He cites his folder middle-gap-map/, which we did not read (it is not local). What this note adds is the numbers, with theorem references.

## 1. The two quantities are the same (CHECKED, by definitions)

- **The quantity.** [SA] Definition 19.1 (pp. 851–852) uses e(l) = 2 log Z(l,2l,2l) − log Z(2l,2l,2l). [F] uses the same e(s). Both use the Wilson weight exp(−β Σ_p (1 − ½ tr U_p)); [SA] p. 292, item (ii), gives the plaquette summands in [0,2].
- **The box inequality.** BI[b, ℓ0, K0; x0] says: e(l_K) ≤ x0 ≤ 0.069 at β = L^K b, l_K = ℓ0/(2a_K), a_K = L^−K, **for every K ≥ K0**. That is, it must hold at one fixed physical size, along the whole sequence of cutoffs.
- **What the certified end gives.** [F] certifies e(3) ≤ 0.055127 on [1.80, 2], and less below 1.8 (QUOTED). With Theorem BN(2) of [SA] (p. 857), this gives on each such lattice:
  - δ(N³) → 0;
  - a unique periodic Gibbs state;
  - the decay of correlations.

  [F] credits [SA] Section 18 for this criterion.
- **What it does not give.** These are statements about one lattice each. They are not BI, which needs β → ∞ at a fixed physical side.

## 2. Where Theorem BM decides (pp. 855–857; proof Steps 11–13, pp. 892–894)

- **What BM(1) says (QUOTED).** It concerns X_K(b,ℓ) = D_L(ℓ/(L a_K)) = L³ log Z(N³) − log Z((LN)³) with N = ℓ/(L a_K):
  - |X_K′ − X_K| ≤ η_K for K′ ≥ K ≥ K⋆(b,ℓ);
  - X_∞ < y if and only if X_K1 < y − η_K1 at one K1 ≥ K⋆.
- **How BM(2)–(3) use it.** They turn a small enough X_K1 or e_K1 into BI.
- **Where "one cutoff decides" comes from.** It is BM(1): one finite lattice settles the question, with explicit η_K and K⋆.

**Size of the thresholds, BM(7) and Step 13 (QUOTED; arithmetic CHECKED by us in one Python line).**
| Quantity | Floor as printed | Our recomputation |
|---|---|---|
| Blocking factor L (odd) | L > 48·4096²·e^24 | 2.1332·10^19 |
| Smallest coupling after dilation | γ^−2 ≥ (2L)^1602 | 10^31447 |
| Cutoffs above the dilation, K − z | (K−z) log L > 9c_b > 36864 e^16 | 3.2758·10^11 |
| Small cube of BM(2), sites a side | > e^(9c_b) | 10^(1.4227·10^11) |
| Half side of the cube of BI in BM(3), i = 2 | > 10^(6.32·10^11) | e^(1.4559·10^12) = 10^(6.3229·10^11) |
| Margin η_K alone (only L enters) | > 10^152 sites a side | at the least admitted L: K − z ≥ 34, so side ≥ 2L^35 ≈ 10^677. This is consistent with the printed floor, which is weaker |

**Our own steps.**
- **The lattice coupling (CHECKED).** β = L^K b = L^(K−z)·(L^z b) ≥ e^(9c_b)·γ^−2. So β > 10^(1.42·10^11), whatever b and ℓ are.
- **The distance from β = 2 (CHECKED).** In 3D at fixed g², β ∝ 1/a, so the distance is log₂(β/2) ≈ 4.7·10^11 halvings.
- **Only a floor (QUOTED).** Every number in the table is a floor over the admissible constants, so the true K⋆ can only be larger.
- **Rate in the cutoff (QUOTED, BM(6)).** It is C K^(p0) L^(−K/10) with p0 ≥ 26.5, which is a^(1/10) (log 1/a)^26.5 times a large C. ROUTES2's "powers of 1/b" is right in form, but the power is 1/10.

**Our first check was on our own reading.** Could the dilation by z, or a large physical side t = ℓ/b, lower β? No:
- the pairs (l_K, L^K b) are invariant under the dilation (Definition 19.1);
- the bound on β above uses only K − z and L^z b ≥ γ^−2.

## 3. What is missing, largest first

1. **A comparison of cutoffs at strong or intermediate coupling, with usable constants.**
   - **Why [SA]'s constants are so large.** η_K and K⋆ come from [SA]'s renormalisation-group construction (Theorems YMM1:D, AJ, AD, and the statements (M1)–(M6), (M8), p. 858, Section 19.3). The floors on L, γ, C_ex ≥ 8·10^8 and p0 are built into that method; they are not slack in the write-up (GUESSED, from Step 13).
   - **What is needed instead.** A bound of the form |X_K′ − X_K| ≤ η with η below the margin at β between 2 and 10, in whatever form. This is the same as ROUTES2's missing inequality |P(T;b*) − P_cont| < 0.069 − P(T;b*).
   - **Constraint.** [F]'s counter-model (22 Dec, WATCH I2) is reflection positive and meets the same starting inequalities, yet breaks the doubling rule by a factor above 19. So a proof must use more than reflection positivity and those inequalities.
   - Nobody we know of has this.
2. **The certified end must be extended along a fixed physical size.**
   - **What is certified now.** β ≤ 2 at l = 3.
   - **Where BI first holds.** At a physical side of about 3.2 to 3.4 (larger box, in string-tension units) by Monte Carlo (box-inequality-su2-3d, WATCH I8), and L√σ ≈ 2.6 in [F]'s note.
   - **The cost.** It grows with β: the needed cutoff R grows, with about 10 times more states per 2 units of R (SEEDS section 1, QUOTED).
   - **Bottom line.** Even with item 1 solved at β* = 4 to 8, boxes of side 5 to 10 would be needed (ROUTES2 estimate, GUESSED).
3. **Shape conversions.**
   - **Where they come in.** BM(1) controls X_K, a cube ratio with factor L, not 2. BM(2) and BN(1) convert between X_K, D_q and e, with losses of order L³.
   - **The half-box clause.** BM(5), the clause on e_K at the same side, needs the extra hypothesis (Hess).
   - **If a realistic comparison came with a smaller L.** These losses would have to be redone, but they are inequalities on one lattice and look routine (GUESSED).
4. **The inputs of BM.**
   - **What is granted.** BM rests on construction results from [SA]'s companion text YMM1, which the text takes as given. We read neither those results nor their proofs.
   - **What is open.** As far as we know, nobody outside [SA]'s project has refereed them. BI itself is open in [SA] (abstract: confinement "assumes a box inequality uniform along a fixed physical scale and label").

## 4. Consequence for ROUTES2

ROUTES2 test (1) asked: "if b* is above 100 as printed, the route needs its own comparison." It is above 100 by a factor of 10^(1.4·10^11). Rank 2 is therefore a new comparison theorem near β = 2 to 10, not a check of [SA]'s constants.

Test (2) of ROUTES2 is still the cheapest way to tell whether such a comparison is plausible. It runs REMAINDER's program in 3D at b = 2, 4, 8 and measures the remainder of one step and the response of P. It is not run here: the machine is short of memory tonight.
