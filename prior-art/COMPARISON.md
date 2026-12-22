# Comparison with Bhattacharjee, Bhattacharya, Lockwood, Romanov, Sessford, Singha Roy

Their work: "Proof of the Yang-Mills Mass Gap from a Finite-Volume Bound", preprints.org 202611.1282 v4, 8 December 2026, 448 pages, not peer reviewed. Below: **BH**.
Our work: this repository, 22 December 2026, written before we could read BH, each main proof with one internal (AI) referee. BH is earlier. Where it contains a statement in substance, the priority is theirs.

Page numbers are PDF pages (PDF page n carries the printed number n-1).
**What was read.** Statements and proofs: pp. 1-40, 73-90, 152-157, 192-198, 216-221, 226-229, 236-256, 259-263, 275-279, 286-288, 293-294, 302-307, 420-430. Everything else: statement list and keyword search only. The proofs in Sections 9, 10, 14-17, 19 and Appendices P, Q were **not** checked.
Marks: PROVED = proof written here, not refereed. CHECKED = floating point. QUOTED = from another source. MODEL = physical argument.

**In one paragraph.** Both works reduce the gap to the same open statement: a box of fixed physical size is almost pure at weak coupling. BH states this openly: its two inputs are listed as assumed (Table 2, pp. 11-17; Section 27.2, p. 303).
The one-box test, its passage to the continuum, the zero-free route and even the 45 degree limit are in BH. Not in BH: the weaker q-level test, convergence of the box number and the single inequality, the 3/2 margin in the exponent, uniqueness across periods, the compactified continuum gap,
and the constraints from theta = pi, patterned couplings and positive loops. No contradiction was found.

Dictionary: BH psi_T = 2 log Z((2T)^3 x T) - log Z((2T)^4) is our P(T). BH X(T) = log(1+t), t = our t(T;(2T)^3). X <= psi <= 2X. beta_W = our b = 4/g^2 for SU(2).

## 1. Result by result

| Ours | BH | Verdict |
|---|---|---|
| One-box test: one box passes, then a gap on all larger boxes at the same coupling (threshold 1/4096 for D) | Lemma 35 (p. 80), Theorems 11, 12 (pp. 80-81): psi_T <= 1/4097 gives gap log(63/32)/T. Same mechanism: positivity and exchange of directions | **Same.** BH first |
| Threshold P <= 1/46 on (2L)^3 x L | Printed: 1/4097. Its fractional steps (Cor. 7, p. 82) as used in Cor. 36 (p. 254) accept X <= 0.00203, which with Lemma 35 is psi <= about 1/247; the same method ends near 1/204 (CHECKED) | **Ours stronger on this box** (factor 4 to 5 over what BH's tools give) |
| No threshold can exceed log 2 (two equal vacua) | Same limit, Remark 36 (p. 294). And on WIDE cubes (RT)^3 x T every fixed psi < log 2 suffices, R depending on the margin (Theorem 67, p. 293; R = 24: psi <= 0.555) | **BH stronger on wide boxes** |
| A family without a uniform gap has P > 1/46 at every size; P(2R) <= 128 P(R) | Zero-one law, Theorem 13 (p. 83); X(2T) <= 64 X(T), (35) (p. 82), which gives the same 128 | **Same in substance**; constants differ |
| Weaker test (T_q), at most q low levels; mixture of at most q^2 phases, each gapped | Nothing found | **Not in BH** |
| Passage to the continuum (Theorem 2) | Theorem 14 (p. 84). Theorem 15 (p. 87): every compact simple group, only the bare limit along subsequences is assumed | **Same; BH more general in its input.** Ours uses estimates of the 15 Nov construction for unbounded fields; BH does not need them (section 3.5) |
| Other groups through the universal cover | Datum implies gap for every compact simple group directly (Prop. 29, p. 77; Theorem 43, p. 194). Lattice push-forward along a covering: Prop. 57 (p. 152). Quotient groups left open (p. 306) | **Partly.** The criterion for all groups is BH's; the statement that a theory for the cover answers the Jaffe-Witten text for G is not in BH |
| Two periods compared; the box number converges; **one** inequality (*) at one R_0 | BH asks the datum for every large period and every large N (p. 76), or (P) and (ED) for every coupling (pp. 246-249). It names the continuum limit of the box pressure as a hypothesis (p. 248) | **Not in BH** (ours relative to the 15 Nov construction) |
| Uniqueness: the limit does not depend on the sequence of periods (q = 1) | Unique vacuum and equality of the phases of a given limit (Theorems 14, 15). Independence of the sequence is not claimed; p. 31 calls it something a construction need not provide | **Not in BH** |
| Two cutoffs: a lattice length bound exp(sigma b), sigma < 4.03 at one large b is enough (true value 2.69) | All forms along the tuning ask for the one- or two-loop rate up to a bounded factor (Def. 21, p. 241; Cor. 31, p. 249; Cor. 35, p. 253) | **Not in BH** |
| Continuum gap on R^2 x (small twisted torus), uniform in the cutoff | Not in BH; pp. 3 and 154 cite T. Misumi, arXiv:2612.00849 (1 Dec 2026), for a fixed number of sites | **Not in BH** |
| Lattice gap at a fixed twisted torus x Z^2, large b (CORE, Theorem T) | Cited from Misumi, whose abstract (read) states a gap, clustering, an area law and a glueball bound state | **Not new**: Misumi is earlier and says more |
| Patterned couplings 0 and b fail the test (CORE, Theorem A) | Nothing found. BH's filters are Z_2, finite subgroups and hidden factors (Prop. 79, p. 200; Prop. 83, p. 203; Theorem 47, p. 210) | **Not in BH.** BH's finite-subgroup and hidden-factor filters are not in ours |
| Positive loops do not exclude a Higgs phase | Nothing found | **Not in BH** |
| theta = pi: D >= 1.15 at every even size; odd charge has probability >= 0.34 in a passing box | Only the discrete theta parameter of SU(N)/Z_N appears (p. 218) | **Not in BH** |
| The test forces every flux ratio to 1; flux ratios near 1 do not force the test | Lemma 76 (p. 154); Cor. 28, 29 (pp. 211-212), by another example | **Same** |
| Perturbation theory at a fixed box cannot give the test | p. 153 (a), Prop. 106 (p. 244), by the free field; ours by theta = pi | **Same conclusion, different reason** |
| Zero-free region implies the test (Lemma Z) | Theorem 37 (p. 183), Prop. 74 (p. 193: critical half-width 11/(6 pi) = 0.584), Theorem 39 (p. 189: zeros anywhere), Theorem 43 (all groups) | **BH stronger** |
| 45 degree limit from wound flux tubes, half-width 0.292 | Remark 7 (p. 196): same mechanism, same number 11/(12 pi) = 0.292, also a heuristic. Hierarchical model with certified zeros in Remark 10 (p. 197); ours is floating point | **Same.** BH first |
| Twisted against untwisted zeros (Lemma F) | Theorem 40 (p. 190), Prop. 76 (p. 195) | **Same**; the reading "an upper bound on the tension excludes wide strips" is ours |
| Weakened form (Z_term) on the blocked lattice | Not found | **Not in BH** (open) |
| Variance condition (V) equivalent to the lattice gap | Not found. Related: exact replica response, Prop. 122 (p. 277); "uniform drop is a gap statement", Theorem 55 (p. 246) | **Not in BH** |
| One-torus information test: total variation <= 1/200 between opposite slices | Exact identity Tr R^(2t) = int p_t^2 dpi dpi (Prop. 123, p. 278), so X(T) is the order-2 divergence of two slices in the vacuum law. A probability form, Theorem 63 (p. 287) | **Partly.** The idea is in BH. Order 1/2, the torus law, the total-variation test and its continuum limit are ours |
| Strong coupling, SU(2): 0.3609 | Same star value beta* = 0.36092 (Theorem 22, p. 111), then 0.3626 (Prop. 41, p. 117; Cor. 34, p. 252) | **BH stronger** |
| Lean: one passing box forces a gap on all doubled boxes, for the actual Wilson action | BH marks finite arithmetic and algebra as machine-checked in many places; a separate development covers strong coupling (p. 19). Page 307 mentions formal proofs "for the lattice part" without a statement list | **Cannot be compared** from the text |

## 2. Contradictions

**None found.** Points checked:
1. *Pressure of a fixed box grows without bound* (Theorem 10, p. 73; Prop. 98, 99, pp. 227-228: X = (3/2) log b + log log b + O_T(1) for SU(2)). The proof of Prop. 98(a),(b) was followed and is right as far as I can see. It agrees with ours: (*) needs R_0 large, and our finite weak-coupling numbers are for
   twisted boxes, where the twist removes the zero modes. Our free-photon values 1.10, 1.01, 0.99 per colour (n = 8, 16, 32) times 3 are 3.30, 3.03, 2.97, above BH's lower bound 1.590 (Prop. 106). Consequence for both: a passing box must grow with b.
2. *Z_2 has no closure* (Prop. 118, p. 263; Theorem A30, p. 428). Consistent: at K = 2.495 the eight flux sectors are nearly degenerate, X near log 8. So q = 1 fails there. A test with q >= 8 would tolerate them; our (T_q) is therefore not a confinement statement either.
3. *Local criterion fails from 1.205* (Prop. 121, p. 275). This concerns one sufficient polymer criterion, not the datum. Nothing of ours uses that criterion.
4. *Factor 3 against our "4 is sharp".* Lemma 34 (p. 79) bounds X by 3X; our step bounds P by 4X. Different quantities, both true; no violation of Lemma 34 in 2D Ising (CHECKED, 7 couplings).
5. *Uniqueness and the constructed theory.* BH says the construction gives neither uniqueness nor a gap (p. 3) and uses it only as hypothesis (W). Same position as ours. BH cites the October release and the group's assessments; our relative theorems use the manuscript of 15 November.
6. *Status of the gap.* BH's abstract and Table 2 state that the inequality above beta_W = 0.3626 is open, so its main theorem is conditional. Ours is conditional on the same kind of statement.

## 3. Ideas for the open step

Notation: X(T;b) on the spatial cube of side 2T; c1 = 11/(3 pi^2) = 0.3715, so one-loop running lowers b by c1 log 2 = 0.2575 per doubling of the spacing.
Constraints used as filters: Z_2 and 4D U(1) at large b; patterned couplings; theta = pi; plaquette actions with a first-order transition in b (van Enter-Shlosman, QUOTED; for the Wilson action a bulk transition is known numerically for SU(N), N >= 5).

### 3.1 The conditions of BH

| Condition | Exact statement | Survives the filters? | Easier than ours? |
|---|---|---|---|
| (LX), Def. 19 (p. 238) | X(T;b) <= X(T/2;R(b)) for all b > beta_s = 0.002, even T >= 16, one map with R(b) <= max(b - c1 log 2, beta_s) | Filters: yes as a statement (false for Z_2, as it must be). **But it implies (SS) (Theorem 53, p. 240), and BH notes (pp. 241-242) that published string tensions give drops 0.210, 0.254, 0.217 at b = 2.60, 2.55, 2.475, all below 0.2575.** So (LX) is expected to be false for large T in the crossover (MODEL, second-hand data) | No: probably false as stated |
| (Lsp), Def. 26 (p. 262) | 2 E_k(fine) >= E_k(coarse) for every level | No: implies (LX), and fails for the free field at high levels (Theorem A29(iii), p. 425) | No |
| (SSD), Def. 21 (p. 241) | the matched coupling lags one-loop running by at most a constant D | Yes | No: needs matching to a bounded factor at all b |
| (R), Conj. 1 (p. 250) | X(1012 2^(j+1); b) <= X(1012 2^j; rho(b)) + 10^-7 2^-j, all j, all b > 1/3; rho = two-loop map | Yes: near the crossover both sides are expected to be far below the allowance | No, see below |
| Closure, Conj. A2 (p. 421) | for every b > 1/3 at its rung j: after setting aside levels of total weight at most (e^(e_j)-1) times the coarse trace, e_j = 10^-7 2^-j, each fine level 2E_k has its own coarse level at or below it | Yes. True for free fields (Theorem A29(i)), false for Z_2 | No, see below |
| (A), Def. 24 (p. 253) | the rises of X along a two-loop orbit add up to at most 2 10^-3 | Yes | No, see below |
| Z*, (HZ), +Z* (pp. 4, 189-191) | zero-free channel or hyperbolic distance of the zeros of the two tori | Expected to fail for large physical T by BH Remark 7 and by zeros/ZEROS.md. The 3/2 margin lowers the needed half-width only to 0.389, still above 0.292 | No |
| Critical width with an intensive bound, Remark 6 (p. 196) | no zeros at half-width 0.584 and Re psi <= M_0 there | Same objection | No |

*Why closure, (R), (A) are not easier.* Closure implies (R) on the rungs, then (A), then smallness of one box for **every** b > 1/3 with the exact two-loop length (Remark A7, p. 423; Theorem 59, p. 253). Conversely closure holds wherever X(fine) <= e_j (Theorem A28(d), p. 422).
So up to a factor logarithmic in the size it restates a lattice gap at every coupling with the sharp length. Corollary B of two-cutoffs/ asks for one large coupling range only, with exponent up to 3/2 too large. What closure adds is a picture (levels move up under refinement), not a mechanism that crosses the region of coupling of order one.
For SU(N), N >= 5, any route that descends along the Wilson axis to strong coupling must cross the bulk transition; (*) does not.

### 3.2 The most useful combination: a ladder with a smaller slope

BH's ladder asks for the full one-loop rate at every step. Our margin 3/2 allows a smaller rate, and that is what the data in the crossover seem to need.

**Lemma S. PROVED here, from BH Theorems 13, 57 (Theorem 57 taken as stated).** SU(2), Wilson action, 0 < kappa <= c1, S_j = 1012 2^j. Suppose that for the couplings and rungs met below

  (SL_kappa)  X(S_j; b) <= X(S_(j-1); b - kappa log 2) + eps_j  (b > 1/3, j >= 1), with sum eps_j <= 1.6 10^-4.

Then for b > 1/3 and n = ceil((b - 1/3)/(kappa log 2)): X(S_n; b) <= 2 10^-4, and S_n < 2024 exp((b - 1/3)/kappa). So there is a lattice gap with length at most C exp(b/kappa).
Proof. b_k = b - k kappa log 2 exceeds 1/3 for k < n, and 0 < b_n <= 1/3 because kappa log 2 <= 0.258. Chain the n inequalities: X(S_n;b) <= X(1012;b_n) + sum eps_j <= 3.36 10^-5 + 1.6 10^-4 (Theorem 57, p. 248). This is below the fixed point 1/4160 = 2.40 10^-4 of Theorem 13, which gives the decay. QED

**Consequence, relative to two-cutoffs/ Corollary B (one internal referee).** kappa > 1/4.03, that is a drop of only **0.172 per doubling instead of 0.2575**, gives (*), hence the continuum gap for the construction. Only the average drop along the orbit matters: the lag behind one-loop running may grow linearly, up to one third of it.

*Why this form is better posed.*
- All three drops quoted by BH in the dip of the beta function (0.210, 0.254, 0.217) pass 0.172 and fail 0.2575 (second-hand; string tension used as a proxy for X).
- At strong coupling the matched coupling is about b^2/4; b^2/4 <= b - 0.172 for 0.181 <= b <= 3.819, which contains the end 1/3 of the ladder.
- At weak coupling and small physical size, X is about (3/2) log b. With kappa = c1 the two sides agree at order 1/b, and the sign is decided at the next order. With kappa < c1 there is room of order (3/2)(c1 - kappa)(log 2)/b per step: one-loop accuracy is enough (MODEL).
- At fixed T and b -> infinity the difference tends to the change of the free nonzero-mode pressure, which is negative: -0.270 for T = 8 to 16, -0.060 for 16 to 32 (CHECKED; reading MODEL).
- Two-cutoffs/ needs one depth K, so a bounded range of couplings and finitely many rungs. That range is not explicit and may be astronomically large.

*Filters.* Z_2: false for every kappa > 0 (Prop. 118 allows any positive drop). U(1): false (massless at large b, QUOTED). Patterned couplings: false, so a proof must use equal strengths. theta = pi: no conflict, because only the base rung sees theta there (D >= 1.15 at every coupling); the step inequality itself is not excluded.
Actions with a first-order transition in b: false, because the ladder would give a gap locally uniform in b and hence a differentiable free energy; so a proof must use the Wilson weight and small N.
*Limits.* Lemma S is one reading old and not refereed. The condition is not easier in principle. It implies a lattice gap at all couplings it passes, and no method is known for b between 1/3 and about 2.6, where X changes from a small number to one of order one at fixed T. It replaces an equality that must hold to a bounded factor by strict inequalities with room.

### 3.3 A cleaner form of the single inequality (from BH Theorem 67)
Z((RL)^3 x 2L) / Z((RL)^3 x L)^2 >= 1/2 + delta at one L (on the lattice; for the continuum at one physical L and all large cutoffs) gives the gap, R = R(delta); for R = 24 the number is 97/169 = 0.574 (p. 294), against 0.978 on (2L)^3. Our convergence theorem for boxes with integer side ratios (two-periods/unequal/) should turn it into one continuum inequality;
the wording for these shapes has to be checked there. It is not weaker in physics, because the pressure is extensive and L must be larger. It is a more robust target for numerics.

### 3.4 Zero electric flux only (BH Theorems 50, 51, pp. 215-217; Prop. 90, p. 218)
The system 2^-3 sum_c (-1)^(Pf c) Z_c over all twists c is again a positive symmetric system. Its datum gives the gap of the zero-flux states without the flux half. It holds for Z_2 at weak coupling, so it is not a confinement statement; the zero-flux photons of U(1) still obstruct it.
It needs the construction on twisted tori (hypothesis (W0)). Our (T_q) with q >= 8 tolerates the same degeneracy. Useful as a second formulation; not clearly easier. Not tested at theta = pi.

### 3.5 A simplification of our Theorem 2 (BH Lemma 14, p. 40)
For a slab function G and time extent M >= 2w+2: |mu_torus(G) - mu_vacuum(G)|^2 <= (Tr R^M - 1) (mu_torus(theta(G)* G) - |mu_torus(G)|^2). I re-derived it: with p_i = r_i^M/Z and a_i = r_i^(-w) X_ii the variance of a under p is at most the bracket, and p_0/(1-p_0) |a_0 - mean|^2 is at most that variance.
The bracket is a separated correlation and converges by assumption. So no bound on unbounded fields taken from the construction is needed. This should replace Step 2 of our proof and removes question 1 of the expert summary; to be written out and refereed.

### 3.6 How far free gluons are from the test
BH Prop. 106: the colour-singlet free gas has X >= 0.136 on every box, a factor 3800 above BH's working threshold 3.5 10^-5. With t <= 1/90 (X <= 0.011) the same bound leaves a factor of at least 12, before the zero modes are counted. The interaction must still do the work, but the target is far less extreme.

## 4. Errors in key steps

No error found in the steps I re-derived: Lemma 14; Lemmas 30-35 and Theorems 11, 12, 13(a),(b); Corollary 7; Prop. 98(a),(b); Theorems 52, 53, 56, 59; Prop. 117, 118; Lemma A64, Lemma A66(a), Theorem A28, Theorem A30(a). This is one reading, not a referee report. The surgery of Appendix Q and all certified constants were not checked.

Remarks, not errors:
1. The introduction (p. 4) offers (LX) as an alternative hypothesis along the one-loop tuning. The caution on pp. 241-242 is stated for (SS), but by Theorem 53(a) it applies to (LX) as well. (SSD), (ED), (P), (R), (A) and closure are not affected.
2. (HZ) and Z* are the hypotheses of the main theorem (p. 4), while Remark 7 (p. 196) expects both to fail for large boxes. The authors say so there. The orbit bound and (P) are therefore the forms to aim at.

## 5. What this changes in our pages
- Credit BH for: the one-box test and its ascent, the passage to the continuum, the zero-one law, the zero-free route with its critical width, the 45 degree mechanism, and flux ratios as a non-sufficient test.
- Credit Misumi, arXiv:2612.00849, for the lattice gap at a fixed twisted torus (CORE, Theorem T; summary, "A partial positive result").
- Keep as ours, subject to outside checking: 1/46 on (2L)^3; (T_q); convergence and the single inequality; the 3/2 margin; uniqueness for q = 1; the compactified continuum gap; theta = pi and odd charge; patterned couplings; positive loops; (V) equivalent to the gap; the order-1/2 form of the information test.
- "Not in BH" means not found by the reading described at the top. It does not mean new.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)
Referee 1: Lemma S is correct and gives form (c) of the paper with the full torus trace. Corrections:
1. **Lemma S is not a weaker hypothesis.** With only its end points kept, the ladder is equivalent to form (c). It asks for something at every coupling between 1/3 and the weak-coupling region, and Theorem A of two-cutoffs/ does not reach
   couplings from order one up to the reference value of the construction.
2. Exact threshold: kappa > (2/3) c1 = 0.24767, a mean drop of 0.1717 per doubling. Errors need not be summable (about 9e-4 per step is allowed for ever). The average-drop version needs the chain form in the report.
3. **Credit:** the preprint already allows a bounded total lag and any positive drop on a bounded window (pp. 241-242). Only the linearly growing lag is ours. Add its Theorem 63 and condition (B*) to the table; for uniqueness cite p. 88.
4. Bullets 3 and 4 of 3.2 concern boxes the ladder never visits.
5. Section 3.5: Lemma 14 alone is not enough; with Lemma 12 of the preprint it replaces Steps 2 to 4 and part of Step 6 of our passage to the continuum, which then needs no bound on unbounded fields, only the convergence theorem, O(4) covariance and the
   phase decomposition of the text. Written out, with credit, in the report. Uniqueness still uses the slab bounds.
6. Not verified: the preprint's Lemma 44 and Prop. 43 behind the base at 1/3. The report proves an elementary base for b <= 1/36.

## Revision 2 (22 Dec 2026, after the literature watch; details, proofs and exact credits in overlap/OVERLAP.md)
The sections above compare with one work only, version 4 of BH. Read against the other works of September to December 2026, these entries change. "Not in BH" above stays true as a statement about version 4; it no longer supports "ours".
1. **Threshold.** "1/46 on (2L)^3 x L: ours stronger" is overtaken. SYLforge (13 December) proves P <= 0.058 for L >= 256; we re-derived the proof and found no error. M. Maloney (28 November) has 1 - e^(-P) <= 1/48 on the same box for SU(3), with a larger gap than ours. 1/46 stays for hermitian transfer operators (theta = pi) and in our Lean files.
2. **q low levels, at most q^2 phases.** Earlier and better in SYLforge, "Exterior powers and gaps above a finite band" and "Six tori and a bound on the number of vacuum phases" (13 December): at most k phases, constant 1.65e-21 for k = 2 against our 1e-87. T. Grover (5 November) treats nearly degenerate levels tied to a finite symmetry.
3. **Passage to the continuum.** BH version 5 (21 December by its repository) has a Section 13.3 on constructions on symmetric tori such as OpenAI's: unique vacuum, gap, all phases equal. We have read only its description. J. C. da Silva Junior has the step from the box test to a gap (16 December) and to one phase (20 December) in Lean, over the November construction, for every gauge group in it and for one refinement.
4. **Convergence of the box number, the single inequality, uniqueness, one cutoff that decides.** The three-dimensional versions are earlier: Sussman and Alpoege, manuscript YM3_II (1 November), Definition 19.1, Theorems BK and BM. Only the four-dimensional statements remain ours, relative to the construction.
5. **Information test.** SYLforge has 0.029 for the mutual information of the two slices. Our total-variation value 1/200 improves to 1/70 for even L >= 256. The overlap form (order 1/2) and its limit without cutoff were not found elsewhere.
6. **Lean.** One box forces a gap: also in da Silva Junior (0.058, every gauge group of the construction, 21 December).
7. **Strong coupling.** Larger ranges than 0.3626 and 0.515 are claimed: 0.6246 for the same test (da Silva Junior, 16 December), 0.672487 (Yan) and 0.81379 (Rajabu) for a gap in infinite volume.
8. **"Keep as ours" in section 5 above is replaced by:** the comparison of two periods at one bare coupling and the test at one period on a window; in four dimensions convergence of the box number, independence of the periods for q = 1, and the two-spacing comparison with the exponent 3/2; the Lean proof that transport gives a lattice gap. The entries on theta = pi, patterned couplings, positive loops, condition (V) and the compactified continuum gap were not compared again. "Not found" does not mean new.

## Revision 3 (23 Dec 2026, after overlap/referee1/REPORT.md, 4.9, and paper/referee4/REPORT.md, R7). This replaces items 1 and 5 of Revision 2.
1. **Item 1 (threshold), last sentence, is superseded.** 1/46 need not be kept for hermitian transfer operators (theta = pi): there 0.058 holds for even L >= 512, on even sides (overlap/referee1, Proposition H). 1/46 is the threshold of our older Lean files only.
2. **Item 5 (information test), last sentence, is superseded.** The overlap form is not only ours: the overlap with the product of the marginals is in the proof of SYLforge's Lemma 5. What we did not find elsewhere is the limit of log(1+S) without cutoff, and the forms with a general product law and with total variation 1/70. "Not found" does not mean new.
