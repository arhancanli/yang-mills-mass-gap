# Referee report on prior-art/log-time/LOGTIME.md, sections 3 to 5

Referee "logtime", 23 Dec 2026. An internal AI referee on a different model from the author. **Not refereed itself.** LOGTIME.md has not been edited.
Labels used here: PROVED means a full argument is given here. CHECKED means floating point, in check_referee.py. GUESSED means not shown.
I worked only from LOGTIME's account of the SYLforge draft. The local download of that repository holds its README and file tree, but not the draft text. C0 to C7 and the pages [p.N] of the construction are taken as given. I did not read cym.txt for this report.

## 0. Verdict

**I found no false mathematical step in sections 3 to 5**, relative to C0 to C7 and the files LOGTIME names. Seven places are unjustified as written, or false as worded. Each is repaired in section 2 with exact replacement text. None of the repairs changes a stated number or theorem except Proposition 2, where a constant is wrong.

| Place | Verdict |
|---|---|
| 3, from the count to (G) | certified (re-derived, constants as stated) |
| 3, step 1 (signal) | certified, with one missing sentence (G1) |
| 3, step 2 (Jensen) | certified |
| **3, step 3 (complex shifts)** | **certified relative to C7**, with one gap in the placing of cells (G2). The exponent 2 is all that analyticity gives (CHECKED R2) |
| 3, step 4 (sum) | bound true, **wording false** (G3, CHECKED R3) |
| 3, steps 5 and 6 | read; not re-derived beyond the finite checks of program B. Not attacked |
| 4, Proposition 1 (i), (ii) | certified; (i) needs one reference (G4). (iii) not checked |
| 4, Proposition 2 | inequality certified; **the consequence has a wrong constant** (G5, CHECKED R4) |
| 5, Theorem 3 | certified |
| **5, Corollary 4** | **certified relative to TWO_CUTOFFS.md with its Revision 1 (Lemma 3', not Lemma 3), UNEQUAL.md with its Revision 1, and four read-offs for unequal sides (RO1 to RO4, section 3).** One misprint; one dependence on an average over H, which is not a symmetry of the box (G6) |
| 5, bullet on convergence of Q_N | **misreading of Theorem V**: "s_j a multiple of four" is not enough (G7) |

The weakest input is unchanged: C7, used for up to about P^2 insertions. The new weak inputs are RO1 to RO4.

## 1. What was checked, step by step

**From the count to (G).** Z_s <= R_s because q_i <= 1. R_s decreases because log Z_s is convex. N(E) <= Z_s e^(sE). With k the largest even number at most min(c_0, A/e) P e^(-s gamma/3), we get 3 log(AP/k) >= 3 + s gamma. So log R_s >= 3k/2 >= (3/2) min(c_0,A/e) P e^(-s gamma/3) - 3. This also covers k = 0. PROVED.

**Step 1.** The symbol of 2 - U_j - U_j^(-1), shifted by 2, is 4 sin^2 p_j. It vanishes on p_j in pi Z. For fixed (E,p) with E > 0, u -> p_j cosh u + E sinh u is analytic and not constant. It meets pi Z on a countable set, and by Fubini the boosted spectral measure gives no weight to the planes for almost every u. The step then needs a word whose vacuum vector is the boosted vector, or close to it. That is G1.

**Step 2.** Average the k windows over all positions, the transverse ones included. Then Tr(V^k S^r)/Tr S^P with r = P - kL > 0. The numbers v_j/s_i^L have the stated mean and k-th moment. Jensen's inequality holds because k is even, and the weights sum to 1. V = V^* does not need the parity of F: G_t = A_t θ(A_t-bar) is real and even under the axis-1 reflection about its centre, whatever the parity of the real word F. PROVED.

**Step 3, the step asked for first.** Read direction j as time, with transfer T = T_j >= 0. Then K_XY is the trace Tr(prod of cell operators C and empty powers T^x) divided by Tr T^P.
- Cell bound. For a cell of length 2, ||C||_M^M = Tr (C^*C)^(M/2) with M = P/2 even. This is Z times the expectation of the cell repeated around the circle with alternating reflections in j. By C7 it is at most Z B^(dM). So ||C||_M <= B^d Z^(1/M).
- Complex shift. A cell moved rigidly keeps its operator, and a Schatten norm does not depend on where the cell sits. Only the two empty exponents beside it change, to x +- ξ. Since T^(iy) has norm at most 1, ||T^(x+iy)||_(P/x) = Z^(x/P) for x > 0.
- Hölder exponents. They are 2/P per cell and x/P per empty stretch. These sum to 1 because the real lengths add up to P. So |K(ξ)| <= B^n on the polydisc, provided every real length stays positive.
- Positive lengths. Let i and l be neighbours in j, at distance δ. Then δ >= max(d_i, d_l), so the stretch between their cells keeps real length at least δ - 2 - (d_i + d_l)/8 >= (3/4)δ - 2 > 0 once d >= 32.
- Cauchy estimate. Expand the second difference of every centre in direction j into its three terms. On a disc of radius ρ = d_i/8, |Δ_2^2 g| <= 8 sup|g|/(ρ - 2)^2, applied in each isolated variable of the polydisc. Non-isolated centres cost a factor 4 each.

Result: |K_XY| <= (4B)^(2k) prod over isolated i of (C/d_i^2), as stated. PROVED relative to C7, once G2 is repaired.
Exponent. Take a direction without a gap, with spectral density 1/ω. There the second difference decays exactly like d^(-2) (CHECKED R2: fitted exponent -2.002). So the geometric mean over three directions, which gives f(d) = (1+d)^(-4/3), is needed, and it is enough. A claim of d^(-3) would be false (planted, caught).

**Step 4.** The functional-graph bound on axes 2 and 3 holds: prod_i f(d_i) <= sum over maps σ with σ(i) != i of prod_i f(|x_i - x_σ(i)|). Each component has at least 2 nodes, so there are r' <= k roots. Both ranges of M against k are as stated. On axis 1 the stated reason is false, but the bound is true (G3).

**Theorem 3.** Re-derived line by line:
1. P1 gives β_N(P';bbar) = β_N(P_j;b') with b' in the window of P_j, for every N.
2. Lemma 1 (ii) of BOXNUMBER three times, a = P_j > T = s_j, gives the factor (P'/(P_j - s_j))^3. Then h <= p = Q.
3. (G) at P', with s = s_j <= P'/2, gives the lower bound.
4. The condition 1 + y - cγ/3 > 3y + α holds for all y in [0,x] when γ < 3(1 - α - 2x)/c.
5. Every large admitted P' lies in some [P_j, P_j^(1+x)].

PROVED, relative to Theorem 1 and P1. One small point: s_j must be even, because Q is defined for even times. Rounding up keeps everything.

**Proposition 2.** The inequality P^3 φ(s) <= (1 + 14s/P) Q holds:
- log Z(s;w) >= |w| ε(s), by reading each transverse side as time in turn;
- the bracket of BOXNUMBER Theorem 1 at T = P/2 is 2/P + 4/P + 8/P = 14/P;
- h(P/2) <= h(s) <= Q.

PROVED. The consequence drawn from it is not right as written (G5).

## 2. Gaps and exact replacement texts

**G1 (step 1).** After "use Fubini and strong continuity in u." insert:
> "The boosted vector is a limit of vectors F'Ω with F' a finite combination of words of the same list, because boosts act on the finite-dimensional lists of fields (3.8) of the construction (C5). So some word of the list has weight in (0,gamma) off the planes."

If the lists are not closed under boosts in the sense needed, step 1 needs C5 in exactly this form. GUESSED that the construction supplies it; not checked against the pages.

**G2 (step 3, placing of cells).** As written, an insertion could straddle the boundary of a cell, or a chain of centres closer than 2 could need a cell longer than 2. In either case the repeated cell has coinciding points, where C7 says nothing. Replace "Proof. Cut the circle in M = P/2 cells." with:
> "Proof. Take all centres on the grid 2Z in each transverse coordinate, and the unit of length so that F has diameter < 1 about its anchor. This changes |O| only by a factor 2^(-3k), and the shifts U_j keep the grid. Cut the circle in M = P/2 cells [2r-1, 2r+1]. Every insertion then lies strictly inside one cell, and a cell with no centre is the empty transfer T^2."

Then replace "An isolated centre may be moved by a complex amount |xi_i| <= d_i/8, changing only the powers of the empty transfer beside it." with:
> "An isolated centre (d_i >= 32) may be moved by a complex amount |xi_i| <= d_i/8. Its cell is moved rigidly, which changes only the exponents of the empty transfer on its two sides; the Schatten norm of a cell operator does not depend on where the cell sits. Between two centres at distance delta, the empty stretch keeps real length at least (3/4)delta - 2 > 0."

**G3 (step 4, axis 1).** Replace "On axis 1 the two centres of one window are nearest to each other: (C L)^k." with:
> "On axis 1, keep only the factor of the Y-centre of each window (f <= 1). Its nearest centre is either the X-centre of the same window or lies outside the window. So f(d_Y) <= f(|Y - X|) + f(dist(Y, edge of the window)), and the sum over the two positions in one window is at most 4 L sum_d f(d). Total: (C L)^k. The two centres of one window need not be nearest to each other."

CHECKED R3: with k = 2 and L = 9, 1380 of 13122 centres have a nearer centre in another window, and the bound holds (575 against 45472).

**G4 (Proposition 1 (i), proof).** After "and h(s;(2s)^3) <= e^(-ms)." insert:
> "Here h(s;(2s)^3) <= S(s;(2s)^3). The proof of OVERLAP Theorem 3 (step 6) bounds S(s;w) for every w in [2s_0,2s]^3, and Step 3 of the paper gives beta_N(P;bbar) = beta_N(R_0;b') with b' in the window of (a)."

**G5 (Proposition 2).** Replace "so (LT) gives   phi(s_P) <= (1 + o(1)) exp( -(3-alpha) s_P/c )." with:
> "so (LT) gives phi(s_P) <= (1 + o(1)) e^((3-alpha)/c) exp(-(3-alpha) s_P/c), for the periods P of (LT), at the bare coupling of P. Since s_P = ceil(c log P), only P >= e^((s_P - 1)/c) is known."

CHECKED R4: in the equality case the ratio to exp(-(3-α)s_P/c) reaches 25.2 among the 18 cases tried (c = 0.5, 1, 3; α = 0, 0.5; three P). It is always at most e^((3-α)/c), which is 403 at c = 0.5 and α = 0. So "1 + o(1)" is false. The conclusion "pressure at most e^(-const/T)" stands. Calling it "the pressure at temperature T" is MODEL wording, because the coupling depends on P.

**G6 (Corollary 4).**
(a) Misprint: "(log^3 x a_K)^D" should read "(bh_K^3 a_K)^D".

(b) Replace "Propositions 8 and 9 there lose C v delta, v = 2 s P^3, which tends to 0." with:
> "Propositions 8 and 9 there lose C v delta, v = 2 s P^3, which tends to 0. The end points of the two depths are related by Lemma 3' of the TWO_CUTOFFS referee report (Revision 1), not by Lemma 3, and the condition C_h v delta <= log(3/2) of Proposition 9 holds for large j."

(c) Replace "Their proofs use of the shape only that the shortest side exceeds a constant and that all sides are multiples of 4B." with:
> "Their proofs use of the shape only:
> - the shortest side exceeds a constant (in Lemma 6, 'period' is read as the shortest side, with s >= C a^(-1/2));
> - all sides, s_j included, are multiples of 4B;
> - covariance under the symmetries of the box only. In the repaired Lemma 4, the average over H is replaced by the average over the signed permutations that preserve (s;P^3). These include the inversion, which is all that the parity count uses.
>
> Theorem U and Lemma 3' are also applied to the N-rule chain started at level m_1 (Lemma 2), whose rules satisfy S and S_H. These read-offs (RO1 to RO4 of the referee report) have had no referee."

(d) Status line: replace "PROVED relative to TWO_CUTOFFS.md read for unequal sides; this extension is new here and has had no referee." with:
> "PROVED relative to TWO_CUTOFFS.md and UNEQUAL.md (each with its Revision 1) and read-offs RO1 to RO4 of referee 'logtime'. One referee found no false step; the read-offs are not checked against the pages of the construction."

**G7 (section 5, second bullet).** Replace "The numbers Q_N converge on the window as N -> infinity if s_j is a multiple of four (two-periods/unequal, Theorem V)." with:
> "The numbers Q_N(P_j,s_j;b) converge as N -> infinity if s_j and P_j are multiples of one admitted R_0 (for example R_0 = s_j when s_j divides P_j). This is Theorem V of two-periods/unequal at the bare coupling beta_N(R_0;b'_N) = beta_N(P_j;b), using the continuity in b of Theorem V and the convergence of b'_N (B_PROOF 5.3, as used in the proof of Theorem V; not checked by this referee). 'A multiple of four' is not enough: Theorem V is stated for sides in R_0{1,...,B}."

## 3. Read-offs that Corollary 4 needs for the box (s;P^3)

- RO1. TWO_CUTOFFS Lemma 6 on a torus with unequal sides. Use boxes of radius at most s/4, good points within C ρ_0 <= s/4, and s >= C a^(-1/2). The extension is cell by cell, so a region U that winds around the short circle does no harm. The holonomy around that circle is not constrained. Read: plausible. GUESSED.
- RO2. Lemma 7 (iv) needs a tiling by cubes of side B with s/B and P/B even. Sides multiples of 4B give this. The chessboard bound (23.10) on a rectangular torus with even numbers of tiles is the same argument. Read: plausible.
- RO3. Lemma 3' and Theorem U for the mixed chain (N-rules below m_1) on the box. The coupling then equals that of cube(s), and the two depths differ at level 0 by O(U_0(s)). This is what the term C e^(-c_h s) in δ stands for. Long labels add v e^(-c s) (UNEQUAL 3.3), also absorbed in c_h.
- RO4. The repaired Lemma 4 with the box's own symmetry group in place of H (G6 c). If it is refused, D < 1 replaces D < 2, and the lattice of "what is left" grows from P^(5/2) to about P^4 transverse sites.

## 4. Numerical test (CHECKED, check_referee.py, log check_referee.log, 5 s, RESULT OK)

| Check | True statement | Planted wrong statement |
|---|---|---|
| R1 | Hölder bound with complex shifts, rigid cells and positive real lengths: 0 of 3000 random 5-dimensional cases fail | shifts larger than the gap, so a real length is negative: 424 of 1282 such cases violate the bound, **caught** |
| R2 | Cauchy bound 8 sup\|g\|/(d/8-2)^2 holds, with ratios 2e-4 to 8e-4; a gapless example decays like d^(-2.002) | "(1+d)^-3": d^3 Δ²g doubles at each doubling of d, **caught** |
| R3 | window bound (4 L Σf)^k holds: 575 against 45472 | "partner is nearest": false for 1380 of 13122 centres, **caught** (this is G3) |
| R4 | ratio at most e^((3-α)/c) | "(1+o(1))": ratio 25.2, **caught** (this is G5) |

Not tested: C7, steps 5 and 6 beyond program B, RO1 to RO4.

## 5. Weak points of this report

- I did not read the SYLforge draft itself, only LOGTIME's account of it. A step that LOGTIME paraphrased wrongly would not be seen here.
- Steps 5 and 6 (thermal columns, rank) were read, not re-derived.
- C7 for about P^2 insertions is taken as given, as in LOGTIME.
- RO1 to RO4 and G1 are judgements from reading our files, not from the pages of the construction.
- The first place where a real error could hide is RO3: the mixed chain on a rectangular box.
