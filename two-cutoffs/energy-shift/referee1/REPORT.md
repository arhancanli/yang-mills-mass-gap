# Referee 1 on SHIFT.md (22 Dec 2026)

Scope: SHIFT.md as of 22 Dec 2026, 21:06, against TWO_CUTOFFS.md (TC) with Revision 1 and the cited pages of the text. Pages read: 1, 37, 38, 44-46, 189, 195, 197, 213, 217, 218, 260, 261, 344; the rest of the text only by word search.
Not re-checked: TC itself, ML1/P1, the numbers of T3. Own program: check_ref.py, log check_ref.log (56 s, RESULT OK; floating point). Proofs marked REFEREE below are mine and have not been checked by anyone else.

## 1. Verdict

- **The mathematics of sections 2, 3 and 4 is correct**: Theorem 1 (16, 256), Lemma 2 (16), Lemma 3 (2/3), the table, Theorem 3, the averaging remark, Theorem 4 with all its numbers.
- **The transfer (sections 5, 6) has two wrong steps.** (F1) Hypothesis (G) as written already contains the conclusion that E_K is meant to supply. (F2) The bounded gradients of item 4 are false, so Lemma 3 does not reach the real densities.
- **Two headline sentences say too much**: (F3) "only what Theorem A uses", (F4) "theta = 0 is the coordinator's assumption".
- The published text contains neither (G) nor (E). For (E) it says so itself: the abstract states that uniqueness of the infinite-volume limit and of the vacuum sector is not proved [p.1].

| Step | Result |
|---|---|
| Theorem 1 | Holds. Jensen is used at 2M only, in the right direction. In fact D_N - D_K = [16 FO(M) - FO(2M)] + 16 E_K(M) - E_K(2M) exactly, FO(R) = delta R^4 <o>_(K,R) |
| Lemma 2 | Holds for all shapes used; "positive kernel" must read "nonnegative kernel" (F9). Largest observed ratio 2.5, allowed 16 |
| tau_K from the length bound | True; proof supplied (F7) |
| "black box gives 3/2 again" | True for the block argument; no proof given in the text of SHIFT; supplied (F6) |
| Lemma 3 and table | Hold, for functions that are Lipschitz everywhere. All entries, 36/40/48, 4.038/4.486/5.383 and 5/4, 4/3, 3/2 recomputed |
| Theorem 3 | Holds, including differentiability, the a.e. derivative of E_k, the case m = ell, the point Delta_k = 0 and the sum |
| Averaging over lambda | Holds with constant 4/A |
| Theorem 4 (i) to (iv), (a) to (d) | Hold as stated. The constant 40 can be 17 |
| "end of every argument that uses only what Theorem A uses" | Too wide (F3); repaired by a finite-coupling version |
| Second sharp example | Outside hypothesis (ii) (F5) |
| Theorem A', Corollary B' | Not usable as written (F1, F2, F9); after the replacements they are correct conditional statements, relative to TC and the text |

## 2. Findings, most serious first, with replacement text

**F1. (G) contains (E).** Item 5 defines (G) by |16 FO(M) - FO(2M)| -> 0, log(Z_N/Z_K)(M) <= FO(M) + eps and log(Z_N/Z_K)(2M) >= FO(2M) - eps. These three lines alone give D_N <= D_K + 18 eps: no E_K is left. So "Theorem A', given (G)" has an idle term and Corollary B', given (G), an idle hypothesis. For Xi_N = Xi_K the second line with eps -> 0 *is* the statement E_K(M) -> 0.
*Replace in section 5, item 5, from "Needed: with FO(R)" to "for the large-field part." by:*
> Needed: with FO(R) = d/ds log Z at s = 0 along the straight line of data from K to N,
> (G1) |16 FO(M) - FO(2M)| <= eps_G;  (G2) log(Z_N/Z_K)(M) <= FO(M) + E_K(M;h) + eps_G;  (G3) log(Z_N/Z_K)(2M) >= FO(2M) - eps_G,  with eps_G -> 0.
> When Xi_N = Xi_K, (G2) and (G3) hold with eps_G = 0 (definition of E_K, and Jensen) and (G1) is Lemma 2. (G1) should follow from the forest expansion of TC (6.2), (6.3), whose terms are quasi-local after the replaced links are integrated: SKETCH. (G2) says that the signed part costs no more than the smooth part; it is a new hypothesis on the large-field part. (G3) replaces Jensen, which is not available for a signed sum.

*In Theorem A' replace "eps_G" by "18 eps_G".* The proof is then the two-line computation of Theorem 1.

**F2. The gradients in item 4 are not bounded.** In (7.4) [p.45] every regular and canonical term stands as 1_G I with the *hard* indicator of its good set; only a smooth extension of I has bounded derivatives [p.44]. So o_x jumps where a plaquette crosses the threshold t. "Analyticity of the regular labels" does not remove the jump. Lemma 3 is false for such functions if the gradient is taken away from the jump: a step function on the circle has zero gradient off its jump and E = 0.031 (check D).
At the unit scale the frequency of near-threshold plaquettes is fixed by varpi_0 and does not fall with K. The base term also has hard tests, but it is common to both chains.
*Replace the last sentence of item 4 by:*
> Bounded gradients: **NOT supplied.** The terms carry hard good-set indicators [p.45], so o_x jumps when a plaquette crosses t. Lemma 3 applies to the part with a smooth cut-off; the rest, delta times a bounded function supported on cells with a plaquette near the threshold, has a density per cell that does not fall with K and must be handled together with (G2). E_K itself, Theorem 1 and Theorem A' do not need gradients.

*In Corollary B' replace "(for instance from a Poincare constant >= c M^(-theta), Lemma 3)" by* "(for smooth densities a Poincare constant >= c M^(-theta) is enough, Lemma 3; for the densities of the text see item 4)". *In section 9 replace "item 4 (gradients)" by* "item 4 (jumps at the thresholds)".

**F3. Theorem 4 against the real hypotheses.** Theorem 4 is right for its list: positive, reflection positive, lattice symmetric, unit-scale densities differing by at most a_K^2 per cell, box numbers with X = a^(-1/2) at every depth. The conclusion of Corollary B fails there, exactly at 3/2, so no proof from this list passes 3/2.
But Theorem A uses more: a *finite* coupling h at the unit scale (bounded energy per cell: Prop. 9, Lemma 7), a gauge field with simply connected G (Lemma 6), and two chains with common rules. In the example the coupling is infinite. The first difference can be removed:

> **Theorem 4' (finite coupling). PROVED up to standard facts (chessboard bound, FKG, convergence of the contour expansion).** There are J_0, C, c such that for J >= J_0 the Ising model on the torus of even side M in four dimensions, weight exp( J sum (s_x s_y - 1) + a_K^2 sum s_x ), satisfies: strictly positive density, energy per cell bounded by a constant, reflection positive for site and link planes in all axes; D_K(M) <= C e^(-M/X_K) with X_K = a_K^(-1/2) for all large K and all even M >= M_0; and |D_N(M) - 15 log 2| <= C e^(-cM) in the limit N -> infinity.

*Proof (REFEREE).* Write f = a_K^2 >= 0, V = M^4. (1) A unit cell is bad if its 16 spins are not all equal. A bad cell has at least 4 unequal bonds and a bond lies in 8 cells, so if all cells are bad the weight is <= e^(-JV+fV), while Z >= e^(fV). The chessboard bound gives P(all cells of A are bad) <= (2e^(-J))^|A|, *for every f >= 0*. (2) Contours g are the connected components of the set of plaquettes dual to unequal bonds; different contours use disjoint sets of bad cells, at least |g|/4 each. Call g small if its diameter is < M/2.
With probability >= 1 - e^(-cM) all are small. Then the sites outside all interiors have one common sign; this defines the classes (+) and (-). (3) Let Y be the sum of |Int g| over the contours, |Int g| <= M|g|. With s = k/M, k small and fixed, E e^(sY) <= exp( sum_g (e^(s|Int g|) - 1)(2e^(-J))^(|g|/4) ) <= e^(sV/16), hence P(Y >= V/4) <= e^(-c M^3). In class (-) with Y < V/4 the total spin is <= -V/2, and the global flip maps it into class (+) with a gain e^(fV).
So Z/Z_+ <= 1 + e^(-fV) + C e^(-cM), where Z_+ is the sum over class (+). (4) Z_+ is a contour gas with weights e^(-2J|g|) Z_-(Int g)/Z_+(Int g) <= e^(-2J|g|), by FKG and f >= 0. These weights do not depend on M, so log Z_+(M) = p M^4 + O(M^4 e^(-cM)). Together D_K(M) <= 16 e^(-fM^4) + C e^(-cM), and y - y^4 <= 0.48 gives the first bound.
At f = 0 the two classes have equal weight, Z = 2 Z_+ (1 + O(e^(-cM))), which gives the second. QED  Check E: the two-dimensional model at J = 0.8 has field ~ M^(-2.001) at D_K = 0.3 (volume law -2), and D = 3 log 2 at field 0.

The gauge structure cannot be removed by me. That it helps is not clear: reflection-positive plaquette actions with a continuous gauge group and *proved* coexistence of phases exist in dimension 3 and more (van Enter and Shlosman, arXiv cond-mat/0306362; abstract read only; the actions are strongly nonlinear, not the Wilson action, and no box numbers are given).
*Replace section 0, item 1, first sentence and list by:*
> 1. **Under the present hypotheses the bar does not go down.** 3/2 is the end of every argument that uses only: nonnegative, reflection positive, lattice-symmetric densities at the unit scale with bounded energy per cell, which differ by O(a^2) per cell, and the length bound for the box numbers of every depth (Theorem 4, and Theorem 4' at finite coupling). Arguments that use the gauge field itself, or how the unit-scale laws arise from finer lattices, are not excluded.

*In the same item replace "it says that **no second vacuum" by* "among other things it says that **no second vacuum" *(it also excludes critical points with d < 2). In section 4 (a) replace "No proof from (i), (ii) and the length bound" by* "No proof that uses only (i), (ii), bounded energy per cell and the length bound".

**F4. theta = 0 is not one hypothesis but two.** The table is indexed by a Poincare constant c M^(-theta), and then "theta = 0 is the coordinator's assumption R <= c lambda^2 Vol". A Poincare constant of order one implies that assumption; the converse is false. A free field of mass m has Poincare constant m^2, but the bounded density cos(d_1 phi) has variance per site 0.0287, 0.0362, 0.0370, 0.0371, 0.0372 for m = 1, 0.3, 0.1, 0.03, 0.01 (check F).
The Poincare reading is also far too strong at small theta: for a finite-range law with bounded second derivatives a Poincare constant g gives decay of correlations of local functions with length <= C/g. (REFEREE; known. P_t(uv) - P_t u P_t v is exponentially small in d for t <= c'd, d the distance of the supports; so |cov(u,v)| <= C(e^(-2gc'd) + e^(-cd)).) With g >= c M^(-theta) the unit-scale law would have local correlation length <= C M^theta; for M near a^(-4/(4+theta)) this is the number 1 + 4 theta/(4+theta), which is <= 3/2 for theta <= 4/7, and 1 (the true law) at theta = 0.
So the row theta = 0, read with a Poincare constant, asks for more about local correlations than the bar it is meant to lower; read with E_K it does not. (Local decay does not by itself bound the box numbers D_K, so this is a remark on the size of the hypothesis, not an implication for (c).)
*Replace in section 0, item 2, from "If the unit-scale law" to "then for smooth densities" by:*
> If E_K(M) <= C delta^2 M^(4+theta) for the unit-scale law at depth K in the box M (for smooth densities a Poincare constant >= c M^(-theta) is enough, Lemma 3), then for positive densities

*and replace the line "theta = 2 is the value ... R <= c lambda^2 Vol." by:*
> theta = 0 (bounded susceptibility of the a^2-density) is the coordinator's assumption R <= c lambda^2 Vol. It is much weaker than a Poincare constant of order one: a free field of mass 1/M has Poincare constant M^(-2), but many of its bounded densities have theta = 0. A Poincare constant >= c M^(-theta) would by itself bound the correlation length of local functions by C M^theta; for theta <= 4/7 that is already below the old bar, so in that form the row theta = 0 is no saving.

**F5. The second sharp example is outside the hypotheses.** Its density phi^2 is unbounded, against |o_x| <= 1 in section 2 and in Theorem 4 (ii), and its D_N is infinite at field 0 because of the zero mode.
*Replace "A second sharp example (value 2). PROVED up to the elementary torus sums, exponent CHECKED." by* "An example with an unbounded density (value 2). PROVED up to the elementary torus sums, exponent CHECKED." *and add at the end:* "Here o = phi^2 is not bounded, so this does not show that 2 is sharp under (ii). A bounded candidate is a four-dimensional rotor model in its ordered phase with field delta cos(theta_x): MODEL."

**F6. Theorem 3 does not return the old bound at a first-order point.** In (R) the constant c is a supremum over all l in [0,delta]. For E_0(l) = -(j/2)|l| Vol (j the jump of <V>/Vol) the choice m = -2l gives c >= j/(4l), unbounded as l -> 0. In check C, c = 8, 20, 43 for 3, 4, 5 spins; the log of SHIFT has c = 3e4 at 8 spins, where the loss c delta^2 Vol is 300 times the trivial 2 delta Vol.
*Replace "there E_K is about log 2, c in (R) is at least (jump)/(2 delta), and Theorems 1 and 3 return the old bound." by* "there E_K is about log 2 and Theorem 1 returns the old bound; c in (R) is unbounded as the volume grows, so (R) fails and Theorem 3 says nothing."
*The block sentence of section 2 needs its proof. Replace "gives E_K <= C M^4 X^4 delta^2, small under the same condition M^4 delta -> 0:" by* "gives E_K <= C M^4 m^4 delta^2 with m = X^(1+eps) (proof below), which for M close to m is small only under the old condition M^4 delta -> 0:" *and add:*
> Proof. Let M = 2^j m and let rho_N also come from transfer operators. Then log Z_N(M) <= (M/m)^4 log Z_N(m), and log Z(2R) = 16 log Z(R) - D(R) gives log Z_K(M) >= (M/m)^4 [ log Z_K(m) - (1/15) max_i D_K(2^i m) ]. Subtract delta M^4 <o>_(K,M): E_K(M) <= (M/m)^4 [ E_K(m) + delta m^4 |<o>_(K,m) - <o>_(K,M)| + (1/15) max_i D_K(2^i m) ]. The last two terms are exponentially small in m/X, and E_K(m) <= delta^2 m^8/2 because the sum lies in an interval of length 2 delta m^4 (Hoeffding). QED

(Check B: no violation in 144 cases.)

**F7. tau_K.** The length bound is about cubes; tau_K also needs the slabs of time side M/2 and transverse sides 2M. The quoted Lemma 3.1 starts from another test. *Replace "tau_K from the length bound at M/2: ../../paper, step 1 and Lemma 3.1 (quoted)." by:*
> tau_K from the length bound: for w in {M,2M}^3 and r <= M/2, log(1 + t_K(M/2;w)) <= (16 D_K(M/2) + D_K(M))/3. Proof: log Z(M/2;w) <= 2^(3+i) log Z(M/2), i the number of sides 2M (double one side at a time); 2M log lambda_1(w) = log Z(2M;w) - log(1 + t(2M;w)) >= 2^(i-3) log Z(2M) - log(1 + t(M/2;w)); combine, and use 256 log Z(M/2) - log Z(2M) = 16 D(M/2) + D(M).

(Check B: 2D version, no violation, largest ratio 0.36.)

**F8. The density o is not the same at M and 2M.** Theorem 1 uses one o in both boxes. In the transfer the data at the periods M and 2M differ (ML1, and h moves by e(M)). *Add to item 4:* "The densities at the periods M and 2M differ by O(e(M)) per cell (ML1, quoted); this adds C M^4 e(M) <= C (M a_K)^4 to Theorem A', which tends to 0 for z < 1." *In Theorem A' replace "e^(-cM)" by* "C (M a_K)^4".

**F9. Small corrections.**
- Section 2: replace "positive kernel, largest eigenvalue 1 after normalisation, simple" by "nonnegative kernel, largest eigenvalue 1 after normalisation, simple". Theorem 4 has a diagonal kernel.
- Section 2, Converse: replace "as rare configurations of the whole box (a metastable vacuum)" by "as rare configurations in which the sum of o exceeds its mean by more than 1/delta, so that at least 1/(2 delta) cells take part, a region of side at least about (2 delta)^(-1/4)". It need not be the whole box, and "metastable vacuum" is an interpretation.
- Section 3: replace "A better path or a better lambda cannot be chosen." by "So convexity alone does not help; whether another path of bare actions avoids the point is not decided here."
- Corollary B': "for ONE large enough K ... <= C (...)" is circular in C. Replace "E_K(M;h) <= C (a_K^(2D) M^(4+theta)) for D near 2" by "16 E_K(M;h) <= 2^(-15), for K >= K_0(theta, z, h-window)"; E_K(M;h) <= C a_K^(2D) M^(4+theta) with a known C gives this for large K.
- Section 4 (e): "E grows as delta^2 M^4" holds for delta M^4 <= 1 only (M^2 in two dimensions); beyond it E stays at log 2.
- Section 4: "sharp" is meant for the exponent; at 3/2 itself with additional logarithms nothing is shown.

## 3. Section 5 against the published text

- *Supplied as cited:* reflection positivity and the chessboard bound for the bare Wilson law [p.260-261]; finite range of the block kernel with shared local tags [p.37-38]; the form (7.4) with disjoint supports [p.44-45]; partition bounds e^(-Cn), e^(Cn) uniform in depth and period [p.197]. For Lemma 2 use, as SHIFT says in section 9, o replaced by its conditional expectation given the bare field: it is bounded by 1, local and gauge invariant, so ||Phi|| <= 1 holds.
- *(G) is absent.* The partition bounds of p.197 are extensive, one depth at a time (of the scalar the page says that the bound "does not compare its values at different depths"); p.213 states that no zero-freeness of an interacting torus partition function is used; section 17 is at fixed period. No comparison of two depths in a growing box was found.
- *(E) is absent.* Word search (susceptibility, metastable, phase transition, exponential moment, spectral gap, uniform in the volume or period, clustering, variational, convex): the hits concern local tests, auxiliary Gaussian or fermion operators, or the later part on QCD. Clustering is proved only inside a chosen vacuum phase [p.391-393]. E_K -> 0 together with the length bound would exclude a second phase, which the abstract leaves open.
- The by-product (Proposition 8 used twice) is correct: Z_N <= e^(C v delta) (Z_K + int e^(X_K)|Xi_N - Xi_K|) <= e^(C' v delta) Z_K, and the same with N and K exchanged.
- Section 8: the O(3) discrepancy L^(-(2-v)K) and the volume condition of the O(4) comparison theorem are as described; the sources were not read whole.

## 4. Own tests (check_ref.log)

- A: four-dimensional tori 1 -> 2, 403 random models with 2 or 3 states, half of them with equalised constant states: no violation. Planted: 1 or 12 in place of 16 E_K fails 49 and 26 times.
- B: Blume-Capel model at its first-order line (J = 2, Delta = 3.975692), one-phase points and in between: no violation. At delta Vol = 1, E/(delta^2 Vol) = 0.437, 0.941, 1.631 for M = 2, 3, 4 (growth M^1.90) against 0.165, 0.163, 0.156 in one phase. Planted theta = 0 fails at the first-order point; dropping E_K fails at M = 4.
- C: Theorem 3 on 500 random pairs and a spin-1 chain at a first-order point: largest ratio 0.64; the integrated inequality holds; without the factor exp(c delta^2 Vol s/eta) it fails. A bound with one third of the shift fails, so the constant is right up to a factor below 2.
- D: Lemma 3, 108 cases: largest E rho/(delta b)^2 = 0.411, Gaussian 0.500, allowed 0.667; planted 0.45 and delta^3 fail.
- E, F: see F3, F4.
- *First runs.* Two of my own planted lines had no power (in A the term 256 delta tau hid the error; in B one row was not violated by "1 E_K") and one bound had a slack; they were replaced as described. No theorem line failed in any run.
