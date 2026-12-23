# Referee 1 on ONE_PLANE.md and STIFFNESS_4D.md

Internal AI referee, separate from the author. Nothing here is a proof of the mass gap. New short proofs below are mine and have not been refereed.
Marks: CERTIFIED = I redid the argument and found no gap. FALSE = a counterexample is given. NOT JUSTIFIED = the text does not prove it. CHECKED = my own floating-point or Monte Carlo program.
Programs: check_one_plane.py (16 of 16), check_stiffness.py (9 of 9), check_o4_mc.py (8 of 9 lines pass; the ninth is inconclusive, section 3.5). Each contains planted wrong statements. Logs beside them.

## 0. Verdict

| Statement | Marked | Verdict |
|---|---|---|
| ONE_PLANE Theorem 1 | PROVED | CERTIFIED |
| Theorem 2 (T >= 3) | PROVED | CERTIFIED. Remark (iv) on T = 1, 2 is wrong in detail (2.3) |
| Theorem 3 | PROVED | CERTIFIED as an identity for M(eps). But M is not the limit b -> infinity of the periodic theory (3.1) |
| "Q/P(0) is about 1/b" | CHECKED | FALSE as a law: it is (3/16) T^2/b^2, that is (1/16) log(368 T^2)/b (2.2) |
| Sign of Q | CHECKED at six points | True for all b > 0 and all T: short proof in 2.2 |
| Column estimate, table of eps_c | GUESSED | Arithmetic reproduced. The recipe counts states that gauge invariance excludes; the values are too low by 0.25 to 0.45 within the same recipe (3.2) |
| eps_c = (1/(2 pi)) log b - (1/pi) log log b + O(1) | not marked | FALSE for the document's own recipe: there is no log log b term (3.3) |
| "the test certainly fails somewhere on the path" | stated as fact | NOT JUSTIFIED (3.4) |
| Monte Carlo "of the mechanism" | CHECKED | The numbers are right. They test a loop correlator, not the box number (3.5) |
| Exchange of sides, "obeys a ladder", "no saving for (Tr)" | GUESSED | Need a second box number (1), and the conclusion for the route does not follow (4) |
| STIFFNESS (P1) | PROVED | CERTIFIED. "Literally in 4D SU(2)" is not (3.1, 5.1) |
| (P2) | PROVED | Partition function and centre statement CERTIFIED. "All gauge-invariant expectations" is FALSE as printed (5.2) |
| (P3) | PROVED | Identity and direct bound CERTIFIED. "Items 2 and 3 of O4.md, without change" and "(P3) gives h <= C" are FALSE (5.3) |
| (P4) | PROVED | CERTIFIED, but the bound reads 0/0, not 0 (5.4) |
| (S4) | GUESSED | **FALSE as printed**, for every delta > 0, C, h_0 (6) |
| What (S4) would give | GUESSED | Not Form 3. A repaired version with three further inputs would give Form 2 (7) |

## 1. ONE_PLANE: the box number when the couplings depend on the direction

The definition (time side T in direction 1) is sound: the transfer operator in every direction is positive for non-negative couplings. What is lost is the step from one passing box to larger boxes. weak-target/TARGET.md Theorem 2 needs Z to be a function of the SET of sides. Here only 1 <-> 2 and 3 <-> 4 are symmetries.
*Example.* Coupling b on (1,2), b' on (3,4), zero on the mixed planes. The number with time in direction 1 does not contain b'. The number with time in direction 3 is 4T^2 [2 log Z_2(2T^2;b') - log Z_2(4T^2;b')], above 1/46 for T below about (b' log(368 T^2)/3)^(1/2). So a pass in direction 1 alone gives no gap in direction 3.
**Repair (proof).** Let P_in, P_out be the box numbers with time in direction 1 and 3. If both are <= 1/46 at T, both t's (weight of excited levels) decrease to 0 along 2^k T. Proof: double side j while time is i, other sides w'. Reading everything with side j as time, 2F(1,4) - F(2,4) = 2 p_i(1;2,w') + 2 h_j(2;2,w') - 4 h_j(2;1,w') + 2 h_j(4;1,w') - h_j(4;2,w') <= 4 h_i(1;2,w') + 2 h_j(2;2,w'), and t_j(2;2,w') <= t_j(1;2,w')^2. So (1+t)^2/(1+t^2) <= (1+u)^4 (1+u^2)^2, u = the larger t of the previous stage; without the last factor if i <-> j is a symmetry. For time 1 double sides 3, 4, 2 in this order; then t <= 0.01099 goes to at most 0.01046 after one doubling (CHECKED), and the fixed point is P = 1/44.4. QED
P_out = 0 at eps = e34 = 0, P_out = 0 in M(eps), and P_out has no term up to order eps^4 for T >= 3 (the layer area is 4T^2 in both boxes, so the tubes cancel).

**Replace the paragraph "If the time direction is 3 or 4 ... nontrivial case." by:** "With direction-dependent couplings there are two box numbers: P (time in direction 1 or 2) and P_out (time in direction 3 or 4). The passage from one passing box to all larger ones uses the exchange of sides; it holds if both are at most 1/46 (referee1/REPORT.md, 1) and is not available from P alone. At eps = e34 = 0, P_out = 0. For eps > 0 this text studies P only, so 'passes' below means that P passes; it does not by itself give a gap on larger boxes."

## 2. ONE_PLANE: base line and order eps^4

**2.1 Theorem 2.** I redid the count: 2T^2 x 8T^2 tubes in box T, 4T^2 x 8T^2 in box 2T, each eps^4 g^2/256, hence Q = (T^4/8)[g(2T^2)^2 - g(4T^2)^2]. The list of even sets with at most four plaquettes was enumerated by machine for T = 3, 4, 5, 6 on both boxes: only unit squares and straight strips of length 3 or 4 close. Apart from repeated plaquettes, an even set with a (3,4)-plaquette has at least six elements. "Every e34" must read "e34 = 0 or e34 = eps"; for a fixed nonzero e34 the unperturbed measure is another one.
T, P(0) and Q at b = 10^2, 10^4, 10^6 are reproduced by a second method.
**2.2 Size and sign.** With r_n close to exp(-(n^2-1)/(2b)): Q/P(0) = (3/16) T^2/b^2 (1 + o(1)); b Q/P(0) = 0.746, 1.053, 1.357 against 0.750, 1.053, 1.357 from this formula. At the least passing size T^2/b = (1/3) log(368 T^2), so b Q/P(0) grows like (1/16) log b (1.806 at 10^9, 2.25 at 10^12) and T/b^(1/2) grows too (3.10, 3.47).
*Q > 0, proof.* g(A) = sum p_n rho_n with p_n proportional to r_n^A and rho_n = 2 (log I_n)'(b) - 2/b. rho_n increases with n because I_(n+1)/I_n increases with b (standard); r_n decreases with n. A larger A moves the weight to smaller n, so g decreases in A; and g > 0. QED
**2.3 Remark (iv).** For T = 1 the formula fails at order eps^2. For T = 2 the second-order term is a multiple of <chi(P_a)><chi(P_b)> = 0; the failure starts at order eps^4.

Replacements:
- Head, "its box test passes at a size of about 2 to 2.7 sqrt(b'), for every b'": "its box test passes from the size T = (b' log(368 T^2)/3)^(1/2)(1 + o(1)) on, that is 2.0, 2.4, 2.7 times sqrt(b') at b' = 10^2, 10^4, 10^6".
- Answer 1 and the end of section 3, "about 1/b": "Q/P(0) = (3/16) T^2/b^2 (1 + o(1)); at the least passing size this is (1/16) log(368 T^2)/b". Drop the check "b Q/P(0) stays bounded" in exact.py; it is false for large b.
- "Q > 0 at all six points computed", and section 7 "Sign of Q": "Q > 0 for every b > 0 (proof: referee1/REPORT.md 2.2, not refereed)".
- (iv), third sentence on: "For T = 1 this gives layer-dependent terms, Polyakov-loop correlators, already at order eps^2. For T = 2 the order eps^2 term vanishes by (o), and such terms appear at order eps^4."

## 3. ONE_PLANE: the corner and the location of the failure

**3.1 M(eps) is not the limit of the periodic theory (most serious point of this document).** On a torus, b -> infinity gives flat layers averaged over their holonomies, not U_1 = U_2 = 1. This average is not a detail:
- By the document's own proof of Theorem 2, (i) and (iii), a strip of T mixed plaquettes around the time circle contributes <chi(P_a)><chi(P_b)> = 0 at every b. In M it contributes. At T = 3: P_M = 54 eps^3 + ..., while Theorem 2 says that P has no eps^3 term. In general P_M has the term 32 T^3 4^(1-T) eps^T from these strips.
- *Reason, for every b (proof).* The gauge transformation equal to -1 on one layer at one time slice fixes all layer links and changes the sign of the links of the four columns that touch the layer. So a gauge-invariant state is even in these four columns together, for every layer. One particle in one column is excluded. The lowest allowed states are two particles in one column, or one in each of the four columns around a (3,4)-plaquette. QED
- At large x the document's P_O4 = 8 e^(-x) (2x/pi)^(1/2) is exactly the contribution of the excluded one-particle states.
M is the exact limit b -> infinity at a fixed finite lattice when directions 1, 2 have free ends (then flat layers are pure gauge). The opposite order, large boxes at fixed b, is not described by M beyond the length b^(1/2).

**3.2 Effect on the table.** I reproduce all six eps_c to 0.001 from the stated recipe. Keeping only allowed states in the same dilute picture, P is about 8T^2 (2x/pi) e^(-2x) (MODEL; the string between the two particles and their scattering are neglected). Then x = 6.9 to 12.6 in place of 15.6 to 26.6, and eps_c = 1.68, 1.85 (b = 10^2), 2.46, 2.61 (10^4), 3.20, 3.35 (10^6). There 1/(m^2 b) = 0.08 to 0.29, where the measured departure of the loop rate from M (3.5) is already roughly 15 to 40 per cent. So these values are not reliable either; they show the size of the error. The leading law (1/(2 pi)) log b is unchanged and remains GUESSED. "eps_c rises by at most about 0.05" is wrong.

**3.3 Asymptotic formula.** The recipe gives pi eps_c = log T - log x + (1/2) log eps_c + O(1), and log T = (1/2) log b + (1/2) log log b + O(1). The log log terms cancel: eps_c = (1/(2 pi)) log b + O(1). CHECKED with the recipe for b = 10^2 to 10^80: the difference goes from 0.70 to 0.82; the printed formula would need a drift of about -1. Also x - 2 log T = 9.2 to 9.5 in the table, not 6.

**3.4 "So the test certainly fails somewhere on the path."** The growth (3/2) log b is proved for one fixed box and b above some b_0(box) that is not explicit. Here T grows like (b log b)^(1/2), and the base passes only for b below about T^2/4, so the two ranges are not known to meet. LADDER Corollary 2 gives the failure at (b,b) relative to the construction, along its couplings only, and with e34 = eps.

**3.5 The Monte Carlo.** All table entries agree with the run files. My own O(4) program gives 1.106(10), 0.591(6), 0.274(3) for the flat-layer column, against 1.0908(53), 0.5927(42), 0.2735(16).
- *What is measured.* A 1 x r loop with its short side in direction 3 is the propagation of a state with two external charges, at the two ends of the short side. That sector does not enter Z or P. The runs support "the transverse links are close to O(4) fields for m^2 b >> 1". They do not test the box number, 8T^2 P_O4, or eps_c.
- *The masses.* log W(r)/W(r+1) of a point-to-point correlator contains about 1/(2r+1) from the prefactor r^(-1/2). The mass from the zero-momentum correlator is 0.945(26), 0.498(10), 0.213(6). It agrees with the box-level masses 0.89, 0.49, 0.21 of O4.md within 2.2 standard errors. So the "15 to 20%" is this prefactor, not a second definition, and it moves eps_c by nothing.
- *First failed check (eps = 1.8, b = 160).* It does not contradict convergence to M at fixed eps. In units of the true mass the nine excesses follow one increasing curve in 1/(m^2 b): 1, 3, 6, 19, 17, 18, 46, 60, 144 per cent at 0.007, 0.025, 0.028, 0.10, 0.11, 0.14, 0.40, 0.55, 2.2. The failed point sits at 0.14, not 0.08. It means that M is good only for 1/(m^2 b) well below 0.1, and the corrected failure points lie at or beyond that limit.
- *Second failed check (planted model).* No bearing on the claims about the theory. It does show that the 5 per cent test at eps = 1.4 cannot separate M (0.593) from a wrong model (0.607); the value at b = 160 is 0.606. So that "passed" check has little weight.
- My test "the lowest even state is above one mass" passes at eps = 1.0, 1.4 and is inconclusive at 1.8 (2.8 standard errors). The argument in 3.1 does not use it.

Replacements:
- Verdict line, "the corner identity": "an exact identity for the auxiliary model M(eps)". "Monte Carlo of the mechanism": "Monte Carlo of a loop correlator".
- Answer 2: "**Where it fails (GUESSED): at eps of about (1/(2 pi)) log b plus a constant of order one, far below eps = b.** The links in directions 3 and 4 are SU(2)-valued fields along the (1,2) layers. For flat layers with trivial holonomy they are 2D O(4) models of coupling eps (Theorem 3), with correlation length about e^(pi eps). In the gauge theory only states even in the columns around each layer occur, so the lightest one has about twice the O(4) mass, and the test fails when the box is about 7 to 13 correlation lengths. This gives eps_c of about 1.7 to 1.9, 2.5 to 2.6, 3.2 to 3.4 at b = 10^2, 10^4, 10^6, with corrections of the layer gauge field that are not small there."
- Answer 3, first sentence: "Monte Carlo (section 6) shows that the 1 x r loops of the mixed planes approach the O(4) two-point function when 1/(m^2 b) is small. It does not test the box number or the location of the failure."
- Section 4, last two sentences of "Relation to the real theory": "On a torus the limit b -> infinity is an average over the holonomies of the layers. It removes all states that are odd in the columns around a layer, in particular the one-particle states that dominate P_O4 at large x. So 8T^2 P_O4 is not the transverse part of P (referee1/REPORT.md 3.1)."
- Section 5: add the columns "even states only: x, eps_c" from check_one_plane.log; "The required x grows like 2 log T + 6 ... + O(1)" becomes "In the recipe with one-particle states x = 2 log T + 9.2 to 9.5; in both recipes eps_c = (1/(2 pi)) log b + O(1), without a log log b term".
- Section 5, last paragraph: "GUESSED: the box also fails at the uniform end point. For a fixed box and b -> infinity this is proved, but not for T of order (b log b)^(1/2). Relative to the construction it holds along its couplings (LADDER Corollary 2), with e34 = eps."
- Section 6, "Reading": delete from "So M overestimates" to the end of the paragraph; put "The correction is a function of 1/(m^2 b) within the errors. It is 18 per cent at 0.14."
- Section 6, "Side remark": "The rates above contain about 1/(2r+1) from the prefactor of a point-to-point correlator. The masses are 0.945(26), 0.498(10), 0.213(6) (referee1), in agreement with O4.md 4.2." The column "O(4) corr. length" becomes 1.06, 2.01, 4.70.
- Section 7, "Estimate of eps_c": delete the 0.06; "neglects the layer holonomies" becomes "neglects the layer holonomies, which shifts eps_c by 0.25 to 0.45".

## 4. ONE_PLANE: what follows for a path to the uniform action

Neither "thin sliver, nothing beyond" nor "no saving for (Tr)" follows. The text follows one path, from (b,0) to (b,b) at T between T_0 and 2T_0, T_0 of order (b log b)^(1/2). The route of LADDER Revision 1, item 5, fixes one T at least as large as the passing size at the uniform end point b_K, which is exponentially large in b_K. Base points for that T are all b_12 up to about 3T^2/log(368 T^2).
"Above the 0.172 the project needs" compares different quantities: 0.172 is a rise of the uniform coupling; 0.20 is a rise of eps at fixed b, and at fixed b it can last only about three doublings (from T/x to b^(1/2)).
**Replace Answer 4 by:** "**For the route (LADDER Revision 1, item 5).** The estimate covers only mixed couplings with e^(pi eps) below about sqrt(b_12), and only P, not P_out. In that region the boundary is eps of about (1/pi) log T. The path that matters keeps T fixed at a size that passes at the uniform end point b_K. For it nothing is excluded and nothing is gained here: whether every point between the corner region and (b_K, b_K) passes in both directions is open. (MODEL: with log T = C_0 b_K and the largest possible b_12 the corner region reaches eps = (C_0/pi) b_K = 0.86 b_K.) The rate 0.20 per doubling is not comparable with the drop 0.172 of the uniform coupling."

## 5. STIFFNESS_4D: the proved pieces

**5.1 (P1)** CERTIFIED (also checked on random fields; without U_1 = U_2 = 1 it fails). Two consequences are wrong.
- *"Literally".* (P2) holds for every b_12 < infinity as well, so on a periodic box the response to a continuous twist of all four columns around a layer is exactly zero at every finite b_12. In M it is the sum of four O(4) stiffnesses. So the value in M is not reached as b_12 -> infinity on a periodic box. The gap of M in the vector channel is not a gap of gauge-invariant states (3.1).
- *"Constant field strength F_13".* A twist (Y,Y') of a column is the constant link background U_1 = e^(theta Y) on one layer and e^(theta Y') on the next. Its field strength on a plaquette is theta (Y - V Y' V^(-1)) to first order. For Y = Y', V = 1 it is zero, but the O(4) stiffness treats Y and Y' symmetrically and does not vanish there.
Replace Answer 1 by: "**In an auxiliary model, exactly (P1).** If U_1 = U_2 = 1 is imposed and the (3,4) coupling is zero, the links in directions 3 and 4 are independent 2D O(4) models of coupling eps, and [S] applies to them. This model is the limit b_12 -> infinity only with free ends in directions 1 and 2. On a periodic box the limit averages over the holonomies of the layers, a continuous twist of all columns around a layer then does nothing (P2), and one-particle O(4) states are not gauge invariant (referee1/REPORT.md 3.1). The stiffness is the response to a constant link background on the two layers next to a column." In section 1, "a constant field strength F_(1 nu) ... by the response of the free energy" becomes this last sentence; "That this is the sector that matters is GUESSED" becomes "For the box number this sector alone gives a wrong answer".

**5.2 (P2).** The change of variables is correct for any couplings, so Z is unchanged. Expectations are unchanged only for observables built from the twisted links U_l Omega. CHECKED on a 2 x 2 torus: Z equal within errors; the plain plaquette on the slice is 0.351 without and 0.072 with the twist; built from twisted links it is 0.353(1).
Replace "Then its partition function and all of its gauge-invariant expectations equal those of the untwisted theory" by "Then its partition function equals that of the untwisted theory, and so does the expectation of every gauge-invariant function of the twisted links. This holds for every choice of couplings, also direction-dependent ones".

**5.3 (P3).** The identity and the bound (sum |X_l|)^2 per plaquette are correct (each plaquette inside a wall must be given to one cell). But X lives on outer links only. Then cells that do not touch the outer walls contribute nothing, and the others see a field that is not of the constant shape. In O4.md item 3 every cell sees the same constant twist; that is what makes it a recursion.
- The identity is also true with X extended to the inner walls, because W_in -> W_in e^(eta X) preserves Haar measure. Then a cell at distance x_1 sees the constant shape plus a constant potential proportional to x_1, which is a gauge direction for flat walls only. This is where the 4D argument stops.
- The direct bound is not "at most b": for the constant shape its ratio to the classical value grows linearly in L (6.3, 18.2, 45.9 at L = 2, 4, 8 with wall plaquettes; 1.0, 2.7, 6.0 without).
Replace the last sentence of (P3) by: "This has the form of items 2 and 3 of O4.md, but it is not a recursion for one functional: with X on outer links the inner cells do not see a constant twist. The direct cost, divided by the classical value of the constant shape, is bounded by a constant times L, not by a constant." Table row 2: "identity PROVED; bound of order L, not of order 1". Row 3: "identity PROVED; the recursion for H is missing". In Answers 2, delete "holds exactly" and "as in O(4)"; Answer 5, "Of the ten facts [S] uses, eight have a 4D counterpart" becomes "Of the ten facts, items 1, 2, 6, 7 (for positive couplings) and 10 carry over; items 3, 4, 5 and 8 each lack a step".

**5.4 (P4).** delta_Y f = 0 and also delta_Y log rho = 0, so the bound is 0/0. Replace "gives zero for f" by "is empty (0/0) for f".

## 6. STIFFNESS_4D: (S4) is false as printed

**6.1 The sup over walls, with a fixed shape X, grows with L. Proof.** Read h with b counted once (6.2 (c)). Take W pure gauge, W(l) = g(x) g(y)^(-1). Then H_c(W;X) = H_c(1;X'), X'_l = g(y)^(-1) X_l g(y). Let X_l = theta x_1 Y on links of direction 2, and let g be 1 or a rotation with Y -> -Y, alternating in x_1 (centring x_1 changes nothing below). As b -> infinity H_c/b tends to the least value of sum_p |dA|_p^2 with A = X' on the walls.
On the face x_3 = 0 the wall plaquette (1,2) at x_1 has flux theta (2x_1 + 1). The five other faces of the unit cube standing on it have the same total flux, so they cost at least theta^2 (2x_1+1)^2/5. A fixed fraction of these cubes is disjoint. The sum is at least c theta^2 L^5, while the constant field has N_L <= C theta^2 L^4. So liminf over b of h(L;b) >= c L. By the bound in (P3), h(L;b) <= C L for all b.
Now fix l and any delta >= 0, C', h_0. Choose k_0 with c l^(k_0) > h_0. For every k > k_0 and b >= b(k), all sizes l^(k_0), ..., l^k satisfy h >= h_0, so (S4) gives h(l^k) <= C l^(k_0) + (k - k_0) C'/b^2, against h(l^k) >= c l^k. Contradiction for large k. QED
CHECKED on closed cells, L = 2, 3, 4, 5, 6, 8, with centred x_1 and a sign alternating in every coordinate: ratio 6.3, 11.7, 17.8, 24.2, 30.8, 44.3 (with wall plaquettes), 0.67, 0.88, 1.38, 1.88, 2.40, 3.42 (without). So warning (a) is not a risk but a fact, and it happens already on flat walls.
**6.2 Three more defects.** (a) "For all l": h >= 0 always (the flow W -> W e^(eta X) preserves Haar measure on the wall links, so the second derivative of Gamma_c along it has average zero over W, and its sup is >= 0), while the right side tends to -infinity with l. (b) "As long as h(L) >= h_0" stops at b_eff = h_0 b, which is still weak coupling; it must be b h(L) >= H_0. (c) b is counted twice: "classical value of H_c" already contains b.
**6.3 Normalisation (the "CHECK not done").** The constant field solves the lattice equations, so the classical value is b theta^2 times the weighted number of (1,2) plaquettes. With plaquettes in walls weighted 1/2, and 1/4 where two walls meet, this is exactly b theta^2 L^4, independent of L for theta = 1/L^2. With weight 1 it is (1 + 1/L)^2 times that.

**Replace (S4) and the two lines before it by:** "Let b N_L(X) be the classical value of H_c at W = 1 (wall plaquettes weighted 1/2 or 1/4), h(L;b) = sup H_c(W;X)/(b N_L). The sup is over walls W and over X in a set A(W) with A(W^g) = g A(W) and A(1) = {constant field strength}. **For walls that are not flat A(W) is not defined here; with a fixed X the statement is false** (referee1/REPORT.md 6.1). **(S4'), GUESSED, incomplete.** For a suitable A(W) there are delta > (2/3) c1, C, H_0, L_0, b_0 such that for b >= b_0 and L = 2^j L_0: h(L_0;b) <= 1 + C (log b)/b and b h(2L;b) <= max(H_0, b h(L;b) - delta log 2 + C/b)."
[S] proves less per step in 2D, a loss C log b with l = exp((h log b)^(1/2)); a version with that loss would be the closer analogue and gives the same exponent.

## 7. What (S4') would give

- *The constant.* (2/3) c1 = 0.2477 per unit log l, 0.1717 per doubling: correct, and it is the condition of Form 2: 1/delta < (3/2) C_0 = 4.0376. It needs the start value h(L_0) = 1 + o(1); with h(L_0) = s the exponent is s/delta.
- *Which form.* **Form 2** (length bound), if three inputs are added: (i) the set A(W) and the start value; (ii) a step from b h <= H_0 to decay. "Coarse links almost Haar" does not follow: the response to moving a single wall link stays of order b at every L, so coarse variables must be defined first; (iii) from decay to the trace bound of (c) for all n with a polynomial prefactor; PAPER section 3 says that a gap alone is not enough. Form 1 then follows as in PAPER 7.2.
- *Not Form 3:* (S4') compares two sizes at one b and does not say that a box passing on [0,b] doubles to one passing up to b + d.
- *Not equivalent to any form.* Nothing gives (S4') from Forms 1 to 3: they concern periodic boxes, (S4') the worst fixed wall. With (i) to (iii) it is stronger than Form 2; without them no implication is known in either direction.
- *"With delta > 0 alone a lattice gap at every b"* needs (S4') and (ii) for every b, not only b >= b_0.
- *Where it fails.* SU(2) with X fixed (section 6). U(1): no drop (MODEL for the one-loop constant; masslessness QUOTED). Five dimensions: b N_L grows like L (MODEL). CORE Theorems A, A', H: not tried in the document. Those failures are discrete (a broken sign, a Z_2 flux), which a second derivative in a continuous direction does not register by itself, so step (ii) must use the uniform Wilson action. The 3D model I2: not decided, as the document says.
Replace "What it would give" by: "(S4'), a step from b h <= H_0 to decay on the scale of the cell, and the passage from decay to torus traces would give Form 2 of the paper with exponent 1/delta. Each is open. It would not give Form 3, and no form is known to imply it." In section 5, delete "Passed, relative to [S]" for the corner: there the coupling is eps, the one-loop rate is 1/pi, and 0.2477 is not its threshold. Add: "The filters A, A' and H of CORE.md were not tried."
The budget paragraph is marked as a guess; its arithmetic (12/11, 10/11, 0.338) is right.

## 8. Guesses and labels, index file

Labelled correctly: table of eps_c, relation of M to the real theory, items 4, 5, 8 of the ten facts, budget. Not labelled: "certainly fails" (3.4), the log log formula (3.3), "(P3) gives h <= C" (5.3), "literally" (5.1). The figure 7e-12 for Shen is supported by the related-work page that was read. That page describes the result as exponential decay of plaquette correlations with free boundary conditions and a unique infinite-volume state; replace "proves a volume-uniform gap" by these words. It is not a statement on periodic boxes.
leads/README.md, first row: "corner identity (box number = 8T^2 x O(4) box number)" becomes "identity for an auxiliary model with U_1 = U_2 = 1, which is not the periodic limit"; "a tiny effect (Q/P of order 1/b)" becomes "(Q/P = (3/16) T^2/b^2)". Second row: "the O(4) model sits exactly inside 4D SU(2) in the anisotropic corner" becomes "... inside the model with U_1 = U_2 = 1"; "Open statement (S4) needs ..." becomes "(S4) as printed is false; the repaired form is incomplete".

## 9. Not covered
[S], [E] and Shen's paper were not opened. The full anisotropic Monte Carlo program was read, not rerun; only its flat-layer column was recomputed. The values "even states only" are a dilute-gas estimate, not a measurement.
