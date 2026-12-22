# Referee report on ML2_PROOF.md (field normalisation on two periods, moving target, independence of the periods)

Referee 1, 22 Dec 2026 (+04), 14:07. Adversarial reading against cym.txt, page numbers as in the file. The document was not edited; check_ml2.py was not opened.

## Verdict

**No false step found** in sections 1-7, relative to the text (its Theorems 7.1, 17.4, 19.1, 21.2, 22.4, 29.2, Lemmas 21.3, 21.4, 22.2, 23.2, Props 17.7, 17.8, 34.1), to ML1 with section 12, to B_PROOF (P1, P2, B1, B2) with section 10 and to
COVER 5.2-5.4. The text's own estimates were not refereed. Four places need a repair; I prove all four below.

- **R1 (read-off 1, the most serious).** As written it needs source bounds for complex ||x|| < 1/2. The text does NOT state them: p.342 stops at "interactions in the 1/4 balls", and p.211 says "The source input is at real vacuum parameter". The larger ball is not needed.
  The displayed bounds put every trajectory in the 3/16 ball, so disks of radius 1/16 stay inside the ball of p.342. The constant 4 in Lemma 3.2 becomes 16, the 8 in g_m becomes 32, and nothing else changes. The x-part also follows from (21.13) at real vacuum (R1c).
  What stays on prose: the disk in the coupling z (p.342-344).
- **R2 (section 7.5, "Without ML3").** COVER Theorem 4(b) is for periods 2^k R_0. The paragraph claims all admitted periods. True, but it needs (L4) for real exponents.
- **R3 (Theorem 2).** "R above the period minimum of Theorem 29.2" stands in the proof, not in the statement.
- **R4 (hypotheses).** The one schedule must also carry the extra delays and the larger beta-bar of Prop. 34.1 [p.340]. Add this to S'.

Scope of Theorem 3 after repair: q = 1, box test (6.1) assumed, one fixed schedule with fixed reference levels and beta-bar. It is a conditional theorem; (6.1) is open.

## R1. Read-off 1

**(a) Margin, from displayed estimates.** Claim: after one more delay of the kind allowed on p.196, every x_m of an admitted trajectory has ||x_m|| <= 3/16.
Proof. (Here vp is the ratio t/g and w = e^{-vp^{1/5}} the forced cap [p.45].) ||E'|| <= C_J eps_step + C_L(1+r+vp+Y)^C (t')^3 [p.189], eps_step = (C_J/L + eps_L(g)) delta + C_L(..)[g^3 + ..] [(15.6), p.185]. The inherited contraction "after the fixed factors in (15.6) and 15.1" is required "to be below 1/8" [p.195], and delta <= delta' because
the hatted coupling grows towards the coarse end. All other terms are o(delta') under delay. ||K'|| <= e^{-c_L vp^2} [p.189] is o(w'), since w' = e^{-vp'^{1/5}}. Startup: O(C_L(..)g^3) = o(delta_N) and stronger forced suppression [p.216]. So the norm is <= 1/8 + o(1). QED
Truncation to small labels and transplant do not increase the norm (ML1 2.5). So x^s, x'' and the segment between them lie in the 3/16 ball.

**(b) Lemma 3.2 repaired.** p.342: "With all parameters of steps in the disks of Theorem 19.1, and interactions in the 1/4 balls, the fixed-placement one-source transfer, Theorem 21.2 and Lemma 22.2 ... can be used with their same bounds ..., also holomorphically"; p.343: "parameter holomorphy on slices"; p.344:
"This proves the asserted complex version of Theorem 21.2". The bounds are for all such (z,x), not only on the trajectory, which is what the comparison at (z', x'', eps') needs. Cauchy with radii 1/16 in x, r_m in z, 1/2 in eps gives 16 Omega. In 3.3 the Omega-terms become 32 K_{m-1} Omega_m;
the y-factor 1/3 is unchanged. (4.2) changes only in K. The free eps is harmless: the reset acts on "the marker-free part of the additive bulk" [p.237], so eps touches no coordinate and no regular source output, only forced ones, through |alpha + eps| <= C_L + 1 [p.188].

**(c) The x-part at REAL vacuum, from (21.13).** Let x_u = x_0 + u h be real, in the ball. Give each site y a marker lambda_y carrying the labels of h anchored at y, and lambda_s the source (c,Rem), M = |c| + |Rem|. Lemma 21.4 allows one marker per translate, with any number of them, and asks for no vanishing readout.
The rooted mass of h at y is <= (delta + w^{1/2}) ||h||. Take rho_y = bg^2/((delta + w^{1/2})||h||) and rho_s = bg^2/(C_J M); then Theta <= bg^2, and (21.13) rooted at s, terms T = {s,y}, reads
 sum_y ||F'_{s,y}|| <= p bg^2/(rho_s rho_y) <= 2 C_J p bg^{1/5} M ||h||      (delta = bg^{11/5}).
The left side bounds the u-derivative of the unextracted regular source outputs: differentiating term by term replaces one vacuum occurrence by an occurrence of h, and the marked terms on one support add up to that derivative. With (21.2) the same bound holds for coordinates and regular remainders, times L^D.
So for these the Lipschitz constant in x is <= bg^{1/8} after delay, better than Lemma 3.2 claims. For forced outputs one also differentiates the attachments; these are linear in F_i(1), B_i, eps, and have site-hit derivative <= p(delta + w^{1/2})||h|| by the same bound and (21.18); the merger tree of p.237-238 then applies. QED
No complex x is used. The one step that is not a displayed formula is the regrouping of marked terms with equal support.

**(d) What rests on prose, and what is lost without it.** The z-derivative. The base action and the block kernel carry z globally, so markers on the fine density do not reach it. Its support is p.213-215 and p.342-344. (Expected real-variable route, NOT written out: d/dz in the physical coordinate costs p/z per
component: fixed Gaussian moments, exponents already in the envelope, energy times e^{-z energy}. This is far below 1/r_m.) If p.342-344 were rejected, Theorems 1, 3, 5 would be unproved, because qualitative continuity cannot beat the factor X^{D+1}. Theorems 2 and 4 would stand: they use only convergence on fixed inputs, or nothing from the text.

## R2. Real side ratios (section 7.5, last paragraph)

**(L4') Let Phi(b) = sum_{k<=K} C_k z_k^b, z_k in [0,1], |Phi| <= M at b_0,..,b_0+K-1. Then |Phi(b_0+m)| <= 3^{ceil m} M for all REAL m >= K-1.** Proof. Newton interpolation of g(z) = z^m at z_1..z_K: the divided difference of order i <= K-1 is g^{(i)}(xi)/i!, which lies in [0, binom(m,i)] since m >= i; the Newton product has
coefficients of absolute sum <= 2^i; and sum_i binom(m,i)2^i <= 3^{ceil m}. QED (It fails for non-integer m < K-1; tested.)
With (L4') the Step Lemma holds for real transverse sides b in [q+K-1, 2B]: (i)-(iii) there hold for real b >= q, and time sides stay integers. Use the unit l' = 2^{k'} L with R/l' in that range, one side after another. The tail on the cube R is then <= A' A^{-6} zeta^{2^{k'}}, and lambda_{q+1}/lambda_1 <= (A' A^{-6} zeta^{2^{k'}})^{1/(q l')}.
So COVER Theorem 4(a) applies to every admitted sequence, with every m below log(1/zeta)/(q R_0), hence with that value (its second condition is (L2), since R/4 >= q l'). Theorems 4, 5 and Prop. 7.5 do not need this: 7.2 uses sums only, and 7.3 kills the extra levels on real shapes.

## R3, R4. Statements

R3. At a fixed period use Corollary 29.4 [p.326: "Fix any prescribed period R"], or (23.12) and (23.17) at generic positions, uniform in admitted R; the hypothesis then disappears. Theorem 3 uses R_1 large and is not affected.
R4. p.340 allows "additional finite stage delays and a larger initial target". P1 (uniqueness of the trial), R1(b) and Theorem 2 all use Prop. 34.1, so one schedule and one beta-bar must meet S, S', these delays and the delay of R1(a). All are of the finite kind of p.196.

## Step by step

| Step | Verdict |
|---|---|
| (1.1); (1.2)-(1.4) | Correct [18, 202-203, 227-229, 246-248]. The full nonunit and unit vector is covered by (22.4). (1.3) third line is imposed on p.267, not on p.246 |
| Prop. 2.1, S1-S9 | Correct [224, 228, 230-240]. Every query is in the support [232-233]; the isolated term uses no-hole data [231, 240]; (21.21) is labelwise [238]; the s = L^{1/3} split depends on the cover number, equal on both tori |
| "What sees the period", P1-P4 | Complete, as far as I can find. Looked for others: reference levels m_d and weights t_m are schedule data, no period [22, 246, 260]; B_tri uses A_0 on the cover [225-228]; the vacuum scalar multiplies the whole marked density, the source constants go to the unit coordinate through labels (P1); units a_0 = 1;
  null labels are defined from S after the limit [19]; other anchors, reflected and conjugated copies are literal transforms at both periods [18, 247], and N_{N,R} N_{N,R'}^{-1} commutes with them; a_N Z/RZ has the same blocking hierarchy at the origin for every R |
| Lemma 3.1 | Correct. (21.13) includes the generated coordinates [231 (3)], the exponent list contains a_in + 20 [229], and it is homogeneous in the singleton |
| Lemma 3.2 | Correct after R1, constant 16 |
| Lemma 3.3 | Correct. Identity and the three groups of terms re-derived; y-factor exactly (1.3) third line; top: only the complement of the stencil indicator merged with start labels [248], so y_N = 0 |
| (4.1), Theorem 1 | Correct. Condition number <= X_m^D prod(2C_i)^2 = X_m^{D+o(1)}. Exchange of sums gives sum_j j X_j^{D+1} g_j; vacuum part sum_i i theta_i sum_{j<i} j X_j^{D+1}. Uniform in N and R', since only X_j >= 3^{j-1} is used. Both maps are invertible by Lemma 22.2 at their own period.
  The family and D are fixed first; K depends on them |
| Theorem 2 | Correct after R3. Target enters only through beta_0 [201]; rules and alpha^N come from the hatted sequence [340]; source maps converge from strong convergence of the vacuum at the fixed level [267-268]; denominators bounded on the band [197, 254]; bounds uniform in the target [345]. Diagonal argument correct.
  The second route is also correct and shorter |
| Theorem 3, step 0 | Correct: B2 on the compact interval gives one threshold; beta_N(R;beta-bar) = beta_N(R_0;b') |
| step 1 | Correct. With R_1 = 2^k R_0 every move stays in one window [2L,4L], so the gap of B_PROOF 6.2 does not arise; the index can be k+i-1, k+i-2 is safe. Lengthening: z' <= z (1+S)^{1/#cells} re-derived; mixed boxes contain the smaller cube. Cells: R/(2a_m) is even |
| steps 2-5 | Correct. Order: N first at fixed R, R_1 (finitely many cubes), then R through all admitted periods at fixed R_1, then R_1. C_X does not depend on R_1. The limit b_N -> phi_R(beta-bar) needs exactly the moving-target form |
| Lemmas 7.1, 7.2 | Correct. Directions one after another, inputs with the earlier sides already large; both signs in 7.2 re-derived, 9 log Q/(a-1) |
| Consequence, 7.3, 7.4 | Correct. Symmetry of Z plus monotonicity in time. (2-d)d <= q - s_2 + tau, and s_2 >= S_{k+1} e^{-C kappa} |
| Theorem 4 | Correct. m is an integer because sum x(1-x) -> 0; (T_m) from the converse of (L2) |
| Theorem 5 | Correct. l_K in (R/8,R/4] keeps the time 3 l_K inside [l_K,R]; delta_i <= 1/2 below K follows by induction from S_i >= S_{i+1}e^{-C kappa_i} |
| Prop. 7.5, ML3 | Correct as an implication. The sup over b inside limsup_N is needed and is stated. ML3 is OPEN. Theorem V has since been refereed (UNEQUAL, Revision 1) |

## ML3: one sufficient local bound (proved reduction, hypothesis open)

Divide the plaquettes into 16 classes, each class lying strictly inside the unit cells of one of 16 shifted site-seam tilings. Let A_j be the sum of s(U_p) over class j in one cell, beta(b) = beta_N(R;b).
(C) There are numbers c_{N,j}(b) and C* with z_1( beta'(b) A_j - c_{N,j}(b) ) <= C* on the boxes R^4 and (JR) x R^3, for all J, |b - beta-bar| <= eps(R), N >= N(R).
**(C) implies ML3.** Proof. d/db log Z = - sum over classes and cells of E[beta' A_j], and |E[beta' A_j] - c_j| <= C* by (23.10). So d/db of log Z(R^4) and of (1/J) log Z(JR x R^3) both differ from - R^4 sum_j c_j by at most 16 C* R^4. Let J -> infinity, where (1/J) log Z(JR x R^3) -> (R/a_N) log lambda_1:
|log s(b) - log s(b')| <= 32 C* R^4 |b - b'|. And R^4 eps(R) -> 0. QED
The text has no such bound: its cylinders have a fixed stencil, A_j has about a_N^{-4} plaquettes, and the cone of Lemma 22.2 loses e^{o(s_N)} on this marginal direction. The vacuum recursion loses nothing there (constant 1.2 in P2), so this is the natural next attack.

## Checks (ref_ml2.py, ref_ml2.log; 14 s, one process; floating point, a sanity check, not a proof)

A. 60-digit random recursions obeying (1.3), dilations 81, 9, 1, bound with 32 in g_m: identity (4.1) holds to rounding, |A_N - 1| = 1e-5, 3e-12, 3e-38 at R = 100, 400, 1600, stable from N = 4 to 10 and below the bound. *Planted* (error not decaying in the level): 1.2, 1.7e5, 7.9e10 at N = 4, 7, 10.
B. (L4') on random nodes: 0 violations, largest ratio 0.32. *Planted* (non-integer m < K-1): 1,977 violations.
C. Exact 2D three-state Potts transfer spectra, widths 3, 4, 6, 7, with and without a field: symmetry of Z to 1e-14, monotonicity, (2-d)d <= q - e^{-kappa}S_{2l} + tau in all 5 cases; kappa = 0.70 at the critical point, 1e-3 to 1e-1 off it. *Planted* (5-d in place of 2-d): fails in all 5.
The first run stopped on an assertion: my constants violated (1.3). I corrected the program (ref_ml2_run1.log kept). No check touches the gas estimates; these were checked by reading only.

## Scope

Read in full: ML2_PROOF, ML1_PROOF, B_PROOF with section 10, both referee reports, UNEQUAL (its referee report in part), COVER 4, 5.1-5.6, 6, 7; text p.17-19, 22, 187-189, 195-197, 200-205, 211-223, 225-243, 245-269, 340-346. In part: 14-16, 44-45, 185-186, 190, 206-209, 224, 244, 270, 319-322, 326.
Not covered: the text's own estimates; sections 24-28 and Parts III, IV; whether (6.1), (T_q), (F2), ML3 or (C) hold; novelty.
