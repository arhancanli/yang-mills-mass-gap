# Referee report 1 on CURVATURE.md

22 Dec 2026. One independent reader; the author's program was not used. Own test: ref_check.py, ref_check.log (about 40 s, one process; the descent test is timed, so its last digits depend on the machine).

## Verdict
No false theorem found. Lemma 1 and Theorems 1, 2, 3, 4 hold with their stated constants, once Theorem 2 says "three dimensions". Two proofs or definitions do not give what is printed (R1, R2). Four statements around the theorems say more than is proved (R3 to R6). Theorem 3 has a proof of a few lines with a much stronger bound (R1): **K >= 8/(3 g^4) - 1.178 for every g > 0**, instead of (1/79) log(1/g^2) - 93/79 - ... .

First step that fails as written, in reading order: the row "d = 1" of the table after Theorem 1 (R2): D has a kernel at every field there, so G and Q are not defined. First gap inside a proof: Theorem 3, "Combine" (R1): the printed chain gives 93.1, not 93.

## Changes, most serious first

**R1. Theorem 3.** Printed proof: step (2) gives 93.1 + 79 K, step (4) gives 24 + 6 log, and these combine to -93.1 - log(12 + 3 log(1/g^2)), not -93. The theorem is still true: step (4) loses a factor 2. From beta <W> <= -log Z and the printed bound on Z, E_0 <= |P|(23.7 + 6 log(1/g^2)); this gives log 2 = 0.69 to spare. All else in the proof is right (see the table below).
It is better to replace the theorem. Exact replacement:

> **Theorem 3. PROVED.** 3D box, open, any size >= 2 (sites per side), SU(2), H as above, gauge transformations frozen on the boundary. If 1/2|X|^2 + Q(X) + Hess F(X,X) >= -K |X|^2 at all fields and all horizontal X, then for every g > 0, uniformly in the volume,
>    **K >= 8/(3 g^4) - 1.178.**
> Proof. Let A* be the field with links +-1 and U_p = -1 for every plaquette (signs 1, (-1)^(x_1), (-1)^(x_1+x_2) in the three directions). A constant conjugation of all links commutes with H, so it fixes psi_0; it also fixes A*. So grad_l phi(A*) is a vector of su(2) invariant under all rotations: grad phi(A*) = 0. The equation (g^2/2)(Lap phi - |grad phi|^2) + V = E_0 gives at A*
>    trace of Hess F = 2 Lap phi = (4/g^2)(E_0 - V(A*)), V(A*) = 8|P|/g^2.
> The constant trial state gives E_0 <= 4|P|/g^2, so the trace is <= -16|P|/g^4. For a vertical xi*, Hess F(xi*,Y) = -<grad F, nabla_Y xi*> = 0 at A*, so this is the trace over the horizontal directions, at most 3|E| <= 6|P| of them. Hence Hess F(X,X) <= -8/(3 g^4) for some unit horizontal X, while 1/2 + Q <= 1.178 by Theorem 1 (c). QED
> The order g^(-4) is that of the leading strong-coupling term. A* has the largest potential energy, so it is a very rare field; the theorem says nothing about typical fields.
> CHECKED: one plaquette, Hess F at U_p = -1 is (4/(3 g^2))(E_0 - 8/g^2).

On one plaquette this last formula gives exactly the author's infimum 2 - 35.548 = -33.548 at g^2 = 0.5. The flow argument may be kept as a second proof (it moves only one plaquette); then change "<= 93.1 + 79 K" to "<= 93.1 + 79 K, K >= -1.178", "E_0 <= |P|(47 + 12 log(1/g^2))" to "E_0 <= |P|(24 + 6 log(1/g^2))", "g^2 (24 + 6 log(1/g^2))" to "g^2 (12 + 3 log(1/g^2))".
If the replacement is used:
- section 5, row "Any other potential", last sentence: "Theorem 3 uses only that the potential at the field with all U_p = -1 is above its Haar mean by a fixed amount per plaquette."
- section 7, fourth bullet: "Theorem 3 is effective from g^2 about 1.5 down; it concerns rare fields only."

**R2. Table after Theorem 1, row "d = 1".** A cycle with all gauge transformations has a U(1) stabiliser at every field: D always has a one-dimensional kernel, G = (D*D)^(-1) does not exist, and Lemma 1 does not apply. (With one site frozen, Q + 1/2 = N/2, constant, not N/(2 sin^2 theta).) The formula in the row is right with the inverse on the complement of the kernel, because X = grad f has <C(X,Y), xi> = 0 for xi in the kernel. Replace the first cell by:

> d = 1 (a cycle of N links; every field is reducible, so G is the inverse of D*D on the complement of the kernel, on the stratum U_p not +-1)

**R3. Theorem 2.** The dimension is missing. The constant is 1/2 + 1/(2d-1): 0.7 holds for d = 2 and 3, not for d >= 4 (d = 4: 0.643); for d = 1 there is no field with D injective. The title states the cancellation without its condition. Replace title and first line by:

> **Theorem 2 (if the gap is small, the vacuum cancels the curvature). PROVED.** Three-dimensional torus, period >= 3, full gauge group, any smooth gauge-invariant potential. Let f = psi_1/psi_0, X = grad f. Then

and in section 0, item 2, "So the vacuum must cancel it: in the lowest excited state" by "So, wherever gap(H) < 0.35 g^2, the vacuum must cancel it: in the lowest excited state".

**R4. Section 6, what (K) is equivalent to.** The equivalence is right for a gap on gauge-invariant functions, period >= N(g), with *some* exponent C. That is a gap of the lattice theory. A mass gap that survives the continuum limit needs C = 12 pi^2/11 = 10.77 together with the right power of g; with a larger C, (K) is compatible with a mass that vanishes in units of the lattice scale parameter. Add after "uniformly in the volume.":

> (on gauge-invariant functions, period >= N(g)). This is a gap of the lattice theory with some exponent C. For the mass gap in the continuum limit one needs (K) with C = 10.77 and the two-loop power of g; a larger C does not give it.

Section 0, item 6: replace "It is equivalent to the gap." by "It is equivalent to a lattice gap of at least c e^(-C/g^2); the continuum gap needs C = 10.77."

**R5. Section 5, row U(1).** "No gap, as it must be" is true only at weak coupling. Compact U(1) has a gap at strong coupling, and (W) does not see it: at g = infinity F = 0, a constant X with D*X = 0 is horizontal at every field, and the average of (W) over the fields is -sum_l |X_l|^2 int |grad w_l|^2/w_l^2 <= 0, so mu <= 0, while lambda_1 = 4 (one plaquette, period >= 4). So this row is not a test of sharpness. Replace by:

> Ric = Q = 0, C_A = 0. Weak coupling: (W) reduces to the Hessian of the photon vacuum, no gap, as it must be (MODEL). Strong coupling: the compact theory has a gap that (W) misses (at g = infinity (W) forces mu <= 0, lambda_1 = 4). So (W) is not equivalent to a gap.

This also gives a proof, for U(1), of the sentence "stronger than the gap, not equivalent to it" of section 6. For SU(2) that sentence is not proved. Write there: "It implies the gap; it is not equivalent to it for U(1) (section 5), and no converse is known for SU(2)."
A useful necessary condition for (W), by the same integration by parts: for EVERY horizontal vector field X, not only gradients, int [1/2|X|^2 + S(X) + Hess F(X,X) + sum_l |grad |X_l||^2] dnu >= mu int |X|^2 dnu. One trial field that is not a gradient can refute (W) at a given coupling. It is worth testing before solving for weights.

**R6. Section 8.** "On the lattice Theorems 2 and 3 show that the Hessian term cancels it instead." Theorem 2 is conditional, Theorem 3 is about single fields. Replace by:

> On the lattice the Hessian term is negative and larger than the Ricci term at some fields (Theorem 3), and on average in the first excited state whenever gap(H) < 0.35 g^2 (Theorem 2).

Add to the list: "Orland, hep-th/0402003 (continuum orbit space in 2+1 and 3+1 dimensions; sectional, Ricci and scalar curvature formally non-negative; search summary only); Laufer, dissertation 2011 (search summary only). Lemma 1 (iii) is the lattice form of the continuum curvature formula of Singer and Babelon-Viallet."

**R7. Section 5, row "Any other potential".** "Word for word" is too strong: 32/g^4 is for the Wilson potential, and a potential must be smooth. A plaquette *weight* ((1+s)/2)^P has a potential that is infinite at s = -1; the *action* ((1+s)/2)^P is smooth. Replace "weight ((1+s)/2)^P" by "action ((1+s)/2)^P", and "hold word for word" by "hold with the same constants, the gradient estimate in the form 4 sup|grad_l V|/g^2".

**R8. Theorem 4, last sentence.** True, but the restriction is not needed. For unit horizontal e, nabla_e |X| = Hess f(e, X/|X|), so |grad |X||^2 <= |P_h Hess f P_h|^2 = |Hess f|^2 - Q(X) at every irreducible field. Replace by: "In this last form S may be replaced by Q, with or without frozen gauge." (For different weights on different links S is needed, since P_h does not split over links.)

**R9. Small.**
- Section 0, item 5, add at the end: "Two terms are computed; that no other term contributes is inferred from the known total."
- Section 1, "reducible fields make Q infinite": add "(unless X_l is parallel to the stabiliser on every link)".
- Section 3, row "convexity by parabolic flow": no status given. Add "(MODEL: signs checked, sizes at order-1 fields only)".
- Section 3, first row: add "(d = 3, four plaquettes per link)".
- Lemma 1 (i): say that X may be any horizontal vector, since at a field with D injective each one is grad f for some invariant f.

## Step by step
| Step | Result |
|---|---|
| Set-up | right: Ric = 1/2, -Lap = j(j+1), L = (2/g^2) psi_0^(-1)(H - E_0) psi_0 |
| Lemma 1 (i) | certified. nabla_Y xi* = [M xi, Y], Hess f(xi*,Y) = <xi, C(X,Y)>; factor 1/2 in M right. Tested on two graphs, 8 digits |
| Lemma 1 (ii) | certified, also without the quotation: Bochner on M minus Bochner on the weighted quotient gives (ii) from (i). Mean curvature = -grad log v tested |
| Lemma 1 (iii) | certified. Tested independently: (iii) minus the second derivative of (1/2) log det D*D along a horizontal geodesic equals 1/2 + Q, 7 digits |
| Theorem 1 (a), (b) | certified: 1/(2d-1), D injective, both ends free. The reducible fields of a torus with d >= 2 are the zero set of a real-analytic function that is not identically 0, so a null set. Period >= 3 is needed: at period 2 a descent finds S = 0.1667 < 0.2 |
| Theorem 1 (c) | certified: 0.338795 and 0.677591. D is injective at every field because every free site is connected to the frozen boundary |
| Theorem 1 (d) | certified: heat kernel factor 1.3081 at t = 1, decreasing after; 1.31 gives 0.118 |
| Theorem 2 | certified in d = 3. All integrations by parts are for smooth functions on the closed manifold M, so singular strata give no boundary term; S and Q are bounded by the Hessian squared almost everywhere |
| Gradient estimate | certified: (g^2/2) w <= 2 |grad_l V| sqrt(w), |grad_l V| <= 8/g^2 |
| Theorem 3 (1), (3) | certified: D*X = 0 along the curve, period 4 pi, angle moves by 2t, factor sin^2(theta-2t)/sin^2(theta) on the double cover |
| Theorem 3 (2), (4) | (2): exact value 92.98 + 78.96 K. (4): 0.0243 right (0.0252), |E| <= 2|P| right, E_0 bound right but a factor 2 too large. No dependence on the volume. Final combination: R1 |
| Theorem 4 | certified: the horizontal derivative splits over links because TM is the parallel sum of the TG_l; grad w_l is horizontal; per-link identity tested; scalar form certified |
| Section 4 | both integrals recomputed by hand: 3 x 2/3 x C_A/(4 pi^2) = 12 units, 2 x 1/3 x C_A/(16 pi^2) = 1 unit, unit C_A/(24 pi^2). Signs right. Fermi coordinates are the right choice (no 1/3). The text of section 4 is honest: COMPUTED, completeness inferred. Section 0 is not explicit (R9) |
| Section 5 | double well, other potentials, Higgs constant 1/9 (recomputed: 5/2 + 2 = 9/2): right. U(1): R5. Weight: R7 |
| Section 6 | (K): R4. (W) is sufficient: yes, if it holds with mu >= (2c/g^2) e^(-C/g^2) for all volumes |
| Section 8 | the quotation from arXiv:1809.06318 is exact; Theorem 3.6 of arXiv:2307.07619 is the multiscale bound and does ask for the Hessian bound at every field; arXiv:1203.5134 has no explicit curvature formula ("at least in principle"). arXiv:2608.10133 and arXiv:2611.31309: abstract pages only; the remarks on their content (lambda(lambda - m) >= 0; "proves no gap") were not checked further |

Lattice formula of Lemma 1 in the literature: two searches, not found. That is not evidence of novelty.

## Own numbers
Two plaquettes with a common link (all gauge transformations) and the complete graph on 4 sites (one site frozen, f not a class function): S 68.5466517 and 1.7341013, Q 79.6188853 and 3.1458399, equal to the finite-difference Hessian in all printed digits.
Period 3 torus, 6^3-site box: S per link in 0.2176..0.2775 (box) and never below 0.2 (descent on the torus: 0.223). Flat field at the centre of a large box: S tends to 0.3388 from below, so the upper constant for S is the best possible.
One plaquette with one frozen site, g^2 = 8, 4, 2, 1, 0.5:

| | 8 | 4 | 2 | 1 | 0.5 |
|---|---|---|---|---|---|
| lambda_1 | 3.0008 | 3.0124 | 3.1816 | 4.5012 | 8.3330 |
| scalar form with Q | 2.0009 | 2.0150 | 2.2216 | 3.8591 | 7.9485 |
| scalar form with S, as in (W) | 1.3759 | 1.3900 | 1.5966 | 3.2341 | 7.3235 |
| pointwise infimum with Q | 1.916 | 1.653 | 0.458 | -5.556 | -33.548 |
| four different weights exp(a h + b h^2), random search, with S (second digit varies from run to run) | 1.4 | 1.3 to 1.4 | 1.4 | 2.3 | below 0 |

Here S = 0.875 and Q = 1.5 at every field. The author's numbers are confirmed. Two parameters per link are not enough at g^2 = 0.5.
Planted wrong statements, all rejected: M without the 1/2; Q = 2S; Q = S; + Hess log v; plain Ricci tensor; lower constant 0.25; upper constant 0.33; flow preserves Haar measure (more than 300 standard errors); opposite sign of Lw/w.

## Not checked
The numbers of section 4 on the lattice (only the integrals); the claims about ../ladder, ../paper, ../gap-routes; the rows marked MODEL beyond their constants; Theorem 3 for the full gauge group (open in the text, still open).

## Changes to the test after the first run
On the K4 graph the orbit volume is nearly constant, so two planted statements are wrong by only 0.0136 and 0.0068. My rejection threshold of 0.01 was too coarse and was lowered to 0.002; the true statement holds there to 5e-8. A badly written planted test for the upper constant was replaced by the large flat box.
