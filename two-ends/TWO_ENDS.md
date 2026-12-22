# TWO_ENDS: joining a certified box with a block step from weak coupling, 4D SU(2)

Lane two-ends, 22 Dec 2026. Uses ../paper/PAPER.md (Theorem 3.0, Lemma 3.1, form (c)), ../explicit-step (STEP, STAGE2, KERNEL, ENERGY, each with its Revision 1), ../evidence/EVIDENCE.md, ../sources/watch/WATCH_20261222.md. The lanes frames, effective-action and seeds had no report when this was written.
Units: action b S, S = sum over plaquettes of (1 - Re U_p), b = 4/g^2. P(T;b) = 2 log Z(T,(2T)^3) - log Z((2T)^4). B_1 = T x (2T)^3, B_2 = (2T)^4, so 2|B_1| = |B_2| = 16 T^4 sites.
PROVED = full argument here, **NOT REFEREED**. CHECKED = floating point. ESTIMATE, MODEL, OPEN as marked. No novelty is claimed.
**No mass gap. The joining theorem is a conditional statement; neither of its two hypotheses is proved, and one part of each has no method known to us.**

## 0. Answers

1. **Joining theorem: proved (Theorem J), and it needs little.** If the exactly blocked densities on the TWO boxes B_1, B_2 lie in a checkable set A around a reference action, *with the same local terms and the same constant per site*, and the reference box number is below 1/46 with a margin, then the fine box of size 2^K T passes at the bare coupling b. This gives form **(c)** of the paper, with X(b) = 2^(K+1) T/0.01095, as soon as the mean drop of b per step is above 0.1717 (one loop: 0.2575). No positivity of any approximate action is used. The step from (c) to the continuum is step 6 of the paper, relative to the construction.
2. **The set cannot be a small neighbourhood of the Wilson density.** The blocked action differs from Wilson's by a relative amount of order one (KERNEL: 1.01 to 12.4 for hard midpoints, 0.42 to 1.00 with noise), while the box test tolerates about 10^-6 to 10^-5 per site. End A must certify a box for the *actual* blocked action, a list of local terms, not for Wilson's.
3. **Tolerance (half oscillation per block site, margin 1/92).** Any fields, no structure: 2.1e-5, 4.2e-6, 1.3e-6 at T = 2, 3, 4 (Theorem 1). With cancellation between the shapes, using reflection positivity of the fine theory only: 1.8e-5 at T = 4, a factor 14 better (Theorems 2, 3). For a known term of plaquette type the box itself tolerates a shift of b of 0.10, 0.05, 0.04, that is several per cent (ESTIMATE).
4. **Meeting point: none that is conceivable with methods known to us.** For b_0 >= 3 the box is too large for End A (T of 50 at b_0 = 3, 10^9 at 10) and its tolerance falls like T^-4. For b_0 <= 2.3 the box has T <= 6, but End B then has to work where nothing is small. The least bad place is **T = 5 or 6, b_0 about 2.2**: 83000 links, tolerance 3e-7 to 4e-6 per site, all fields.
5. **"Rare bad blocks" do not help at the meeting point, at any b_0** (ESTIMATE): a box that passes always contains block plaquettes with angles of about 1.6 or more. Large fields must be carried as local terms, equal in both boxes.
6. **What would narrow the gap most:** a proof that local expectations in the two boxes differ by P/volume and not by the square root of P (section 5, device 1). It would lower the accuracy asked of End B by up to four orders of magnitude. It does not supply the missing steps between b of about 4 and 2.

## 1. Intuition

- *Why the join is easy.* Blocking with a normalised kernel is integration in another order: the block partition function IS the fine one. So a box of T blocks is a fine box of 2^K T sites, and the fine theory supplies positivity and the freedom to choose the time axis.
- *Where the content sits.* In the constant per site. Take the kernel that ignores U and draws V from the Wilson measure at b_0. It is normalised, and the block *measure* is exactly Wilson's on every box; but the constants on B_1 and B_2 are unrelated, and nothing follows. A hypothesis of the form "the block measure is close to Wilson at b_0" is therefore empty. The hypothesis has to say that both densities have the same constant per site.
- *Which hypothesis does the work.* 2|B_1| = |B_2|: every term that is the same function on both boxes drops out of P up to the difference of its mean values in the two shapes.
- *Units.* P is a pure number, about 0.02. The action is extensive, so an uncontrolled error per site costs the volume, 16 T^4. A relative error of the energies costs only a factor log(1/P). The first is what we can prove, the second is what nature does.
- *Limits.* U(1): Theorems 1 to 3 hold, b does not drop, and hypothesis (B) fails, as it must. Relative to the construction the mean drop cannot exceed 0.2575 (LADDER, Corollary 2), so a proof of (B) with a larger one is wrong.

## 2. The joining theorem

**Block map.** K complete steps of factor 2 with a kernel kappa(V|U) >= 0, integral kappa(V|U) dV = 1 for every U, covariant under block translations and gauge transformations (nested midpoints, with or without independent noise). rho_j(V) = density on B_j obtained from the Wilson weight on the fine torus 2^K B_j.

**Definition (the set A).** Data, all finite or numerical: T; a list of local gauge-invariant functions O_1, ..., O_M of extent < T (the six plaquette orientations first); an interval for each coefficient (for the plaquettes: the coupling interval I); numbers eps, omega_1, omega_2, delta_1, delta_2. A pair (rho_1, rho_2) is in A if there are ONE number v, ONE choice of coefficients and ONE translation-invariant family of functions e_x of extent < T such that
 (A1) on a set Omega_j of fields:  log rho_j = v |B_j| - H_j - sum_x e_x - W_j,  H_j = sum over i and translates of kappa_i O_i;
 (A2) after subtraction of a constant, |e_x| <= eps on all fields;
 (A3) |W_j| <= omega_j on Omega_j (terms that wrap around the box; if terms of extent r are at most E e^(-mu r) per site, omega_j = |B_j| E e^(-mu T));
 (A4) integral of rho_1 outside Omega_1 <= delta_1 integral of rho_1 (bad blocks in the exact measure, half box only);
 (A5) nu(outside Omega_2) <= delta_2 for the reference law nu with density e^(-H_2)/Z_H(B_2).
(A4) is where ENERGY enters: its Theorem A treats fine plaquettes, its Theorem C block plaquettes after one step. Terms that wrap and are known explicitly may be put into H_j. P_H := 2 log Z_H(B_1) - log Z_H(B_2).

**Theorem 1 (comparison). PROVED.** If (rho_1, rho_2) is in A, then  **P(2^K T;b) <= P_H + 32 T^4 eps + 2 omega_1 + omega_2 - 2 log(1-delta_1) - log(1-delta_2).**
Proof. Z(2^K B_j) = integral rho_j (Fubini and normalisation). Half box, from above: (1-delta_1) Z(2^K B_1) <= integral over Omega_1 of rho_1 <= e^(v|B_1| + |B_1| eps + omega_1) Z_H(B_1). Full box, from below, dropping the bad set because rho_2 >= 0: Z(2^K B_2) >= integral over Omega_2 of rho_2 >= e^(v|B_2| - |B_2| eps - omega_2) (1-delta_2) Z_H(B_2). The constants cancel, 2|B_1| = |B_2| = 16 T^4. QED

**Theorem J (joining). PROVED, given PAPER Theorem 3.0 and Lemma 3.1.** Suppose
 (A) *End A:* P_H <= 1/46 - m for every choice of coefficients in the intervals of A;
 (B) *End B:* for every b >= b_* there is K(b) such that the pair of K(b)-step densities is in A, with 32 T^4 eps + 2 omega_1 + omega_2 - 2 log(1-delta_1) - log(1-delta_2) <= m.
Then for every b >= b_*, with L = 2^K(b) T:
 (i) the fine box L passes at b, and x_2/x_1 <= e^(-0.0109/L) for the transfer eigenvalues on all cubes of side 2^(k+1) L, k >= 0: a lattice gap at every b >= b_*;
 (ii) D_b(n) <= 72030 (1+b)^4 n^4 exp(-n/X(b)) for all n >= 1, **X(b) = 2^(K(b)+1) T/0.01095**;
 (iii) if limsup K(b) log 2/b < 4.0376, that is, if b drops by more than 0.1717 per step in the mean for large b, **form (c) of the paper holds**. With the one-loop drop the exponent is 2.692.
Proof. (i) Theorem 1, then PAPER Theorem 3.0 for the Wilson transfer operator. (ii) Lemma 3.1 there: D_b(n) <= 30 x 2401 e^(-0.01095 n/(2L)) for n >= 2^10 L; for smaller n, D_b(n) <= 192 b n^4 and 192 e^(512 x 0.01095) < 72030. (iii) log X(b) = K(b) log 2 + O(1). QED

**What was checked about the use of exact partition functions.**
- KERNEL Proposition 2 (a) is Fubini and needs only the normalisation of the kernel, for every U. An unnormalised kernel, or one with an approximate normaliser, spoils it (planted case in check.py). Each sub-step needs an even side in its direction; the sides 2^K T and 2^(K+1) T have this for every T >= 1.
- Positivity, trace formula and symmetry in the four sides are used for the Wilson theory on the fine torus only. H, e_x and W need no positivity, no nearest-neighbour form and no transfer operator.
- So the corrected Proposition 2 (c) is enough: no loss eta occurs in the join. All loss is in eps, omega, delta.
- The two densities must be produced by the same local rule. KERNEL and ENERGY do not contain such a statement yet (piece 4 of section 6).

**What is still needed for the continuum.** (c) implies (a) by step 6 of the paper (comparison of two spacings), then steps 2 to 5. This is relative to the construction (not peer reviewed as far as we know, not checked by us) and to items 1 to 5, 7, 7a and 7b of PAPER 6.4; independence of the periods needs 6 and 7c. A direct route to (a), through steps 1 and 4 only, would need more from End B: 2^K(b) a_N bounded along the couplings beta_N(R;bbar), that is, the total drop with error O(1), two-loop term included, and not only its mean.

## 3. How robust is the test?

**Theorem 2 (response bound). PROVED** for the fine Wilson theory, and for any Z(n) = Tr K^n with K >= 0 as operator and with a non-negative kernel. Let the short side be n (even), P = 2 log Z(B_1) - log Z(B_2), and let F be a bounded function of the links in a closed time slab of thickness <= n/2, theta its reflection. Then
   **|E_(B_2) F - E_(B_1) F|^2 <= (e^(P/2) - 1) Cov_(B_1)(F, theta F).**
Proof. Let F^ be the slab kernel with F inserted, r = n/2 steps (a thinner slab is contained in one of this size), Z_j = Z(B_j). E_1 F = Tr(F^ K^r)/Z_1, E_2 F = Tr(F^ K^(3r))/Z_2. With M = K^r/Z_1 - K^(3r)/Z_2 one has Tr(K^r M) = 0, so E_1 F - E_2 F = Tr((F^ - c K^r) M) for every c.
Take c = E_1 F. The slab glued to its mirror image is a torus of time side 2r = n, so ||F^ - c K^r||_HS^2 = Z_1 Cov_(B_1)(F, theta F). With p_i = lambda_i^n/Z_1 and s = sum p_i^2 = e^(-P): Z_2 = s Z_1^2, so ||M||_HS^2 = (1/Z_1)(sum p_i^3/s^2 - 1), and sum p_i^3 <= max p_i s <= s^(3/2). Cauchy-Schwarz. QED
It is sharp up to the last step (CHECKED: ratio 1.000000 for F proportional to M/K^r). At P = 1/46 the factor is below 0.1046^2. Summed over the spatial translates of one block function e_x, |e_x| <= eps, V = (2T)^3: |<e>_2 - <e>_1| <= 0.1046 eps (C/(V^2 eps^2))^(1/2), where C = covariance of the sum with its reflection, at most V^2 eps^2.

**Theorem 3 (comparison along a path). PROVED.** Let T >= 4 and split e = e^s + e^l with bounds eps_s, eps_l, where e^s_x depends on fine links in a time slab of at most T/2 blocks. Put a_s = 16 T^4 eps_s, a_l = 16 T^4 eps_l. Fix K. Suppose for every b in [b^-, b^+] the pair is in A and
   P_H + 0.1046 a_s + a_s^2/2 + 2 a_l + 2 omega_1 + omega_2 - 2 log(1 - delta_1 e^(a_s)) - log(1-delta_2) < 1/46.
If the box 2^K T passes at b^-, it passes at every b in [b^-, b^+].
Proof. f_j(s) = log integral rho_j exp(s sum e^s_x) is convex, and f_j(1) - f_j(0) - f_j'(0) =: k_j >= 0 is at most (2 a_s)^2/8 for j = 2 (Hoeffding: the sum has oscillation 2 a_s). So P = 2 f_1(0) - f_2(0) <= [2 f_1(1) - f_2(1)] + 16 T^4 (<e^s>_2 - <e^s>_1) + a_s^2/2, means in the exact measures.
The bracket is bounded by Theorem 1 with e^l alone; the bad part of the half box changes from delta_1 to at most delta_1 e^(a_s). The middle term is at most a_s (e^(P/2) - 1)^(1/2) by Theorem 2, because e^s_x is a function of fine links in a slab (with noise: its conditional mean). If P = 1/46 at some b, the hypothesis gives P < 1/46: contradiction. P is continuous in b. QED
*Use.* If size 2^(K-1) T passes at b, so does 2^K T (doubling, machine-checked). So the start b^- is supplied by the previous K, and only b between the last coupling of K-1 and that of K is needed: a window of one drop. The base is K = 0: End A for the Wilson action itself (or any K and b at which the box 2^K T is known to pass).
*Which terms are short.* With nested midpoints a block link in the time direction uses fine links in less than two block times, a spatial one in less than one. A term extending over h block spacings in time needs T >= 2(h+1): T = 4 for plaquettes, T = 6 for extent 2.

**Numbers (certified arithmetic for the inequalities).** Largest eps per block site when it uses up the whole margin:
| threshold, reference value P_H | theorem | T = 2 | T = 3 | T = 4 | T = 6 |
|---|---|---|---|---|---|
| 1/46, P_H = 1/92 | 1, all terms | 2.1e-5 | 4.2e-6 | 1.3e-6 | 2.6e-7 |
| | 3, short terms | - | - | 1.8e-5 | 3.6e-6 |
| 1/46, P_H = 0.1/46 | 1 | 3.8e-5 | 7.5e-6 | 2.4e-6 | 4.7e-7 |
| | 3 | - | - | 2.9e-5 | 5.7e-6 |
| 0.058, P_H = 1/46 | 1 | 7.1e-5 | 1.4e-5 | 4.4e-6 | 8.7e-7 |
| | 3 | - | - | 3.6e-5 | 7.1e-6 |
The threshold belongs to the FINE box, so from 2^K T >= 256 on the value 0.058 could be used if the preprint claiming it is right (WATCH I6; not checked by us).

**At the couplings of EVIDENCE the margin is zero** (they are the points P = 1/46). What a lower coupling buys (ESTIMATE; fits to Monte Carlo for T = 2, 3, spectrum model for T = 4):
| T, b*(T) | d log P/db | 46 P at b*-0.05, -0.1, -0.2 | shift of b allowed at P_H = 1/92 |
|---|---|---|---|
| 2, 1.28 | 7 | 0.71, 0.50, 0.25 | 0.10 |
| 3, 1.90 | 14 | 0.50, 0.26, 0.08 | 0.05 |
| 4, 2.08 | 18 | about 0.41, 0.17, 0.03 (exponential) | 0.04 |
| >= 10 | 32 | about 0.2, 0.04, - | 0.02 |
**The gap between proof and nature.** At T = 4 and P = 1/46 the mean plaquette of the two boxes differs by 1.6e-5 (ESTIMATE from dP/db); Theorem 2 with the sup norm allows 0.10. If C <= V eps^2 chi, and the variance of the sum on B_2 is at most 16 T^4 eps^2 chi under all tilts exp(s sum e^s_x), 0 <= s <= 1, the proof of Theorem 3 tolerates eps = 5e-4, 4e-4, 2e-4 at T = 4 for chi = 1, 2, 10 (conditional). With energies in place of actions (STEP, Proposition 2) the tolerance is a few per cent and has no volume factor, but that asks for positivity and a form bound for the approximate theory, which is not available.

## 4. The meeting point

T*(b_0) from EVIDENCE up to 2.84, two-loop running beyond (MODEL). Reference action taken as Wilson at b_0; blocked actions differ, so the columns are orders of magnitude. ESTIMATE except the column "Thm A" (ENERGY, Theorem A: bound for a fine Wilson plaquette at coupling b_0). The starting values 665 and 6400 are thresholds of parts of ONE step, not of a repeated one. "Block" = Gaussian with the block variance 0.156/b per colour.

| b_0 | End A: T* | links of B_2 | End B: eps, Thm 1 | eps, Thm 3 | P(angle >= 1): Thm A | block | angle reached in the box | steps from b = 665, 6400 |
|---|---|---|---|---|---|---|---|---|
| 1 | 2 | 1.0e3 | 2e-5 | - | 1 | 0.09 | 2.1 | 2580, 24850 |
| 1.28 | 2 | 1.0e3 | 2e-5 | - | 1 | 0.04 | 1.9 | 2580, 24850 |
| 1.9 | 3 | 5.2e3 | 4e-6 | - | 1 | 7e-3 | 1.6 | 2575, 24850 |
| 2.08 | 4 | 1.6e4 | 1e-6 | 2e-5 | 1 | 4e-3 | 1.6 | 2575, 24850 |
| 2.25 | 6 | 8.3e4 | 3e-7 | 4e-6 | 1 | 2e-3 | 1.6 | 2575, 24850 |
| 2.44 | 10 | 6e5 | 3e-8 | 5e-7 | 1 | 1e-3 | 1.6 | 2575, 24850 |
| 2.83 | 32 | 7e7 | 3e-10 | 5e-9 | 1 | 4e-4 | 1.7 | 2570, 24840 |
| 4 | 640 | 10^13 | 10^-14.7 | 10^-13.5 | 0.9 | 1e-5 | 1.7 | 2570, 24840 |
| 6 | 1e5 | 10^22 | 10^-24 | 10^-23 | 0.7 | 2e-8 | 1.7 | 2560, 24830 |
| 10 | 5e9 | 10^40 | 10^-42 | 10^-41 | 0.2 | 1e-13 | 1.8 | 2540, 24820 |
| 20 | 2e21 | 10^87 | 10^-88 | 10^-87 | 6e-3 | 1e-27 | 1.8 | 2510, 24780 |

*Reading it.*
- **End A.** 3 real variables per link, a quarter of the links can be gauged away. A time slice (2T)^3 has 192, 648, 1536 links at T = 2, 3, 4. The three-dimensional precedent (WATCH I2, unrefereed) works on slices of 18 links, with a transfer operator. In four dimensions the box test is claimed for b <= 0.6246 on boxes of 4 x 10^7 sites a side (WATCH I5); for boxes with T <= 6 above that we know of no rigorous method. The blocked action has no transfer operator, so a slice method does not apply to it as it stands.
- **End B, coupling.** Only the *mean* drop at large b matters, to 33 per cent. A shift of the plaquette coupling costs nothing as long as it stays in I. I must be as long as one drop, 0.2 to 0.8 near b_0.
- **End B, accuracy.** If terms of dimension six and higher shrink by 1/4 per step, an error made j steps before the end counts 4^(-j). Accuracy 10^-6 is then needed only in the last 8 to 10 steps (MODEL). By EVIDENCE these are the steps from b of about 4.2 down to 2.1: **all the accuracy is asked exactly where nothing is small.** Earlier steps only have to stay in their class.
- **Bad blocks.** A passing box has 48 T*^4 plaquettes on B_1, about e^(10.8 b_0), while one plaquette costs at most e^(-2 b_0). So Theorem A cannot exclude any angle from the whole box at any b_0. In the Gaussian estimate the box contains angles of 1.6 to 2.1, half of the group. Conditions (A4), (A5) with a small-field Omega are therefore out of reach at T = T*(b_0). Omega must be nearly everything.
- **Wrapping terms.** 32 T^4 e^(-mu T) at T = 4, 5, 6: 55, 39, 23 for hard midpoints (mu = 1.25), 0.10, 0.014, 0.002 with noise kappa/b = 8 (mu = 2.83; linear theory, CHECKED in KERNEL). So noise, or a similar kernel, is a *necessity* at small T, and T = 5 or 6 is the smallest box at which locality gives anything. At T = 2 the blocked action is in effect one function of 1024 links.

**Is there a b_0 at which both ends are conceivable?** With methods known to us, no.
- From above: End B may become explicit down to couplings where typical fluctuations are regular. Nothing is proved for a repeated step; the Hessian of a complete step on 4^4 is positive at 8 of 8 thermal fields at b = 14 and at 6 of 8 at b = 12 (KERNEL, Revision 1). A box at b_0 = 12 has T of 10^12.
- From below: T = 2 would reach b_0 = 1.28.
- Between them lie, at b from 12 to 2.25, about 37 doublings, from 12 to 1.28 about 39, each a step without a small parameter (T* ratios of the table). Lowering End B from 12 to 8 removes 15 of them; raising End A from T = 2 to 6 removes 1.6. **So the distance is made by End B, not by End A.**

## 5. Devices that would narrow it

1. **Response of local terms (largest gain in accuracy).** Prove C <= V eps^2 chi for the exact theory on B_1 (section 3). Gain at T = 4: from 1.8e-5 to about 4e-4. The full statement, |<e>_2 - <e>_1| <= const eps P/V, would bring the tolerance to about 10^-2, the size of the coupling shift the box allows (ESTIMATE). It uses only the positive fine theory. Possible route: read B_1 with a side 2T as time; the sum over the transverse distance is then controlled by a box number of the same exact theory, which can be added to the path argument of Theorem 3. OPEN.
2. **A class defined on all fields.** Polynomials in traces of loops, or characters, in place of Taylor polynomials at small angles, with a remainder in sup norm. Needed by the bad-block item, at any b_0. A polynomial of degree 4 in the 72 variables of one cell has 1.3 x 10^6 coefficients (STEP); whether degree 4 reaches a remainder of 10^-3, let alone 10^-5, at b of about 2 to 4 is not known to us.
3. **Better block kernel.** Noise kappa/b of 8 to 16: rate 2.83 against 1.25, action closer to Wilson's; costs convexity. Necessary (wrapping terms), not sufficient.
4. **One more step in place of a larger box.** Every further step divides the variables of End A by 16 and multiplies the tolerance by 16. The join loses nothing, so T is a free choice; but every step taken below b of about 2.3 is a strong-coupling step of End B.
5. **Tests on blocked fields.** The box number of the blocks is exactly that of the fine theory, so nothing is lost and nothing is gained. A test of another kind on the block fields (for example the distance of two slices from independence, PAPER 3.3) sees less than the fine test, because block fields are functions of the fine ones.
6. **Threshold 0.058** in place of 1/46: a factor 2 to 3 in tolerance, or 0.03 to 0.14 in b_0 (ESTIMATE).
Devices 1, 2 and 3 together would turn the request into: an explicit local action on all fields, right to about 10^-3 to 10^-2 per site, at T = 6. That still leaves all the steps of piece 1 below, which have no small parameter.

## 6. Missing pieces, by size

| | Piece | Known method? | Next task |
|---|---|---|---|
| 1 | **Steps through the crossover**, b from about 12 (at best) to 2.2, some 37 of them, the last 8 to 10 with accuracy 4^(-j) x tolerance, on all fields | **None known to us** | Measure, not prove: one sub-step with noise at b = 2.3, 3, 4 on 4^4; fit -log rho' by loop polynomials of degree 1, 2, 3 and extent <= 2; report the remainder in sup norm and in mean square. If it stays above 10^-2, no class of this kind can meet the test, and the plan fails at this point |
| 2 | **End A for T = 2 to 6** at b_0 = 1.3 to 2.25, for a non-Wilson list of local terms, on a coupling interval as long as one drop | **None known to us in 4D.** 3D precedent for Wilson, slices of 18 links | seeds/: the 4D Wilson box T = 2 at one coupling just above 0.62; count what the 3D method needs on slices of 4^3 (192 links). Separately: Theorem 1 with H = Wilson + one rectangle term |
| 3 | **A step that repeats**, uniform for all large b, down to some explicit b_w: partition function of the fluctuation with remainder, convexity of the later actions, tails uniform in j, contents of bad blocks, one coupling per plane | Yes in principle (Balaban; the construction), without usable constants; explicit parts for one step only, b from hundreds to thousands | effective-action/ and frames/ as briefed. The tail in its square-root form (ENERGY, Revision 1, item 3) |
| 4 | **One local rule for both boxes:** log rho_j as the same functions e_x plus wrapping terms, with the constant per site | Yes, where decay is known (KERNEL, Theorem 3 (ii), regular links); not for irregular ones | Prove (A1) to (A3) for ONE sub-step on the regular region, on tori T and 2T, with omega of order e^(-0.27 T) x volume and explicit constants |
| 5 | **Response bound** C <= V eps^2 chi | Partly: Theorem 2 and positivity in the other directions | Device 1; test first on 3D Z_2 gauge theory and on 4D Monte Carlo data at T = 2, 3 |
| 6 | **Mean drop above 0.1717** for the block kernel used, as a theorem for large b | Yes: one-loop term with an error that tends to 0 | One-loop coefficient of the nested midpoint step at a late step, with interval bounds on the momentum sum; must give 0.2575 |
| 7 | **Continuum**: the construction itself and the items of PAPER 6.4 | Outside this plan | - |

Pieces 1 and 2 are the two without a known method. Piece 1 is the larger. Without it the other pieces give a lattice gap for b <= b_0 only, and nothing at large b.

## 7. Checks and self-review

| Check (check.py, 10 s, RESULT OK) | Result |
|---|---|
| constants of Theorems J and 3, ball arithmetic | hold; planted and refused: 0.1040 for 0.1046, every a_s increased by 2 per cent |
| Theorem 2 on 600 random positive kernels (3 to 39 states), three choices of F each | largest ratio 1.000000 (extremal F); planted e^(P/4): 1012 violations |
| Theorem 3 inequality on 1500 chains, adversarial local terms | largest ratio 0.62; planted 1/20 of the bound refused |
| Exact blocking, 2D Ising, 2x4 and 4x4 sites, 2x2 blocks | box numbers equal to 1e-10; planted: kernel not normalised; kernel independent of U with "equal measures imply equal P" |
| Theorem 1 on 85 pairs of couplings in that model | no violation |

Weak points, in order: (a) Theorem 2 is applied to block functions through their dependence on fine links; the slab count for nested midpoints (less than two block times for a time link) was derived by induction over the sub-steps, not checked by program. (b) Theorem 3 needs e^s bounded by eps_s on ALL fields and asks the formula for rho only on Omega. (c) (A5) speaks about the reference law, so End A must certify it too. (d) Lemma 3.1, Theorem 3.0 and D_b(n) <= 192 b n^4 are quoted from the paper. (e) The table of section 4 uses Wilson's T*(b_0) for actions that are not Wilson's, one model beyond 2.84, and a Gaussian far outside its range at b_0 < 5. (f) The factor 1/4 per step is a weak-coupling number, used near b = 2 to 4. (g) "No method known to us" is a statement about us and the sources in the watch file. (h) One program, one author.

## 8. Files
check.py, check.log (reads ../evidence/run_a.log for two fits). Python with numpy, scipy, python-flint. Nothing running, nothing committed.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md). This replaces the earlier text where they differ.
Referee 1 (internal AI, own program on exact 2D SU(2) and 3D Z_2): no error in Theorems 1, 2, 3 and J, the tolerances 2.1e-5, 4.2e-6, 1.3e-6, 1.8e-5, X(b), 0.1717, and form (c) for b >= b_*. Exact texts are in the report. Corrections:
1. **Hypotheses.** They are not shown to be satisfiable. Wrapping terms must be limited, otherwise hypothesis (A) becomes the conclusion: define Omega_j by |W_j| and use the clause supplied in the report. With the prefactor 1 used silently in the text, T = 5 would give 0.014, more than the whole margin 0.0109; the typical value at T = 5 is about 1e-4 in the linear theory.
2. **Theorem 3's tolerance does not fit Theorem J as printed:** it needs a base box and End B at every K. Use Theorem J' of the report. Theorem 2 needs F real, not K >= 0.
3. **Answer 6 (device 1)** alone gains at most a factor 1.9, not up to four orders of magnitude. The rest needs a variance bound under all tilts, which positivity does not give.
4. **Answer 5:** 1.6 is the angle whose expected number in the box is 0.002; the typical largest angle is about 1.3. The conclusion on rare bad blocks stands for another reason (R4 in the report).
5. **Number of steps.** 37 counts from b = 12, a threshold that KERNEL.md, Revision 1, withdrew. From b = 25 it is 87, from b = 665 about 2570. "A lattice gap for b <= b_0" does not follow from pieces other than 1 alone.
6. **Missing from the list of section 6:** existence of a quasilocal block action near almost all fields; the base box and the first steps; the tilted variance bound.

## Revision 2 (23 Dec 2026, coordinator, after remainder/REMAINDER.md; numerical evidence, one author, not refereed)
The test named in section 6, piece 1, was made. At b = 2.3, after ONE sub-step with the hard midpoint kernel, the remainder per block site is at least 0.18 with 43 local terms (limit 0.01; Theorem 1 needs 1e-5 to 1e-6); typical fields fail too, and no b up to 40 was found where the plan works as stated. **So the plan, in the form "blocked action = short list of local terms plus a remainder small on all fields", fails.**
What is left open: for one long-distance observable 16 terms act like a shift of b by -0.011(12), against a tolerance of about 0.04. So box numbers may be far less sensitive than the sup norm; there is no method to use this (it needs the open response bound).
