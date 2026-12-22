# Referee 1 on KERNEL.md (22 Dec 2026)

Internal AI referee, adversarial reading of the version of 22 Dec 2026, 21:40. Own programs, nothing imported from the author: free_field.py (71 s), exact.py (26 s), convex.py (96 s), constants.py (2 s), thermal.py a, b (77 s, 61 s); shared code midlib.py; logs next to them. Every planted wrong constant was refused.

## 1. Verdict

**No false theorem among Theorems 1 to 6, Lemma 1, the tail and Proposition 7.** Theorem 3 (ii) is correct; its proof leaves out one argument, which is supplied (R5). Reflection positivity holds as stated, also between the pairs in the blocked direction, and for more functions than claimed (R8).
Problems, most serious first:

1. **First unjustified step: Proposition 2 (c), "so the exact step has eta = 0".** The reason given proves the opposite inequality. Repairable from part (a) (R1).
2. **"20 to 30 at the very best" and "stops at 12 to 25" are not supported and contradict each other.** Their main numerical input, "Hessian positive from b = 12 on", comes from one field; it fails in 2 of 8 independent fields of the same size (R2).
3. **The list of missing ingredients is incomplete.** Six marginal couplings, one per orientation, drift apart by order b^0; the author's own log shows it, the document does not (R3).
4. **Section 0, item 3 claims more than the theorems.** Theorem 4 needs a hypothesis that no typical field meets at b = 9100, and decay holds only for regular links with the irregular ones frozen (R4).

## 2. Step by step

| Step | Verdict | How checked |
|---|---|---|
| Theorem 1 (exact fibre) | correct | proof read; Jacobian of (V,u) to (P,P') equals 8 (Re u)^2 to 9e-10; Z against exact character sums on 2D tori (three cases); Z and three block observables on a 4D torus 2^4 with all 45 variables, within 1.4 sigma; planted measure without cos^2 refused |
| Antipodal pairs | harmless | see 3.1 |
| V is a lattice gauge field with the right plaquettes | correct | four sub-steps rebuilt: action of a random 4^4 field reproduced to rounding; block plaquettes gauge invariant to 1e-15 |
| Proposition 2 (a) | correct | immediate from Theorem 1 |
| Proposition 2 (b) | correct, can be strengthened | proof read; V(theta U) = theta V(U) up to the gauge transformation h = U_e(x) recomputed by hand; block plaquettes agree to 1e-15 for planes between the pairs |
| Proposition 2 (c) | first sentence correct, **conclusion unjustified** | R1 |
| Lemma 1 | correct, attained | proof read; n = 2, 3, 4, 5, 8, 12 to 4e-14 |
| Theorem 2, pointwise | correct; the star constant is far from sharp | proof read; Hessian against differences 5e-10; adversarial search never below the bound; better constant in R6 |
| Omega_V convex | correct | sums and increasing convex functions of convex functions |
| Theorem 3: product region, (i) | correct | the frozen set depends on V and on the set {t > r} only, so the region really is a product |
| Theorem 3 (ii) | correct, one argument to add | R5; the count 26 is attained at the flat field (26.000); weighted Hessian computed at a thermal field |
| Theorem 4 and Corollary | correct after two definitions | R7 |
| Tail; 9100, 5150, 3300, 2290 | correct | recomputed with 40 digits: 25 eps = 0.0072, 0.0065, 0.0063, 0.0064 at N = 256, decreasing in b and N; 3(N-1) independent plaquettes constructed for sides 2 and 4; the 25 plaquettes counted; cap tau not exceeded by search |
| Theorem 5 | correct, no constant | proof read; flat gap 1.5279 reproduced, 8/9 re-derived |
| Theorem 6: 4, 2, 4, 8 | correct | own recursion in momentum space over 12 sub-steps, infinite volume: 4, 2.002, 4.002, 8.002; then 5.33, 2.67, 5.34, 10.67; then 5.82, 2.91, 5.82, 11.64; S_n >= W_a at all momenta tried; planted 4.2 and 1.1 W_a refused |
| Variance of the block plaquette | correct for midpoints; "2.2 per step" is one ratio, not a rate | R9 |
| Proposition 7 | no error found | proof and constants 98 and 21.5 re-derived by hand; no own program |
| Section 2 table (projected average, smearing, flow, noise), decay rates 1.25 to 2.83, c_+ = 12.4, one-loop numbers | not checked | only decimation and midpoints were recomputed |

## 3. Answers to the questions put

**3.1 Antipodal pairs.** The block map is discontinuous at P' = -P and its derivative grows like 1/cos t near it. Nothing in the document uses continuity or convexity there. Theorem 1 and Proposition 2 need only a measurable map defined almost everywhere. Theorem 2 lives in the coordinates (V,u) on the open hemisphere, where -2 log cos t is convex and infinite at the edge. Theorems 3 to 5 have t <= r. The block density is a smooth positive function of V, because it is an integral over u of a smooth function. A later argument that uses V as a Lipschitz function of U would have to stay away from t = pi/2.

**3.2 "No gauge fixing".** True in this sense: U -> (h, V, u), h(y) = U_e(x), is a bijection almost everywhere that carries Haar measure to the product measure, and S does not depend on h.

**3.3 Planes available later.** For the block measure: all planes between block sites, in all four directions. Planes through block sites are lost in each direction that has been blocked, because V_m(y) uses both fine slices of the pair (changing one of them moves V; exact.py). So the one-plaquette cells of the first tail are not available later, and cells of 2^4 sites are, as section 7.1 says. Section 7.1 should add the remark in R8.

**3.4 Region of small star action.** The set {all star actions <= 0.38} is **not geodesically convex**: explicit field on a 4^4 block lattice, one block link turned by 0.277; the two ends of a geodesic have largest star action 0.3786, its midpoint 0.3805 (convex.py, 4). Connectedness is not shown. So the star bound is a pointwise statement about the Hessian, and no log-Sobolev inequality follows on that set. The document does not derive one there (it uses the product of balls), but section 0 can be read that way (R4).

## 4. Replacement texts

**R1. Proposition 2 (c), last sentence (bold), replace by:**
"The energies seen by the reconstructed block theory are among the doubled fine energies, so its k-th excitation energy is >= 2 Delta_k(b;2l). This is the opposite of what (S_eta) needs: equality would require that the functions F~ generate the whole Hilbert space of the fine theory, which is not proved. It is not needed. By (a), Z'(T x l^3) = Z((2T) x (2l)^3) = sum_k e^(-2T E_k) for every T. So if the energies of the block theory are defined by its partition functions, they are exactly the 2 E_k with multiplicity, t(2T;b,2l) = t'(T;l), and in this sense eta = 0: every loss comes from replacing rho' by a simpler action."

**R2. Section 0, item 4, last sentence, replace by:**
"At thermal fields on 4^4 the smallest eigenvalue is 0.35 to 0.56 at b = 14, 0.55 to 0.71 at b = 16 and 0.93 to 1.04 at b = 24 (8 fields each); at b = 12 it is between -0.24 and 0.35 and negative in 2 of 8 fields (CHECKED, referee 1)."
In section 5 put "one field per b" before the list -2.40, ..., 1.26.

**Section 0, item 6, replace by:**
"**No threshold for a repeated step is stated.** What is known: on 4^4 the complete-step Hessian is not positive at 2 of 8 thermal fields at b = 12 and positive at all 8 at b = 14, and Theorem 2 fails for 3 per cent of the links at b = 16 (CHECKED). This says where uniform convexity stops being available on 4^4. It is no lower bound for other methods, and it does not show that a class of actions closes at any b, because none of the eight ingredients of section 8 has been tested. With the convex regions used here the numbers are several hundred (typical field inside Omega_V, CHECKED), and 2290 to 9100 with the tail proved here, for the first sub-step only. A repeated step stops where its class no longer closes, so it cannot be used below its own threshold. Nothing in it distinguishes a theory with a gap from U(1)."

**Section 8.** Replace "**ESTIMATE: 20 to 30 at best.** Reasons:" by "**No threshold is claimed.** Indications from the first step on small lattices:". Replace the last bold sentence by "**So a repeatable step would be a way to reach its own threshold with known error, not a source of the gap.**" Reason: with a class that closes only for b >= 20 to 30 the flow stops there and not at 12 to 25. "At the very best" is a statement about all designs, and nothing in the document bears on that.

**R3. Section 8, unproved ingredients, add:**
"(8) **six couplings in place of one.** After a complete step the four directions are not equivalent. The one-loop shift of b summed over the four sub-steps is -1.00, -1.06, -1.06, -0.97, -0.97, -0.91 for the planes 12, 13, 14, 23, 24, 34 (oneloop.log), a spread of 0.15. A plaquette term with a coefficient depending on its orientation is marginal: it does not shrink by 1/4 per step, so it is not covered by the cap E. The class must carry one coupling per orientation, with a proof that they stay together, or the order of the directions must be symmetrised in a way that keeps Theorem 1 and reflection positivity."
In section 6 replace "sum of the first complete step | -1.0" by "sum of the first complete step, by plane | -0.91 to -1.06", and in the list that is carried replace "b;" by "b for each of the six orientations;". In the row c_-, c_+ replace "c_- >= 1 PROVED (linear)" by "c_- >= 1 PROVED (linear, without noise)".

**R4. Section 0, item 3, replace by:**
"3. **Building block (PROVED, constants CERTIFIED), first sub-step, any volume.** Pointwise: if the 11 fine plaquettes containing a link have total action h < 2/3, the potential of the fluctuation measure has at this link a Hessian of at least 4 + b D, D = 4 - 4 sqrt h - h for h <= 4/9 and 8/3 - 4h above. (The set of such fields is not geodesically convex, so this alone gives no log-Sobolev inequality.) On a product of balls: given the block field, the set of large angles and the variables at irregular links, the regular variables have log-Sobolev constant 4 + 2.33 b (r = 0.03), and covariances of functions of regular variables decay at the rate 0.27 per block spacing. Nothing is said about the law given the block field alone, which is a mixture over the irregular set. Each link is irregular with probability below 0.01 from b = 9100 (r = 0.03) or 2290 (r = 0.06), Wilson action only. If all block plaquettes satisfy the caps, S has exactly one minimiser on the product of balls; that it is a critical point with a local response is proved only if sin(angle) < 0.0008 for all block plaquettes (e,m) (Theorem 4)."
Add after Theorem 4: "At b = 9100 the mean of sin(angle) of these block plaquettes is 0.013 and no plaquette of a 4^4 lattice is below 0.0008; by scaling with b^(-1/2) typical 4^4 fields satisfy the hypothesis from b of about 10^7 (CHECKED, referee 1)."

**R5. Theorem 3, proof. Replace "radial, convex, infinite at the boundary, ... let eps go to 0." and the first half of (ii) by:**
"radial and convex, so K does not fall. Let M be the product of the open balls, Phi the whole potential, L_l = Lap_l - grad_l Phi . grad_l, L = sum L_l, L_d = sum d_l^2 L_l with constants d_l > 0. After the ground-state transformation each L_l has the potential |grad_l Phi|^2/4 - Lap_l Phi/2 >= c (r - t_l)^(-4) - C with c > 0; hence L is essentially self-adjoint on C_c^infinity(M), and no boundary term occurs.
For u in C_c^infinity(M), Bochner's formula in each factor and integration by parts give
E (L_d u)(L u) = E sum_l d_l^2 [ sum_k |grad_k grad_l u|^2 + Ric(grad_l u, grad_l u) + (Hess Phi grad u)_l . grad_l u ] >= K_m E sum_l d_l^2 |grad_l u|^2.      (*)
For l different from k, E (L_l u)(L_k u) = E |grad_l grad_k u|^2 + E Hess_lk Phi(grad_l u, grad_k u), so sum_l E (L_l u)^2 <= E (Lu)^2 + 26 b E|grad u|^2. Therefore convergence of u_n and L u_n implies convergence of each L_l u_n, and (*) holds on the whole domain of L.
For u_t = P_t g put N(t) = E sum d_l^2 |grad_l u_t|^2 = -E u_t L_d u_t. Then N' = -2 E (L_d u_t)(L u_t) <= -2 K_m N. With d = 1 this gives the spectral gap and, in the usual way, (i). All bounds are uniform in eps, and for Lipschitz f, g the expectations converge as eps goes to 0 by dominated convergence.
(ii) The distance of two links is the l1 distance of their midpoints, in block units; links that share a plaquette are then at distance <= 1. Take d_l = e^(m rho(l)), rho = distance to the support of g, so N(0) = E|grad g|^2."
The rest of the proof (26 partners, K_m, integration in t) stands as printed. The product region is what is needed: the added potential is a sum over links and commutes with the weights.

**R6. Theorem 2, last sentence of the statement, replace "In particular ... at 0.05)" by:**
"In particular, if the 11 fine plaquettes on l have total action h: D_l >= 4 - 4 sqrt h - h for h <= 4/9 and D_l >= 8/3 - 4h for 4/9 <= h < 2/3 (3.05 at h = 0.05, 2.63 at 0.1, 1.15 at 0.38)."
Proof to add: "Let p, o, x be the actions of the pin, the odd plaquettes and the copies, p + o + x <= h. The loss is at most 4p + o + x + 4 sqrt x <= 4h - 3x + 4 sqrt x, which increases in x up to x = 4/9." (The printed bound is true but weaker; its figures 2.34 and 2.91 are rounded upwards, the values are 2.335 and 2.905.) In section 1 replace "from each of the 8 other plaquettes" by "from each of the 8 copies, and s from each of the 2 odd plaquettes".

**R7. Theorem 4.** After the displayed bound insert: "(|l-l'| = l1 distance of midpoints; tau_e(l') = the larger angle of the two block plaquettes (e,m) that contain l'; d(l,j) = distance from l to the nearest fluctuation link that shares a block plaquette with V_j)". Without these definitions the factor 2 and the prefactor 19 are not correct for every reading. The final bound C sigma is not affected.

**R8. Wording and scope.**
- Section 0, item 1: replace "the fluctuations are a **product of independent group elements, one per block link, with an exact product measure and no gauge fixing**" by "the fluctuation variables are **group elements, one for each block link not in the blocked direction (45 per block for a complete step), whose reference measure is an exact product, without gauge fixing**; the action couples them".
- Proposition 2 (b), add: "Both reflection planes lie between pairs if the block side in direction e is even. The restriction to gauge-invariant functions can be dropped for functions of the links strictly inside one half: the sites of the two halves are disjoint and the measure is gauge invariant, so F may be replaced by its average over gauge transformations of its half."
- Section 7.1, after (R): "This holds for cells of one tiling. Plaquettes that join two cells need the shifted tilings (four for each orientation). For a set Y of irregular plaquettes keep the tiling and orientation that contain most of them; this keeps at least one part in 24 of the exponent, which has to be included in (E)."

**R9. Numbers.**
- Section 0, item 2: replace "it grows by 2.2 per step" by "it grows by the factors 2.74, 2.38, 2.20, 2.11, 2.06 in steps 1 to 5".
- Section 2, fixed point, first row, and section 6, first row: replace "1.01" by "1 (approached at small momentum)". The value 1.01 is the minimum over a grid of momenta that leaves out small ones.

**R10. Section 8, U(1).** Replace "all statements of sections 3 to 7 hold for U(1)" by "the proved statements of sections 3 to 6 have analogues for U(1)", and "the step repeats for ever, as it should in a theory without gap at weak coupling" by "the linear theory repeats for ever; for compact U(1) the tail (E) is as open as here".

## 5. Labels and limits of this report

With R1 to R10 the labels PROVED and CERTIFIED are right, for one internal AI referee. The statement that no step has been shown to reproduce its class is correct and must stay in the header. The three missing pieces of section 7 are correctly marked OPEN; with item (8) the list of section 8 has no further gap that I could find.
Not checked: the author's one-loop program, the noise and smearing rows, the decay rates of the fixed-point action, the ball arithmetic itself (the constants were recomputed in 40-digit floating point). The chessboard estimate and the reflection positivity of the Wilson action are quoted, not proved. The thermal numbers are floating point on 4^4 and 8 x 4^3 (there, at b = 12: 0.01, 0.18, -0.17).
