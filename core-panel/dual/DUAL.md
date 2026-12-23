# DUAL: representation theory of SU(2), spin sums, quantum group cut-off

Panel member "dual", 23 Dec 2026. PROVED = full argument here, not refereed. QUOTED = theorem or numerics of others. CHECKED = `dual_tests.log`, `dual_box.log` (floating point; signs in section 4 exact). MODEL = expected, not proved. OPEN.
**Verdict: none of the three ideas survives as a route to P <= 0.058.** What is left is an exact theorem on the cut-off theory (section 3) that closes starting point (3) and gives a finite test family with a theta = pi point inside.

## 0. Intuition
The dual sum has a spin n = 2j+1 on every plaquette, weight about n exp(-n^2/2b), and a coefficient from the group integrals.
- *Why one hopes.* At b = infinity the sum is topological and can be coarsened exactly. With spins cut off at a root of unity (level k, K = k+2) it is finite, the b = infinity theory has one vacuum, and a gap is easy at both ends of the b axis.
- *Why it fails.* The cut-off is not only a cut-off. It gives crossing sheets a braiding phase, and on fields this phase is a theta term. Going through all b at fixed K, theta runs from 0 to 2 pi K and crosses pi on the way.
- *Extremal example:* K = 3, which is Z_2 gauge theory with a sign for self-crossing sheets. It passes the test at both ends and fails at its self-dual point t = sqrt 2 - 1.
- *Units:* b, K, theta, P are numbers, T in lattice steps. *Limits:* K -> infinity at fixed b and fixed lattice gives back SU(2).
- *Toolbox:* surgery and Kirby colour, S-matrix, 6j symbols, transfer matrices, Laplace counting, Fourier transform over Z_2^17.

## 1. The three ideas
| | Statement | Property of SU(2), theta = 0 used | Why not the open statement | Filter most likely to kill it |
|---|---|---|---|---|
| A | The level-k theory has a gap for every b; remove the cut-off with b | braiding of the spins is non-degenerate at finite k | finite number of states; both ends provable | theta = pi; U(1) |
| B | Coarsen by the exact moves of the b = infinity theory plus a remainder | flat SU(2) connections | acts on the spin sum, not on P | U(1) |
| C | A basis or an inequality in which the dual weights are positive | real representations, multiplicity-free products | a property of 6j symbols, no scale in it | U(1), Z_2, finite subgroups |

## 2. Idea B: the b = infinity theory is the wrong fixed point
**Test.** What is P when the moves are exact? Laplace count at fixed box of V sites, b -> infinity (MODEL): Z ~ b^(-(9V-3)/2) for SU(2) up to a factor log b, and b^(-(3V-3)/2) for U(1) (Gaussian directions = links - gauge directions - flat directions).
Hence **P = (3/2) log b + (smaller terms) for both groups, at every T.** The flat sectors see the rank of the group and nothing else. For Z_2, P -> log 8; for the level-k theory P -> 0 exactly.
CHECKED, SU(2) boxes (1;1^3), (2;1^3): dP/dlog b = 1.63(3), 1.62(2), 1.60(3) at b = 30, 300, 3000 (Monte Carlo; expected 1.5 with corrections of order 1/log b).
**Reading.** In four dimensions the exact moves lead to a theory where P is infinite, and U(1) has the same moves and the same P. The difference between the two groups is entirely in the remainder, and expanding in it is weak-coupling perturbation theory. *Dead by the U(1) filter.* The one exact large-spin to small-spin map found is Theorem 1; it goes to the dual lattice of the same spacing, not to a coarser one.

## 3. Idea A: spins cut off at a root of unity
### 3.1 The model
Labels n = 1..K-1 (n = 2j+1) of SU(2) at level k = K-2; d_n = sin(pi n/K)/sin(pi/K); S_ab = (2/K)^(1/2) sin(pi ab/K); h_j = j(j+1)/K; J = the last label (n = K-1, j = k/2), d_J = 1, h_J = k/4, J x [a] = [K-a], and S_(K-a,b) = (-1)^(b-1) S_ab.
Lattice = torus Lam with sites, links, plaquettes as 0-, 1-, 2-handles of T^4. Y = boundary of the 0- and 1-handles, a connected sum of copies of S^1 x S^2. In Y lie the framed boundary curves C_p of the plaquettes.
**Z_K(Lam; c) = tau(Y; every C_p coloured by sum_n c_n [n]) / tau(Y),** tau = Reshetikhin-Turaev invariant. For K -> infinity at fixed Lam the sphere factors become Haar integrals over the links and the crossings become trivial, which gives lattice SU(2) with plaquette weight sum c_n chi_n.
Weight: the periodised heat kernel **c_n(b) = sum_m (n+2Km) exp(-(n+2Km)^2/2b)**, which is positive (derivative of a theta function on half a period) and tends to the SU(2) heat kernel at coupling b. Centre twist B (class in H^2(T^4;Z_2)): c_n -> (-1)^(n-1) c_n on the plaquettes of B. Pf(B) = B_01 B_23 + B_02 B_13 + B_03 B_12.
Transfer matrix (Walker-Wang form, QUOTED for b = infinity, same construction with weights): T = K^(1/2) W K^(1/2), K diagonal in the labels with entries c_n/d_n > 0, W = product of commuting loop operators with eigenvalues (Sc)_l/S_1l > 0. So T >= 0, in all four directions, and the twists are operators +-1 that commute with it.

### 3.2 Theorem 1 (exact self-duality). PROVED
**Z_K(Lam;B;b) = C^(number of plaquettes) (-1)^(k Pf(B)) Z_K(Lam;B;b'), b' = K^2/(pi^2 b), C = C(b,K) > 0, on every torus lattice and for every twist.**
Proof. (i) Poisson summation: S c(b) = C c(b'). (ii) Put c = S c^, c^ = Sc. A curve coloured c equals the same curve coloured by Omega = sum_n S_1n [n] with a small meridian m_p coloured c^, since a meridian [l] on a strand [n] gives S_ln/S_1n.
Omega on a framed curve is surgery. So tau(Y; C_p(c)) = (phase)^signature tau(Y'; m_p(c^)), where Y' is the boundary of the 0-, 1-, 2-handles. The signature of T^4 is 0. Turned upside down, Y' is minus the boundary of the 0- and 1-handles of the dual lattice, and the m_p are its plaquette curves. The dual torus is again Lam; a reflection removes the change of orientation. Links and cubes are equal in number, so tau(Y) = tau(Y').
(iii) A twist on p changes c^_l to c^_(K-l), that is, it lays a sheet of label J on the closed dual surface Sigma of B. J has dimension 1 and monodromy (-1)^(l-1) with l. Orient Sigma by an integral lift; at every link the J strands cancel in pairs of opposite orientation, which leaves a J-coloured framed link. Its value is exp(2 pi i h_J Sigma.Sigma) = i^(k Sigma.Sigma), times the sign (-1)^(l_p - 1) for every crossing with a sheet l_p. Sigma.Sigma = 2 Pf(B), and the crossing signs are the twist B on the dual lattice. QED

### 3.3 Theorem 2 (the finite model does not have a gap for every b). PROVED, given T >= 0
**Let k be odd and b = K/pi. Then Z_K(Lam;B) = 0 for every torus lattice and every B with Pf(B) odd, and P(T;b) >= log(8/5) = 0.470 for every T >= 1.**
Proof. b = b', so Z = -Z = 0. Let m = twist in the spatial plane (12), T_m the transfer matrix in that sector on the cross-section (2T)^3, C the twist operator for (03). Then Tr(C T_m^t) = 0 for all t >= 1. So every eigenvalue of T_m occurs equally often with C = 1 and C = -1, and Z_m(T)^2 >= 2 Z_m(2T).
In direction 1, m is an operator +-1, so Z_m(T) <= Z(T). Let 1 >= x_2 >= x_3... be the normalised eigenvalues of T, s_1 = sum_(i>1) x_i^T, s_2 = sum_(i>1) x_i^(2T). On the cube (2T)^4 all directions agree, so Z_m(2T) >= Z(2T)(1-s_2)/(1+s_2) if s_2 < 1 (the first sign is + because Z_m > 0).
Together 2(1-s_2) <= (1+s_1)^2, and s_2 <= s_1^2. If s_1 < 1 this gives s_1 >= 1/3 and P = log((1+s_1)^2/(1+s_2)) >= log(16/10). If s_1 >= 1, then s_2 <= s_1 gives P >= log(1+s_1) >= log 2. QED
**The two ends.** Small b: strong coupling. Large b, K fixed: Theorem 1 maps it to b' -> 0 and P(T;b) = P(T;b'). So P(T;b) -> 0 as b -> infinity at every fixed T, in contrast with SU(2), U(1), Z_2. (That a passing box then gives a gap in all volumes needs the box criterion for this model; not written.)

### 3.4 Extremal example, computed
K = 3: labels 1, 2; Z_2 closed sheets with weight t per plaquette, sign (-1)^Pf(sheet). Exact numbers for P(1) = 2 log Z(1;2^3) - log Z(2;2^3):
| t | 0.05 | 0.2 | 0.3 | 0.35 | sqrt 2 - 1 | 0.5 | 0.7 | 0.9 | 0.999 |
|---|---|---|---|---|---|---|---|---|---|
| P, level 1 | 0.061 | 1.254 | 3.272 | 4.372 | **5.078** | 4.028 | 0.927 | 0.068 | 0.00001 |
| P, plain Z_2 | 0.061 | 1.261 | 3.335 | 4.449 | 4.751 | 3.491 | 2.174 | 2.080 | 2.079 = log 8 |
| Z(B)/Z on 2^4, Pf odd | 0.9999 | 0.973 | 0.837 | 0.623 | -1e-15 | -0.715 | -0.984 | -0.9999 | -1 |
CHECKED further: Theorem 1 for all 64 twists on 1^4, 1^3x2, 1^2x2^2, 1^3x3 (error below 3e-14); P(t) = P((1-t)/(1+t)) to 10 digits; vanishing for K = 5, 7, 9 on S^2xS^2, T^2xS^2, genus 2 x S^2 (below 1e-16) and not for K = 4, 6, 8. **Not checked: a nonabelian level (K >= 5) on T^4 itself.**

### 3.5 Which theory it is
On S^2 x S^2 the sum is Gaussian. From it: x = pi b/K,  **b_eff = b/(1+x^2),  theta_eff = 2 pi K x^2/(1+x^2)**, that is -1/tau_eff = -1/tau - 1/K with tau = theta/2pi + i pi b. CHECKED there: |Z_K/Z| = (1+x^2)^(-3/2) to 5 digits at K = 41, 401. As a statement on the theory on T^4 this is MODEL; Theorem 2 confirms it at x = 1, where theta_eff = pi K is an odd multiple of pi exactly when k is odd.
Consequences.
1. b_eff <= K/2pi: at finite K the effective coupling b_eff is bounded for all b.
2. The spins need K >> b^(1/2), the coupling K >> b, the angle **K >> b^2** (theta_eff ~ 2 pi^3 b^2/K). First theta_eff = pi at b = (K/2)^(1/2)/pi, then K crossings in all (MODEL). For K between b^(1/2) and b^2 the cut-off looks harmless and the theory is not SU(2) at theta = 0.
3. PROVED part: no bound P(T) < 0.47 can hold uniformly on {K >= pi b}.
4. What is lost as q -> 1 with b -> infinity: exactly the provable end. Large b at fixed K is the mirror image of strong coupling, behind the point x = 1. The piece [0, c K^(1/2)] that tends to SU(2) contains no provable end except b small: transport on it is form 3 again.
5. No other finite cut-off helps. A finite set of labels with topological invariance at b = infinity has either trivial braiding, and then it is a finite group (Deligne, QUOTED from memory), or phases as above. Cutting the spins at J by hand only bounds b_eff by about J^2 (MODEL).

**Filters.** theta = pi: seen, it kills the idea. U(1): the analogue is Z_N, N odd, with a quadratic form. Theorem 1 holds with b' = N^2/(4 pi^2 b), both ends pass, and the phase of a closed sheet on T^4 depends only on its class, so the local theory is Z_N gauge theory. That has a massless phase between the ends for large N (QUOTED: Froehlich-Spencer 1982, read as a search summary). So "positive transfer matrix + exact self-duality + both ends pass" never gives the middle. Z_2: K = 3 above.

## 4. Idea C: signs and inequalities
**Proposition 3. PROVED (exact 6j arithmetic, one program).** No choice of orthonormal bases of the intertwiner spaces makes the plaquette operator chi_(1/2)(U_p) entrywise nonnegative in the spin-network basis.
Proof. Four corners with one outer leg each, spins (1/2, 1, 1/2, 1), so all intertwiners there are unique. The states (j_1..j_4) = (0,1/2,1/2,1) -> (1/2,0,1,1/2) -> (1,1/2,1/2,0) -> (1/2,1,1,1/2) -> back are four allowed moves with product of matrix elements **-1/216**. The product does not depend on phases. QED
The square of the product is exactly 1/216^2 (rational arithmetic). CHECKED: of 38 classes of outer legs with spins up to 3/2, 27 allow no sign choice, among them (1/2,1/2,1/2,1/2). The formula was tested by chi_1 = chi_(1/2)^2 - 1 (3e-16).
**Reading.** The dual weights are positive for U(1) and Z_2, that is, for two of the filters, and not for SU(2). A proof from dual positivity would prove too much. Log-concavity of the Bessel weights holds for U(1) as well.
**A positive form of the ratio exists and is a restatement.** With S, A = traces of two copies of T^T on symmetric and antisymmetric pairs: exp(-P) = Z(2T)/Z(T)^2 = (S-A)/(S+A), S >= A >= 0. P small means A small: that no two levels compete.
**Comparison with subgroups.** P_SU(2) <= P_U(1) at equal b, even if true, is useless: the free photon alone has P = 1.94 (oscillators, computed).
**Filter for the panel: the binary icosahedral group 2I (order 120).** Every spin j <= 5/2 stays irreducible and the first new invariant is at j = 6. So any identity or inequality in which every link carries total spin at most 11/2 is the same for 2I and SU(2). For 2I, P -> log 636 = 6.46 as b -> infinity at fixed T (commuting quadruples/120, counted). A proof has to use spins that grow with b.

## 5. Best survivor
None as a route. The first lemma of idea A is Theorem 1; Theorem 2 is the proof that the idea stops, at b = K/pi for odd k at the latest. OPEN and not worth more time: the same for even k; the first crossing at b ~ K^(1/2).
Use for others: the level-k family is finite, has a positive transfer matrix, exact numbers at K = 3, passes at both ends and fails in between. An argument can be tried on it before it is tried on SU(2).

## 6. Self-review, sources
- Attack first: Theorem 1 (iii), framing and pairing of the J strands; the identification of the transfer matrix with weights (only the b = infinity case is in the literature quoted); "Y' upside down" for the hypercubic lattice. The proof is by standard surgery (Roberts type); no novelty claimed.
- Heat kernel weight, not Wilson. With e^(b cos) sampled at the K-1 angles, Z(B) still changes sign between b = 0 and b = infinity for odd k (Theorem 1 (iii)), so it vanishes somewhere for every box, at a place that may depend on the box; Theorem 2 as stated is for the heat kernel weight.
- Searches (23 Dec): no recent paper with a level-k cut-off of 4D SU(2) and its theta angle was found; four queries, not exhaustive. Known relatives: Crane-Yetter theory is invertible for these labels (arXiv 2506.04864, abstract); abelian lattice models with such phases, Cardy-Rabinovici and Honda-Tanizaki (arXiv 2009.10183, abstract); dual form of 4D SU(2) and its signs, Cherrington (arXiv 0808.3624, 0910.1890, abstracts).
- Left out as out of bounds: correlation inequalities for products of characters; growth of twisted sectors.
- Files: dual_tests.py/.log (1 s), dual_box.py/.log (78 s). Nothing running, nothing committed.

## 7. Verdict
1. Exact coarsening at b = infinity: dead, P ~ (3/2) log b for SU(2) and U(1) alike.
2. Root-of-unity cut-off: dead, it is a theta angle ~ 2 pi^3 b^2/K; at b = K/pi and odd k the box test fails at every size (Theorem 2).
3. Dual positivity: dead, exact negative loop -1/216; positive only for the filters. None survives.
