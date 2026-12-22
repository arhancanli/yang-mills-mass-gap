# SEEDS2: the test P(2;b) <= 0.0445 up to b = 0.85, and a plan for b of about 1

23 December 2026. Continues ../SEEDS.md (version 1, refereed in ../referee1/REPORT.md). Wilson action, G = SU(2), b = 4/g^2, notation of version 1. **Revision 1.** Refereed once by an internal AI referee (referee1/REPORT.md); the required changes are applied (section 11). The referee has not seen the revised text and programs. No outside review. Fixed b only: nothing here is about the continuum limit.
Labels: PROVED (paper proof here, numbers in ball arithmetic, second program agrees), CHECKED (numerical evidence), ESTIMATE.
Credit: the method (criterion on one box, slices, K^(1/2) W K^(1/2) with a spin cut-off) is A. Francescato's; see version 1, sections 1 and 7, for the other sources.

## 0. Results

1. **PROVED (sections 1 to 6).** For every b in (0, 0.85]: P(2;b) = 2 log Z(2,4,4,4) - log Z(4,4,4,4) <= 0.0444 < 0.0445 (21 cells; largest value 0.04412 in the first program, 0.04439 in the second, which uses one weaker step). For every b in (0, 0.8]: P(2;b) <= 0.02157 in the first program and 0.02171 in the second, on the same 24 cells; both are below the older threshold 1/46 = 0.021739.
2. **Corollary (Theorem 1 of version 1, with the added proofs of the referee's items 2 to 5).** For every b in (0, 0.85] and all periodic slices with sides >= 4: gap >= 0.0123 in lattice units; for b in (0, 0.8]: gap >= 0.517.
3. For comparison: H. T. Rajabu (Zenodo 25434121, December 2026, unrefereed; we opened only part of the supplement) claims a gap for b <= 0.81379 for the transfer operator in the infinite-volume state built with free boundaries. Our statement is a different one: a gap, uniform in the size, on finite periodic slices with sides >= 4, for b <= 0.85, checked only by internal AI referees. We do not derive either statement from the other. The range of b is larger here; the results are not the same theorem. No claim of novelty.
4. b = 0.856 is not certified (0.0481). Version 1 stopped at 0.77 with 0.0425; there the new bound is 0.0117.
5. Stage 2: a design and a cost table (section 8), exact state counts to E = 16, and one new tool for the tail, a cut-off layer by layer. The code for the three-dimensional overlaps is **not written**. ESTIMATE: b of about 1.0 from the slice 2^3; about 1.2 to 1.25 with momentum sectors; 1.5 to 1.9 needs T = 3 on 3 x 6^3 (section 9).

| b | 0.5 | 0.65 | 0.7 | 0.75 | 0.77 | 0.8 | 0.82 | 0.84 | 0.85 |
|---|---|---|---|---|---|---|---|---|---|
| version 1 | 0.00085 | 0.0079 | 0.0158 | 0.0317 | 0.0425 | 0.0693 | 0.102 | - | 0.210 |
| now (first program, rounded up) | 0.00023 | 0.0023 | 0.0045 | 0.0089 | 0.0117 | 0.0183 | 0.0250 | 0.0354 | 0.0427 |

Cost: 3 seconds of processor time for each list of cells in the first program, 60 seconds for the second program (both lists and the planted errors), under 200 MB.

## 1. What is new, in one paragraph (intuition)

The bulk term cancels in P; what is left are closed surfaces that wind around the short sides, and losses. Version 1 subtracted the winding surfaces by lower bounds for flux strings and lost their higher orders. Now they are removed exactly: a centre twist in a plane multiplies every surface winding around that plane by -1, so the average of the squares of the four twisted partition functions is the sum over fluxes of the squared weights. Only upper bounds are needed. The same signs act inside the 3D slice, where they cancel most of the pairs of strings. The other changes: open blocks for the lower bound (every cube enters with the right power, no logarithm of a sum), the block of excited states split by energy, and exact 2D integrals wherever strings are parallel. The group enters through u_n, the fusion rules and the centre.

## 2. Doubling with twists

A twist m_ij = 1 in the plane (i,j) means: the plaquettes of one stack (one plaquette in every parallel (i,j) plane) carry w(-U) in place of w(U). The position is irrelevant (change U_l -> -U_l). Z(...;m) is the twisted partition function.

**Lemma 1. PROVED.** For time along x and a slice with sides (4,2,2) in the directions (t,y,z):
Z(4,4,2,2; m_yz) <= (1/4) sum over m_xy, m_xz of Z(4,2,2,2; m_xy, m_xz, m_yz)^2, and Z(4,4,4,2) <= (1/2) sum over m_yz of Z(4,4,2,2; m_yz)^2.
Proof. The twist m_yz lies in the slice: W becomes W^(m) > 0, still invariant under the centre transformations C_i (multiply by -1 the i-links that cross one section), so T >= 0 commutes with C_i and splits into flux sectors e. The twists m_xy, m_xz insert C_y, C_z into the trace. So Z(4,2,2,2;m) = sum_e (-1)^(m.e) A_e with A_e = Tr_e T^2 >= 0, and by Parseval sum_e A_e^2 is the average of the four squares. Finally Tr_e T^4 <= (Tr_e T^2)^2. The second statement is the same with one plane. QED
By permutation of x, y, z the value depends only on k = number of twisted planes. With upper bounds z_0, ..., z_3 (all Z(..;m) = Tr T^4 are positive):
**log Z(2,4,4,4) <= log { (1/2) [ ((z_0^2 + 2 z_1^2 + z_2^2)/4)^2 + ((z_1^2 + 2 z_2^2 + z_3^2)/4)^2 ] }.**

**Lemma 2 (one twist class). PROVED.** Let T^(m) be the transfer matrix on 2^3, a = Z_3^(m)(2^3) its vacuum entry, c the column, J the block of the neutral states other than the vacuum, j >= |J|_HS. Then z <= lambda^4 + (j^2 + |c|^4/a^2)^2 + sum over e != 0 of Tr_e T^4, with lambda <= a + |c|^2/a + c^T J c/a^2 + |c|^2 j^2/(a^2 (a - j)).
Proof. The bound of lambda is that of version 1, 4.5 (increasing in a; the condition is asserted). For the rest: sum over i >= 2 of lambda_i^2 = a^2 + 2|c|^2 + |J|_HS^2 - lambda^2. The vector T.1 gives lambda >= (a^3 + 2a|c|^2)/(a^2 + |c|^2), because c^T J c >= 0. With x = |c|^2/a^2, (1+2x)^2/(1+x)^2 >= 1 + 2x - x^2, so lambda^2 >= a^2 + 2|c|^2 - |c|^4/a^2. QED

**Lemma 3 (charged sectors). PROVED.** Split a sector into the states with E = 2 and the rest, T = [A B; B^T D]. Let beta = |B|_HS^2, delta = |D|_HS^2. Then Tr T^4 <= (|A| |A|_HS + beta)^2 + (delta + beta)^2 + 2 beta (|A| + delta^(1/2))^2.
Proof. Tr T^4 = |T^2|_HS^2, and the blocks of T^2 are A^2 + B B^T, B^T B + D^2, AB + BD. QED
For two and three fluxes: Tr T^4 <= (Tr T^2)^2.

## 3. The slice 2^3 as two layers, with signs

Layers perpendicular to z, V^s = weight of a layer, s = 1 if the plane (x,y) is twisted, (V_A)_ij = int V^s A phi_i phi_j. For functions A of layer 0 and B of layer 1
int W^(m) A B = sum over i,j of s_i K_i K_j (V_A)_ij (V_B)_ij, s_i = (-1)^(m_xz e_x(i) + m_yz e_y(i)), e(i) = flux of phi_i. (The twists m_xz, m_yz insert the centre into one of the two bonds.)

**Lemma 4 (flux rule; item 1 of the referee's report). PROVED.** (V_A)_ij = 0 unless e(i) + e(j) = e(A) mod 2. Proof: multiply by -1 the x-links crossing one section; V^s does not change, and phi_i changes by (-1)^(e_x(i)). QED
Consequences. For A neutral: i and j have the same flux. For A of flux x: the entry i = j = 0 vanishes; and two states with E = 2 have together flux 0 or (1,1), so **no entry with E_i = E_j = 2 occurs.** This is why the rest of a charged function starts at u^6 and not at u^4.

**Rests. PROVED.** Let g >= int V^2 A^2 and s_4 = sum over E_i >= 4 of K_i^2 sup rho_i (version 1, Lemma 2).
- Neutral A: the pairs (0; E = 4) and (E = 2; E = 2) are explicit. The rest of sum K_i K_j (V_A)_ij^2 is at most (2u^6 + 32u^6 + s_4) g: (0; E >= 6) in both orders; one of the 4 strings (sup L^2 = 4) with E >= 4, in both orders; E_i, E_j >= 4 by the arithmetic-geometric mean and completeness.
- Charged A: explicit 2u^2 (or 0, see below) times the two strings of the same flux; the rest is at most 2u^4 (g - explicit) + (32u^6 + s_4) g.
- Products: explicit terms times explicit terms (both lists sorted, which bounds every pairing), plus (rest_A rest_B)^(1/2).
- **Signs.** For two parallel strings that are neighbours in the direction z the two bonds contribute u^2 (1 + s) with s = -1 if the plane is twisted. So the leading term 2u^2 cancels, and only the rest remains (0.0097 against 0.096 at b = 0.85).
- Twist inside a layer: all exact 2D sums get the factor (-1)^n for one region. All bounds are evaluated for s = 0 and 1, and the larger value is used where both occur.

**Exact 2D integrals.** With Q = diag(u_n), N the fusion matrix of spin 1/2, X = N^2 - 1, and f_k(n) the coefficient of a plaquette with chi_1^k inserted (f_0 = u_n, f_(k+1)(n) = [n f_k(n-1) + (n+2) f_k(n+1)]/(n+1)): strings A(L_0) B(L_1) times insertions give sum over n,m of (faces of region 1)(n) (faces of region 2)(m) A_nm B_nm. Used for all polynomials in two parallel strings and plaquettes. Where strings in both directions occur, the weight is bounded on the cut torus: every face with a plaquettes contributes at most D(a) = sum (n+1)^2 u_n^a, and then Haar integrals are exact. For two parallel strings M_0, M_1 crossing a single string the cut torus is two discs, not one. There we use first |V A M_0 M_1| <= V |A| (M_0^2 + M_1^2)/2 (V >= 0, also with a twist), and then one disc for each term, D(4).

**Z_3^(m)(2^3).** With k = (-1)^(m_xz) + (-1)^(m_yz), q = (-1)^(m_xz + m_yz), I(.) = int V^s (.):
I(1)^2 + 2[u^4 (4 I(p)^2 + 2 I(LL')^2) + 4u_2^2 I(chi_2)^2] + 2k u^4 (I(L^2)^2 + I(LL')^2) + 16k u^6 I(L t)^2 + k T_1 + q T_11 + rest,
t = string deformed over one plaquette; T_1 between 4u^8 I(L^2)^2 and 4u^8 int V^2 L^2 (the 4 deformed strings of one direction); T_11 between u^8 (4 I(L^2)^2 + 8 (2 - D(4))^2) and u^8 (4 int V^2 L^2 + 8 r D(4)) (4 staircase loops, 4 crossings with two states each). The x- and y-terms cancel exactly for k = 0 by the symmetry x <-> y; the second program does not use this. In the rest, the states with E = 6, 8, 10 enter with the smaller of sup rho int V^2 and (states) x product of D(a) over the faces.
At b = 0.85, k = 0: between 1.01376 and 1.01396.
**W_0p** (plaquette) is computed in the same way, all terms up to total order u^6 explicit; the convexity estimate of version 1 is not needed. At b = 0.85: 0.4233 to 0.4249 without twists. The lower bound of W_0p needs the signs of the explicit terms. Put the twisted plaquette outside p (its position is irrelevant). Then every product (V_p)_ij V_ij in the explicit list is >= 0: both factors have the sign of their term with the smallest labels. For the pair (L_0, L_1) the second factor vanishes when the layer is twisted.

## 4. Column and block

- E = 4: adjacent pairs, 4 for each plane, with the sign rule (each pair can be read in one layer or in two; the smaller bound is taken, which contains the referee's remark W_a <= R_L); 6 diagonal pairs (main term 4u^2 I(L^2) I(LL')); 12 strings with label 2.
- **Bent hexagon (96) and corner hexagon (32). PROVED.** As in version 1, W_0t = sum_j K_j <phi_j V A, K phi_j V A> with a two-link path A. Let i run over the functions with spin 1/2 at the two ends (8 paths with E = 2, then E >= 4). Then W_0t <= u^2 (2 I(1)^2 + I(p)^2/2) + rho, for the corner 2u^2 I(1) I(p) + rho, with
 rho = u^4 (2 int V^2 - 2I(1)^2 - I(p)^2/2) + u^4 (I(L^2)^2 + I(LL')^2 + 2 I(L t)^2) + 16u^6 int V^2 + 8u^6 int V^2 L^2 + 2u^4 sum over E_j >= 4 of K_j int V^2 phi_j^2.
 The terms are (j = 0; E_i >= 4), (E_j = 2; E_i = 2) [A closed with one of the 8 paths is a string, a deformed string, a plaquette or has flux (1,1)], (E_j >= 4; E_i = 2), (E_j = 2; E_i >= 4), and both >= 4. For the corner use 2xy <= x^2 + y^2.
- Joined and fused states: version 1 and items 9 of the report, with int V^2 t^2 <= r D(2)^2 and r D(1) D(3) at coupling 2b (cut torus) in place of sup t^2.
- E >= 8: at most u^8 [int W^2 - a^2 - sum_p W_0p^2], with lower bounds of a and W_0p of the same twist class. Here and below int (W^(m))^2 A^2 is the twisted integral at coupling 2b; it is bounded with the larger of the two values s = 0, 1, and for A = 1 by the untwisted Z_3(2b), since |Tr C tau^2| <= Tr tau^2 for a centre element C commuting with tau >= 0 (applied after a rotation that turns the twisted plane into a vertical one).
- Block, Hilbert-Schmidt: (E = 4; E = 4) + 2 (E = 4; E >= 6) + (E >= 6; E >= 6). The second is at most 2u^10 sum over E_s = 4 of int W^2 s^2 (instead of u^8). The first: M_st = K_s^(1/2) W_st K_t^(1/2) is positive, so |M|_HS <= sum over g of |M_gg|_HS for any partition of the states (M >= 0 gives M_gh = M_gg^(1/2) C M_hh^(1/2) with |C| <= 1, hence |M_gh|_HS^2 <= |M_gg|_HS |M_hh|_HS.); we take 3 groups of 8 plaquettes (one plane each) and 3 groups of 10 (one string direction: 4 adjacent pairs, 2 diagonal pairs, 4 with label 2), all entries bounded by section 3.
- c^T J c: its root is at most the sum of the roots for plaquettes (second moment of the sum of all plaquettes, as in version 1, for each twist class), for the other E = 4 states, and for E >= 6 (with |J|_HS restricted to E >= 6). In a twisted class the W_0p have the signs of the twist and two sizes. With sigma_p the sign of p in W^(m) and w the largest |W_0p|: c_P^T J c_P = u^8 int W (sum_p |W_0p| sigma_p chi_p)^2, so its root is at most 2u^4 w (int W Y^2)^(1/2) + u^4 sum_p (w - |W_0p|) W_pp^(1/2), with Y = sum_p sigma_p chi_p/2.
- One flux: A = the 4 strings (diagonal W_LL, neighbours, diagonal pair); beta = 4 x 8u^6 (W_Lt^2 + W_Lt'^2) + 4u^8 int W^2 L^2; delta = (16u^4 W_tt)^2 + 32u^10 int W^2 t^2 + (E >= 6), t a deformed string.
- Two fluxes: 32 states with E = 4. For two strings L, L' crossing at a site the two states are LL' and (2 chi_1(gh) - LL')/3^(1/2); rho = sum of squares has Haar mean 2 and int rho^2 = 64/9, so int W rho <= 2 D(4) I(1) + (rest)^(1/2)(...). This replaces the step of version 1 that used the positivity of <chi_2>, which we do not know for twisted weights.
- The 32 states with two fluxes are 8 pairs of crossing strings with two states each, 8 pairs of perpendicular strings in different layers (W_ss = int W L^2 L'^2), and 8 staircases.
- **Loops t of length 4 with flux (deformed strings, staircases).** W_tt and int W^2 t^2 are not the numbers of a straight string. Read t in one layer and use section 3 with A = t^2, B = 1. The layer cut along t is an annulus of area 4, so int V t^2 = I(L^2), int V t^2 p = I(L^2 p) for each of the 4 plaquettes, and int V^2 t^4 = int V^2 L^4. Other explicit terms, t a deformed string, L_0, L_1 the parallel and M_0, M_1 the perpendicular straight strings: int V t^2 L_i^2 = y := sum over n,m of u_n u_m^3 ((N^2)_nm)^2 (t and L_i bound one plaquette); |int V t^2 L_0 L_1| <= y (Cauchy-Schwarz); |int V t^2 chi_2(L_i)| <= max(y, I(L^2)); int V t^2 M_i^2 and |int V t^2 M_0 M_1| <= D(4); |int V t^2 chi_2(M_i)| <= 2^(1/2) D(4). The last three hold because each of t and M_i has a link that the other has not, and the layer cut along both is a disc. For a staircase they hold for all four straight strings. The rest is (34u^6 + s_4) int V^2 L^4, as for every neutral A.

## 5. Lower bound for Z(4,4,4,4) by open blocks

Let I be one lattice step with free ends. For every slice w (sides periodic or free) with a periodic time direction of length 4: Z(4 x w) >= lambda_1^4 >= [Z(I x w)/Z(w)]^4 (trial vector W^(1/2)). Used once for each direction:
**log Z(4^4) >= 256 log Z(I^4) - 256 log Z(I^3) - 64 log Z(4 x I^2) - 16 log Z(4^2 x I) - 4 log Z(4^3). PROVED.**
- Z(I^3) = sum (n+1)^2 u_n^6 (surface of a cube). Z(4 x I^2) = Tr M^4, M_nm = u_n^2 u_m^2 int w chi_n chi_m, exact.
- Z(I^4) = sum_s K_s W_0s^2 on the cube >= the terms of: vacuum, 6 plaquettes, 6 plaquettes with label 2, 12 loops around two faces, 4 around three faces, 3 pairs of opposite plaquettes, 6 loops of length 8. All are exact on the sphere: sum over n,m of (n+1)(m+1) u_n^a u_m^(6-a) N_nm.
- Upper bounds of Z(4^2 x I) and Z(4^3): transfer matrix on the ring of four plaquettes with free edges (vacuum entry 1, |c|^2 = Z(4 x I^2) - 1) and on the 2D torus 4 x 4 (|c|^2 = Z(4^2 x I) - a^2), with the bound of Lemma 2; all sectors together in the Hilbert-Schmidt norm; E = 4 and 6 explicit (On both graphs every cycle has length at least 4. So a state with a label 2 or with two cycles has E >= 8, and the states with E = 6 are the simple cycles of length 6.), E >= 8 by Hoelder at the vertices.
Expansion: 4096u^6 + 18432u^10; the series of log Z(4^4) starts with 4096u^6 + 36864u^10 (hand count of pairs of cubes: 9 per cube, 4u^10 each). At b = 0.85: 0.31758; the two terms of the series give 0.3216.

## 6. Theorem

**Theorem. PROVED.** For every b in (0, 0.85]: P(2;b) <= 0.0444. Proof: the normalised Z of every periodic box is nondecreasing in b (version 1, Lemma 1), so on a cell [b1,b2] P(b) <= 2 up(b2) - low(b1). The 21 cells are in cover2.log; both programs give less than 0.0445 on each. QED
The corollary uses Theorem 1 of version 1 at size 2. Its time step (if D(n;w) <= d(r), r <= 1/4, then D(qn;w) <= d(r^q)) is proved in item 2 of the referee's report: with x_i the ratios to the top eigenvalue, -(1/2) dD/dq >= log(1/r) [R/(1+R) - P/(1+P)], R = sum x_i, P = sum x_i^2, and for given D the bracket is smallest at R = r.

**Losses at b = 0.85** (in P, from cert2.log; rough). E >= 8 in the column 0.008; c^T J c 0.007 (true value about 0.003); charged sectors 0.005; spread of Z_3 0.005; hexagons and other E = 6 0.005 (true about 0.003); lower bound for 4^4 0.004; the doubling itself about 0.011 (section 8). Next by hand: better int W^2 L^2 (the bound is 128, the measured value 63(2)); E >= 8 split by layers. ESTIMATE: 0.86 to 0.87.

## 7. Checks

- `check_all2.sh` (PYTHON with python-flint, mpmath, numpy) repeats everything; with `mc` also the Monte Carlo.
- `cert2.py` (python-flint) and `check2.py` (mpmath intervals; own Bessel series; dense fusion matrices; label sets rebuilt from cycles; cycle counts by an Ising sum; tables of enum.c). While writing, the second program differed from the first in the lower bound: a missing square, in the second program. After the correction all intermediate numbers agree to 1e-6 relative, except where the second one deliberately uses the weaker step for k = 0.
- The second program evaluates all cells of both lists, (0, 0.85] and (0, 0.8]. It has its own implementation of the bound for the loops t: it finds the 12 loops of a layer by search and checks the topology used in section 4 (annulus; one plaquette and an annulus; disc).
- Must fail, all rejected by both programs: the number of a straight string in place of the one for the loops t (b = 0.85; refused at coupling 2b); the terms y dropped in that bound; b = 0.856; only the class with three twists in place of the average (gives P < 0 at b = 0.15); a corrupted table. By the second program also: a list of cells with one cell left out. By gap2.py: threshold 0.0446.
- **Exact test in Z_2 gauge theory** (`z2test.py`; idea of the referee): u = 0.1, 0.2, 0.3, all twist classes on 2^3 and the boxes (4;2,2), (4;4,2), (4;4,4) in 3D. Lemmas 1 to 4, the signed formula for Z_3, the cancellation in a twisted plane, the hexagon rest and the open blocks all hold; for example at u = 0.3 lambda = 1.09295 <= 1.09397, adjacent strings in a plain plane 0.2047 <= 0.2080, in a twisted plane exactly 0.
- **CHECKED by Haar sampling** on 2^3 at b = 0.85 (`mc2.c`, 1.2e8 samples, all 8 twists): no violation in 22 overlaps; some values:

| | measured | bound |
|---|---|---|
| Z_3, k = 0, 1, 2, 3 | 1.0135(7), 1.0059(4), 0.9987(4), 0.9922(7) | 1.01396, 1.00629, 0.99886, 0.99165 |
| W_0p, one twist: in the twisted plane / other planes | 0.4124(3) / 0.4206(3) | 0.4133 / 0.4216 |
| W_pp; same layer; other layer | 1.103(1); 0.187(1); 0.182(1) | 1.106; 0.190; 0.189 |
| adjacent strings, plain / twisted plane | 0.0859(7) / 0.0004(7) | 0.0961 / 0.0097 |
| bent, corner, joined, fused | 0.093(1), 0.037(1), 0.076(1), 0.009(1) | 0.099, 0.045, 0.126, 0.064 |
| int W^2, int W^2 L^2 | 63(2), 63(2) | 80, 128 |

- Both programs use the formulas of sections 2 to 5. referee1/ tests the formulas themselves: own Monte Carlo in the twisted Gibbs measures, own sampling of the 2D integrals, exact Z_2 gauge theory, an own count of the series to order u^8.
- Self-review. Limits: b -> 0 gives P <= 3510u^8 (at b = 0.15), above the true 480u^8. Units: P and log Z are numbers, the gap is in lattice units. Extremal case: P itself crosses 0.0445 at b of about 1.3 to 1.4 (ESTIMATE of version 1).

## 8. Stage 2: the three-dimensional input by computer

**What limits the chain itself (ESTIMATE, leading order, hand count).** With exact numbers for the slice 2^3, the doublings of section 2 still replace sum lambda_i^4 by (sum lambda_i^2)^2. This costs 2 x (2 x 334 + 710) u^8, so the bound is about 3200u^8: 0.0106 at b = 0.85, 0.036 at 1.0, 0.0445 at 1.03. Splitting every flux sector also by momentum (4 x 2 x 2 translations in the first doubling, 4 x 4 x 2 in the second) leaves about 600 to 700u^8, 0.0445 near b = 1.28. This needs upper bounds for boxes glued with a shift, or lower bounds for the traces with momentum != 0.

**A better cut-off (new tool). PROVED:** for a set S of links, the sum over states with E_S >= R of K_t W_0t^2 is at most u^R M(S), M(S) = <W, (1_S x K_rest) W>: two copies of the slice with the links of S identified and the others coupled by K. (K_t <= u^R K_rest,t.) So the price is the squared weight of the plaquettes inside S only.
CHECKED (`merge.c`): 

| b | all links: int W^2 | S = all x,y links | S = one layer |
|---|---|---|---|
| 0.85 | 69(6) | 4.7(1) | 1.99(3) |
| 1.0 | 350(80) | 9.0(8) | 2.42(7) |
| 1.1 | 1160(390) | 15(2) | 2.7(1) |

This answers the obstacle named in version 1, section 3: a cut-off E_layer <= R in each layer costs 2 to 3 u^(R+2) in place of 10^2 to 10^3 u^(R+2).

**States.** Exact counts (`counts.py`; the values to E = 10 agree with version 1):

| E | 4 | 6 | 8 | 10 | 12 | 14 | 16 |
|---|---|---|---|---|---|---|---|
| 2^3, neutral | 54 | 368 | 6423 | 74 712 | 879 664 | 8 937 624 | 83 682 081 |
| 2^3, all fluxes | 198 | 3364 | 47 127 | 605 772 | 6 946 688 | 71 592 708 | 668 178 225 |

A 2 x 2 layer has 1, 4, 30, 112 closed states at E = 0, 2, 4, 6, but 1, 8, 64, 376, 1988, 8808, 35 752 multiplets with open ends at E = 0, ..., 6. The open ones are needed whenever links leave the layer.

**Design.**
1. *Layer tables.* Basis: spin networks on the 2 x 2 torus with spins J_x at the 4 sites. Table V_ij[A] = int V A phi_i phi_j for A = layer part of the outer states. V in characters: the plaquette labels are summed exactly (few regions), each link integral is a projector on invariants (dimension at most 4 here), each site is a contraction of 4-valent invariants. No large 3nj symbol is needed; precision by interval arithmetic or by a stated rounding bound.
2. *Overlaps.* W_st = sum over i,j of s_i K_i K_j V_ij[s_0,t_0] V_ij[s_1,t_1] with contracted site indices; i,j up to E_i + E_j <= e, rest by section 3 (Cauchy).
3. *Reduction.* 8 translations and 48 cube elements: about E = 8: 40, E = 10: 300, E = 12: 2700 orbits (counts divided by 384, a little more for symmetric states). Four twist classes only change signs.
4. *Assembly.* Column to E_c, block J for E_s <= 4 or 6 against E_t <= E_c, charged blocks the same; tails by M(S) (a rigorous bound of M(S) is one more small computation of the type of section 3) or int W^2.
5. *Independent pieces.* One job = one orbit of pairs (s,t): plain C, deterministic, output one line (orbit, interval, checksum). A separate checker needs only the lines: it tests Bessel's inequality sum_t W_st^2 <= int W^2 s^2, positivity of the 4 x 4 minors of W, the values of section 3 for E <= 6, and random orbits by Monte Carlo; then it does step 4.

| Column up to E | states (orbits) | tail 32u^(E+2) int W^2 at the b shown | block J | memory | core hours | b reached |
|---|---|---|---|---|---|---|
| 6 (this work, by hand) | 422 | 0.008 at 0.85 | E = 4 | 0.1 GB | 0.001 | **0.85 PROVED** |
| 8 | 6845 (about 45) | 0.0008 at 0.9 | 4 x 8 | 1 GB | 1 to 10 | about 0.92 |
| 10 | 81 557 (about 350) | 0.0003 at 1.0 | 6 x 8 | 4 GB | 10^2 to 10^3 | about 0.97 |
| 10, with momentum sectors | same | 0.0028 at 1.1 | 6 x 10 | 8 GB | 10^3 | about 1.1 |
| 12, with momentum sectors | 961 221 (about 3000) | 0.002 at 1.2 | 8 x 12 | 30 GB | 10^4 to 10^5 | about 1.2 |

All entries after the first row are ESTIMATES: orbits x (pairs of open multiplets) x (seconds per contraction, not measured). The code was not written in this step: the block J needs intertwiners at 6-valent sites and a test suite of its own. Nothing of stage 2 was run except the counts and the sampling.
Order of work: (a) layer tables to E = 4 with open ends, tested against the exact 2D integrals of section 3 and `mc2.c`; (b) the column at E = 8 and 10 (this alone removes 0.008 + 0.003 of the losses at 0.85); (c) momentum sectors, by hand; (d) the blocks.

## 9. Which box or threshold for b of 1.5 to 2? (ESTIMATE)

| Test | threshold | leading term of P | leading term reaches the threshold at | realistic ceiling |
|---|---|---|---|---|
| T = 2, 2 x 4^3 | 0.0445 | 480u^8 | b = 1.34 | 1.3 to 1.4 |
| T = 3, 3 x 6^3 | 0.0499 | 1296u^12 (tubes around 648 plaquettes) | 1.97 | about 1.9 |
| T = 4, 4 x 8^3 | 0.0526 | 3072u^16 | 2.5 (outside the range of the series) | not estimated here |

- **A larger threshold does not help much.** P grows like u^(4T): 0.058 in place of 0.0445 moves b by about 3 percent at T = 2. The size T decides.
- **Elongated boxes do not help.** Fixed small cross-sections prove nothing, and shorter transverse sides lose the ratio of the volumes (version 1, section 2). Sides larger than 2T are implied, not required.
- **T = 3 on 3 x 6^3 is the box for 1.5 to 1.9.** The slice 3^3 has 81 plaquettes. With one cut-off for the whole slice (tail u^(E+2) int W^2) the needed E + 2 is about 46 at b = 1.5 and 76 at 1.9: not realistic. With the cut-off layer by layer (three layers 3 x 3, 9 plaquettes each) it is about 14 per layer at 1.5 and 20 at 1.9, the range of Francescato's own runs on 3 x 3 (142 177 closed states at 16). What is missing: the tables with open ends on 3 x 3 (on 2 x 2 they are 300 times more numerous than the closed states at E = 6), a contraction of three layers with such a bond, the trial state for 6^4, and flux and momentum sectors for side 3. We give no core hours for this; first the same scheme should be tested at T = 2.

## 10. Files

cert2.py, cert2.log, cover2.log, cover2_080.log (certificate); check2.py, check2.log (second program); gap2.py; z2test.py, z2test.log; mc2.c, mc2_compare.py, mc2.log; merge.c, merge.log; counts.py, counts.log; check_all2.sh. referee1/: the report and its tests, run on the programs before Revision 1. The tables shells.json, shells2.json, enum2.txt, enum3.txt, and check.py, threshold.py of version 1 are read from the folder above.

## 11. Revision 1 (23 December 2026)

After referee1/REPORT.md, items 1 to 8. No threshold and no cell changed.
1. **Section 4, both programs.** The bounds of int W t^2 and int W^2 t^2 for the 16 deformed strings and the 8 staircases are now those of the new item of section 4. Before, the numbers of a straight string were used without a proof. At b = 0.85: 1.02049 (straight string 1.02084); at coupling 2b = 1.70: 2.5139 (straight string 2.5060). At coupling 2b the old number was too small for this proof at every b tested from 0.55 on, not only near the end. Largest cell of (0, 0.85]: 0.0441119 in the first program (0.0441113 before), 0.0443828 in the second (0.0443822 before).
2. **(0, 0.8].** The second program now evaluates these 24 cells too: at most 0.0217042; first program 0.0215618. Gap 0.517 (from P <= 0.0218) in place of 0.519.
3. Section 0, item 3: new text of the comparison.
4. Reasons added in sections 3 (two parallel strings across a string; signs in the lower bound of W_0p), 4 (partition of the block; c^T J c in twisted classes) and 5 (states with E = 6). They change no number.
5. Rounding: 0.04439 in section 0; the second row of the table there is rounded up. Section 7: what the tests cover; new planted errors for the new bound, also in the first program.
6. The referee's programs planted.py and compare2.py run on the revised programs without a failure. series_gap.py and cells080.py replace lines that are now changed, so they stop at an assertion; their logs belong to the version before. The logs in referee1/ are unchanged.
7. gap2.py prints the gaps to the nearest digit; the text uses values rounded down (0.0123, 0.517).
