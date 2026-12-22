# SEEDS: a certified test on small boxes for 4D SU(2) lattice gauge theory

22 December 2026. Wilson action, G = SU(2), b = 4/g^2. Refereed once by an internal AI referee (referee1/REPORT.md; see Revision 1 at the end), no outside review. Fixed b only: nothing here is about the continuum limit.
Labels: PROVED (paper proof here, numbers in ball arithmetic, second program agrees), QUOTED, CHECKED (numerical evidence), ESTIMATE.

## 0. Answers

1. **PROVED (section 4).** For every b in (0, 0.77]: P(2;b) = 2 log Z(2,4,4,4) - log Z(4,4,4,4) <= 0.044423 < 0.0445. At b = 0.72 the bound is 0.0208, below our older threshold 1/46; at b = 0.77 it is 0.04248.
2. **PROVED (section 2).** At size T = 2 the threshold is 0.0445 (1/46 = 0.0217 was for all sizes at once). So for every b in (0, 0.77] and all transverse sides a, b', c >= 4, of any aspect ratio, the periodic transfer matrix has gap >= 0.0111 in lattice units; for every b in (0, 0.75], P <= 0.03278 and the gap is >= 0.266.
3. Cost: 3 seconds of processor time and under 100 MB for the certificate, 20 seconds for the independent check, on one laptop core.
4. Reach (ESTIMATE, section 3). The test at T = 2 is itself false above b of about 1.3 to 1.4. The same hand method can give perhaps 0.80 to 0.85. With the 3D input computed by a spin-network code, about 1.0 to 1.1, at 10^2 to 10^3 core hours. T = 3 (slice 3^3) has a ceiling near 1.9, but with this kind of cut-off it is not realistic there above b of about 1.
5. For comparison, as we read the texts (watch/WATCH_20261222.md, all unrefereed): the same test was shown for b <= 0.6246 on boxes of side at least 4e7 (da Silva Junior); a gap in infinite volume for b <= 0.672487 (Yan) and, for the state with free boundaries, b <= 0.81379 (Rajabu). So 0.77 is not the largest b with a proved lattice gap. No claim of novelty.

## 1. Francescato's method (three dimensions), in our notation

Source: A. Francescato, repository altair-veyr/su2-3d-lattice-gap, Zenodo 10.5281/zenodo.25188355, texts paper-new-2026-v3, paper-2026-v4, seed-3x3/README. Read as data, no code run. He states that only language models reviewed it. He credits the criterion on one box to Sussman and Alpoge (section 18) and Grover.

**What is certified.** e(s) = 2 log Z(s,2s,2s) - log Z(2s,2s,2s). Seeds: s = 2 and 4 for b <= 1.8 (slices 2 x 2, 2 x 4, 4 x 4), s = 3 on (1.8, 2] with e(3) <= 0.055127. Criterion: e(3) <= 0.067 is more than enough; for large s the limit is about 0.130.

**Which inequality.** With time along a side that is doubled, Z(3,6,6) = Tr T^6 on the slice 3 x 6 is a sum of positive traces, one per flux sector, and Tr T^6 <= (Tr T^3)^2 in each. So Z(3,6,6) <= H = (U^2 + T^2)/2, where U and T bound the plain and the twisted trace Tr T^6 on the slice **3 x 3**. And Z(6,6,6) >= M^6 with M a Rayleigh quotient on the slice 6 x 6. Hence e(3) <= 2 log(H/M^3). Only the small slice needs an upper bound; the large slice needs a trial vector.

**Truncation.** T = K^(1/2) W K^(1/2): K is diagonal in spin networks with eigenvalue the product of u_n over the links, u_n = I_{n+1}(b)/I_1(b) <= u^n, and W is multiplication by the plaquette weights of the slice. All states with total doubled spin E <= R are listed; the rest is bounded by u^(R+2) times int W^2 v^2. The top eigenvalue comes from Temple's inequality, the second from the trace minus the first.
**Why it works in 3D.** The slice is a two-dimensional torus, and two-dimensional lattice gauge theory is exactly solvable: every matrix element of W is a finite sum of 6j and 9j symbols.
**Size.** 3 x 3 slice, 18 links, 9 plaquettes: R = 10 gives 1354 orbits, R = 16 gives 142 177 states in 15 813 orbits. He estimates 15 to 220 core hours for one coupling at b = 2. The interval (1.8, 2] takes 12 cells; a convexity argument covers the inside of a cell.
**What stops at 2.** Cost, not the model: at b = 2, R = 10 gives e(3) <= 0.54, R = 16 gives 0.0551. The needed R grows with b (section 3), the number of states by about 10 for each two units of R. The certificate rests on listed hypotheses (correct floating-point arithmetic, correct 6j and 9j code).

**Key inequality, checked by us.** Let d(r) = 2 log(1+r) - log(1+r^2) and T_q(r) = 2q log(1+r) - log(1+r^(2q)), q >= 1, 0 < r <= 1/4. For x_i >= 0 with R = sum x_i <= r:
- (C) (1 + sum x_i^2)/(1 + sum x_i^(2q)) <= C = (1+r^2)/(1+r^(2q)). Proof: f(x) = x - C x^(2q-1) increases on [0,r], because log(2q-1) + log C + (2q-2) log r <= 2(q-1)[1 - (1-r^2) log(1/r)] < 0. So sum x_i^2 - C sum x_i^(2q) = sum x_i f(x_i) <= r f(r) = C - 1.
- We followed the proof line by line and found no gap. CHECKED: 200 000 random spectra, no violation of the two steps below (cutoff.log).

## 2. Shapes and thresholds in four dimensions

D(t;w) = 2 log Z(t,w) - log Z(2t,w) for transverse sides w = (w1,w2,w3); x_i = (lambda_i/lambda_1)^t; R_t(w) = sum over i >= 2 of x_i. Facts used: Z(t,w) = Tr T_w^t with T_w >= 0, and Z depends only on the set of sides (TRANSFER.md 3.1).

- **Purity.** D(t;w) <= d(r), r <= 1/4, gives R_t(w) <= r.
- **Transverse step.** If D(s;2s,v) <= d(r), then D(s;a,v) <= T_q(r) for a >= 2s, q = a/2s. Proof: log Z(s,a,v) <= q log Z(s,2s,v), since Tr(T^a)^(1/a) decreases in a; and log Z(2s,a,v) = a log lambda_1 + log(1 + sum x_i^(2q)) on the slice (2s,v). Then (C).
- **Time step.** D(n;w) <= d(r) gives D(qn;w) <= d(r^q).

**Theorem 1 (threshold). PROVED.** Let D(s;2s,2s,2s) <= e(s) with e(1) = 0.0304, e(2) = 0.0445, e(3) = 0.0499, e(4) = 0.0526, e(6) = 0.0551, e(64) = 0.059, e(256) = 0.0592. Then all slices with sides >= 2s, any aspect ratio, have a gap; lower bounds in threshold.log.
Proof. Claim H(n): D(n;w) <= d(rho_n) for all w with 2s <= w_i <= 2n. From n to n+1 put q = 1 + 1/n. Up to three sides may exceed 2n; use the transverse step once for each, r -> d^-1 T_q(r), then the time step: rho_{n+1} = [(d^-1 T_q)^3(rho_n)]^q. This is his iteration with three sides in place of two. We run it to n = 400 in ball arithmetic.
Beyond N: d^-1 T_q(r) <= r exp((q-1) B(r)), B(r) = (1+r)/(1-r) [(1+r^2) log(1+r)/r - r log r], increasing. With a = rho_N, U_1 = a exp(B(a)/N), U_2 = U_1 exp(B(U_1)/N), c = B(a) + B(U_1) + B(U_2), the condition -log a > cN/(N-1) keeps rho_n <= a and gives a gap (-log a - cN/(N-1))/N. QED
These numbers agree with the table quoted for SYLforge (0.030, 0.055, 0.058 at sizes 1, 64, 256), who has priority.

**Which other shapes help?**
- *Shorter transverse sides, w < 2t.* D(t;qa,v) <= q [D(t;a,v) + log(1 + R_a(2t,v))] holds for every a and q >= 1 (read both terms along the side a). A test on (t; a,a,a) with a < 2t loses the factor (2t/a)^3. This is the ratio of the volumes, so errors proportional to the volume gain nothing. Best shape: (s; 2s,2s,2s).
- *Long thin boxes n x w^3 with w fixed: not allowed.* On any finite slice the top eigenvalue is simple, so every such box passes for n large. This holds also for U(1) at large b, which has a massless phase in infinite volume (QUOTED: Guth; Froehlich and Spencer). So no test with fixed small w can imply a gap on large boxes.

## 3. Transfer of the method, and what it costs

**Main difference.** In 4D the slice is a three-dimensional gauge theory. Matrix elements of W are no longer finite sums; each is an expectation value in the 3D theory on the slice. This, not the number of links, is the main obstacle.

| Slice | links | after gauge fixing | plaquettes | states up to E |
|---|---|---|---|---|
| 1^3 | 3 | 3 (one global SU(2) left) | 3 | trivial |
| 2^3 | 24 | 17 | 24 | neutral: 54 at E = 4, 368 at 6, 6423 at 8, 74 712 at 10; all sectors: 605 772 at 10 (enumerated twice) |
| 2 x 2 x 3 | 36 | 25 | 36 | not enumerated |
| 3^3 | 81 | 55 | 81 | link-disjoint plaquettes alone give about 5e4 at E = 12, 6e5 at 16, 4e6 at 20, 2e7 at 24 (sampled, cutoff.log); the full number is larger |

Symmetries of 2^3: 8 translations and 48 cube elements, 8 electric sectors (centre), gauge invariance built in.

**Cut-off against b.** The rigorous tail is u^(E+2) G, with G = int W^2 about rho^(plaquettes) and rho = c0(2b)/c0(b)^2, c0(b) = 2 I_1(b)/b. The table gives the smallest E + 2 for which (volume factor) u^(E+2) rho^(plaquettes) <= 0.005 (ESTIMATE, cutoff.log). For the 3D slice 3 x 3 at b = 2 it gives 16, in line with his R = 16.
| Slice | b = 0.65 | 0.77 | 0.9 | 1.0 | 1.1 | 1.2 | 1.3 | 1.5 | 1.9 |
|---|---|---|---|---|---|---|---|---|---|
| 4D, 2^3 | 8 | 8 | 10 | 10 | 12 | 14 | 16 | 18 | 28 |
| 4D, 2 x 2 x 3 | 8 | 10 | 12 | 12 | 14 | 16 | 18 | 24 | 36 |
| 4D, 3^3 | 10 | 14 | 16 | 20 | 24 | 28 | 32 | 42 | 68 |
| 3D, 3 x 3 | 6 | 6 | 6 | 8 | 8 | 8 | 10 | 10 | 14 |

**Options.** Ceilings from EVIDENCE.md (Monte Carlo and model, not proved).
| Test | Ceiling | Reach and cost |
|---|---|---|
| T = 1 (1^3, 2^3) | P = 24 u^2 + ..., passes to b about 0.14 | useless: below strong-coupling results |
| T = 2, this work | 1.3 to 1.4 at threshold 0.0445 | **0.77 done**, seconds, 100 MB |
| T = 2, same method refined (section 4.8) | same | ESTIMATE 0.80 to 0.85; hand work, still seconds |
| T = 2, all overlaps to E = 8 or 10 from a 2 x 2 slice code | same | ESTIMATE 1.0 to 1.1. Vacuum column: 6 845 states (E <= 8) or 81 557 (E <= 10), a few hundred orbits, laptop, hours. The block off the vacuum up to E = 6 or 8 (up to 2e7 pairs before symmetry): 10^2 to 10^3 core hours, a few GB. The lower bound for 4^4 needs a trial vector on 192 links correct to 0.5 percent of log Z |
| T = 3 (3^3, 81 links) | about 1.9 | At b = 0.9, E of about 14 is needed; at 1.2 about 26, with well over 1e7 states, and a dense block of that size: not realistic with this cut-off |
Beyond b of about 1.1 a new idea is needed: G counts all 24 (or 81) plaquettes of the slice, while the true coupling to high states is far smaller. A cut-off adapted to the vacuum of W, rather than to the electric vacuum, is the natural candidate.

## 4. The certificate at T = 2

### 4.1 Intuition
At strong coupling log Z is a bulk term (closed surfaces, 256 x 16 u^6 for 4^4) plus surfaces that wind around the box. The bulk cancels in P. In 2^4 the winding surfaces have area 4 and cost 24 u^4, which would spoil the test. But each belongs to a flux sector, and when a side is doubled its weight is squared. So the flux weights must be **subtracted** at each doubling, and for this a lower bound on them is enough: straight flux strings give it. Then P = 480 u^8 + ... , 7e-4 at b = 0.77. The rest of our 0.0425 is lost in estimates. The group enters only through u_n and SU(2) fusion rules.

### 4.2 Setting
Weights are normalised: w(g) = exp((b/2) chi_1(g))/c0(b) = sum (n+1) u_n chi_n(g), chi_n the character of dimension n+1. Both boxes in P have the same total number of plaquettes (2 x 768 = 1536), so P does not change. u = u_1. On the slice, T = K^(1/2) W K^(1/2) on gauge-invariant functions; K has eigenvalue prod u_{n_l} <= u^E on a spin network with labels n_l, E = sum n_l; W = product of w over the plaquettes of the slice; s, t run over an orthonormal basis of real spin networks, W_st = int W s t. The flux in direction i (a Z_2 number) is conserved.

**Lemma 1 (monotone in b). PROVED.** The normalised Z of every periodic box is nondecreasing in b. On a cubic torus of dimension 2, 3 or 4, <chi_1(U_p)> >= 2u.
The last statement holds on a two-dimensional torus with any sides.
Proof. Change only the coupling s of the plaquettes containing one direction. In T only K changes, and u_n(s) = I_{n+1}(s)/I_1(s) increases, so T and all traces increase. The derivative at s = b is the sum of <chi_1/2> - u(b) over those plaquettes. Sum over directions. On a cube all planes are equal. QED
So on a cell [b1,b2], P(b) <= 2 log Z(2,4,4,4;b2) - log Z(4^4;b1).

### 4.3 Lower bound for Z(4,4,4,4)
Take W^(1/2) as trial vector for W^(1/2) K W^(1/2) on the slice 4^3: lambda_1 >= <W,KW>/int W = sum_s K_s W_0s^2/W_00 >= Z_3 (1 + 192 u^4 (2u)^2), from s = 1 and the 192 plaquette characters, Z_3 = Z of the 3D torus 4^3. In the same way Z_3 >= (1 + 16 u^4 (2u)^2)^4. So
log Z(4^4) >= 16 log(1 + 64 u^6) + 4 log(1 + 768 u^6). The leading term 4096 u^6 is exact.

### 4.4 From 2^3 to 2 x 4^3
Let A_e >= 0 be the trace in flux sector e when time runs along a side of length 2. Doubling that side gives at most sum A_e^2. If sum A_e <= Z < 2, A_e >= a_e for e != 0 and A_0 >= 1, then sum A_e^2 <= (Z - sum a_e)^2 + sum a_e^2 (convex function on a simplex; the other corners are smaller).
Lower bounds: a straight string s of length 2 on the slice is a state with K_s = u^2 and W_ss = Z_3(slice)(1 + <chi_2(string)>) >= Z_3(slice), as <chi_2> of a closed string is a trace over states with a static charge. So a_e >= (number of strings) u^4 Z_3(slice)^2; for strings of length 4, u^8.
- Z(4,2,2,2) <= Z_1 := A_0 + 3 t_1^2 + 3 t_2^2 + t_3^2: A_0 bounds the neutral trace of T^4 on the slice 2^3, t_k bounds Tr T^2 in a sector with flux in k directions.
- Z(4,4,2,2) <= Z_2 := (Z_1 - 2a - 4u^8)^2 + 2a^2 + 16u^16, a = 8 u^4 (1 + 4u^4 + 64u^6)^2.
- Z(4,4,4,2) <= (Z_2 - a' - 16u^8)^2 + a'^2 + 128u^16, a' = 16 u^4 (1 + 128u^6)^2.
The brackets are lower bounds of Z_3 on the slices (4,2,2) and (4,4,2), from the vacuum, the plaquettes and the strings of length 2.

### 4.5 The neutral sector on the slice 2^3
Write T in the basis {1} and its complement: entry a = W_00 = Z_3(2^3), column c, block J >= 0. Then lambda = lambda_1 satisfies lambda = a + c^T (lambda - J)^-1 c, lambda >= a, and 1/(lambda-J) = 1/lambda + J/lambda^2 + J^2/(lambda^2 (lambda-J)), so
lambda <= a + |c|^2/a + c^T J c/a^2 + |c|^2 |J|^2/(a^2 (a - |J|)) (increasing in a, asserted in the program), and A_0 <= lambda^4 + (|c|^2 + |J|_HS^2)^2, because sum over i >= 2 of lambda_i^2 = Tr T^2 - lambda^2 and lambda^2 >= a^2 + |c|^2.

*Column.* |c|^2 = sum K_t W_0t^2. Neutral states with E = 4: 24 plaquettes, 12 adjacent and 6 diagonal pairs of parallel strings, 12 strings with label 2 (K = u_2^2). With E = 6: 368 states, treated in 4.6. E >= 8: at most u^8 (G - Z_3^2 - 24 (2u Z_3)^2), G = int W^2 = [c0(2b)/c0(b)^2]^24 Z_3(2b).
*Plaquette overlap.* With Y = sum chi_1/2, <Y> <= [log int e^((b+h)Y) - log int e^(bY)]/h by convexity.
*c^T J c.* Its square root is at most (c_P^T J c_P)^(1/2) + |J|^(1/2) |c_rest|, c_P the plaquette part, and c_P^T J c_P = 4 u^8 W_0p^2 int W Y^2, with int W Y^2 <= [int e^((b+h)Y) + int e^((b-h)Y) - 2 int e^(bY)]/h^2 (normalised by c0(b)^24).
*Block.* |J|_HS^2 = sum K_s K_t W_st^2 <= sum K_s^2 int W^2 s^2 (arithmetic-geometric mean, completeness). E = 4 state by state. For E = 6, 8, 10 (enumerated) and E >= 12 (Hoelder at the vertices): int W^2 rho <= G sup rho, rho = sum of s^2 over the states with given labels.
**Lemma 2 (sup). PROVED.** Remove vertices with two legs; a closed chain gives the factor (n+1)^2. For the remaining chains, sup rho <= prod_v dim Inv_v x prod over chains of (n+1), with one more factor (n+1) for each chain of even length. Proof: s = prod (n_l+1)^(1/2) times a contraction of unit invariants with unitary matrices, and a two-leg vertex carries epsilon/(n+1)^(1/2). The torus 2^D is bipartite: contract the even and the odd vertices separately, each internal chain costs at most (n+1)^(1/2), then Cauchy-Schwarz. QED

### 4.6 Three-dimensional input: two layers of 2 x 2
Read the 3D torus 2^3 as two layers. For functions A, B of the links of layer 0, 1:
int W A B = sum over i,j of K_i K_j (V_A)_ij (V_B)_ij, with V_A = V A, V the weight of the 4 plaquettes of a layer.
The term i = j = 0 is a product of exact 2D integrals; the rest is at most (R_A R_B)^(1/2), R_A = sum over (i,j) != (0,0) of K_i K_j (V_A)_ij^2 <= 2u^4 (int V^2 A^2 - (int V A)^2) + s int V^2 A^2 for neutral A, s = sum over i != 0 of K_i^2 sup rho_i. Charged A: explicit terms for the two parallel strings (K = u^2), then the same.
*Exact 2D integrals.* With Q = diag(u_n) and N the matrix of the fusion rule with spin 1/2 on n = 0, 1, 2, ...: string L: int V L^k = tr(Q^4 N^k); two adjacent strings: tr(Q^2 N Q^2 N); label 2: tr(Q^4 (N^2 - 1)); plaquette: sum u_n^3 [n u_(n-1) + (n+2) u_(n+1)]/(n+1); a string times the string deformed over one plaquette: sum over n,m of u_n^3 N_nm u_m. Squares: the same at coupling 2b, times [c0(2b)/c0(b)^2]^4.
*Z_3(2^3)* = sum K_i K_j V_ij^2, explicit for E <= 4 against E = 0, 2; the rest by int V^2 rho.
*The 368 neutral states with E = 6*, bounds on |W_0t|:
- 96 bent hexagons (two perpendicular plaquettes with a common link). Take the layers perpendicular to that link: t = tr(A(U) A(U')^T) with the same two-link path A in both layers. Then W_0t = sum_j K_j <phi_j V A, K phi_j V A>, where K acts on functions with spin 1/2 at two opposite sites, so K <= u^2 there. Vacuum j = 0: u^2 (2 V_00^2 + V_0p^2/2) + u^4 (rest of the norm). Others: 2u^2 sum over j != 0 of K_j int V^2 phi_j^2.
- 32 hexagons around a corner: the same with two opposite paths; the vacuum term is 2u^2 V_00 V_0p.
- 96 pairs (string in one layer, deformed string of the same flux in the other): (R_L R_t)^(1/2).
- 48 states: two adjacent strings joined by a link with label 2: layer integral at most sqrt(3) u^2 + (4/sqrt 3) (sum_{k>=1} u_k^2)(sum_{n>=1} (n+1) u_n^2), sup of the square 16/3.
- 96 states: string times deformed string, label 2 on the common link: (2/sqrt 3) |int V L t - (1/2) int V chi_p|, sup of the square 12.
The last two classes have K = u^4 u_2.

### 4.7 Charged sectors
One flux: the 4 parallel strings form an explicit 4 x 4 block (K = u^2). Against E = 4 there are 16 states of the same flux, 8 in a common layer with the string and 8 in the other layer, bounded by 4.6. The rest at most 8 u^8 (int W^2 L^2 - Z_3^2) plus sum K_s^2 int W^2 s^2. Two and three fluxes: only the last kind of term. For two crossing strings with a common site, both states together satisfy rho <= (4/3) L^2 L'^2 + 16/3 - (4/3)(L^2 + L'^2).

**Theorem 2. PROVED (paper proof 4.2 to 4.7, ball arithmetic).** For b in (0, 0.77], P(2;b) <= 0.044423; pointwise 0.00085 (b = 0.5), 0.0079 (0.65), 0.0158 (0.7), 0.0208 (0.72), 0.0317 (0.75), 0.04248 (0.77).
For every b in (0, 0.75]: P(2;b) <= 0.03278 (18 cells).
**Corollary.** For every b in (0, 0.77] and all transverse sides >= 4: lambda_2/lambda_1 <= exp(-0.0111), and the sum over i >= 2 of (lambda_i/lambda_1)^t is at most exp(-0.0111 t) for t >= half the longest side. Proof: Theorem 1 with s = 2 started at 0.044423 (check.log). From 0.0330, for b in (0, 0.75], the same with 0.266 in place of 0.0111. At single couplings the gap bound is 1.05 at b = 0.65 and 0.69 at 0.7.

### 4.8 What stops it at 0.77, and the next steps
At b = 0.78 the bound is 0.0496: not certified. Losses in P at 0.77 (rough, from cert.log): higher orders missing in the lower bound for 4^4 and in the subtracted flux weights, with the plaquette estimate, together 0.02; pairs of strings 0.005; Z_3 itself 0.004; terms with J 0.005; states with E = 6 0.003; charged sectors 0.0025; E >= 8 0.0015.
1. E = 4 against E = 4 correlators, neutral and charged (ESTIMATE: reduces the block J and the charged traces by a factor 3 to 10).
2. Better trial vector on 4^3 (pairs of plaquettes, hexagons) and strings dressed with plaquettes.
3. Replace 4.6 by the exact 2 x 2 slice code: all 3D expectations to 1e-6. This opens b of about 1.0.

## 5. Checks
- `check_all.sh` (PYTHON = an interpreter with python-flint and mpmath) runs everything: about 40 s of processor time.
- `cert.py` (python-flint) and `check.py` (mpmath intervals, own Bessel series, matrix traces, tails from the weight enumerator of the cycle space) share no code. Same values to all printed digits. Tables: `shells.py` (cycle space) and `enum.c` (depth-first search, other formulas for dimension and bound) agree in all 169 classes.
- Must-fail inputs, all rejected: b = 0.78; threshold 0.0446 and 0.05; a corrupted table; 17 strings in place of 16 (gives P < 0 at b = 0.15, impossible). Both lists of cells (cover.log, cover_075.log) are evaluated again by the second program.
- CHECKED: Haar sampling on 2^3 at b = 0.75 (`mc.py`, 300 000 samples): all sampled overlaps lie below the bounds; for example bent hexagon 0.059(8) against 0.105, corner 0.034(9) against 0.061, joined 0.063(8) against 0.097. The states are normalised.
- Not independent: both programs use the same formulas of section 4, written by one author. A referee should read 4.4 to 4.7, first Lemma 2, the list of 368 states and the two hexagon bounds.

## 6. Self-review
Units: P, D, log Z are pure numbers, the gap is in lattice units at fixed b. Limits: b -> 0 gives P -> 0 with the bound above 480 u^8 (checked at 0.15). Extremal case: at T = 2 the bound cannot hold above b of about 1.35, where P itself crosses the threshold. The corollary is for periodic slices with sides >= 4 at fixed b; uniqueness of the infinite-volume state is not treated here. The result does not touch the open problem at large b.

## 7. Sources
A. Francescato (above): criterion with small steps, slice method. E. Sussman and L. Alpoge: 3D criterion on one box. Grover (arXiv:2611.07400) and OpenAI: purity doubling. SYLforge: thresholds by size. Bhattacharjee et al.: 4D one-box test. J. C. da Silva Junior; Y. Yan; H. T. Rajabu: earlier ranges in b. M. Luescher 1977; Osterwalder and Seiler 1978: transfer matrix. A. Guth 1980; J. Froehlich and T. Spencer 1982: massless phase of U(1). Edmonds: recoupling. Our TRANSFER.md, TARGET.md, EVIDENCE.md.


## Revision 1 (23 Dec 2026, coordinator, after referee1/REPORT.md). Read together with the sections named.
Referee 1 (internal AI, third program, exact Z_2 gauge theory, Monte Carlo): no false inequality in section 2 and 4.2 to 4.7; Lemma 2, the list of 368 states and both hexagon bounds are correct; 0.044423 on (0, 0.77], and the gaps 0.0111 and 0.266, stand for all integer sides >= 4 and all flux sectors, **once the two arguments below are added**. Monte Carlo at b = 0.77: log Z(2,4,4,4) = 0.092(2) against the bound 0.1103, log Z(4^4) = 0.184(4) against 0.1780.

**(1) Section 4.6, charged sector A.** Without this rule the text only gives P(2;0.77) <= 0.04489, above the threshold.
> Charged A of flux e (A = L a straight string, or A = t, the string deformed over one plaquette): the entry i = j = 0 vanishes. The entries with i = 0 or j = 0 give at most, for L, 2u^2 (m^2 + a^2) + 2u^4 (int V^2 L^2 - m^2 - a^2) with m = int V L^2, a = int V L L'; for t, 4u^2 k^2 + 2u^4 (int V^2 t^2 - 2k^2) with k = int V L t. For i, j != 0 the product phi_i phi_j must have flux e. Two states with E = 2 have together flux 0 or (1,1), so (V_A)_ij = 0 if both have E = 2, and no term of order u^4 appears. The rest is at most 32 u^6 int V^2 A^2 (one of the four strings, sup L^2 = 4, against E >= 4, in both orders) + s_4 int V^2 A^2, with s_4 = sum over E_i >= 4 of K_i^2 sup rho_i.

**(2) Section 2, the time step.**
> Proof. Let S_p = sum over i >= 2 of x_i^p and define r(q) <= 1/4 by D(qn;w) = d(r(q)). It is enough that log r(q)/q does not increase; replacing x_i^q by x_i, it is enough to show r'/r <= log r at q = 1. Put R = S_1, P = S_2, r = r(1). By purity x_i <= R <= r, and x_i/(1+P) < 1/(1+R), so
> -(1/2) dD/dq = sum x_i log(1/x_i) [1/(1+R) - x_i/(1+P)] >= log(1/r) [R/(1+R) - P/(1+P)].
> With v = 1/(1+R) and k = (1+r)^2/(1+r^2), D = d(r) says 1/(1+P) = k v^2, so the last bracket is k v^2 - v. It increases for v >= 1/(1+r), since 2k/(1+r) = 2(1+r)/(1+r^2) > 1; hence it is at least its value at R = r, which is r/(1+r) - r^2/(1+r^2) = r d'(r)/2. So d'(r) r' = dD/dq <= r d'(r) log r. QED

**(3) Smaller additions** (exact texts in referee1/REPORT.md, items 3 to 11): purity for R > 1; the transverse step for odd sides; the closing beyond N; the facts on u_n; the corner bound in 4.4; two bounds in 4.6 and 4.7; the table in section 3 counts states with total doubled spin exactly E. The assertion of item 8 is now in cert.py and check.py, and both were run again.
