# Referee report on ../COVER.md (22 Dec 2026, internal referee 1)

Scope: all of COVER.md. Taken as given and not checked: the source paper's own proofs of F1-F8, ../../REDUCTION.md Theorems 1-2, the Z_2 low-temperature
expansion. Read against the page text: [p.14-16, 18-23, 196, 260-262, 265-266, 270, 352, 376-384, 388-392] and the local text of Jaffe-Witten, section 4.
check_cover.py was not opened. check.log was read before my program was written (its numbers are not used).

## Verdict
**No false step in Theorems 1, 2, 3, 4, in (L1)-(L4), or in the Step Lemma.** One sentence of 5.6 is false as written (the converse for simply connected groups), one
proof in 5.6 uses the Step Lemma outside its stated range, and there are small gaps in Step 1, Step 2 and (b). All have short repairs, given below.

## A. Problems, most serious first

**A1 (5.6, last bullet; and its use for step C). "For simply connected groups it is a WEAKER hypothesis ... and the converse fails (SU(2) x Z_2)": not proved.**
(i) SU(2) x Z_2 is not simply connected, not even connected, so it says nothing about the class named in the sentence.
(ii) Even for the wider class of [p.14] the example is conditional: (T_8) for SU(2) x Z_2 is derived from "the SU(2) factor passes the original test", which is open. If (T) held for no
group, this example would show nothing.
What is proved: (T) at R_0 implies (T_q) at 2^j R_0 for every q >= 1 and j >= j(q) (with repair A2). So (T_q) is a hypothesis no stronger than (T). That is all step C needs, and
"step C may aim at (T_q)" is correct. Unconditional example that the implication cannot be reversed by a lattice argument: flat Z_2 gauge theory in 4D (coupling infinite) has Z = 8 on every
box, T = projection of rank 8 in every direction, so D = 15 log 8 at every size and R_8 = 0.
Replace by: "(T) at R_0 gives (T_q) at 2^j R_0. The converse fails for general reflection-positive lattice models (flat Z_2), and for SU(2) x Z_2 if the SU(2) factor satisfies (T). For
simply connected groups it is not known whether the converse holds."
Also say that q is fixed independently of N and R, and that the tail must be below A^{-6} (10^{-114} for q = 2, about 10^{-942340} for q = 8) on all B^3 shapes. "At most q low levels" in words is
closer to criterion (a) of Theorem 4 than to (T_q).

**A2 (5.6, first bullet). Step Lemma used outside its statement.** Prop. A(iii) gives the SU(2) tail on {1..4}^3 only, but the Step Lemma with q = 1 is stated for inputs on b = 1..B(1) = 8.
Repair (proved): *the Step Lemma holds for every integer B' >= max(q+K-1, q+1) in place of B, from {1..B'} to {1..2B'}, with A' = 3*9^{B'}(2q(q+1))^{q+1}.* The proof uses B only through
c <= q+1 <= B', the K points B'-K+1,...,B' >= q in (iv), and the exponent m <= B'+K-1 <= 2B' (as K-1 <= B'-q). The term 8q in B serves only 5.5(b). For q = 1 the bound is B' >= 2, so 4 -> 8 -> ... -> 2^18
>= B(8) takes 16 steps per side, a fixed finite constant, while the input S(L;w) <= 2000 D(2^j n_0) goes to 0. The bullet, and the first half of the last bullet, then stand.

**A3 (../../core/CORE.md section 3 is not mentioned; asked by the coordinator). The theta = pi obstruction does not apply to (T_q) with q >= 2.** See section D.

**A4 (5.5 Step 1). The displayed error lacks a factor q.** Terms with i <= q < j are bounded by C_A^2 e^{-mt} (sum_{i<=q} lambda_i^{m_2})/(sum lambda_i^M), and m_2 < M, so the last ratio can exceed 1
(levels 1, y, z with y^M = 0.1, m_2 = M/4: 1.42). It is at most q. Correct: |error| <= C_A^2 (q e^{-mt} + delta_R). Nothing changes later: only O(e^{-mt}) at fixed A is used.

**A5 (5.5 Step 2). Three words are missing.** (i) Lattice momenta are defined modulo 2pi/a_N, so take the representative of p_j - p_i in the Brillouin zone. Otherwise "|p_j - p_i| -> infinity" can occur
for a difference that is equivalent to a bounded one, and a surviving term would be dropped. With this choice the sum a_N^3 sum_x h(x) e^{ikx} = sum_n h^(k + 2 pi n/a_N) -> 0 when |k| -> infinity, since each
component satisfies |k_i + 2 pi n_i/a_N| >= |k_i| when |k_i| <= pi/a_N. (ii) The passage R -> infinity is quoted at generic points only [p.270], so take words A with all coordinates distinct (dense, as in B_PROOF Step 4). The bad x then have measure zero, and the
integrand is bounded by (q+1)C_A^2, so dominated convergence applies. (iii) Choose N(R) for the first R members of a countable dense family of A.

**A6 (5.5(b)).** "(T_q) holds for each such R" must be read with ONE eta for all R; otherwise m = log(1/(A^6 eta))/(q R_0) can tend to 0.

**A7 (1.4, theta row, cosmetic).** Theta does not live only on compact M: it changes correlations on R^4 non-perturbatively. What needs compact M is the difference between the periods for G and G~. Not used anywhere.

## B. Section 5, step by step

| Step | Verdict |
|---|---|
| Z = Tr T^n for all listed boxes | Correct. T >= 0 on every box because exp(b Re tr AB^dagger) is a positive-definite kernel [p.260-261, 265-266]; this needs no parity and no equal sides. Coordinate permutations preserve the Wilson weight, so Z depends only on the multiset of sides. L = R_0/a_N is an integer divisible by 4, all sides are multiples of L >= 4 |
| (5.1), r_1 = (1-e^{-p})/2 | Correct; bulk free energy cancels since cycle lengths add to q+1 |
| K(q) | Correct with repeated parts counted as multisets: 2, 10, 51, 164560 (own generating function). B(2) = 16, B(8) = 164567, log10 A = 18.98 and 157056.7 |
| (L1), (L2) | Correct; (L2) for real b >= q as well (used in 5.5(b)). False for b < q |
| (L3) | Correct. The threshold is needed |
| (L4) | Correct, also for coinciding nodes, node 0 and b_0 >= 1: divided differences of z^m are h_{m-i}, C(m,i) monomials, product coefficients <= 2^i. K samples are needed; K-1 is false |
| Converse of (L2) | Correct |
| Step Lemma, one Z in two time directions | Correct: Z(cL; bL, w'L) = Z(bL; cL, w'L). y(c) is needed for c <= q+1 <= B, all in the tested range |
| (i), (ii), (iii), (iv) | Correct. (i): f, g increasing gives prod f - prod g <= ((q+rho)^l - q^l) Y^b. (ii): the partition 1^{q+1} gives y_1(1)^{q+1} <= Y. (iv): m <= B+K-1 <= 2B, so 3^m <= 9^B. Final constant 3*9^B (q+1)^{q+1} = A/(2q)^{q+1} |
| Side ranges b, c, B | Correct for {1..B} -> {1..2B}. See A2 for other ranges |
| Theorem 3 | Correct. Three applications in order, the third with rho = A^2 eta, allowed since A^3 eta <= A^{-3} < 2^{-q}/(q+1)!; then (L1) and restriction to even w. A^6 eta_k = (A^6 eta)^{2^k} |
| 5.5(b) | Correct with A6: a power of 2 lies in [4q,8q], qL' <= M/4 |
| Step 1, bound of slab operators | Correct: Z/lambda_1^M <= q + delta_R <= q+1 enters as (q+1)^{1/p_s} per slab, and C_A is uniform in R by "uniformly in admitted R" [p.262] and in N >= N_0(A,R) |
| Step 1, joint eigenbasis | Correct. U(x) is a finite commuting group commuting with T, eigenspaces for lambda > 0 are finite-dimensional; if lambda_q = lambda_{q+1} any joint basis in decreasing order works, the estimates use only i <= q or i > q |
| (5.2), limits | Correct with A4, A5. eps_i R -> infinity: term <= C_A^2 e^{-eps_i(R-2d-t)} -> 0. Otherwise eps_i -> 0 and E_l = lim eps_j. eps_i, eps_i R, p_j - p_i do not depend on A, t, h |
| Step 3 | Correct. The h-family has common c_l, E_l, k_l, and Laplace transform O(e^{-mt}) gives support in [m, infinity) |
| At most q^2 atoms, for every A | Correct, and more is true (section C) |
| Step 4 | Correct: rank of a limit of sums of q^2 rank-one matrices. A_0 is commutative with cyclic separating vector on K [p.380], so dim A_0 = dim K <= q^2; finite spectrum and full support give mu_alpha > 0 [p.381]. Common subsequence for A_1..A_n: exists, finitely many coefficients |
| Step 5, representation | Correct. V(Lambda,b) acts on the boundary space of the phase [p.388], J_alpha intertwines translations [p.388-389] and is onto for EVERY character [p.389-390], so it transports to H_alpha with the same e^{itH}, U(x). Spectrum in the closed future cone [p.389], so p != 0 has p^0 > 0 and a 3-dimensional orbit, massless or massive |
| Step 5, contradiction | Correct: finite intersection of complements of proper closed subspaces is open and dense, and meets the dense set psi_A^alpha |
| ker H_alpha | Theorem 46.1 [p.389] is for all characters. Correct |
| Corollary | Correct, with (T_q) at the couplings beta_N(R), R = 2^k R_0, one eta |

## C. Shorter Steps 4-5 (proved; removes the open-dense argument and the subsequence worry)
Fix one subsequence along which all eps_i, eps_i R, p_j - p_i converge. Let F be the set of limits (E_l,k_l) with eps_i R bounded, k_l finite and E_l < m. |F| <= q^2 and F does not depend on A. For each A a further subsequence makes the
c_ij converge, so mu_A restricted to {E < m} is carried by F. The psi_A are dense in H_0, so the joint spectrum of (H,P) below m is contained in F, and the energies take at most q values. mu_A >= mu_alpha mu_A^alpha gives the same
F for every phase. In a phase the joint spectrum is Lorentz invariant; a point p != 0 of energy < m would put infinitely many points of its orbit in F. So only p = 0 remains.

## D. Theta = pi (../../core/CORE.md, section 3)
- **q = 1:** still applies. D_pi >= 4 log(4/3) forces some p >= 1.1507/15, so r_1 >= 0.036 and (T_1) fails at every even size.
- **q >= 2:** no obstruction is proved. The theorem bounds D, i.e. it forbids one single low level. It gives no lower bound on R_q for q >= 2. Exact example that none can follow from this mechanism: 2D U(1) at theta = pi (heat-kernel action,
  levels (k-1/2)^2) has D -> 3 log 2, fails the old test at every size, and satisfies (T_2) with the true constant A(2) (A^6 R_2 < 1 on w = 1..16 at L = 128, computed). For 4D SU(2) at theta = pi, (T_2) is neither proved nor refuted; two
  vacua exchanged by reflection would pass it (MODEL).
- So consequences (1)-(4) of CORE section 3 (nothing blind to theta can force the test; positivity across sectors is required; odd charge carries a third of the mass in a passing box) constrain proofs of (T), not proofs of (T_q), q >= 2.
  They remain true facts about any box that passes (T). This is a real gain for step C and should be stated in 5.6.
- Filter A of CORE survives for every q. Proof: (T_q) at n with rho <= 1 and (L2) at time qn give Z(qn;w)/lambda_1^{qn} <= q+rho for w in {q,2q}^3 n, so every p(qn;w) <= 2 log(q+rho) and **D(qn) <= 30 log(q+1)**; but in Theorem A
  D(qn) >= 0.35 q^2 n^2, which is larger for n >= 8. So (T_q), read in all four directions
  (that model is not isotropic), fails there for every fixed q at even n >= 8. Filter H (Higgs phase) no longer excludes: Theorem H gives only D >= 2.30.

## E. Sections 1-4

| Item | Verdict |
|---|---|
| Quotes of [JW] | Accurate; the two omissions are marked or harmless |
| D(G) as a reading | Fair. In section 4 of [JW] G occurs only as a name and through "gauge-invariant local polynomials in the curvature F and its covariant derivatives" plus perturbation theory. No bundle, line operator, torus or lattice enters the statement of the problem. D(G) asks more than the words (Y3 fixes the running, Y4 non-triviality). It remains a reading, and COVER says so |
| Theorem 1 | Proves what it says, given D(G). It is short because D(G) sees G only through Ad(G) and (g,<,>). (a), (b), (c) correct; surjectivity of p and connectedness are used where stated |
| Theorem 2 | Correct given its five listed inputs. m < infinity follows from non-vanishing of the field classes in the phase [p.383] |
| Section 3 | List complete and correct: SU(n), Sp(n) n >= 2, Spin(2k+1) k >= 3, Spin(2k) k >= 4, five exceptional groups. SO(5) = Sp(2)/Z_2 and SO(6) = SU(4)/Z_2 are covered. S+ plus S- is faithful on the centre for both parities of k; 27 and 56 are faithful on Z_3 and Z_2. "Faithful iff faithful on the centre" correct for nontrivial representations of a connected simple group |
| Section 4 | Correct. The rewriting of the G theory with weight s(p(.)) is exact; the count |Gamma|^3 is rightly MODEL |
| 5.7 | Correct. In item 1 keep "relative to F1-F7" |

## F. Numerical test (own program, ref_test.py, ref_test.log; run time below 30 s)
Exact identities and inequalities: (L1)-(L4) and converse in rational arithmetic, 6000 spectra; (5.1) as a sum over permutations; steps (i)-(iv) of the Step Lemma one by one on area-law models with q near-degenerate levels; 2D Ising
(Kaufman formula, checked against brute force and under exchange of the two directions); Theorem 3 with the TRUE constant A = 10^19 (K = 1, L = 96: log10 eta = -140.0, hypothesis satisfied, log10 R_2 at 2L = -284.4, lambda_3/lambda_1 bound holds);
4D lattice scalars with two almost degenerate bulk phases, all 816 shapes in {1..16}^3 and three sides enlarged to 32; 4D scalar with a flat Z_2 connection, eight levels, D -> 31.192, R_8 -> 0; Step 1 trace formula on the Ising strip with momenta.
Planted wrong statements, all caught: (L2) with b < q; (L3) without threshold; (L4) with K-1 samples; Step Lemma for a Z that is a trace in one direction only; Step Lemma with constant 1 (2D and 4D); decay for a critical model;
q = 1 in the ordered Ising phase and in the 4D two-phase model; q = 7 for eight levels; "at most q low levels" for a light free particle.
Limits: Theorem 4 itself has no numerical test beyond Step 1 and the level count; A(8) is far outside numerical range.
