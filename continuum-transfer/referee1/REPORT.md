# Referee report on B_PROOF.md (referee 1, 22 Dec 2026)

Scope: sections 1, 2, 3, 6.1, 6.2 in full; 5.2-5.4 and 6.3 granting ML1, ML2 as stated. Every page quoted for those
sections was opened in cym.txt (14-24, 43-48, 60, 74-76, 88, 93, 135-136, 147-148, 185-190, 193-197, 200-203, 208-213, 216-217, 259-273,
337, 340-345, 351-355, 376-383, 388-391); 88, 337, 216, 135, 147-148 in extract only. NOT covered: whether the text's own proofs of F1-F8 are
right; the page lists in 5.1 for p.133, 139-142; sections 7-9 beyond consistency; novelty.

## Verdict

- Proposition A: CORRECT, all constants. Theorem B1: CORRECT as an implication, given F1-F8. No missing lemma, no quantifier slip.
- 6.1: correct. 6.2: one GAP (dyadic windows do not cover all boxes of ratio <= 2); one-line repair below.
- 5.2-5.4: correct from ML1 plus two clauses the proof uses and ML1 does not contain. 6.3: one GAP in passing N -> infinity
  with a moving target; the wording of ML2 must be strengthened (repair below).
- ML1: sufficient after those additions, consistent, not vacuous, not plainly false. It is unproved and is real work.
- SCOPE DEFECT, the most serious point: the text allows every compact G with simple nonabelian Lie algebra [p.14]. For some of these
  groups (T) and (5.1) are FALSE for every R_0, gap or no gap. B1 is then empty. State it for G connected and simply connected.

## S. The scope defect

Take G = SU(2) x Z_2 with the faithful representation u + eps (dimension 3). Then s(U) = 1 - (tr u + eps)/3, so the Wilson weight
factorises: SU(2) Wilson theory times Z_2 gauge theory at coupling beta_N/3. Hence Z = Z_1 Z_2 and D = D_1 + D_2 with both >= 0
(2(g) holds for each factor). As N -> infinity beta_N/3 -> infinity, and the convergent low-temperature expansion of 4D Z_2 gauge theory gives
Z_2(n1,..,n4) = 8 e^{f n1 n2 n3 n4}(1 + o(1)): there are 2^{V+3} fields per vortex configuration out of 2^{4V}, and only surfaces that wind
the torus see the box. So D_N(R_0) >= 15 log 8 - o(1) = 31.19 for EVERY R_0. (The expansion is standard; I did not write out its estimates.)
The reason is topological order: the transfer matrix on the 3-torus has 8 degenerate vacua although the infinite-volume vacuum
of local fields is unique. For G = SO(3), PSU(N) the same is expected from 't Hooft magnetic flux sectors (heuristic, not proved here).
So (T) is sufficient, not necessary, and it is not equivalent to "there is a gap". B1 itself stays true.
Numerics (test_propA.py): 4D scalar gauged by a flat Z_2 connection, massive: D = 31.195, 31.192, 31.192 at n = 4, 6, 8;
3D Z_2 gauge theory in the deconfined phase: D(1) = 9.704 = 7 log 4.

## Section 1, facts against the pages

| Fact | Verdict |
|---|---|
| F1 | Correct [196; 22 item 2]. The final R_adm may be raised by later finite requirements ("large enough for every scheduled use" [212]); harmless. |
| F2 | Correct [14, 22, 196, 197, 340]. Uniform in N >= m and R as quoted. |
| F3 | Correct. T is positive by the Gram expansion of the crossing plaquettes [261, 266]; this needs no parity and no equal sides. T is Hilbert-Schmidt, so T^n is trace class for n >= 2, and only n >= 4 is used. The text writes only the cubic case; the extension is immediate. |
| F4 | Correct [266, (23.16)]. Also needs s/a_N an integer. Here p_s = R/(2a_m) is even because 4 divides R and 1/a_m is odd. |
| F5 | Correct [262, Lemma 23.2]. The N-threshold is "the literal supports fit" and depends on s and the family, not on R; the constant is uniform in admitted R. Even an R-dependent threshold would not hurt B1, since N -> infinity comes first. |
| F6 | Correct [270]. Full N-sequence at fixed R, arbitrary lattice sequences, all four coordinate projections distinct (cyclically at fixed R). |
| F7 | Correct [352, 376-381, 389]. K = ker H, Omega cyclic and separating for A_0, slab bounds uniform on rotation orbits [380], J_alpha onto and intertwining translations [389]. |
| F8 | Correct [47, 212, 340]. |
| Wording | 6.1 puts "depends on the period R" in quotation marks; p.18 says O_N "also depends on m_d and on the period R through the reference map". |

## Section 2, Proposition A

| Step | Verdict |
|---|---|
| (a)-(g) | Correct. (d): (e^{1/4}-1)/(1/4) = 1.1361. (f), (g) re-derived by hand. Simplicity of lambda_1 is not needed: S < 1 forces it. |
| (2.1) | Correct: 2*1.1361^2 = 2.582 <= 2.6, and 2Q + 2.6Q^2 <= 3Q for Q <= 0.38. |
| (i) | Correct: the values used are e, 3e, 9e, 27e <= 1/4; 2.6*(8+36+162+729) = 2.6*935 = 2431. |
| (ii) | Correct: 2431/8192 = 0.2968; 2^-13 < 1/108. |
| (iii) | Correct: both signs of kappa; 3.274P + 1.671P^4 <= 4P; largest input 432/6912 = 1/16; final p <= 1/4; 1.137*1728 = 1965 <= 2000. Odd sides are allowed. |
| Single-torus form | Correct. |

Numerical test (written from scratch; check_inequalities.py not opened). Exact partition functions with positive transfer operators in every
direction: 4D massive scalar on all boxes with sides in [L,4L], L = 2..5 (1 and 8 copies); two-phase direct sums with different bulk energy;
3D Ising and 3D Z_2 gauge theory with sides 1..4 (brute-force agreement 4e-15, axis-permutation symmetry 9e-13).
No violation. (iii) with THREE free sides: 5,956 model-and-box pairs in 4D, plus 20 in the 3D version. Identity residuals < 1e-15 relative.
Planted errors: exchange coefficient 2->1, telescoping 4->3, "3Q"->"1.5Q", C_0 -> 0.1, 1728 -> 1.2: all five caught in the 4D run.
Limit of this test: the largest observed ratios are D(2r)/e^2 = 1.5 (3D), 0.25 (4D), and p(L;w)/D(L) = 2. A wrong constant between those values and 2431 or
1728 would NOT be seen numerically; those two constants rest on the hand check above.

## Section 3, Theorem B1

| Step | Verdict |
|---|---|
| 1 | Correct. d_0 = eta <= 1/8192 < 1/6912, so A(iii) applies from j = 0; 2000 < C_0 is what gives (3.1). S' depends on R only through j, uniformly in N >= N(R). |
| 2 | Correct. lambda_1 powers cancel exactly; at most p_s slabs fit, so the product of (1+S)^{1/p_s} is <= 2. s depends only on gaps INSIDE A and inside B, never on t; this is what makes C_A C_B independent of t. |
| 3 | Correct. rho^{m_1} + S(m_2) + S(M) + 6S' <= rho^{m_1} + 8S'. |
| 4 | Correct, including Theta A: conjugate and reflected cylinders are again normalised cylinders with label J_E v at theta x (H-equivariance and reality, Lemma 22.2, [18, 262, 270]), so Theta A is a word of the family, not an approximation of one. N(R) may depend on R: for each fixed R, (3.3) holds for N >= N(R); N -> infinity first gives e^{-m_* t} + 16000 d_{j(R)}; then R_j -> infinity. For B = A the tie is only in transverse coordinates; replacing B by a small transverse translate keeps all times, hence the same constant C_B. |
| 5 | Correct. (u, E_t u) = S((Theta A) tau_t A) - |S(A)|^2. Vectors of generic words are dense because Gram functions are continuous on separated configurations. |
| 6 | Correct: (3) [381]; (2) by O(4) covariance [376], gap |b| - d is available, 2d is safe; (4) by [389] and the boost argument; the complement of Omega is nonzero because otherwise every label is a multiple of the unit, against the graded ranks. |

## Section 6

6.1 Correct.
6.2, fixed window: correct (8000 d_j per side, 32000 d_j in total). Norm <= 1 of the slab operator of |F| <= 1 follows from kernel domination; worth saying.
6.2, "all boxes with ratios <= 2": GAP. A box with sides 3L and 6L lies in no window [2^{j+1} n_0, 2^{j+2} n_0].
 REPAIR (proved): let all sides lie in [2L,8L] and put L' = 2L. Lower each side exceeding 4L to exactly 4L, using it as time. The transverse sides
 stay in [L',4L'], and time lengths minus d are >= 4L - d >= L', so A(iii) at L' bounds each move by 8000 d_{j+1}. Now all sides are in [2L,4L].
 Total for two boxes in [2L,8L]: 64000 d_{j+1} + 32000 d_j. Summable, so the claim stands.
6.2, seminorms: correct. The exact exponent is 1/#cells per lengthened side; take G = T^{1/2} B_0 T^{1/2} for link seams.

## Section 5 (ML1 granted)

P1: correct ((3/8)(20/17)U + T for Delta; 1/(1-0.15) = 20/17; both band margins hold). P2 (i)-(iii): correct; (i) also uses the text's Lipschitz bound
 for the startup data in the coupling [341-342]. B2: correct with two notes:
 (1) Convergence of each term uses ML1(c) at R = R' with theta = 0 and in the FULL norm (wrapping labels included). ML1(c) as displayed
     has +theta_m(R) and sees only nonwrapping labels. The remark after ML1 says this; it must be part of the statement.
 (2) Delta_m + d_m <= 3U_m does not follow from the displayed Delta_m <= U_m + T_m (that gives 3.18 U_m); the sharper line in the proof of P1 gives 2.62 U_m.
 Also take eps(R_0) < r_b/2 strictly, since Prop. 34.1 is on an open disk.
5.4: correct. Remark: b_infinity is itself a limit R -> infinity, so (5.1) is not yet a finite test. The usable form is
 sup over |b - beta-bar| <= eps(R_0) of D_infinity(R_0;b) < 2^-13; it also makes P2(iii) unnecessary for (T).

ML1 as stated: SUFFICIENT with note (1). CONSISTENT: alpha and r_2, r_3, r_4 are cover data [43, 75-76]. The scalar is (11.3) minus sum F_i(1)/n_c
 [136, 186]: a link count, one gapped finite-range determinant, and rooted sums. I found no per-torus term. This matters: a term of order one
 per torus would give theta_m ~ (a_{m-1}/R)^4 and Lambda = infinity. NOT VACUOUS: theta_m = A_m exp(-c_m R/a_{m-1}) meets (e).
 One warning: wrapping labels are not small in the working norm (they are only <= 1/4); they are small only at a reduced support exponent, so the proof
 of (a) must spend the exponent reserve of [44, 337] at every level.

6.3 Theorem B3: GAP. The proof needs S_{N,R_1}[b_N] -> S_{R_1}[b] with b_N = phi^N -> b. ML2 gives only continuity of the limit, and p.345 gives
 convergence at fixed b; uniformity is stated only on a disk that depends on the period [341].
 REPAIR of the statement: ML2 should say "S_{N,R}[b_N] -> S_R[b] whenever b_N -> b". This implies continuity in b. It should follow by rerunning
 Theorem 17.4 and Props 17.7-17.8 with the level-zero value b_N; I did not carry that out for the sources.
 The window gap of 6.2 also enters here; choosing R_1 in {2^k R_0} removes it. Everything else in the proof is correct.

## Files

test_propA.py (arguments 4d, 3di, 3dg; 7 s, 12 s, 59 s), test_4d.log, test_3di.log, test_3dg.log.
