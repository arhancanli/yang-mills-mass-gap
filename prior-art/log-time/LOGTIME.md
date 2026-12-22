# LOGTIME: does the logarithmic-time test ask for less than one box?

Lane prior-art/log-time, 22 December 2026. **The mass gap is not proved.** Source: SYLforge, "A logarithmic-time test for a gap in a relativistic limit" (repository SYLforge/yang-mills-spectral-tests, state of 14 December 2026, AI-assisted draft for review), read in full. The theorem of section 2 and its proof are theirs. Sections 4 and 5 combine it with our files. No claim of novelty.
PROVED = full proof here or in the draft as checked here, **not refereed**. CHECKED = floating point, two programs. MODEL = physics, not proved. [p.N] = OpenAI, "Continuum Yang-Mills theory", 15 November 2026, taken as given. C0 to C6: list in continuum-transfer/final/TRANSFER.md, 2.1.

## 0. Answers

1. **The theorem is right.** I found no false step (section 3). It needs C0, C1, C2, C4, C5 and one fact outside our list, called C7 below: the one-cell bound, Lemma 23.2 with (23.10) [p.261-262]. The test holds with more room than our notes said: log(Z(s)^2/Z(2s)) may grow like P^alpha with alpha < 1.
2. **In logic it is weaker than each of our forms.** One box (a), q levels (b), length bound (c) and transport all imply it (Proposition 1). The converse is false in general: it tolerates up to exp(P^alpha) degenerate levels that local fields do not see.
3. **In substance it is not a weakening.** It implies a gap, so it is at least as strong as the mass gap. It says that the thermal pressure is exponentially small in 1/T, for infinitely many temperatures T -> 0 (Proposition 2). One box asks for a number below 0.058 at one size. If there are no hidden levels, the extra room is never needed.
4. **It excludes massless theories.** There the logarithm is of order (P/s)^3, and the test allows less than P^1.
5. **Distance: two powers of P.** What we can prove is log(Z^2/Z) <= C P^3. The test needs P^alpha, alpha < 1. A bounded box number improves P^3 only to (P/log P)^3.
6. **What it is good for:** a target that does not depend on the number of flux sectors or vacua, and Theorem 3: with our comparison of two periods, one test for each time s_j on a geometric list is enough, and every limit theory then has the gap.

## 1. Intuition

Q(P,s) := 2 log Z(s;P^3) - log Z(2s;P^3) is a Renyi-2 entropy of the gas at temperature 1/s in a box of side P. At low density it is twice the mean number of thermal particles.
A particle of energy gamma can sit in about P^3 places, and each occupied place costs exp(-gamma s). So Q is about P^3 exp(-gamma s). At s = c log P this is P^(3 - c gamma): a light particle makes Q a large power of P, a heavy one makes it small. Logarithmic time is the scale at which the entropy of position and the energy balance.
*Extremal example:* the free scalar of mass m, exponent exactly 3 - cm. *Work done by the hypotheses:* reflection positivity in all directions (Jensen, cells), and Lorentz invariance (a state of positive energy has a momentum that is not on a given lattice of planes). *Units:* Q, alpha are numbers; c is a length, 1/c a mass.
*Limits:* a theorem about P -> infinity. No single P decides, except when Q falls below log 2 (then known tests on wide boxes apply).

## 2. The test in our notation

Physical units, a_0 = 1. P = admitted period (a multiple of four [p.196]), spacing a_N, bare coupling beta_N(P) = beta_N(P;bbar). Z_N(s;P^3) = Wilson partition function on the box with time side s and three transverse sides P. **Both boxes, time s and time 2s, use the coupling of the cube P^4.** For even s and P,

    Q_N(P,s) = 2 log Z_N(s;P^3) - log Z_N(2s;P^3) >= 0,        s_P = ceil(c log P).

> **Theorem 1 (SYLforge). PROVED relative to C0, C1, C2, C4, C5, C7.** Let c > 0, 0 <= alpha < 1, and let S be the limit theory along periods P in a list 𝒫 (N -> infinity first at each P, then P -> infinity). If
>
>     liminf_{P in 𝒫}  liminf_{N}  log(1 + Q_N(P,s_P)) / log P  <=  alpha,                                  (LT)
>
> then in every phase of S the Hamiltonian has no spectrum in (0, 3(1-alpha)/c). It is enough that Q_N <= P^alpha for infinitely many P and, at each of them, infinitely many N.
> Quantitative form: if some phase has spectrum in (0,gamma), there is b > 0 such that for all large P, then all large N, and all integers 1 <= s <= P/2:   **Q_N(P,s) >= b P exp(-gamma s/3) - 3.**      (G)

*Box:* time c log P, transverse side P; the aspect ratio grows like P/log P. *Limits:* cutoff first, then the period. *Bound:* Z^2/Z(2s) <= exp(P^alpha). The case "power bound Z^2/Z(2s) <= P^d" is alpha = 0 and gives 3/c for every d.
*Not concluded:* one phase, a unique vacuum of S, independence of the periods, a gap on the lattice.

| Fact | Used for |
|---|---|
| C0, C2 | trace formula on (s;P^3) and in every direction of P^4; exact translations, reflections, conjugates of words |
| C1 | one fixed two-word correlation converges, a lower bound |
| C4, C5 | every phase carries weight near it (full support); boosts; ker H_alpha = C Omega_alpha |
| **C7** | for every finite list of fields and every fine enough fixed grid there is B with \|E prod_{a<=n} O_a(x_a)\| <= B^n, for **all n** and all distinct grid points, uniformly in P, N large |

C7 is a consequence of the chessboard bound (23.10) and of z <= C on one cell, uniform in the period [p.261-262]: put each grid point at the centre of its own cell. In the released Lean code the cell bound is an internal theorem (lean-map/LEAN_MAP.md, F5); SYLforge has a Lean file for the implication, which I did not build.
Our Theorem 1 of TRANSFER.md needs none of C4, C5, C7 for the gap. The reason C7 is needed here: the number of insertions grows with P.

## 3. Referee's reading of the proof

Transfer Q^ in units of one length, eigenvalues 1 = q_1 >= q_2 >= ..., Z_s = sum q_i^s, R_s = Z_s^2/Z_2s, N(E) = number of q_i >= e^(-E).

**From the count to (G).** Main claim: N(k gamma) R_{P/2} >= (A P/k)^(3k) for all even 2 <= k <= c_0 P, with A, c_0 independent of P, N, k. Now Z_s <= R_s, since Z_2s <= Z_s. R_s decreases in s, because log Z_s is convex. N(k gamma) <= Z_s e^(s k gamma). So 2 log R_s >= 3k log(AP/k) - s k gamma. With k the largest even number below min(c_0,A/e) P e^(-s gamma/3) the right side is at least 3k. This is (G). Checked.

**The count.** Each line was re-derived.
1. *Signal.* Some word F (real, of definite parity in x_1) has weight in (0,gamma) in some phase. Apply prod_j (2 - U_j - U_j^(-1)), U_j = shift by 2 along axis j. Its symbol vanishes only on the planes p_j in pi Z. These carry no weight at positive energy: under a boost p_j cosh u + E sinh u is a non-constant analytic function of u, because E > 0; use Fubini and strong continuity in u. Full support of the mixture gives E G_t >= a e^(-2t(gamma - 2 delta)) =: a_t in S, G_t = (A shifted by t)(its reflected conjugate).
2. *Many insertions.* k windows of length L ~ P/k on axis 1, one centre in each, all positions on axes 2 and 3 allowed: |O| >= (c_1 P^3/k)^k lists X. Average over X of E prod_i G_t(x_i) >= u_t^k, u_t = E G_t >= a_t. Proof: read axis 1 as time, window operator V = V^* (parity and symmetric choice), rest S^r; the numbers v_j/s_i^L have mean u_t under the weights s_i^P |<e_i,f_j>|^2/Tr S^P, and k-th moment equal to the average; k is even. No commutation is used. **The transverse positions must be free:** otherwise the window operators differ and Jensen's inequality fails. This is why the next step is needed in its hard form.
3. *Near orthogonality.* K_XY = E[reflected A_X times A_Y]. In each direction j: |K_XY| <= C^k prod_i (1 + d_i)^(-2), d_i = distance from centre i to the nearest other centre in the coordinate j. Proof: cut the circle in M = P/2 cells. A cell operator has Schatten-M norm <= B^d W^(1/M), by C7 for the cell repeated around the circle. An isolated centre may be moved by a complex amount |xi_i| <= d_i/8, changing only the powers of the empty transfer beside it. Real exponents stay positive and add up to M, so Hoelder gives the bound B^n on the polydisc. Cauchy's estimate for the second difference in each variable gives the factor.
4. *Sum.* Take the geometric mean of the three directions and square: weights f(d) = (1+d)^(-4/3), summable. On axis 1 the two centres of one window are nearest to each other: (C L)^k. On axes 2, 3 join each centre to a nearest one; a forest with r' <= k roots costs M^(r') (2k)^(2k-r') <= 4^k (Mk)^k. Total: sum |K_XY|^2 <= (C P^3 k)^k.
5. *Thermal columns.* w_ij = |J_ij|^2 q_j^(P-2m)/Z_P, p_j = q_j^P/Z_P. For a set I of columns sum w <= (p(I) C^k)^(1/2) (Cauchy-Schwarz, four slabs). Keep m' = ceil(e^(c_2 k) R_{P/2}) columns with q_j >= e^(-delta k); the others have p(I) <= 2 e^(-c_2 k), and interpolation in time makes them harmless at time 2t.
6. *Rank.* Rows with q_i < e^(-gamma k) lose e^(-2t(gamma-delta)k), which beats a_t^k for t large. So the Gram matrix restricted to N(k gamma) rows and m' columns has trace >= |O| b_0^k, and (trace)^2 <= rank * sum |K_XY|^2. Insert 2 and 4: the count. QED

Points checked because they could have failed: the constants in 2 to 5 do not depend on t, k, P, N except as stated; the order "choose delta, then t, then c_2, then P, then N" is consistent; anchors in reflected copies are distinct (strictly interior, different times or different windows); in 4 both cases M >= 2k and k <= M < 2k are fine; the kernel of S is harmless since P - L > 0; no estimate of the construction on non-cubic boxes is used.
**Verdict: certified, given C0, C1, C2, C4, C5, C7.** Weakest input: C7, prose and internal Lean, not in the public statement.

**Is 3 the right number?** At alpha = 0 yes (free scalar). For alpha > 0 the true law is (3 - alpha)/c. The proof loses because k <= c_0 P: in one coordinate at most P/const centres can be isolated. This loss does not matter for us: c is free, and enlarging c lowers alpha.

## 4. What it asks for

**Free fields. CHECKED.** Massive scalar: Q = 2 sum_n artanh(exp(-s sqrt(m^2 + (2 pi n/P)^2))), about 2 P^3 (m/(2 pi s))^(3/2) e^(-ms). At s = c log P the exponent is max(0, 3 - cm), and the best certified gap, over all c, is m.
Massless mode: Q = (pi^2/48)(P/s)^3, exponent 3 for every c, nothing certified. Free gluons of SU(2), six modes: 1.234 (P/s)^3 (zero modes left out). Q is 2 times the mean number of quanta at low density and 1.69 times for massless quanta.
**So a correction to the question.** A power bound on Z^2/Z(2s) means that the number of excitations grows at most like log P. The theorem allows more: P^alpha with alpha < 1. A massless theory has P^3/(c log P)^3.

| P (units 1/m), s = 3 log P | allowed P^0.9 | massless, SU(2), six modes | massive scalar |
|---|---|---|---|
| 10^2 | 63 | 450 | 0.0023 |
| 10^3 | 501 | 1.3 x 10^5 | 0.0011 |
| 10^6 | 2.5 x 10^5 | 1.7 x 10^13 | 0.0003 |

**Proposition 1 (what implies it). PROVED relative to the files named.** (i) If (a) holds with p < 0.0594 and m is any number below the gap of OVERLAP.md, Theorem 3, then Q_N(P,s) <= 2 (P/s)^3 e^(-ms) for R_0 <= s <= P/2 and N large. So (LT) holds with alpha = max(0, 3 - cm) for every c > 2/m, at every period, and c = 3/m gives back m.
(ii) (b) implies (LT) with alpha = 0 for every c > 6(K-1)/(q m_q), K = K(q), m_q as in TRANSFER.md. (iii) (c) and transport imply (a), hence (LT).
Proof. (i) Q <= 2 h(s;P^3) <= 2 (P/s)^3 h(s;(2s)^3), by h(T;t,w') <= (t/(a-T)) h(T;a,w') (BOXNUMBER.md, Lemma 1 (ii), a = 2s, three sides), and h(s;(2s)^3) <= e^(-ms).
(ii) In the Step Lemma of TRANSFER.md take any v > B. The interpolation sum is at most (2v)^(K-1), so enlarging three sides from L to P = vL gives R_q(1;(v,v,v)) <= C_q v^(3(K-1)) eta_k, eta_k = A^-6 e^(-q m_q L), at L = 2^k R_0 in (s/2, s]. This tends to 0. Then Z(L;P^3) <= (q+1) lambda_1^L, and Q(P,s) <= Q(P,L) <= 2 log(q+1). QED

**Proposition 2 (what it says about the pressure). PROVED for every fixed lattice and coupling, for any alpha < 3.** Let phi(s) >= 0 be the thermal excess free energy per transverse volume in infinite space, phi = lim log Z(s;w)/|w| - f s = s x pressure at temperature 1/s. Then

    P^3 phi(s) <= (1 + 14 s/P) Q(P,s)      (1 <= s <= P/2),      so (LT) gives   phi(s_P) <= (1 + o(1)) exp( -(3-alpha) s_P/c ).

Proof. log Z(s;w) >= |w| eps(s), eps(s) = the limit, because sum mu_i^v is at least mu_1^v in each direction. With h(s;w) = log Z(s;w) - s e(w): h(s;P^3) >= P^3 eps(s) - s e(P^3). By BOXNUMBER.md, proof of Theorem 1, e(P^3) <= f P^3 + (14/P) h(P/2;P^3), and h(P/2;.) <= h(s;.) <= Q. QED
So the content is: **the pressure at temperature T is at most e^(-const/T).** This is the thermodynamic form of a mass gap. No massless theory with pressure of order T^4 passes, for any alpha < 3.

**Weaker, equal or stronger than a gap?** Test => gap in every phase: Theorem 1. Gap => test: not in general. It fails if the torus has more than exp(P^alpha) levels that local fields do not see (a decoupled light sector). For the continuum Yang-Mills theory both are expected (MODEL: a dilute gas of glueballs, winding flux of energy proportional to P).
So the order is: one box => (T_q) => (LT) => common gap of all phases. For simply connected groups the first three are expected to be true or false together. The infrared lane left one step open, "hidden levels are finitely many" (infrared/INFRARED.md, after Theorem 3). (LT) does not need it; exp(P^alpha) of them are allowed.

**On cubes it asks for more, not less.** By (i), (LT) follows from X(s) = h(s;(2s)^3) <= s^3 e^(-(3-alpha)s/c)/2 at infinitely many s. The one-box theorem needs X <= 0.029 at one s. If Q_N(P,s) is below log 2 by a margin at one P with P/s large, uniformly in N, the wide-box theorem of Bhattacharjee et al. (Theorem 67, not checked by us) already gives the gap.
**The room between log 2 and P^alpha is used only if there are hidden levels or if c < 3/m.**

## 5. Combination with our comparisons

**Theorem 3 (one test per scale of time). PROVED relative to Theorem 1 and to Step 3 of the paper (two periods at one bare coupling).** Let c > 0, alpha >= 0, x >= 0 with alpha + 2x < 1. Let P_1 < P_2 < ... be admitted periods with condition Win and P_{j+1} <= P_j^(1+x), and s_j = ceil(c log P_j). Suppose for all large j

    limsup_N  max_{|b - bbar| <= eps(P_j)}  Q_N(P_j,s_j;b)  <=  P_j^alpha.                                      (LT_x)

> Then for **every** sequence of admitted periods, every limit theory along it has, in each phase, no spectrum in (0,m), **m = 3(1 - alpha - 2x)/c.**

Proof. Let P' = P_j^(1+y), 0 <= y <= x, be any admitted period. By Step 3 of the paper beta_N(P';bbar) = beta_N(P_j;b') with |b' - bbar| <= eps(P_j), for every N. At this one coupling Q(P',s_j) <= 2 h(s_j;P'^3) <= 2 (P'/(P_j - s_j))^3 h(s_j;P_j^3) <= 3 P_j^(3y+alpha), for N >= N_j and j large (Lemma 1 (ii) of BOXNUMBER.md).
If some phase of a limit along periods P' had spectrum in (0,gamma), gamma < m, (G) at P' and s = s_j would give Q >= b e^(-gamma/3) P_j^(1+y-c gamma/3) - 3. But 1 + y - c gamma/3 > 3y + alpha, because gamma < 3(1 - alpha - 2y)/c. Contradiction for large j. QED

- With x > 0 the times s_j grow by a factor 1 + x: **a geometric list of scales**, instead of one test at each period of the sequence. The gap then holds for all limits. That the limits are equal is not shown.
- The numbers Q_N converge on the window as N -> infinity if s_j is a multiple of four (two-periods/unequal, Theorem V). So each j is one inequality without cutoff.

**Corollary 4 (one lattice per scale). PROVED relative to TWO_CUTOFFS.md read for unequal sides; this extension is new here and has had no referee.** G simply connected, schedule S*, D < 2, sides multiples of 4B. There is c_h > 0, a constant of the construction, such that for c c_h > 3 the following implies (LT_x), with alpha replaced by any larger number: for each large j one cutoff K_j with P_j^3 s_j a_{K_j}^D -> 0 and max over the window of Q_{K_j}(P_j,s_j;b) <= P_j^alpha.
Proof. Compare N >= K at b. *Scalars:* both boxes start from one bare coupling, so v_0 on (s;P^3) and on (2s;P^3) differ by at most C Lambda(s) (UNEQUAL.md, U'); multiplied by 2 s P^3 this is C s P^(3 - c c_h) -> 0. *Unit-scale integrals:* the couplings on the box are those of the cube of the shortest side s (Theorem U), so the data of the two depths differ by delta <= (log^3 x a_K)^D + C e^(-c_h s). Propositions 8 and 9 there lose C v delta, v = 2 s P^3, which tends to 0. Their proofs use of the shape only that the shortest side exceeds a constant and that all sides are multiples of 4B. QED
If the test is expected at some c, it also holds at every larger c, because Q decreases in s. So c c_h > 3 costs only the size of the gap.
*What is then left to prove on the lattice:* a list, one for each j, of inequalities on a lattice with transverse side about P_j^(5/2) and time side about c P_j^(3/2) log P_j. With form (a) the same method needs **one** lattice.

**Length bound.** The logarithmic time does not improve the exponent 4.037. That exponent works because the box may be as large as a^(-1/2), so the lattice length may exceed the physical one by a power of 1/a. The logarithmic test needs a physical length of order one. A length bound enters here only through (a).
**Transport** gives (a). **Bounded box number or (E):** Q <= C (P/s)^3 only. Photons satisfy both, so neither can give (LT).

## 6. Distance from what is proved

| Bound | Gives | Missing |
|---|---|---|
| Plaquettes as if independent (independence-bound, Proposition 2) | Q <= 6 (P/a)^3 log(1/zeta(b)), diverges as a -> 0 | everything |
| Growth of the box number from one size T_0 (box-number, Theorem 2) and Lemma 1 (ii) | **Q <= 16 (P/T_0)^3 X(T_0) = C P^3**, uniform in N | the factor P^(3-alpha), more than P^2 |
| The same with X(s) bounded, true under the open estimate (E) | Q <= C (P/log P)^3 | P^(3-alpha)/(log P)^3 |
| Infrared lane, Theorem 2 | upper bounds on energies | wrong direction |
| Strong coupling, b <= 0.515 | passes, on the lattice at fixed b | does not reach the trajectory b -> infinity |

Every method that counts a bounded number of states per cell of size s stops at (P/s)^3. The test needs almost all of these cells to be in their ground state, at every low temperature. That is the gap.
**In terms of information:** Q <= 2I, I the mutual information of two slices at distance s/2 (OVERLAP.md, Theorem 4). So it is enough that two walls of side P at distance (c/2) log P share less than P^alpha/2 nats. A bound by the area P^2 would not be enough, and the natural bound is the volume P^3 of the wall.

## 7. Tests on solvable cases (CHECKED)

| Case | Exact gap | Result of the test |
|---|---|---|
| Massive scalar, 4D | 1 | certified 1.0000 at c = 3; the draft's table reproduced to 4 x 10^-6 |
| Massless scalar, 4D | 0 | exponent 2.9985 at c = 3; nothing certified for c from 0.05 to 10^5 |
| 2D SU(2), heat kernel (rule with 1 in place of 3) | no state but the vacuum | passes already at c = 0.01 |
| 2D Ising, scaling limit, two phases (same rule) | 2m in each phase | certifies m. **One-box number 0.693 at all sizes, so (a) never passes** |
| **Planted: s = cP in place of c log P** | massless, 0 | Q is constant, so the rule certifies a gap: **refused** |
| **Planted: Q <= C P^3 is enough** | massless, 0 | certifies a gap: **refused** |
| Planted: constant 3.3 in place of 3 | 1 | certifies 1.1: refused |

Program B checks the finite steps on random or exact data, each with a false variant that fails: Jensen step 2 (6000 cases), column bound and interpolation 5 (6000), forest bound 4 (four exhaustive cases), Lemma 1 (ii) and Proposition 2 on exact 2D Ising spectra (560) and on 4D lattice scalars. Not tested: step 3 (complex shifts), C7, Corollary 4.

## 8. Self-review
- First for a referee: step 3 of section 3; the use of C7 for a number of insertions of order P^2; Theorem 3 (constants of (G) uniform in P' along the sequence: yes, (G) is "for all large P'"); Corollary 4, the filling lemma on boxes with sides s and P.
- (LT) with "liminf" over N needs only infinitely many cutoffs at each P; Theorem 3 uses limsup.
- Correction to our notes: the draft allows exp(P^alpha) for every alpha < 1; the "power bound" of the watch file, and the wording in OVERLAP.md, are its case alpha = 0.
- A related draft of the same authors, "Spatial rank at logarithmic time", states a criterion in correlations only that is claimed to be equivalent to a common gap. First page read, not checked.
- Next: (1) referee sections 3 to 5; (2) in the paper, one sentence after hypothesis (b): "A weaker sufficient condition is due to SYLforge"; (3) no lattice work should be aimed at (LT) instead of (a), except for groups or tests in which hidden levels spoil the box number.

Files: check_logtime_a.py, check_logtime_b.py with .log (RESULT OK, under half a minute each). Run: python -I check_logtime_a.py; python -I check_logtime_b.py.

## Revision 1 (23 Dec 2026, coordinator, after referee1/REPORT.md). This replaces the earlier text where they differ.
Referee 1 (internal AI, on a different model from the author, own program): no false mathematical step in sections 3 to 5, relative to C0 to C7. The complex-shift step is certified relative to C7. The referee worked from this file's account of the SYLforge draft, not from the draft. Seven places have exact replacement texts (G1 to G7 in the report). The two real slips:
1. **Proposition 2:** the factor "1 + o(1)" should be e^((3 - alpha)/c). The inequality itself stands.
2. **Section 5, bullet on the convergence of Q_N:** Theorem V is misread; "s_j a multiple of four" is not enough.
**Corollary 4** is certified relative to TWO_CUTOFFS.md (Revision 1, Lemma 3'), UNEQUAL.md (Revision 1) and four read-offs for unequal sides (RO1 to RO4) that nobody else has checked. Section 4, Proposition 1 (iii) and section 3, steps 5 and 6 were not attacked.
