# Routes to a 4D Yang-Mills mass gap that survives the continuum limit

Lane gap-routes, 22 Dec 2026. Marks: READ = I opened the primary text and read the statement used here.
SECOND-HAND = from an abstract, a review, a search summary or memory. MODEL = our own, not refereed (or heuristic).
Nothing in this file counts as a lab result yet.

## 0. The answer in short

- 2D O(n), n >= 3: exponential decay at every beta is proved (three independent-looking texts). The proofs use a
  logarithm that exists only in 2D spin systems, so they do not transfer to 4D gauge theory as they stand.
- The transferable part is the second OpenAI paper (O(4), "sharp mass bounds"). It has three parts: a one-box
  criterion, a comparison of box numbers that is uniform in the cutoff, and one good reference box. That gives a
  gap in PHYSICAL units.
- Part 1 works in 4D (Proposition 0 below; a December preprint appears to have it already). Part 2 is our FIRST LEMMA.
  Part 3 is the hard core, and it stays open after the first lemma.

## 1. Two different gaps

Lattice weight exp((beta/N) Re Tr U_p); m_lat(beta) = -log(lambda_2/lambda_1) of the transfer matrix.

- **Lattice gap at beta:** m_lat(beta) > 0, uniformly in volume. Units: inverse lattice spacings.
- **Physical gap:** along a trajectory beta_N -> infinity with spacing a_N -> 0, inf_N m_lat(beta_N)/a_N > 0. The prize
  needs this one, plus existence and nontriviality of the limit.
- The first does not give the second. For SU(2), beta = 4/g^2, asymptotic freedom predicts
  a*Lambda = (6 pi^2 beta/11)^(51/121) exp(-3 pi^2 beta/11) (READ in Meurice, eq. (10)). So a halving of a is a step
  (11/(3 pi^2)) log 2 = 0.257 in beta, and a lattice gap of size exp(-100 beta) would be useless for the prize.
- **Scale remark (MODEL).** With the box number Delta of section 2.0, put xi(beta) = least n with
  Delta_beta(n) <= 2^-13. Proposition 0 gives m_lat >= (log 2)/xi. So the prize question about the gap splits into
  (i) xi(beta) < infinity for all large beta, and (ii) xi(beta)*a_RG(beta) bounded, where a_RG is the spacing with
  which the nontrivial continuum limit is built. Choosing a := 1/xi makes the gap trivial, but then
  nontriviality of the limit becomes the open point. Both (i) and (ii) are open.

## 2. The methods

### 2.0 The one-box criterion in every dimension (our base tool)

**Proposition 0.** G = SU(N), isotropic Wilson action, any beta > 0, d >= 2; Z = torus partition function.
Let Delta_4(n) = 16 log Z(n,n,n,n) - log Z(2n,2n,2n,2n), n >= 2. If Delta_4(n) <= 2^-13, then for every j the transfer
matrix on the cross-section (2^j n)^3 has lambda_2/lambda_1 <= 2^(-1/n), torelon sectors included. The local limit along
tori of side 2^j n exists and has gap >= (log 2)/n for all gauge-invariant local observables.
Status: PROVED ON PAPER, NOT REFEREED, so MODEL by house rule. The idea is from the OpenAI O(4) paper, which has it for
d = 2 (READ). A 4D SU(2) version is claimed in preprints.org 202611.1282 (SECOND-HAND, not peer reviewed; the
page is behind bot protection and I did not open it). **Do not claim it as new.**

Proof.
1. Integrate out the temporal links. The one-link kernel exp((beta/N) Re Tr U U'^-1) has nonnegative character
   coefficients, and the gauge projector commutes with it. So T is positive, trace class, with a strictly positive kernel
   and a simple top eigenvalue, and Z = Tr T^(n_i) for each axis i.
2. Let p_i(n) = 2 log Z(n) - log Z(n_i -> 2 n_i) = -log(sum q_k^2), q_k = lambda_k^(n_i)/Z. Then p_i >= 0,
   q_1 >= e^-p, and r = sum_{k>=2} (lambda_k/lambda_1)^(n_i) <= e^p - 1.
   At doubled length p <= 2 log(1+r^2) <= 2(e^p - 1)^2 <= 4p^2 when p <= 1/4.
3. Telescope one axis at a time: Delta_d(n) = sum_{k=0}^{d-1} 2^(d-1-k) P_k, where P_k is p at length n with k
   cross-sides 2n and the rest n. All P_k >= 0, so each P_k <= Delta_d(n).
4. Exchange identity: p_i(n_j -> 2n_j) = 2p_i - 2p_j + p_j(n_i -> 2n_i). Let A_k be the largest p at length n with k
   cross-sides 4n and the others in {n,2n}. Then A_0 <= Delta and A_k <= 2A_{k-1} + 4A_{k-1}^2 <= 3A_{k-1} while
   A_{k-1} <= 1/4. So A_k <= 3^k Delta.
5. Hence Delta_d(2n) <= sum_k 2^(d-1-k) * 4 * 9^k * Delta_d(n)^2 = (4(9^d - 2^d)/7) Delta_d(n)^2: constant 44 for d = 2,
   3740 for d = 4. Since 3740 * 2^-13 = 0.457, iteration gives 3740 Delta(2^j n) <= 0.457^(2^j).
   With (lambda_2/lambda_1)^(2^j n) <= 2 Delta(2^j n) this gives the claim.
6. Doubling one side of a torus of side L = 2^j n changes a local expectation by at most a constant times 27 Delta(L/2),
   which is summable over j. QED.

What it does and does not do.
- The bulk free energy cancels exactly in Delta and a torus has no boundary, so Delta needs no counterterm.
- **Physical form:** if a_N = ell L^-N and Delta_{beta_N}(M_0 L^N) <= 2^-13 for all N >= N_0, then
  m_lat(beta_N)/a_N >= (log 2)/(M_0 ell). Nothing about strong coupling is used.
- Delta_beta(n) is continuous in beta. So a gap on a compact beta-interval, if true with xi bounded there, is a
  finite list of boxes, and the set of certified couplings is open.
- It does not produce a small Delta. Numerical checks of the inequality are in section 6.

### 2.1 OpenAI, "Exponential decay in two-dimensional classical O(n) models", 23 Sep 2026 (Meurice [59])
- **Theorem (READ).** Every n >= 3 and finite beta > 0: constants A, m > 0 with 0 <= <s_x.s_y> <= A e^(-m|x-y|), uniform
  over finite free-boundary subgraphs of Z^2 and edge strengths in [0,beta]. It covers the spin two-point function only,
  with no control of m as beta -> infinity. The Lean check covers this theorem only.
- **Mechanism (READ, except the file clusters.tex).**
  (a) Take rotations a, b with [a,b] = c. A fourth-derivative identity over a family of spin waves bounds
  the response to a and b twists by the response to a c twist plus controlled errors. This is where n >= 3 enters.
  (b) On the annulus N <= |x| <= 2N, waves of frequency 1..N with amplitude r^(-3/2) gain (log N)^2 against an error
  O(log N). So the cost of a half-turn twist vanishes: Z(pi)/Z(0) >= 1 - C_beta/log N.
  (c) 1 - Z(pi)/Z(0) is exactly the probability that a sign cluster crosses the pinned annulus (one spin
  component given the absolute values is a ferromagnetic Ising model). Small crossing probability on one annulus
  gives exponential decay by a path count. (d) Conditioning reduces n to 3.
- **Step tied to the toy model.** (b) uses that twist energy is scale invariant in 2D, so the mode sum is logarithmic.
  (c) uses positive Ising clusters of points.
- **Needed in 4D.** The natural analogue of Z(pi)/Z(0) -> 1 is Z^-_L/Z^+_L -> 1 for the 't Hooft centre flux, at every
  beta. By Tomboulis-Yaffe that would give an area law (SECOND-HAND), which is not automatically a gap. Status: OPEN.
  Tomboulis claimed it for SU(2) (arXiv 0707.2179); Ito-Seiler (0711.4930) and Kanazawa (0808.3442)
  dispute the proof (SECOND-HAND, from memory).
- **Why a literal copy fails (MODEL).** Lie-algebra twists of plaquettes are not gauge invariant, and gauge averaging
  (Elitzur) kills the cross terms between base points, so the response is local and no logarithm appears. Centre twists
  are invariant but discrete, so there is no derivative to expand in. A constant continuous twist on a plaquette stack
  costs about beta L^2. A possible repair is the stiffness with pinned boundary fields (Schroedinger functional).

### 2.2 OpenAI, sharp O(4) mass bounds (same repository, folder sharp4; not Lean-checked)
- **Theorem (READ: introduction and finite-volume part).** 2D O(4), beta >= beta_0: unique periodic local limit and
  c sqrt(beta) e^(-pi beta) <= gap <= C sqrt(beta) e^(-pi beta). Along matched couplings beta_N,
  log 2/(M_0 L^N) <= gap(beta_N) <= log 8/L^N. That is a physical gap.
- **Mechanism.** (A) The d = 2 case of Proposition 0. (B) All-observable mixing with length
  Xi = exp[pi beta + C sqrt((1+beta) log(2+beta))], from the loss of stiffness, (log l)/pi per scale factor l,
  so Delta(n) <= C(1+beta)^p n^p e^(-cn/Xi). (C) An exact block RG kept at weak coupling down to a fixed terminal
  coupling h. Trajectories with the same h satisfy |D_N(h;M) - D_K(h;M)| <= C e^(-dK) for (2M)^2 <= e^(cK), where
  D_N(h;M) = Delta_{beta_N(h)}(M L^N). Then one reference box at one depth K_0 is small, and so are all finer ones.
- **Main lesson.** The flow is never run into strong coupling. One deep reference cutoff with a quantitative gap (coarse
  length <= e^(cK)) and a uniform comparison are enough. The leading exponent pi in (B) must be sharp, because
  an error in the exponent would beat the factor e^(cK).
- **Step tied to the toy model.** (B): the 2D stiffness logarithm, plus Ising/Ginibre/FKG conditioning. (C) is
  asymptotic freedom, which 4D SU(N) shares.
- **Needed in 4D.** The FIRST LEMMA (section 5) for (C): OPEN/UNEXPLORED. For (B), the core lemma (section 5.6): OPEN.

### 2.3 Ding-Huang-Yang, arXiv 2611.04908 v2 (Meurice [61], the different proof)
- **Theorem (READ: introduction).** Spin O(N), N >= 3, every T > 0: magnetisation in a box of side L with fixed boundary
  spin is <= C e^(-cL), and free two-point functions decay exponentially. Also a version for real N > 2.
- **Mechanism.** Lupu's isomorphism turns the model into loop soups conditioned on local time. Condition on one copy. The
  rest is an XY model in a random environment, whose McBryan-Spencer spin waves are strengthened by the extra copy. FKG and
  box crossings finish. It does not use non-commuting rotations.
- **Step tied to the toy model.** 2D spin waves, and a positive representation by random loops.
- **Needed in 4D.** A positive representation of SU(N) lattice gauge theory by random surfaces with an FKG-type
  inequality. Status: UNEXPLORED as far as I found. Surface expansions in the master-loop literature carry signs
  (SECOND-HAND).

### 2.4 Pei, arXiv 2611.01532 v2 (Meurice [62], anisotropic case)
- **Theorem (READ: abstract and theorem list).** For each beta there is delta(beta) > 0 such that couplings with
  |J^i - 1| <= delta keep exponential decay. Explicitly beta <= c |log(1-lambda)|^(1/2) is enough.
- **Mechanism.** The crossing bound of 2.3 on ONE annulus, where the anisotropy is a bounded perturbation.
- **For 4D.** Openness of the massive phase follows from any one-box certificate. Proposition 0 already gives this in 4D.

### 2.5 Shen, arXiv 2611.39042 (4D gap with some large couplings)
- **Theorem (READ: section 1 and the start of 2; the arXiv HTML itself stops there).** Weight exp(N sum beta_p Re Tr Q_p),
  G = SU(N). In 3D: any beta_12, with N^2 max(beta_13, beta_23) <= b_*, gives |Cov(W_p,W_p')| <= C N^2 e^(-md),
  m = (1/2) log 2, uniform in N and beta_12. For n >= 4 the paired couplings beta_12, beta_34, ... are arbitrary
  and all others satisfy N^2 beta <= b_*(n).
- **Mechanism.** Decoupled layers are 2D Yang-Mills, which is solvable. A replica/switching expansion in the
  remaining plaquettes, all at strong coupling, converges.
- **Step tied to it.** 2D solvability and strong coupling in the other directions. The author writes that the method does
  not seem to apply when all beta_p are large, and that a gap at any beta in d >= 3 is an open problem.
- **Needed in 4D.** The same bound at beta_12 = ... = beta_34 = beta -> infinity. Status: OPEN. The limit is
  anisotropic, so it gives no isotropic physical gap.

### 2.6 Shen-Zhu-Zhu, CMP 2023, arXiv 2204.12737 (Langevin, Bakry-Emery)
- **Theorem (READ through a page-extraction tool).** Weight exp(N beta Re Tr sum Q_p). SU(N) with
  K = (N+2)/2 - 1 - 8N|beta|(d-1) > 0, i.e. |beta| < 1/(16(d-1)): unique invariant measure, log-Sobolev constant 2/K,
  Poincare 1/K, exponential decay. For d = 4 that is |beta| < 1/48; in the beta of section 1 (MODEL conversion,
  factor N^2) it is 0.083 for SU(2) and 0.19 for SU(3), against a crossover near 2.2 for SU(2).
- **Mechanism.** Ricci curvature of the group, about N/2, beats the Hessian of the action, about N|beta|.
- **Needed in 4D.** K > 0 pointwise at large beta. Status: FALSE for large beta, since the curvature is fixed and the
  Hessian has directions of size -N beta near frustrated plaquettes (MODEL). Averaged, scale-by-scale versions
  (Bauerschmidt-Bodineau type) are UNEXPLORED for 4D gauge theory as far as I know (SECOND-HAND).

### 2.7 Cao-Nissim-Sheffield, arXiv 2505.16585
- **Theorem (READ: abstract only, no HTML version).** Larger area-law regimes for U(N) lattice Yang-Mills, above all for
  large N, improving Osterwalder-Seiler 1978. **Mechanism:** the master loop equation as a linear inhomogeneous
  equation with an a priori bound, plus a truncated model for the merger term.
- **Limit.** Small beta, lattice units, area law and not gap. **Needed in 4D:** a contraction estimate for the loop
  equation at large beta. Status: OPEN.

### 2.8 Bridges, tensor RG, trace anomaly
- **Meurice, arXiv 2612.06189 (relevant parts READ).** Tensor RG has uncontrolled truncation errors. He quotes
  Douglas's review (Nature Rev. Phys. 8, 86, 2026) that tensor RG might "conceivably" be adequate to prove a gap
  (SECOND-HAND). Fisher zeros for 4D SU(2) stay more than 0.15 off the real axis numerically, and they pinch for U(1).
  Ito-Seiler: Migdal-Kadanoff type recursions cannot tell U(1) from SU(N), so they prove nothing by themselves.
- **Dybalski-Tanimoto-Stottmeister, arXiv 2612.00046 (READ: introduction, 2.7, section 3).** A programme, no gap theorem.
  They propose the trace anomaly as an infrared matching condition for a glueball effective action. **Needed:** a
  proof that the exact effective action has that form. Status: OPEN, with no quantitative statement yet to attack.
- **OpenAI Lean release, 4 Nov 2026 (README READ; Lean searched by name only).** Fixed-volume continuum limits of
  local correlators, and infinite-volume limits along subsequences with Wightman axioms for a vacuum sector. It
  says itself that it proves neither a gap nor uniqueness. It defines the torus partition function
  (lean/YM/Wilson/Law.lean:74). My search found no theorem on convergence of ratios such as Delta. That is not proof of
  absence.

### Summary table

| Method | Gap obtained | Tied to | Statement needed in 4D SU(N) | Status |
|---|---|---|---|---|
| 2.1 non-commuting twists | lattice, every beta | 2D log, Ising clusters | centre-flux ratio -> 1 at every beta | open |
| 2.2 sharp O(4) scheme | PHYSICAL | 2D stiffness (part B only) | first lemma + one deep box | open, unexplored |
| 2.3 loop soups | lattice, every beta | positive loops, 2D | positive surface representation with FKG | unexplored |
| 2.4 openness | lattice | one-annulus certificate | already follows from Prop. 0 | MODEL |
| 2.5 switching | lattice, part of couplings large | 2D solvability | all couplings large | open |
| 2.6 Bakry-Emery | lattice, strong coupling | curvature > Hessian | pointwise K > 0 at large beta | false |
| 2.7 master loop | area law, strong coupling | small beta | contraction at large beta | open |
| 2.8 trace anomaly | none | - | form of exact effective action | open |

## 3. The computer-assisted bridge (all sizes MODEL)

**Weak end needs.** An exact RG from every beta >= beta_w down to one terminal coupling h, with explicit constants: small
and large field regions, effective density written as local terms plus error, extensive constant tracked. Balaban's papers
give the structure without explicit constants (SECOND-HAND).
**Strong end needs.** Explicit cluster or curvature bounds giving Delta <= 2^-13 at some finite n. Rigorous reach today is
beta about 0.08 for SU(2) from 2.6, or 0.36 claimed in preprint 202611.1282 (SECOND-HAND). Physics crossover: 2.2.
**The middle, old form.** Certify the RG map between the two ends, step by step, on an infinite-dimensional set of actions.
From beta = 2.2 there are about 30 halvings of a to reach beta = 10, and about 1,550 to reach beta = 400.
**The middle, box form.** The strong end is not needed for the prize. Certify ONE number, Delta of the terminal density
at coupling h on the boxes M_0^4 and (2M_0)^4.
- With Delta about 64 (mM/2pi)^(3/2) e^(-mM) plus torelon terms, 2^-13 needs mM about 14.4, so M about 1.8 fm.
- Terminal spacing at SU(2) beta = 2.3: M_0 about 11, i.e. 14,641 sites, 58,564 links, 175,700 real dimensions, and
  the 22^4 box as well. At beta = 2.6: M_0 about 30.
- If explicit weak-coupling constants only start at h = 10, then M_0 is about 10^10 sites a side.
**Computable?** In principle it is a finite check once the weak end is explicit. In practice it is not computable now:
direct interval integration in 10^5 dimensions is hopeless, and Monte Carlo is not a proof. It needs either a
tensor/RG contraction with proved truncation errors, or an analytic decay bound for the terminal density.
The two numbers that decide it are the smallest h at which the weak end holds, and the proved error per RG step.

## 4. Ranking

1. **Sharp-O(4) scheme (2.2) in 4D.** The only route that ends in physical units, and only one of its parts is really 2D.
2. **Bridge in box form (section 3).** Same frame, with the reference box done by computer instead of analysis.
3. **Centre-flux or pinned-boundary stiffness inequality (2.1 repaired).** The missing nonperturbative input for 1.
4. **Tensor RG with proved errors.** A tool for 2, not a route alone.
5. **Switching (2.5) and positive surfaces (2.3).** New structure, but lattice units only.
6. **Curvature (2.6) and master loop (2.7).** Strong coupling only; useful for the strong end.
7. **Trace-anomaly matching (2.8).** No statement precise enough to attack yet.

## 5. FIRST LEMMA: the box number is uniform in the cutoff

### 5.1 Statement (OPEN in 4D)
Let G = SU(2) or SU(3), d = 4, Wilson action. **There exist** an integer L >= 2, a coupling beta_0 < infinity, a number
delta > 0 and a sequence beta_0 <= beta_1 < beta_2 < ... -> infinity, such that **for every** integer M >= 2
**there is** C(M) < infinity with, **for all** N >= 1,

    | Delta_{beta_{N+1}}(M L^(N+1)) - Delta_{beta_N}(M L^N) | <= C(M) e^(-delta N),

where Delta_beta(n) = 16 log Z_beta(n,n,n,n) - log Z_beta(2n,2n,2n,2n), and beta_N is the bare coupling whose exact
L-block RG reaches one fixed terminal coupling h after N steps. The same sequence must serve all M.
**Strong form** (needed to use an analytic reference box): C(M) <= C for all M with (2M)^2 <= e^(cN), some c > 0.

Weaker first half, 5.1a: sup_N Delta_{beta_N}(M L^N) < infinity for every M.

### 5.2 Why it matters
The lemma gives D(M) = lim_N Delta_{beta_N}(M L^N), a renormalised continuum number. By Proposition 0, **one** M_0 with
D(M_0) < 2^-13 gives m_lat(beta_N)/a_N >= (log 2)/(M_0 ell) for all large N: a gap in physical units. So the whole
infrared problem becomes one inequality for one box. The lemma alone gives no gap.

### 5.3 Proof idea
After N block steps, Z_{beta_N}(M L^N) = e^(E_N M^4) * integral of rho_N over the M^4 torus, and the same constant E_N per
site occurs on (2M)^4. In Delta it appears as 16 E_N M^4 - E_N (2M)^4 = 0. So the lemma says that the terminal densities
rho_N on the two small tori converge, geometrically in N, once their coupling is matched.
(i) 5.1a: upper and lower ultraviolet stability bounds on both tori, with the SAME per-site constant (Balaban, 4D;
SECOND-HAND, to be checked in the primary text). (ii) Two trajectories with equal h differ only by irrelevant terms,
which contract by about L^-2 per step up to logarithms; the marginal direction is fixed by h. (iii) Compare whole
positive densities, large fields included. A signed expansion is not enough, as the O(4) paper stresses.

### 5.4 Easiest cases, in order
- **S1. 2D SU(N) (start here).** Exact: Z(n,n) = sum_R u_R(beta)^(n^2) up to a constant power that cancels in
  Delta_2 = 4 log Z(n,n) - log Z(2n,2n). For SU(2), u_j = I_{2j+1}(beta)/I_1(beta). With beta_N = 4^N beta_1 the limit is
  the heat-kernel sum. Needs log u_R = -c C_2(R)/beta + O(C_2(R)^2/beta^2) for C_2(R) <= beta, and a uniform tail bound.
  Expected rate 4^-N. (This case has an exact trajectory, not a block RG.)
- **S2. Free massive scalar and free abelian field in d = 4.** Gaussian determinants, expected rate L^-2N.
- **S3. 3D SU(2).** Super-renormalisable, so no coupling flow to control (Balaban's 3D bounds, SECOND-HAND).
- **S4. 4D, M fixed and small in units of 1/Lambda.** Perturbative apart from the constant (toron) modes.

### 5.5 Ways it could be false, and what I tested
- **Leftover divergence in Delta.** A term that is not extensive would break it. Tested in exact 2D lattice gauge theory:
  SU(2), M = 1, 2, 3, 4, 6, N = 1..6. Successive differences shrink by a factor tending to 4.0 at every N-step, with last
  differences 4.8e-4, 2.2e-5, 2.7e-8, 1.3e-12, 2.7e-25. U(1) behaves the same way. In the d = 4 free scalar the threshold
  m*n where Delta = 2^-13 is 16.07, 15.13, 14.87 at n = 8, 12, 16, consistent with an error O(1/n^2).
  Passed. These tests do not probe the 4D coupling flow.
- **Uniformity in M.** The absolute error falls with M, but the relative error does not become uniform (at M = 6 the ratio
  4 appears only at large N). So state the lemma with absolute errors, as above.
- **Bulk transitions.** For SU(N), N >= 5, the Wilson action has a first-order bulk transition at intermediate beta
  (numerical, SECOND-HAND). At coexistence of q phases Delta -> 15 log q. So "every beta has a good box" is expected
  to be FALSE for N >= 5. The lemma is stated for beta >= beta_0, and only SU(2), SU(3), to avoid this.
- **U(1) in 4D.** At weak coupling it has a massless phase, so its Delta must not become small. The lemma may hold for
  U(1) too. That is no contradiction, but it means the lemma contains none of the non-abelian infrared physics.
- **Literature.** 2D O(4): proved in the OpenAI paper (READ). 4D: I found no such statement. Two places still to
  check: the 1,147-page OpenAI PDF of 15 Nov (no PDF reader here) and preprints.org 202611.1282.

### 5.6 After it: the core lemma (OPEN, hard)
One cutoff depth K and one M with (2M)^2 <= e^(cK) and D_K(h;M) small. In 2D this came from the stiffness inequality with
the sharp exponent. The 4D analogue is a one-sided bound on how fast the Schroedinger-functional coupling grows with the
box, with the sharp leading coefficient 11/3 = 4 - 1/3. The paramagnetic part 4 is a current covariance with the good
sign. The diamagnetic part -1/3 has the wrong sign and needs a new idea (MODEL).

### 5.7 Next three attacks
1. Prove S1 and S2 in full, with explicit C(M) and delta, and check them with two programs.
2. Read Balaban's 4D stability papers for 5.1a: is the per-site constant the same on tori of side M and 2M?
   If the boundary or large-field terms depend on the torus, write the exact correction.
3. Read the 15 Nov PDF and preprint 202611.1282 for either half of the lemma, then have Proposition 0 refereed fresh.

## 6. Checks and files

Python: python3 -I. The scripts are in a session scratch folder that may be cleared.
- scratch/ym_scripts/boxtest.py (log beside it): Delta(2n)/Delta(n)^2 is
  0.007-0.028 for the d = 4 free scalar (bound 3740) and at most 0.09 for exact 2D SU(2) at beta = 1, 4, 16 (bound 44).
  In 2D Ising the ratio is 0.14-0.3 disordered; ordered, Delta -> 3 log 2 and the criterion never fires. The telescoping
  identity is exact in 3D Ising to 1.4e-12. These are floating-point checks, not proofs.
- scratch/ym_scripts/cutoff2d.py (log beside it): the test in 5.5.

**Not opened or only partly read:** Douglas's review; clusters.tex of 2.1; the technical parts of 2.2 beyond finite
volume; the body of 2.3 and 2.4; Shen after the start of section 2; 2505.16585 beyond the abstract; Balaban's papers;
preprints.org 202611.1282; the OpenAI PDFs; Zenodo 18906249, 20509758, 18907434 (unrefereed SU(2) claims, unverified).
Also seen: arXiv 2611.11534 (abstract READ), finite-box criteria to Wilson coupling 0.354, conditional on its hypotheses.

**Sources:** arXiv 2611.39042, 2612.00046, 2612.06189, 2611.04908, 2611.01532, 2204.12737, 2505.16585, 2611.11534;
github.com/openai/math (O(n) and sharp4 folders); ../sources/repo/OpenAI-YM-20261104/README.md;
preprints.org/manuscript/202611.1282.
