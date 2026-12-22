# GROUPS: does another gauge group, or large N, make the open statement easier?

Lane groups, 22 Dec 2026 18:3x (+04). NOT REFEREED. PROVED = full proof here. QUOTED = theorem of others. CHECKED = floating point, check_groups.py/.log. MODEL = physics argument. OPEN.
"Opened" / "summary only" says how a source was read. No novelty claim. Construction text cited [p.N].
Notation: F(a;w) = log Z with one side a, the other three w; t(a;w) = sum_{i>=2} (lambda_i/lambda_1)^a; h = log(1+t); p(a;w) = 2F(a;w) - F(2a;w) = 2h(a;w) - h(2a;w), so **h <= p <= 2h**.
P(R) = p(R;(2R)^3) = -log[ Z((2R)^4)/Z(R,(2R)^3)^2 ]. The open statement (**) is P < 1/46 at one size. All sides are even multiples of the lattice step, T >= 0 (or hermitian).

## 0. Answers

1. **Large N.** P = N^2 P_0 + O(1) in the expected expansion. P_0 = 0 at one size is a statement about ONE expectation value of the N = infinity theory (section 1.2), it persists under doubling without any threshold (Proposition 1), and it is necessary for
   (**) for all large N. It is not sufficient. The order-1 part needs an UPPER bound on a trace, and N = infinity data give only a LOWER bound (Proposition 2, PROVED). No rigorous large-N result in four dimensions leaves the strong-coupling region.
2. **Exceptional and small groups.** Absence of a centre removes two of our constraints on proofs (theta = pi, flux ratios), not a cause of the difficulty, and it takes away the only gapped set-up we have (the 't Hooft twist). SU(3) and all SU(N) with N odd already escape the theta = pi theorem. By size of P at weak coupling, SU(2) is the best group.
3. **Actions.** The published construction covers more actions than the usual one: any faithful representation is allowed [p.14]. Among them is an action for which the lattice gap statement "at every coupling" is false (section 3.1). One modified action survives the tests as a tool (3.3); it is outside the published trajectory. No heavy field survives.
4. **Target:** Lemma V, section 4, OPEN. First step PROVED. For the gap of any single group nothing gets easier: (**) for SU(2) stays as it is.

## 1. Large N

### 1.1 Intuition
P counts light levels: -log P(two copies of the torus state agree). Colour singlets only, so a confined box has O(1) levels and P = O(1). A box that is hot in any direction has N^2 free gluons and P ~ N^2. So order N^2 asks "is the box confined in every direction", order 1 asks "are the
glueballs and wound strings heavy". Extremal example at order N^2: a non-abelian Coulomb phase. At order 1: one light glueball. The hypothesis that does the work at order N^2: the trace runs over singlets. Units: P, N, b are numbers.

### 1.2 Order N^2: what is needed
Lattice, G = SU(N), weight exp(N^2 b sum_p u_p), u_p = Re tr U_p / N (b = 2/lambda, fixed 't Hooft coupling lambda). Limits N -> infinity along subsequences.

**Proposition 1. PROVED** (every N, every coupling, no smallness).
**(a)** P(2R) <= 128 P(R). So if N^-2 P_N(R) -> 0 then N^-2 P_N(2^k R) -> 0 for every k. **(b)** Then also N^-2 p(a;w) -> 0 for all a = 2^j R, w_i = 2^(k_i) 2R: the free energy at order N^2 is exactly proportional to the volume on all these boxes.
**(c)** On the lattice, P_N(n;b')/N^2 -> 0 for all b' in [0,b] if and only if the N = infinity plaquette mean is the same in the boxes (n,(2n)^3) and (2n)^4 for almost every b' in [0,b].
**(d)** (**) at size R for all large N implies N^-2 P_N(R) -> 0.
Proof. Unit R, one transverse side displayed. F(1,b) = b e(1) + h(b;1) and F(2,b) = b e(2) + h(b;2), reading the side b as time. So p(1;2b) - 2p(1;b) = 2h(2b;1) - 4h(b;1) + 2h(b;2) - h(2b;2) <= 2h(b;2), since h decreases in time. For the first step TARGET 2.1 (1) gives p(1;4,w') <= 4h(1;2,w').
Three sides: p(1;(4)^3) <= 64 h(1;(2)^3) <= 64 P(R). Doubling the time: p(2;.) <= 2h(2;.) <= 2h(1;.) <= 2p(1;.). This is (a); with p(1;2b) <= 2p(1;b) + 2h(1;2,w') and induction, (b).
(c) f(B;b') = lim N^-2 F_N(B;b') is convex in b', f(B;0) = 0, and its derivative is the sum of the plaquette means. P/N^2 -> 2f(n,(2n)^3) - f((2n)^4). Equal functions have equal derivatives almost everywhere, and equal derivatives integrate to equal functions. (d) is P < 1/46. QED
The converse of (d) fails: P = O(1) but not small is enough for order N^2.
The same steps give, in the continuum, P_N(2R;b) <= 128 P_N(R;b), because P is a limit of box ratios (two-periods/unequal, Theorem V, one internal referee).

**Volume independence and centre symmetry.** QUOTED (Eguchi-Kawai 1982; Kovtun-Uensal-Yaffe hep-th/0702021, summary only): if expectations factorise and every open line that closes only through the torus has mean 0 at N = infinity (centre symmetry unbroken on EVERY cycle), then the loop means of the box solve the loop
equations of the infinite lattice. With Proposition 1(c): **uniqueness of that solution for almost every b' in [0,b], factorisation, and centre symmetry in the box n for all b' <= b together give order N^2 of (**) at coupling b.** Centre symmetry on every cycle is false in a box that is small in physical units (one-loop, QUOTED), so the box must be larger than the inverse deconfinement temperature.

### 1.3 Order 1: the inequality goes the wrong way
**Proposition 2. PROVED.** Fix the slice w and the coupling. Suppose that the centred slice loops X_l = tr W_l - <tr W_l> have, in the vacuum law on w x Z, joint moments that converge for N -> infinity to those of a Gaussian family with covariance C(l,l';s) = <l, tau^s l'>, 0 <= tau <= 1 on a space H_1 (leading-order factorisation). Then
      **liminf_N t_N(R;w) >= det(1 - tau^R)^(-1) - 1**     (infinite if tau^R is not trace class or has eigenvalue 1).
Proof. For a finite-dimensional space V of polynomials in the X_l the Gram matrix and the matrix of (T_N/lambda_1)^R converge to those of the second quantisation of tau^R on Fock space. (T_N/lambda_1)^R >= 0, so its trace is at least the trace of its compression to V. Take the supremum over V: Tr = det(1 - tau^R)^(-1); subtract the vacuum. QED
So the master field and its linearised loop equation (which determines C) can refute (**) for large N and cannot confirm it.

**What would confirm it.** (**) holds for all N >= N_0 if, uniformly in the lattice step, at one size R:
(N1) h_N(R';(2R)^3) <= C for one R' < R and all N (this contains order N^2); (N2) no level of bounded energy is invisible to the loops: in Proposition 2 equality holds; (N3) det(1 - tau^R)^(-1) - 1 < 1/90. (N1) makes the spectrum below each energy finite uniformly in N, so with (N2) t_N(R) -> det(1 - tau^R)^(-1) - 1.
(N3) is a linear problem about one operator: the one step in which N = infinity is really simpler. (N1) and (N2) are not statements about the N = infinity loop theory.

### 1.4 Where the programme works, and the step that fails here
| Model | (N1) | (N2) | Result |
|---|---|---|---|
| 2D SU(N), torus | Casimir bound c_2 >= k/2, k = boxes in both Young diagrams (Lemoine arXiv 1911.07010, opened). So **h_N(T) <= -2 log prod_m (1 - e^(-mT/4)) for every N** | characters are a complete explicit basis | t_N -> prod(1 - q^m)^(-2) - 1, q = e^(-T/2): Theorem 1.1 there, and equality in Proposition 2. At area T = 12: h_N <= 0.1074, t_N <= 0.1134 < 0.1320 (2D threshold of TARGET): **the test holds for all N at one size. PROVED given that lemma** |
| 2D O(N) model, lattice | exact: one auxiliary scalar per site, F = N times a function with an isolated saddle | the remainder is an expansion in 1/N around that saddle | gap for N >= N_0(beta) (Kupiainen 1980; Kopper math-ph/9902020: N_0 roughly exponential in beta; both summary only). Continuum linear O(N) model, N -> infinity: Delgadino-Smith 2601.19630 (abstract opened) |
| 4D SU(N) | OPEN outside strong coupling | OPEN outside strong coupling | - |
CHECKED (2D SU(N)): the area with P = 0.2306 is 5.50, 6.28, 6.35, 6.19, 6.05 for N = 2, 3, 4, 6, 8 and 5.82 for N = infinity.
In the O(N) model leading order does NOT cancel: lim P_N/N = 0.33, 0.072, 0.0022, 1.4e-6 at n = 8, 16, 32, 64 (CHECKED, 1/N-scaled coupling 0.5): N vector particles, so R_0 grows like log N / m. In gauge theory singlets remove this factor; that is an advantage, and it is the content of P_0 = 0.
**The failing step.** In both working cases N enters as a number: in front of a function of O(1) fields per site, or in explicit Casimir numbers. In 4D the N^2 link variables per site are as many as the size of the action. Written in loops, the action has infinitely many fields and a Jacobian of the same order e^(N^2 ...); no convexity,
isolated saddle or uniqueness is known, and the trace bound (N1) has no source. The electric energy gives (N1) by the same Casimir bound only where the magnetic term is small, i.e. at strong coupling.

### 1.5 Do rigorous large-N results reach it? No.
| Source | Regime |
|---|---|
| Chatterjee arXiv 1502.07719; Borga-Cao-Shogren-Knaak 2411.11676; Shen-Smith-Zhu 2202.00880 (summary only) | loop equations at every coupling; N = infinity limit and uniqueness of their solution for small beta only |
| Cao-Nissim-Sheffield 2505.16585 (summary only), 2509.04688 (abstract opened) | area law, lattice units, "'t Hooft regime", through a mass-gap condition of Durhuus-Froehlich; centre needed |
| Lemoine 2606.28945 (abstract opened, June 2026) | heat-kernel action, every d >= 2: master field, 1/N expansion, area-law bound, "at strong coupling" |
Three searches found no uniqueness or volume-independence theorem in d >= 3 beyond strong coupling. Two further points. (i) For N >= 5 the usual Wilson action has a first-order bulk transition (numerical, second-hand, ROUTES 5.5). There two solutions coexist, so uniqueness at every b is expected to be false, and the paths from b = 0 in VARIANCE.md (its (V) and (M)) are expected
to be closed for N >= 5. Integration in b as in Proposition 1(c) survives, because "almost every b'" is enough. (ii) The constants of the construction "may depend on the group" [p.33]. A statement for all large N needs them uniform at fixed 't Hooft coupling: not in the text.

**Twist.** With a symmetric 't Hooft twist a box of side n behaves at N = infinity like side n sqrt(N) (Gonzalez-Arroyo-Okawa, from memory), so order N^2 vanishes at small coupling even for n = 1 (MODEL). This does not help: control needs n sqrt(N) small in physical units. In the corridor of Theorem 6 the lowest momentum is 2 pi/(N R), so its range R shrinks like 1/N.

## 2. Other groups
Data for T^3: components of flat connections, from Borel-Friedman-Morgan, Kac-Smilga, Keurentjes, Witten (from memory; CHECKED against the rule sum(rank + 1) = dual Coxeter number h).
| Group | dim, rank, h | centre | flat components on T^3 | theta = pi theorem (2.2) | coefficient of log(inverse coupling) in P, weak coupling |
|---|---|---|---|---|---|
| SU(2) | 3, 1, 2 | Z_2 | 1 | yes | 3/2 (and a log log) |
| SU(3) | 8, 2, 3 | Z_3 | 1 | no | 4 |
| Sp(2) | 10, 2, 3 | Z_2 | 1 | no | 5 |
| G2 | 14, 2, 4 | 1 | 2 | no | 7 |
| F4 | 52, 4, 9 | 1 | 4 | no | 26 |
| E8 | 248, 8, 30 | 1 | 12 | no | 124 |

**2.1 Weak coupling (MODEL, power counting).** Near a flat field with stabiliser of dimension d_0 the weight is beta^(-3V dim/2 + d_0/2) if its constant modes are quartic, + 3r/2 for generic flat fields. If dim > 3r (every group except SU(2)) the central points win: P ~ (dim/2) log beta + 4 log|centre|.
CHECKED on one site: beta<S> = 8.01(2) for SU(3) at beta = 10^4 (8 predicted; 9 if generic flat fields dominated). So the number P has to lose on the way to 1/46 grows with dim G and is least for SU(2). h enters only through the scale of the coupling: the margin 3/2 of TWO_CUTOFFS is the same for all groups.

**2.2 Theta = pi. PROVED** from (Q1), (Q2) of CORE section 3 and Q in Z - (z_01 z_23 + z_02 z_13 + z_03 z_12)/N (the SU(N) form of (Q3); the lattice charge for N > 2 is not constructed by us): **for N even CORE Theorem 2 holds, D_pi(n) >= 4 log(4/3). For N odd its mechanism is absent.**
Proof. Spatial twist m = 1 in the plane (1,2), temporal twist k in the plane (0,3): Q = -k/N mod 1. Time reflection sends k to -k and Q to -Q, hence Z_k(pi) = e^(+-2 pi i k/N) Z_(-k)(pi), and the flux sectors obey Z_e = Z_(1-e) (or Z_(-1-e)). A fixed sector needs 2e = +-1 mod N, impossible for N even. So all levels pair, p_m >= log 2, and the rest of the proof uses
only Lemma 1, valid for any unitary twist. For N odd one sector is fixed. QED  Without a centre there are no such sectors at all. By the table of fractional charges (from memory) the theorem also survives for Sp(N), N odd, and E7, and is lost for E6, E8, F4, G2, Spin(odd).
*Meaning.* For SU(3) or G2 no THEOREM forbids a proof of (**) that is blind to theta. But two vacua at theta = pi are still expected for every G with h >= 2 (broken CP, from the softly broken supersymmetric theory, MODEL), so such a proof would prove a statement expected to be false. The filter weakens; the difficulty does not. Perturbation theory is as blind as before.

**2.3 Topological sectors on the torus.** No centre: no electric flux sectors, one bundle class per instanton number. But the exceptional groups (and Spin(n), n >= 7) have extra components of flat fields on T^3, not related by any symmetry. For G2 the extra one is an isolated triple with stabiliser Z_2^3. Its one-loop energy lies 25.1/side above the trivial component (CHECKED sum),
so it is harmless in a small box; at larger size it is one more thing to control. SU(N) and Sp(N) have none: they are the simplest here.
**2.4 Wound strings.** Without a centre a wound string is no exact sector and can decay into glueballs. This removes the exact flux ratios (Lemma F of zeros/ZEROS.md has no analogue). The expected zeros at 45 degrees rest on weights e^(-sigma n^2), not on sectors, so that route does not reopen (MODEL). Order-1 levels at the size that matters are glueballs in any case.
**2.5 What is lost.** Theorem T and Theorem 6 (gap at weak coupling on a twisted torus) need a twist that leaves an isolated flat field. G2, F4, E8 have no twist, and the isolated triple cannot be selected by a boundary condition. The area-law theorems of 1.5 also need a centre.
**2.6 Coulomb and Higgs filters.** CORE A uses h -> -h and does not apply as written to a group without centre. The mechanism of CORE H does: for G2, positive loops that wind twice around h, k, l and their products prefer the triple of 2.3 (one orbit of dimension 14 with finite stabiliser Z_2^3; the other maxima have orbits of dimension 12, 8, 0), leaving a Z_2^3 gauge theory at large b (MODEL; the link step is not worked out).
**Conclusion.** No group removes a cause. Families: Sp(N), N even, has no theta = pi theorem and a connected flat space, but the same planar limit as SU(N); nothing changes at order N^2.

## 3. Other actions, additional heavy fields

### 3.1 The published class is larger than the usual action. PROVED
The construction fixes ANY faithful unitary representation rho of dimension d and uses s(U) = 1 - Re tr rho(U)/d [p.14]. So -s may be any rational convex combination of normalised characters with a faithful part. **For SU(2) and rho_P = (1 + 1 + V)^(tensor P), V the fundamental one: 1 - s = ((2 + tr U)/4)^P = ((1 + tr U/2)/2)^P** (CHECKED: multiplicities, dimension 4^P).
This is the action of VARIANCE Theorem 4 (van Enter-Shlosman, QUOTED there with its caution about SU(2), d = 4). Consequences.
(i) For large P the published construction applies, yet the free energy is not smooth at some b_t, so the analogues of (V) and (M), and "a gap locally uniform in b on [0,infinity)", are false for that member of the class. **So no proof that follows b from 0 can work for all representations.** It must use rho = V at intermediate b, or stay at b >= b_*.
(ii) The hypothesis of TWO_CUTOFFS Corollary B (only b >= b_*) is not touched. This is the right lattice form.
(iii) The freedom gives no new inequality: all members have the link and site positivity of the usual action, and mixtures of positive characters keep the quartic term of s at one plaquette of the same sign (n^2 - 1 and 3n^4 - 10n^2 + 7 are both > 0 for n >= 2), so the heat-kernel action is not reached.

### 3.2 Candidates
Tests: C = are our comparison theorems available; U = the same tool holds in 4D U(1) at weak coupling (massless), so it cannot suffice; T = blind to theta; V4 = VARIANCE Theorem 4.
| Candidate | Inequality gained | Verdict |
|---|---|---|
| rho-family of 3.1 | none; choice of path in b | not kept as a tool. C yes (published). V4 shows that paths matter |
| heat-kernel or continuous-time action | semigroup in time, convexity in the time length | out: P in continuous time is still a trace; log-convexity in a side is already used and holds in U |
| Symanzik-improved action | none; would raise the margin of TWO_CUTOFFS from 1 + D/4 = 3/2 towards 2 | out: rectangle with negative coefficient, transfer matrix no longer positive (Luescher-Weisz, from memory); C not written; the missing length bound is not easier |
| cut-off plaquette weight | exact lattice topological charge | out: CORE Theorem 2 holds for it |
| heavy scalar in V, positive couplings (path to a Higgs phase with a provable lattice gap) | a gapped starting point, one vacuum, no flux sectors | out: no monotonicity known for SU(2); for U(1) with a charge-1 scalar the same path meets the massless phase; the quartic coupling is not asymptotically free, so no continuum trajectory along the path |
| massive adjoint fermions (stabilise the centre) | with periodic fermions order N^2 is expected to vanish already in small boxes | out: periodic in all four directions means Z = Tr (-1)^F T^n, not a positive trace, so h <= p and Proposition 1 fail; antiperiodic in all directions keeps positivity and loses the stabilisation. At mass 0 the periodic box ratio is 1/h at every size by the index (from memory): it is independent of the size, so it carries no information about levels |
| double-trace terms for wound loops | same | out: not of the form Tr T^n in the direction of the loop |
| bosonic dual (induced) actions, link integrals done exactly | duality | out: dual weights are not positive; duality holds in U |
| SU(2) without Z_2 monopoles, 3.3 | ferromagnetic Z_2 gauge theory inside SU(2) | KEPT as a tool. C no |

### 3.3 The one action kept
Weight exp(b sum_p x_p) prod_c 1[ prod_{p in c} sgn x_p = 1 ], x_p = tr U_p/2, c the 3-cubes (Mack-Petkova, Mack-Pietarinen, from memory). It is gauge invariant, hypercubic, reflection positive in site planes (each cube lies on one side), so the box criterion applies for even sides. Same naive continuum limit; forbidden cubes contain a plaquette with x_p < 0, an artefact of cost e^(-cb).
**Lemma 3. PROVED.** Write U_e = sigma_e V_e, sigma_e = +-1. For fixed V (up to signs), on the allowed set the signs sgn x_p form a closed Z_2 cochain, so there are lifts V with x_p(V) = |x_p| times a fixed representative of a class c(V) in H^2(T^4,Z_2). The sum over sigma is the Z_2 gauge theory with couplings **b|x_p| >= 0** and twist c(V). A centre twist z of the box changes c(V) to c(V)+z and nothing else:
      Z_z = int dV Z_2-theory[ b|x|, c(V) + z ].
So for fixed V Griffiths inequalities hold, each twist ratio against the untwisted class is <= 1 and decreases when any |x_p| grows, and abs<x_C> <= E abs(<sigma_C>_V) for Wilson loops. In the usual action the couplings b x_p have both signs, and none of this holds. QED
*Why it is worth keeping.* It is the 4D counterpart of the sign clusters in the proof for the 2D O(n) model (ROUTES 2.1 (c)): there one component given the absolute values is a ferromagnetic Ising model.
*What it does not do.* U: the U(1) version has the same lemma (V in U(1)/Z_2). T: the charge sees only V, so the lemma holds at theta = pi for fixed V. V4: the constraint is present at b = 0 too, so even the strong-coupling end is no longer free. The non-commuting-rotation step (ROUTES 2.1 (b)) has no counterpart: twists of V are not gauge invariant. It addresses flux ratios, which are necessary and not sufficient.
Needed before use: the comparison theorems for this action. The cube constraint is a local large-field factor, so the published method should apply (MODEL), but nothing is written.

## 4. Best target

**Lemma V (order N^2 confinement in the continuum). OPEN.** G = SU(N); for each N the trajectory of the construction with window |b - beta-bar_N| <= eps. There are sizes R_N (in unit blocks) with
      **lim_{N -> infinity} N^-2 sup_b P_N(R_N; b) = 0,     P_N(R;b) = -log rho_oo(2;(2,2,2);b).**
For one group the same statement is: P(R) <= epsilon dim G at one size, epsilon small and independent of the group. epsilon = 1/(46 dim G) is (**).

*Why this one.* It is necessary for (**) along any sequence N -> infinity, and strictly weaker than a gap. It is not disturbed by the examples that block (**):
finitely many vacua or the N^3 flux sectors (P = O(log N)); the doubling at theta = pi; a Coulomb phase of the N - 1 abelian photons (P about 5.5 per photon at best coupling, so O(N)). Only order N^2 massless degrees of freedom violate it.
*First step, PROVED:* Proposition 1. One size is enough, without any threshold; on the lattice it is an equality of two plaquette means at N = infinity, a one-point function. For P < 1/46 one needs a threshold and all levels.
*Second step, OPEN:* at weak coupling N^-2 P ~ (1/2) log(inverse coupling) + const (2.1), which decreases with R by asymptotic freedom. So Lemma V fails only if the decrease stops: a fixed point of the step R -> 2R with N^-2 P > 0.
*Why this is still hard.* SU(N) with massless adjoint matter has positivity, factorisation, the same centre, and for suitable matter the same sign at weak coupling, and flows to a fixed point of order N^2 (MODEL; four-dimensional examples are standard). So the pure field content must enter at coupling of order one, where neither the expansion of the construction nor any large-N theorem applies.
*What it does not give.* No gap for any N. After it (N1) at order 1, (N2) and (N3) of 1.3 remain.
(A neighbour for one group: sup_k P(2^k R_0) < infinity, infrared/INFRARED.md. Proposition 1 gives only P(2R) <= 128 P(R).)
**For the first gap of a single group nothing gets easier: the target stays (**) for SU(2), or the lattice length bound of TWO_CUTOFFS for b >= b_*.** SU(2) has the smallest P to remove, the twist, a connected flat space and Lemma 3; G2 has none of these.

Next, in order: (1) referee Propositions 1, 2, Lemma 3 and 3.1; (2) constants of one step of the construction at fixed 't Hooft coupling: which of them grow with N; without it Lemma V cannot be moved between lattice spacings; (3) Lemma 3: a lower bound for the twist ratio at size 2n by that at n, averaged over V; it must fail for U(1).

## 5. Self-review
- 1.2 (c) needs limits along subsequences; the statement is for each subsequence. Proposition 2 assumes convergence of moments and does not say when it holds (proved at strong coupling only).
- 2.1, 2.3 (role of the extra component), 2.6 are MODEL. The list of components is from memory; the sum rule is a check, not a source.
- 3.1 (i) depends on how general the quoted theorem is; the identity of the two actions does not.
- 3.2 "out" means: gives no usable inequality today, not that a theorem excludes it.
- The coefficient "5.5 per photon" is from TARGET 2.2 (free photons with fluxes, best coupling).
- Fetches used: 1911.07010 (text), 2509.04688, 2606.28945, 2601.19630 (abstract pages), math-ph/9902020 (file not readable, summary only).

## 6. Files
check_groups.py, check_groups.log (one program, about 70 s, floating point): 2D SU(N) and its uniform bound, O(N) at N = infinity, the inequality of Proposition 1 on a free field (largest ratio 3.9997 of 4), group table, G2 energy, identity of 3.1, one-site SU(2) and SU(3), pairing at theta = pi. No jobs running. Not committed.
