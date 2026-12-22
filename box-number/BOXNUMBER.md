# BOXNUMBER: does P(R) stay bounded as R doubles?

Lane box-number, 22 Dec 2026, 18:55 (+04). PROVED = full proof here, NOT REFEREED. QUOTED = theorem of others (from memory unless a page is given). CHECKED = floating point. MODEL = not proved. OPEN.
"Relative to the construction" = uses OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026 [p.N], and our files B_PROOF, ML1, UNEQUAL, TWO_CUTOFFS (one internal referee each). [BH] = preprints.org 202611.1282 v4, not peer reviewed. No novelty claimed.
Notation: F(box) = log Z, T >= 0 the transfer operator, sides in lattice units, F depends on the set of sides. t(a;w) = sum_{i>=2} (lambda_i/lambda_1)^a, h = log(1+t), p(a;w) = 2F(a;w) - F(2a;w), so h <= p <= 2h.
X(T) = h(T;(2T)^3), P(T) = p(T;(2T)^3), D(T) = 16F(T^4) - F((2T)^4), e(w) = log lambda_1(w), f = lim F/V, Phi(box) = F(box) - f V >= 0 (excess free energy). u_b(n) = mean of tr U_p/2 on the torus n^4, weight exp(b sum tr U_p/2).

## 0. Verdict

1. **Boundedness is NOT proved.** It is reduced to one missing estimate, (E) in section 5: a one-sided bound on ONE local observable, the mean plaquette on two boxes. The good sign gives more than boundedness: D does not increase from one size to the next.
2. **Exact reformulation (Theorem 1, PROVED).** Phi((2T)^4)/16 <= X(T) <= P(T) <= D(T) <= 16 Phi(T^4). So P is bounded if and only if log Z(cube of side R) = f R^4 + O(1).
3. **Growth without any hypothesis (Theorem 2, PROVED): P(2^k R) <= (2^(k+1) - 1)^3 P(R), i.e. at most R^3.** The factor 128 per doubling of ../groups (R^7) is correct but not sharp; 27 is ../infrared; 8 is the best factor for positivity and symmetry alone (exact example).
   A homogeneous isotropic model with finite positive couplings has P ~ R^2. So no factor "1 + summable" follows from reflection positivity, symmetry and positive couplings.
4. **What the construction adds (Theorem 5, PROVED relative to it).** Comparing two cutoffs at one lattice size gives an exact step: D_oo(M) = D_oo(M/L) - E(M) + O(M^-4), E(M) = 96 n^4 int [u_b(n) - u_b(2n)] db over one step of the bare coupling. If the negative parts of E are summable, D_oo and P_oo are bounded for all sizes.
5. **Small R:** P = (3/2) log b + log log b + O(1) on a fixed box as b -> infinity (Theorem 3, PROVED); with running, (3/2) log log(1/R) (MODEL). [BH] "the pressure of a fixed box grows without bound" is the lower half of this. It concerns R -> 0 only and says nothing about R -> infinity.
6. **Counterexample to the soft method (Proposition 6):** near-critical Ising in dimension >= 5, all couplings positive, one coupling, isotropic: P is unbounded. In four dimensions the same mechanism (a coupling that runs to zero at large distance) gives log log R (MODEL).

## 1. Intuition

e^P is the number of states that matter at temperature 1/R in a box of side 2R; P is the Renyi-2 entropy of that thermal state, h its min-entropy. Two things can make it large. *Bulk:* many light species; the thermal pressure divided by T^4 grows as T -> 0. *Global:* a mode that is constant in space and almost free;
its number of states is a power of the inverse coupling. Units: P, Phi, D, E are numbers; P bounded says pressure <= C T^4 (Stefan-Boltzmann at low temperature) and O(1) for the global modes.
*Why it should be true:* in a non-abelian theory the coupling grows with R, so both effects die. *Extremal example:* a theory free at large distance; the species are few, but P grows like the log of the inverse coupling. *Which hypothesis does the work:* the direction in which the coupling runs. Positivity does not know it.
*What limits the light degrees of freedom?* Nothing proved in the text. (a) Its lists of local fields (3.8) have finite dimension at each weight, but one field can carry infinitely many species (a generalised free field). (b) (46.4) [p.391] bounds the spectral weight of ONE smeared field, not the number of states.
(c) The count a_IR < a_UV (three gluons = 186 scalar units) is a physics theorem, QUOTED, not proved for this construction; it counts species and does not see the logarithm of the coupling. (d) A nuclearity condition (Buchholz-Wichmann) uniform in the scale would do; it is the same bound in other words.
Toolbox: exchange of axes, convexity in a side, coupling integral, two-cutoff comparison, Hellinger affinity, Laplace's method.

## 2. Inequalities without hypotheses

**Lemma 1. PROVED.** T >= 0, F a function of the set of sides, integers t >= a > T, other sides w' fixed, f' = lim e(a,w')/a.
 (i) c := e(a,w') - a f' satisfies 0 <= c <= h(T;a,w')/(a-T).   (ii) h(T;t,w') <= (t/(a-T)) h(T;a,w').   (iii) p(1;2^j,w') <= (2^j - 1) p(1;2,w'), unit T.
Proof. With s = sum over levels: F(T,t) <= (t/a) F(T,a) (read the side t as time), and e(t) >= t f'. So h(T;t) = F(T,t) - T e(t) <= (t/a) Psi, Psi = F(T,a) - T a f' = T c + h(T;a). Next F(M,a) = a e(M) + h(a;M), so c = lim_M h(a;M)/M <= lim h(T;M)/M <= Psi/a.
Hence c <= (Tc + h)/a, which is (i); then Psi <= h a/(a-T), which is (ii). (iii) Identity p(1;2b) = 2p(1;b) + p(b;2) - 2p(b;1); p >= 0 falls in its time side, so p(1;2b) <= 2p(1;b) + p(1;2). Induct. QED   ((ii) is Lemma 32/Theorem 11 of [BH]; (i) is its by-product.)

**Theorem 1 (P is the finite-size correction of the cube). PROVED.**  Phi((2T)^4)/16 <= X(T) <= P(T) <= D(T) <= 16 Phi(T^4).
Proof. Apply (i) in side 1, then in side 2 and 3 after sending the sides before it to infinity, with (ii) for the thermal numbers that occur: e(w) - f w1w2w3 <= h(T;w) [1/(w1-T) + w1/((w1-T)(w2-T)) + w1w2/((w1-T)(w2-T)(w3-T))]. At w = (2T)^3 the bracket is 7/T, so Phi(T;(2T)^3) <= 8X(T).
Doubling one side at most doubles Phi. D is a sum of 15 terms p >= 0, one of which is P; D = 16 Phi(T) - Phi(2T). QED  Consequence: D(2T) <= 256 P(T); sup P, sup D, sup Phi are finite together, with absolute constants, hence uniformly in the cutoff. In 2D: 4 in place of 16.

**Theorem 2 (growth). PROVED.** P(2^k T) <= (2^(k+1) - 1)^3 P(T); X(T') <= 8 (T'/T)^3 X(T) for all T' >= T ([BH] (35)). Proof. p falls in the time side; Lemma 1 (iii), (ii) for three sides. QED
*Check of the sibling's 128.* Correct: 4 per side from TARGET 2.1 (1), 2 from h <= p <= 2h. With p instead of h the same steps give 3 per side and nothing for the time: 27. Over k doublings 8^(k+1), not 27^k or 128^k.
*8 is sharp in this class.* log Z = c x (sum of the four products of three sides), c = log q: q states on every lattice line, T = positive multiple of 1 on a space of dimension q^(w1w2w3). Then P(2T) = 8 P(T), Phi((2T)^4) = 4 X(T). This is the infinite-coupling limit of independent one-dimensional chains.
*Finite couplings: R^2.* Put an independent 2D Ising model, K > K_c, on every lattice plane (six orientations): homogeneous, isotropic, nearest neighbour, all couplings positive, reflection positive. P(n) = 12 n^2 p_2D(n;2n), p_2D -> log 2. CHECKED: 156, 604, 2334, 8823, 34160 at n = 4..64.

**Why the published estimates allow R^4.** After the scalar is removed the integral at unit spacing lies between e^(-C n) and e^(C n), n = R^4 the number of unit cells [p.197]: the lower bound confines every link to a small ball, at a price per site; the upper bound takes sup norms per site. "Uniform in the volume" means uniform PER CELL.
The scalars cancel between the two boxes (ML1), the two factors e^(C n) do not. The chessboard and slab estimates [p.260-266] bound normalised expectations, from which Z has been divided out, so they say nothing on P. Theorem 2 improves R^4 to R^3 with P at one size as input.

**Theorem 3 (R small). PROVED, lattice.** SU(2), one fixed box with V sites. As b -> infinity  log Z = 6Vb - ((9V-3)/2) log b + log log b + c(box) + o(1). So P(n) = (3/2) log b + log log b + c(n) + o(1), D(n) = (45/2) log b + 15 log log b + c'(n) + o(1).
Proof. The action S vanishes on the flat fields. Away from the 16 central ones (up to gauge) they form a manifold of dimension 3V+3 (generic stabiliser U(1), four moduli) and S is nondegenerate across it, since a charged mode with non-trivial holonomy has no zero mode: contribution of order b^(-(9V-3)/2) from each compact piece.
Near a central flat field use the slice U_mu(x) = +-exp(A_mu) exp(eta_mu(x)), eta in Coulomb gauge with mean 0 (9V-9 variables), A constant (12 variables). S is translation invariant, so its eta-derivative at eta = 0 is a constant field, orthogonal to eta: S = S(A) + O_+(eta^2), positive definite.
The eta-integral gives b^(-(9V-9)/2) times a smooth positive function of A. S(A) = 2V sum_{mu<nu} |y_mu x y_nu|^2 exactly, y_mu the vector part of exp(A_mu). With A = r omega: int r^11 dr d omega e^(-b r^4 g(omega)), g vanishing quadratically on a set of codimension 6, is of order int r^11 min(1,(b r^4)^-3) dr = b^-3 (kappa log b + O(1)). QED
CHECKED, one site: b^3 Z = 0.126 -> 0.243 for b = 10^2 -> 10^6, slope 0.0127 per unit of log b, predicted 1/(8 pi^2) = 0.01267 (own computation). This settles the size of the logarithm left open in TARGET 3.1.
In the continuum b becomes the inverse coupling at scale R, b(R) ~ (11/(3 pi^2)) log(1/R): P ~ (3/2) log log(1/R) + log log log(1/R) (MODEL: it needs Theorem 3 uniformly in the cutoff). [BH] Prop. 98: X >= (d/2) log b - K V for every compact group, the lower half; the authors say themselves that it concerns a fixed box.

## 3. Entropy

**Theorem 4 (finite information suffices). PROVED.** Let J be the joint law of two opposite slices of the torus n x w, K = T^(n/2). If some event of probability pi (it may use the whole field and extra randomness) makes the conditional law J' of the two slices satisfy int sqrt(J' (q x r)) >= c for one product law q x r, then **1 + t(n;w) <= 1/(pi c^2)**.
Hence, if a variable U with at most m values makes this true for values of U of total probability >= 1/2, P <= 2h <= 2 log(2m/c^2).
Proof. J >= pi J', so int sqrt(J (q x r)) >= sqrt(pi) c. The left side is <sqrt q, K sqrt r>/sqrt Z <= lambda_1^(n/2)/sqrt Z = (1+t)^(-1/2). For U take a value of probability >= 1/(2m). QED   Converse: with no event, q = r = psi^2 gives c^2 = 1/(1+t).
So P is bounded if and only if, at every scale, a BOUNDED amount of information about the field makes opposite slices independent up to a fixed affinity (1/2 is enough; ../information needs 199/200). Natural U: the block field on two walls, a fixed number of blocks, each read with accuracy delta: m = (C/delta)^(const).
The number of blocks costs O(1). The accuracy is what matters: a field of stiffness b must be read to accuracy b^(-1/2), so P ~ const x log b. **P stays bounded exactly when the stiffness of the block field at scale R does not grow with R.** Theorem 3 is this formula at small R.
Screening of the fluctuations given the block field is known at scales <= 1 only (hypothesis (FL) of ../information, not displayed in the text). For R -> infinity it is OPEN.
*Free gas.* For free fields P(R) falls with R mode by mode (p = sum log coth(omega R/2), omega R increases with R at fixed mode number), also for infinitely many species, provided P is finite at one size. In interacting theories the thermal count can grow along the flow: 3D O(N) model, critical value 4N/5, Goldstone phase N - 1 (Sachdev, large N, QUOTED).

## 4. Monotone quantities: what exists, tested

| Quantity along doublings | Status | Free massive | Photons | 2D Ising, K_c | 2D Ising, K > K_c | 2D SU(2) | Patterned action, planes |
|---|---|---|---|---|---|---|---|
| p(a;w) in a at fixed w; Phi/V; e(w) convex | monotone, PROVED always | yes | yes | yes | yes | yes | yes |
| P(2^k) <= 8^(k+1) P(1) | PROVED always (d = 4) | falls | constant 5.53 | 0.7850, constant (d = 2: 2^(k+1)) | -> log 2 | falls | grows like n^2 |
| P or D nonincreasing | FALSE in general | true | constant | true, 1.9197 | **D rises, total 0.136 (1.005 K_c), 0.082 (1.03 K_c)** | true (PROVED in TARGET) | false |
| increases of D summable | (E) | yes | yes | yes | yes | yes | no |
The entropy inequalities I tried (strong subadditivity for slabs, reflection positivity in four directions, chessboard) produce only the first two rows. Reason: d Phi(cube)/d log R = 4R [(e - f R^3) - thermal energy]; the first term is >= 0, the second is subtracted, both signs are fixed separately and their difference (the trace) is not.

## 5. The missing estimate

**Theorem 5 (exact step along the trajectory). PROVED relative to TWO_CUTOFFS Theorem A (schedule S*), ML1, P1.** Let M in 4B N be large, M^10 <= 1/a_K <= M^14, L = L_(K+1) (odd, <= (log M)^(1/16)), L a divisor of M/(4B), n = M/a_K. For h, h' near beta-bar (h' at period M/L) put b = beta_K(M;h), b+ = beta_(K+1)(M/L;h'). Then
      **D_oo(M;h) = D_oo(M/L;h') - E(M) + O(M^-4),   E(M) = 96 n^4 int_b^(b+) [u_b'(n) - u_b'(2n)] db',   b+ - b = b_1 log L + o(1) > 0,**   b_1 = 11 C_A/(24 pi^2) (SU(2): 0.3715).
Proof. M/a_K = (M/L)/a_(K+1): both are the SAME lattice torus, at two bare couplings. TWO_CUTOFFS A with exponent 4/5 and N -> infinity: D_oo(M;h) = D_b(n) + O(M^4 a_K^(4/5)), and D_oo(M/L;h') = D_(b+)(n) + O(M^-4); its condition M >= C s_K holds since s_K <= 14 log M. OBSERVABLE (1.1) gives the integral.
Increment: both trajectories end at h, h' within o(1) (P1 for the change of period). Lemma 5 of TWO_CUTOFFS makes their couplings differ by o(1) up to a level k with K - k = O(log bh); above it both obey z_(m-1) = z_m - b_1 log L_m + O(bh_m^(-1/10+nu)), O(log bh) steps, sum o(1). One chain has one more step, b_1 log L_(K+1). QED

**Estimate (E). OPEN.** Fix one choice K = K(M) as in Theorem 5. For M_1 large and each shell 3^j M_1 <= M < 3^(j+1) M_1 let nu_j be the supremum over M in the shell, over h with |h - beta-bar| <= 2 eps(M), and over the lattice sizes n~ in (M - 4BL, M]/a_K divisible as above, of the negative part of
      96 n~^4 int_b^(b+) [u_b'(n~) - u_b'(2n~)] db',   b = beta_K(M;h), b+ = beta_(K+1)(n~ a_(K+1); beta-bar).       **(E): sum_j nu_j < infinity.**
Sufficient: **u_b(n) >= u_b(2n)** at these (b,n): b large, n between one and a small power (1/10) of 1/a in units of the physical length. In words: the smaller torus does not have the smaller mean plaquette.

**Theorem 6 (E implies boundedness). PROVED relative to the same files.** Under (E), sup over all admitted M in 4B N of D_oo(M;beta-bar) is finite; hence also sup P_oo (all dyadic sizes 2^k R_0 included). With the sign, D_oo(M) <= D_oo(M/L) + O(M^-4) for L dividing M/(4B).
Proof. *Sizes not divisible by L.* r = 4B floor(M/(4BL)), n~ = rL/a_K, rho = 4B floor(r/(8B)), T = rho/a_K. At one coupling, changing one side from a to a' >= a changes Phi by at most (a'-a)/a times 2 Phi(floor(a/2);w) or Phi(a;w) (Phi is convex in a; upper slope e(w) - f w1w2w3).
All boxes met have sides between 2T and C L T, so Phi <= C L^4 X_b(T) (bracket in the proof of Theorem 1, Lemma 1 (ii)). Hence |D_b(n) - D_b(n~)| <= C B L^5 M^-1 X_b(T), and X_b(T) <= D_b(T) <= D_oo(rho;h'') + 1 with |h'' - h| <= eps(rho) (P1).
*Window.* Let eps be replaced by its exponential majorant C e^(-cR); then eps(rho) + 2 eps(M) <= 2 eps(rho). G(M) = sup of D_oo(M;h) over |h - beta-bar| <= 2 eps(M), G*(M) = max of G over sizes <= M.
*Induction.* G(M) <= D_oo(r;beta-bar) + nu_j + C M^-4 + C M^(-1/2)(1 + G*(M/3)) <= (1 + C M^(-1/2)) G*(M/3) + nu_j + C M^(-1/2). The products and sums over shells converge. The start is finite: D_oo is continuous in h (B2). P <= D. QED
**Corollaries. PROVED (same basis).** (a) *Half of (E) is free:* along any chain M_j = L M_(j-1) the sums of E(M_j) are at most D_oo(M_0) + C, because D >= 0. (b) *In summed form it is necessary:* along a chain D_oo is bounded if and only if the partial sums of -E are bounded above; if the box test passes at one size, D_oo(M) = O(e^(-cM)) and E is summable.
(c) With the sign, D_oo decreases along chains to a limit that is 0 (gap) or >= 1/2431 (OBSERVABLE Theorem 3). (d) A weaker bound helps at once: nu_j = O(1) gives P = O(log R), against R^3 now.
(e) Fixed bare coupling b, no TWO_CUTOFFS: beta_N(R) -> infinity, so if u_b'(n) >= u_b'(2n) for all b' >= b and n = R/a_N, then sup_N D_b(R/a_N) <= D_oo(R) + o(1): a bounded box number at strong and weak coupling alike.
*Meaning (MODEL).* E is an integral over one step in log R of the finite-size trace of the stress tensor, i.e. of (energy density - 3 pressure)/T^4 in the thermal reading. Numerical lattice thermodynamics finds it positive at all temperatures for SU(2) and SU(3) (Engels et al., Boyd et al., from memory). The coupling integral itself is standard; [BH] (55) and OBSERVABLE (1.1) use it from b = 0.

**CHECKED (Monte Carlo, statistical errors, not proof), 4D SU(2), check_mc.log.** 96 n^4 x differences:
| n = 2, b = | 1.0 | 1.5 | 1.9 | 2.2 | 2.6 | 3.2 | 4 | 6 | 10 |
|---|---|---|---|---|---|---|---|---|---|
| dD/db | 6.1(3) | 32.7(5) | 91.0(5) | 65.0(5) | 25.3(3) | 15.3(2) | 10.4(2) | 5.8(1) | 3.00(5) |
| dP/db | -0.3(2) | 0.7(2) | 21.8(5) | 26.1(4) | 3.7(2) | 1.9(1) | 1.2(1) | 0.5(1) | 0.27(3) |
n = 4: dD/db = 1(5), 136(9), 183(8), 103(5), 42(3) and dP/db = -3(4), 0(5), 56(6), 39(4), 7(2) at b = 2.0, 2.2, 2.3, 2.4, 2.6. No significant negative value. At b = 10 Theorem 3 predicts dD/db = 22.5/b + 15/(b log b) = 2.90. Coarse integral: P = 24, D = 134 for n = 2 at b = 10 (three photons without the global modes: about 17 and 99).

**Why (E) is not proved.** Attempts: (1) correlation inequalities, convexity in b, reflection positivity: all hold in the 2D Ising model at 1.03 K_c, where the sign fails (dD/dK = -0.20 at n = 64). So the sign cannot come from them; the summable form could. (2) One-direction energies have a sign (section 4), the trace does not.
(3) Bounded specific heat gives |E| <= C n^2 (OBSERVABLE section 3): n is a lattice size, so this is far too weak. (4) Perturbation theory gives E > 0 only while M is small; (E) concerns M -> infinity at coupling of order one, though the bare coupling is as weak as we like. (5) Gibbs variational comparison of b and b+: the cost is extensive.
**Filters.** (E) is weaker than a gap: it holds for photons (E = 0) and at any fixed point (D converges). It must fail in asymptotically free theories whose large-distance coupling runs to zero (SU(2) with adjoint matter at a point with a photon and massless charged fields, MODEL). So a proof must use the pure field content or the uniform Wilson action.
For the patterned action there is no trajectory b -> infinity with D bounded at n = R/a_N (D >= 0.35 n^2), so Theorem 5 has nothing to start from: the convergent trajectory is what the construction supplies, the sign is what it does not.

## 6. Proposition 6: the soft method fails (PROVED from QUOTED facts)

**Nearest-neighbour Ising model on (Z/N)^d, d >= 5: there are K(N) < K_c, K(N) -> K_c, with P -> infinity (P at size T = N/2).** QUOTED: infrared bound chi(k) <= C/k^2 (Froehlich-Simon-Spencer); chi_N >= c N^(d/2) for the torus at K_c - c N^(-d/2) (Liu-Panis-Slade); tree-diagram bound |u_4| <= 2 sum_z prod <s_xi s_z> (Aizenman, Froehlich); u_4 -> 0 implies a Gaussian limit (Newman).
Proof. By continuity choose K(N) with N^2 << chi_N << N^(d/2). X, Y = magnetisations of two opposite slices. E X^2 >= N^(d-2) chi_N, and E(X - Y)^2 <= C N^(d-1) (1/N) sum over odd j of N^2/j^2 <= C N^d, so E(X-Y)^2/E X^2 <= C N^2/chi_N -> 0; the same for X against the mean over all slices.
The normalised fourth cumulant of the total magnetisation is <= 2 chi_N^2/N^d -> 0, so X/sigma -> N(0,1) and (X,Y)/sigma tends to the diagonal law. Read X, Y in m intervals of equal Gaussian mass: the affinity of the joint law with the product of its marginals tends to m^(-1/2). By ../information Theorem 1 (b) and data processing 3h >= log m - o(1), for every m.
Finally P(N/2) >= h(N/2;N^(d-1)) >= h(N;N^(d-1)). QED
All soft hypotheses hold here (one positive coupling, homogeneous, isotropic, reflection positive in all directions). The cause is an almost free global mode. In d = 4 the quartic coupling falls like 1/log N and P ~ (1/4) log log N (MODEL).

## 7. Self-review
- Referee first: Theorem 5 (sign and size of b+ - b; that TWO_CUTOFFS A may be used in the window 2 eps(M) instead of eps(M); its constants "depend on h's window"), then the smoothing step of Theorem 6, then Theorem 3 near the central points. Theorem 5 inherits read-offs 2 and 4 of TWO_CUTOFFS.
- In Theorem 1 the limits f', f are infima over multiples of the sides, so iterated limits agree. Used: T >= 0 for all integer sides, true for the Wilson action [p.266].
- (E) is formulated on the couplings of one schedule S*. "u_b(n) >= u_b(2n) for all large b and all n" implies it and is a clean lattice question; the summable form is what is needed.
- Numerics: one program each, small lattices (n = 2, 4), coupling windows around the crossover; nothing about n -> infinity.
Next, in order: (1) referee Theorems 1, 5, 6; (2) (E) for the box with one short side (time R, space infinite), where E is the thermal trace: is its negative part bounded by the variance of the energy in a slab? (3) (E) in a solvable asymptotically free model: 2D O(N) at N = infinity on the torus, then SU(2) heat-kernel action in 2D (sign known).

## 8. Files
check_boxnumber.py/.log (Lemma 1, Theorem 1, Ising, one-site SU(2), 2D SU(2), Theorem 4; planted wrong statements caught: constants 3 and 7 in place of 16 and 8, slope 1/(4 pi^2), Theorem 4 without pi): python -I check_boxnumber.py, 10 s. check_mc.c/.log (heat bath; planted: acceptance step dropped, u = 0.5764 against 0.6022 at b = 2.3, 8^4;
known value 0.602, from memory). Nothing running, nothing committed.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)
Referee 1: no error in Lemma 1, Theorem 1, the bound of Theorem 2, Theorem 3, Theorem 4, the identity of Theorem 5, Theorem 6 and its corollaries (relative to TWO_CUTOFFS Theorem A, ML1, P1, B2). Corrections:
1. Theorem 5, "Increment": the text bounds the coupling step only up to O(1) per level (p. 196), so "b_1 log L + o(1)" does not follow. Repair (report): constant J and L on the top C log bh levels, one more delay in S*; then b+ - b = b_1 log L (1 + O(J^-2)) + o(1) > 0.
   The identity, (E) and Theorem 6 do not use it; every statement "with the sign" does.
2. FALSE as worded: "8 is the best factor per doubling". For one doubling the best factor is 27 (Theorem 2 is an equality in an exact model); 8 is the long-run rate.
3. "Bounded iff a bounded amount of information": "if" is correct; the converse is false with a prescribed affinity. The sentence on stiffness is MODEL.
4. Credit: both halves of P = (3/2) log b + log log b + O(1) for SU(2) are in Bhattacharjee et al., preprints.org 202611.1282 v4, Prop. 99 (c), p. 227.
5. (E) is open and sufficient; only its summed form along chains is shown necessary.

## Revision 2 (23 Dec 2026, coordinator, after sign/SIGN.md; that file is not refereed yet)
1. A weaker inequality than (E) is enough on the lattice, and equivalent to a bounded P for the ranges used: (E') 6 n^4 int [u_b(n) - u_b(infinity)] db >= -C.
2. Section 5, filters: "free at large distance" excludes (E) along the trajectory of the construction; it does not exclude the sign u_b(n) > u_b(2n) at a fixed lattice.
3. For fixed n the sign u_b(n) > u_b(2n) holds for b >= b_0(n). It is open in the range that matters: b large and n of the order of the physical length.
4. Convention: in b_1 = 11 C_A/(24 pi^2) the Casimir is the one of ../paper/PAPER.md, section 1 (inner product -tr(XY)/d_rho), so C_A = 8 for SU(2) and b_1 = 0.3715. With the common convention C_A = 2 the same number is 11 C_A/(6 pi^2).
5. (After sign/referee1.) Item 1 of this revision: "equivalent" holds up to one halving of the physical size.
