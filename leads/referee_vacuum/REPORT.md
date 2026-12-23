# Adversary report: lower bounds on c* = min over A of sup lambda_max(S) (Lemma T of response/RESPONSE.md)

23 Dec 2026. One internal referee (an AI agent). NOT REFEREED. Marks: PROVED = full argument here. CHECKED = floating point, scripts in this folder. MODEL = rests on standard physics expectations, not on a theorem. QUOTED = from memory, not reread.
I did not read vacuum-field/.

Setting: H = -Laplacian/2 + U on a compact manifold; nu = psi_0^2; L = H - E_0 on L^2(nu); g = L^(-1)(v - <v>).
- An admissible field is any C^1 field A with (1/2) div_nu A = g, and S is the symmetric part of DA.
- c*_+ = inf_A sup_x lambda_max(S) bounds how fast levels can fall: -dE_k/ds <= 2 c*_+ E_k.
- c*_- = inf_A sup_x (-lambda_min(S)) bounds how fast they can rise.

## 0. Verdict

1. **The pointwise certificate cannot give -d log m/db < 4.04 for SU(2): its constant is too big.**
   - *The bound (Proposition 0, PROVED, one line from Lemma T):* c*_+ >= sup_k (-dE_k/ds)/(2E_k), over EVERY eigenfunction of L in L^2(nu). The same A bounds all levels at once. So no choice of A, and no pointwise restriction of S, can do better than the fastest-falling level.
   - *Which levels are fastest (MODEL):* L^2(nu) on SU(2)^links contains gauge-invariant states with electric flux winding the torus (torelons, E = sigma L), and gauge-variant states with static charges (E = sigma R + const). At weak coupling on boxes much larger than the correlation length, these fall at -d log E/db = 2 C_0 (1 + O(1/b)) = 5.38, because sigma is proportional to m^2.
   - *So:* the certificate at best gives -d log m/db <= 2 c*_+ >= 5.38 > (3/2) C_0 = 4.0376. The bar sits strictly between the mass flow C_0 and the string-tension flow 2 C_0.
   - *Why there is no escape:* the inequality holds for every eigenfunction whatever A is, and centre-charged gauge-invariant functions have the same pointwise structure (horizontal gradients) as neutral ones. So restricting S to directions orthogonal to the gauge orbits removes the static charges but not the torelons.
   - *This is specific to comparing couplings on a fixed lattice.* Under a block step all physical energies halve together, torelons included. So a chain like Theorem K of RESPONSE does not suffer from it.
2. **Rare fields can make c* arbitrarily large while every level's flow is exactly zero (PROVED, CHECKED).** The mechanism is a bottleneck of nu that carries flux.
   - *Example:* a symmetric double well with v odd under the symmetry. All flows vanish identically, while c* >= |Phi|/(delta nu_barrier) grows like e^(about 5.5 beta^(1/2)): 61, 978, 7.5e4, 4.1e7, 3.5e11 at beta = 2, 4, 8, 16, 32.
   - *Bottlenecks need near-degenerate vacua.* In one dimension this is PROVED: nu has no local maximum where U > E_0, so a metastable classical pocket above E_0 leaves no pocket in nu (CHECKED).
   - *SU(2):* the only bottlenecks I know at weak coupling in finite volume are the centre images, and they carry zero flux for every centre-invariant v (Proposition 3, PROVED). So SU(2) is not killed this way.
3. **Rare fields without a bottleneck cost only an intensive amount.**
   - *Exact identity (Proposition 1, PROVED):* at every critical point x_c of nu, tr S(x_c) = 2 g(x_c) for every admissible A.
   - *One SU(2) plaquette (Proposition 4, PROVED):* the optimal A is unique, and c* is computed exactly (CHECKED, b = 0.5 to 36).
     - c*_+ = 2g(pi)/3 to within 1.4 per cent, where pi is the plaquette at -1. It equals about 1.23 b^(-1/2), while all levels rise.
     - c*_- / (true largest relative rise) = 1.12 to 1.38 for b >= 2. The pointwise certificate is nearly sharp here.
   - *One rotor (1D):* the same ratio grows like beta^(1/2) (1.9, 2.9, 4.3, 10.6 at beta = 1, 4, 16, 64). So the ratio depends on dimension.
4. **Volume.** Products give no growth (Proposition 5, PROVED). For interacting systems I have no lower bound that grows with the volume. The torelon bound is uniform in the volume (about C_0), not growing.
5. **What survives (question 2).**
   - The double well kills every norm that does not use the eigenfunctions: the L^1(nu) norm of lambda_max(S)_+ also grows like 1/E_1 there (CHECKED).
   - The torelon kills every form in which one constant bounds the Rayleigh quotient of S for all functions.
   - The weakest form killed by neither is the spectrally restricted certificate: inf_A sup over f in V_s of int nu <grad f, S grad f> / int nu |grad f|^2. Here V_s is the gauge-invariant, zero-flux spectral subspace below a cut Lambda, taken below the first flux-tube level, about sigma L. On eigenfunctions it is exact, by Lemma T. But it is no longer pointwise: to use it one must know V_s, that is, the low spectrum.

## 1. Proposition 0 (any A bounds every level). PROVED

For every admissible A and every eigenfunction r_k: -dE_k/ds = E_nu <grad r_k, S grad r_k> <= sup lambda_max(S) E_nu |grad r_k|^2 = 2 sup lambda_max(S) E_k. Hence c*_+ >= sup_k (-dE_k/ds)/(2E_k), and c*_- >= sup_k (dE_k/ds)/(2E_k). The set of k is all eigenfunctions in L^2(nu), with no restriction by symmetry: A does not choose the states.

**The MODEL step.** The Hamiltonian lattice SU(2) theory on a spatial torus of side L is confining at every coupling, with string tension sigma(b) in lattice units and asymptotic scaling sigma proportional to m^2 proportional to e^(-2 C_0 b). Then:
- the lowest state with one unit of winding electric flux (gauge invariant, built on Polyakov loops) has E = sigma L - pi/(3L) + ... (Luescher term);
- a state with static charges at distance R has E = sigma R + (self-energies of order 1/b).

So -d log E/db is 2 C_0 + O(1/b) once L, R >> 1/m.
- *Parametrization.* If the kinetic coefficient depends on b, as in Kogut-Susskind, rescale H, which shifts every relative flow by the same d log(g^2)/db = -1/b. The comparison does not change, because the certificate and the bar are both bounds on relative flows of the same levels.
- *Not used, for orientation only (QUOTED from memory):* Euclidean data give a sqrt(sigma) falling by a factor about 2 between b = 2.4 and 2.6, that is, -d log sigma/db near 7 in the crossover.

**Why the restriction to sectors fails.**
- If A is averaged over the gauge group (allowed: lambda_max is convex), S becomes gauge-covariant. Its restriction to the horizontal directions then removes static charges from the bound (their gradients are partly vertical).
- But centre-charged gauge-invariant functions, such as tr(Polyakov loop) times anything, are ordinary functions with horizontal gradients, and no pointwise condition sees their centre charge.
- The zero-flux sector alone still contains pairs of opposite torelons (energy 2 sigma L). These mix with the multi-glueball continuum, so their eigenstate flows are averages: MODEL, weaker. The flux sector e != 0 has a clean lowest state.

## 2. Bottlenecks: the flux identity and the 1D bound

**Flux identity. PROVED.** For any open Omega with smooth boundary: integral over d Omega of nu A.n = 2 integral over Omega of nu g. (Divergence theorem applied to div(nu A) = 2 nu g.) If nu is tiny on d Omega and the right side is not, then A is huge somewhere on d Omega.

**Proposition 2 (1D bound). PROVED.** On the circle every admissible field is A = (2G + c)/nu, with G(x) = integral from 0 to x of nu g and c free (the circulation); S = A'.
- Let b be a point, delta > 0, nu_b = nu(b), nu_delta = min(nu(b - delta), nu(b + delta)), eps = integral from b - delta to b + delta of nu |g|, and q = 2G + c.
- If q(b) >= 0: delta sup A' >= A(b) - A(b - delta) >= q(b)(1/nu_b - 1/nu_delta) - 2 eps/nu_delta. If q(b) <= 0, use the interval on the right.
- For two points b_1, b_2, max |q(b_i)| >= |Phi| with Phi = integral from b_1 to b_2 of nu g, whatever c is.
- Hence c*_+ >= min over i of [ |Phi| (1/nu_(b_i) - 1/nu_delta,i) - 2 eps_i/nu_delta,i ]/delta. The same holds for c*_-.

**Example (CHECKED, rotor1d.py).** U = (beta/2)(1 - cos 2x), v = cos x, odd under x -> x + pi; barriers at pi/2 and 3 pi/2; delta = 0.3.

| beta | E_1 - E_0 | c*_+ = c*_- (exact) | bound of Prop. 2 | largest \|dE_k/ds\| over 12 levels |
|---|---|---|---|---|
| 2 | 0.172 | 60.7 | 27.1 | 1e-12 |
| 4 | 0.0616 | 978 | 653 | 6e-16 |
| 8 | 0.0107 | 7.47e4 | 5.65e4 | 9e-16 |
| 16 | 6.8e-4 | 4.14e7 | 2.90e7 | 4e-11 |
| 32 | 1.1e-5 | 3.54e11 | 1.95e11 | 3e-10 |

The flows vanish by symmetry: under T: x -> x + pi, v is odd and every eigenstate is even or odd, so <k|v|k> = 0 for all k (PROVED). Lemma T itself is checked to 4e-11 relative to 2 E sup|S|.
- L^1(nu) of A'_+ is 11.9, 57, 550, 1.35e4 and 1.28e6. So the L^1 norm is killed too: g itself is of order <0|v|1>/E_1 in the wells.
- Along the path the flows do grow (the splitting under a tilt is (Delta^2 + s^2)^(1/2)), but only at second order.

**Proposition 3 (no pockets in nu above E_0; 1D). PROVED.** psi_0'' = 2(U - E_0) psi_0 > 0 where U > E_0, so psi_0 has no interior local maximum there. Every local maximum of nu lies in {U <= E_0}.
- So a bottleneck needs two classically allowed components at energy E_0, which means a near-degenerate vacuum.
- CHECKED: U = beta[(1 - cos x) + (1/2)(1 - cos 2x)] has a local minimum at pi (bottom 2 beta, barrier 2.25 beta). nu has only one local minimum, at pi, for beta = 4, 8, 16. c* stays of order one: c*_+ = 1.78, 1.22, 0.85.
- In several dimensions the same holds at leading WKB order (Agmon distance from the well has no local minimum): MODEL.

**Centre images (part of Proposition 3). PROVED.** Let Z be a group of isometries of configuration space preserving nu and v (for SU(2): multiplication of all links crossing one hyperplane by -1). Then g is Z-invariant. If Omega and its images z Omega are disjoint and cover the space up to measure zero, then integral over Omega of nu g = (1/|Z|) integral of nu g = 0. So no flux crosses the boundary of a fundamental domain, and Proposition 2 has nothing to work with. Local Wilson-loop perturbations are centre invariant.

## 3. Critical points and one SU(2) plaquette

**Proposition 1. PROVED.** If grad nu(x_c) = 0, then div_nu A = div A - grad W . A = div A at x_c. So tr S(x_c) = 2 g(x_c) for every admissible A. Hence c*_+ >= 2 g(x_c)/n and c*_- >= -2 g(x_c)/n (n = dimension), at every critical point of nu, the most likely field included.

**Proposition 4 (one plaquette is exactly solvable). PROVED.**
- *Setup:* configuration space SU(2) = S^3, U = b(1 - cos theta), v = 1 - cos theta.
- *Reduction:* nu, U and v are invariant under conjugation by SO(3). Averaging an admissible A over SO(3) keeps it admissible and does not raise sup lambda_max(S), because lambda_max is convex. The only SO(3)-invariant fields are A = a(theta) d/dtheta.
- *Uniqueness:* the constraint gives m a = 2G with m = nu sin^2 theta and G = integral of m g; regularity at the poles fixes the constant. So the invariant optimal A is unique.
- *Eigenvalues of S:* a' (radial) and a cot(theta) (twice, the shape operator of a geodesic sphere). At the poles S = (2g/3) times the identity, by Proposition 1.

CHECKED (plaquette.py; finite differences with 1600 points, levels for l = 0..5, 6 each):

| b | E_1 - E_0 | c*_+ | largest relative fall | c*_- | largest relative rise q_- | c*_-/q_- | 2g(pi) |
|---|---|---|---|---|---|---|---|
| 0.5 | 1.52 | 0.538 | 0 | 0.344 | 0.0714 | 4.82 | 1.59 |
| 2 | 1.79 | 0.583 | 0 | 0.148 | 0.123 | 1.21 | 1.73 |
| 4 | 2.25 | 0.504 | 0 | 0.0857 | 0.0768 | 1.12 | 1.49 |
| 9 | 3.19 | 0.379 | 0 | 0.0427 | 0.0347 | 1.23 | 1.12 |
| 16 | 4.17 | 0.298 | 0 | 0.0254 | 0.0203 | 1.25 | 0.884 |
| 36 | 6.15 | 0.208 | 0 | 0.0119 | 0.0086 | 1.38 | 0.616 |

- c*_+ / (2g(pi)/3) = 1.011 to 1.014. So the rare field (plaquette at -1) sets c*_+. Its size is about 1.23 b^(-1/2), while every level rises with b; harmless.
- The constraint is checked to 9e-4, and tr S = 2g at the poles to 5e-3 (the first grid point is 0.01 from the pole).
- c*_- is attained at theta = 1.8 to 2.7, in the far tail, not at the most likely field.
- For one rotor on the circle (U = beta(1 - cos x), rotor1d.py) the same ratio c*_-/q_- is 1.85, 2.9, 4.3 and 10.6 at beta = 1, 4, 16, 64, growing like beta^(1/2). There c*_+ = 2g(pi) exactly (3.75, 1.94, 0.985, 0.496). In 1D the rare field is a cut point; on S^3 it is a point of codimension 3, around which the flux can turn.

## 4. Volume

**Proposition 5. PROVED.** If nu, U and v split over independent blocks, then A = sum of the blocks' fields is admissible, S is block diagonal, and c* <= max over blocks of c*. No growth with the number of blocks.

Interacting systems: OPEN. Proposition 1 gives intensive lower bounds. The torelon bound of section 1 is about C_0 at every large volume (MODEL), so it does not grow either. I found no mechanism for growth with the volume that does not go through a bottleneck, which by Proposition 3 means near-degeneracy. In SU(2) the only ones known are centre images, which carry no flux.

## 5. Answers to the three questions

1. *A field near which every A has large lambda_max(S).*
   - Yes, near a bottleneck that carries flux: the barrier between two vacua. The bound grows like the inverse of nu at the barrier, exponential in beta^(1/2) in the rotor.
   - Without a bottleneck, rare fields cost 2g(x_c)/n (Proposition 1), which is intensive and decays like b^(-1/2) for a plaquette at -1.
   - In SU(2), centre images carry no flux. Strings of centre vortices and lattice dislocations were not computed. By Proposition 3 they give no bottleneck unless they are near-degenerate with the vacuum (MODEL).
2. *Growth while the flows stay bounded.*
   - Yes in the double well: the flows are exactly zero and c* is unbounded. Also in the 1D rotor: the flows are of order 1/beta, and c* is of order beta^(-1/2).
   - For SU(2) the decisive kill is different: the certificate must cover torelons and static charges. So 2c* >= 2 C_0 = 5.38 > 4.04 at weak coupling and large volume (Proposition 0 plus MODEL).
   - The weakest form not killed is the spectrally restricted certificate (section 0, item 5).
3. *Evidence that c* stays bounded.* One SU(2) plaquette: c*_- exceeds the true largest relative rise by 12 to 38 per cent for b from 2 to 36, and c*_+ is about 1.23 b^(-1/2). Bounded, and nearly sharp. That is the smallest non-trivial case; two plaquettes and rotor rings were not computed. (Without scipy there is no LP solver here; a higher-dimensional c* needs one.)

## 6. Self-review

- Proposition 0 is airtight. The kill rests on the MODEL that torelon and static-charge levels exist in L^2(nu) with flow 2 C_0. That is standard confinement plus asymptotic scaling, not a theorem. If SU(2) did not confine, the gap question would be different anyway.
- The 1D numbers need psi_0 to be accurate where it is tiny. I kept only cases with nu_min/nu_max >= 1e-27 (single well) or 1e-17 (pocket), after a beta = 64 pocket run gave nonsense at nu_min near 1e-36. A first version of the periodic integrator dropped the last interval and gave Lemma T errors of a few per cent; after the fix they are below 3e-5 in every case (4e-11 in the double well).
- In the plaquette the claim that the invariant field is optimal relies on the averaging argument, and the field is unique only among invariant fields. Both are elementary, but I did not write out regularity at the poles beyond the integration constant.
- I did not check Lemma T's proof again; it was refereed earlier (per the request).

## Files

- rotor1d.py and rotor1d.log: the single well, double well and pocket. Exact c* via the circulation; the Prop. 2 bound; Lemma T for 12 levels.
- plaquette.py and plaquette.log: one SU(2) plaquette, with exact c* and levels l = 0..5.

Together under 50 s and 130 MB. Nothing running, nothing committed.
