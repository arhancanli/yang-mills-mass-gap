# Finite-volume criterion for clustering of the 4D SU(2) Wilson measure (22 Dec 2026)
Two criteria, both "one finite number < 1 at beta_W implies exponential clustering with constants that do not depend on the volume":
C1 (single link, forest gauge): 3 beta_W < 1.  C2 (star of 8 links, no gauge fixing): 6 c s(c) < 1, c = beta_W/4.
Certified by two programs: C2 at beta_W = 0.3609. Comparison and next change: sections 7 to 9.

## 1. Setting and conventions
Links carry U_e in SU(2), identified with unit quaternions S^3 in R^4, with the Euclidean (chordal) metric, diameter 2.
sigma = normalised Haar measure. Weight of a configuration: exp(beta_W * sum_p Re q_p), each plaquette p counted once, q_p the
unit quaternion of the plaquette holonomy ((beta_W/2) Re Tr = beta_W Re q). beta_W >= 0. d = 4.
For a function f of finitely many links, delta_i(f) = Lipschitz constant in link i, the others fixed.
nu_B (B in R^4) = law on S^3 with density proportional to exp(<B,u>). The law of one link given all others is nu_B with
B = beta_W * (sum of at most 6 unit quaternions), so |B| <= 6 beta_W.
theta(r) = sup { Cov_{nu_B}(f, <e,u>) : |B| <= r, |e| = 1, f 1-Lipschitz }.
Consequence (integrate d/dt along the segment from B to B', which stays in the ball |B| <= r):
  |nu_B f - nu_B' f| <= theta(r) |B - B'| delta(f) whenever |B|, |B'| <= r.                                   (1)

## 2. Lemma A (block comparison and clustering)
Finite link set E, partition into blocks B_1..B_n. mu = probability measure with positive continuous density; P_v = conditional
expectation of the links of B_v given the rest. Assume numbers D_{ji} >= 0 (zero if i,j lie in one block) with, for every Lipschitz f,
  delta_i(P_v f) <= delta_i(f) + sum_{j in B_v} D_{ji} delta_j(f) for i outside B_v,                             (2)
and max_i sum_j D_{ji} <= alpha < 1.
(a) Let mu' have conditional expectations P'_v with |P'_v f - P_v f| <= sum_{j in B_v} rho_j delta_j(f) pointwise. Then
|mu' f - mu f| <= sum_j a_j delta_j(f), with a = (I - D)^{-1} rho = sum_n D^n rho.
Proof. Call a vector a >= 0 valid if this bound holds for all Lipschitz f. a = (2,...,2) is valid (change links one at a time).
If a is valid, then for each v, since mu P_v = mu and mu' P'_v = mu',
  mu' f - mu f = (mu' - mu)(P_v f) + mu'(P'_v f - P_v f).
P_v f does not depend on B_v, so by (2) the vector equal to a off B_v and to (D a)_j + rho_j on B_v is valid. Averages of valid
vectors are valid; averaging over v gives a -> (1 - 1/n) a + (1/n)(D a + rho). Its distance to the fixed point (I-D)^{-1} rho in l^1
shrinks by the factor 1 - (1 - alpha)/n, because column sums of D are <= alpha. Limits of valid vectors are valid. QED
(b) Let f, g be Lipschitz with supports S_f, S_g, and let n0 = least number of steps from a block meeting S_g to a block meeting S_f, a step
joining two blocks with some D_{ji} > 0. With b = max block size,
  |Cov_mu(f,g)| <= 4 b |S_g| ||g||_inf max_i delta_i(f) alpha^{n0} / (1 - alpha).                                (3)
Proof. For eps > 0 let g~ = g + ||g||_inf + eps > 0 and mu' = g~ mu / mu(g~). Then Cov_mu(f,g) = mu(g~)(mu' f - mu f) and
mu(g~) <= 2||g||_inf + eps. P'_v = P_v unless B_v meets S_g; at most |S_g| blocks do, and there rho_j = 2 is allowed, so |rho|_1 <= 2b|S_g|.
On S_f only the terms D^n rho with n >= n0 are nonzero, and |D^n rho|_1 <= alpha^n |rho|_1. Let eps -> 0. QED
The bound (3) contains no volume. The same argument with mu, mu' two boundary conditions gives a unique infinite-volume limit.

## 3. Lemma B (sharp quarter): theta(5/2) = 1/4
(The statement and this route are from the Zenodo 24117469 archive; the text below is a self-contained proof.)
Step 1. Let u be smooth on S^3 with mean zero, u = sum_{k>=1} u_k (degree-k harmonics), Q(u) = sum ||u_k||^2 / k in L^2(sigma). If g is
1-Lipschitz then |int g u dsigma| <= (1/2) sqrt(Q(u)). Proof: extend g to a 1-Lipschitz function on R^4 (McShane). v = sum r^k u_k / k is
harmonic in the unit ball with normal derivative u. With surface measure (total 2 pi^2) and ball volume pi^2/2, Green's identity and
Cauchy-Schwarz give 2 pi^2 |int g u dsigma| = |int_ball grad g . grad v| <= sqrt(pi^2/2) sqrt(2 pi^2 Q(u)) = pi^2 sqrt(Q(u)). QED
Step 2. Cov_{nu_B}(f,<e,u>) = int f u_e dsigma, u_e = rho (<e,x> - mean), rho = d nu_B / d sigma. Let kappa = |B|, z = B/kappa. In the
characters U_n: rho = sum_{n>=0} d_n U_n(<z,x>), d_n = (n+1) I_{n+1}(kappa)/I_1(kappa). u_e is the derivative of rho in B along e. Along z it is
sum d_n' U_n; along a unit x2 orthogonal to z it is (1/kappa) sum d_n U_n'(<z,x>) x2, and ||U_n' x2||^2 = n(n+2)/3 (one third of the
Dirichlet form of U_n). The two parts are orthogonal by parity in x2. Hence for e = cos(phi) z + sin(phi) x2:
  Q(u_e) = cos^2(phi) Q_z + sin^2(phi) Q_x,  Q_z = sum_{n>=1} (d_n')^2 / n,  Q_x = (1/(3 kappa^2)) sum_{n>=1} (n+2) d_n^2.
Step 3. Q_z <= 1/4 and Q_x <= 1/4 for 0 < kappa <= 5/2 (both equal 1/4 in the limit kappa = 0). Computer-assisted, section 6. So theta(5/2) <= 1/4,
and B = 0, f = <e,x> gives exactly 1/4. QED

## 4. Criterion C1 (single link, forest gauge)
Theorem 1. If beta_W < 1/3 then on every finite box of Z^4 with free boundary, all gauge-invariant Lipschitz f, g satisfy (3) with b = 1,
alpha = 3 beta_W, after gauge fixing (S_g, n0 counted on the links that remain).
Proof. Forest: at site x take the link in direction s(x), s = [0,0,2,3,3,1,2,1,1,2,1,3,3,2,0,0] indexed by x0+2x1+4x2+8x3 with x mod 2 (table from the
same archive). These links form straight lines, so no cycles in a box, and every plaquette contains exactly one of them (checked by both
programs). A gauge transformation along a forest sets them to 1 and preserves Haar measure, so gauge-invariant expectations do not change.
A remaining link has 6 plaquettes with 2 other remaining links each: 12 partners. Moving a partner by eta moves B by at most beta_W eta, so by (1)
D_{ji} = beta_W theta(6 beta_W) = beta_W/4 (6 beta_W <= 5/2). Column sums <= 12 beta_W/4 = 3 beta_W. Lemma A. QED
(On a torus the lines close up, so C1 is stated for free boxes only. Without gauge fixing: 18 partners, any boundary, beta_W < 2/9.)

## 5. Criterion C2 (star blocks, no gauge fixing)
Theorem 2. Put c = beta_W/4, suppose 6 beta_W <= 5/2 and 6c < 1, and let s(c) = sum of the entries of (I - c A_7)^{-1} e_b, where A_7 is the
7 x 7 matrix below. If alpha = 6 c s(c) < 1, then (3) holds with b = 8 for all Lipschitz f, g (gauge-invariant or not), for
(i) any finite union of full stars of even sites with any fixed configuration outside, (ii) any finite box with free boundary, (iii) any torus with
even sides L >= 4.
Proof. Even site = even coordinate sum. The star of an even v is its 8 links; each link has exactly one even endpoint, so stars partition the links.
Let X_s be the link variable from v in signed direction s. A plaquette at v spans two directions s, t with t != +-s (24 pairs); its
opposite corner w = v+s+t is even, its other two links lie in the star of w, and Re q = <h_st, X_s^{-1} X_t> with h_st the product of those two links.
So the star law given the outside is proportional to exp(beta_W sum_{24 pairs} <h_st, X_s^{-1} X_t>).
Take an outside link i in star w. It lies in 6 plaquettes with 6 different opposite corners v (L >= 4), and in the star of each such v it enters one
h_ab only. Moving it by eta moves h_ab by at most eta. The star law is invariant under X_s -> g X_s, so X_a is Haar-distributed before and
after. Condition on X_a = x: the other seven spins form a finite system in which the law of X_t given the rest is nu_B, |B| <= 6 beta_W, and moving a
neighbour by zeta moves B by at most beta_W zeta. By (1) it satisfies (2) with D = c A_7, A_7 = adjacency (t != +-s) on the seven directions
other than a, column sums <= 6c < 1. Changing h_ab changes only the kernel of X_b, with rho = c eta e_b. Lemma A(a), then integration over x,
gives a change of at most eta c sum_t ((I - cA_7)^{-1} e_b)_t delta_t(f). So (2) holds for the star of v with D_{ti} = c ((I - cA_7)^{-1}e_b)_t.
Sum over t and over the six stars: column sum 6 c s(c). In cases (i), (ii) some links or plaquettes are missing or frozen; this only
removes nonnegative entries. Lemma A(b) with b = 8. QED
By symmetry s = x_b + x_a' + x_b' + 4z with  x_b = 1+c(x_a'+4z), x_a' = c(x_b+x_b'+4z), x_b' = c(x_a'+4z), z = c(x_b+x_a'+x_b'+2z)
(a', b' opposite to a, b).
Time separation t between supports forces n0 >= t - 2, so the decay rate is at least -log(alpha) per lattice unit.

Gauge treatment and the boundary supremum: C2 fixes no gauge. Global left invariance of the star law replaces it (X_a is Haar whatever the boundary is).
The boundary enters only through |B| <= 6 beta_W, so the supremum over boundary conditions is replaced by the supremum over kappa in the
compact interval [0, 6 beta_W] in Lemma B: finite and computable. This is an upper bound for the true supremum, not its value.

## 6. Computation (two programs, different methods)
A, prog_a.py: python-flint balls, 160 bits, variable y = kappa^2/4 in [0, 25/16]. Order-3 Taylor cells with ball remainder on 60 cells for y >= 1/32;
exact order of vanishing plus Taylor at 0 on [0,1/32]; explicit tail for n > 24. Lattice data read off a 4^4 torus. s(c) by ball linear solve.
B, prog_b.py: Python fractions only. Exact power series to degree 100 in kappa of
 F_z = I_1^4 (1 - 4Q_z) and F_x = 12 kappa^2 I_1^2 (1/4 - Q_x); leading terms kappa^6/128 and kappa^8/2304, no negative coefficient up to degree
100; coefficients beyond 100 bounded by a majorant at kappa = 5 (tail after division by the leading power: 1.6e-18 and 4.6e-25); interval
subdivision in kappa^2. Lattice data from parity rules on Z^4. s(c) by exact elimination.
Results, the same in both:
 - Q_z, Q_x <= 1/4 on kappa <= 5/2: proved.
 - C2 at beta_W = 0.3609: alpha = 472154643/472205357 = 0.99989260... < 1 (A: 0.999892601811377 +- 2.61e-16). 6 beta_W = 2.1654 <= 5/2. Passes.
   0.3609 is the largest multiple of 10^-4 that passes; the root is near 0.36092.
 - C2 at beta_W = 9/25: s = 5450/2957, alpha = 0.995265.   C1 at beta_W = 0.3333: passes.
 - Planted wrong cases, all rejected by both: constant 0.249 instead of 1/4; C1 at 0.34; C2 at 0.362; forest table with one entry changed.
At 0.3609 the proved decay rate is only -log(alpha) = 1.07e-4 per lattice unit.

Re-run (about 2 s), from lattice-gap/code:
  export DEVELOPER_DIR=/Library/Developer/CommandLineTools; P=python3
  $P -I prog_a.py ../out/a.json; $P -I prog_b.py ../out/b.json; $P -I compare.py ../out/a.json ../out/b.json
Expected last line: RESULT AGREE star beta_W = 0.3609. Hashes: out/sha256.txt.

## 7. What it would take to beat the best number
- To pass 0.3626 (best SU(2) number we have seen quoted, source not opened) C2 needs a star response constant M below 1.8365 at beta_W = 0.363. The bound used
  here is s(c) = 1.8563. A true reduction of 1.1 percent is enough. At beta_W = 0.40 it must be below 1.6667 against s = 2.0370.
- Larger blocks with the same linear bound: numerics in the 24117469 archive (not proved, not re-run by us) put the ceiling near 0.366 for plaquette blocks and
  0.369 for larger shapes. So block size alone gains about 2 percent. The loss is in the coupling estimate.
- Brute force on one star: the boundary is 24 independent unit quaternions (72 dimensions), 48 after removing the gauge freedom at the 8 outer
  ends. Branch and bound over 48 dimensions is out of reach; the supremum must be bounded analytically.

## 8. Next change (MODEL: hand argument, not refereed, no number claimed)
Define M(beta_W) as the least M with |Cov_nu(f,L)| <= theta sum_t r_t delta_t(f), sum r_t <= M, for L = <Delta, X_a^{-1}X_b>, |Delta| = 1, every
boundary h. The pinning bound gives M <= s(c) = 1 + 5c + ... The claim is M = 1 + O(beta_W^2). Sketch: split the response half through b, half through a,
  Cov(f,L) = (1/2) E Cov_b(f,L) + (1/2) E Cov_a(f,L) + (1/2) Cov(f, P_b L) + (1/2) Cov(f, P_a L).
P_b L = const + c <X_a, S_b Delta-bar> + remainder, S_b = sum over t adjacent to b, t != a, of X_t h_tb. This is again linear in X_a, so it adds to the a-move as a vector:
cost (1/2) theta E|X_b + c S_b|, and E<X_b,S_b> = O(c). If the O(beta_W^2) terms were free the criterion 6c = 1 would be beta_W = 2/3; they are not. Hand estimates
give a root near 0.40 without the remainder and 0.365 to 0.38 with crude remainder bounds. Still to prove: (i) the largest standard deviation of a 1-Lipschitz
function under nu_B; (ii) second and sixth moments of S_b, uniform in h; (iii) the second-level pairs. Then solve 6 c M < 1 in both programs.

## 9. Comparison
C1 gives 1/3, the same as the archive's Theorem A. C2 is the archive's star method with its unproved footnote root (about 0.3609) made exact; it is above their
stated 0.36 only in the fourth digit. It is not a new method, and it is below the 0.3626 seen in a search snippet. No record is claimed.
Status: both programs agree and the proof above is complete as written; not yet read by a referee. Nothing here concerns the continuum or large beta_W.
