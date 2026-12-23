# Referee report: the coarse-variable split P = Dc + F (adversary role)

23 Dec 2026. NOT REFEREED. Marks: PROVED = complete proof here; CHECKED = floating point, script named;
MODEL = argument or estimate, not a proof; GUESSED = expectation only.
Written from the statement in the request alone. The lanes coarse/, coarse-mc/ and coarse-weak/ were not read.

## 0. Verdict

1. **"F is small at every coupling once l is a small fraction of L" is false.** Suppose every coarse variable is
   built from contractible loops, as gauge-invariant block variables are. Then, for every block size l
   (including l = 1, i.e. every plaquette of the slice) and every binning,

       F >= -log p0,   p0 = Z_{e=0}/Z = (1/8) sum_{z in Z2^3} Z_z(L;(2L)^3) / Z(L;(2L)^3)      (Theorem 4, PROVED)

   Here p0 is the weight of zero 't Hooft electric flux, and Z_z is the torus with the centre twist z in the
   time direction. Equivalently Dc <= P + log p0: the coarse test cannot see the electric-flux part of P.
   - In a small physical box the flux sectors become degenerate, p0 -> 1/8, and F >= log 8 - o(1) (MODEL for
     the limit).
   - The toy model checks this exactly: in Z2 gauge theory in 2+1 dimensions, with all plaquettes as the coarse
     variable, F -> log 4 at weak coupling, and F is within 3% of the Renyi-2 entropy of the flux distribution
     at every coupling tested (CHECKED, z2_gauge.py).
   - The toron (flat-connection) modes are also invisible to contractible loops. So at fixed L, F should grow
     like the global-mode part of BOXNUMBER Theorem 3, (3/2) log b + log log b, without bound as b -> infinity
     (MODEL).
   - At the scale where P crosses 0.058, a rough string-picture estimate puts the flux sectors at about half to
     two thirds of P (MODEL, section 6). That size matters for the test.
2. **Not a counterexample: Gaussian fine structure.** For a free scalar, with linear block averages as the coarse
   variable, F -> 0 like K^-3 (K = L/l), uniformly in the cutoff (CHECKED, free_field.py).
   - At mL = 6, where P is 0.049, F/P is 4.4% at K = 4 and 1.3% at K = 6.
   - Composite (even) coarse variables do not fall: F >= -log p_even, which is about 40-50% of P at every
     cutoff (PROVED bound, CHECKED numbers).
3. **"Dc < 0.058" is strictly weaker than the old test.** P < 0.058 implies it, since Dc <= P. It gives back only
   P < 0.058 + F. With contractible variables, F contains the flux weight, which is the confinement-type
   quantity itself (it is a ratio of twisted partition functions).
   - Repair: resolve the flux sectors (use cells 1_u P_e, legal by section 1) or add the winding Wilson lines of
     the slice to u. Either removes the obstruction of Theorem 4. Whether anything else stays in F is open
     (GUESSED: nothing of symmetry origin).
   - Accuracy: Dc is a sum of M per-mode terms. Systematic errors add over the M block variables. In the Gaussian
     case the sampling error is about sqrt(M/N) for N independent slice pairs (CHECKED, stats_dc.py), so
     +-0.01 needs N of about 10^4 M.
4. **First wrong sentence:** "Hope: F is small at every coupling once l is a small fraction of L." Everything
   before it is right, with two precisions:
   - the cells must have positive measure (bin the block variables), or one passes to the limit of finer bins,
     which exists (Lemma 2);
   - for gauge-variant block variables, "the law of the block variables" means the law after the time-link
     (gauge) average, so it depends on the gauge.

## 1. Set-up and what is right in the statement (PROVED)

- k = T^L Pi on L^2 of the slice links, with Pi the Gauss projection. Then k >= 0, and k has a smooth, pointwise
  positive kernel (Wilson weights are positive, and Pi is a Haar average). Tr k = Z(L), and
  ||k||_2^2 = Tr k^2 = Z(2L). So e^(P/2) = Tr k/||k||_2: the identity in the statement is right.
  P = -log sum_n p_n^2 is the Renyi-2 entropy of the thermal state k/Tr k, as BOXNUMBER section 1 says.
- Let {E_u} be any orthogonal resolution of the identity: indicators of cells of positive measure, or products
  of such indicators with projections that commute with them. Put k_uu = E_u k E_u >= 0. Then:
  - Tr k = sum_u Tr k_uu;
  - ||k||_2^2 >= sum_u ||k_uu||_2^2;
  - ||A||_2 <= Tr A for A >= 0.

  So Dc <= P <= Dc + 2 log sup_u r_u, with r_u = Tr k_uu/||k_uu||_2 and 2 log r_u = H_2(k_uu/Tr k_uu), the
  "impurity of the fine field". The statement is right on all of this.
- **Dc sees only a two-slice law.** For cells of the field configuration,

      ||k_uu||_2^2 = Z(2L) q(u,u),   e^(Dc/2) = sum_u sqrt(q(u,u)),

  where q is the joint law of the coarse variable on slices 0 and L of the time-2L torus. Only the diagonal
  q(u,u) enters. For gauge-variant u, q is the law after the time-link average.

**Lemma 2 (refinement). PROVED.** If a cell u splits into u1 and u2, then ||k_uu||_2 <= ||k_11||_2 + ||k_22||_2.
So Dc can only grow, and F can only fall, when cells are refined.
*Proof.* Write k_12 = k_11^(1/2) C k_22^(1/2) with ||C|| <= 1 (positivity of the 2x2 block operator). Hoelder
gives ||k_12||_2^2 <= ||k_11||_2 ||k_22||_2. Hence
||k_uu||_2^2 = ||k_11||^2 + ||k_22||^2 + 2||k_12||^2 <= (||k_11|| + ||k_22||)^2. QED.
- The same holds, without the cross term, for splitting by projections that commute with k_uu.
- So the limit of finer and finer bins of continuous block averages exists as a supremum.
- The finest partition of all, the field itself, gives Dc = P.

**Lemma 3 (exact form of F). PROVED.** Let pi(u) = Tr k_uu/Tr k, the law of u on one slice of the time-L torus.
Then F := P - Dc = -2 log E_pi[r_u^-1] = -2 log E_pi[exp(-P_u/2)], with P_u = H_2 of the fibre state.
So F is small if and only if the fibre box numbers P_u are small for pi-typical u. This is a box test for the
fine field in an ensemble where the coarse field is pinned. It is not obviously easier.
*Proof.* sum_u ||k_uu||_2 = sum_u Tr k_uu / r_u. QED. CHECKED to 1e-15 on 300 random cases (check_algebra.py).

## 2. The obstruction (PROVED)

**Theorem 4 (invisible sectors).** Assume:
- G is a finite group of measure-preserving maps of the slice configuration space;
- G commutes with k;
- k has a pointwise non-negative kernel and is compact;
- every coarse cell is G-invariant.

Let P_G = |G|^-1 sum_g g and p0 = Tr(k P_G)/Tr k. Then

    Dc <= P + log p0,   i.e.   F >= -log p0.

*Proof.* Fix a cell C and let A = 1_C k 1_C. Then A >= 0, A commutes with G (C is invariant), and A has a
non-negative kernel.
1. Since <|psi|, A|psi|> >= |<psi, A psi>|, the top eigenvalue lambda of A has an eigenvector psi >= 0.
2. phi = P_G psi is >= 0 and non-zero, and A phi = lambda phi. So lambda is attained on the invariant subspace,
   and Tr(A P_G) >= lambda.
3. Hence ||A||_2^2 <= lambda Tr A <= Tr A Tr(A P_G).
4. Sum over cells with Cauchy–Schwarz:
   sum_C ||A_C||_2 <= (sum_C Tr A_C)^(1/2) (sum_C Tr(A_C P_G))^(1/2) = (Tr k Tr(k P_G))^(1/2),
   using that 1_C commutes with P_G.
5. Divide by ||k||_2 and square. QED.

CHECKED on 300 random positive kernels (check_algebra.py), with minimum margin 0.038. Neither hypothesis can be
dropped:
- with the finest cells, which are not invariant, the bound fails in 300 of 300 cases;
- with signed kernels and invariant cells, it fails in 246 of 300.

**Application to SU(2) (PROVED, given the standard set-up).**
- Take G = Z2^3, where Omega_z multiplies the links crossing a fixed plane x_i = c by z_i.
- Omega_z is Haar-preserving. It commutes with T (every plaquette, spatial or temporal, is contractible) and
  with Pi (the centre commutes with every gauge transformation).
- Omega_z is not in Pi: it is not a periodic gauge transformation, so Z(L) is a sum over all eight flux sectors.
- Every Wilson loop that does not wind round the torus is Omega-invariant, so every gauge-invariant block
  variable gives invariant cells.
- Tr(k Omega_z) is the torus partition function with the twist z inserted in time, which gives the formula for
  p0 in section 0. Since all Z_z >= 0, we have p0 >= 1/8, so this obstruction is at most log 8.

**Upper side (PROVED in the discrete case).** Suppose every cell is a single free G-orbit, as in the Z2 toy with
all plaquettes. Then k_uu is a G-circulant with eigenvalues lambda_e(u) >= 0, and the triangle inequality in
l^2(e) gives sum_u ||lambda(u)||_2 >= ||sum_u lambda(u)||_2. Hence

    -log p0 <= F <= H_2(p_e) = -log sum_e p_e^2,   p_e = Tr(k P_e)/Tr k.

## 3. The obstruction computed (CHECKED, z2_gauge.py, 3.4 s, 80 MB)

The model is Z2 gauge theory in 2+1 dimensions on an n x n slice (n = 2, 3), with the exact transfer matrix on
the gauge-invariant space (dimension 32 and 1024) and k = T^Lt. The coarse variable u is all plaquettes, the
finest contractible variable.

| n | Lt | beta | P | Dc | F | -log p0 | H_2(flux) |
|---|---|---|---|---|---|---|---|
| 3 | 2 | 0.20 | 0.0008 | 0.0000 | 0.0007 | 0.0004 | 0.0007 |
| 3 | 2 | 0.50 | 0.2992 | 0.0456 | 0.2536 | 0.1316 | 0.2551 |
| 3 | 2 | 0.70 | 1.5264 | 0.2904 | 1.2360 | 0.9162 | 1.2634 |
| 3 | 2 | 1.20 | 1.3914 | 0.0051 | 1.3862 | 1.3763 | 1.3862 |
| 3 | 1 | 0.70 | 3.5193 | 2.1407 | 1.3785 | 1.2590 | 1.3785 |
| 3 | 1 | 3.00 | 1.3867 | 0.0004 | 1.3863 | 1.3863 | 1.3863 |

The full table is in z2_gauge.log; log 4 = 1.3863. The checks pass in every row:
- F >= -log p0;
- Dc with u = (plaquettes, holonomies) equals P to 1e-14 (the flux repair works here, trivially);
- u = total plaquette sum gives a larger F (Lemma 2).

At strong coupling, too, almost all of P is F (90% at beta = 0.2), because on these small tori the torelon is
the lightest state.

## 4. SU(2): the size of the flux part (MODEL)

**Small box.** As b -> infinity at fixed L, the electric-flux energies go to 0, so p_e -> 1/8 and F >= log 8.
- A proof would be the twisted analogue of BOXNUMBER Theorem 3. Power counting suggests why: a twist in a
  (0,i) plane has only isolated flat connections, so there are no toron zero modes, and Z_z/Z_0 -> 0 like
  b^(-3/2)/log b.
- The toron moduli are flat, so they leave every contractible loop equal to 1 to quadratic order. Their entropy,
  the "global modes" of BOXNUMBER item 5, should therefore land in F as well: F >= (3/2) log b + log log b - O(1)
  at fixed L. No finite group is available here, so Theorem 4 does not cover it (MODEL).

**Test scale.** The inputs are rough. I use m(0++)/sqrt(sigma) of about 3.7 (a commonly quoted lattice value,
not checked here), the torelon energy 2 sigma L - pi/(6L), and transverse momenta and Renyi-2 weights at leading
order.
- Glueball part: about 2 e^(-mL) (2mL/pi)^(3/2), which is 0.037 at mL = 6 and 0.017 at mL = 7.
- Flux part (H_2 of the sectors): about 2 * 3 e^(-L E_t) (2 L E_t/pi), which is about 0.15 at mL = 6 and
  0.033 at mL = 7.
- So near the threshold the flux sectors carry about half to two thirds of P, and F >= -log p0 is about 0.017.
- These numbers move a lot with m/sqrt(sigma). The conclusion "not negligible against 0.058" holds over
  plausible values.

## 5. Gaussian fine structure is harmless (PROVED formulas, CHECKED numbers, free_field.py, 0.7 s)

**Formula.** For a Gaussian k and a linear u, in the limit of fine bins (Lemma 2),

    Dc = (1/2) log det((A+B)(A-B)^-1) = (1/2) sum_i log((1+c_i)/(1-c_i)),

where A = Cov(u_0), B = Cov(u_0,u_L) on the time-2L torus, and c_i are the eigenvalues of A^-1 B (the
canonical correlations; B >= 0 by reflection positivity).
- Mode by mode, A_L = A_2L + B_2L, i.e. coth(wL/2) = (cosh wL + 1)/sinh wL. So r_u is independent of u, and the
  sup-bound F <= 2 log sup r_u is attained.
- The full field gives Dc = P exactly.

**Numbers.** Free lattice scalar, box N^3 x N/2, block averages of phi:

| mL | K | N = 24 | N = 48 | N = 96 | F/P at N = 96 |
|---|---|---|---|---|---|
| 0 | 2 | 0.158 | 0.146 | 0.142 | 0.146 |
| 0 | 4 | 0.0243 | 0.0200 | 0.0181 | 0.019 |
| 0 | 6 | 0.0076 | 0.0062 | 0.0053 | 0.005 |
| 6 | 4 | 0.0029 | 0.0024 | 0.0022 | 0.044 |
| 6 | 6 | 0.0009 | 0.0008 | 0.0006 | 0.013 |

- F falls like K^-3, the aliasing of fine modes into block averages (MODEL for the exponent).
- F decreases slightly as the cutoff is removed at fixed K, so there is no growth with the cutoff.
- Not a counterexample, but the decay is only a power. At K = 6 there are already (2K)^3 = 1728 blocks per field
  component.

**Composite coarse variables.** Take u an even function of phi (block averages of phi^2, or traces in a weakly
coupled gauge theory). Theorem 4 with G = {1, phi -> -phi} applies, since the Mehler kernel is positive. It gives
F >= -log p_even, with p_even = (1 + prod_k tanh(w_k L/2))/2:
- 0.372 against P = 0.973 for mL = 0, with the zero mode left out; with it, the bound is log 2;
- 0.0244 against P = 0.0495 for mL = 6;
- the same at N = 24, 48 and 96.

For SU(2) this approximate symmetry should cost little, because odd-gluon colour singlets need at least three
gluons (GUESSED). For U(1), Re W is C-even and the photons are physical. The U(1) centre Z_N^3 also gives
F >= -log p0^(N), which is about 3 log(1/g) at weak coupling, unbounded in the coupling (MODEL).

## 6. Question 2: equivalence and accuracy

- **Logic.** P < 0.058 implies Dc < 0.058. Dc < 0.058 implies only P < 0.058 + F. To recover the old test one
  needs F <= 0.058 - Dc with margin, i.e. a proof that F is small. With contractible variables F >= -log p0, so
  the proof must include a bound on the twisted partition functions Z_z/Z near 1. That is a finite-box,
  confinement-type statement, as hard as the part of P it replaces.
- **Repair.**
  - Use the cells 1_u P_e. These are legal because they commute; by Lemma 2 they give Dc(u,e) >= Dc(u).
    Computing them needs the twisted ensembles,
    ||k_uu P_e||_2^2 = (1/8) sum_z (-1)^(e.z) Tr(1_u k 1_u k Omega_z). The sector Fourier sum cancels by a
    factor of about 1/p_e when p_e is small.
  - Or add the winding Wilson lines of the slice, at block resolution, to u. They are not Omega-invariant, so
    Theorem 4 does not apply.
  - In the toy either repair gives Dc = P.
- **Additivity.** For M independent block variables Dc is exactly a sum over blocks, since sum_u sqrt(q(u,u))
  factorises. In the Gaussian case Dc is about sum_i c_i over the M canonical pairs. So a systematic error eta
  per variable costs about M eta.
- **Sampling.** Gaussian plug-in estimator with true Dc = 0: the spread is about sqrt(M/N), and the bias is far
  smaller (CHECKED, stats_dc.py: M = 8 to 128, N = 2e3 to 2e5, spread/sqrt(M/N) between 0.85 and 1.10). So
  +-0.01 needs N of about 10^4 M independent slice pairs: 10^8 for M = 10^4 (K = 6 with a few variables per
  block).
- **Non-Gaussian laws.** A non-Gaussian law needs the diagonal sum_u sqrt(q(u,u)) of an M-dimensional law. I
  know no estimator for it whose cost does not grow with M (GUESSED).
- **Cutting the high block modes.** Keeping only a few low block modes would cut M. But that is the claim that
  the high block modes do not matter, which is again a bound of F type.

## 7. Where my own argument could be wrong

- **Theorem 4.** It needs the trace over all flux sectors, i.e. the periodic torus without a twist. That is how
  BOXNUMBER defines Z, and I checked that Omega_z is not in Pi.
- **The positivity of the kernel.** It is essential (see the signed-kernel failures). It holds for the Wilson
  action, but not, for example, after a change of basis or for actions with negative weights.
- **The small-box limit p0 -> 1/8 and the test-scale numbers.** These are MODEL. Only the inequality and the toy
  are proved or checked.
- **Free-field F.** The numbers rest on the closed form (section 5). The algebra was checked for the full field
  (Dc = P), not independently for the blocks.
- **Lemma 2.** It needs the 2x2 positivity factorisation. For unbounded k_11 the Hoelder step is applied to
  Hilbert–Schmidt operators, which is fine here.

## Files

- `check_algebra.py`: run as `python3 -W ignore check_algebra.py`. The flags are spurious floating-point
  warnings from the BLAS library; the results are finite and checked. Output in check_algebra.log, 0.3 s, 26 MB.
- `z2_gauge.py`: output in z2_gauge.log, 3.4 s, 80 MB.
- `free_field.py`: output in free_field.log, 0.7 s, 140 MB.
- `stats_dc.py`: output in stats_dc.log, 50 s, 0.8 GB.

All scripts use numpy only and run one process each.
