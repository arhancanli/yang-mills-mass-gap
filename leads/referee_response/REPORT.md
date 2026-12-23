# Referee report: "response without a volume factor" (adversary role)

23 Dec 2026. NOT REFEREED. Marks: PROVED = complete proof here; CHECKED = floating point, script named;
MODEL = argument or estimate, not a proof; GUESSED = expectation only; QUOTED = result of others, from memory.
Written from the claim in the request alone; response/ was not read.

## 0. Verdict

1. **The claim is false.** A metastable second phase gives |log P' - log P| = C eps with C = Delta V_T, where
   V_T = T (2T)^(d-1) is the number of sites of the box and Delta is the per-site difference of e between the
   two phases.
   - This holds for every local measure of eps (sup norm, conditional oscillation, rms). For e_x = -eps s_x all
     three equal eps, up to a factor 2.
   - In the 2D Ising model with a weak field, the reference passes with P = 0.03. Then e_x = -eps s_x makes it
     fail (P' = 0.058) at eps_c = 0.674/(2 m* V_T). That is 0.1685/(m* T^2) in 2D and 0.042/(m* T^4) in 4D.
   - CHECKED exactly in 2D for T = 2 to 5 (response_ising.py): at T = 5, eps_c = 7.1e-3 against the predicted
     6.9e-3, and C = 92 against 2 m* V_T = 97.
   - The tolerance of 0.036 to 0.078 per site seen in the Ising ring does not survive: here it falls like T^-2,
     from 0.071 at T = 2 to 0.0071 at T = 5.
2. **Exact identity (PROVED).** For S' = S + lambda sum_x e_x,

       dP/dlambda = -(2<E>_T - <E>_2T),   E = sum of e_x over the box,

   so d log P/dlambda = -2 V_T (ebar_T - ebar_2T)/P, with ebar the density of e in each box.
   - The claim is therefore equivalent to: |ebar_T - ebar_2T| <= (C/2) eps P/V_T for every local e along the
     path.
   - A reference where P is small but a local density differs by order P per site between the T-box and the
     2T-box already violates it by the factor V_T. This answers the last item of the request.
   - The identity holds whether or not e commutes with the transfer operator.
3. **C depends on what carries P.** With dE the excess of e that a thermal state carries over the vacuum, to first
   order d log P/dlambda = -T <dE>, weighted by the thermal weights (MODEL; exact for e that commutes with
   T). So:

   | carrier of P | C | eps_c for P: 0.03 -> 0.058 |
   |---|---|---|
   | particle | T \|dm/de\| + O(1) | 0.66/(T \|dm/de\|) |
   | string or torelon of length 2T (4D, flux sectors) | 2 T^2 \|dsigma/de\| | 0.33/(T^2 \|dsigma/de\|) |
   | second phase (any d) | Delta V_T | 0.674/(Delta V_T) |

   - Particle row, CHECKED in 2D (response_ising.py part B, beta = 0.2): C - 2T = -4.28 +- 0.03 for T = 4 to
     6, while |dm/de| = 2 exactly.
   - The string and phase rows are MODEL in 4D. The previous report (leads/referee_coarse) estimated that the
     SU(2) flux sectors carry about half of P near the threshold. So in SU(2) the claim fails at least by a
     factor of order T, unless the flux sectors are treated apart.
4. **The smallest extra hypothesis I can state that excludes every counterexample I built.**
   - (H) Every thermal state of the reference box that carries weight in P carries an excess of every local e
     that is bounded by K eps, independent of the box. In other words, P is carried by local excitations: no
     second phase, no strings.
   - Under (H), C <= T K (no volume factor; it still grows like T). With eps measured relative to the mass, C is
     about mT, i.e. about log(2/P) + O(log T).
   - (H) can be tested in Monte Carlo through item 2: measure V_T (ebar_T - ebar_2T)/P for the local
     observables of the perturbation.
   - Two further hypotheses are needed: reflection positivity of the perturbed action, which (H) does not imply
     (section 4), and time-translation invariance of e.
   - The "relative form bound by the excitation energy" version of eps does not work as stated (section 3).

## 1. The metastable phase (PROVED to leading order, CHECKED)

Two phases A and B with per-site action densities f_A < f_B. Write Delta f = f_B - f_A, and let r be the ratio
of their weights on the T-box, r = Z_B/Z_A of about e^(-Delta f V_T) (prefactors drop out at low temperature).
- The 2T-box has 2 V_T sites, so its ratio is r^2. Then P = 2 log(1+r) - log(1+r^2) + (P inside each phase).
- A perturbation that lowers B by Delta per site gives r' = r e^(eps Delta V_T). For small r, P is about 2r, so
  log P' - log P = eps Delta V_T.
- P = 0.03 needs r = 0.01523, and P = 0.058 needs r = 0.02988. So eps_c = log(0.02988/0.01523)/(Delta V_T) =
  0.674/(Delta V_T).

**What a passing box says about phases.** A box of size T that passes certifies only that phases with
Delta f V_T >= 4.2 are absent. A phase with any smaller excess density, down to 4.2/V_T, is invisible at T.
- A perturbation of size eps > Delta f/Delta moves the theory across a first-order line.
- At coexistence P is at least log 2 at every T.
- Below that, eps only moves the size where the test first passes, to V_T' >= 4.2/(Delta f - eps Delta).
- A sector of weight x far below P is invisible, and returns at eps of about log(P/(2x))/(Delta V_T).

**Check (2D Ising, beta = 0.6, m* = 0.9736; exact row transfer matrix of width 2T).** h_ref is set so that
P = 0.03.

| T | V_T | h_ref | eps_c | 0.674/(2 m* V_T) | C at h_ref | 2 m* V_T |
|---|---|---|---|---|---|---|
| 2 | 8 | 0.3458 | 7.14e-2 | 4.33e-2 | 8.4 | 15.6 |
| 3 | 18 | 0.1325 | 2.39e-2 | 1.92e-2 | 26.3 | 35.1 |
| 4 | 32 | 0.0698 | 1.17e-2 | 1.08e-2 | 55.5 | 62.3 |
| 5 | 50 | 0.0436 | 7.13e-3 | 6.92e-3 | 92.4 | 97.4 |

At small T, tunnelling and the fluctuations inside each phase reduce C. The approach to the two-phase formula is
clear.

**4D instances (MODEL).** The Ising model in 4D at low temperature with a field behaves the same way, with
eps_c = 0.042/(m* T^4). For SU(2), the Wilson action itself has no known bulk metastable phase. The
fundamental-adjoint plane has a first-order line ending at a point (QUOTED from memory, no numbers given). So a
family of actions moving towards that line is a 4D gauge instance in which the claim fails with C proportional
to V_T.

## 2. Particles and strings (CHECKED in 2D, MODEL in 4D)

High temperature, 2D Ising at beta = 0.2, h = 0, with e_x = -eps s_x s_x+1 on the spatial bonds:

| T | P | C | C - 2T |
|---|---|---|---|
| 3 | 0.113 | 2.00 | -4.00 |
| 4 | 0.0367 | 3.74 | -4.26 |
| 5 | 0.0116 | 5.70 | -4.30 |
| 6 | 0.00363 | 7.74 | -4.26 |

- The gap is m = 2(K_t* - K_s), so |dm/de| = 2. C is T|dm/de| plus a constant: no volume factor.
- Measured relative to the mass, C is about mT. At P = 0.03 that is a number of about 5 to 7, which matches the
  tolerances of order 0.1 per site seen in the solvable ring.

**Strings.** In 4D, a state with a torelon of length 2T has energy sigma 2T. Its excess e-content is therefore
proportional to 2T, giving C = 2T^2 |dsigma/de|.

## 3. The "relative form bound" version of eps is empty (PROVED)

Suppose ±(V - c) <= eps (H - E0) as forms, for a local perturbation V of the Hamiltonian.
- At psi = |0>, this forces c = <0|V|0>.
- At psi = |0> + t phi with phi orthogonal to |0>, the term linear in t must vanish, so <0|V|phi> = 0.
- Hence V|0> = c|0>: the vacuum must be an exact eigenvector of the perturbation. That fails for generic local
  e.

Allowing an additive slack delta does not rescue it.
- The slack must be at least ||(V - c)|0>||^2/(eps gap), and that is the vacuum variance of sum_x e_x, of
  order eps V_space.
- The resulting bound has the volume factor again.

If true, the min-max version would be good:
- Gaps scale by factors in [1 - eps, 1 + eps].
- P is increasing in each Boltzmann ratio x_k when sum_{k>=1} x_k <= 0.6, which is the dilute regime (PROVED:
  the derivative of the purity in x_k is 2(x_k - sum x^2/sum x)/(sum x)^2).
- Together these give P_H((1+eps)T) <= P' <= P_H((1-eps)T), with the space fixed.

The right form of the idea is stability theory. Bravyi–Hastings–Michalakis prove a volume-independent gap
stability under a quasi-local unitary dressing, assuming:
- a frustration-free reference;
- a uniform local gap;
- local indistinguishability of the ground states.

(QUOTED from memory, no page.) The Ising counterexample violates the uniform local gap: the local gap there is of
order h, which is of order 1/V_T. (H) in section 0 is the box-test analogue of these hypotheses.

## 4. Other attacks from the request

- **Perturbations local in time but not commuting with T.** The identity in section 0, item 2 is Euclidean, so
  they change nothing there.
  - They can break reflection positivity. Example: a next-nearest time coupling eps s_t s_t+2. For the bond
    reflection, the cross-coupling matrix is [[beta, eps], [eps, 0]], which is not positive semidefinite for any
    eps != 0 (PROVED).
  - Then T' is not positive. With a negative eigenvalue ratio r < 0 at odd T, P' = 2 log(1+r) - log(1+r^2) < 0,
    and log P' is undefined. So reflection positivity must be added as a hypothesis.
  - The size of the effect is small: ratios of about eps^T, so eps_c is of order (P/V_T)^(1/T) (MODEL).
- **Frustrated boundary conditions.** The box is a periodic torus with even sides. A perturbation that shifts the
  preferred wave vector forces walls, which cost (wall tension) x T x (2T)^(d-2). That is the string or phase row
  of the table with the wall tension in place of sigma (GUESSED, not computed).
- **First-order lines.** These are section 1. At the line itself, P >= log 2 at every T.

## 5. Where my own argument could be wrong

- **The two-phase formula** neglects tunnelling and interfaces. The table shows they matter at T <= 3 and fade by
  T = 5. In 4D at low temperature they are smaller still (MODEL).
- **The first-order response -T <dE>** assumes that e commutes with T, or acts through its diagonal part. The
  exact identity of section 0, item 2 has no such assumption, and that identity is what the counterexample uses.
- **The 4D SU(2) statements** (flux sectors about half of P, the adjoint line) are MODEL or QUOTED from memory.
  Only the 2D Ising numbers are computed.

## Files

- `response_ising.py`: run as `python3 -W ignore response_ising.py`. The warnings are spurious floating-point
  flags from the BLAS library. Output in response_ising.log, 59 s, 0.6 GB, one process.
