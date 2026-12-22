# ONE_LOOP: the order g^2 term of the sector box test on the twisted corridor

22 Dec 2026. All numbers are floating point (double precision) unless marked EXACT. Nothing here is a proof. Not refereed.
Set-up and notation: core/CORE.md section 5. beta = 4/g^2, weight exp((beta/2) sum_p tr U_p), boxes (l,l,L,L), twist -1 in the plane (0,1).

## 0. Answer
D_e(l;L) = Gamma(l,L) + g^2 c(l,L) + O(g^4), the same series for e = 0 and e = 1 (they differ by terms exponentially small in 1/g^2).
1. **c(l,4l) > 0 at every size computed: l = 1..12, 14, 16, 18, 20, 22, 24.** Continuum: **c_cont(4) = +3.3188e-5** (fit spread 0.0005e-5), Gamma_cont(4) = 3.2799e-4, ratio 0.1012. The sign is resolved.
2. The lowest transfer energy falls: l m(l) = l m_0(l) + g^2 l dm, and in the continuum **l m = pi - 0.05286 g^2**. The other polarisation moves by +0.00019 g^2.
3. So at weak coupling the test number RISES with l: D(2R) - D(R) = 2 b_0 ln 2 c_cont g^4(R) = +2.14e-6 g^4(R) at leading order, b_0 = 11/(24 pi^2). At this order the sector test does not improve under l -> 2l; it gets slightly worse.
4. It says nothing about g^2 of order one or larger, and it does not touch CORE's FIRST LEMMA (section 5 below).

## 1. Intuition
Every colour has momentum at least pi/l in the small torus, so the long directions see massive particles and D_e is a sum of windings e^(-m L). The one-loop term is therefore mainly a mass shift:
c = -(shift of m) x (positive number). The two polarisations of the lowest particle shift differently; the one polarised along the small torus is pulled down, the other hardly moves. The sum is negative, hence c > 0.
Units: the tree-level mass has no g, so l dm and c(l,Kl) have finite continuum limits with no renormalisation at this order; running enters first at g^4.

## 2. Expansion
Twisted-periodic links, U = exp(i g A^a s^a/2). Colour a has momenta 2 pi (n + s_a)/l in directions 0,1, s = (1/2,0), (1/2,1/2), (0,1/2); the shifts add to 0 mod 1, there is no zero mode and no tadpole.
Plaquette factors x_1 = A_mu(x), x_2 = A_nu(x+mu), x_3 = -A_mu(x+nu), x_4 = -A_nu(x). Exponent terms (weight = e^{...}):
- quadratic -(1/2)|x_1+x_2+x_3+x_4|^2; gauge fixing -(1/2 xi)|d^+ A|^2; gluon G_{mu nu}(k) = [delta - (1-xi) d_mu d_nu^*/khat^2]/khat^2, d_mu = e^{i k_mu} - 1.
- cubic: g/2 sum_{i<j<k} det(x_i,x_j,x_k).   quartic: 4 g^2 x degree-4 part of (1/2)tr(e^{i x_1 s/2} ... e^{i x_4 s/2}).   Haar: -(g^2/12) sum |A|^2.
- ghosts: M = d^+ [ d Y - (g/2) A x (Y(x)+Y(x+mu)) + (g^2/12) A x (A x dY) ], contributing <tr log M> at order g^2.
W(box) = <quartic> + (1/2)<cubic^2> + Haar + <ghost seagull> + <ghost loop>, log Z = V const + Gaussian + g^2 W, **c(l,L) = 4 W(l,l,L,L) - W(l,l,2L,2L)**.
Constants and powers of g are proportional to V and cancel; Z has 4 vacua with stabiliser Z_2, so Z_e = one vacuum and no log 2 is left.
Mass shift: inverse propagator khat^2 - g^2 Sigma, Sigma = 2 dW/dG on the plane wave k = (pi/l, 0, i m_0, 0); dm = -Sigma/(2 sinh m_0), cosh m_0 = 1 + 2 sin^2(pi/2l). A: polarised along direction 1; B: along direction 3.

## 3. The two programs
**A** (prog_a.py; diff_a.py; mass_a.py): covariant gauge, exponential coordinates, products of lattice propagators in position space. diff_a.py writes G_L as the image sum of G_2L, so c is a sum of small terms with no cancellation.
**B** (prog_b.py, pairs.c): maximal-tree gauge plus three residual conditions, no ghosts, coordinates U = sqrt(1-v^2) + i v.s, vertices read off from the action by truncated polynomial algebra, dense covariances, translation invariance not used.
Shared between them: numpy, and the author. Quartic vertex, measure, gauge and coordinates all differ.

| check | result |
|---|---|
| 2D twisted torus: Z = sum_n (-1)^(n-1) (2 I_n(beta)/beta)^V, so W = V/32 | A (three values of xi) and B: 12-13 digits, all boxes tried |
| gauge parameter, 4D | W: 11-12 digits for xi = 0, 0.3, 1, 2.5; each dm: 10 digits for xi = 0.4, 1 |
| 1^3 and 1^4 boxes, direct integration over the group | 0.2343750 and 0.3125000, equal to A and B |
| A against B, 12 boxes in 3D and 4D | |difference| <= 1.6e-12 |
| B in rational arithmetic (EXACT) | W(1,1,2,2) = 2281/2304, W(1,1,3,3) = 35985771/16601200, W(1,1,4,4) = 26005543/6773760; A agrees to 1e-15 |
| c itself, A against B, relative | c(1,4) 1e-10; c(2,4) 1e-11; c(2,6) 1e-8; c(1,6) 6e-8; **c(2,8) 2e-7**; c(3,3), c(4,4) below 1e-9 |
| Gamma from B's Hessian (+3 log 8 for the gauge-fixing constant) | equal to the closed form |
| mass shifts against W on long thin boxes (l,S) = (1,1), (2,1), (2,2), (3,2) | the mean over the two polarisations converges to the self-energy value ((3,2): 0.034650 against 0.034649) |
| continuum masses against Snippe hep-lat/9701002 (SU(2), read through an automated page reader) | l dm_A = -0.052862 against pi(-0.0168265791) = -0.0528623; l dm_B = 1.89e-4 against pi(0.00006029) = 1.894e-4 |
| planted errors: no Haar term, wrong ghost sign, half the cubic term, no residual Jacobian | the first three caught in 2D and in 4D, the last in 2D |

Corrections made on the way: (i) the first finite-T check had T for 2T; (ii) a first Gamma routine left out the Casimir term; (iii) B first summed with -ffast-math, which left a 1e-9 error in W on long boxes (c(2,8) then agreed only to 3e-4); compensated sums removed it.

## 4. Numbers
| l | c(l,4l) | Gamma(l,4l) | l m_0 | l dm_A | l dm_B |
|---|---|---|---|---|---|
| 2 | +3.67320e-4 | 2.90993e-3 | 2.63392 | -0.098333 | +0.016355 |
| 4 | +4.25677e-5 | 6.24235e-4 | 2.99128 | -0.058178 | +0.017131 |
| 6 | +2.93987e-5 | 4.41538e-4 | 3.07216 | -0.049089 | +0.011310 |
| 8 | +2.90234e-5 | 3.88625e-4 | 3.10198 | -0.048745 | +0.007825 |
| 12 | +3.02838e-5 | 3.53957e-4 | 3.12380 | -0.050048 | +0.004418 |
| 16 | +3.11464e-5 | 3.42410e-4 | 3.13155 | -0.050931 | +0.002892 |
| 20 | +3.16770e-5 | 3.37169e-4 | 3.13515 | -0.051461 | +0.002077 |
| 24 | +3.20216e-5 | 3.34337e-4 | 3.13712 | -0.051797 | +0.001590 |
| infinity | **+3.3188(5)e-5** | 3.27993e-4 | pi | **-0.05286** | **+0.00019** |

l dm is the coefficient of g^2; the lowest state is A. Full lists: c_l4l.log, masses.log.
Extrapolation: a_0 + (a_1 + b_1 ln l)/l^2 + (a_2 + b_2 ln l)/l^4, with and without the l^-6 pair, three windows each: 3.3187e-5 to 3.3191e-5. Without the ln l/l^2 term the values are 3.302e-5 to 3.313e-5 and drift upward;
that form also misses the published masses, while the form with the logarithm hits them. The error quoted is the spread, not a bound.
Independent estimate: the single-winding formula c = -32 K^2 (l dm_A + l dm_B) K_0(pi K) with the PUBLISHED masses gives 3.293e-5 at K = 4; the next terms are of relative size e^(-(sqrt2 - 1) 4 pi) = 0.5% times a number of order one (observed difference 0.8%).

Other shapes, c(l,Kl), l up to 16 (K = 5, 6: up to 14), extrapolated: K = 2: +6.78e-3; K = 3: +5.08e-4; K = 5: +2.00e-6; K = 6: +1.14e-7, positive at every l computed (l >= 4).
K = 1 (not used by the test): negative for l <= 12, positive at 14 and 16, extrapolated +0.037 with an uncertainty of about 0.003.

## 5. What it means for l -> 2l
- **On the lattice sizes computed:** c(l,4l) > 0. At fixed small g the change from l to 2l is [Gamma(2l,8l) - Gamma(l,4l)] + g^2 [c(2l,8l) - c(l,4l)]. The first bracket is negative; it is a lattice artefact that vanishes like 1/l^2. The second is
  negative for 4 -> 8 and positive for 6 -> 12 and 8 -> 16. Falls of D seen on small lattices are therefore not evidence of improvement.
- **In the continuum extrapolation:** c_cont(4) > 0, so D(R) = 3.280e-4 + 3.32e-5 g^2(R) + ..., rising with R as long as the first two terms dominate. The growth rate uses the standard running of g and is formal (power series), not proved.
- **Eliminated:** "the sector test number falls under l -> 2l already at weak coupling, by the one-loop term". In the words of CORE section 6, item 2: positive eliminates P_K as an IMPROVING property near g = 0.
- **Not eliminated:** preservation of the bound. D stays far below 1/88 = 1.14e-2 for small g; being pushed up slowly from 3.3e-4 is not the same as reaching the target. One order of perturbation theory cannot say where, or whether, it is reached.
- **Not affected:** CORE's FIRST LEMMA (weak coupling at one fixed R). Its expected value Gamma_cont(4) + O(1/bhat) now has a known first term with the harmless size 4 x 3.32e-5/bhat = 1.33e-4/bhat (bhat = 4/g^2). The remainder is still not bounded.
- **For the gap:** a mass gap in infinite volume needs l m(l) to grow without bound. The first quantum correction lowers it. Any mechanism that turns it around is of higher order or non-perturbative; this computation gives no hint of one.

Next attacks: (1) the finite-coupling values of l m(l) and D_e on (l,l,4l,4l) by simulation, to see whether and where the fall turns; (2) FL inputs (a), (b) of CORE; (3) the g^4 term only if (1) shows a turn at small g.

## 6. Files and re-running
`./run.sh prog_a.py`, `prog_b.py`, `exact_box.py`, `b_round.py`, `mass_a.py`; `./run.sh diff_a.py 2,4,8 4`; `./run.sh run_c.py m 2,4,8` (masses) or `c` (direct c); `./run.sh b_c.py 2,8`; `./run.sh extrap.py` (reads c_l4l.log, masses.log, diff_K.log).
Each under one minute except the whole set at l >= 20. l = 28 was tried and stopped by the machine's memory governor (over 3 GB); it is not in the tables. No jobs running. Nothing committed.
Source: Snippe, "Computation of the one-loop Symanzik coefficients for the square action", hep-lat/9701002, Table 3 and section 6.2.
