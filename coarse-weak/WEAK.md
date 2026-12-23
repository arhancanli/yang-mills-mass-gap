# WEAK: is the fine part small, uniformly in the lattice spacing?

Lane coarse-weak, 23 Dec 2026 (+04). PROVED = full argument here, **NOT REFEREED**. QUOTED [p.N] = text of OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026, page opened for this file. CHECKED = floating point (check_weak.py, .log, sections A to G). MODEL, OPEN as usual. No novelty is claimed.
"Relative to the text" also uses Theorem U of two-periods/unequal/UNEQUAL.md and Lemmas 6, 7 and Proposition 8 of two-cutoffs/TWO_CUTOFFS.md (one internal referee each). From ../coarse/COARSE.md (referee running) I use Theorem A (0 <= Dc <= P <= Dc + F for one slice) and Theorem B (F <= -2 log(1 - <delta>), delta_n = conditional variance of the n-th excited state given the blocks).

## 0. Verdict

| Coarse variable | Is F small, uniformly in a? | Verdict |
|---|---|---|
| block links at scale l in a **slab** of half-width h around each slice, g(l) small | **Yes: F <= any power of l/R_0, with h = C r l log^2(R_0/l)** | **(a) provable from the text:** Theorem 2, PROVED relative to it |
| block links on the **two slices only**, g(l) small | Expected yes, but only like a power: (l/R_0)^(2J+1) free, and g(l)^2 (l/R_0) from a cubic coupling. **The expected rate exp(-c R_0/l) is false** | **(b) OPEN.** Missing: (FG_s), a statement at one SHORT distance s, inside weak coupling (section 5) |
| block links at a scale l where g(l) is NOT small (few blocks per R_0) | expected yes | **(b) OPEN:** (H) or (FG), section 5 |
| loops that do not wind around the torus | **No** | **(c) false:** F >= -log p0 (leads/referee_coarse, Theorem 4). Block links are not blind to the flux sectors (Lemma 4) |

**What this is worth for the core.** It is bookkeeping, not progress on the gap. In the first row R_0/l is at least about exp(2.69 b*), b* the threshold of the text, and Dc is the old problem again: by Lemma 1 (iv) the test on Dc is the box test at L - 2h', up to constants.
Gain: hypothesis (FL) of INFORMATION.md, Theorem 4, is not needed any more. The test can be made on the unit-lattice field of the construction alone (its "next attack 1").

## 1. Intuition

Pin the coarse picture of a slice. Is the fine field there independent of the opposite slice? A fluctuation with zero block average is massive inside the block field, but it still couples to the smooth field that crosses the bulk: with zero mean it has a gradient part, and in a non-abelian theory it carries a colour current. So one sharp slice leaks by a power.
A slab does not leak: with the block field fixed at every point of the slab, whatever wants to cross must cross as a massive fluctuation.
*Which hypothesis does the work.* Locality of the density of the block field at scale l, and that this density is >= 0. *Extremal examples.* u = the full slice: F = 0, Dc = P. A block map blind to an order or to flux sectors: F = log 2, up to log 8. Free massless field: F -> 0 while P stays 0.98 (CHECKED).
*Units.* F is a number; h and R_0 are measured in l. *Limit.* The argument works for massless theories, so it contains nothing about the gap. *Toolbox.* Cauchy-Schwarz in Hilbert-Schmidt norm, gluing of two configurations, polymer sums with signs, reflection positivity.

## 2. The statement needed, and slab variables

Slices (2L)^3, T >= 0 the transfer operator, lambda_1 its top eigenvalue, 1 + t(n) = Z(n)/lambda_1^n, L = R_0/a. A **slab variable** u is drawn by a Markov kernel q(u | links in |time| <= h'), covariant under time reflection theta. K(u) = the slab operator of time 2h' with weight q(u|.), so integral K(u) du = T^(2h'). Put S = T^((L-2h')/2), M(u) = S K(u) S.
   a(u) = Tr M(u) = Z(L; slab pinned to u),   b(u) = Tr M(u)^2 = Z(2L; both slabs pinned to u, one the translate of the other),
   Dc = 2 log integral ||M(u)||_2 du - log Z(2L),    F = 2 log [ integral a(u) du / integral ||M(u)||_2 du ].

**Lemma 1. PROVED.** (i) P(L) = Dc + F. (ii) ||M(u)||_2^2 / Z(2L) is the joint density of the slab variables of the two opposite slabs of the box 2L x (2L)^3 at (u, theta u). So Dc sees the block fields only; Dc >= 0.
(iii) |b(u)| <= ||M(u)||_2^2.
(iv) 0 <= Dc <= 2 log(1 + t(L-2h')) - log(1 + t(2L)). Nothing is lost but the thickness of the slab.
*Proof.* (i) integral a = Tr T^L. (ii) Covariance gives M(theta u) = M(u)*, so Tr M(u)M(theta u) = ||M(u)||_2^2; the joint density j(u,theta v) = <M(v),M(u)> is a positive kernel, so Z(2L) = integral integral j <= (integral ||M||_2)^2. (iii) |Tr M^2| = |<M*,M>| <= ||M||_2^2.
(iv) S|x><y|S has 2-norm s(x)s(y), s(x)^2 = T^(L-2h')(x,x). K(u) has a kernel >= 0, so integral ||M(u)||_2 du <= integral integral T^(2h')(x,y)s(x)s(y) <= lambda_1^(2h') ||s||^2 = lambda_1^(2h') Z(L-2h'). QED
For slabs M(u) is not >= 0: F may be negative and Dc may exceed P (CHECKED: 69 of 400 random cases; Lemma 1 holds in all 400). If the slab field is Markov across the slab (l = a, u = all links) then M(u) has rank one and F <= 0.

**(FL').** *For every eps there is h with h/R_0 -> 0 as l/R_0 -> 0, and for each fine lattice a set G of block configurations V = (u,Y), Y outside the slab, such that the law of the block field on the box L x (2L)^3 gives G probability >= 1 - eps, and for all (u,Y'), (u,Y'') in G*
      **rho_2L(u,Y',u,Y'')  >=  (1 - eps) rho_L(u,Y') rho_L(u,Y'').**                                                          (2.1)
rho_L, rho_2L are the unnormalised densities of the block field at scale l on the boxes of time L and 2L; the left side is two copies glued along their common slab field.

**Lemma 2. PROVED.** (FL') implies F <= -3 log(1 - eps), hence P <= Dc - 3 log(1-eps).
*Proof.* rho_2L >= 0, so b(u) >= (1-eps) a_G(u)^2, a_G(u) = integral over {Y: (u,Y) in G} of rho_L. By Lemma 1 (iii) integral ||M||_2 >= integral b^(1/2) >= (1-eps)^(1/2) integral a_G >= (1-eps)^(3/2) Z(L). QED
- *Which distance.* The thickness 2h of the pinned slab, NOT R_0.
- *Which norm.* One-sided, pointwise, on a set of large probability for ONE box. No trace norm, no conditional law of the fine field, no lower bound for bad u. Two traps are avoided: a total-variation bound does not control the trace of M(u); and one may not divide by a(u), which contains the unknown physics outside the slab. In (2.1) it cancels.
- *No power of 1/a:* the fine field is integrated out exactly; only densities at scale l appear, with bounds uniform in the cutoff. *Volume:* the number of blocks (2R_0/l)^3 does enter, but only against exp(-c h/(r l)): it costs a logarithm in h.

## 3. The free theory, and a cubic coupling

**Proposition 3 (one slice, exact). PROVED.** Free massless scalar, block averages with weight w^ (J-fold average over cubes of side l), kappa the block momentum, omega_m, w_m the energy and weight of its aliases kappa + 2 pi m/l. Then F does not depend on u and
  F = sum over kappa of { sum_m log coth(omega_m L/2) + (1/2) log [ sum_m w_m^2 tanh(omega_m L/2)/omega_m ] - (1/2) log [ sum_m w_m^2 coth(omega_m L/2)/omega_m ] }  (lattice: sinh omega_m in the denominators).
Every term is >= 0, and for l/R_0 -> 0 the term at fixed kappa R_0 is  r_kappa/sinh(kappa R_0) (1 + o(1)),  r_kappa = sum_(m != 0) (w_m/w_0)^2 kappa/omega_m ~ c_J (kappa l)^(2J+1).
*Proof.* Pinning linear functions Q of the field multiplies the partition function by det(Q G Q^T)^(-1/2) times an exponential in u. On the box 2L with L-periodic pinning the field splits into periodic and antiperiodic parts; the minimiser is periodic, so the exponentials cancel, and F = log Z_per - log Z_anti. Insert G_per = coth/(2 omega), G_anti = tanh/(2 omega) at equal times. Each kappa is an independent system, so F_kappa >= 0. Expand in the aliases. QED
(The formula and the upper bound O((l/R_0)^3) for J = 1 are also in COARSE, section 3. New here: the lower bound and the dependence on J.)
Consequences. (1) **F >= c (l/R_0)^(2J+1): not exponentially small.** Zero block average kills the charge of a fluctuation, not its dipole; a smoother average kills more moments. (2) Only O(1) modes count (kappa of order 1/R_0), not (R_0/l)^3. (3) The zero mode is pinned completely.
For J = 1 the leading term is 0.937 (l/R_0)^3 per real field. CHECKED: exponents 3.02, 5.07, 7.18 for J = 1, 2, 3 at R_0/l = 32; coefficient 0.976 at l/a = 7; stable for l/a = 2 to 9.
Pinning also the time derivative (sharp slices at neighbouring times): exponent still 3, coefficient 4 times smaller. So momentum averages do not cure the leak.

**Slab, free theory (CHECKED).** n layers of sharp 4D block averages, R_0/l = 16: 2 log a - log b = -8.4e-2, 1.8e-2, -4.0e-3, 9.2e-4, 5.1e-5, 2.8e-6 at n = 1, 2, 3, 4, 6, 8: a factor 0.22 to 0.24 per layer. (R_0/l = 8: 0.36 to 0.54 per layer; there the slab fills a good part of the box.)

**Cubic coupling, lowest order.** G = pinned propagator on the box 2L, A = G(x,y) in one strip, B = G(x, y+L) into the next strip. The order lambda^2 of F at u = 0 is 18 lambda^2 sum_(x,y in one strip) (A^2 B + A B^2) (expand 2 log Z_L - log Z_2L; G_L = A + B; one-point terms cancel up to exp(-c R_0/l)).
- A^2 B: two smooth lines in the bulk, one leaking through the slice: (coupling at scale R_0)^2 (l/R_0)^(2J+1).
- **A B^2: two fine lines through the slice, one smooth line across the bulk: (coupling at scale l)^2 (l/R_0)^1.** Counting in 4D: near a pinned slice the smooth line is t t' times the correlation of two normal derivatives, R_0^(-4); sum over vertices within l of the slice and over (2R_0)^3 base points. No smoothing removes it: it is a product of two fluctuations, not a linear one.
CHECKED in 1+1 and 2+1 dimensions (J = 1): exponents 3.03 to 3.3 and 0.96 to 1.19. With a slab of n = 1..4 layers both fall by a factor of about 6 or more per layer.
MODEL for SU(2): the smooth line is the electric field at the slice, the pair is a colour current of fine fields; F(slices) is about g(l)^2 l/R_0.
**For lane coarse:** the linear rate l/L that (FG) gives is therefore the true power once there is a cubic coupling; its next attack (3), a better rate, works for free fields and photons only.

## 4. What the text gives

**Used, QUOTED.**
1. Exact density of the block field at every level, relative to product Haar measure: e^(v|Lambda|) exp(-beta A_base - sum 1_G I_i) times a sum over families of disjoint forced labels K_alpha which cover the flagged sites [(7.4), p.45]; norms with weight e^(a_in d_r(X)) on supports [p.44-45], uniform in torus and depth [Theorem 7.1, p.46-47]. The K_alpha have signs; the total is >= 0.
2. The composed kernel from the bare field to level k is positive with unit mass, has dependence radius C a_k + C sum_(m>k) (J_m+1) a_(m-1), is covariant under translations and reflections, and conditionally independent for disjoint regions [p.340; also p.38]. So u is a slab variable in the sense of section 2, with h' = h + C_J l.
3. *Gauge fixing* is internal to a block integral, on trees hanging from the roots, and leaves the coarse densities unchanged [p.38]. The slab field is pinned as links. Nothing is lost.
4. *Decay.* "Fluctuations given block averages decay" enters only through the weights in 1: rate a_in/r per block, r = log^2(g^-2).
5. *Large fields.* A flagged site costs exp(-c varpi^2), varpi = exp((log log g^-2)^2) [p.38, 45]. When R_0 is of the order of the correlation length, R_0/l is exponential in g^-2, so flagged sites DO occur in every slab. They must be handled, not excluded.
**Not in the text.** Anything on a field pinned only on two slices; a comparison of densities on boxes of time L and 2L (that is Theorem U); a lower bound for sums over signed families.

**Theorem 2 (slabs). PROVED relative to the text, Theorem U, and Lemma 7, Proposition 8 of TWO_CUTOFFS.** Level 0 (l = 1), coupling beta-bar large, bare coupling as in Theorem U, R_0 >= R_adm*, a multiple of 4B, V = 16 R_0^4, 0 < eps < 1/10. Put
   D = (144/a_in) r log(V/eps^2),   h = C D (1 + log(V/eps)/varpi^2),   and assume D^16 <= e^(c varpi^2), h <= R_0/20 (true for log R_0 <= C beta-bar, beta-bar large).
Then for all N:  **F <= C eps + 32 R_0^4 Lambda_1(R_0)**, Lambda_1 = sum_m a_(m-1)^(-4) theta_m, the scalar bound of UNEQUAL (it falls like exp(-c R_0/beta-bar)). Here eps may be any power of l/R_0, and h = O(r log^2(R_0/l)).

*Proof.* Both boxes, L x (2L)^3 and 2L x (2L)^3, have shortest side R_0. By Theorem U they have the SAME coupling at every level, hence the same block kernels (these contain the coupling), the same labels of diameter < R_0/5, and scalars v_0 that differ by <= 2 Lambda_1(R_0). This gives the last term. Now write rho = e^X Xi, scalar removed.
Notation: flagged sites at distance <= D are joined; the components are *clusters*. A label is *short* if its diameter is <= D/4, otherwise *long* (then d_r >= D/(12r)). Xi^s = the sum over families of short labels. zeta = eps^2/V.
*Step 1 (factorisation).* The flagged part of a short label lies in one cluster, and short labels of different clusters are disjoint. So Xi^s = product over clusters C of Xi_C, where Xi_C reads the field within D/4 + 1 of C only.
*Step 2 (long labels).* Let all Xi_C >= zeta. Then |Xi/Xi^s - 1| <= 2 eps. Expand in the long labels of the family. A cluster touched by one of them keeps a sum over short families with absolute value <= 1 (cover the first uncovered site; the labels at a site sum to <= w < 1), so it costs a factor <= 1/zeta. A label with d_r = s touches at most 1 + 24 r s/D <= 36 r s/D clusters,
because clusters are more than D apart and the support is a connected union of s balls. By the choice of D, zeta^(-36 r s/D) <= e^(a_in s/4). So |Xi/Xi^s - 1| <= exp( sum over long labels of |K| e^(a_in s/4) ) - 1, and the sum is <= 2V e^(-(3/4) a_in D/(12 r)) <= eps.
*Step 3 (the set G).* G: (S1) every cluster has diameter <= h/4; (S2) Xi_C >= zeta for every cluster; (S3) the regions of TWO_CUTOFFS, Lemma 7, which contain flagged sites have diameter <= D/8.
*Step 4 (gluing).* Take (u,Y'), (u,Y'') in G and let W be the glued field on the box 2L. A window of time length <= h sees W as one of the two copies, because it cannot meet both sides of a slab. By (S1) a cluster of W cannot have diameter > h/4 (a connected piece of it of diameter between h/4 and h/2 would lie in one copy). So the clusters of W with their surroundings are exactly those of the two copies, each once, and Xi^s(W) = Xi^s(u,Y') Xi^s(u,Y''); all Xi_C >= zeta.
Step 2 for the three configurations gives Xi(W) >= (1 - C eps) Xi(u,Y') Xi(u,Y''). In X every term with support or path of length <= h/2 cancels in the same way; the others sum to at most C V beta-bar e^(-c h/r) <= eps (weights of [p.42-45]; the row selector m_p has finite range C(1 + log 1/t) [p.45]). This is (2.1) with C eps.
*Step 5 (probability of G on the box L x (2L)^3).*
 (S1) If it fails there is a D-chain with n >= h/(4(D+3)) different flagged plaquettes. For given plaquettes this has probability <= exp(-c varpi^2 n): a flagged plaquette has kinetic term Y_p >= c varpi^2, and TWO_CUTOFFS Lemma 7 (iv) bounds E exp(theta sum Y_p). There are <= V (C D^4)^n chains. Total <= V e^(-c varpi^2 n/2) <= eps.
 (S3) The gain estimate in the proof of Proposition 8 gives probability <= exp(-c varpi^2 n/d^4) for a region of n sites; summed <= V exp(-c varpi^2 D/d^4) <= eps.
 (S2) *Lower side.* Always Xi_C >= -zeta: remove all other clusters by the replacement of Lemma 7 (i). For the new field Xi >= 0, and Xi = Xi_C + (families with a long label that contains a flagged site of C), and the last part is <= 2 h^4 e^(-a_in D/(12r)) < zeta.
 *Upper side.* Proposition 8 with K~ = the short labels: (1/Z^) integral e^X |Xi - Xi^s| <= eps^2. On the event that some Xi_C < zeta we have |Xi^s| <= zeta product_(C' != C) |Xi_C'| = zeta |Xi^s(V_C)|, V_C = the field with C replaced. The gain estimate gives (1/Z^) integral e^(X(V)) |Xi^s(V_C)| <= 2 e^(-c varpi^2 n/d^4). The sum over clusters is <= V, since D^4 per joined piece is beaten by the gain.
 So the event has probability <= eps^2 + 2 zeta V = 3 eps^2. QED (Lemma 2 finishes.)

*Tried against extremal examples.* (1) Slab thinner than r: long labels cross and Step 4 fails, as it must (section 3, n = 1). (2) A cluster that crosses the slab: factorisation fails (CHECKED on a ring gas with signs: defect <= 1e-15 with a flag-free membrane in 77 cases, up to 7e-3 without one).
(3) U(1): Lemma 6 of TWO_CUTOFFS needs a simply connected group, so this proof does not cover it; no contradiction arises, because Dc stays large there. (4) Flux sectors: next lemma.

**Lemma 4 (block links are not blind to the flux sectors). PROVED, given [p.38].** Let Omega_z multiply the links across a plane x_i = c by a central element z. Every block kernel is local and covariant under gauge transformations of the fine field, with the induced action at the roots [p.38]. On a region that does not wind around the torus Omega_z is a gauge transformation by a function with values in the centre.
So Omega_z acts on the block field as the same twist on the block lattice: a winding product of block links is multiplied by z, a contractible one does not change. The cells {u} are therefore not Omega-invariant, the hypothesis of Theorem 4 of leads/referee_coarse fails, and its bound F >= -log p0 does not apply. QED
CHECKED for block links averaged over a block of a slice (SU(2), 9 x 9, M = 3, 20 fields). The bound does apply as soon as one keeps only plaquettes or other contractible loops of the block links. In Theorem 2, u must be pinned as links (or as orbits including the winding lines).

## 5. The missing hypotheses

**5.1 Two slices only: (FG) and its short-distance form.** Vacuum law nu of one slice, H = -log(T/lambda_1), Pi = conditional expectation given the block links, Q = 1 - Pi. COARSE needs (FG): Q <= (l/kappa) H. Put q(s) = ||Q e^(-sH) Q|| = sup of E_nu[f e^(-sH) f] over f with E[f | blocks] = 0 and ||f||_2 = 1.
**Lemma 5. PROVED.** (i) delta_n <= q(s) e^(s E_n) for all n and s > 0. (ii) P - Dc <= -2 log( 1 - q(s) t(L-s)/(1+t(L)) ) for 0 < s < L, if the argument is positive. (iii) (FG) implies q(s) <= l/(e kappa s). Conversely q(s) <= C l/s for all s >= s_0 gives delta_n <= C e l E_n for all E_n <= 1/s_0.
*Proof.* (i) delta_n = <r_n,Q r_n> = e^(sE_n) <r_n, e^(-sH/2) Q e^(-sH/2) r_n>, and ||e^(-sH/2) Q e^(-sH/2)|| = ||Q e^(-sH) Q||. (ii) delta_0 = 0; sum over n and use Theorem B. (iii) e^(-sH/2) Q e^(-sH/2) <= (l/kappa) H e^(-sH) <= l/(e kappa s); take s = 1/E_n. QED (CHECKED: 400 random models, s = 1, 2; (ii) is sharp.)

**(FG_s), OPEN for SU(2).** *There are a physical distance s, at which the coupling is still small, and a function q -> 0 such that for all fine lattices every gauge-invariant f in L^2(nu) of one slice with E[f | block links of side l] = 0 satisfies E_nu[f e^(-sH) f] <= q(l/s) ||f||_2^2.*
- **This, and not (FG), is the target I recommend.** It is weaker, it needs one distance instead of all energies, and s stays inside the region of small coupling: the strongly coupled bulk between s and R_0 enters only through the finite number t(L-s), which is bounded uniformly in the cutoff (t(L-s) <= t(L/2); INFORMATION, Theorem 3, for admitted periods).
- *Is it true?* Expected, with q about C g(l)^2 l/s + C (l/s)^(2J+1). Tests: free fields and convex scalars, true (from (FG), COARSE Theorem C, by Lemma 5 (iii)). Photons: true, so it does not contain the gap. Flux sectors: their energies tend to 0 in a small box, so a blind map has q(s) near 1 and fails; block links pass (Lemma 4). Constant (toron) modes are functions of the block links (MODEL).
  Fibres with two wells (rough block fields): a function that separates the wells has small tunnelling energy, but it lives where the block field itself costs energy of order 1/(g^2 l), which is much more than kappa/l. So they do no harm (MODEL).
- *theta = pi:* H is hermitian there and Lemma 5 is algebra, except that psi_0 need not be positive; the short-distance statement should not notice theta (MODEL).
- *Does the text give it?* **No, not as displayed.** It controls block densities, and correlations of fixed local polynomial fields. (FG_s) asks for (1) ALL f in L^2, also functions of many blocks at once, with the L^2 norm and not the sup norm; (2) a sharp slice of the bare field. For one bounded local f a bound with ||f||_oo should follow by carrying f as one label (MODEL). The step to L^2 and to functions of many blocks needs a tensorisation argument for an interacting law. That is the real gap.
- *Known:* small b with a lattice gap (trivial, COARSE section 3). SU(2) at weak coupling: nowhere.

**5.2 Slabs when g(l) is not small.** Theorem 2 can be repeated at any level down to the last scale l* where the threshold b* of the text is met. Beyond that:
**(H), OPEN.** *There are numbers h and eps, not depending on the lattice spacing, such that with probability >= 1 - eps on the box L x (2L)^3 the density of the block field at scale l factorises across a pinned slab of half-width h l in the sense of (2.1).*
- *Local?* Yes: it concerns the fine field inside one slab with ALL its block links given; the outside cancels. In boxes of side h l it costs a logarithm of the number of blocks in h.
- *Free theory:* the factorisation error falls exponentially in h, CHECKED (section 3). *U(1), weak coupling:* expected, massive fluctuations and rare monopoles (MODEL). *theta = pi*, charge defined cell by cell: the locality is unaffected (the phase is a product of local terms, MODEL), but Lemma 2 uses rho_2L >= 0, which fails, so the reduction would have to be redone.
- *Known:* g(l) small (Theorem 2). l = a, u = all links: trivial at every coupling, but then u is not coarse. Between: nothing.

**5.3 Which target?**
| | slab, (FL') | one slice, (FG_s) or (FG) |
|---|---|---|
| status, small g(l) | PROVED relative to the text | OPEN |
| rate | any power of l/R_0 | g(l)^2 l/R_0, not better |
| variables | 4 (2h/l + 1)(2R_0/l)^3 links per slab, 2h/l polylogarithmic in R_0/l | 3 (2R_0/l)^3 links per slice |
| structure | M(u) not >= 0; F may be negative | exact identity, k_uu >= 0, Dc <= P |
| effect on the core | none: Dc is the old problem | none: same |
At small g(l) no hypothesis is needed if one takes slabs. (FG_s) is worth work only if one slice is needed, for example for the Monte Carlo. For few blocks (l near R_0) both are open, and there the open part of the core is touched only through Dc.

## 6. Self-review

- **First points for a referee.** (1) Step 5 (S2): the lower bound for the signed cluster sums, in particular the gain estimate for |Xi^s(V_C)|, which is not >= 0 (I use |Xi^s| <= Xi + |Xi - Xi^s| and Proposition 8 started from the field without C). (2) Lemma 7 and Proposition 8 are stated on cubes; used here on L x (2L)^3 (chessboard with R_i/B even in each direction).
(3) Step 4: Xi_C must be the same function on both boxes, which is Theorem U (ii). (4) Lemma 1 (iii): b(u) is the box 2L with the same u at both slabs, not the reflected one.
- *Corrected on the way.* My first draft said that two sharp slices leak through the strongly coupled bulk and that this is why the text does not help. Lemma 5 shows that this is wrong: one short distance s is enough. What is missing is the L^2 statement. And the first idea for slabs, a rank-one approximation in trace norm, needs t(L - 2h') bounded in advance; the gluing argument does not.
- Free-field numbers at R_0/l = 32 have rounding errors of about 1e-11 (one slice) and 1e-7 (three slices, in the log, not used).
- The cubic calculation is at u = 0 and in 1+1 and 2+1 dimensions; the 4D exponent and the SU(2) reading are counting (MODEL).
- Constants: as in the text, R_0/l* is astronomically large. Nothing here is explicit.
- *A restatement?* For the core, yes. Theorem 2 with Lemma 1 (iv) says that the box test and the test on block links in slabs are the same test, up to h. What it removes is one hypothesis, (FL).

## 7. Next attacks
1. Referee for Theorem 2. If it stands, replace (FL) in INFORMATION, Theorem 4 (a), by it.
2. (FG_s) for f a function of one block, SU(2), large b: bounded f as one label, then L^2 by hypercontractivity of the one-block law. Then sums of such f over many blocks.
3. Measure q(s) for a few smeared and unsmeared fine operators with their block-conditional mean subtracted, at s = l, 2l, 4l, in the range of lane coarse-mc. Expected fall: about l/s. A plateau would refute (FG_s).
