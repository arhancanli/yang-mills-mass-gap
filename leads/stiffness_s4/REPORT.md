# (S4) after referee 1: check, repair, and why the repair does not close

23 Dec 2026. Author of STIFFNESS_4D.md, answering referee1/REPORT.md section 6. NOT REFEREED.
Marks: PROVED = complete argument here; CHECKED = floating point, script named; MODEL = argument or estimate, not
a proof; GUESSED = expectation; QUOTED = result of others or of another file of ours.

## 0. Verdict

1. **The referee is right.** (S4) as printed is false. I checked the proof of 6.1 step by step and recomputed its
   numbers with my own program (cell4d.py), and they agree to every digit printed. The points 6.2 (a) to (c) and
   6.3 are also right.
   The defect has a one-line cause: X was fixed while the sup ran over walls. A gauge rotation of the wall then
   rotates X link by link, so the sup contains fields of every shape, including ones whose potential alternates
   in sign. Their cost grows like L.
2. **A corrected statement survives the flat-wall example: (S4c) in section 2.** It makes X covariant (parallel
   transport of the constant shape), restricts the walls to a class W_kappa, and steps one doubling at a time with
   a floor. On flat walls covariance gives exactly the flat value (PROVED), so 6.1 does not touch it. It needs
   seven further inputs (N1 to N7).
3. **I do not think any version of this kind can be closed, for one quantitative reason (section 3, MODEL with
   PROVED and CHECKED parts).** By "this kind" I mean: cells independent given sharp lattice walls (P3), a
   continuous wall twist with constant field strength, and a bound on the cell functional over the walls that
   actually occur.
   - **PROVED.** A constant field strength forces the twist potential to grow across the cell (Stokes):
     sum over wall links of |X|^2 >= c theta^2 L^5.
   - **MODEL, constant CHECKED.** On walls whose small holonomies do not commute, every covariant X pays a
     contact term, about b x (frustration) x |X|^2 per wall link. The frustration does not fall with size:
     about 0.9 phi^2 per link for rough walls, 0 for flat or abelian walls (frustration.py).
   - **QUOTED (BOXNUMBER Theorem 3).** The walls produced by the Wilson measure are rough at the lattice scale
     at every L: <1 - tr U_p/2> = 3/(4b).
   - **Consequence.** The cell functional on typical walls is about bN (1 + c L/b). The recursion can show the
     drop delta log 2 only if the variance term cancels a contact term of relative size about l^2 L/b, to a
     relative precision of about delta log 2/(c l^2 L). That precision amounts to computing the box functional
     itself.
   - The way out is to give up one of the three features, which is then no longer this kind (section 4).
4. **O(4) is not affected**, because its twist is a global symmetry: the bond cost sees only angle differences, so
   no potential and no contact term occur (PROVED, section 3). Pure SU(2) Yang–Mills has no continuous global
   symmetry, only the centre. This is the structural reason, the same one behind (P2).

## 1. Check of referee section 6

**6.1 (proof).** Each step holds:
- Pure-gauge walls reduce to W = 1 with X' = Ad_{g(y)^-1} X. Here y is the end point of the link, and Haar
  invariance lets g be extended into the interior.
- The limit b -> infinity of H_c/b is the quadratic minimum, around the flat interior, which is unique up to
  interior gauge.
- With the sign alternating in x_1, the wall (1,2) flux is theta (2x_1 + 1).
- The cube argument: the six faces have total flux 0 to linear order, and Cauchy–Schwarz gives at least
  (flux)^2/5 on the other five.
- Disjointness: take every second cube in each of the three directions of the face, i.e. 1/8 of them.
- These give c theta^2 L^5 against N = theta^2 L^4, and the iteration then contradicts (S4).

**6.1 (numbers), CHECKED, cell4d.py.** Classical limit, theta = 1, centred x_1, ratio to the constant field.

| L | 2 | 3 | 4 | 5 | 6 | 8 |
|---|---|---|---|---|---|---|
| sign in all coordinates, wall plaquettes weight 1 | 6.296 | 11.721 | 17.776 | 24.171 | 30.773 | 44.342 |
| referee | 6.3 | 11.7 | 17.8 | 24.2 | 30.8 | 44.3 |
| same, no wall plaquettes | 0.667 | 0.883 | 1.379 | 1.885 | 2.396 | 3.423 |
| referee | 0.67 | 0.88 | 1.38 | 1.88 | 2.40 | 3.42 |
| sign in x_1 only (the proof's pattern), weights 1/2, 1/4 | 1.000 | 2.272 | 3.619 | 4.811 | 6.063 | 8.349 |

The last row divided by L is 0.76, 0.90, 0.96, 1.01, 1.04 for L = 3 to 8: linear growth, as the proof says.

**6.2 and 6.3.**
- (a) For a fixed X the flow W -> W e^(eta X) preserves Haar measure, so the Haar average of H is 0 and the sup
  is >= 0. A one-step inequality "for all l" therefore fails.
- (b) The floor must be on b h.
- (c) b is counted twice.
- 6.3: with weights 1/2 and 1/4 the constant field gives exactly L^4 (CHECKED: N/L^4 = 1.0000 for L = 2 to 8).
  With weight 1 it is (1 + 1/L)^2 (2.25 at L = 2, 1.2656 at L = 8).

## 2. The corrected statement (S4c)

**Covariant twist.** Fix a base point o of the wall and a spanning tree T of the wall graph. Write g_T(W) for the
gauge transformation that makes W equal to 1 on T. Put X_W = Ad_{g_T(W)^-1} X_const, where X_const is the
constant shape X_l = theta (x_1 - L/2) Y on direction-2 links, theta = L^-2.

**Lemma A (PROVED).** Two facts:
- X_{W^g} = Ad_g X_W, for gauge transformations g with g(o) = 1. A global rotation at o acts on Y.
- If W is flat, then g_T(W) does not depend on T, and H_c(W; X_W) = H_c(1; X_const).

*Proof.* The first holds by construction. For the second: a flat wall on the boundary of the 4-cell, which is
simply connected, is pure gauge, W = g g^-1, and g_T(W) = g^-1 up to the value at o. The reduction of 6.1 then
gives H_c(1; Ad_{g g^-1} X_const) = H_c(1; X_const). QED

So the family of 6.1 gives the flat value for every L, and (S4c) survives it.

**Wall class.** W_kappa(L) = walls with 1 - (1/2) tr U_p <= kappa on every wall plaquette. Put
h_kappa(L;b) = sup over W in W_kappa(L) of H_c(W; X_W)/(b N_L), with N_L = theta^2 L^4 (weights 1/2, 1/4).

**(S4c), GUESSED.** There are delta > (2/3) c1 = 0.2477, C, H_0, L_0, b_0 and kappa such that, for b >= b_0 and
L = 2^j L_0,

    h_kappa(L_0; b) <= 1 + C (log b)/b,
    b h_kappa(2L; b) <= max(H_0, b h_kappa(L; b) - delta log 2 + C/b).

**What else it needs, exactly:**
- **(N1) Tree independence.** The choice of T must not matter to the order used. For non-flat walls the
  transports along two trees differ by holonomies of size kappa^(1/2) per plaquette crossed. Not done.
- **(N2) Closure of the class.** (P3) writes H_box(W_out) as an average over the inner walls under the Wilson
  measure. Those walls lie in W_kappa only if kappa >= 3/(4b) (typical size, section 3). The tail
  P(W_in not in W_kappa), together with a bound on H_c outside the class, must be summable. Not done.
- **(N3) Consistency across cells.** Neighbouring cells share wall links, so one global field X on W_in is needed.
  Each cell then sees its covariant shape plus an offset potential theta x_cell, up to theta lL. On non-flat walls
  this offset is not a gauge direction (referee 5.3). Not done.
- **(N4) The variance gain** must beat the contact terms of section 3. Writing K_c for the contact part of
  H_c, the bound must be certified in the form Var(sum_c J_c) - E[sum_c K_c] >= delta log 2 b N - C. Not done;
  section 3 is why I think it cannot be done in this form.
- **(N5) Start value** at L_0: a perturbative (Schroedinger-functional-type) computation with integrated, rough
  walls. The literature value of the one-loop step is for smooth fixed boundaries (QUOTED from memory). Not done.
- **(N6) From b h <= H_0 to decay at the cell scale** (referee 7 (ii)). Coarse variables must be defined first.
- **(N7) From decay to the torus traces of the paper** (referee 7 (iii)).

## 3. Why the repair does not close: the contact term

**Lemma B, Stokes (PROVED).** Let X be an abelian-frame field on a face slice of side L whose (1,2) flux is theta
on every plaquette. Then sum over links of |X|^2 >= theta^2 L^4/32 for each slice, and
sum over wall links of |X|^2 >= c theta^2 L^5 over the L slices of a face.
*Proof.* Take the L/2 disjoint concentric square loops C_k of side 2k. Each has circulation theta (2k)^2 and
8k links, so Cauchy–Schwarz gives sum over C_k of |X|^2 >= 2 theta^2 k^3. Sum over k <= L/2. QED

So the potential must grow across the cell. In O(N) the twist e^(theta x_1 X) acts on spins by a global rotation:
- a bond perpendicular to x_1 is unchanged, since both spins rotate alike;
- a bond along x_1 sees the relative rotation e^(theta X) only.

Hence H <= b theta^2 per bond for every boundary configuration, rough or not (PROVED; this is item 2 of O4.md),
and no potential appears.

**Contact term (MODEL).** On a wall plaquette, or on a wall cube if wall plaquettes are not counted, the second
variation contains b |Z_p|^2 with Z_p = sum of the transported X_l. Z_p equals theta Y-tilde only if the
transport around p fixes the colour direction.
- If the holonomies of small wall loops do not commute, no unit field Y-tilde is covariantly constant.
- Every covariant X then pays about b (frustration) theta^2 x_1^2 per wall link.
- Summed with Lemma B: H_c(W; X_W) - H_c(1; X_const) is about c b kappa theta^2 L^5, i.e. h is about
  1 + c' kappa L.

**Frustration, CHECKED (frustration.py).** The set-up: a random SO(3) connection of angle phi on an n x n grid,
and the minimum over unit fields of sum |Y_x - R_xy Y_y|^2.

| connection | n = 8 | n = 16 | n = 32 |
|---|---|---|---|
| random, phi = 0.1 (min E per link / phi^2) | 0.794 | 0.928 | 0.926 |
| random, phi = 0.3 (min E per link / phi^2) | 0.667 | 0.767 | 0.858 |
| flat (pure gauge), n = 16 | | 3.6e-10 | |
| abelian (common axis), n = 16 | | 3.1e-13 | |

- **Linear theory.** It predicts the curl part of the connection: per link, 2 times the non-gradient fraction,
  which is 0.97 at n = 32. The measured values approach this from below as the minimisation converges. They are
  minimisation results, so in principle upper bounds; the linear value is the real lower bound to order phi^3.
- **No fall with size.** The frustration does not fall with n. It vanishes exactly for flat and for abelian
  walls, which is why U(1) and the flat example have no contact term.

**Typical walls.** At weak coupling <1 - tr U_p/2> = 3/(4b) at every scale, from d log Z/db in BOXNUMBER
Theorem 3 (QUOTED). So typical inner walls have kappa of order 1/b, and the contact term is about c L/b in units
of bN.
- In the recursion, the l^4 cells with their offsets (N3) give E[sum_c H_c] of about
  b N (1 + c l^2 L/b) (MODEL).
- H_box with smooth outer walls has no such term, so the variance must carry it.
- The gain delta log 2 is a relative fraction delta log 2/(c l^2 L) of it. At the scales that matter, L ~ e^(b/delta),
  that fraction is exponentially small. A lower bound on the variance that is good to this precision is the same
  as computing H_box, so the recursion gives no information beyond what it needs as input.

**What would make me wrong.**
- **An exact identity** expressing E[sum K_c] - Var(sum J_c) as a bulk quantity. That would remove the
  cancellation problem, and I would look for it in the Ward identity of the interior gauge invariance at the walls
  (GUESSED).
- **The order of the expansion.** The contact estimate is a local second-order expansion in the wall curvature
  (about kappa^(1/2) per plaquette) at b -> infinity. Each term is small, but their sum is large (c' kappa L).
  I have not shown that higher orders, or the fluctuations at finite b, cannot cancel the sum.
- **A full computation is missing.** The step from frustration to the classical H on a 4D cell with rough walls
  needs the cubic and quartic Yang–Mills vertices around the background; it is the natural next test.

## 4. Versions of another kind (not of this kind)

- **Smooth walls,** for example walls defined after a gradient flow. They have no lattice-scale roughness, but
  cells are no longer independent given them, so (P3) is no longer exact.
- **The Schroedinger functional itself:** smooth fixed outer boundaries and no inner walls. Its step scaling is
  the standard numerical route, with the one-loop drop (QUOTED from memory). It is a statement about one box,
  not a recursion of worst cases.
- **A twist that is a symmetry:** only the centre is available. That is the flux route of CORE.md, which is
  discrete and has no second derivative.

## Files

- `cell4d.py`: output in cell4d.log, 7 s, 51 MB.
- `frustration.py`: output in frustration.log, 7 s, 26 MB.

Both use numpy only and run one process each; they are run as `python3 -W ignore <script>` (the warnings are
spurious BLAS floating-point flags).
