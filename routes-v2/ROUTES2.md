# ROUTES2: what can replace the two-ended plan

Lane routes-v2, 23 Dec 2026. Follows ../two-ends/TWO_ENDS.md (Revision 2) and ../two-ends/remainder/REMAINDER.md. SU(2), four dimensions, b = 4/g^2, weight exp(b sum s_p), s_p = tr U_p/2, u_b(n) = mean s_p on the torus n^4, P and D as in ../paper/PAPER.md and ../box-number/BOXNUMBER.md.
PROVED = full argument here, **NOT REFEREED**. MEASURED = Monte Carlo, one program, one author. QUOTED, ESTIMATE, MODEL, OPEN as marked. No novelty is claimed. **The mass gap is not proved, and no route below proves it.**
*Open statement* = PAPER 7.1, form 1: one box of one physical size passes on all fine enough lattices.

## 0. Verdict

1. **We found no route that is both sufficient for the open statement and easier than it.** Every sufficient route we examined contains the same step: control of the theory over a range of scales in which nothing is small.
2. What is left, ranked by what can still be proved and by whether it speaks about the continuum:

| Rank | Route | What it gives if finished | Reaches the open statement? | Test today |
|---|---|---|---|---|
| 1 | **Box number from the weak side**: the sign of one local observable, (E) of BOXNUMBER | P bounded at all physical sizes in the continuum (now: P <= const R^3) | No. A strictly weaker theorem about the same theory | sign holds in every case tested; PROVED for the O(N) model at N = infinity |
| 2 | **Rehearsal in three dimensions** | a mass gap of continuum SU(2) in 3D, relative to the text of Sussman and Alpoge | No, another theory. It is the only place where the two ends are a few steps apart | not run; tests named |
| 3 | **Certified boxes** | lattice gap for b up to about 1.2 or 1.3 | No, and it cannot (section 3.3) | **negative beyond 1.3**: numbers in 4.1 |
| 4 | **Response lemma** (compare box numbers, not actions) | removes one of three missing pieces of any comparison of two theories | No, a lemma and not a route | the version with measures in place of actions is already excluded by REMAINDER |

3. **Certified boxes cannot be the main line up to b = 2.3.** Test 4.1: on the slice 3^3, with a better tail bound (Lemma 1), one must keep 10^8 to 10^12 spin-network states at b = 1.3, 10^12 to 10^16 at 1.5 and more than 10^25 at 1.9; a contraction layer by layer needs a bond of about 10^11 already at 1.5. At size 4, b = 2.1, the mean label sum is already 47.
4. Dropped, each with its reason in section 5: bounds by Migdal-Kadanoff decimation, pointwise convexity of a renormalised potential, rigorous sampling, tensor contraction with certified error, other actions, a gap along a subsequence, a gap for almost every coupling, paths through Higgs or twisted phases.

## 1. Intuition

- *What the open statement asks.* P(R) counts the states that matter at temperature 1/R in a box of side 2R. It is large for small R and should fall below 0.058 near R = 2.1 in units of the string tension. Between the scale where expansions in g^2 are explicit and that size the coupling is of order one.
- *Why computation alone cannot do it.* The statement is about b -> infinity with T = R_0/a growing like e^(2.69 b). A certified box is one point (T,b). It becomes a statement about the continuum only through a comparison of cutoffs with explicit constants, and that comparison is the missing half.
- *Which quantity is robust.* REMAINDER showed that the action of the block fields is hard to describe while a long-distance observable hardly moves. So one should look for statements about one number on two boxes. (E) is of this kind: no block action, no sup norm, no factor of the volume.
- *Extremal examples.* Photons (E = 0, P constant), a theory that is free at large distance (E < 0, P grows like log log R, MODEL), 2D Ising just above K_c (D rises by 0.08 to 0.14).
- *Units.* P, D, E are numbers; n in lattice steps; label sums count doubled spins on the links of a slice.

## 2. Filters used

A route is dropped if its key statement would also hold for one of these: U(1) at weak coupling; theta = pi (CORE); the pattern with strengths 0 and b (CORE Theorem A); the action b((1+s)/2)^P with large P (VARIANCE, quoted theorem); five dimensions (WILSON_FORM Revision 1); thin boxes (SEEDS 2). A route is also dropped if it needs an error per site times the volume (TWO_ENDS section 3), or a bound at every field (CURVATURE Revision 1, MATRIX Theorem 4).

## 3. The routes that are left

### 3.1 Rank 1. The box number from the weak side
**Statement wanted (E).** Along the couplings of the construction, D(M) = D(M/L) - E(M) + O(M^-4), E(M) = 96 n^4 int_b^(b+) [u_b'(n) - u_b'(2n)] db' (BOXNUMBER, Theorem 5, one internal referee, relative to the construction). Show that the negative parts of E are summable over scales. Sufficient: u_b(n) >= u_b(2n) for all b >= b_0 and all n.
**What it gives.** D and P bounded at all physical sizes (BOXNUMBER, Theorem 6). A first, weaker goal has content too: E(M) >= -C at every scale gives P = O(log R); proved now is R^3.
**Known.** Positive in the perturbative range of R (MODEL) and at strong coupling to leading order. Finite n at b -> infinity: dD/db = 22.5/b + 15/(b log b) (BOXNUMBER, Theorem 3). False in general (2D Ising). New here:
> **Proposition 4 (PROVED).** O(N) model at N = infinity (saddle-point equation), any dimension d, any b > 0, n >= 2: u_b(n) > u_b(2n).
> Proof. With weight exp(b N sum s.s') the saddle is b = G_n(0;m_n^2), G_n the lattice propagator on the torus, and u_b(n) = 1 - (1/b - m_n^2)/(2d). By the sum over images G_n(0;m^2) = sum over w in Z^d of G_inf(nw;m^2), all terms positive. G_2n contains only the terms with w even, so G_n > G_2n at equal m. Both decrease in m^2, so m_n > m_2n. QED

*Meaning.* The field has a continuous symmetry and one length; closing the box only adds returning paths, which raise the mass. Ising fails because the ordered phase has two states and D comes to 3 log 2 from above.
**Missing inequality.** 96 n^4 int_b^(b+) [u_b'(n) - u_b'(2n)] db' >= -nu_j with sum nu_j finite, uniformly for n = R/a, b large.
**Why the filters do not kill it.** It is true for photons (E = 0) and allowed at theta = pi, so it is no hidden form of the gap; it must fail in theories that are free at large distance, so a proof has to use the pure gauge content or the direction of the running. A first-order transition in b at finite b (large P, SU(N) with N >= 5) violates the sign near that coupling; so ask for it only from some b_0 on.
**What it does not give.** To pass the test one needs E(M) >= c > 0 as long as D is above the threshold. That is (S_q) of ../weak-target/TARGET.md, equivalent to the open statement; the positivity version of transport is handled elsewhere and left there.
**Test.** Section 4.2: sign on the closest solvable relatives (O(3), O(4) in two dimensions) and on 4D SU(2) at n = 3 and 6. One clear negative value at large b would remove the pointwise form.
**Next, in order.** (1) First 1/N correction to Proposition 4 on the torus: is the sign stable uniformly in n? (2) 2D O(4), where a gap with sharp mass bounds is available (../ladder/o4, quoted): prove (E) there at all sizes. (3) E(M) >= -C for 4D from the bound on the energy density in one direction, which has a sign (OBSERVABLE 1.3).

### 3.2 Rank 2. The two ends in three dimensions
**Statement.** One box inequality for 3D SU(2) at one fine enough lattice. Sussman and Alpoge derive the continuum theory, one vacuum, a gap and an area law from it, and say that one cutoff decides, with explicit margins (WATCH I8, not checked by us).
**Why it is structurally different.** In 3D b doubles when the spacing is halved. From b = 665, where our explicit pieces in 4D start, down to b = 2 there are 8.4 halvings, against about 2570 in 4D; from b = 12 to 2 there are 2.6, against about 37 to 39. The upper end exists: boxes are certified for b <= 2 (Francescato, WATCH I2). Corrections in the cutoff are powers of 1/b, not logarithms.
**Size of the certified end.** The test passes when the larger side is about 3.3 in units of the string tension (WATCH I8); with sqrt(sigma) = 0.335 g^2 (from memory) this is T of about 1.2 b: 3 at b = 2, 5 at b = 4, 10 at b = 8 (ESTIMATE).
**Missing inequality.** For one b_* that a certified box can reach (4 at most): |P(T;b_*) - P_continuum| < 0.069 - P(T;b_*), with explicit constants. Today nobody we know of has an explicit b_*.
**Cheapest tests.** (1) Read Theorem BM of the 3D text and evaluate its cutoff for the best constants: if b_* is above 100 as printed, the route needs its own comparison. One hour, no computation. (2) Run REMAINDER's program in 3D at b = 2, 4, 8: remainder of one step and response of P. A few hours. If the response of P is above 0.02 at b = 4, drop the route.
**Why it matters for 4D.** It would show whether a join through a coupling of order one can be made rigorous at all. In 4D the same join is needed about 40 times in a row.

### 3.3 Rank 3. Certified boxes at growing size and coupling
**What it can give for the whole problem.** A lattice gap at fixed b, on a longer interval. Nothing about the continuum: the comparison of cutoffs is not touched, and at any coupling where it could start (b above 10) the box has more than 10^9 sites a side.
**Known.** b <= 0.85 at T = 2 (../seeds/v2/SEEDS2.md, 23 Dec, being refereed; 0.77 in SEEDS). Ceilings of the test itself: b = 1.3 to 1.4 at T = 2, about 1.9 at T = 3, 2.1 at T = 4, 2.25 at T = 6 (EVIDENCE).
**An improvement of the tail bound.** SEEDS bounds everything above a label cut by u^(R+2) times int W^2, which counts all plaquettes of the slice.
> **Lemma 1 (PROVED).** Slice transfer operator T = K^(1/2) W K^(1/2), K diagonal in spin networks with eigenvalue prod u_(n_l)(b), W >= 0 multiplication, u_n = I_(n+1)/I_1, P = projection on label sums at most R, R_0 = next label sum, b' > b. Then for every integer n >= 1
>   **(Tr T^n)^(1/n) <= (Tr (PTP)^n)^(1/n) + z^(-R_0) Z(b',b)^(1/n),**
> where Z(b',b) = trace of T^n with coupling b' on the time plaquettes (normalised weights) and z is any number with z^k u_k(b) <= u_k(b') for all k >= 1 (z = u_1(b')/u_1(b) works in all cases computed).
> Proof. W^(1/2) K W^(1/2) = X + Y, X = W^(1/2) P K W^(1/2) >= 0 and Y the same with Q = 1 - P. The Schatten norm is subadditive: (Tr T^n)^(1/n) <= ||X||_n + ||Y||_n, and Tr X^n = Tr (PTP)^n. On the range of Q the label sum is at least R_0, so Q K <= z^(-R_0) K', K' the operator with u_k(b') in place of u_k(b). Hence 0 <= Y <= z^(-R_0) W^(1/2) K' W^(1/2), and Tr A^n is increasing on positive operators. QED

The same holds in each flux sector. In Lemma 1 only a rough bound on Z(b',b) is needed (within a factor e^2 or so); such a bound is not supplied here.
**Missing.** (a) A rigorous rough bound for Z(b',b). (b) The matrix elements between kept states: expectations in the 3D theory on the slice. (c) A lower bound for log Z((2T)^4) correct to about 10^-3, from a trial vector on 192 links (T = 2) or 648 links (T = 3).
**Test.** Section 4.1. **Result: T = 2 can perhaps be pushed to 1.2, at most 1.3 (SEEDS2 has the same estimate). T = 3, needed only for b > 1.3, is out of reach there for both schemes we know:** listing the states of the slice, and the contraction layer by layer proposed in SEEDS2, section 9.
**Other algorithmic ideas for b = 2.3, all negative.** *Signs and convergent expansions:* end between 0.8 and 1.2 (CERTIFICATE2). *Tensor contraction:* a cut link carries label 1 or higher with probability 0.38 at b = 2.3, w = 3 (0.13 at 1.9), each with (n+1)^2 states, so the bond dimension grows exponentially with the area of the cut; no certified truncation error is known for such networks in 4D (WATCH I7). *Rigorous sampling:* section 5.

### 3.4 Rank 4. Response of the box number instead of the size of the remainder
**Statement wanted.** Two pairs of densities on the boxes B_1, B_2 whose logarithms differ by a sum of local terms r_x with mean square at most eps^2: |log P - log P'| <= C eps with C of order 10 and not 16 T^4.
**What can be proved, and why it is not enough.**
> **Proposition 2 (PROVED).** Let K, K~ be symmetric kernels >= 0, P(K) = 2 log Tr K^2 - log Tr K^4, J = K^2/Tr K^2 the joint law of two opposite slices of ONE torus, A = int (J J~)^(1/2). Then |e^(-P/2) - e^(-P~/2)| <= 2 (2 - 2A)^(1/2).
> Proof. Normalise K and K~ to Hilbert-Schmidt norm 1. Then e^(-P/2) = ||K^2||_2, ||K - K~||_2^2 = 2 - 2A, and ||K^2 - K~^2||_2 <= 2 ||K - K~||_2. QED

This needs no constant per site, no volume factor and no action: only the law of two slices. But from P~ = 1/92 to P = 1/46 it allows 1 - A of 3.7 x 10^-6, that is a variance of log(J/J~) of about 3 x 10^-5 for the whole box, while REMAINDER finds changes of 0.26 (rms) when ONE link moves at b = 2.3. So comparing measures fails for the same reason as comparing actions. Only the first-order response is small.
**Missing inequality.** |<r>_(B_1) - <r>_(B_2)| <= C eps P/T^4 for local r, along the whole interpolation: an excited state changes a local mean value only near the excitation. For r = s_p this is the flow inequality of ../gap-flow. No proof is known to us; positivity gives the bound with the volume.
**Filters.** At fixed small T it is not killed; as a statement uniform in T it is false for 2D Ising near K_c.
**Cheapest test.** P itself (not a stand-in) for the exact block theory and for the 16-term list at T = 2, b = 2.1, by integrating dP/db: about 10 to 20 core hours. If log P differs by more than 0.5, the lemma has no use at the meeting point.
**Cost if true.** It would still leave about 40 steps without a small parameter. So it is a lemma, not a route.

## 4. Tests run

### 4.1 How many states does a certified box need? (elec.log, tail.log, tail_eval.log)
*Exact state in the electric basis (MEASURED).* E = sum of the labels over the links of the slice w^3 in Tr T^(2w)/Z; p_0, p_1 = probability that a link has label 0, 1. Errors on mean and variance below 1 per cent for b >= 1.3.

| slice, power n | b | mean E | st. dev. | p_0 | p_1 |
|---|---|---|---|---|---|
| 2^3, 4 | 0.77 / 1.0 / 1.3 | 0.019 / 0.081 / 0.39 | 0.28 / 0.57 / 1.26 | 0.999 / 0.997 / 0.984 | 0.001 / 0.003 / 0.016 |
| 2^3, 4 | 1.6 / 1.9 / 2.3 | 1.45 / 4.75 / 10.8 | 2.4 / 4.0 / 4.6 | 0.94 / 0.81 / 0.60 | 0.06 / 0.18 / 0.35 |
| 3^3, 6 | 1.0 / 1.3 / 1.6 | 0.26 / 1.16 / 3.85 | 1.0 / 2.2 / 4.0 | 0.997 / 0.986 / 0.953 | 0.003 / 0.014 / 0.047 |
| 3^3, 6 | 1.9 / 2.3 | 10.8 / 34.6 | 6.7 / 9.0 | 0.87 / 0.62 | 0.13 / 0.34 |
| 4^3, 8 | 1.9 / 2.1 | 25.2 / 46.9 | 10.1 / 13.2 | 0.87 / 0.77 | 0.12 / 0.22 |

*Cut needed.* Label sum up to which states must be kept so that the last term of Lemma 1, relative to (Tr T^n)^(1/n), is below 5 x 10^-3 and below 3 x 10^-4. Z(b',b) MEASURED, best b'. The box number needs about 10^-4 to 6 x 10^-4, because errors are multiplied by about 32 (T = 2) or 48 (T = 3) on the way from the small slice to P. "Old" = u^(E) c^(plaquettes) <= 5 x 10^-3, c = c_0(2b)/c_0(b)^2, without volume factors. States = number of gauge-invariant spin networks at that label sum (saddle point; checked at 2^3: 10^5.8, 10^6.9, 10^7.9, 10^8.9 at E = 10, 12, 14, 16, exact 10^5.78, 10^6.84, 10^7.85, 10^8.82 in SEEDS2).

| slice | b | old cut | Lemma 1, 5e-3 | Lemma 1, 3e-4 | states at these two cuts |
|---|---|---|---|---|---|
| 2^3 | 0.77 | 4 | 4 | 6 | <= 10^3.7 |
| 2^3 | 1.0 | 6 | 6 | 8 | 10^3.7, 10^4.8 |
| 2^3 | 1.2 | 8 | 8 | 12 | 10^4.8, 10^6.9 |
| 2^3 | 1.3 | 10 | 10 | 14 | 10^5.9, 10^7.9 |
| 2^3 | 1.4 | 12 | 12 | 16 | 10^6.9, 10^8.9 |
| 3^3 | 1.0 | 16 | 8 | 12 | 10^4.7, 10^7.3 |
| 3^3 | 1.3 | 27 | 14 | 19 | 10^8.6, 10^11.7 |
| 3^3 | 1.5 | 37 | 20 | 26 | 10^12.4, 10^15.9 |
| 3^3 | 1.7 | 49 | 29 | 37 | 10^17.6, 10^22.1 |
| 3^3 | 1.9 | 62 | 43 | 51 | > 10^25, 10^29.3 |

*Reading it.* Symmetry (8 x 48 at 2^3, 27 x 48 at 3^3, and flux sectors) removes 3 to 4 decades. So 2^3 is possible in size up to about b = 1.2 or 1.3, where the test ends anyway. For 3^3 Lemma 1 halves the cut, which divides the number of states by 10^8 to 10^10 against the old bound, but at b = 1.3, where this slice would first be needed, 10^8.6 to 10^11.7 states remain, with a block between them. 
*Layer by layer (layers.py, layers.log).* SEEDS2, section 9 proposes a label cut in each 3 x 3 layer of the slice 3^3: about 14 at b = 1.5 and 20 at 1.9. The bond of such a contraction is the set of layer states with an open spin at every site. Their number (saddle point; checked on 2 x 2 against exact counts, 10^4.60 for 10^4.55) is 10^9.0, 10^10.3, 10^11.6, 10^14.8 at label sums 10, 12, 14, 20. So this scheme does not remove the wall either.
**The line ends at b of about 1.3.** The wall is not the loss in the bounds: at b = 1.9 the exact state itself has E = 11 +- 7 on 3^3, and at size 4, b = 2.1, E = 47 +- 13. Any method that lists electric states meets it. (The link labels themselves carry little entropy at b = 1.6, about 0.25 per link, so a different, adapted basis is not excluded; none with a proved tail is known to us.)

### 4.2 The sign of u_b(n) - u_b(2n) (sign.log, filters.log F4)
dD/db is 2^d d n^d [u_b(n) - u_b(2n)]; negative at large b would refute the pointwise form.

| Model | points | result |
|---|---|---|
| 2D O(4), n = 4, 8, 16, 32, b = 1 to 3.5 | 20 | positive wherever it is resolved; at n = 32: 6.0(1.6), 6.5(1.1), 2.2(7) at b = 2, 2.5, 3.5 |
| 2D O(3), same n, b = 1 to 2.5 | 20 | the same; at n = 32: 5.1(1.6), 17.6(1.4), 4.8(1.2), 2.7(7) at b = 1.4, 1.6, 1.8, 2.5 |
| 4D SU(2), n = 3 | 6 | 69.5(1.2), 151.9(1.0), 61.7(9), 25.7(4), 14.7(3), 7.5(2) at b = 2, 2.2, 2.4, 2.8, 3.5, 5; the limit formula gives 6.4 at b = 5 |
| 4D SU(2), n = 6 | 2 | 90(13), 51(5) at b = 2.3, 2.6 |
| N = infinity, 2D, n = 2 to 64, b = 0.05 to 10 | 63 | >= 0 up to rounding, as proved |
| planted: 2D Ising, exact values 1.397, 0.659, -0.066 | 3 | 1.383(49), 0.72(14), **-0.073(9)**: the program does see a wrong sign |

Of the 40 points in 2D, 33 are positive by more than 3 standard errors and none lies more than 1 standard error below 0; the three negative values (-0.5(5), -0.7(1.1), -0.9(1.3)) are at b = 1, n = 16 and 32, where the box is far larger than the correlation length and the true value is near 0. **The sign survives. This is evidence at small n, not a proof, and it decides nothing at large R.**

### 4.3 Quick filters (filters.py, filters.log)
- *F1, Migdal-Kadanoff in d = 4.* The upper bound for (log Z)/site at b = 2.3 is too large by at least 0.41; P allows about 10^-6. As a flow: SU(2) reaches strong coupling in 8 steps from b = 2.3. U(1) at b = 1.2 to 2 does not move visibly in 2000 steps, so the numbers do not show the quoted failure for U(1) (../gap-routes/ROUTES.md); the reason for dropping the route is the loss per site.
- *F2, frustrated background.* Section 5, item 2.
- *F3, unknown staples.* The probability that one heat-bath step forgets six unknown staples is e^(-6b)/w(6b): 0.52 at b = 0.1, 1.3 x 10^-3 at 0.77, 2 x 10^-10 at 2.2.

## 5. Dropped, with the reason

1. **Block theory without an action, by bounds on partition functions (Migdal-Kadanoff, Tomboulis).** Loss 0.41 per site or more at b = 2.3 (F1). An interpolation that makes the bound exact moves the difficulty into a parameter that depends on the box; for the flux ratio this is the known objection of Ito and Seiler (quoted). No easier than the open statement.
2. **A lower bound on the Hessian of the renormalised potential V_t(V) = -log int e^(bS(U)) prod p_t(U V^-1), at all t (multiscale Bakry-Emery).** Attractive because it is one-sided, local and without a volume factor. It asks for the bound at EVERY background V. Take V with all plaquettes -1. F2: for kappa/b = 1 to 12 (kappa of order 1/t) the best U is not central and breaks the constant conjugations completely. In four dimensions at large b one expects long-range order there (MODEL), so the covariance, and with it the negative part of the Hessian, grows with the volume. Same failure as CURVATURE Theorem 3 and MATRIX.
3. **Rigorous sampling with a proved error probability.** There is a clean one-sided statement. *Proposition 3 (PROVED).* Take two independent exact samples of the torus n x w, cut both at one time slice, glue them crosswise into one torus 2n x w, X = new weight/old weight. Then E X = Z(2n;w)/Z(n;w)^2 = e^(-P), and from N independent pairs P <= -(1/N) sum log X_i + (1/N) log(1/delta) with probability at least 1 - delta (Markov for the product). So only exact samples of ONE torus are needed. But no exact sampler is known to us beyond strong coupling: coalescence from unknown surroundings needs F3 close to 1, that is b far below 0.1, and the proved mixing times we know are exponential in the volume. The outcome would be a statement about one lattice, true up to an error probability and up to the random numbers: evidence with a known error, not a theorem, and nothing on the continuum.
4. **Loop equations with positivity.** Rigorous windows for the plaquette exist, but P at T = 2 to 4 needs differences of plaquettes right to 10^-6 to 10^-7 (96 T^4 times the difference must be below 0.01).
5. **Another action.** The continuum statement would need the whole construction again for that action; what is available is tied to Wilson's. Actions with solvable slices are direction-dependent (excluded here). Heat-kernel or improved actions change T*(b) by a factor, not the problem. An action for which lattice effects make the test harder on coarse lattices would let one coarse box decide by a sign; for Wilson the sign is the wrong one (at b*(2) the box 4 passes by many orders of magnitude, EVIDENCE), and no monotonicity in the spacing is known for any action.
6. **A gap along a subsequence of spacings.** In the continuum this is no weakening: at fixed physical size the box number converges (relative to the construction), so a subsequence is the whole sequence. On the lattice, "a gap for some b_k -> infinity" is false for U(1), so soft arguments cannot give it. One single coupling suffices already in the finite form of transport (PAPER 7.2), at b_K of at least about 10^(2.5 x 10^9) with the present schedule.
7. **A gap for almost every coupling.** From a bounded D and the sign (E) one gets, by Fatou, liminf of 96 n^4 [u_b(n) - u_b(2n)] < infinity along dyadic n for almost every b. U(1) has this too. No gap follows.
8. **Paths of theories: Higgs phase to pure gauge theory; small twisted torus to large torus; centre-stabilised small circle to infinite circle.** Passing the test is an open condition on every path. That it cannot be lost on the way is the transport statement again, now without a rung where anything is known. Handled elsewhere, left. (The twisted small torus itself has a gap, relative to the construction: ../corridor. That is a weaker target already reached, and it does not grow to large size.)
9. **Longer lists, one-link integral as a term, last fluctuation field kept** (REMAINDER, next attacks 1 and 2). Each improves the remainder. None removes the steps without a small parameter; Proposition 2 shows that the mean-square remainder would have to be more than 1000 times smaller than the measured one.

## 6. What we would do next

1. Route 3.1: the 1/N correction, then 2D O(4). It is the only item that is weaker than the open statement, about the right theory, and not excluded by a filter.
2. Route 3.2, test (1): read the 3D text for its explicit cutoff before anything is computed.
3. Route 3.3: stop at T = 2. Going from 0.85 towards 1.2 (../seeds) lengthens the interval of a lattice gap and has its own value; it does not approach the open statement. Do not start T = 3 with the present schemes.
4. Say openly in the paper that the middle range has no method, ours or others', and that certified boxes do not approach it.

## 7. Self-review

- "No route is easier" is a statement about the routes we examined, not a theorem.
- Lemma 1: the condition on z was checked in floating point for k <= 40, b from 0.1 to 3 and b' up to 5b (210 pairs, no violation), not proved; if it fails, take z = min over k of (u_k(b')/u_k(b))^(1/k). Z(b',b) is measured, not bounded. The factors 32 and 48 are the count of doublings in SEEDS 4.4 and are rough.
- The table of states counts all label configurations and intertwiners; an adapted basis could need fewer. We know no such basis with a proved tail.
- 4.2: the pointwise sign is tested at small n only. The range that matters is n = R/a with R large, which no simulation reaches at large b.
- Proposition 4 is a statement about the saddle-point equation, not about finite N.
- 3.2 rests on texts of others that we did not check and on one number from memory.
- One author, one program for each number; the 4D update code is the one of ../evidence. At times two of our single-threaded programs ran at once.

## 8. Files
r4.c (4D: cubes, electric labels, two couplings), on2d.c (2D O(N)), tail.py, layers.py, filters.py, run.sh (Monte Carlo runs; needs BIN = a directory outside this folder for the programs; `run.sh elec` also repeats elec.log), elec.log, tail.log, tail_eval.log, layers.log, sign.log, planted.log, filters.log. The line for 2D Ising in sign.log is too noisy to show the sign; planted.log has the resolved cases. Nothing running, nothing committed.

## Revision 1 (23 Dec 2026, coordinator)
**Rank 2 (three dimensions) is downgraded.** "About 3 halvings from b = 12 to 2" assumed a weak-coupling threshold of 12, which nobody has. A reading of Theorem BM in the text of Sussman and Alpoege (by a second session, on another model; not refereed) finds that, with its printed constants, one cutoff decides only at a lattice coupling above 10^(1.4 x 10^11), about 5 x 10^11 halvings from the range b <= 2 certified by Francescato, who himself calls the gap between the two astronomically large. The box number and nearly the same threshold are used on both sides, so the logic would join. What is missing, largest first: a comparison of cutoffs with usable constants near b = 2 to 10; certified boxes along a fixed physical side; losses in the shape of the boxes; outside review of the construction.
