# Referee report on box-number/sign/SIGN.md (version of 23 Dec, 02:27)

23 December 2026. Independent, adversarial referee: one AI session. **This report is itself not refereed.** SIGN.md was not edited.
Labels for my own conclusions: PROVED (I checked or redid the argument line by line), CHECKED (my own floating-point program, check_sign.py / check_sign.log), GUESSED. "Relative to X" means I did not re-referee X.

**Names.** The brief's "Theorem 2 (fixed n, large b)" is **Theorem 1** in SIGN.md. The brief's "(E') equivalent to a bounded P" is SIGN.md **Theorem 2**. I use the file's numbering.

## Verdict

**No false mathematical step found** in Theorem 1, Proposition 4, Theorem 3, Theorem 2 or the open-plaquette filter. Each is certified, under the conditions stated below.

Six places need new text. The replacement texts are in section 6.
1. **Theorem 3, the error term (a real slip).** The printed O(M^-4) is not what the argument gives: it gives O(M^-4 log M). This is harmless for Theorem 6.
2. **Theorem 3, the window citation.** It points to the wrong statement. The right one is TWO_CUTOFFS, answer 4 (B_PROOF 5.4).
3. **Theorem 2 and Verdict 1, "equivalent".** The equivalence holds only with a halving of the size and with the range b < b*(n) made explicit.
4. **Open-plaquette filter, wording.** "At every n" is checked only for n ≤ 16. "A proof must use the closed torus" says more than the example shows.
5. **Theorem 1, the quoted theorem.** Its hypotheses and the term-by-term differentiation should be written out (section 1). A_n exists, but its values are only CHECKED.
6. **Proposition 4, the hypotheses.** They should say that the boosts are real and that the statement is about the continuum.

## 1. Theorem 1 (weak coupling at fixed n). Certified: PROVED, relative to BOXNUMBER Theorem 3

**Algebra.**
- d log Z/db = 6V − E S, so dD/db = E_2n S − 16 E_n S. Equivalently dD/db = 96 n^4 [u_b(n) − u_b(2n)], since (2n)^4 = 16 n^4.
- With log ∫e^(−bS) = −α_V log b + log(log b + A + R(b)) + const, where α_V = (9V−3)/2:
  - b E S = α_V − 1/(log b + A) + O(b^−ε);
  - 16 α_n − α_2n = 16(9n^4−3)/2 − (9·16n^4−3)/2 = −45/2.
- Hence b dD/db = 45/2 + 16/(log b + A_n) − 1/(log b + A_2n) + O(b^−ε). **Correct.**

**Hypotheses of the quoted theorem, including the flat directions.**
- **The theorem used.** Let S ≥ 0 be real-analytic near the support of a C^∞ compactly supported amplitude φ on R^d. Then ∫ e^(−bS) φ has a complete expansion Σ_α Σ_{k ≤ d−1} c_{α,k} b^(−α) (log b)^k. The α are positive rationals in finitely many arithmetic progressions.
- **How it is proved.** By resolution of singularities, the local zeta function ∫ S^z φ is meromorphic with poles at negative rationals (Atiyah 1970; Bernstein–Gel'fand 1969). The Laplace form is then obtained by Mellin inversion. A textbook statement of exactly this Laplace case is in S. Watanabe, *Algebraic Geometry and Statistical Learning Theory* (2009), chapters 4 and 6 (from memory; chapter numbers not checked).
- **On the torus.** SU(2)^(4V) is a compact real-analytic manifold. S = Σ (1 − tr U_p/2) is a polynomial in the matrix entries, Haar measure has an analytic density, and a finite analytic atlas with a smooth partition of unity reduces the integral to the R^d case. **All hypotheses hold.**
- **The flat directions.** The theorem makes no assumption on the zero set of S. That set (the moduli of flat connections, singular at the 16 central points) may be non-isolated and singular. The flat directions decide only which α_0 and k_0 come first, and that is BOXNUMBER Theorem 3.
- **I rechecked Theorem 3's key step (PROVED).** On the 12 constant modes at a central point, take A_μ = a_μ n̂ + δ_μ with δ_μ ⊥ n̂.
  - S is quadratic in δ: Σ_{μ<ν} |a_μ δ_ν − a_ν δ_μ|² = |a|²|δ|² − |Σ a_μ δ_μ|² (Lagrange identity in each component of the plane ⊥ n̂).
  - Its kernel is δ_μ = a_μ w with w in that plane: 2 dimensions, tangent to the zero set. So S is non-degenerate in the 6 transverse directions, uniformly on |a| = 1.
  - Hence ∫ r^11 min(1, (b r^4)^−3) dr = b^−3 ((1/4) log b + O(1)): k_0 = 1, as claimed.

**Term-by-term differentiation.**
- **Why it holds.** Let J(t) be the density of the push-forward of Haar measure under S, so ∫ e^(−bS) = ∫_0^∞ e^(−bt) J(t) dt and −d/db of it = ∫ t e^(−bt) J(t) dt. The expansion comes from that of J(t) as t → 0+, which is Σ c' t^(α−1) (log t)^k. Multiplying by t gives the expansion of t J, and Watson's lemma, which allows logarithms, turns it into the term-by-term derivative.
- **The remainder.** R(b) = O(b^−ε' (log b)^k) gives b R'(b) of the same order.
- **Verdict.** Certified. The text should say this; replacement R1.

**Further checks.**
- *"45/2 alone needs only convexity" (PROVED).*
  - Let g be convex with g = φ + o(1), φ smooth. Difference quotients over [b, b ± δb] give b g'(b) = b φ'(b) + O(δ) + o(1)/δ.
  - Letting δ → 0 slowly gives b F_n' = 6Vb − α_V + o(1), and the 6V terms cancel in D. **Correct.**
- *A_n.* Existence follows from the expansion (PROVED). The table values come from a matching that is not written as a proof. They are CHECKED by SIGN at n = 1, and the formula values in the second-order table reproduce exactly (29.19, 26.01, 27.45 recomputed by me). Replacement R2.
- *Numbers.* The 11/(3π²) = 0.3715, e^(−10.7 b) and e^(2.69 b) of section 2 are consistent with b = 4/g² (PROVED by recomputation).

## 2. Proposition 4 (positive energy and boosts give ρ ≥ p). Certified: PROVED under its hypotheses

**The steps.**
- **Monotonicity.** −(B+s)(H−E0) + (y+s)P1 = −B(H−E0) + yP1 − s(H − E0 − P1), and H − E0 − P1 ≥ 0 by (Spec). Tr exp is monotone on self-adjoint operators, so the log trace does not grow. This holds up to o(L) where (Cov) is used; divide by L and let L → ∞.
- **Change of variables.** x = B − y and z = B + y give B = (x+z)/2 and B² − y² = xz. The shift sends z to z + 2s and keeps x, so ((x + k²z)/2) p(kl) ≤ ((x+z)/2) p(l).
- **The limit.** Divide by z/2. Then x/z = x²/l² → 0 gives k² p(kl) ≤ p(l). This needs only p finite. The constraint |y| < B holds throughout.
- **Thermodynamics.** With ρ = −p − l p'(l), l² p non-increasing ⟺ ρ ≥ p.
- **The ladder.** N(R) = R^d p(R), so the three rows (R p, R² p, R^d p non-increasing) follow from ρ ≥ 0, ρ ≥ p and ρ ≥ (d−1)p respectively. **Correct.**

**Hypotheses, adversarially.**
- **(Cov) has real y.** Tr e^(−BH + yP) is a state boosted with speed y/B < 1, not a twisted Euclidean torus (that would be imaginary y). The proof needs speeds tending to 1 (x → 0). So (Cov) is a real-time hypothesis, and does not follow from rotation symmetry of the Euclidean theory without analytic continuation (SIGN's own self-review says so).
- **It is a continuum statement.** On a lattice, P1 is an angle and e^(yP1) with real y is not defined.
- **(Spec) is used only through monotonicity.** "Up to o(L)" belongs to (Cov) and to this weak form of (Spec). Replacement R3.

**My numerical check (CHECKED).** For a free boson in 1+1 dimensions, mass 1, on a circle of length 4000:
- (1/L) log Tr e^(−BH + yP) = B p(√(B² − y²)) to a relative error of 7·10^−16 at five points, including y < 0 and y/B = 0.83;
- the planted version with prefactor √(B² − y²) in place of B is off by up to 81 per cent, so it is caught;
- the log trace is monotone under (B, y) → (B+s, y+s), and l² p(l) decreases on [0.2, 8].

## 3. Theorem 3 ((E') along the construction). Certified relative to TWO_CUTOFFS Theorem A, B_PROOF 5.4 and BOXNUMBER Theorem 6, with two corrections

**What holds.**
- **The sum identity.** Iterating Φ(n) = (D(n) + Φ(2n))/16 gives Φ(n) = Σ_{k<K} 16^(−k−1) D(2^k n) + 16^−K Φ(2^K n). The last term → 0 because 0 ≤ Φ = o(V) at fixed b (PROVED).
- **The tail bound.** D(2^k n) ≤ 256 P(2^(k−1) n) ≤ 256 (2^k − 1)^3 P(n) ≤ 256·8^k D(n), by BOXNUMBER Theorems 1 and 2. This is a lattice bound, uniform in b and N.
  - It justifies exchanging lim_N with Σ_k: dominated, since D_(β_N)(M/a_N) is bounded in N.
  - It gives a tail C 2^(−k0) D = C M^(−1/2) D at k0 = (1/2) log_2 M (PROVED).
- **Theorem A's conditions at the sizes 2^k M (CHECKED by me against TWO_CUTOFFS.md lines 14–15).**
  - C (2^k M)^4 a_K^(4/5) ≤ C M^(6−8) ≤ 1 for 2^k ≤ M^(1/2) and a_K ≤ M^−10;
  - 2^k M ≥ M ≥ C s_K.
- **The identity.** Φ_(b+)(n) − Φ_b(n) = E'(M) holds exactly on one lattice torus (as in Theorem 2), and Φ_oo(M;h) ≈ Φ_oo(M/L;h') − E'(M) follows with the sign as printed.
- **Theorem 6 with Φ in place of D.** Changes of the side act directly on Φ (convexity). The error term M^(−1/2) D_oo(M) ≤ 16 M^(−1/2) Φ_oo(M) is absorbed on the left for large M, and P ≤ D ≤ 16Φ (PROVED).

**Corrections.**
- **(T3-a) The error term.** Each of the about (1/2) log_2 M head terms costs 16^−k C (2^k M)^4 a_K^(4/5) = C M^4 a_K^(4/5) ≤ C M^−4, which does not depend on k. Their sum is C M^−4 log M, not C M^−4. Theorem 6 sums over geometric shells, so O(M^−4 log M) is enough. Replacement R4.
- **(T3-b) The window.** The sizes 2^k M are read on the trajectory of period M. TWO_CUTOFFS says that Theorem A "is uniform for |h − β̄| ≤ eps(M), which is the window that the periods R ≥ M need" (its answer 4, citing B_PROOF 5.4). That, not P1, is the statement that applies; with it the phrase about end points differing by C eps(M) is unnecessary. Theorem 6 works with the window 2eps(M), so Theorem 3 inherits the window question that BOXNUMBER's referee listed. Revision 1 there does not record its resolution, and I did not re-check B_PROOF 5.4. Replacement R4.

## 4. Theorem 2 and the claim "(E') is equivalent to a bounded P". Certified with precise wording

**The inequalities (PROVED, line by line).**
- **J is a difference of Φ.** J = Φ_(b*)(n) − Φ_b(n). This needs Φ absolutely continuous in b: F is smooth, and f = lim F/V is convex, hence locally Lipschitz, with f' = 6u(∞) almost everywhere. Here u_b(∞) should be defined as f'(b)/6, or as a one-sided derivative, rather than as a limit that might not exist at isolated b. Replacement R5.
- **The bound on Φ.** BOXNUMBER Theorem 1 gives Φ((2T)^4) ≤ 16 X(T) ≤ 16 P(T) ≤ 16 D(T). So Φ(n) = (D(n) + Φ(2n))/16 ≤ (17/16) D(n).
- **The first inequality.** P_b(n) ≤ D_b(n) ≤ 16 Φ_b(n) = 16 Φ_(b*)(n) − 16 J ≤ 17 D_(b*)(n) − 16 J.
- **The second inequality.** J ≥ −Φ_b(n) ≥ −16 P_b(n/2) for n even. **Both are correct.**

**The equivalence, adversarially.**
- **The two directions.** The two inequalities show the following, on a set R of pairs (b,n) with b < b*(n) and sup D_(b*(n))(n) < ∞:
  - sup_R J^− < ∞ implies sup_R P < ∞;
  - sup over R/2 = {(b, n/2)} of P < ∞ implies sup_R J^− < ∞.
- **What the condition b < b*(n) does.** It is essential. At fixed n and b → ∞, P_b(n) = (3/2) log b + ... is unbounded (BOXNUMBER Theorem 3), so a reading "for all b ≥ b_0 and all n" without b < b*(n) would make the right-hand side false. The text's "b* > b as above" contains the condition, but only implicitly.
- **When "equivalent" is exact.** When P is bounded on R/2 minus R. Those pairs are boxes of physical size between R_0/2 and R_0 on the trajectory, which the construction controls at fixed physical size (GUESSED that it does so uniformly; not shown in SIGN). "Equivalent" is therefore correct "for the ranges used" only with this halving made explicit. Replacement R5 covers SIGN Verdict 1, the "Meaning" paragraph and BOXNUMBER Revision 2, item 1.

**Pointwise form and its consequences (PROVED).**
- **(E') and (E).** u(n) ≥ u(∞) gives J ≥ 0. u(n) ≥ u(2n) for all n gives u(n) ≥ u(∞) wherever f' exists.
- **Monotonicity of D.** dD/db = 96 n^4 (u(n) − u(2n)) ≥ 0 gives D non-decreasing in b, hence the statements on D → 0 and on the rate.
- **A consistency check.** At fixed n, Φ_b(n) = (3/2) log b + log log b + O(1) (from Theorem 3 and f = 6b − (9/2) log b + O(1)). So u_b(n) > u_b(∞) at large b, consistent with the pointwise form.

## 5. The open-plaquette filter. Certified: CHECKED, independently

**Which quantity is tested.** On one open spatial plaquette with n periodic time steps there are 5 plaquettes per step, so dP/db = 10n [u(n) − u(2n)]. Its sign is exactly the sign of "smaller box, larger mean plaquette", with only the time doubled. So this is the right analogue.

**My program.** It is my own code (check_sign.py) and does not run filt.py.
- **The basis.** Class functions of the holonomy, in characters χ_0 ... χ_139.
- **The ingredients.** The link factors u_n and the matrix of e^(b cos θ) come from midpoint quadrature in θ with Haar weight sin²θ, with no Bessel routine. The u_n agree with power series of I_(n+1)/I_1 to 6·10^−17.
- **The transfer matrix.** T = K^(1/2) W K^(1/2), K = diag(u_n^4): 4 links.

**Results (CHECKED).**
| b | 0.5 | 1 | 2 | 3 | 4 | 8 | 16 | 32 |
|---|---|---|---|---|---|---|---|---|
| gap | 8.390 | 5.827 | 3.821 | 3.280 | 3.241 | 3.399 | 3.468 | 3.498 |
| sign of dP/db, n = 1, 2, 4, 8, 16 | + | + | + | + | − | − | − | − |

The claim "positive for b ≤ 2, negative for b = 4 to 32" is reproduced, and so are the gaps 3.24 → 3.50. The change of sign lies between b = 3 and 4, near the minimum of the gap.

**Independent analytic check (PROVED, and CHECKED).** At large b the problem becomes a discrete-time oscillator in the 3D Lie algebra:
- **Kinetic part.** Four links give the heat kernel e^(−(2/b)·n(n+2)), so the mass is b/4.
- **Spring.** It is b, from b(1 − cos θ) ≈ bθ²/2.
- **Frequency.** cosh ω = 1 + b/(2·b/4) = 3. The first class-function (s-wave) level is at 2ω = 2 arccosh 3 = 3.52549.
- **Comparison.** The gaps 3.4977, 3.5119, 3.5188, 3.5221 at b = 32 ... 256 extrapolate (linearly in 1/b) to 3.52553. So the 1/b approach to the oscillator is from below, and the gap rises.

This confirms SIGN's mechanism, with the correct limit: 2 arccosh 3, not the continuum value 4.

**Planted wrong statements, both caught.**
- "The gap tends to 4": the extrapolation is 0.474 away.
- A program with 2 links: it extrapolates to 2.6339 = 2 arccosh 2, as the oscillator with mass b/2 predicts, and is 0.89 away from the 4-link value.

**Adversarial remarks.**
- **"At every n".** It is checked at n = 1, 2, 4, 8, 16. For large n, dP/db ≈ −2n g'(b) e^(−n g) × (multiplicity) + smaller terms, so the sign is that of −g'(b). g increases on [4, 256] in my data and tends to its limit from below, so the claim holds for all n wherever g' > 0 there (CHECKED at sampled b, not proved).
- **"A proof must use the closed torus".** This excludes every argument that would also apply to this geometry: SU(2) Wilson action, time doubled, open spatial boundary. The missing property could be the periodic spatial directions (constant modes, as SIGN suggests). It could also be the spatial dimension, or the doubling in all directions. Replacement R6.

## 6. Exact replacement texts

**R1. SIGN Theorem 1, proof, sentence 2.** Replace "Then int e^(-bS) has a complete asymptotic expansion ... (QUOTED: resolution of singularities; Varchenko, Atiyah)." with:

> Then int e^(-bS) dU has a complete asymptotic expansion sum_alpha sum_(k <= d-1) c_(alpha,k) b^(-alpha) (log b)^k, alpha in finitely many arithmetic progressions of positive rationals. QUOTED: for S >= 0 real-analytic and a smooth compactly supported amplitude on R^d (Atiyah 1970, Bernstein-Gel'fand 1969: the zeta function int S^z phi is meromorphic with poles at negative rationals; Laplace form by Mellin inversion; e.g. Watanabe 2009). It applies here through a finite analytic atlas of SU(2)^(4V) and a smooth partition of unity. No hypothesis is made on the zero set of S, so the non-isolated and singular flat directions are allowed; they only decide the leading term, which is BOXNUMBER Theorem 3. Differentiation: int e^(-bS) = int_0^oo e^(-bt) J(t) dt and int S e^(-bS) = int_0^oo t e^(-bt) J(t) dt, J the density of S under Haar measure; both expansions come from that of J at t -> 0+ (Watson's lemma with logarithms), so the second is the term-by-term derivative of the first.

**R2. SIGN Theorem 1, after the statement.** Add:

> A_n exists by the expansion (PROVED). Its values in the table below are CHECKED, not proved.

**R3. SIGN Proposition 4, hypotheses.** Replace "Assume, for a large box of volume L, up to o(L): (Spec) H - E_0 >= |P_1|; (Cov) ..." with:

> Continuum theory on a spatial box of volume L. Assume, up to o(L) in the logarithms: (Spec) log Tr e^(-(B+s)(H-E_0) + (y+s)P_1) <= log Tr e^(-B(H-E_0) + yP_1) for s >= 0 and |y| < B (implied by H - E_0 >= |P_1|); (Cov) log Tr e^(-B(H - E_0) + y P_1) = L B p((B^2 - y^2)^(1/2)) for real |y| < B. (Cov) concerns real boosts, with speed y/B tending to 1 in the proof. It is not implied by Euclidean rotation symmetry without analytic continuation, and it has no lattice form, since P_1 is an angle there.

**R4. SIGN Theorem 3, proof.**
- Replace "(their end points differ from h by at most C eps(M), P1)" with:

  > (the sizes 2^k M are read on the trajectory of period M; Theorem A is uniform for |h - beta-bar| <= eps(M), which is the window that periods R >= M need, TWO_CUTOFFS answer 4 and B_PROOF 5.4; the window 2 eps(M) of Theorem 6 is inherited from there)

- Replace "errors 16^(-k) C (2^k M)^4 a_K^(4/5) <= C M^(-4) each" with:

  > errors 16^(-k) C (2^k M)^4 a_K^(4/5) = C M^4 a_K^(4/5) <= C M^(-4) each, C M^(-4) log M in all

- Replace "O(M^(-4) + M^(-1/2) D_oo(M))" with "O(M^(-4) log M + M^(-1/2) D_oo(M))".
- Add after "the tail is at most C D(M)/M^(1/2)": "(the same bound, uniform in N, justifies exchanging lim_N and the sum over k)".

**R5. SIGN Theorem 2 and its readings.**
- In Theorem 2, after "for almost every b", insert: "with u_b(oo) := f'(b)/6 (right derivative); f is convex, so Phi_b(n) is absolutely continuous in b".
- Replace the "Meaning" paragraph with:

  > *Meaning.* Let R be a set of pairs (b,n), n even, with b < b*(n) and sup over R of D_(b*(n))(n) finite (for n = R_0/a_N the construction gives such b*). Then sup over R of the negative part of J is finite if and only if sup over R of P is finite, up to one halving: the "only if" direction uses P at the pairs (b, n/2). So the two are equivalent on R when P is bounded on the pairs (b, n/2) outside R: boxes of physical size between R_0/2 and R_0. Without b < b*(n) the statement fails: at fixed n, P_b(n) grows like (3/2) log b.

- SIGN Verdict 1 and BOXNUMBER Revision 2, item 1: replace "equivalent to a bounded box number" or "equivalent to a bounded P for the ranges used" with:

  > equivalent to a bounded box number on the ranges used, up to one halving of the size (Theorem 2 and its Meaning paragraph)

**R6. SIGN section 3, "Where the sign fails".**
- In the table, replace "negative for b = 4 to 32 at every n" with "negative for b = 4 to 32 at n = 1, 2, 4, 8, 16 (for large n the sign is that of -dg/db, g the gap, which rises on [4, 256])".
- In the reading, after "the gaps RISE with b", add: "to the discrete-time oscillator value 2 arccosh 3 = 3.5255 (mass b/4 from four links, spring b)".
- Replace "So the sign does not follow from the group and the action link by link: a proof must use the closed torus." (Verdict 5) and "Any argument that would also apply to an open box is therefore excluded." with:

  > So the sign does not follow from the group and the action alone: an argument valid also for one open plaquette with the time doubled is excluded. A proof must use a property this geometry lacks: periodic spatial directions (constant modes) are the obvious candidate; spatial dimension and doubling in all directions are others.

## 7. Outside the brief

BOXNUMBER Theorem 5 prints b_1 = 11 C_A/(24 π²) "(SU(2): 0.3715)". The formula gives 0.0929, the coefficient of 1/g². For b = 4/g² it should read b_1 = 11 C_A/(6 π²), which is 0.3715 for SU(2). The number is right and SIGN uses it correctly, so nothing in SIGN depends on this misprint (PROVED by recomputation).

## 8. Files

check_sign.py, check_sign.log (RESULT OK): numpy only, 2 s, 66 MB.
- *Planted and caught.* The (Cov) prefactor √(B²−y²); the gap limit 4; the 2-link transfer matrix.
- *My own slip.* My first run failed its sanity line because I had remembered I_2(2)/I_1(2) wrongly as 0.431766. The value is 0.433127, now computed from the power series inside the script.

Nothing is running, and nothing was committed or sent.

## Correction (23 Dec, after the coordinator's reply)
Section 7 is withdrawn. BOXNUMBER uses C_A with the inner product -tr(XY)/d_rho, so C_A = 8 for SU(2). Then 11 C_A/(24 pi^2) = 0.3715: there is no misprint. With C_A = 2 the same number reads 11 C_A/(6 pi^2). I did not check the convention before calling it a misprint. BOXNUMBER now states the convention.
