# Referee report on response/RESPONSE.md (first version, 23 Dec 2026): Theorems G, V, K and Lemmas D, W, H

23 Dec 2026. One internal referee (an AI agent). This report is NOT REFEREED itself.
Marks: PROVED = full argument here or in RESPONSE, rechecked line by line. CHECKED = floating point, scripts in this folder. GUESSED = no argument.
Findings: ERROR (a false statement), GAP (a missing hypothesis or step), WORDING, REMARK. Theorems C, L, T and the numbers of sections 5 and 7 were not refereed, except where noted.

## 0. Verdict

1. **No ERROR in G, D, W, K, H or the main statement of V.** Each proof was rechecked step by step. G, D and W were also checked numerically: on random positive matrices, and on exact 2D Ising transfer-matrix spectra (section 6).
2. **One GAP:** the refinement in Theorem V. The claim |d log P/ds| <= 2^(1/2) A needs room at both ends of the path. Without room it is false, and the slope is unbounded. The sharp form is A coth(A r) (section 2).
3. **Theorem K is right as stated.** The arithmetic and the translation into form 2 of the paper check out: (J log 2 + Sigma)/b < 4.0376, 0.347, 0.0858 and 0.231. The constant is s = about L(690 + 480 Sigma).
4. **The hypothesis (E_j) is much broader than the proof uses:** one time per step, large cubes only. It can be stated for integer times. A weaker replacement is given in section 4.
5. **The honest answer to the main question: (E_j) is STRONGER than form 2, and it is not weaker than form 3.**
   - At large time, each single (E_j) already implies E_1(A_j; 2w) >= (e^(-eps_j)/2) E_1(A_(j+1); w) at every section (Remark K2, PROVED). That is a gap-transfer (transport) statement for one block step, in spectral form and at every volume.
   - Iterated, it gives the gap of A_0 directly, without Theorem 1 or Lemma W (Remark K3).
   - So there is no circle in the logic, but the burden is moved, not reduced. Proving one (E_j) for a step that changes the coupling is the gap problem for that step.
   - The sentence "at bounded b no accuracy is needed, only a finite constant uniform in the volume" is true. But that constant is a ratio of infinite-volume gaps, which for SU(2) in the crossover is open.
   - The 2D Ising toy shows this: across the critical point the least eps grows with the width and equals the gap ratio to all digits (section 5).
6. **Related, for section 8 of RESPONSE.** Theorem L's hypothesis (diagonal dominance at every field, constant kappa) by itself implies that the reference has a gap of at least kappa (Remark L1, PROVED). So Theorem L cannot supply (E_j) without assuming a gap.

## 1. Theorem G. PROVED, no change needed

Min-max works on the generalised quotient <g,Tg>/<g,e^v g>; T >= 0 is used so that the numerator is >= 0 when the denominator is bounded on both sides. The result, x_k' within e^(+-2a) of x_k and t'(n) <= e^(2na) t(n), follows. With a = V eps and n = T we get e^(2 V_T eps).
CHECKED (ising_w.py): for a field on one row of the 2D Ising torus, the largest |log(x_k'/x_k)|/(2a) is 0.970 at the bound 1. So the constant 2a is nearly attained, which agrees with the sharpness claim.
REMARK. P' needs t'(2T) as well; it enters with the favourable sign, so P' <= 2 log(1 + e^(2V_T eps) t). The tolerance rows use only this, which is correct.

## 2. Theorem V

**Main statement: PROVED.** The Glaeser step is right.
- WORDING: the room condition should read r >= (2 sup_[0,1] P / M)^(1/2). The bound is used at every s in [0,1], not at one point.
- The constant 16 T^4 sigma^2 is right, because |2Var_1 - Var_2| <= max(2Var_1, Var_2) for two nonnegative numbers, and 2Var_1 = Var_2 = 16 T^4 sigma^2 at equal variance per site. Say this; otherwise a reader adds and gets 32 T^4.

**Refinement: GAP.** As printed: "if |2 Var_1 - Var_2| <= A^2 P along the path, then |d log P/ds| <= 2^(1/2) A". This fails without room.
- *Counterexample:* P(s) = sinh(A(s + r)) satisfies P >= 0 and P'' = A^2 P on [-r, infinity). Its slope is P'/P = A coth(A r) at s = 0, which tends to infinity as r tends to 0.
- *Replacement text.* "If P >= 0 and |P''| <= A^2 P on [-r, 1+r], then |P'/P| <= A coth(A r) on [0,1]. In particular |d log P/ds| <= 2^(1/2) A when A r >= arccoth(2^(1/2)) = 0.8814."
- *Proof.* y = P'/P satisfies y' = P''/P - y^2, so -A^2 - y^2 <= y' <= A^2 - y^2.
  - Suppose y(s0) > A coth(A r). The comparison solution A coth(A(s - c)) of y' = A^2 - y^2, followed backward, blows up after less than r. So y blows up at some c' > s0 - r >= -r.
  - There P(c') = 0 and P'(c') >= 0. If P'(c') > 0, then P < 0 just before c', a contradiction. If P'(c') = 0, then Gronwall applied to |P''| <= A^2 P forces P = 0 near c', also a contradiction.
  - Negative y works the same way against the right end. QED
- CHECKED (checks.py, part 3): random paths with |P''| <= P, A = 1. The largest |P'/P| on [0,1] is 20.0, 3.43, 1.414, 1.13 and 1.00 at r = 0.05, 0.3, 0.881, 1.414 and 3; A coth(A r) is 20.0, 3.43, 1.415, 1.126 and 1.005.
- For the one-particle example and the 40 Ising paths of RESPONSE, the room is presumably there. RESPONSE should say how much: s on [-r, 1+r] with r >= 0.89/A.

## 3. Lemma D. PROVED

Each step was rechecked:
1. lambda_0 <= mu_0^2, from Tr K^(2T) <= (Tr K^T)^2 for the box N x (2T)^3, cut across one of its 2T sides, with N tending to infinity.
2. Hence t(2T;(T,2T,2T)) <= t.
3. The mixed terms are <= x_1^a and x_1^(2T-a).
4. Hoelder gives |Tr(F K_1^a G K_1^(2T-a))| <= Tr K_1^(2T).
5. The normalisation terms (F00 G00 t + F00 g + G00 f + f g)/Z^2 total at most 3t.
6. On B_2, t(2T;(2T)^3) <= t^2.

CHECKED (checks.py, part 2): 7160 cases (random positive spectra, slice functions and general contractions). The largest ratio |Cov|/bound is 0.47. The covariance is computed without cancelling terms of order one; a first version that did cancel them gave false alarms from round-off. Halving the rate (x_1^(2a) in place of x_1^a) is violated in 1833 cases, so the rate a/(2T) cannot be doubled in general.

## 4. Theorem K, Lemma W and the hypothesis (E_j)

**Lemma W. PROVED.**
- Steps used: log Z(s;2a) <= 2 log Z(s;a), then the identity for the bracket.
- The bracket is p(a; (2s, rest)) <= p(2s; (2s, rest)) <= p(s; same).
- REMARK. "p decreases in time" holds for every real n and every theory with lambda_i >= 0, with no smallness: dp/dn = 2(<log lambda>_n - <log lambda>_(2n)) <= 0. Cite this rather than step 2 of OVERLAP, which is stated for P < log 2.
- The iteration 3^i needs induction on the total number of doublings, over all orders. The second term always has fewer doublings, so it goes through.
- CHECKED (ising_w.py): 270 cases on exact 2D Ising spectra, K from 0.25 to 0.60, s = 1..5, a = 2s..2s+8. The largest ratio is 0.998, so the lemma is nearly an equality. The chain p(s; 2^i 2s) <= 3^i p(s; 2s) holds for i <= 5.

**Theorem K. PROVED, relative to OVERLAP Theorem 1.** Each step was rechecked:
- *Iteration:* step j is used at the real time n_j = e^(-Sigma_(<j)) 2^(J-j-1) R s >= s >= 1.
- *Ending:* the chain ends at t_(A_J)(e^(-Sigma) R s; (2Rs)^3) <= t_(A_J)(s; (2Rs)^3), because t decreases in time and R >= e^Sigma.
- *Widening:* Lemma W widens (2s)^3 to (2Rs)^3 with 3 log_2 R doublings, a factor R^(3 log_2 3) = R^4.755.
- *Bounds used:* p(s;(2s)^3) <= 2S <= 2 e^(-0.01 s/L) (Theorem 1, with w = (2s)^3 in [2L,2s]^3); S <= phi^(-1)(p) (OVERLAP step 1); and P_(A_0) <= 2 t_(A_0).
- *Constant:* the condition is 2 R^4.755 e^(-0.01 s/L) <= phi(0.029) = 0.056. This gives s = 100 L (log(2/0.056) + 4.755 log R), about L(690 + 480 Sigma) since log R <= Sigma + log 2. So s = O(L(Sigma + 1)) as claimed (CHECKED arithmetic, checks.py part 1).
- *Translation to form 2: right.* The passing size of A_0 = Wilson at b is T*(b) <= 2^J R s. Lemma 3.1 of the paper (with 0.058) gives X(b) = 100 T*(b). So log X(b)/b tends to (J log 2 + Sigma)/b. The terms log(Sigma + 1) and log L do not count.
- *The numbers:* 0.3466 = (1/2) log 2 for eps per step at the ideal step count b/0.2575, and 0.0858 = 0.2575/3 for the loss of coupling per step at eps = 0. Both are right.

**WORDING (section 6 of RESPONSE, "the same allowance written as loss of coupling").** These are two different accountings, not the same allowance:
- An error counted as eps in log(energy) at a fixed number of steps may be up to 0.347 per step.
- An error counted as a loss of coupling also adds steps, each of which costs log 2. So it may be up to 0.0858 in b, which is 0.231 in log(energy).
- For a remainder along the plaquette direction the second applies. That is what section 7 uses, so the conclusions stand.
- *Replacement:* "An error that only stretches the energies may be up to (1/2) log 2 = 0.347 per step. An error that lowers the coupling may be up to 0.0858 per step, 0.231 in log(energy), because it also lengthens the chain."

**On the hypothesis (E_j)** (the questions asked):

*(i) Where it is used.* Step j is used only at:
- the cubic section w_j of side 2^(J-j) R s, in units of A_(j+1);
- the one real time n_j = (side) e^(-Sigma_(<j))/2.

Over all target couplings b this means all large dyadic cubes (side >= R s >= 690 L e^Sigma) and aspect ratios n/side in [e^(-Sigma)/2, 1/2]. No small section and no time near 1 is used. As printed, "all real n >= 1 and all sections w" includes boxes such as w = (1,1,1), where a real list theory may violate (E_j) for reasons that have nothing to do with the conclusion.

*Replacement hypothesis.*

> (E_j*) t_(A_j)(2n; 2w) <= t_(A_(j+1))(e^(-eps_j) n; w) for every cube w of side l >= l_0 := R s and every n with e^(-Sigma) l/2 <= n <= l/2.

The proof of K goes through word for word.

*(ii) Integer times.* t at real time is spectral (Sum x_k^n). It makes sense exactly when T_j >= 0. With integer times, replace e^(-eps_j) n by its integer part, rounded down to an even number. Because t decreases in time (again T_j >= 0), each step loses at most 2 units of A_(j+1)'s time, and later steps halve these losses. So A_J's time is at least e^(-Sigma) R s - 4, which is >= s if R >= e^Sigma (1 + 4/s). So the theorem holds with integer times. T_j >= 0 is needed twice: to define t and to make it decrease. For list theories with terms over two time spacings neither holds automatically (as RESPONSE section 8.3 says).

*(iii) What (E_j) contains. Remark K2. PROVED.*
- *Statement.* If (E_j) holds at one section w for all large n, and t_(A_(j+1))(1;w) < infinity, then E_1(A_j; 2w) >= (e^(-eps_j)/2) E_1(A_(j+1); w).
- *Proof.* For m >= 1, t'(m) <= x_1'^(m-1) t'(1). So x_1(2w)^(2n) <= t_(A_j)(2n;2w) <= x_1'(w)^(e^(-eps)n - 1) t'(1;w). Take logs, divide by n and let n tend to infinity. QED

*Remark K3 (the chain gives the gap directly).* Iterating K2 gives E_1(A_0; 2^J w) >= 2^(-J) e^(-Sigma) E_1(A_J; w) >= 2^(-J) e^(-Sigma) 0.01/L on every section w with sides >= 2L (OVERLAP Theorem 1, second statement). This needs neither Lemma W nor the box test. Theorem K's finite-time route is needed only for the bound on all levels together (the trace bound of form 2), and that is where Lemma W enters.

*(iv) Weaker, equal or stronger.*
- *Against form 2: stronger.* The chain implies form 2 (Theorem K). Conversely, form 2 is about one family of theories, while (E_j) compares the spectra of two different theories at every large volume. No argument from form 2 to (E_j) is known, and none seems possible: form 2 says nothing about the list theory A_(j+1).
- *Against form 3: not weaker.* With A_(j+1) = Wilson at b - d, (E_j) at large time is K2: energies at coupling b on section 2w are at least e^(-eps)/2 times those at b - d on w, at every volume. That is transport in spectral form, at every size, with lag e^eps. It does not need form 3's hypothesis "passes on all of [0,b]". Form 3 does not imply it either (form 3 bounds one box number per size, not the spectrum). So the two are not comparable as statements, but (E_j) contains the core of form 3.
- *Hidden circle: none in the logic.* A_0's gap is not assumed. But each (E_j) is "a gap survives one block step, up to e^eps". For the finitely many steps at bounded b, the "finite constant uniform in the volume" is a lower bound on the gap of the exact block of Wilson at b, relative to the list at b - d, in infinite volume. For SU(2) at b of about 2 to 3 that is open: there is no proof of a gap there. So the obstacle at bounded b is not accuracy. It is a gap at bounded b, uniform in the volume. This should be said in RESPONSE section 8.1.
- *Replacement for the second bullet of section 0.5 of RESPONSE:* "At bounded b no accuracy is needed: any eps_j < infinity will do. But each (E_j) at large time implies that the gap survives the step (Remark K2), so a constant uniform in the volume is itself a gap statement at that coupling."

## 5. A toy for (iii) and (iv). CHECKED (hidden.py)

- *Setup.* A_j = 2D Ising at K on width 2w; A_(j+1) = Ising at K' on width w, standing in for the list. eps_min(w) is the least eps with (E_j) for all n in [1, 1e5].
- *Results.*

| K, K' | w = 2 | 3 | 4 | 5 | log(E_1'(w)/(2 E_1(2w))) at w = 5 |
|---|---|---|---|---|---|
| 0.30, 0.28 (both disordered) | -0.205 | -0.210 | -0.213 | -0.214 | -0.527 |
| 0.36, 0.30 (both disordered) | 0.017 | -0.002 | -0.006 | -0.008 | -0.074 |
| 0.50, 0.30 (across K_c = 0.4407) | 1.323 | 1.944 | 2.540 | 3.116 | 3.116 |

- *Within one phase* eps_min stays bounded as w grows, and is set at small times.
- *Across the transition* it grows by about 0.6 per unit of width and equals the gap ratio of K2 to all digits shown. So no eps is uniform in the volume, and the gap ratio is what decides it.
- This is a 2D model, so it is a MODEL for SU(2), not evidence about SU(2).

## 6. Lemma H. PROVED, with two WORDING points

- dE_k/ds = <k|v|k> - <0|v|0> (Hellmann-Feynman for T_s = e^(-sv/2) T e^(-sv/2)), and d log t/ds = -T Sum_k (x_k^T/t) dE_k/ds. So |d log t| <= T K eps, and t'(T) <= e^(TK eps) t(T). Right.
- WORDING: "Lemma T gives ... (H)" holds only for continuous-time Hamiltonians -Laplacian/2 + U. For the Wilson transfer matrix no analogue of Lemma T is proved, as RESPONSE's section 9 says. Write "in continuous time".
- WORDING: the conclusion is about t(T). For P, use P' <= 2 log(1 + t'(T)), as in section 1.

## 7. Remark L1 (on Theorem L; asked indirectly by question (iv)). PROVED

- *Statement.* If M = (1/2) Hess W has row dominance kappa at every field, then M >= kappa as a matrix (Gershgorin), and the reference has E_1 >= kappa.
- *Proof.* The proof of Theorem L itself has |DX| <= e^(-kappa t). Hence |grad P_t f| <= e^(-kappa t) P_t|grad f|, and Var f = integral_0^infinity E|grad P_t f|^2 dt <= E|grad f|^2/(2 kappa) = <f, L f>/kappa. Equality holds for the harmonic oscillator (kappa = m, gap m). This is the Bakry-Emery argument, QUOTED in principle and written out here.
- *Consequence.* Theorem L's hypothesis contains a mass gap >= kappa, uniform in the volume. At large b the SU(2) gap in lattice units is about e^(-2.69 b). So kappa could be at most that, and eps_rel = h/(2 kappa^2) + ... would need curvature perturbations of order e^(-5.4 b). Theorem L is a tool inside a phase already known to be gapped. It is not a route to (E_j) at large b, independently of the failure of dominance at b of about 2 noted in RESPONSE section 8.1.

## 8. Self-review

- K2 and the integer-time version were written for this report and checked only by the toy in section 5. The rounding argument in (ii) assumes each step's loss is at most 2 units before halving; a referee should recount it.
- I did not recheck the sharpness table of section 2 (2D Ising in a field) or the numbers of sections 5 and 7 of RESPONSE, except the arithmetic of the (G), (V) and (H) rows of the table in section 7. All of those agree to the digits shown.
- Theorems C, L and T were not refereed; Remark L1 uses only the first line of L's proof.
- The Lemma W check is 2D (one transverse side). The 4D statement doubles three sides, and the induction over orders is checked by hand only.

## Files

- checks.py and checks.log: the arithmetic of Theorem K, Lemma D and the Theorem V refinement.
- ising_w.py and ising_w.log: Lemma W, monotonicity in real time, and Theorem G, on exact 2D Ising spectra.
- hidden.py and hidden.log: section 5.

All three run in under 10 s together, below 80 MB. Nothing is running and nothing was committed.
