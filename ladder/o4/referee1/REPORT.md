# Referee report on O4.md (two-dimensional O(4) model)

Referee 1, 22 Dec 2026, 20:47 (+04). Read: O4.md of 20:24, ../LADDER.md with Revision 1, ../referee1/REPORT.md section 7.3, the source files of [S], [E], [O3]. Two dimensions only.
Own programs: check_ref.py/.log (algebra, exact families, dual-channel check, 9 s) and mc_ref.c/.log (own cluster Monte Carlo, 9 runs).

## Verdict

**No false step in the proofs of Theorems 1 to 5.** Theorems 1 and 2 are proved as stated. Theorems 3 to 5 follow from the quoted statements of [S] and [E]; the proofs in [S] and [E] were not checked.
The first statement that says less than it seems to is (2.1): at the top of its range its right side is negative. Two sentences of the text are wrong (items 2, 3 below), the others need a narrower wording.

## 1. Theorem 1, step by step

| Step | Result |
|---|---|
| (1) t_0 <= 0.12642 | Correct. The first line (t_0 <= e^P - 1 < 1) is needed to choose the lower root, and it is there |
| (2) exchange of directions | Correct. All terms with E cancel exactly; what is dropped is -4h(2T;T) + 2h(4T;T) - h(4T;2T) <= 0. The constant 4 cannot be lowered: the ratio reaches 4.000 in every family tested |
| (3) t(T;4T) <= 2u(1+3u) | Correct. t < 1 follows from (1+u)^4 < 2. The polynomial inequality 6 - 4u - u^2 >= 4u(1+3u)^2(4+6u+4u^2+u^3) was rederived; margin 0.478 at u = 0.1316 |
| (4) iteration | Correct. 0.1218 < 0.1265 |
| (5) l_k >= 2^k [l_0 - log 4 - 6 t_0] | Correct, but the bracket is positive only for t_0 < 0.1210 (P < 0.2139); at 0.1265 it is -0.078. **For 0.1210 <= t_0 <= 0.1265 (2.1) is true and empty.** The gap is still positive, because t_k -> 0. Used at 2^k T with the recursion of (4) it gives m T >= 0.095 on the whole range P <= 2/9 |
| Infinite lattice | Correct. [S, proof of Prop. 2.2] needs two things: a uniform gap on the widths 2^(k+1) T, and s_(w/2)(w) -> 0 so that square tori and cylinders have the same limits. Here s_(w/2)(w) = t_k at w = 2^(k+1) T. Uniqueness of the periodic limit is [S, Cor. 1.2] |
| Limit of the method | 0.1320 and 0.2306 confirmed |

## 2. Theorem 2

Convexity of log Z(T,w) and of E(w) in w: correct. The coefficients of T E(2T) are -3(l-1), +2(l-1), +(l-1): they cancel. t(4T;2T) <= u^4: correct. t(S;2S) <= v^l: correct for real l >= 1.
v is convex in u: v'' = e^f [2 s q'/(1+u) + s^2 q'^2 + s q''], s = l-1, q = log(1+2u+6u^2) + u^4/2, and q'' > 0 on [0,3/40]. The formula for g'', its single change of sign, g'(1) = -0.172 and g(2) = -0.0097: confirmed.
The constant: t = 3/40 corresponds to P = 0.1390, so 0.138 is safe. The method stops at u = 0.0755.
In terms of P: P(T) <= 0.138 gives P(S) <= 2 log(1.075) = 0.145 for every S >= T. So the threshold 2/9 is passed at every later size; the number 0.138 itself is not shown to persist.

## 3. Theorem 3 and the critical value

Upper bound: Delta(n) = 2[2 log Z(n,n) - log Z(2n,n)] + P(n), both terms >= 0, h(n;2n) <= P(n): correct. Lower bound from (2.1) and (Q1): correct, since 0.754 > 0 at u = 3/40. Bounded intervals: correct.
Critical value: T* <= M/a_K and (2M)^2 <= a_K^(-D) give log T* <= (1+D/2) log(1/a_K) + O(1), and [S, Prop. 6.2] gives log(1/a_K) = pi b_K - (1/2) log b_K + O(1). So 1 + D/2 is right, with 0.1471 and 0.1103. The condition with limsup is **sufficient**, not equivalent (one K is enough).
D in [S]: the printed c_H is below min(a_H, gamma_H - zeta_H) in Prop. 9.1 and below half of that in the proof of its Theorem 8.2 (relative comparison). The range 1/L < q < 1 bounds only gamma_H. a_H, the exponent of the rare set, has no printed value. So D -> 1 is an upper end, not a value available from [S].
Reading of [O3]: confirmed. Its introduction has X(b) = C exp((4 pi - eta) b) and the error C_H M^2 L^(-(2-v)K). No rate near L^(-2) is printed in [S] or [E].

## 4. Theorems 4 and 5

Theorem 4: correct, including the failure above c1 (the lower bound beats 2^j S for every S). It is the statement of ../referee1/REPORT.md 7.3 with no upper end b_K, for the test t(T;2T) <= u.
Theorem 5 (a): correct. (b): correct. Points looked at: every large b' lies on an admitted trajectory ([S, Prop. 7.1]); w/a is an integer; the bound v <= 4u needs t(w/a;2w/a) <= 3/40, which holds for y large; l = y a/(w m) enters with the right sign; log 64 = 2 log 8. u_1 depends on kappa only.
(c): the proof uses Theorem 3, so it covers u <= 3/40 (u_1 <= 3/40), not "whatever u". (d): correct; the limit is automatically positive.
The section on what is missing is right for thresholds u <= 3/40. **For P = 2/9 it is incomplete:** Theorem 2 stops at t = 0.075, so between 0.075 and 0.1265 the statement "a larger box is not worse" is also missing.

## 5. Quotations

| Item | Source | Result |
|---|---|---|
| Q1 | [S] Theorem 1.1 | exact |
| Q2 | [S] Theorem 9.2 with proof, Prop. 7.1, 6.2 | exact. But the limit of Delta along the depth, used in "What is missing", is [S] **Prop. 9.1**, not Q2 |
| Q3 | [S] Theorem 3.1 | correct for **even** n; range b >= 0 confirmed |
| Q4 | [E] Theorem 1.1 | exact; the constant agrees with sqrt(32/(pi e)) times the standard ratio of scales |
| Q5 | [E] Prop. 3.2 | correct for depth N >= N_0 and terminal coupling in I_H |
| Section 5 | [S] section 3 | (log l)/pi - C log b, the choice l = exp((h log b)^(1/2)), H <= b, the unit generator perpendicular to two columns, [u,v] = 2 u x v: confirmed |

## 6. Own numerical test of Theorems 1 and 2

Everything computed from exact spectra: exchange identity, steps (2), (3), (4), t_0 at P <= 2/9, both bounds of Theorem 2 at every integer S in [T,2T], monotonicity, and (2.1) where the infinite-lattice gap is known.

| Family | Boxes | Pairs (T,S) | Violations | Planted 4 -> 3, 4 -> 3.9 in (2) | Planted (l-1)/3 in Thm 2 | Planted 1/4 -> 4 in (2.1) |
|---|---|---|---|---|---|---|
| 2D Ising, 0.3 to 0.99 K_c, T <= 96 | 644 | 10230 | 0 | 557, 282 | 9936 | 318 |
| Massive free field, 1, 2, 4, 8 components, T <= 128 | 2701 | 23326 | 0 | 1817, 1077 | 22363 | 281 |
| 1500 random models with 2 to 4 states, T = 1 | 1500 | 530 | 0 | 875, 259 | 201 | - |
| Ising in a field, T = 1, 2 | 140 | 98 | 0 | 84, 29 | 48 | - |

The Ising formula was compared with dense transfer matrices of width 1 to 9 (difference 2e-15). A planted 1/4 -> 1/2 in (2.1) is not caught: these families do not test that constant more finely. At K_c, T = 2..128: P >= 0.785, t >= 0.789, as in the text.

## 7. Numbers of section 4

*Continuum.* Independent check through the other channel, h(x;2x) = -2x E_0(x) + x E_0(2x) + h(2x;x), with the printed ground energy at length 4: t = 0.1338, P = 0.2495 at x = 4 (text 0.1335, 0.2490); P = 0.2226 at x = 4.13; t = 0.0751 at x = 4.618. The difference is the neglected shift of the one-particle level. **P = 2/9 at mT = 4.13 confirmed.**
*Lattice.* Own program, own runs, T = 1 value 0.58329(40) against 0.58312. b* at eight levels differs from the text by -1.5, -0.8, -0.4, +2.0, +1.3, +1.1, -0.4, +0.7 standard errors (chi^2 = 10.6 for 8). So the quoted errors of W are sound.

| Drop | Text | Own | Both |
|---|---|---|---|
| x = 4, 32 -> 64 | 0.237(2) | 0.243(2) | 0.2405(11) |
| x = 4, 64 -> 128 | 0.231(3) | 0.226(3) | 0.2288(19) |
| x = 2, 32 -> 64 | 0.224(4) | 0.230(2) | 0.2292(15) |
| x = 2, 64 -> 128 | 0.230(5) | 0.230(3) | 0.2292(27) |
| small box, 32 -> 64 | 0.223(4) | 0.235(9) | 0.2252(36) |

- The value 0.223(4) stands within its error, but it is the lowest of 14 numbers and lies on the low side. The conclusion (1.5 and 2 times critical) does not change.
- **None of the three levels is a passing level.** x = 4 has t = 0.1335 > 0.1265 and P = 0.249 > 2/9. At this level, the nearest to the threshold, the smallest drop is 0.231(3).
- "1.7 to 3.3 standard errors below two loops" is wrong for one of the four values in the named range: 0.2303(54) at b = 2.58 is 0.7 below.
- *Planted test.* A drop of 1.3 c1 log 2 is caught from T = 16 on: meaningful, but it shows only that a drop 30% too large is seen. It has no resolution near c1 log 2: in the text's data the rung 32 -> 64 holds by 0.7 to 0.9 standard errors. What matters for the margin is the other side, and there the data are strong: 0.223(4) is 19 standard errors above 0.1471 and 28 above 0.1103.

## 8. Comparison with four dimensions

Consistent with ../LADDER.md, Revision 1: 1 + D/4 -> 1.5 for D -> 2, critical drop c1 log 2/1.5 = 0.1717, the drop 0.172 with 0.19% to spare. The two-dimensional factor is 1 + D/2 because the box has M^2 cells. The comparison 1.5 or 2 against 1.5 is one of ends of ranges, not of proved values for O(4).

## 9. Changes, with replacement text

1. Theorem 1, after (2.1), add:
   "The right side is positive only for t_0 < 0.1210 (P < 0.213). For larger t_0 use it at 2^k T: with t_(k+1) <= 4 t_k^2 (1+3t_k)^2 this gives **m(b) T >= 0.095 whenever P(T) <= 2/9**."
2. Section 0, item 4, replace the last two sentences by:
   "Not a consequence of the texts read: single doublings at a fixed threshold. For a threshold t <= 3/40 (P <= 0.138) the missing statement is that T*(u;b) m(b) converges as b -> infinity, i.e. one scaling function for the box number. For P = 2/9 one also needs that a larger box is not worse for t between 0.075 and 0.1265, where Theorem 2 does not apply."
   Section 3, "What is missing", first sentence: "For thresholds u <= 3/40, only the hypothesis of (d) (it is sufficient; a ratio T*(u;b + kappa log 2)/T*(u;b) <= 2 for large b is what is used)."
3. Section 4.2, first bullet, replace "The values there lie 1.7 to 3.3 standard errors below two loops." by:
   "The four values with mean b from 2.35 to 2.73 lie 1.7, 3.3, 0.7 and 2.5 standard errors below two loops; with the runs of a second program (referee1) added, 0.224(4) becomes 0.2292(15) and 0.223(4) becomes 0.2252(36)."
4. Section 0, item 5, add: "None of the levels measured is a passing one (the nearest, x = 4, has P = 0.249 > 2/9); there the smallest drop is 0.231(3)."
5. Section 0, item 2, replace "Margin 1.5 or 2 times." by: "Margin 1.5 or 2 times at these two ends. For O(4), [S] prints D > 0 without a value, so the margin proved is 1 + D/2 with that unknown D."
   Section 3, third bullet under "The critical value", replace "D -> 1 is the end of the range of q in [S]." by "D -> 1 is the upper end allowed by the range of q in [S]; D there is also limited by the exponent of the rare set, which has no printed value."
6. Section 3, critical value, replace "It needs one K with T*(b_K) <= M/a_K, that is" by "It needs one K with T*(b_K) <= M/a_K, for which it is enough that".
7. Section 3, after Theorem 3, replace "So the end-point form needs neither the block renormalisation nor the exact solution." by "So the length bound in the end-point form needs neither the block renormalisation nor the exact solution; the comparison of cutoffs, which sets the critical value, does use the block renormalisation."
8. Theorem 5 (c), replace "whatever u, k_0, b_1" by "for all u, u_1 <= 3/40 and all k_0, b_1".
9. Section 3, "What is missing", replace "(Q2) gives, for each terminal coupling h," by "[S, Prop. 9.1] gives, for each terminal coupling h and each fixed dyadic M,".
10. (Q3): "for even n >= C Xi(b)". (Q5): "for dyadic w >= w_H, uniformly in N >= N_0 and in the terminal coupling h in I_H".
11. Theorem 2, add: "In terms of P: P(T) <= 0.138 gives P(S) <= 2 log 1.075 < 0.145 for every integer S >= T." Section 0, item 1, replace "every larger size passes too" by "every larger size has P <= 0.145, so it passes too".
12. Section 4.2, second bullet, add: "The planted test sees a drop 30% too large; it does not resolve drops close to c1 log 2. The margin over 0.1471 is 19 standard errors."

## 10. Not covered

Proofs in [S], [E], [O3]; the Bethe-ansatz program itself (only its output at x = 4 to 5 was checked); the entries for T <= 16; the direct values of P at T = 8, 16 and the heat-bath program; historical references.
