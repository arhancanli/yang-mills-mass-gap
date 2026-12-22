# Referee report on DERIVATIVE.md (coupling derivative of one source step) and on its use in ML2_PROOF.md

Referee 1, 22 Dec 2026 14:38 (+0400). Adversarial reading against cym.txt, page numbers as printed. The documents were not edited; the author's program was not opened (its log was read).

## Verdict

**One false displayed bound, harmless: Step 3 (iv).** It says that all terms carrying alpha + eps have hits <= C_L(1+r)^C (t')^2. For the direct plaquette atoms the text gives |alpha + eps| C_J (t' + (t')^2) [p.188], and the first power is real: above threshold the clipped
cost is b_c t' r(V_p) with r(V_p) of order one. Repair (R1): replace (t')^2 by t' + (t')^2. Only "hits are o(1), also doubled" is used, and t' times any power of (12.2) is o(1) [p.39]. Nothing downstream changes.

**No other false step found.** Theorem D, (0.1) and (0.2), is proved relative to the displayed real-vacuum estimates of the text, its construction formulas, the convention of p.211 (profiles fixed in the physical displacement) and condition S''.
With it Lemmas 3.2', 3.3' and formula (4.2) are correct, and Theorems 1, 3 and 5 of ML2 no longer rest on pp. 342 (second half)-344. Theorem 3 stays conditional on (6.1), Theorem 5 on (F1), (F2). Exact list of inputs at the end.

## The six points

**1. |Q_B| <= C_L(1+r)^C m. CORRECT; proof written out.** On the support of B:
 (a) rows (10.9) with anchor in H_200: at most C_L(1+r)^4 m physical anchors, finitely many types. Each row is <= C_L for arbitrary group fields: r and |k| are bounded on G; s_d(r) <= max(c_d, b_f) t r + c_d t^2; the truncated kernels l, l', M, N have C_L-bounded absolute row and column sums
 [p.40-41, 114]; |v'|, |z| <= C_J t, |v| <= C_J t [(10.8)], with the clamp, so no smallness of U is needed. This covers mismatch and defect rows near very large inputs, where the energy estimate itself is delicate: for the size bound only absolute sums enter.
 (b) subtracted affine squares: a selected row reads active links (in H_304, hence |a| <= 2 c_chart t by the chart in item (4)) and frozen links through a_F, which is cut at 2 c_frozen t for EVERY U_F [(10.16)]. So |La + f| <= C_L t.
 (c) |L a-bar + f|^2: |a-bar| <= C_L t uniformly in U_F, tags and formal seeds [(10.20), j = 0].
 (d) The paired local logarithm, likelihoods and partition factors have no u. The frozen factor is s_g^{-n_F} = (u/2 pi)^{n_F dim G/2} j(0)^{-n_F}, n_F <= C_L r^4 m [p.137, 213].
 Hence |u Q_B B| <= u C_L(1+r)^4 m |B|, and u (1+r)^4 m exp(-c varpi_*^2 m) keeps the seed rate with a smaller c [p.39]. The V-derivatives of Q_B B fall under (12.8), whose loss already contains g^{-C}.

**2. Step 3 (i), (iii). CORRECT.**
 (i) Powers re-counted from the table on p.168: cubic (1,3), quartic (1,4), unscaled (0,2), pair (2,6), with j pairings: net powers 1,0 / 1,0,-1 / 0,-1 / 2,1,0,-1. So q in {-1,0,1,2}, and each homogeneous term is u^q times a function of V built from C, a-bar, r_n, tags, all free of u. The prescription (14.4) has
 u^1 (C'_3, C'_4) and u^0 (C'_2, alpha A'_base). Section 15 treats the powers separately [p.180]; change of root, polarisation, Laurent lift, null relation and Bianchi step are linear in the coefficient [p.181-185]. So v' = q v/u EXACTLY, for every such label. The cancellation (14.5) is therefore not even lost here; the document gives away more than it must.
 (iii) A regular remainder is a logarithm label minus its orders 1 and 2 in zeta, labelwise [p.167], plus terms (i), (ii). F_i(1), B_i and the clover are linear in the unmasked germ and u-free; |B_i|(t')^2 <= C_J times the order-2 part of the norm [p.187]. (12.13) gives hits p g for the labels without cancellation; the orders 1, 2 are
 E_u[polynomial with profile], hits p g and derivative p g/u by Step 1. The attachment threshold needs only (1+r)^4 x hits <= small, so p g is enough. Attachments are tested by value only; B_i uses the order-2 V-derivatives of F_i, which Step 1 controls together with d/du.

**3. Independence of the coupling at fixed x = a - a-bar. CORRECT, object by object.**

| Object | Finding |
|---|---|
| t, t', r, varpi, w, w', delta, kappa_c, hard flags, selectors m_p, m'_q, partition cuts, r_out | numerical, set by the reference (hatted) coupling: [p.38-39, 189, 195, 211]. Both trajectories at level m have the same reference. varpi_* = t/g is the ACTUAL ratio, so |Z| <= delta varpi_* is |x| <= delta t |
| chi_int, chi_rare, guards, tail profiles | displayed on p.211: "functions of the physical displacement Zg with threshold t ... not varying with the actual beta". R2: p.189 also allows profiles that "vary smoothly" with the coupling; the p.211 version must be named in S''. It is the version of Theorem 19.1 and Prop. 34.1 |
| L, f, A, j, C, a-bar, windows, chains (10.24) | u-free [p.119-126]. f contains a_F(U_F,V), u-free. Linear and quadratic ratio exponents are exactly u times u-free forms, since j_res Z = -u (A a-bar + j).x |
| Gaussian marginal, frozen ratio | powers of u as in T1, T2; the active-link factors (2 pi g^2)^{n/2} (det C)^{1/2} combine with s_g into the scalar (11.3) and s_g^{-n_F} |
| block-kernel normaliser Z_{beta kappa}, scalar v | global, multiply the whole marked density; one-link normaliser omitted from component operations [p.212-213]; source read relative to it |
| classical minimiser, r'_3, r'_4, r'_2, alpha | defined from u-free germs: (7.1) has no beta, and in (7.2) the Hessian enters without beta. alpha is u-free |
| Haar ratios, likelihoods, tags, q_x, K, E, source factors (21.9), t^{-l} f_alpha, Jet, rep | functions of a = a-bar + x, U_F, V, tags; u-free. No derivative of an incoming E, F beyond order k is needed, because d/du is taken at fixed x (at fixed Z it would cost one) |
| labels, supports, near/remote classification, splitting at L^{1/3} | independent of amplitudes [p.147, 211, 232, 239] |
| radius R_g of (14.1) | an estimate parameter only |

 d/du commutes with the V-derivatives in the held-U form: at held U the Jacobian g^{-dim J} and the density p_V combine to the u-density of x, and the held velocity of x is the u-free vector -d(a-bar) + d(log U Vbar^{-1}).

**4. Displayed bounds as bounds of absolute integrands. CORRECT.** (12.5) bounds E[|F_bd F_rat F_der| 1_E], and F_der is defined with "any remaining polynomial factors" [p.152], so (1+|Z|^2) fits, with E|Z|^{2p} <= (C_L r^4 size)^p. (10.27) is proved from |e^phi - 1| <= x e^{2xP} [p.128]; bP e^{bP} obeys the same line.
 (12.9) is a product of weights, (12.11)-(12.14) a tree sum of nonnegative weights with |phi^T| bounded by trees; (21.13) comes from (21.16), (21.18), (21.19) and hit bounds for (21.21) [p.234-238]. All include the isolated terms (21.15) at weight (21.16), i.e. without the gain. The only signed estimates in the source step are (21.26)-(21.30)
 and (21.14)'s classification; neither is used for d/du. (3.2) was re-derived. (3.1) is trivial and correct; the three uses (logarithm, mergers, attachments) each raise p once, a fixed number of times.

**5. S''. ADMISSIBLE.** Per index j it is a finite list, fixed without reference to N or R. Order: raised support exponents and orders (before L; the lists of (12.1) and (21.11) are open for "every further fixed exponent" [p.229]); then L(j); then the powers in p, and c_loop <= 1/(j^2 M_pow) for the raised powers; then delays, plateaus, beta-bar, and
 last the period threshold. "Twice the inherited caps" is displayed on p.211. Compatibility: S is about ties only. S', (s2), (s3), (s4), (s5) and (22.1), (22.2) are lower bounds on L(j) from constants fixed before L, or statements true for all large bh at fixed L; both kinds survive any finite strengthening. The only upper bounds on L are of the form
 log L_m <= small function of bh_m or s_{m-1}, met by delay. R3 (order): the constant C*_j in (s2) of TWO_CUTOFFS must be taken AFTER the exponents of S'' are raised, since it depends on them. S', in the form p_m <= K bh_m, must be read for the raised p. The text allows S'' and does not assert it.

**6. Replacement in ML2. CORRECT.**
 - Lemma 3.2': partial sums over R-small labels, both arguments at one period; the segment stays in band, 1/4 ball and |eps| <= 1/2. Free eps enters only through (iv).
 - Lemma 3.3': re-derived. The y-terms use the sharp q_m, eta_m only on the actual trajectory data (z, x, e), because an R-small label depends on x only through x^s; the difference terms use Lam_m on (c, Y_2^s c). Result after division: 2C(1+K)Lam Om (1 + 1/K_{m-1}) + 4C(1+K) lambda e^{-aD*} <= g_m; K_{m-1} >= 2C^2 >= 1 by (1.3).
   delta_m <= y/K + 2C(1+K)Lam Om + 4C(1+K) lambda e^{-aD*} <= y/K + g_m.
 - (4.2): Om_j <= 2.62U_j + (4/3)2.62U_j + theta_j <= 7U_j + theta_j; 8 C_j(1+K_j) p_j L_j^D <= K X_j^3; exchanging sums, sum_{j<=i} j X_j^{D+4} <= K i X_i^{D+4} and bh_i <= K X_i give X_i^{D+5} i^2. As printed, with another K.
 - Theorem 3 and Theorem 5 use only Theorem 1 of the changed part.

## Remaining sections

| Place | Verdict |
|---|---|
| Section 1 | Correct. Not needed for Theorems 2, 4; the "second route" after Theorem 2 still uses p.344 |
| Section 2, T3 | Correct: (12.3) bounds the classical and the unscaled part separately, so |uF_c| <= omega holds without cancellation between them |
| Step 4 | Correct. s = 3/(4n) and s = 1/2 give inputs of norm <= 1 and |eps| <= 1; |alpha + eps| <= C_L + 1 as in the text |
| Section 4 | Correct. d(rho/u)^2/4 <= C_L r^4 (1+r)^{-6} size <= size after delay (needs (1+r)^2 >= C_L, part of S''). The gauge-fixed estimates of p.213-215 are the same on a larger disk |
| Section 6 | (W1), (W2) correct (dominated convergence; first level X_1 = 1 gives the R-decay) |
| Section 7, vacuum z-part | Correct: |d eps/dz| <= C_J (t')^{-2}(p/bh)(delta + g^3) <= p bh^{-11/10}; below a_m/r_m = c bh^{-11/10+nu+eps} and 1/(4r_m) after delay [p.201, 215] |
| Program log | consistent with the text of section 8 |

## What Theorems 1, 3, 5 now rest on
1. Displayed estimates at real vacuum: (10.8), (10.16)-(10.27), (11.5), (12.1)-(12.14), (14.1)-(14.5), (15.2), (15.6)-(15.10) with p.187-189, (21.2), (21.3), (21.8), (21.10)-(21.21), (22.1), (22.4), (22.5) [the last quoted by ML2, p.248, not re-read here]; weight table p.149 and the counts on p.137, 154, 213.
2. The VACUUM maps on the coupling disk: ML1 uses the constants 1/3, 1/(4r_m), 4a_m/3, a_m/r_m of Theorem 17.4, whose hypotheses are checked on pp. 212-217 (the bound is displayed on p.215, its proof there is prose). Section 7 replaces only the z-part. R4: say this in the document; "pages 342-344 are not used" is right, "no complex input" would not be.
3. Prop. 34.1, calibration part (p.341 and the first half of p.342), through P1.
4. S, S', S'' (one schedule), p.211 convention, and ML1, B_PROOF as refereed. For Theorem 3 also (6.1); for Theorem 5 also (F1), (F2). These are open.

## Checks (ref_derivative.py, ref_derivative.log; 16 s, one process, floating point, not a proof)
A. One regular and one frozen coordinate, clipped row, affine subtraction, cubic, unscaled and ratio factors, cut-offs fixed in x: (3.2) agrees with a difference quotient to 2e-8 or better and stays below the absolute bound. *Planted:* leaving out the n_F term: error 78 per cent or more; thresholds fixed in Z: 36 per cent or more.
B. Direct plaquette in the reset: discrepancy/(t')^2 = 12, 118, 1176 at t' = 1e-2, 1e-3, 1e-4; discrepancy/(t'+t'^2) stays at 0.12. This is the false bound in (iv).
C. Lemma 3.3' on 400 random graph recursions obeying (1.3): 0 violations. *Planted* (cone numbers violating (1.3)): 902 violations.
D. The two sides of (4.2): ratio constant in N, bounded in R.
Run 1 is kept (ref_derivative_run1.log): in A my toy was outside the small regime (u t^3 up to 30) and overflowed; I reduced t. No check touches the gas estimates.

## Scope
Read in full: DERIVATIVE, ML2_PROOF, its referee report, TWO_CUTOFFS (sections 1, 3, 9 for compatibility only, not refereed). Text: 22, 38-47, 114-164, 166-190, 194-197, 201-203, 211-247, 340-344. In part: 199-200, 345, ML1_PROOF (sections 1, 7-9, 12), B_PROOF (uses of 34.1).
Not covered: whether the text's estimates are true; sections 23-28; (6.1), (F1), (F2); novelty.
