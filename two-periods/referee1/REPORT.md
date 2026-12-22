# Referee report on ML1_PROOF.md (two periodic boxes, one blocking step)

Referee 1, 22 Dec 2026 12:27 (+0400). Adversarial reading against cym.txt (page numbers as in the file). The document was not edited.

## Verdict

**No false step found.** Clauses (a), (b), (c), (d), (e) follow from the text's constructions and estimates, under stipulation S and the schedule
delays the text permits. This is a proof RELATIVE to the text: I did not referee the text's own estimates.
Four corrections are needed. None breaks the argument, and I give a proof for each. The first one matters for the use in B_PROOF.md.

**R1 (statement gap, clause (c) as used in Theorem B2).** With the new Delta_m, (6.1) at R = R' controls w only by the small-diameter part of x - x' and leaves
2C_L e^{-c R_c} + 4M_m e^{-aD}. B_PROOF 5.1 says "for R = R' all three hold with theta = 0", and 5.3 uses this twice: convergence of the m-th scalar term as N -> infinity and
equicontinuity in b. (6.1) does not give either. Section 9 ("Definition 2.3 changes nothing") misses this.
*Repair, proved.* Add to (c), at ONE period and in the FULL norm: |w^{N,R}(z,x) - w^{N,R}(z',x')| <= (4M_m/3)||x-x'|| + (M_m/r_m + C_L/min|z|)|z-z'| <= W_m(||x-x'|| + |z-z'|).
Proof: log det A_flat contains neither z nor x; S is holomorphic with |S| <= M_m on ||x|| < 1, |z-B| < r_m; Cauchy with radius 3/4 in x and r_m in z; the explicit z-term is differentiated
directly. (The ingredients are already in section 6.) Then |w^N(z^N,x^N) - w^inf(z,x)| <= W_m(|z^N-z| + ||x^N-x||) + |w^N(z,x) - w^inf(z,x)| -> 0. The same bound gives equicontinuity in b.

**R2 (hypothesis missing from the theorem).** Section 8 uses C_L, 1/c_L, W_m, r, w-bar^2 <= K bh_m. The text ALLOWS this (p.196: plateaus "can be extended to meet the additional finite
requirements"; p.215: "one may require all displayed polynomial costs and stage constants to fit"), it does not assert it. So the theorem holds for schedules chosen with these extra delays and with the
enlarged period threshold. State this next to S, and take B1, B2 and the corollary for the same trajectory. It is compatible with the text: the schedule is independent of R (p.14, 22, 194-196).

**R3 (row 12, wrong description of eps_kin).** eps_kin is not the sum of B_i over ALL labels. Only labels NONWRAPPING at the given period are subtracted ("For each nonwrapping label subtract (15.8)...
Labels already wrapping are unchanged", p.187). So the summation set itself depends on the period: a label of diameter between about R/10 and R/5 can count at R' and not at R.
*Repair, proved.* An R-small label has all its points within 1/10 of the period of its anchor at R and at R', so it is in both sets. Every other label, in either set, has diameter >= R_c/20 and is paid for by 4.2
at its own period. (5.1), (5.2) are unchanged, because the proof never cancels two long labels against each other.

**R4 (the remark on 16 R_0^4 sigma).** The limit is correct (|sigma| <= Lambda(R_0), and R_0^4 Lambda(R_0) -> 0 by (8.1), uniformly in N and b). But K' is not explicit, and the threshold of section 1 does not make Lambda
small: it only gives aR/(60 r_0) >= (2/3) a C_L. "Negligible" therefore means R_0 >> K' beta-bar log(beta-bar), with an unknown K'. No concrete R_0 can use the shortened inequality yet.

Small corrections. (i) Section 1 counts four translation sums. There is a fifth: "The response sum at each root is exactly (1/2)|C|^2" (p.188). It is harmless: it is taken on the cover over all atoms, including winding ones,
and is the same identity at every period. (ii) In 3.1 a coefficient is a function of the links on X' AND its one-plaquette collar (p.44, 145). A collar of width one does not change any lift. (iii) 5(a) uses |eps_kin| <= 1/2;
(16.7) gives only <= 1, the needed bound is eps_kin <= bh^{-1/10+nu} on p.215 with beta-bar large.

## Clause by clause

| Clause | Verdict | Reason |
|---|---|---|
| (a) | correct | 3.1 + 4.2 + the text's one-period constants (1/3, 1/(4r_m)) (p.201). Exchange count 2+2 is right; at one period x^s and x'' are both in the 1/4 ball |
| (b) | correct after R3 | sum over nonwrapping labels; long ones bounded separately at each period |
| (c) | correct; statement to be completed by R1 | (1.1) re-derived from (11.3), p.169, p.186; no factor of the volume |
| (d) | correct | startup is labelwise plus one use of section 15 on short hulls (p.190-193); v_N = 0 at both periods; Delta_N = 0 |
| (e) | correct under R2 | (8.1) re-derived; U_m <= 3 sum_{i>m} i theta_i checked by hand and on 4,000 random cases |

## Step by step

- **S.** Compatible with the text. Paths and arrays are on the cover (p.36, 48, 69, 75-76, 88), ties and lifts are "chosen once" (p.212), wrapping test translation covariant (p.187), schedule independent of R (p.14, 22).
  Couplings chosen per period do no harm: the step map is compared at arbitrary z in the band, not only at calibrated values. The cylinders do not enter the vacuum step.
- **Prescribed data.** r_3, r_4: one array on the cover (p.88). r_2 and alpha: period limits (p.43, 76, 104-106). The error C_L Y e^{-cR} occurs only in Theorem 9.1 and in the bound of Lemma 14.1 (p.180). Correct.
- **(1.1).** |Lambda| = L^4 n_c, |E'| = 4 n_c, N_nt = (3L^4+1) n_c, signs as on p.136 and p.186. The sum over i divided by n_c is the sum at one anchor, also for labels fixed by a period translation, because anchors are sites.
- **2.1** correct (the folding map is 1-Lipschitz and preserves neighbours; also tested with radius 1). **2.2, 2.3** correct (R >= 30 is what kappa_m <= 1/10 needs). **2.5** correct: value, identity and affine conditions are imposed label by label,
  so deleting labels or moving them to the other torus stays in the space. **2.6** correct.
- **3.1, rows 1-6** (attack point 1). *Kernels:* truncated at lifted length r/10^5 (p.114). *A, j, mean, covariance:* entry range r/100, windows r/20, full dependence 15r (table p.124; (10.18)-(10.19)); the full inverse "has served only to
  estimate them" (p.126). *Hard tests:* read on group fields; the halos (500r, 600r, 620r) are inside the support (p.137-145). *Frozen shell:* local extension (10.16). *Determinants:* window logs and ordered chains with all positions in the
  support (p.126-128). *Normalisation:* s_g^{-1} per frozen link sits in the local product B (p.137); the rest is (11.3). *Long base tails, long C terms, E, K:* not cut, but labelled with their full image, so a small image means a non-winding
  lift. The coefficient is "determined by the recorded local data", with any completion outside (p.146-147). So the claim "cut or labelled" holds for each object. Correct.
- **Rows 6-8** correct: Ursell weights see overlaps only (p.159); the first two cumulants have E = 0, no K, seed, tail or chain (p.167-168).
- **Row 9, tensor T** (point 2) correct. T sums short terms only (p.180, 183), "read on the chosen lift". The matrix A_cut^{-1} on the whole torus and the tag variance over the whole torus (p.175, 179) occur in the proof of Lemma 14.1 only,
  not in the definition of T. The lift is one fixed linear map on Laurent polynomials (p.41-42, 60, 184). All its output labels lie in boxes of radius C_L r and are R-small by the added threshold.
- **Row 12** correct after R3.
- **4.1** correct. A_flat has gap and row sums uniform in the period (Lemma 10.5; p.175), tag-independent determinant (p.136), hence one tree in every block. Range below half the period makes the symbol independent of R; the numerical-range argument
  and the aliasing sum are right.
- **4.2** correct. For B_i: display on p.187. For the constants see read-off 1. D uses the absolute size R at both periods.
- **5, 6, 7, 8** correct with R1-R3. 5(a): regular part linear in eps with norm <= C_L (t')^2, divided by delta' gives C_L bh^{1/10} w-bar^2.
- **9** correct except for R1 and the wording in R4. Delta_m + d_m <= 2.62 U_m is right. P1 and P2 use Delta_m only through (a), (b), (d); P2(i) and the two-limits step in P2(ii) use the text's own one-period constants.

## The three read-offs (point 3)

1. *Rooted bound on F_i(1) before constants are removed.* Better than the author says: for real inputs it IS displayed. (15.6) (p.185) bounds E_rem at exponent a_out BEFORE constants are removed ("Removing constants" follows on p.186), and the norm of p.44
   contains j = 0 and V = 1. The r = -1 constants are bounded on p.169. The extension to the complex ball is prose only (p.213-217), with holomorphy label by label (p.216-217). Accept.
2. *Reset with a free eps.* On p.187-189 eps enters linearly in the regular part and through |alpha+eps| <= C_L+1 in the attachments. Only the exact density identity needs eps = eps_kin; the bounds do not. Accept.
3. *Supports only grow.* p.136, (11.7) p.141, table p.145, p.146, 159 (indicator of the union), 160, 169, 183, 187. Operations that drop supports: T, eps_kin, the constants, the response sum. Accept.

## Zero modes and holonomies (point 6)

The gap (8.37) "includes harmonic modes", constant independent of the period (p.73-74); the text keeps configurations with "nontrivial periodic holonomy" (p.133). A small label is gauge invariant and lives in a contractible chart, so its value on a
flat background equals the trivial one. Holonomy is seen only by labels or chains whose image winds; their diameter is about half the period, so 4.2 applies. A_flat at p = 0 is gapped by the noise term. No component that sees the topology with a small support was found.

## Numerical test (test_ref.py, test_ref.log; 16 s, 0.95 GB; written without opening check_two_periods.py)

Exact linearised step for the charged component in a Cartan background, L = 3, tree gauge.
- T1 (2D), holonomy pi, change of log det A per cell: 4.0e-8, 5.4e-12, 8.2e-15 at R_c = 5, 8, 10. T4 (4D, 244 links per cell): 1.3e-1, 1.0e-2, 1.3e-3, 2.0e-4, 3.8e-5 at R_c = 2..6.
  *Planted (noise term removed):* 0.58, 0.21, 0.13 in 2D; about 50/R_c^4 in 4D. Decay lost, test fails as it must.
- T2, window covariance, window logs, E and E^2 entries on periods 13 and 16 with equal V on the read set and random V elsewhere: equal to 1e-14. *Planted (full inverse instead of window):* 4e-7. Fails as it must.
- T3, rooted fourth-order sum: identical when cut; uncut differences 2e-7, 4e-10, 1e-12. T5, Lemma 2.1 with ball radius 1, 1,200 sets: 0 mismatches; *planted* arcs too long: 287 of 400 mismatches. T6, section 8 bookkeeping: largest ratios 0.41 and 0.18.
The test does not touch the gas part (sections 11-15 of the text); that was checked by reading.

## Scope

Read in full: ML1_PROOF.md; B_PROOF.md, with sections 1, 4, 5 checked for the use of ML1; text p.36-48, 50-51, 69, 73-76, 88-90, 93, 104-106, 110-128, 130-132, 133-162, 165-170, 179-201, 203-217, 340-342.
Read in part or scanned: p.14, 18, 19, 22, 60, 129, 343 (part), 61-68, 171-178 (scan for period and volume statements).
Not covered: the truth of the text's estimates (Theorems 7.1, 8.1, 9.1, 17.4, 19.1); p.163-164 (sharp small-support estimate) and the proof of Lemma 14.1; Parts II and III; B_PROOF sections 2, 3, 6; whether inequality (5.1) of B_PROOF.md is true; novelty.
