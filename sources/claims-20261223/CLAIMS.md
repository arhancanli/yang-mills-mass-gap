# Three texts on the 4D Yang-Mills mass gap and one exact formula: a critical reading

Written 23 December 2026, 08:01 (Dubai), by an AI agent (Claude). First reading, no second reader. Refereeing of public texts; no proof of our own is attempted.
**How it was read.** The four PDFs were opened from Zenodo with the web tool and their text was extracted; formulas come out damaged in places, so symbols below are our reading. B, C and D were read whole (7, 11 and 7 pages). Of A (664 pages) about 50 pages were read, listed at the end. No code and no Lean file was opened. The text of D. T. Foss was left out completely. Page numbers are PDF pages.
**Notation.** Forms 1 to 3 and the kill tests are those of paper/PAPER.md, section 7. b = 4/g^2 for SU(2).
**Marks.** *Checked* = we did the computation or the argument ourselves (scripts named). *Read* = taken from the text.

## Summary

| Text | Is it a proof? | First broken or missing step |
|---|---|---|
| A. Whitford-Pollard, 25535323 | **No, and its PDF says so.** Theorems with hypotheses; the hypotheses are listed as open | p. 9: (T) and (G), the two uniform statements, are assumed. As worded (T) is also false on thin tori |
| B. Wang, 25476370 | No | p. 2-3, Theorem 2.1(ii) (rational closure) does not follow from its hypotheses; the gap itself: p. 3, Theorem 2.3 assumes what it concludes |
| C. Markov, 25511464 | No | p. 2 and 8, Module 231: "either the step bound holds at every scale or it fails at some scale". The step bound is not proved |
| D. Gounder and Schmidt, 25505276 | Claims no gap. No error found in what we checked | The middle range is open, and it is exactly our form 1 |

None of the four proves any of our three forms.

## A. K. Whitford-Pollard, "Spectral Isolation, Area-Law Decay, and the Continuum Limit ...", [Zenodo 25535323](https://zenodo.org/records/25535323)

The record is dated 22 December. The cover of the PDF says Version 5, 14 December. SU(N), Wilson action, 4D.

**1. Main theorem and hypotheses.** Theorem 0.6 (p. 10) and Theorem II (p. 28). Both are implications.
- Theorem 0.6 uses four "standing axioms" (p. 9). (T): the energy of electric flux through the side L_3 is at least rho_* L_3, for every spacing a <= a_* and every spatial torus. (G): correlations cluster at one physical rate m_* for every a <= a_* on every spatial torus. (R): two orders of limits agree. (S): one physical scale. (T) gives the area law and the vortex density; (G) with (R) gives the gap on R^4.
- Theorem II assumes a polymer estimate (P1') at one physical scale, uniform in a; with a second hypothesis (P2) it also gives the area law.
- *Status in the text itself:* (T) and (G) "are open on the trajectory" (p. 9); the "headline open estimate" (TD-SD_c) would give both, and no method is known for it (p. 11); (P1') is open at a physical scale (p. 29-30); the vortex bound and the gap are "not proved" along the trajectory (p. 31-32).
- So the PDF does not claim the mass gap. **The abstract on the Zenodo page does:** it speaks of an "unconditional mass gap" and names no hypothesis (wording as returned by the web tool, asked twice). The two do not agree, and the PDF is the one to go by. Our watch file lists this text as a claim of a complete proof; that is true of the web page only.

**2. The step that carries the uniform weak-coupling information.** It is (T) or (G), that is the hypothesis. What is proved is at very strong coupling: beta <= 2 x 10^-6 for the polymer estimate, beta < 1/18 for a gap in lattice units (p. 9, 46). The two steps named in the web abstract:
- *Vortex density bounded below on every scale.* Proved: the twist ratio does not change under blocking (Theorem 5.1, quoted p. 12), so it can be read at any scale. Not proved: a lower bound at any physical scale.
- *Log-Sobolev inequality uniform in the volume.* Proved for a single fibre (constant 2/N, p. 12). The boundary-uniform inequality for blocks is Hypothesis 12.9 (p. 436), and the mixing of the fine field given its surroundings is Lemma 12.4, marked open (p. 435).

**3. Kill tests.**
- U(1) and Z_2 at weak coupling: the text applies this test itself. There the hypotheses fail (p. 31; p. 451, Corollary 14.13(c)), so the implications survive. It says that what it proves on the fine scale holds word for word for U(1) (p. 34), and that a proof must use the sign of the one-loop coefficient or the non-abelian large fields (p. 255). By its own statement the implication uses only that the centre of the group acts non-trivially (p. 31). We found no line where a proved step uses that the group is non-abelian or that d = 4 to get smallness.
- theta = pi and five dimensions: not discussed in the pages read. The implications would hold there too; the whole question is again the hypothesis.
- **One loop and high temperature: (T) as worded is false (our argument, one reader).** "Every spatial torus" (p. 9; also Definition 14.11, p. 451, an infimum over all L_1, L_2, L_3) includes tori with a short side L_3 = 2a. Fix that side and let L_1 = L_2 grow. For large beta such a lattice is deconfined in direction 3: the winding loop P has long-range order, <P(0)* P(t)> >= c > 0 for 1 << t << L_1 (Borgs and Seiler, Nucl. Phys. B 215 (1983) 125, by infrared bounds; we know this theorem from a search summary only). But (T) and the text's Theorem 14.5 (p. 448) give |<P(0)* P(t)>| <= exp(-rho_* L_3 t) for all L_1. Let L_1 go to infinity, then t: contradiction. Since beta(a) goes to infinity, this happens for every small a. So the rho_2 of Definition 14.11 is 0 on the trajectory. The same remark applies to (G) if its boxes may wind around the short side.
  *Repair:* ask (T) and (G) only for sides of at least a fixed physical length. (P1') already has sides that are multiples of l (p. 165), so Theorem II is not touched. But Proposition 0.7(b), (h) and Theorem 8.8 then give (T) only on such tori, not on every torus as written.
- Smaller remark: Theorem 14.4 (p. 448), from gap to clustering, turns the axis of separation into the time axis by hypercubic symmetry. This is right in a symmetric infinite-volume state, not on a finite spatial torus with infinite time, where Proposition 0.7(d) seems to use it. The direction from clustering to the gap does not need it.

**4. Verdict.** Conditional, by its own words. Missing step: p. 9, Hypotheses 0.1 and 0.2. No broken step found in the implications we read, apart from the two repairable points above. *Not checked:* about 610 pages, among them the strong-coupling theorems, sections 3, 5, 6 and 7, the appendices, the numerical record, and the continuum input (C1) to (C5), which it quotes from the construction we also use (p. 496).

## B. Y. Wang, "The Yang-Mills Existence and Mass Gap Problem: A Complete Proof", [Zenodo 25476370](https://zenodo.org/records/25476370)

**1. Main theorem and hypotheses.** Theorem 3.1 (p. 4): for every compact simple group a non-trivial theory on R^4 exists, satisfies the Osterwalder-Schrader axioms and has a gap. No hypothesis is stated. But section 1.3 (p. 2) takes "all structural inputs" as theorems from eight earlier deposits by the same author (references 23 to 30), and several steps cite only these. Theorem 2.3 has a hypothesis of its own (below) that is never verified.

**2. The step that carries the uniform weak-coupling information.** Theorem 2.3 (p. 3): for a lattice gauge theory whose transfer-matrix spectra "do not accumulate at the origin under refinement", inf_L Delta_L >= c d_min/D > 0. It is not proved:
- The proof says that the ratio d_min/D "is exactly the statement" that the lattice gap scales like a times a fixed Delta (p. 3). That is the claim itself. The numbers c and d_min are not defined in the text.
- The hypothesis can be read in two ways. For the spectrum of H near 0 it is the conclusion. For the spectrum of the transfer matrix T near 0 it never holds: T is a compact, strictly positive operator on an infinite-dimensional space, so its eigenvalues do accumulate at 0.
- The three theorems quoted there (Prokhorov, spectral semicontinuity, Kato-Rellich) can carry a uniform bound to a limit. None of them produces one.

**3. Earlier step that already fails.** Theorem 2.1(ii) (p. 2): the Carleman condition, positive Hankel matrices and reflection positivity are said to give a rational generating function with twelve poles. They do not. *Checked:* the moments 1/(n+1) of Lebesgue measure on [0,1] satisfy the Carleman condition and positivity, and the Hankel determinants are positive at every size, so the rank is infinite (check_bc.py up to size 7; in general it is the Hilbert matrix). Kronecker's theorem (part iii) says that finite rank and rationality are equivalent, not that either holds. The certificate (2.3)-(2.4) is right as arithmetic (*checked:* det H_4 = 9803170112, det H_5 = 0), but nothing links that sequence to the Yang-Mills measure. It has rank four, while (2.1) has twelve poles.

**4. A checkable number that is not that of the theory.** (2.6), p. 3: beta_0 = 23/12 and beta_1 = 29/12, said to be the same for every group (section 5). For every pure gauge theory beta_1/beta_0^2 = 102/121 = 0.843 in any normalisation of g^2; here it is 348/529 = 0.658 (*checked*). 23/12 and 29/12 are the coefficients of SU(3) with five quark flavours: (11 - 10/3)/4 and (102 - 190/3)/16.

**5. Kill tests.**
- *U(1) and Z_2 at weak coupling, five dimensions, theta = pi:* Theorem 2.3 and Step P4 use compactness, reflection positivity and the hypothesis above. The proof would read the same in all these cases. For Z_2 at weak coupling the conclusion inf_L Delta_L > 0 is false, because the flux sectors on the torus become degenerate.
- *Where is the group non-abelian?* Section 5 (p. 5) says that only compactness, reflection positivity and simplicity are used, and simplicity only to have a single coupling. That does not exclude U(1), which has one coupling too. *Where is d = 4?* No estimate uses it.
- Step P3 (p. 4) and Theorem 2.4 use complete analyticity of the lattice measure. It is not verified at any coupling.

**6. Verdict.** First broken step: p. 2, Theorem 2.1(ii), the conclusion does not follow from the hypotheses. Decisive for the gap: p. 3, proof of Theorem 2.3, second sentence, the uniform bound is assumed. *Not checked:* the author's earlier deposits (references 23 to 31).

## C. E. S. Markov, "A Machine-Verified 236-Module Lean 4 Solution Architecture ..." (V.7.0), [Zenodo 25511464](https://zenodo.org/records/25511464)

**1. Main theorem and hypotheses.** Theorem 9.1 (p. 9): a list of properties holds together "under the structural, Haar-measure, and renormalization-tower conditions" of Modules 185, 201, 214 and 228 to 236. So it is conditional as stated, although the abstract says "unconditionally". The abstract reports no `sorry` and only the three standard axioms. That does not decide the matter: a hypothesis or a structure field is not an axiom, and Lean certifies the statement as written.

**2. The step that carries the uniform weak-coupling information.** Remark 1.1(ii) (p. 2) and Module 231 (p. 8), theorem `clay_two_outcome_dichotomy`. As described: either W(k+1) <= Phi(W(k)) at every scale k, and then the gap is certified; or there is a k_0 with Phi(W(k_0)) < W(k_0+1). This is true for every sequence of real numbers. It does not say which case holds for the Yang-Mills measure, and the text gives no proof of the first case. What is verified is a property of the function Phi (*checked:* Phi(1/25) = 0.0399 < 0.04). Module 236 (p. 9) keeps W(k) <= 1/25 by induction, but the bound for one step is the same one.
Other places where the content is put in and not derived:
- p. 3, Theorem 3.1: the "renormalization step" is R(beta) = (beta + Delta^2/beta)/2, Newton's iteration for a square root. It is a definition, not the result of integrating out links, and it does not contain asymptotic freedom.
- p. 7, Modules 215-220: exponential decay follows if the boundary coupling obeys W_max <= (1/48) exp(-m d). The decay is in the hypothesis.
- p. 6, (9): the integral of exp(-S) over large fields against Haar measure is at most e^-6. This is not a probability. *Checked:* for one SU(2) plaquette at beta = 250 the whole integral is 2.0 x 10^-4, twelve times smaller than e^-6, so the bound says nothing before one divides by the partition function.

**3. Kill tests.**
- *One loop:* p. 6, (3), has a decay rate above log 5 per lattice step for beta >= 250. On the continuum trajectory the lattice mass must go to zero, and p. 5, (3), of the same text says so. The two statements exclude each other.
- *U(1) and Z_2 at weak coupling:* the large-field bound on p. 6 uses only that the action of a plaquette with curvature at least 0.024 is at least 0.024 beta. This holds for U(1), and for Z_2, so the same lines would give U(1) a gap at weak coupling, where it is massless. The dichotomy does not mention the group at all.
- *theta = pi, five dimensions:* neither enters. The four-dimensional D4 lattice is used for the isotropy identity (3) and as the number 24.
- *Where is the group non-abelian?* A commutator trace (p. 6, Module 200) and the number q_min = 1/2 (p. 9, Module 236). As described, neither bounds the measure.

**4. Verdict.** First missing step: p. 2, Remark 1.1(ii) (details p. 8, Module 231): the bound for one renormalisation step is an alternative of a dichotomy, not a proved statement. *Not checked:* the Lean files. Our rule for this task was to download no code, so we did not see which hypotheses the Lean theorems carry, nor whether they compile. The verdict rests on the author's own description in the PDF.

## D. R. Gounder and S. Schmidt, "Matched-plane observations and the Wilson trace defect" (v1.1.1), [Zenodo 25505276](https://zenodo.org/records/25505276)

**1. What is proved.** 4D SU(2), weight exp(beta sum of half traces), so beta = b. Spatial side n = 2L, V = n^3, N = 3V links in a time slice. Their D_L = 2 log Z(L) - log Z(2L) is exactly our P(L; b).
- *Theorem 1 (p. 2).* Take p(x,y) = K(x,y)^2/Z(2L), the joint density of two opposite time slices, and read both slices through the same Gaussian channel at precision t. Let D(t) be the defect of the readings. Then D'(t) = E tr C_t >= 0, where C_t is the cross covariance of the two slices given the same reading z on both, and D_L is the integral of D'(t) over all t > 0. Also 0 <= D_L - D(t) <= 48 beta N/t.
- *Theorem 2 (p. 3).* At low precision D(t) is bounded through gauge invariance on each slice and the mean plaquette deficit delta. With delta of order (log beta)/beta (p. 4), D(c n^(-3/4)) goes to 0 as n and beta go to infinity, in any relation to each other.
- *Proposition 3 (p. 5).* An artificial gauge-invariant density with a shared sign, for which D(c n^(-3/4)) stays positive. So gauge invariance alone is not enough even at low precision; the small deficit is needed.

**2. The open middle range (p. 6).** Precision t from c n^(-3/4) up to any T_1 with T_1/(beta n^3) going to infinity. No bound that is uniform in the scaling limit is given; the authors say that a contribution of order one remains possible, and they claim no gap.

**3. Check on a small example (check_d.py; *checked*).** Z_2 gauge theory in time and one spatial square, a two-level system: 4 links, L = 2, coupling 0.6. Traces: D = 0.0063173214. Integral of E tr C_t: 0.0063173 (difference 3 x 10^-9). At t = 0.5 and 1 the derivative agrees to 6 or 7 decimals with finite differences from a full enumeration of the 16 x 16 kernel, a second route. The authors' own number for a binary square, 0.16407, is reproduced. We also went through the proof of the remainder 48 beta N/t and the estimate of delta by hand and found no gap. The counting in the proof of Theorem 2 and Proposition 3 were read, not recomputed.

**4. Relation to our form 1.** *Equivalent; neither weaker nor stronger.* On our window the coupling and n both go to infinity, uniformly in b, so both ends vanish there. Hence P(R_0/a_N; .) stays below 0.058 with a uniform margin if and only if the middle integral does. The formula moves the problem to one interval of t. It does not make it smaller.
- *Why the ends carry no information on the group:* for Z_2 at beta to infinity and fixed size, Z(s) tends to 8 times a pure exponential (the 2^3 flat sectors), so P tends to log 8 = 2.08, far above 0.058. Its deficit also goes to zero, so the low-precision argument should apply there too (we did not write this out). Then the whole failure sits in the middle range.
- *What a bound on the middle must use* is therefore the full list of section 7.3 of the paper.

**5. Verdict.** No error found. An exact and correct reformulation, honest about what is open.

## Does anything here help with the open statement?

- **D, a little.** D(t) increases, so P(L) >= D(t) for every t: any reading at finite precision gives a rigorous lower bound on P. That can show that a box fails, not that it passes. For an upper bound one now has an integrand that is a covariance and is non-negative; no method for the middle range is known to us from this text.
- **A, as a map only.** Page 255 (what a proof must use that is false for U(1)) agrees with our 7.3. Theorem 8.18 (p. 417) shows that a polymer bound with a constant independent of the sources is false at every coupling; we read the statement and part of the proof. Useful before anyone tries that route.
- **B and C: nothing** on forms 1, 2 or 3.

## Suggested changes elsewhere (not made)

- sources/watch/WATCH_20261223.md, section 3, row Whitford-Pollard: "claims the gap on the web page; the PDF states it as conditional on open hypotheses (p. 9, 11, 29 to 32)".
- Same file, N5: the open range is equivalent to form 1, both ends vanish on our window.
- paper/PAPER.md: no change needed. D may be cited in 7.1 as an exact formula for P.

## Pages of A that were read

1-15, 28-34, 40-43, 46-47, 93, 95, 165, 168-169, 171 (part), 255, 334-335, 411-414, 417, 435-438, 448, 451-454, 494-498.

## Files

- check_d.py: Theorem 1 of D on the two-level system, two routes (30 s).
- check_bc.py: arithmetic for B and C (1 s).
- Run with: python3 -I <file>
- Sources besides the four records: Borgs and Seiler 1983, [listing](https://scilit.com/publications/456519abc7a09715c306ea8c1cd41459), search summary only.
