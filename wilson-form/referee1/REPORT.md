# Referee 1 on WILSON_FORM.md (22 Dec 2026, 20:08 +04)

Independent reading of every proof, plus own code (check_referee.py, check_referee.log, 34 s, floating point, one process). PLANTED lines in the log are wrong statements that the program must refute; all are refuted. The document was not edited.

**Verdict.** Theorems 1, 2, 3, 4, 6, 7 are correct as statements about d = 4 (3 needs sides >= 4). Theorem 5 is correct for the Wilson action; for non-affine phi its window is stated for the wrong observable. **First false statement: section 0, item 4** ("all statements proved here hold in five dimensions"): Theorem 7 fails there. The transfer "(Tr) implies zero jump" is right but cites (Tr) in a form its own source has withdrawn. "(K) gives zero jump" is right.

## A. Changes needed, most serious first

### A1. Section 0, item 4: false for Theorem 7
Two links of M at one site on different axes lie in a common plaquette, which M would then meet twice. So the links of M at a site lie on one axis: at most 2 link ends per site, at most 1 link per site on average. Meeting each plaquette exactly once needs (d(d-1)/2)/(2(d-1)) = d/4 links per site. **Hence M exists only for d <= 4.** (d = 2: every second row. d = 3, 4: found by the author; the d = 4 list is confirmed here. d = 5: the linear programme with the site constraints is infeasible, log 7.) In d = 4 equality holds, so M is a union of full straight lines, one through every site.
So Theorem 7 is the one exact statement of the document that does see d = 5. The conclusion "no combination of them can exclude a jump in d = 4" is not proved either: the d = 4 statements carry other numbers (6, not 8), and the d = 5 transition is QUOTED numerics.

Replace "All statements proved here hold for SU(2) Wilson in five dimensions as well (6 becomes 8)." by:
> Theorems 1 to 6 hold for SU(2) Wilson in five dimensions as well (6 becomes 8 in Theorem 4; 5.7 is unchanged in Theorem 6, the last bound there becomes 0.17 (K cbar)^(1/2)/n^(5/2)). Theorem 7 does not: the set M exists only for d <= 4. In d = 5 a weaker form holds: let M' meet every plaquette at most once and add the plaquettes that M' does not meet to the sum in R_n.

Replace "So no combination of them can exclude a jump in d = 4." by:
> So an argument that uses these statements only in a form valid for both dimensions cannot exclude a jump in d = 4, if the transition in d = 5 is real.

Add at the end of the proof of Theorem 7:
> Links of M at one site lie on one axis (two axes would span a plaquette met twice), so M has at most one link per site, while d/4 are needed: such a set exists only for d <= 4, and for d = 4 it is a union of straight lines, one through each site. Weaker form, any d: if M' meets each plaquette at most once, then c_n <= u_n/b + (1/(number of plaquettes)) Var_n( sum_(l in M') rho_l r(b rho_l) + sum of the s_p not met by M' ), by the same proof and E s_p >= 0.

Section 8, row "SU(2), d = 5", column (K): replace by
> (K) is defined only through the weaker form of Theorem 7; it must fail if the transition is first order

### A2. Theorem 5: wrong observable when phi is not affine
The theorem is stated for every polynomial phi, but the tangent to the pressure in b gives the mean of phi(s_p), not of s_p. For non-affine phi the proof says nothing about the set of values of om(s_p). For Wilson nothing changes. Also S must be sum_p phi(s_p).

Replace "Window W_L(b) = set of values of om(mean plaquette over the planes) = [lo_L, up_L]." by:
> Here S = sum_p phi(s_p), and u, J refer to the mean of phi(s_p) (for Wilson, phi(s) = s: the mean plaquette). "Makes sense" means: all plaquettes at l lie in the box and the total degree is <= L. Window W_L(b) = set of values of om(average of phi(s_p) over the planes) = [lo_L, up_L].

Replace "so 6 mu(s) lies in [F'(b-), F'(b+)], and both ends occur" by:
> so (d(d-1)/2) mu(average of phi(s_p) over the planes) lies in [F'(b-), F'(b+)] (QUOTED: variational principle, Ruelle, Israel, Georgii), and both ends occur as limits of Gibbs states from b' < b and b' > b

### A3. Section 7: the sentence after the table contradicts the table
At b = 2.3 the ratio is 0.93, 1.10, 1.34 for n = 3, 4, 6: it rises by 44%, more than the stated 10% errors. Replace "no growth with n is visible on these sizes." by:
> The maximum over b shows no growth on these sizes (1.64, 1.45, 1.46), but at fixed b = 2.3 the ratio rises: 0.93, 1.10, 1.34.

### A4. Section 6, "Relation to (Tr)": right conclusion, wrong form of (Tr), undefined symbols
(i) P, D, (Tr), b_K, D' are not defined in this document. (ii) (Tr) for b' between 1/3 and b_K was withdrawn as insufficient in its source (ladder, Revision 1, item 3). (iii) The start (all b <= 1/3 pass) is quoted there, not proved. (iv) The quoted Theorem 1 of ../variance is stated for all b <= B at once; it is not needed: Theorem 6 and c_n <= 6 n^4 do it at the single coupling b. (v) "J = 0 does not imply (Tr)" stands under PROVED without a proof.
Replace the paragraph "**Relation to (Tr). ... does not imply (Tr)." by:
> **Relation to (Tr). PROVED, given ../weak-target Theorem 2.** Z = partition function, D(n;b) = 16 log Z(n^4) - log Z((2n)^4), P(T;b) = 2 log Z(T,(2T)^3) - log Z((2T)^4), both >= 0. If P(T;b) <= 1/46 for one even T, then J(b) = 0. Proof: by that theorem the excitation sum t(m;(2m)^3) at m = 2^k T tends to 0; its step (2), one side at a time, gives the same for all shapes between m^4 and (2m)^4, so D(2^k T;b) -> 0. Now use Theorem 6 at n = 2^k T with K = sup_i D(2^i n;b) and cbar <= 6 n^4 (since |S| <= 6 n^4): J(b) <= 0.74 K^(1/2) -> 0. QED
> (Tr), corrected form (../ladder, Revision 1): for every b' in (1/3 - 0.172, b_K - 0.172] and T on the dyadic orbits, P(T;b') <= 1/46 implies P(2T;b' + 0.172) <= 1/46; b_K = coupling above which another argument applies. With the start P <= 1/46 for b <= 1/3 (QUOTED there), (Tr) implies J = 0 for all b <= b_K. No implication from J = 0 to (Tr) is known.

### A5. Section 7: what (K) is equivalent to
Var(H_l | surroundings) <= 36 trivially, so R_n <= c_n <= 6 + R_n. **So (K) says exactly: max_(b<=B) c_n(b) = o(n) along some n = 2^k**, the condition already present in Theorem 6. Inequality (L) and the constant 1 are not used for "(K) implies J = 0", which holds for every bounded phi. Add after "no first-order transition.":
> Since |H_l| <= 6, R_n <= c_n <= 6 + R_n: (K) is equivalent to max_(b <= B) c_n(b) = o(n) along these n. Theorem 7 rewrites this condition; it does not weaken it. (In Theorem 6 take cbar >= 1, so that h -> 0.)

### A6. Section 6: "D' <= n^2 (192 kap D/b)^(1/2)" is not proved as printed
D'' <= 96 n^4 kap u/b' has to hold on the whole step to the left, where b' < b. Replace by:
> |D'| <= n^2 (384 kap D/b)^(1/2) as long as D <= 24 kap b n^4 (step at most b/2)

### A7. Theorem 3 and its summary
- With a side of length 3 the translates by e_2 and -e_2 share a plaquette. Replace "(for example l and its translates by e_2, -e_2, e_3)" by "(for example l and its translates by e_2, -e_2, e_3, in Z^4 or on a torus with sides >= 4)".
- Only stars are treated (not, for example, three links of one plaquette, or four in a row). Section 0, item 2: replace "Largest scale of this property: three links (Theorem 3)." by "Largest star with this property: three links (Theorem 3; other shapes not studied)."
- Reachability is true but not argued. Replace "|h_0| < 3^(1/2) and h are sums of the available free staples." by:
> |h_0| = (3h^2/(1+h^2))^(1/2) < 3^(1/2) is a sum of 3 unit vectors and h_j (h <= 5) a sum of 5. All these values occur: a transverse link of a plaquette with only one star link lies in no other plaquette that contains a star link, so the free staples can be prescribed one by one, with M_j = 1.
- Remark: "about 0.2 b at most (second order in y, h^2 = 2)" is an upper estimate. Replace by "at most 0.135 b (CHECKED, at h = 1.55; second order in y gives 0.19 b)".
- Section 8, row "SU(2), d = 2", first column: replace "same" by "every star (a link has only 2 plaquettes, so m <= 2)"; last column: "exact in infinite volume".

### A8. Theorem 6: cbar and h define each other
Replace "cbar = max of c_n over |b - b_0| <= h, h = (8 b_0/(n cbar))^(1/2) <= b_0" by:
> h with h^2 cbar(h) = 8 b_0/n, where cbar(h) = max of c_n over |b - b_0| <= h (h exists and is unique, because the left side increases from 0), h <= b_0. The bound stays true with any larger number in place of cbar

### A9. Smaller additions
1. Notation: "|grad_l| and Lap_l belong to the unit sphere S^3 (Lap_l s_p = -3 s_p)"; the constant 3 depends on it.
2. Theorem 4 (a): the lower bound for a plaquette in the plane (mu,nu) needs only ONE of the sides n_mu, n_nu to be even and >= 4. Box number: add "T even, T >= 4". (b), (c) are for b > 0.
3. Theorem 5, "Reading": the certificate claim needs one line: "If up_L < c, then c - ubar lies in the cone (squares + loop equations + symmetries): 1 is an interior point of this cone in degree <= L, because 2 +- 2 m m' = (m +- m')^2 + (1 - m^2) + (1 - m'^2), so separation applies and small rational rounding is absorbed (b rational). By compactness finitely many such certificates cover [0,B]."
4. Theorem 5: mark as QUOTED "one-link conditional laws determine the Gibbs specification for positive densities (Georgii, Theorem 1.33)".
5. Theorem 1 (b) for phi_P with non-integer P: phi_P is not analytic at s = -1, but psi is strictly monotone in |t| for every P != 1, so case 1 applies unchanged.
6. Section 0, item 1: "Every other analytic phi". Section 0, item 4: add "(EVIDENCE, 4^4)" to "between P = 4 and P = 5".
7. Section 0, item 3: the number 0.47 is now CHECKED by two programs (maximum 0.4690 at b = 1.52, step 0.01 up to b = 14; above that 3/(2b) < 0.11).

### A10. Credit
- Theorem 5 (b). Nearest prior art found: M. Cho and X. Sun, "Bootstrap, Markov Chain Monte Carlo, and LP/SDP hierarchy for the lattice Ising model", arXiv 2309.01016, JHEP 11 (2023) 047: convergence of the analogous linear hierarchy to an invariant measure is proved for Ising (abstract and summaries read, not the proof). Kazakov-Zheng 2404.16925v4 call convergence from Hermitian positivity demonstrated in model examples and the one from reflection positivity non-conclusive. No proof for lattice gauge theory was found in two searches. Replace "(b) is a compactness argument and may be known." by "(b) is a compactness argument; for the Ising model the analogous convergence is due to Cho and Sun (arXiv 2309.01016)."
- Quoted numbers of Kazakov-Zheng confirmed on the arXiv HTML page: lambda = 3.19, 3.48, 3.64, length 24, 0.1%, "a slight lack of numerical precision in the lower bounds", lambda = 2N^2/beta, so b = 8/lambda.
- Theorem 1: no earlier characterisation found in two searches (not a proof of novelty). Add (from memory, not opened): one-link law of SU(2), Creutz 1980; reflection positivity, Osterwalder-Seiler 1978; Barta 1937.

## B. Steps certified
- **Proposition 0.** Minimum of x(x-1+a)/(1-x)^2 is -(1-a)^2/(4a); threshold a = 7 - 2 sqrt 10. (ii) correct.
- **Theorem 1.** (a). (b) Case 1 correct, all six staples are attainable. Case 2: branch of arg exists if 0 is in the unbounded component; R^3 = 1 excludes it; -K lies in the unbounded component of the complement of K (maximum of |x|); Omega = -Omega; boundary in K and -K: contradiction. Only continuity is used. Additivity on a^2+b^2+c^2 <= 3/2 and halving give linearity. (c), (d) correct (N >= 3; at N = 2 the coefficient vanishes).
- **Theorem 2.** Both quotients recomputed by hand: D - 1 + 2k^2(kap+1)/(kap+3)^2 sin^2 and D - 1 + k^2(kap+2)/(kap+3)^2 sin^2; boundary terms vanish; D = 2 included. Own Galerkin gaps agree with the printed values in 3 digits. (b): Var f >= pq/(p+q) >= min(p,q)/2. Exponent 3(1 - 2^(1-P)) correct. (L) and the statements on zeros correct.
- **Theorem 3.** Concavity, both fibre cases, the vanishing fields (finitely many points, removed from an open connected subset of a sphere of dimension >= 2), the decreasing intersection, and m = D - 1. Tested with actual links on 4^4: exactly 2 maxima for m = 3, a full circle for m = 2, one maximum for other surroundings.
- **Theorem 4.** The factor of p crosses the reflection plane, so mu_0 is reflection positive. The crossing links at both planes are disjoint for side >= 4. g_j >= 0, mixture weights >= 0, int chi_j e^(bs)/w = n I_n/I_1 (n = 2j+1) nondecreasing. (b) subsolution: 3/(2x^2) <= 9/(4x^2). (c) both sides, (d) with 6 flat and 24 bent ordered pairs; it passes to the one-sided limits at a jump. Exact tests: SU(2) on 2D tori 4x4, 4x6, 6x6; Z_2 gauge theory in d = 3 on 4x2x2 by transfer matrix, including g >= 0 and the mixture formula. No exact 4D SU(2) test was made.
- **Theorem 5, Wilson.** All polynomials (not only loops) are test functions, which is what the Poisson equation needs; h is smooth in the staples; the limit is a Gibbs measure; windows are nested; width is upper semicontinuous, so one level serves [0,B]. (a) holds on finite tori: integration by parts is local and exact. Box bound and 4416 = 96 x 46 correct.
- **Theorem 6.** 6 n^2(2n-1) <= 12 n^3 dropped plaquettes per block; J <= cbar h + 8b_0/(nh); 2 sqrt 8 = 5.657; 2/sqrt 45 = 0.298.
- **Theorem 7 in d = 4.** The printed list meets each plaquette of 2^4 and 4^4 exactly once; total variance and (L) correct.
- **(K) implies J(b_0) = 0** for 0 < b_0 < B: correct, by Theorem 6 with cbar = o(n).
- Proof, CHECKED, EVIDENCE and QUOTED are kept apart except at A1, A3, A4.

## C. Not examined
The Monte Carlo runs were not repeated. van Enter-Shlosman, Creutz 1979 and 1981, van Zwet were not opened. ../weak-target Theorem 2 was read and used, not refereed again.
