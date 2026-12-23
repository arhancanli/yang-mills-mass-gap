# Adversary report on (S) of core-panel/probability/PROBABILITY.md section 3

23 Dec 2026. One agent, NOT REFEREED.
- Marks: PROVED (full argument here); CHECKED (computed); MODEL (physical argument); QUOTED (from memory, not opened).
- I read PROBABILITY.md in full and the SO(3) lines of cover-groups/COVER.md and weak-end/CONSTANTS.md. I did not read response-sign/.
- Notation as there: P_T(b) = 2 log Z(T;(2T)^3) - log Z(2T;(2T)^3); (S): P_T(b) >= 0.058 implies b P_T'(b) >= s_0 for T >= T_0, b >= B_0.

## 0. Verdict
**1. Yes, there is a counterexample with SU(2) link variables, no matter and one coupling: the adjoint plaquette weight exp(b chi_1(U_p)), i.e. lattice SO(3).**
- At large b, P_T(b) tends to **log 8 = 2.079** as T grows: a plateau far above 0.058, with b P_T' -> 0. So (S) fails for every s_0 > 0.
- *The counting is exact* (CHECKED, count.py). log 8 = log(|H^2| |H^0| / |H^1|) for the 4-torus, from the conserved Z_2 sign of the plaquettes.
- *That the 64 twist classes become degenerate is MODEL.* It is the same statement as SU(2) confinement, and COVER.md already counts q = 8 low levels for SO(3).
- *Everything else asked for holds:*
  - the model is homogeneous and isotropic;
  - it is reflection positive (positive character coefficients);
  - it is asymptotically free (the same perturbation theory around U_p = +-1);
  - (U) holds, since P is bounded at one physical size by about log 8 + O(1);
  - it even has a gap, and P never passes.
- It is the Z_2 filter (deconfined Z_2 topological order) manufactured in the infrared of a pure-SU(2)-link model. So (S) is not necessary for a gap.

**2. There is no such counterexample inside the Wilson universality class at large b, unless Wilson SU(2) itself fails.**
- For any centre-sensitive class function exp(b s(U)) with Wilson continuum limit, (S) at large b reduces to a property of the universal continuum box function F(z), z = physical size (MODEL, universality).
- The property that excludes the SO(3) plateau is centre sensitivity: a nonzero half-integer character coefficient, i.e. s(U) > s(-U). It makes the torus have a single sector.
- It is usable only for that, the topological plateau. It says nothing about a critical point of F at z of order 1, which is where (S) is hard.

**3. Theorem 3 is not empty, but (S) is not a weaker target in substance.**
- *Exact content.* (S) does not contain "no transition at finite b": photons satisfy it, and so may a confining-to-massless transition in which P rises. What (S) says, exactly:
  - (S1) for each T >= T_0 the passing set {b >= B_0 : P_T(b) < 0.058} is an initial interval [B_0, a_T);
  - (S2) a failing box keeps failing, with P_T(b) >= 0.058 + s_0 log(b/a_T).
- *What Theorem 3 gains.* With (U) this gives a length bound e^((sigma/r) b), which is more than a gap at every b.
- *But under the scaling hypothesis (MODEL),* the margin s_0/B_0 at the smallest coupling already forces dF/d log z <= -s_0/(C_0 B_0) wherever F >= 0.058. So the continuum box test passes at an explicit physical size: form 1.
- *Consequence.* Theorem 3 is weaker than the open statement only as a lattice implication. Any proof of (S) must prove form 1 in the crossover.

## 1. The counterexample: adjoint plaquette weight (lattice SO(3))
**Model.** Links U in SU(2), weight prod_p F(U_p), F(U) = exp(b chi_1(U)) with chi_1 = (tr U)^2 - 1 (spin 1). F(-U) = F(U).
- *Reflection positivity.* exp(b chi_1) has nonnegative character coefficients (QUOTED, standard Osterwalder-Seiler criterion).
- *Asymptotic freedom.* Weak coupling around U_p = 1 is SU(2) perturbation theory with g^2 proportional to 1/b. The bulk first-order transition of this action lies at moderate b (QUOTED from memory, about 2.5 in the usual normalisation) and is below any B_0.

**Sign decomposition. PROVED.**
- Split F = F_+ + F_-, with F_+ = F·1(tr U > 0) and F_-(U) = F_+(-U). Then Z = sum over sign fields sigma_p in {+-1} of int prod_p F_+(sigma_p U_p) dU.
- Fields sigma whose coboundary is nonzero on a cube force a plaquette far from +-1. Their weight is at most e^(-c b) per cube, and in 4D these defects (Z_2 monopoles) form closed loops with action proportional to b times length.
- Among closed sigma, exact ones are absorbed by link signs and give Z_+ (the weight F_+, untwisted). The cohomology class w in H^2(T^4, Z_2) = Z_2^6 gives Z_+^w, the twisted partition function of the narrow weight F_+. So, up to monopole loops,
  **Z = |B^2| sum over w of Z_+^w,  |B^2| = 2^(#links - #sites) |H^0|/|H^1|.**
- *Counting, CHECKED (count.py, exact GF(2) ranks).* On T x (2T)^3 and (2T)^4 for T = 1, 2, the sign field adds 2 log|Z^2_1| - log|Z^2_2| = log(|H^2||H^0|/|H^1|) = log(64·2/16) = **log 8** to P. The same program gives 0 in 2D, which agrees with the exact 2D character formula, and log 2 in 3D.

**Plateau. MODEL.**
- In the confining regime of the narrow weight F_+ (which is SU(2)-like), all twisted partition functions satisfy Z_+^w/Z_+ -> 1 as the box grows ('t Hooft; electric fluxes cost sigma L, magnetic ones vanish; QUOTED, standard).
- Above the bulk transition, monopole loops are dilute, and those winding the torus cost e^(-(c b - log 7) T). So the classes are stable sectors.
- Hence P_T(b) -> log 8 + P_+(T,b) -> log 8 at fixed large b as T -> infinity. In Hamiltonian terms this is the 8-fold ground state of Z_2 topological order on T^3, the q = |Z_2|^3 of COVER.md.
- So b P_T'(b) -> 0 on an unbounded set of T with P_T near 2.08. (S) fails for every s_0 > 0, B_0 and T_0.
- In the crossover (box of order xi), P runs from the perturbative value down to the plateau as T/xi grows. As b grows at fixed T it moves the other way, so its sign there is not decided by this argument. The failure needs only the plateau.
- *Why 3D and 2D differ.* In 3D the monopoles are points (instantons) with fugacity e^(-c b), so they mix the classes once T^3 e^(-c b) >> 1, and the plateau at log 2 is only transient. In 2D there is no constraint and no plateau. Only d = 4 gives a true plateau. That fits (S) being a 4D-specific question.

**What it shows.**
- (S) fails in a gapped, asymptotically free, reflection-positive, pure-gauge model with SU(2) links. So no argument for (S) may use only those properties.
- The panel's own warning is sharpened: "any argument for (S) that survives multiplication by a factor independent of b is wrong". Here the factor is the topological degeneracy 8, produced by the action itself.

## 2. Inside the Wilson class: why there is none, and the excluding property
- *Universality (MODEL).* For F(U) = exp(b s(U)) with s centre sensitive and a unique maximum at U = 1, the large-b limit at fixed z = T/xi(b) is the SU(2) continuum, with corrections of order 1/T^2 at fixed z.
  - Small boxes (T fixed, b -> infinity): P_T = (3/2) log b + log log b + O(1) for every such action, so b P' -> 3/2.
  - At z of order 1: b P_T'(b) = -C_0 b z F'(z)(1 + o(1)).
  So at large b, (S) holds for one such action iff it holds for Wilson: F'(z) < 0 at every z with F(z) >= 0.058, with the margin needed only at b near B_0 (section 3).
- *A fixed mixture* b(chi_(1/2) + kappa chi_1) is in the Wilson class for every kappa < infinity: thin twisted sheets cost about 2b per plaquette. The SO(3) plateau appears only at kappa = infinity.
- *Reparametrisation warning (PROVED, trivial).* (S) is not invariant under b -> beta(b). A slow but monotone beta, such as beta = log b, multiplies b P' by b beta'(b)/beta -> 0 and breaks the margin even for Wilson. So "one coupling" must mean weight exp(b s(U)) with s fixed. I used that reading.
- *Excluding property.* Centre sensitivity, s(U) > s(-U), equivalently a nonzero half-integer character coefficient. It makes the plaquette sign non-conserved and the torus single-sector.
  - Usable: it is already used in Lemma F of zeros/ and in strong coupling (half-integer plaquettes form closed surfaces).
  - But it rules out only the topological plateau. A local minimum, or an exact critical point, of F above 0.058 at z of order 1 would break (S) just as well, and nothing in centre sensitivity excludes it.
  - The panel's scenario ("light levels that do not depend on b") is exactly such a point. In continuum terms it is a set of several levels whose separation does not change with the box size over a range of sizes. Centre sensitivity says nothing about it.

## 3. Question 3: what (S) says beyond "no transition"
**Exact content. PROVED.** For each T >= T_0:
- (S1) {b >= B_0 : P_T(b) < 0.058} = [B_0, a_T) for some a_T in [B_0, infinity]. Proof: if P_T(b_1) >= 0.058, then P_T is increasing near b_1 and cannot return below 0.058 at larger b.
- (S2) for b >= a_T: P_T(b) >= 0.058 + s_0 log(b/a_T). Proof: integrate b P' >= s_0.

So (S) is monotonicity of passing in b, plus logarithmic growth of failure. Theorem 3 combines (S2) with (U): a_(T(b)) >= r b.

**(S) does not exclude transitions.**
- Photons: a_T = B_0 for every T, so (S) holds while there is no gap at any b.
- A transition at b_c from a confining phase (passing) to a massless one, across which P_T rises, satisfies (S) if P rises monotonically through it. Whether it does depends on the critical value of P compared with the massless value just above b_c. 4D U(1) at T = 2 is an example where it does not (b P' = -8.6 at b = 1.05).
- So "no transition" comes from (U), not from (S).

**What Theorem 3 gives beyond a gap at every b.** A length bound e^((sigma/r) b). That is not empty: a gap at every b carries no rate. It is not form 2 unless sigma/r < 4.0376, i.e. C < 0.058 + 0.405 s_0, as the panel says.

**Under scaling, (S) contains form 1 (MODEL).**
- Assume P_T(b) = F(z) + o(1) with z = c T e^(-C_0 b), uniformly for T >= T_0 and b >= B_0.
- At b = B_0, (S) asks -C_0 B_0 z F'(z) >= s_0 for all z >= z_0 = c T_0 e^(-C_0 B_0) with F(z) >= 0.058. So dF/d log z <= -eta, eta = s_0/(C_0 B_0), while F >= 0.058.
- Hence F < 0.058 for all z > z* = z_0 exp((F(z_0) - 0.058)/eta). That is: **the continuum box test passes at the explicit physical size z*, without using (U).**
- At larger b the condition only extends to smaller z, with a smaller margin.
- *Check on the panel's examples.* At z -> 0, F(z) ~ (3/2) log log(1/z), and (S) holds there with b P' -> 3/2, consistent with BOXNUMBER Theorem 3. U(1) has no running, so z is not defined and the argument does not apply; consistent with (S) holding for photons.
- *Consequence.* Proving (S) at the sizes Theorem 3 uses (box sizes from the (U)-size upwards, at couplings in [r b, b]) means proving a monotone decrease of F in the crossover with a uniform margin. Under scaling, that implies the continuum box test passing. So (S) is weaker than form 2 only through the non-sharp exponent of the lattice proof. As a statement about the theory, it is at least form 1.
- *Where the margin is used.* In Theorem 3 the factor s_0 log(b/b') is non-negligible only for b' = r b, i.e. across e^(C_0 (1-r) b) doublings of the physical size. Over any fixed range of physical sizes, s_0 log(b/b') = s_0 Delta/b -> 0. So the lattice argument travels exponentially far into the infrared to collect a fall of order 1, as the panel's "mean fall of order 1/b per doubling" says.

## 4. Self-review
- *The SO(3) plateau* rests on:
  - (a) confinement of the narrow weight F_+, which is the SU(2) confinement we cannot prove;
  - (b) stability of twist classes above the bulk transition (dilute monopole loops).

  Both are standard MODEL statements; neither is proved here. The log 8 itself is exact counting.
- *F_+ is discontinuous at tr U = 0.* It is still a positive class function, concentrated near 1 at large b. That it lies in the Wilson class is MODEL.
- *Is the counterexample "too far" from SU(2)?* It has a different global group (SO(3)). If the question is restricted to centre-sensitive weights, section 2 applies: there the only possible counterexample is Wilson itself.
- *Section 3* assumes uniform scaling in T and b, which is not proved. It is used only to show what (S) would mean, not as a step of any proof.
- *Reflection positivity* of exp(b chi_1) and the location of the bulk transition are QUOTED from memory.

## Files
count.py and count.log: GF(2) cohomology ranks for the two boxes, d = 2, 3, 4. 0.8 s. Nothing committed, nothing running.
