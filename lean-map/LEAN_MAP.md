# LEAN_MAP: which facts we take as given are theorems in the released Lean code

Written 22 Dec 2026 13:43 (+0400). Read and search only; nothing was built or run by us. No novelty claim. Not refereed.
Oct = sources/repo/OpenAI-YM-20261028, Nov = sources/repo/OpenAI-YM-20261104/lean. Paths without a prefix are Oct. Line numbers were filled in by script.

## 0. Result

1. **Every analytic estimate that Theorem B1 quotes (F3 on cubes, F4 to F7) is a theorem in the Lean source**, for the same Wilson family as the released October theorem. The one-cell bound
   (Lemma 23.2) is there in full strength, with the cutoff threshold chosen before the period.
2. **One input of B1 is not in Lean: the transfer operator on boxes with UNEQUAL sides.** The Lean lattice has one side length for all four axes. Only Proposition A (and Theorem 3 of COVER) needs it.
   It is a classical one-page statement, not a hard estimate.
3. **ML1, Theorem B2 and the one-inequality form still rest on the manuscript.** Lean has the exact blocking step, its bounds, uniqueness and analyticity of the tuning, but I found no statement comparing one full step at two periods
   and no recursion for the scalar per site.

**Grades.** PUB: part of a statement the comparators check (Oct `JointExistence`, Nov `Construction.Realizes`). INT: a theorem inside the release, outside the compared statement; it is kernel-checked when the release is compiled
(for Oct, FINDINGS section 7 records a clean rebuild of 9,470 modules, reported to us, not reproduced by us; for Nov we have no such record). TXT: manuscript only. TB: textbook fact that Lean does not state.

**Same family.** Oct's top theorem takes `R := Independent.fundedRun hG hb` and `R.family` (YM/Nonperturbative/Headlines.lean:21, YM/Independent/ConstructionRun.lean:30).
`Run.again` (YM/FullVolume/Cross.lean:73) is about EVERY run R: it gives `R.Ties`, whose field `control` is `Wcmain R.family`, and a full continuum hierarchy on that family along every order. So the INT facts below
that hold for every `Run`, or for every family with `Makes`, hold for the public October family. For November I did not trace how its family is built.

## 1. Fact by fact

### F1. Admitted periods. Verdict: WEAKER as a statement, same in the one builder I read
- Lean: `Schedule` (YM/Lattice/Scale.lean:28) has `period_four : 4 | R_p` and `period_strict`. PUB: `WilsonFamily.periodStrict` (PublicWilson.lean:38), and in Nov `WilsonTrajectory.periodFour`
  (Nov YangMills/CutoffTrajectory.lean:35). PUB: every strictly increasing sequence of listed periods has a refinement with a limit (`JointExistence`).
- INT: `Program.book` sets `period i := page (M+i)`, `page M = 4(M+1)` (YM/Price/Waits.lean:87, YM/Price/Waits.lean:102): all multiples of 4 from 4(M+1) on. But the exported results only say `Paid B a`
  (R_p above a threshold, YM/Price/Intent.lean:145) and `AsDivisors` (each integer c divides arbitrarily late periods, YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Pane/Divisors.lean:21).
- Missing: an exported lemma "every multiple of 4 above R_adm is in the list". Hence the list {2^k R_0} is not available from the statements. B1 does not need it (an unbounded list with 4 | R is enough); COVER Theorem 4(b) and section 5.4 of B_PROOF do.

### F2. Bare coupling depends on N and R. Verdict: SAME (INT); uniqueness and analyticity found on an internal family
- `History.Selected` (YM/RG/History.lean:234): `reaches : beta(N,p,0) = bar` for ALL N, p (this is Lemma 16.2); `running : |beta(N,p,m) - hatBeta m| <= eps s_m` for m large, uniformly in N, p; band [hatBeta/2, 2 hatBeta].
  PUB: `beta : N -> p -> R` with beta/log(1/a_N) -> slope uniformly in p (Oct `running`), and Nov `bare` with explicit two-sided window (Nov YangMills/CutoffTrajectory.lean:37).
- Prop. 34.1, first part: `analytic_tuning_test` (YM/UVExtension/Reports/Ultraviolet.lean:90): for |b| < radius there is a successful trial at (N, period n), it is the only one, and the bare coupling is analytic in b on the
  complex ball; the radius depends on the setup S only, not on N or n. It is attached to the family of `acme` (YM/UVExtension/Upland/Summit.lean:21), which also has `Makes`, `Wcmain` and a full hierarchy along every order.
- As the manuscript says, nothing bounds beta(N,p) - beta(N,p') by a constant.

### F3. Transfer operator, Z as a trace. Verdict: SAME ON CUBES, in kernel form; NOT FOUND for unequal sides
- One-step kernel `heat a beta X Y` = integral over the time links of the Wilson weight with half slice weights (YM/Slice/Positive.lean:54); continuous (YM/Slice/Positive.lean:61); positive definite for beta >= 0, any time axis a
  (`step_positive`, YM/Slice/Positive.lean:81).
- Trace: `partition_seen` (YM/Slice/Calendar.lean:34): the cyclic integral of n copies of `heat` is the partition function; `closed_eval` (YM/Slice/Sequence.lean:155): Z * expectation of a chronological word = cyclic integral of its slab kernels.
- Reflection positivity in site and link planes: `reflected_positive` (YM/Slice/Reflection.lean:98), for every `Cut n`.
- In our notation: Z_beta(n,n,n,n) = Tr T^n, T >= 0, on L^2 of one slice. TB used to pass from kernels to operators: Mercer (a continuous positive definite kernel on a compact space gives a positive trace-class operator, and cyclic integrals are traces).
  The code says itself "No finite-period Schatten theorem" (YM/TimeKernel/Trace.lean, header).
- **Missing.** `Site n = Four (Per n)` with ONE `n : Side` (YM/Lattice/Site.lean:19); slices, cuts and tilings use the same n. There is no Z(n1,n2,n3,n4), so nothing in Lean says Z(n;w) = Tr T_w^n for w different from (n,n,n), nor that Z does not depend on the order of the sides.

### F4. Slab operator bound (23.16). Verdict: SAME, in traced form, cubes
- `Tiling.enough` (YM/Cells/Present.lean:76), used in `Difference.reading` (YM/Extraction/Difference.lean:51). For a cylinder F at site o, slab width 2d lattice steps with d = a_m/a_N, and n = (2M)(2d), so 2M = R/(2 a_m) = p_s:
  if z_{a_m}(F) <= c and z_{a_m}(reflected F) <= c then | E[ (F-bar-reflected, F) repeated M times around the time circle ] |^{1/(2M)} <= c.
- With `closed_eval` and `colony` (YM/Slice/Calendar.lean:62) the expectation is Z^{-1} Tr (B*B)^M. So this is ||B(F,s)||_{p_s} <= Z^{1/p_s} z*_s(F), for s = a_m, link seams, any time axis. TB: Schatten norm = that trace; operator norm <= Schatten norm; trace Hoelder
  (Lean proves Hoelder for finite matrices, YM/Complex/Gaps.lean:124, and passes to the limit in YM/TimeKernel/Unit.lean:76).
- B1 uses F4 only on the cubic torus of side R, so the cube restriction costs nothing here.

### F5. One-cell bound, Lemma 23.2. Verdict: SAME, uniform in the period
- `Extraction.Wcmain` (YM/Extraction/Center.lean:38):
```lean
def Wcmain (C : Family G) := ∀ d (R ε : ℝ), 0 < R → 0 < ε → ∃ A : ℝ, 0 ≤ A ∧ ∀ m,
    C.ref d ≤ m → ∀ᶠ N in atTop, ∀ p, ∀ v : C.book.Ref d, ‖v‖ ≤ R →
    centeredBudget C ⟨d,v⟩ (A*C.S.a m^(-(d:ℝ)-ε)) m N p
```
- In our notation: for each weight d, label bound and eps there is A such that for every m past the reference level there is N_1(m) with: for ALL N >= N_1, ALL admitted R, all labels |v| <= bound and all sites o,
  z_{a_m,N,R}(O_N(v)(o)) <= A a_m^{-d-eps}, and the cylinder fits strictly inside its cell. N_1 does not depend on R.
- Proved in `gardena` (YM/MergeProof/Gardens.lean:19) and `Org.Assembly.wcmain` (YM/Org/Input.lean:75); holds for the public Oct family by `Run.again`. INT, not visible in the public statement.
- Difference: centred link-seam cells and s = a_m only. The manuscript's extra clause on interior offsets is not needed: B1 centres each slab at its own insertion.

### F6. Fixed-period limit along the full sequence. Verdict: STRONGER
- PUB (Nov): `FixedPointReturns.fixedPeriod` (Nov YangMills/FiniteVolume.lean:37): at every listed period, along ALL N, point moments converge uniformly on compact sets of separated points, for all lattice points within delta. Projection ties are allowed.
- INT (Oct): `FullVolume.PositionsUV C full` (YM/FullVolume/Profiles.lean:25), a conjunct of `Headline.WilsonExistence`; also all finite differences converge to derivatives.
- Then in R: PUB (Nov) `ContinuumLimit.pointwise` (Nov YangMills/Existence.lean:24): uniform on compact separated sets along the refined volumes. So the removal of generic positions in B_PROOF Step 4 is not needed.

### F7. Reconstruction in every phase. Verdict: SAME (parts PUB, parts INT)
| Piece we use | Lean | Grade |
|---|---|---|
| smooth kernels on separated points | `Reconstructed.smooth` ChallengeSpec.lean:129 | PUB |
| space H_0, vacuum, E_t self-adjoint contraction semigroup, transverse unitaries, (psi_A, E_t psi_B) = S(Theta A tau_t B) | `Chamber` YM/OS/Dynamics.lean:57, `Semigroup` YM/OS/Flow.lean:94, existence YM/OS/Dynamics.lean:106 | INT |
| bounded slab operators, norm <= C^n (n/r)^{Kn} (Lemma 42.1) | `Spread`, `AllCopy` YM/OS/Slabs.lean:111, existence `irons` YM/OS/Halves.lean:122 | INT |
| K = vectors fixed by all E_t | `ground` YM/OS/Core.lean:14 | INT |
| ground algebra A_0 on K, commutative; Omega cyclic | `algebra` YM/Phase/Mixture.lean:54, `Out.abelian` YM/Phase/Mixture.lean:78, `full` YM/Ground/Compress.lean:145 | INT |
| Omega separating | TB: commutative and cyclic | TB |
| S = average of S_alpha, measure of full support on all characters | `barycenter` YM/Phase/Mixture.lean:113; `Reconstructed.mixture` ChallengeSpec.lean:133 | INT, PUB |
| ker H_alpha = C Omega_alpha for EVERY character (Theorem 46.1) | `Completed.euclid`, `Completed.mink` YM/EveryPhase/Extension.lean:51, all characters YM/EveryPhase/Extension.lean:75 | INT |
| Wightman space of a phase onto its H_alpha | `Completed.into_onto` and `Almanac.links` YM/EveryPhase/Pack.lean:117; the clauses of `Attachment` are quoted in Appendix A | INT |
| Wightman axioms, unique vacuum, momentum in the forward cone | `Reconstructed.axioms` (chosen phase, PUB); every phase: `Reconstruction.characters` YM/Nonperturbative/HeadlineSpec.lean:79 (INT) | both |
| no field class lost in a phase | `retains` YM/Phase/Mixture.lean:143 | INT |
"H >= 0 with E_t = exp(-tH)" is the spectral theorem (TB); Lean works with E_t.

### F8. The scalar per site. Verdict: Lean keeps MORE than the manuscript states, but NOT the recursion we need
- `Rep.v` is a real field and enters as v * (number of sites) in `Rep.exponent` (YM/RG/History.lean:176). `Selected.starts`: v = 0 at level N and the representation equals the bare Wilson weight exactly.
  `partition_eq` (YM/RG/History.lean:242): the integral of the level-m density equals Z_beta(R/a_N) exactly, for every m <= N. The scalar is not discarded.
- Period-uniform lower bound relative to the scalar: `Rep.denominator` (YM/Vac/Shelter.lean:114).
- NOT FOUND: v_{m-1} = L^4 v_m + w_m with a formula for w_m (our (1.1)), any bound on w_m, any comparison of v at two periods.

### The exact blocking step and the regular and forced bounds. Verdict: SAME, one period at a time
- `History.Transfer` (YM/RG/History.lean:223): level-m density = `push` of the level-(m+1) density (exact, scalar included), and |beta_{m+1} - beta_m - slope log L_m| <= drift. `Selected.steps` and `represents`: true for all N, p, m < N.
- Bounds (`Conv.good`, `Activities.Valid`, YM/RG/Activities.lean:106): regular terms E: rooted weighted sum <= hatg_m^{11/5} (YM/RG/History.lean:84), E(1) = 0, zero affine Hessian on nonwrapping supports, smoothness order >= 6;
  forced terms K: hit sum <= exp(-(monitor)^{1/5}), monitor = exp((log log hatBeta)^2) (YM/RG/History.lean:85), disjoint supports covering exactly the flagged sites; threshold t = hatg * monitor. This is the class in B_PROOF 5.4, constants included, uniformly in N and R.
- `path_shared`: at equal N and m, the prescribed part (kernels, r_2, r_3, r_4) is THE SAME for two periods p, q. ML1 section 1 uses exactly this. It says nothing on E, K, v.
- These are existence statements for one selected history. Lean does not export that E, K are given by a rule that is local on the cover, which is what ML1 needs.

## 2. The estimates ML1 relies on

| ML1 input | In Lean? |
|---|---|
| Theorem 7.1 (one step, conclusion) | yes, `Transfer` + `Conv` (section above), only along the selected trajectory |
| prescribed data do not see the period | yes, `path_shared` |
| Theorems 17.4, 19.1 (full convergence of beta and the normalised E, K at fixed period) | INT, on the `acme` family: header and lemmas of YM/UVExtension/Upland/Summit.lean:48 (Appendix A); I read the header, not the whole proof chain |
| Prop. 34.1 (unique target, analytic, radius independent of N, R) | INT, see F2 |
| partition bounds at unit scale [p.197] | INT, `Rep.denominator` |
| local comparison of KERNELS at two periods | partly: YM/Push/FREE_RESOLVENT/{PatchComparison,PeriodAffine,Windows}.lean compare cut resolvents on a common nonwrapping patch |
| same E, K, F_i(1) for nonwrapping labels at two periods (Prop. 3.1) | NOT FOUND |
| rooted bound on the removed constants F_i(1) on the complex ball (Read-off 1) | NOT FOUND as a statement |
| reset estimates with a free eps_kin (Read-off 2), monotone supports (Read-off 3) | NOT FOUND as statements |
| flat Gram matrix: gap on a complex strip, log det per cell at two periods (Lemma 4.1) | NOT FOUND in this form; block covariance gap at one period: YM/AnalyticBridge/NONFLAT_COVARIANCE_LOCALITY/Gap.lean:10 ff. |
| Lipschitz constants (1/3, 1/(4r_m)), (4a_m/3, a_m/r_m) [p.201] | not located by name; not claimed either way |
| schedule growth S' and the enlarged period threshold | not exported; `Paid.volume` fixes thresholds of the release's own choice |

## 3. Corollary

**Rest on Lean-checked facts plus textbook functional analysis only (no manuscript-only estimate):**
1. *Core implication.* If for unboundedly many admitted R and all N >= N(R) the transfer operator of the CUBIC torus R/a_N at beta_N(R) has lambda_2/lambda_1 <= exp(-m a_N) and sum_{i>=2} (lambda_i/lambda_1)^{R/(2a_N)} <= delta_R -> 0,
   then every extracted continuum theory has gap >= m, one vacuum and one phase. (B_PROOF section 3, Steps 2 to 6; only cubes occur.)
2. *COVER Theorem 4(a)*, the same with at most q low levels: a gap >= m in every phase, for every closed matrix group with simple Lie algebra.
3. *B_PROOF 6.1* once (T) is replaced by the hypothesis of item 1.

**Rest on the same facts plus lemma RECT:** Proposition A, **Theorem B1 with its cube test (T)**, COVER Theorem 3. COVER Theorem 4(b) needs in addition the period list {2^k R_0} (F1).
RECT: for beta >= 0 and any sides, Z_beta(n1,...,n4) = Tr T_w^{n_i} with T_w >= 0 trace class, for each choice of the time direction i. The proof on [p.265-266] is elementary and never uses equal sides; the Lean proof is written for cubes only.

**Still rest on manuscript-only estimates:** ML1, Lemmas P1 and P2, Theorem B2, the one-inequality form (5.1), Theorem B3. Shortest list, all inside ONE blocking step:
- **M1. Locality on the cover.** Regular and forced coefficients of a label that does not wrap are the same function at every larger period (ML1 Prop. 3.1, rows 2 to 12; contains Read-off 3 and Stipulation S).
- **M2. The scalar.** v_{m-1} = L^4 v_m + w_m with formula (1.1), and the rooted, exponentially weighted bound on the constants F_i(1) on the complex unit ball (Read-off 1).
- **M3. The reset step with a free kinetic number** |eps| <= 1 (Read-off 2).
- **M4. The flat Gram matrix**: finite range, two-sided bounds, one symbol for all periods; it gives log det per cell up to exp(-c R/a_{m-1}).
- **M5. The schedule**: the stage constants grow no faster than hatBeta_m (S'), and the period threshold of ML1 section 1.
B3 also needs ML2 (not proved anywhere). None of M1 to M5 is used if (T), or item 1, is proved directly at the couplings beta_N(R).

**Nothing here bears on whether (T) or (5.1) is true.** That remains the open mathematical statement.

## 4. Searches behind "not found"

Case-insensitive, all *.lean, number of files Oct / Nov: `schatten` 4/4 (comments only where read); `hilbert.?schmidt` 0/0; `transfer (matrix|operator)` 1/4; `free energy` 1/4; `mass gap` 2/4 (disclaimers in Oct);
`two periods|both periods|different periods|two volumes|larger period` 10/43 (first hits read: kernel comparisons, comments); `unequal|anisotropic|rectangular|elongated|time extent|temporal extent` 39/88 (first 24 lines read: other meanings).
Lattice types with a side per axis (`Axis -> Side`, `Site (n : Axis -> _)`, `Axis -> N+`): 0 hits in both. Scalar recursion: `v :=` in the folders of the step recipe, RG, schedule and coupling reset, no recursion for `Rep.v` seen;
YM/SectorTools/ACTUAL_SCALAR_LEDGER bounds a one-block Gaussian scalar up to a tolerance. A statement hidden under an unusual name can have been missed: the internal names are not descriptive.

## 5. Limits of this map

1. Read-only. INT facts are as good as the release's compilation, which we did not repeat; PublicTheory.lean has the hash mismatch recorded in FINDINGS section 7.
2. I read the statements and the definitions named here. I did not check the proofs or every definition underneath (for example `Interior`, `Realizes`, `Contour`).
3. Appendix A was inserted by script. Where the table points to it, compare the quoted clauses before citing.

## 6. Next attacks, in order

1. RECT in our own small Lean file, independent of the release (compact group, continuous class function weight, four side lengths). It would close Proposition A and B1 completely up to textbook operator theory.
2. One Lean theorem, for a machine that can build the release: `exists C, Makes, Wcmain C, PositionsUV C full, and Final along every order`, read off from `Run.again` and `Nonperturbative.existence`; plus the lemma that every multiple of 4 above the threshold is listed.
3. M1 and M2 as statements about the release's own step construction: start from PatchComparison.lean and the definition of the regular and forced families of one step.

## Appendix A. Verbatim extracts (inserted by script)

**YM/Slice/Calendar.lean:34**
```lean
lemma partition_seen (β : ℝ) : closed (trans n G a) (List.replicate n.val (heat (G := G) (n := n) a β)) =
    (partition G n β:ℂ) := by
  have ht := closed_eval (List.replicate n.val (Brick.step a G n)) β 0 (duration_temp _)
  simpa only [cores,List.map_replicate,Brick.step_pulse, funext (crossing _ _), moment, integral_const,
```

**YM/Cells/Present.lean:76**
```lean
theorem enough {β} (H : Seam G n β) {t : Per n} (o : Site n) (hq : t+T.side.val=o a) (B : Brick a G n)
    (h : B.width=2*T.side.val) {p : ℕ} (hp : 0<p) (hC : (p+p)*B.width=n.val)
    (F J : Config G n → ℂ) (A : ℝ) (hf : F=B.value t) (hw : ∀ x, J x=star (F ((T.locus a o).pullC G x)))
    (ha : Interior (T.chamber 0) F) (hb : Interior (T.chamber 0) J)
    (he : T.rootTest β F≤A) (hr : T.rootTest β J≤A) :
    ‖moment β (Time.word (Time.column B p) t)‖^(Holder.rate p) ≤ A := by
  classical
  let g := Sum.elim (fun i : Fin p => 2*(2*i.val)) (fun i : Fin p => 2*(2*i.val+1))
  let f := Sum.elim (fun _ : Fin p => J) (fun _ : Fin p => F)
```

**YM/Next/BOUNDARY/Core.lean:156**
```lean
structure Attachment (F : Wightman S) (V : Chamber T timeAxis) (U : F.operators.H →L[ℂ] V.H) : Prop where
  acts : F.action.Intervenes (C:=V) U F.operators.vacuum
  linked : ∃ (A : Spread V) (B : Small S V), B.concretized A
  smears (n : ℕ) (v : Fin n → S.Union) : ∃ Ψ : Joint n →L[ℂ] F.operators.H,
    ExtendsTensor F.operators v Ψ ∧ ∀ (A : Spread V) (B : Small S V), B.concretized A →
      ∀ f : Joint n, Tendsto (hot B v f) (edgeFilter n) (𝓝 (U (Ψ f)))

/-- This in particular retains the actual field words on the common domain. -/
theorem Attachment.traces (u : Attachment F V U) (w : B.concretized A) (b : Sentence S) :
    Tendsto (B.heatCup b) till (𝓝 (U (F.operators.vector b))) := by
  let v := fun i => (b.get i).1
  let f := fun i => (b.get i).2
  obtain ⟨Ψ, hΨ, hw⟩ := u.smears _ v
  have he := hw _ B w (Joint.materialize _ f)
```

**YM/UVExtension/Reports/Ultraviolet.lean:90**
```lean
lemma analytic_tuning_test (S:Spire.Uses R hG) {Y:Org.Bolt A}
    (H:Upland.Arc R S Y) (b:ℝ) (hb:|b|< Upland.Arc.radius S) (N n:ℕ) :
    S.Success b N n (S.realBeat b N n N).beta ∧
      (∀ r, S.Success b N n r → Complex.ofReal r=Upland.Arc.betaK S N n N b) ∧
      AnalyticOnNhd ℂ (Upland.Arc.betaK S N n N) (Metric.ball (0:ℂ) (Upland.Arc.radius S)) := by
  have h : (b:ℂ) ∈ Broad A.B.a:= mem_ball_zero_iff.mpr ((Complex.norm_real b).trans_lt hb)
```

**YM/OPE/Replicas/Thumb.lean:33**
```lean
structure Arc (R:Rep G f)(L:(V×slotsZ)→ Config G f→ℂ)(K:(V×slotsZ)→ℕ→ Config G f→ℂ)(Y:Config G f→ Poly (Names V slotsZ))(v:V)(P:V→Motion)(E:V→Site f)(B:V→Equiv.Perm V)(o:(V×slotsZ)→Site f)(w:(V×slotsZ)→ℝ)(d e t a b:ℝ)(pepper:(V×slotsZ)→ℂ): Prop where
    see : ∃ F Z, ∃ (ψ:(V×slotsZ)→ Response G f), Garnish R.p o ψ w e b∧ relates v P E ψ ∧ Towed w id F R.p.B d t ∧ Towed w Prod.fst Z R.p.B e a ∧ (∀ i,Burns o i (F i) R.p.threshold) ∧(∀ i,Flow o i (Z i) R.p.threshold)∧ Horn v P E B F Z ∧ (∀ i U,(Z i U).part (Names V slotsZ).quiet=profile R.activitie
variable {k:(V×slotsZ)→ℕ→ Config G c→ℂ}{L':(V×slotsZ)→ Config G c→ℂ}
    {Z':Config G c→Poly (Names V slotsZ)}{ζ Z ξ ν ρ:ℝ}
lemma thru (p:Arc A L' k Z' v P E B b w (u+ζ) e x φ c' g)(hA:A.activities.Valid A.p d ν)(hw:∀ i,0<w i)(hu:0 ≤ c')(hp:Occupancy b N)(ht:0 ≤ u+ζ)(hk:((A.p.B+A.p.B+1:ℕ):ℝ)^4*(φ+N*siteFactor A.p.B*c')≤e-(u+ζ))
    {w':(V×slotsZ)→ℝ}(hw':∀ i,0<w' i)(hB:Repegs b A.p.B w w' ζ Z (Names V slotsZ))(hz:0≤ Z)(he:Z*x ≤ ξ)(hh:Z*(Real.exp (φ+ N*siteFactor A.p.B*c')-1)≤ ξ)(hC:∀ i U,(Z' U).part ((Names V slotsZ).fire i)=coin A (L' i) (k i) U)(hy:∀ i,Dominated (k i))(hit:∀ U,A.eval U≠0): Serves A L' (fun i=>profile A.ac
    obtain ⟨F,K,ψ,ha,hr,hT,hW,hF,hH,ho,hI,hP,rfl⟩:=p.see
    let l U:= Mach (Names V slotsZ) g+∑ i,F i U; have hn:∀ U: Config G c,(l U).part (Names V slotsZ).quiet=0:=by intro U; unfold l; simp_rw [Poly.part_plus,Poly.part_sum,mute, show ∀ i,(F i U).part (Names V slotsZ).quiet=0 from (fun i=> (hF i).sil U),sum_const_zero,add_zero]
    obtain ⟨H,hQ,hN,hJ⟩:= curtainC A ψ K l ha hH hI hA hn (fun U s hp=> by unfold l; rw [Poly.part_plus,hush _ _ hp,zero_add]) hw hu hp hF hT hW (by ring) ht hk hw' hB hz he hh hP hC hy hit
    refine ⟨_,_,H,hQ,hN, ?_,hJ⟩
    intro i hi; have ho:= ho i hi; exact ⟨ho.1,fun U=> ⟨fun s=> Harps ((ho.2 U).1 s),fun j=> Harps (reborn v i _ _ _ K ψ _ _ ho.1 (hr _ hi) ((ho.2 U).2) j)⟩⟩
end YM.MergeProof.Ribbons.ManyCopies

```

**YM/MergeProof/North/Thumb.lean:38**
```lean
structure Arc (R:Rep G f)(L:Name V→ Config G f→ℂ)(K:Name V→ℕ→ Config G f→ℂ)(Y:Config G f→ Poly (Aged V))(v:V)(P:V→Motion)(E:V→Site f)(B:V→Equiv.Perm V)(o:Name V→Site f)(w:Name V→ℝ)(d e t a b:ℝ)(pepper:Name V→ℂ): Prop where
    see : ∃ F Z, ∃ (ψ:Name V→ Response G f), Garnish R.p o ψ w e b∧ relates v P E ψ ∧ Towed w id F R.p.B d t ∧ Towed w Prod.fst Z R.p.B e a ∧ (∀ i,Burns o i (F i) R.p.threshold) ∧(∀ i,Flow o i (Z i) R.p.threshold)∧ Horn v P E B F Z ∧ (∀ i U,(Z i U).part (Aged V).quiet=profile R.activities (fun j=>Co
variable {k:Name V→ℕ→ Config G c→ℂ}{L':Name V→ Config G c→ℂ}
    {Z':Config G c→Poly (Aged V)}{ζ Z ξ ν ρ:ℝ}
lemma thru (p:Arc A L' k Z' v P E B b w (u+ζ) e x φ c' g)(hA:A.activities.Valid A.p d ν)(hw:∀ i,0<w i)(hu:0 ≤ c')(hp:Occupancy b N)(ht:0 ≤ u+ζ)(hk:((A.p.B+A.p.B+1:ℕ):ℝ)^4*(φ+N*siteFactor A.p.B*c')≤e-(u+ζ))
    {w':Name V→ℝ}(hw':∀ i,0<w' i)(hB:Repegs b A.p.B w w' ζ Z (Aged V))(hz:0≤ Z)(he:Z*x ≤ ξ)(hh:Z*(Real.exp (φ+ N*siteFactor A.p.B*c')-1)≤ ξ)(hC:∀ i U,(Z' U).part ((Aged V).fire i)=coin A (L' i) (k i) U)(hy:∀ i,Dominated (k i))(hit:∀ U,A.eval U≠0): Serves A L' (fun i=>profile A.activities (k i)) Z' v
    obtain ⟨F,K,ψ,ha,hr,hT,hW,hF,hH,ho,hI,hP,rfl⟩:=p.see
    let l U:= Mach (Aged V) g+∑ i,F i U; have hn:∀ U: Config G c,(l U).part (Aged V).quiet=0:=by intro U; unfold l; simp_rw [Poly.part_plus,Poly.part_sum,mute, show ∀ i,(F i U).part (Aged V).quiet=0 from (fun i=> (hF i).sil U),sum_const_zero,add_zero]
    obtain ⟨H,hQ,hN,hJ⟩:= curtainC A ψ K l ha hH hI hA hn (fun U s hp=> by unfold l; rw [Poly.part_plus,hush _ _ hp,zero_add]) hw hu hp hF hT hW (by ring) ht hk hw' hB hz he hh hP hC hy hit
    refine ⟨_,_,H,hQ,hN, ?_,hJ⟩
    intro i hi; have ho:= ho i hi; exact ⟨ho.1,fun U=> ⟨fun s=> Harps ((ho.2 U).1 s),fun j=> Harps (reborn v i _ _ _ K ψ _ _ ho.1 (hr _ hi) ((ho.2 U).2) j)⟩⟩
end YM.MergeProof.Ribbons

```

(not found: /-! No restriction in YM/UVExtension/Upland/Summit.lean)

**YM/UVExtension/Camp/Minuet.lean:3**
```lean
/-! # Mesh- and period-uniform complex shooting. Unique trajectory in normalized
    ball (all meshes & arbitrary licensed data). Real slice property requires
    descent closures dealt with later on actual cost purchases. -/
set_option autoImplicit false
noncomputable section
namespace YM.UVExtension.Camp
open Function Set Filter RG Lattice Wilson Precision
open Lamppost AnalyticBridge VerifiedReset Collection
open Oriel Oriel.Charted Push Push.AbsoluteSums Metric RG.Shoot Complex Finset
open scoped Topology ContDiff Matrix.Norms.Frobenius NNReal Classical
variable {G : Gauge} (h:G.Simple)(T:Levels G)
variable (N:ℕ)(X : ℕ→Type)[∀ i,NormedAddCommGroup (X i)] [∀ i,NormedSpace ℂ (X i)]

namespace Cart
```

**YM/Push/FREE_RESOLVENT/PatchComparison.lean:7**
```lean
/-!
# Compare arbitrary periods in the interior of matched patches

Transport from both periods to ONE numbering in the patch. Same lengths,
parameters, placement and slots there; allow different worlds outside.
No treating resonance grids or periodizing an inverse after an unrelated
tree choice. Match includes all colors used, though comparisons at one
column need only the distance hypotheses to excluded coordinates. Theorem
`shared_price` is usable in nonuniform geometries too (local discrepancy in
precision on *matched patch*, not whole operator or inverse).
-/

set_option autoImplicit false
noncomputable section
namespace YM.FreeResolvent
open Lattice Matrix RG Precision Bloch Laurent Tree Bid
open scoped BigOperators

section Two
variable {X Y ι ι' κ : Type*} [Fintype ι] [Fintype ι'] [Fintype κ] [DecidableEq ι] [DecidableEq ι'] [DecidableEq κ]

-- pull metrics with exact numerical costs
```

(not found: theorem in YM/AnalyticBridge/NONFLAT_COVARIANCE_LOCALITY/Gap.lean)

**All places in Oct YM where a schedule record is built (grep)**
```
YM/Price/Waits.lean:98:  schedule := {
YM/Price/Waits.lean:103:    period_strict i j hij := by change 4*_ < (4:ℕ)*_; omega
YM/Price/Waits.lean:104:    period_four i := by simp [page] }
```

**October files used above that differ or are absent in November:** Extraction/Center, Cells/Packing, Cells/Present, RG/History, RG/Activities, OS/Slabs, Phase/Mixture, EveryPhase/Extension, Lattice/Site, Lattice/Scale, UVExtension/Reports/Ultraviolet, UVExtension/Upland/Summit (of 27 compared)
