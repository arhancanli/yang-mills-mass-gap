import Lean

/-!
# Axiom check on the compiled files

    lake env lean --run scripts/CheckAxioms.lean MODULE ...

`check.sh` runs this after `lake build`.  The program loads the compiled files of the modules as
data.  It does not run code from them, and it does not read the source files or the output of the
build, so nothing that a source file prints, or fails to print, can change the result.

It exits with an error unless
1. every module named on the command line has a compiled file;
2. no module of the release declares an axiom, and no safe declaration uses an unsafe or partial
   one (for its compiler Lean adds unsafe helper copies, `f._unsafe_rec`, of recursive functions
   `f`; they are allowed as long as no safe declaration uses them);
3. everything that is reachable from any declaration of the release, through the whole of Mathlib,
   rests on `propext`, `Classical.choice` and `Quot.sound` only (`sorry` is the axiom `sorryAx`,
   `native_decide` adds an axiom of its own);
4. every name in `mainTheorems` is a theorem declared in the release.
For each of these it prints the axioms found by `Lean.collectAxioms`, the function behind
`#print axioms`.
-/

open Lean

/-- The three axioms of Lean's standard library. -/
def allowed : Array Name := #[``propext, ``Classical.choice, ``Quot.sound]

/-- The main theorems of the two libraries. -/
def mainTheorems : Array Name := #[
  -- YMFinal.lean
  `QV.LatticeGauge.weights_exist,
  `QV.LatticeGauge.weights_unique,
  `QV.LatticeGauge.gap_of_one_box,
  `QV.LatticeGauge.tail_of_one_box,
  `QV.LatticeGauge.gap_all_shapes,
  `QV.LatticeGauge.tail_all_shapes,
  `QV.LatticeGauge.gap_of_two_cubes,
  `QV.LatticeGauge.gap_of_weak_test,
  `QV.LatticeGauge.small_beta_gap,
  `QV.LatticeGauge.gap_SU,
  `QV.LatticeGauge.gap_SU2,
  -- Consequences.lean
  `QV.LatticeGauge.test_of_two_cubes,
  `QV.LatticeGauge.small_beta_test,
  `QV.LatticeGauge.gap_window,
  `QV.LatticeGauge.tail_of_weak_test,
  `QV.LatticeGauge.weak_test_at_zero,
  -- YMLadder.lean
  `QV.LatticeGauge.boxNumber_eq_wilsonZ,
  `QV.LatticeGauge.boxNumber_le,
  `QV.LatticeGauge.boxNumber_small,
  `QV.LatticeGauge.boxNumber_double,
  `QV.LatticeGauge.transport_zero,
  `QV.LatticeGauge.gap_of_transport,
  `QV.LatticeGauge.tail_of_transport,
  `QV.LatticeGauge.gap_on_orbits,
  `QV.LatticeGauge.gap_of_orbit_transport,
  `QV.LatticeGauge.orbit_transport_iff_ranges,
  `QV.LatticeGauge.window_too_short,
  `QV.LatticeGauge.gap_of_chains,
  `QV.LatticeGauge.chain_iff_box,
  `QV.LatticeGauge.SU2Transport_iff,
  `QV.LatticeGauge.SU2_gap_of_transport,
  -- Ladder.lean and LadderBox.lean
  `QV.Ladder.rangeTransport_of_transport,
  `QV.Ladder.passes_boxSize,
  `QV.Ladder.boxSize_le,
  `QV.Ladder.passes_on_orbit,
  `QV.Ladder.passes_of_transport,
  `QV.Ladder.orbitTransport_iff,
  `QV.Ladder.passes_of_orbitTransport,
  `QV.Ladder.passes_of_chains,
  `QV.Ladder.chain_iff,
  `QV.Ladder.pass_double,
  `QV.Ladder.run_transport,
  `QV.Ladder.run_rangeTransport,
  `QV.Ladder.run_not_transport,
  `QV.Ladder.run_not_rangeTransport,
  `QV.Ladder.point_base_insufficient,
  -- LadderRemarks.lean
  `QV.Ladder.Referee.range_vacuous,
  `QV.Ladder.Referee.range_anti,
  `QV.Ladder.Referee.range_iff,
  `QV.Ladder.Referee.rate_lt_of_fail,
  `QV.Ladder.Referee.not_range_of_no_box,
  `QV.Ladder.Referee.orbit_of_range,
  `QV.Ladder.Referee.orbit_of_strict,
  `QV.Ladder.Referee.conclusion_without_range,
  `QV.LatticeGauge.Referee.range_trivial,
  `QV.LatticeGauge.Referee.variant_of_form3,
  -- the threshold 0.058: Wilson58.lean, Ladder58.lean, OneBox.lean, LargeBox.lean
  `QV.LatticeGauge.gap_of_one_box_058,
  `QV.LatticeGauge.gap_of_one_box_058_17,
  `QV.LatticeGauge.tail_of_one_box_058,
  `QV.LatticeGauge.gap_of_one_box_055,
  `QV.LatticeGauge.gap_of_one_box_052,
  `QV.LatticeGauge.gap_of_one_box_049,
  `QV.LatticeGauge.gap_of_box_two,
  `QV.LatticeGauge.gap_of_one_box_030,
  `QV.LatticeGauge.test_double_058,
  `QV.LatticeGauge.gap_SU_058,
  `QV.LatticeGauge.gap_SU2_058,
  `QV.LatticeGauge.gap_SU2_box_two,
  `QV.LatticeGauge.gap_SU2_030,
  `QV.LatticeGauge.gap_of_transport_058,
  `QV.LatticeGauge.SU2_gap_of_transport_058,
  `QV.Growth.start_070_false,
  `QV.Growth.start_one_false,
  `QV.LatticeGauge.gap_of_large_box_058,
  `QV.LatticeGauge.tail_of_large_box_058,
  -- the final theorems: Frequent.lean and Gap58.lean (threshold 0.058), SlabGap.lean (1/46)
  `QV.Continuum.Wilson.mass_gap_of_frequent_test_058,
  `QV.Continuum.Wilson.mass_gap_SU_frequent_058,
  `QV.Continuum.Wilson.mass_gap_SU2_frequent_058,
  `QV.Continuum.Wilson.decay_of_frequent_test_058,
  `QV.Continuum.Wilson.mass_gap_of_test_058,
  `QV.Continuum.Wilson.mass_gap_SU_058,
  `QV.Continuum.Wilson.mass_gap_SU2_058,
  `QV.Continuum.Wilson.decay_of_test_058,
  `QV.Continuum.Construction.gapAt_of_test_058,
  `QV.Continuum.Construction.decay_of_gapAt,
  `QV.Continuum.Construction.mass_gap_of_gapAt,
  `QV.Continuum.Wilson.osState,
  `QV.Continuum.Wilson.mass_gap_of_test,
  `QV.Continuum.Wilson.mass_gap_SU,
  `QV.Continuum.Wilson.mass_gap_SU2,
  -- the continuum limit: Torus.lean, Limit.lean, Hilbert.lean, Join.lean; examples: Model.lean,
  -- Trivial.lean, AnyGroup.lean
  `QV.Continuum.Levels.lemmaA,
  `QV.Continuum.Levels.lemmaB,
  `QV.Continuum.TimeOrdered.decay_of_torus_bounds,
  `QV.Continuum.TimeOrdered.gap,
  `QV.Continuum.TimeOrdered.vacuum_unique,
  `QV.Continuum.TimeOrdered.spectrum_E,
  `QV.Continuum.TimeOrdered.energy_ge,
  `QV.Continuum.TimeOrdered.E_continuous,
  `QV.Continuum.Construction.osState,
  `QV.Continuum.Construction.decay_of_test,
  `QV.Continuum.Construction.mass_gap_of_test,
  `QV.Continuum.Model.model_decay,
  `QV.Continuum.Model.model_sharp,
  `QV.Continuum.Model.model_excited,
  `QV.Continuum.Model.two_phases,
  `QV.Continuum.Trivial.hypotheses_consistent,
  `QV.Continuum.AnyGroup.any_group,
  `QV.Continuum.AnyGroup.any_group_058,
  `QV.Continuum.AnyGroup.constants_vacuum_only,
  -- the slab formula: SlabWilson.lean and what it uses
  `QV.Continuum.Slab.slabPicture_wilson,
  `QV.Continuum.Slab.slabFormula_wilson,
  `QV.Continuum.Slab.slabFormula_SU2,
  `QV.Continuum.Slab.exists_spectral,
  `QV.Continuum.Slab.kr_comp,
  `QV.Continuum.Slab.kr_adj,
  `QV.Continuum.Slab.kr_trace,
  `QV.YangMills.Transfer.exists_feature,
  -- the theorems for abstract box families and the trace formula
  `QV.YangMills.Transfer.wilson_rect,
  `QV.Threshold.BoxFamily.threshold_P,
  `QV.Threshold.constant_four_sharp,
  `QV.WeakBox.BoxFamily.weak_test]

/-- The constants that occur in the type, the value or the constructors of `ci`. -/
def uses (ci : ConstantInfo) : Array Name :=
  let t := ci.type.getUsedConstants
  match ci with
  | .defnInfo v => t ++ v.value.getUsedConstants
  | .thmInfo v => t ++ v.value.getUsedConstants
  | .opaqueInfo v => t ++ v.value.getUsedConstants
  | .inductInfo v => t ++ v.ctors.toArray
  | .ctorInfo v => t.push v.induct
  | .recInfo v => t ++ v.rules.toArray.flatMap fun r => r.rhs.getUsedConstants
  | .axiomInfo _ | .quotInfo _ => t

def notSafe (ci : ConstantInfo) : Bool := ci.isUnsafe || ci.isPartial

/-- All constants reachable from `start`: their number, the axioms among them, and the names that
are not in the environment. -/
def reachable (env : Environment) (start : Array Name) : Nat × Array Name × Array Name := Id.run do
  let mut seen : Std.HashSet Name := {}
  let mut todo := start
  let mut axioms := #[]
  let mut missing := #[]
  while !todo.isEmpty do
    let c := todo.back!
    todo := todo.pop
    if seen.contains c then continue
    seen := seen.insert c
    match env.constants.find? c with
    | none => missing := missing.push c
    | some ci =>
      if ci matches .axiomInfo _ then axioms := axioms.push c
      for d in uses ci do
        unless seen.contains d do todo := todo.push d
  return (seen.size, axioms.qsort Name.lt, missing)

instance : MonadEnv (StateM Environment) where
  getEnv := get
  modifyEnv f := modify f

def main (args : List String) : IO UInt32 := do
  let modules := (args.map String.toName).toArray
  if modules.isEmpty then
    IO.println "AXIOMS FAIL: no module given"
    return 1
  initSearchPath (← findSysroot)
  let env ← importModules (modules.map fun m => { module := m }) {}
  let mut bad := 0
  -- the declarations of the release: all constants stored in the compiled files of `modules`
  let mut own := #[]
  for m in env.header.moduleNames, d in env.header.moduleData do
    if modules.contains m then own := own ++ d.constNames
  let ownSet : Std.HashSet Name := Std.HashSet.ofArray own
  for c in own do
    let some ci := env.constants.find? c | bad := bad + 1; IO.println s!"unknown constant: {c}"
    if ci matches .axiomInfo _ then
      bad := bad + 1; IO.println s!"axiom declared in the release: {c}"
    for d in uses ci do
      if !notSafe ci && (env.constants.find? d).any notSafe then
        bad := bad + 1; IO.println s!"the safe declaration '{c}' uses the unsafe or partial {d}"
      if let some (.axiomInfo _) := env.constants.find? d then
        unless allowed.contains d do
          bad := bad + 1; IO.println s!"'{c}' uses the axiom {d}"
  let (n, axs, missing) := reachable env own
  IO.println s!"{own.size} declarations in {modules.size} modules; {n} constants reachable; axioms: {axs.toList}"
  unless axs.all allowed.contains && missing.isEmpty do
    bad := bad + 1; IO.println s!"not allowed: {axs.filter (!allowed.contains ·)}; unknown: {missing}"
  for t in mainTheorems do
    match env.constants.find? t with
    | some (.thmInfo _) =>
      let a := ((collectAxioms t : StateM Environment (Array Name)).run' env).run
      let ok := ownSet.contains t && a.all allowed.contains
      unless ok do bad := bad + 1
      IO.println s!"{if ok then "ok  " else "BAD "}'{t}' depends on axioms: {a.toList}"
    | some _ => bad := bad + 1; IO.println s!"BAD '{t}' is not a theorem"
    | none => bad := bad + 1; IO.println s!"BAD '{t}' does not exist"
  if bad == 0 then
    IO.println s!"AXIOMS OK: {mainTheorems.size} main theorems, {own.size} declarations"
    return 0
  IO.println s!"AXIOMS FAIL: {bad} problems"
  return 1
