import YMFinal
/-! Referee 1: full types as Lean sees them, and small instantiation tests. -/
set_option pp.explicit false
set_option pp.funBinderTypes true
set_option pp.numericTypes false
set_option pp.coercions.types true
open QV.LatticeGauge
#print Site
#print Links
#print next
#print plaquette
#print wilsonAction
#print Z
#print IsTransferWeights
#print newton
#print constA
#check @Z_symm
#check @Z_pos
#check @weights_unique
#check @weights_exist
#check @first_weight_pos
#check @gap_of_one_box
#check @tail_of_one_box
#check @gap_all_shapes
#check @tail_all_shapes
#check @gap_of_two_cubes
#check @gap_of_weak_test
#check @small_beta_gap
#check @gap_SU
#check @gap_SU2
#print SU
#print SU.incl
#print SU.haar
/-! ### Tests -/
open MeasureTheory
noncomputable section
-- SU(N) is the usual set of matrices, and `incl` does not change the matrix
example (N : ℕ) (A : Matrix (Fin N) (Fin N) ℂ) :
    A ∈ Matrix.specialUnitaryGroup (Fin N) ℂ ↔ A * star A = 1 ∧ A.det = 1 := by
  rw [Matrix.mem_specialUnitaryGroup_iff, Matrix.mem_unitaryGroup_iff]
example (N : ℕ) (A : SU N) : ((SU.incl N A : Matrix.unitaryGroup (Fin N) ℂ) : Matrix (Fin N) (Fin N) ℂ) = A.1 := rfl
example (A : Matrix (Fin 2) (Fin 2) ℂ) : star A = A.conjTranspose := rfl
-- the topology is the one of the matrix entries
example (N : ℕ) : (inferInstance : TopologicalSpace (SU N)) =
    TopologicalSpace.induced (fun A : SU N => fun i j => (A.1 i j : ℂ))
      (inferInstance : TopologicalSpace (Fin N → Fin N → ℂ)) := rfl
-- the measurable structure is the Borel one, the measure is Haar with mass one, on both sides
example (N : ℕ) : (inferInstance : MeasurableSpace (SU N)) = borel (SU N) := rfl
example (N : ℕ) : (SU.haar N).IsHaarMeasure := by unfold SU.haar; infer_instance
example (N : ℕ) : SU.haar N Set.univ = 1 := measure_univ
example (N : ℕ) (μ : Measure (SU N)) [μ.IsMulLeftInvariant] [IsProbabilityMeasure μ] : μ = SU.haar N := by
  haveI : (SU.haar N).IsHaarMeasure := by unfold SU.haar; infer_instance
  haveI : μ.IsHaarMeasure := Measure.isHaarMeasure_of_isCompact_nonempty_interior μ Set.univ
    isCompact_univ (by simp) (by simp) (by simp)
  exact Measure.isHaarMeasure_eq_of_isProbabilityMeasure μ (SU.haar N)
-- the bound for SU(2) with a named beta: no hypothesis left
example (k : ℕ) : ∃ x, IsTransferWeights (SU.incl 2) (SU.haar 2) (1 / 8832) (fun _ => 2 ^ (k + 1)) x ∧
    ∀ i, 1 ≤ i → x i ≤ Real.exp (-0.0109) * x 0 := by
  obtain ⟨x, hx⟩ := weights_exist (dU := SU.haar 2) (SU.incl_cont 2) (by norm_num : (0 : ℝ) ≤ 1 / 8832)
    fun _ => 2 ^ (k + 1)
  exact ⟨x, hx, fun i hi => small_beta_gap (SU.incl_cont 2) (by norm_num) le_rfl k hx hi⟩
-- weak test at beta = 0: holds with eta = 0, so its hypotheses are consistent for every q
example (k : ℕ) : Z (SU.incl 2) (SU.haar 2) 0 ![k, k, k, k] = 1 := by simp [Z, wilsonAction]
-- the ratio bound for the wider window of `tail_all_shapes` follows from its tail bound
#print axioms Z_symm
#print axioms first_weight_pos
#print axioms newton_two_three
