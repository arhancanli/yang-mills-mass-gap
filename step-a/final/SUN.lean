import Mathlib

/-!
# `SU(N)` satisfies the hypotheses on the gauge group

`SU(N)` with the topology of matrices is a compact second countable topological group, its
defining representation is continuous and unitary, and `SU.haar N` is its Haar measure with
total mass one.
-/

namespace QV.LatticeGauge

open MeasureTheory

noncomputable section

variable (N : ℕ)

/-- `SU(N)`. -/
abbrev SU := Matrix.specialUnitaryGroup (Fin N) ℂ

/-- The defining representation of `SU(N)`: the inclusion in `U(N)`. -/
def SU.incl : SU N →* Matrix.unitaryGroup (Fin N) ℂ :=
  Submonoid.inclusion Matrix.specialUnitaryGroup_le_unitaryGroup

lemma SU.incl_cont : Continuous (SU.incl N) :=
  Continuous.subtype_mk continuous_subtype_val _

instance : IsTopologicalGroup (SU N) where
  continuous_inv := Continuous.subtype_mk (continuous_star.comp continuous_subtype_val) _

instance : SecondCountableTopology (SU N) := by
  haveI : SecondCountableTopology (Matrix (Fin N) (Fin N) ℂ) :=
    inferInstanceAs (SecondCountableTopology (Fin N → Fin N → ℂ))
  exact Topology.IsInducing.subtypeVal.secondCountableTopology

lemma SU.isCompact : IsCompact {A : Matrix (Fin N) (Fin N) ℂ |
    A ∈ Matrix.specialUnitaryGroup (Fin N) ℂ} := by
  have hK : IsCompact (Set.univ.pi fun _ : Fin N => Set.univ.pi fun _ : Fin N =>
      Metric.closedBall (0 : ℂ) 1) :=
    isCompact_univ_pi fun _ => isCompact_univ_pi fun _ => isCompact_closedBall _ _
  refine IsCompact.of_isClosed_subset (X := Matrix (Fin N) (Fin N) ℂ) hK ?_ ?_
  · have h : {A : Matrix (Fin N) (Fin N) ℂ | A ∈ Matrix.specialUnitaryGroup (Fin N) ℂ} =
        {A | A * star A = 1} ∩ {A | A.det = 1} := by
      ext A
      simp only [Matrix.mem_specialUnitaryGroup_iff, Matrix.mem_unitaryGroup_iff,
        Set.mem_inter_iff, Set.mem_setOf_eq]
    rw [h]
    exact (isClosed_eq (continuous_id.mul continuous_star) continuous_const).inter
      (isClosed_eq (Continuous.matrix_det continuous_id) continuous_const)
  · intro A hA i _ j _
    rw [mem_closedBall_zero_iff]
    exact entry_norm_bound_of_unitary (Matrix.mem_specialUnitaryGroup_iff.mp hA).1 i j

instance : CompactSpace (SU N) := isCompact_iff_compactSpace.mp (SU.isCompact N)

instance : MeasurableSpace (SU N) := borel _
instance : BorelSpace (SU N) := ⟨rfl⟩

/-- The Haar measure of `SU(N)` with total mass one. -/
def SU.haar : Measure (SU N) :=
  Measure.haarMeasure (⊤ : TopologicalSpace.PositiveCompacts (SU N))

instance : IsProbabilityMeasure (SU.haar N) :=
  ⟨by simpa [SU.haar] using
    Measure.haarMeasure_self (K₀ := (⊤ : TopologicalSpace.PositiveCompacts (SU N)))⟩

instance : (SU.haar N).IsMulLeftInvariant := by unfold SU.haar; infer_instance

end

end QV.LatticeGauge
