import ContinuumGap.SlabWilson

/-!
# Two false variants (Lean must reject both) and a control (Lean must accept it)

* `control`: the composition rule as in `kr_comp`.
* `planted_order`: the same rule with the two operators in the wrong order.
* `planted_time`: the matrix of `F^θ τ_s H` with one time step too many, `T^(s+1)` for `T^s`.
-/

namespace QV.Continuum.Slab

open MeasureTheory QV.LatticeGauge QV.YangMills

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {M : ℕ} [NeZero M] (dU : Measure G) [IsProbabilityMeasure dU]

theorem control {k k' : ℕ} (hk : 1 ≤ k) (hk' : 1 ≤ k') (hM : k + k' < M)
    (Φ Ψ : C(Links G (cube M), ℂ)) (hΦ : InSlab k Φ) (hΨ : InSlab k' Ψ) :
    kr dU (k + k') (Φ * Ψ.comp (mv k)) = comp (mS dU M) (kr dU k Φ) (kr dU k' Ψ) :=
  kr_comp dU hk hk' hM Φ Ψ hΦ hΨ

theorem planted_order {k k' : ℕ} (hk : 1 ≤ k) (hk' : 1 ≤ k') (hM : k + k' < M)
    (Φ Ψ : C(Links G (cube M), ℂ)) (hΦ : InSlab k Φ) (hΨ : InSlab k' Ψ) :
    kr dU (k + k') (Φ * Ψ.comp (mv k)) = comp (mS dU M) (kr dU k' Ψ) (kr dU k Φ) :=
  kr_comp dU hk hk' hM Φ Ψ hΦ hΨ

theorem planted_time {N : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin N) ℂ} {β : ℝ}
    (P : SlabPicture ρ dU β M) {k s : ℕ} {F H : Links G (cube M) → ℂ} (hk : 1 ≤ k)
    (hM : 2 * k + s + 1 ≤ M) (hF : Continuous F) (hH : Continuous H) (sF : InSlab k F)
    (sH : InSlab k H) : P.X (2 * k + s) (fun U => osPair F s H (moveLinks k U))
      = refl P.l (P.X k F) (s + 1) (P.X k H) :=
  P.pair k s F H hk hM hF hH sF sH

end QV.Continuum.Slab
