# The slab formula of the Wilson theory, in Lean 4

In `../Join.lean` the theorem `mass_gap_of_test` has the hypothesis `SlabFormula ρ dU`: on every periodic cube, expectations of functions of a time slab are traces of products of operators with powers of the transfer operator (formula (3.1) of the note). This folder proves that hypothesis and removes it.

**The mass gap is not proved here.** The result is still an implication. The box test (`BoxTest`) is an open hypothesis at the couplings that matter, and the facts about the continuum construction (structure `Construction` in `../Join.lean`) are still assumed.

## What is proved

`G` is a compact second countable topological group, `dU` its left invariant probability measure, `ρ` a continuous unitary representation.

| Theorem | Statement |
|---|---|
| `Slab.slabFormula_wilson` | `SlabFormula ρ dU`, as defined in `../Box.lean`, for every `β ≥ 0` and every cube with side `M ≥ 1` |
| `Slab.slabFormula_SU`, `Slab.slabFormula_SU2` | the same for `SU(N)` and `SU(2)` with Haar measure, defining representation |
| `Wilson.mass_gap_of_test` | the theorem of `../Join.lean` without the slab hypothesis; its other hypotheses and its conclusion are unchanged |
| `Wilson.mass_gap_SU`, `Wilson.mass_gap_SU2` | the same for `SU(N)` and `SU(2)` |

The statement of `SlabFormula` did not have to be changed, and no file outside this folder was edited.

## How the proof goes

| File | Content |
|---|---|
| `SlabOp.lean` | Operators on `L²` with a continuous kernel: composition, adjoint, Hilbert-Schmidt. |
| `SlabSpec.lean` | `exists_spectral`: for a kernel `K(x,y) = ⟨v x, v y⟩` there is an orthonormal basis of all of `L²` of eigenvectors, eigenvalues `l i ≥ 0`. The sum of `l i ^ n` is the n-fold cyclic integral of `K` for `n ≥ 1`, and the sum of `l i ⟨b i, k b i⟩` is the double integral of `k(x,y) K(y,x)`. Eigenvalue zero is included. This is needed for `F^θ τ_s H` with `s = 0`, because the operator of a slab function need not map into the range of the transfer operator. |
| `SlabGeom.lean` | Slices and time links of the cube; the weight of the box is the product of the weights of its `M` time steps; the weight under translation and time reflection; integrals with links taken from independent copies; the measure is invariant under inversion. |
| `SlabFeature.lean` | The transfer kernel. This is the proof of `option_rect` in step-a with the kernel in the statement. |
| `SlabKer.lean` | The kernel of a slab function: integrate over all links with the two end slices fixed. `kr_comp` (product of slab functions one after the other), `kr_adj` (time reflection), `kr_trace` (closing the box). |
| `SlabWilson.lean` | All fields of `SlabPicture`, and the theorems `slabFormula_*`. |
| `SlabGap.lean` | `mass_gap_of_test` without the hypothesis. |
| `Planted.lean` | Two false variants (composition in the wrong order; one time step too many). Lean must reject both. |

## How to check it

    LEAN_PROJECT=<folder> ./check.sh

`<folder>` is a Lake project with Lean 4.33.1 and the compiled Mathlib v4.33.1. It is only read. The script compiles the 11 files of step-a, the 5 files of step-b that are needed, and the 7 files here, one at a time. It checks the axioms (`propext`, `Classical.choice`, `Quot.sound` only) and that `Planted.lean` is rejected. The last line is `RESULT OK` or `RESULT FAIL`. With `REUSE=<folder>` a compiled file is reused if it is newer than its source; the log says which files were reused. `check.log` is the output of our last run.

## Who has checked what

Lean's kernel has checked the proofs. The definitions are those of step-a and step-b. The proofs were written by an AI system. No independent referee and no human expert has read this folder yet. We make no claim of novelty: the transfer matrix of the Wilson theory and its slab formula are standard.
