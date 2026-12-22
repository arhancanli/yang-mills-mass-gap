# Four-dimensional Yang-Mills: the mass gap

Work in progress, started 22 December 2026.

**Where it stands: the mass gap is NOT proved.** The problem is reduced to one open statement. Start with `EXPERT_SUMMARY.md`, then `REDUCTION.md`.

Everything about the continuum is relative to the construction in OpenAI, "Continuum Yang-Mills theory" (15 November 2026). The proofs were written with AI systems and read by internal AI referees only. No outside mathematician has checked them. 

**Prior art.** D. Bhattacharjee, U. Bhattacharya, J. M. Lockwood, T. Romanov, I. J. Sessford, S. Singha Roy, "Proof of the Yang-Mills Mass Gap from a Finite-Volume Bound", preprints.org 202611.1282 v4 (8 December 2026, not peer reviewed), already contains, for every compact simple group, the one-box reduction on the same pair of tori (threshold 1/4097), the passage to the continuum under an existence hypothesis, with a unique vacuum and a single phase as conclusion, and the implication from zero-free regions to the gap. Its inequality is also open at weak coupling. We worked without access to it and read it on 22 December 2026, after our own versions were written. Those parts of this repository are therefore not new. The lattice gap at a fixed twisted torus is in T. Misumi, arXiv:2612.00849 (1 December 2026), earlier and stronger. `prior-art/COMPARISON.md` compares our results with the first paper item by item; it is one reading of about a third of its 448 pages, so "not found there" does not mean new.

## Status

| Part | Status | Where |
|---|---|---|
| One box of side L passing a test (threshold 1/4096) forces a transfer gap on every cubic box of side 2^k L, at the same coupling (lattice) | Proved in Lean for the Wilson action. The passage to other box shapes is a paper proof | `step-a/` |
| Better threshold 1/46; weaker test with finitely many low levels (with larger constants than on paper) | Proved in Lean for an abstract family of boxes, not yet joined to the Wilson action | `step-a/threshold`, `step-a/weak-test` |
| The gap passes to the continuum theory | Paper proof, refereed | `continuum-transfer/` |
| Reduction to one inequality for one box size, also with unequal sides | Paper proofs, refereed | `two-periods/` |
| Every compact connected simple group | Reduced to the simply connected case, refereed | `cover-groups/` |
| Unique infinite-volume theory (original test) | Paper proof, refereed | `uniqueness/` |
| A lattice gap with a non-sharp rate is enough | Paper proof, refereed with repairs | `two-cutoffs/` |
| A gap in the continuum on R^2 x (small twisted torus), SU(2) | Paper proof, refereed | `corridor/` |
| **Some box passes, or a lattice gap at weak coupling with that rate** | **OPEN. No known method** | `core/`, `weak-target/`, `gap-flow/`, `variance/`, `zeros/`, `one-observable/`, `tools/` |

## Reading order

1. `paper/PAPER.md`: the whole conditional theorem in one place, with one set of hypotheses (draft, with its referee). `EXPERT_SUMMARY.md`: a shorter version, with questions for an expert.
2. `REDUCTION.md`: the chain in short form.
3. `core/CORE.md`, `weak-target/TARGET.md`: what a proof of the open statement must do.
4. In each folder: the main document, then its "Revision" section at the end, then `referee1/REPORT.md`. Revisions replace earlier text.

## Words used

*Proved*: full proof written. *Refereed*: read by at least one fresh internal AI referee. *Checked*: floating-point test only. *MODEL*: not proved. *Quoted*: taken from a source.

## Lean

Lean 4.33.1 with Mathlib. The files were compiled inside an existing project with a compiled Mathlib; the scripts `build.sh` and `check.sh` in each folder show the commands and contain local paths. Axioms used: `propext`, `Classical.choice`, `Quot.sound`.

## Not included

Clones of other people's repositories, downloaded papers and compiled programs. Sources are named in `sources/FINDINGS.md` and in each document.
