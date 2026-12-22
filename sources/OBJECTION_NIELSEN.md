# The objection to the OpenAI construction: what it says and what it means here

J. L. Nielsen, "The OpenAI Yang-Mills Formalization Does Not Establish Existence", PhilArchive NIETOA-3, November 2026, 12 pages. Read in full on 22 December 2026. It concerns the October 2026 Lean release only; it does not
discuss the November release or the 15 November manuscript. This is our reading, by one reader, not a ruling.

| Objection | Our reading | Effect on this repository |
|---|---|---|
| 3. The infinite-volume limit is taken along subsequences; uniqueness is not proved | Correct, and stated by OpenAI and by the Yang-Mills group | Our conditional theorem gives uniqueness if a box passes the original test (`uniqueness/`). Without that hypothesis the gap in the literature stays |
| 4. The non-triviality test excludes only finite free-field profiles, not generalised free fields | Correct for the October release, and stated in its README | Not needed for our implications. The November manuscript claims more (matching to perturbation theory at every order, exclusion of further free realisations, its section 93); we have not checked that. A full solution of the problem must settle it |
| 5. Contact terms are not unique, so no theory is specified | The Euclidean contact terms are indeed not unique. The Wightman distributions are obtained as boundary values and are defined on all test functions, so the Wightman axioms do not depend on that choice | None |
| 6.1, 6.2 Group structure, division by the partition function | Matters of presentation; the paper itself calls the first logically correct, and positivity is proved in the release | None |
| 6.3 The plaquette is computed by a one-dimensional right fold, which loses the geometry | We do not agree. Multiplication in a group is associative, so every order of evaluation gives the same holonomy, commutator included. For the Wilson measure only that group element matters | None |
| 7. Most declarations are not used by the main theorems; no human has read the code | The unused part has no bearing on the used part. Human review is indeed limited, as the Yang-Mills group says | We say the same: everything here is relative to that construction |
| 8. Universe levels | We see no loss for the statements we use; not examined in detail | None known |
| 9. Nobody has verified that the result is Yang-Mills theory | A fair caution. The group's assessment of 10 November discusses it; its human review is limited | Kept as a stated assumption |

Conclusion: we found nothing in it that contradicts a statement we rely on. Its two substantial points, uniqueness and full non-triviality, are real gaps in the October release and are open unless the November material or a passing box settles them.
