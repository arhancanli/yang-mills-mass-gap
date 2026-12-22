# Lane lattice-gap: notes

## 2026-12-22 12:09 +0400  Step 1: thresholds, criterion, first certified number
- Files: PRIOR_ART.md, CRITERION.md, claims/2026-12-22-su2-star-0.3609.md, code/{prog_a,prog_b,compare}.py, out/.
- Result: star criterion for SU(2), d = 4 passes at beta_W = 0.3609, alpha = 472154643/472205357. Two programs agree (AGREE line in out/compare.log). Not refereed.
- Source of the method: Zenodo 24117469 (star blocks, sharp quarter 1/4, forest table; footnote root about 0.3609, stated theorem 0.36). No new method here, no record.
- Dated negative (22 Dec): not above the 0.3626 quoted in a search snippet (Preprints.org 202611.1282 v4, not opened). Next attack: first-order cancellation, CRITERION.md section 8.
- Bugs fixed on the way: python-flint arb**3 returns nan on balls containing 0, use r*r*r; near kappa = 0 a plain cell is too wide for Q_x, use Taylor at 0 plus remainder;
  one run compared against a stale a.json (printed DISAGREE), outputs deleted and both programs rerun.
- Web: 5 page or file fetches (Zenodo 24117469 page and zip, 23822000 page, 23761307 page, arXiv 2505.16585 PDF), plus 4 search queries and 3 robots.txt requests.
  preprints.org answered 403 to robots.txt, so nothing was fetched there.
- Not opened: Zenodo 23541099 and 23721638; Osterwalder-Seiler 1978; the Shen-Zhu-Zhu paper itself (its threshold is second-hand); the zips of 23822000 and 23761307.
- Downloads were only read, nothing in them was built or run.

## Next step for a fresh agent, in order
1. Open the two unread Zenodo records and Preprints.org 202611.1282 (if permitted); check whether 0.3626 is a gap theorem and by what method.
2. Prove the first-order lemma of CRITERION.md section 8 with constants: sd of 1-Lipschitz functions under nu_B, moments of S_b uniform in h, second-level pairs; solve 6 c M < 1.
   At beta_W = 0.363 a 1.07 percent reduction of s(c) is enough.
3. Same change for SU(3) (best stated there 0.75 to 0.77); needs the SU(3) analogue of the quarter bound.
No jobs running.
