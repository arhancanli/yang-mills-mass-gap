# Prior art: proved strong-coupling thresholds, 4D Wilson lattice gauge theory (22 Dec 2026)
One convention: beta_W, weight exp((beta_W/N) sum_p Re Tr Q_p), each plaquette once.
| source convention | weight | conversion |
|---|---|---|
| Shen-Zhu-Zhu, Shen, the Zenodo series | exp(N beta sum Re Tr Q_p) | beta_W = N^2 beta (SU(2): 4 beta; SU(3): 9 beta) |
| Cao-Nissim-Sheffield, U(N) | exp(2 beta sum Re Tr U_p) | beta_W = 2 N beta |

Labels: READ = read in the source (relevant parts); PAGE = only the record's description page; SECOND-HAND = quoted elsewhere; NOT OPENED.
| source | what is claimed, d = 4 | SU(2) beta_W | SU(3) beta_W | label |
|---|---|---|---|---|
| Osterwalder-Seiler 1978 | area law below a non-explicit beta_0(d,N) (as quoted by CNS) | no number | no number | SECOND-HAND |
| Shen-Zhu-Zhu 2204.12737, CMP 2023 | mass gap, abs(beta) < 1/(16(d-1)) = 1/48 | 1/12 = 0.0833 | 3/16 = 0.1875 | SECOND-HAND (search summary; Hessian bound 8(d-1) quoted in 24117469 agrees) |
| Cao-Nissim-Sheffield 2505.16585 | area law, not a mass gap; U(N); threshold not explicit (below about 10^(-10d)/d) | none | none | READ |
| Shen 2611.39042 | anisotropic lattices, absolute constants not explicit | none | none | READ |
| Zenodo 23822000 (v4.20.0) | clustering and transfer-matrix gap | 0.345 | 0.76 | PAGE |
| Zenodo 23761307 (v3.21.0) | the same numbers | 0.345 | 0.76 | PAGE |
| Zenodo 24117469 (page v4.46.0, zip v4.47.0) | Theorem A, forest gauge, single link | 1/3 | 9/29 = 0.310 (Hessian route) | READ |
| same | plaquette blocks | 0.345, sharpened 0.351 | 3/4 (0.77 in PR_SUMMARY.md only) | READ |
| same | star blocks, even torus L >= 4 | 9/25 = 0.36; footnote root about 0.3609, not used in a statement | - | READ |
| Zenodo 23541099, 23721638 | unknown | - | - | NOT OPENED (fetch budget used) |
| Preprints.org 202611.1282 v4 | an inequality for SU(2) at strong coupling | 0.3626 | - | search snippet only; site refused robots.txt (403), so not opened |
d = 3, Shen-Zhu-Zhu (beta < 1/32): SU(2) 1/8, SU(3) 9/32.

Reading:
- Best threshold in a refereed paper in this table: Shen-Zhu-Zhu, 1/12 and 3/16.
- Best stated theorem we have read: SU(2) 0.36, SU(3) 0.75, both Zenodo 24117469, unrefereed. The archive says the SU(3) proof has not been read by an outsider.
- A number we could not check is higher: 0.3626 for SU(2).
Lean coverage of 24117469 (24 .lean files searched and read in part; nothing built or run):
- Thresholds.lean proves the arithmetic only and takes the quarter bound as a hypothesis. ZonalBound and QxCoefficients: algebraic steps. GaugeFix: forest
  combinatorics by decide. BlockCheck: rational arithmetic on constants written by a Python script.
- No sorry, no line-initial axiom and no native_decide found by search.
- So no certificate seen there covers a full mass-gap statement at 1/3, 0.351, 0.36, 0.75 or 0.77. A separate development it cites is said to prove a
  transfer-matrix gap at beta_W < 5.9e-5 for every N and heat-bath gaps on side-15 boxes (SU(2) 0.166, SU(3) 0.38): not opened.
- Lean coverage of the other four records: not checked.
Set aside: arXiv 2506.00284 claims a full SU(3) gap; not assessed here.
