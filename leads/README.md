# leads/

**Read `referee1/REPORT.md` with these two texts. An internal AI referee found, after they were written (23 December 2026):**
- **STIFFNESS_4D.md: the open statement (S4) is FALSE as printed**, for every choice of its constants: walls with a flat field make the supremum grow with the size. The constant (2/3) c_1 is right. A repaired form with three further open inputs would give form 2 of the open statement (paper, section 7).
- **ONE_PLANE.md:** Theorems 1 to 3 are confirmed. The corner model is not the limit of the periodic theory, and the test in one direction alone does not give a gap. So the text decides nothing about the path, in either direction.

The other folders: `referee1/` (this report), `referee_logtime/` (on prior-art/log-time), `referee_sign/` (on box-number/sign), `recheck_remainder/` (on two-ends/remainder), `three_dimensions/` (the two ends in three dimensions).

*The text of 22 December, before the referee:* two questions, worked in one session. **The mass gap is not proved here.** Marks: PROVED (argument written here, not refereed), CHECKED (floating point or Monte Carlo), GUESSED.

| File | Question | Verdict |
|---|---|---|
| ONE_PLANE.md | From the one-plane theory (LADDER.md Revision 1, item 5): does the box test keep passing as the other planes are switched on, and where does it fail? | PROVED: exact eps^4 structure at small coupling for T >= 3, a tiny effect (Q/P of order 1/b); corner identity (box number = 8T^2 x O(4) box number). GUESSED: failure at eps of about (1/(2 pi)) log b (1.2 to 3.1 for b = 10^2 to 10^6), from the O(4) correlation length of the transverse links. CHECKED: Monte Carlo of the mechanism, 10 of 12 checks passed, both failures reported. |
| STIFFNESS_4D.md | Is there a 4D SU(2) version of the O(4) stiffness mechanism (O4.md section 5)? | GUESSED overall. PROVED: the O(4) model sits exactly inside 4D SU(2) in the anisotropic corner; continuous twists are trivial on a periodic box, so a 4D stiffness needs fixed walls; recursion identity and direct-cost bound; gauge directions give no variance. Open statement (S4) needs a drop above (2/3) c1 per unit log scale. |
| one_plane/ | programs and logs | exact.py/.log (8 of 8), aniso_mc.c + run_all.sh + runs/, analyze.py/.log (10 of 12) |

Prior art checked against sources/watch/WATCH_20261222.md (Shen arXiv:2611.39042; rStation flat tubes; Francescato's 3D no-go). [S] (the OpenAI 2D O(4) text) was not read; its mechanism is taken from O4.md section 5.
