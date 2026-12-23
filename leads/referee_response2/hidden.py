"""What (E_j) contains at large time (Theorem K of RESPONSE.md), 2D Ising toy.

Pair: A_j = Ising at K (fine, widths 2w), A_(j+1) = Ising at K' (coarse stand-in, width w).
eps_min(w) = least eps with t_K(2n;2w) <= t_K'(e^(-eps) n; w) for all n in [1, 1e5].
Claim checked (PROVED in REPORT, Remark K2): eps_min >= log( E_1'(w) / (2 E_1(2w)) ), the gap ratio.
Crossing the critical coupling (K = 0.5 ordered, K' = 0.3 disordered) eps_min grows with w.
"""
import numpy as np
from ising_w import spectrum

def tfun(lam, n):
    return np.sum((lam[1:] / lam[0]) ** n)

def eps_min(K, Kp, w):
    lf, lc = spectrum(K, 2 * w), spectrum(Kp, w)
    lo, hi = -3.0, 12.0
    ns = np.geomspace(1, 1e5, 300)
    def holds(e):
        return all(tfun(lf, 2 * n) <= tfun(lc, np.exp(-e) * n) * (1 + 1e-12) for n in ns)
    if not holds(hi):
        return np.inf, lf, lc
    for _ in range(50):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if holds(mid) else (mid, hi)
    return hi, lf, lc

ok = True
for K, Kp in ((0.30, 0.28), (0.36, 0.30), (0.50, 0.30)):
    for w in (2, 3, 4, 5):
        e, lf, lc = eps_min(K, Kp, w)
        E1f = np.log(lf[0] / lf[1]); E1c = np.log(lc[0] / lc[1])
        gap_ratio = np.log(E1c / (2 * E1f))
        ok &= e >= gap_ratio - 1e-6
        print(f"K = {K:.2f}, K' = {Kp:.2f}, w = {w}: eps_min = {e:7.3f}, log(E1'(w)/(2 E1(2w))) = {gap_ratio:7.3f}")
print("RESULT", "OK" if ok else "FAIL")
