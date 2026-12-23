"""Hierarchical model, t = 1: box number D(m) = (mv tl) log P(m) - log P(m+1) from the exact recursion
log C_(m+1) = mv tl log C_m + tl log Q_(m+1):  D(m) = mv tl log S_m - tl log Q_(m+1) - log S_(m+1)  (no cancellation of large numbers).
Checked against the direct difference for small m (where the direct difference has no round-off)."""
import numpy as np
exec(open(__file__.replace("mkd2.py", "mkz.py")).read().split("if __name__")[0])
def Dlist(lF, mmax, mv, tl, NF):
    v = make_P(lF, mmax + 1, mv, tl, NF)(np.array([1.0 + 0j]))[:, 0].real   # rows c0, Q_1..Q_(mmax+1), S_(mmax+1)
    # S_m for each m needs its own chain end: recompute the sums level by level
    out = []
    for m in range(1, mmax + 1):
        vm = make_P(lF, m + 1, mv, tl, NF)(np.array([1.0 + 0j]))[:, 0].real
        Sm = make_P(lF, m, mv, tl, NF)(np.array([1.0 + 0j]))[-1, 0].real
        out.append(mv * tl * np.log(Sm) - tl * np.log(vm[m + 1]) - np.log(vm[m + 2]))
    return out
for dim, rh, Ks, mmax in ((4, 0.7, (0, 6), 20), (4, 0.5, (0, 6), 14), (5, 0.6, (4,), 7), (5, 0.05, (4,), 5)):
    mv, tl, NF = (4, 4, 512) if dim == 4 else (8, 4, 1024)
    for K in Ks:
        bK = brentq(lambda b: terminal(b, K, mv, tl, NF)[1] - rh, 0.02, 40); lF = logF(terminal(bK, K, mv, tl, NF))
        D = Dlist(lF, mmax, mv, tl, NF)
        L = [logP_real(make_P(lF, m, mv, tl, NF), m, mv, tl, [1.0])[0] for m in (1, 2, 3)]
        chk = max(abs(D[i] - (mv * tl * L[i] - L[i + 1])) for i in range(2))
        first = next((i + 1 for i, x in enumerate(D) if abs(x) < 1 / 46), None)
        print("d=%d r_h=%.2f K=%d: D(m), m = 1..%d: %s | first m with |D| < 1/46: %s | check vs direct (m=1,2): %.1e"
              % (dim, rh, K, mmax, " ".join("%.2g" % x for x in D), first, chk), flush=True)
print("RESULT done")
