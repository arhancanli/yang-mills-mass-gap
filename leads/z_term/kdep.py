"""Uniformity in K of (Z_term) in the d = 4 hierarchical model, r_h = 0.7, m = 4 (M = 16):
range of log F_K; zero-free y around [0,1] (as in ZEROS: includes small negative t) and around [0.1, 1] only (no negative t)."""
import numpy as np
exec(open(__file__.replace("kdep.py", "mkz.py")).read().split("if __name__")[0])
def delta_from(fun, m, x0, ymax=0.5):
    lo, hi = 0.0, ymax
    if count(fun, m, 4, 4, ymax, x0 - ymax, 1 + ymax) == 0: return ymax
    while hi - lo > 0.02 * hi:
        mid = (lo + hi) / 2; n = count(fun, m, 4, 4, mid, x0 - mid, 1 + mid)
        lo, hi = (mid, hi) if n == 0 else (lo, mid)
    return lo
m = 4
for K in (0, 2, 4, 6, 8, 10, 12):
    bK = brentq(lambda b: terminal(b, K, 4, 4, 512)[1] - 0.7, 0.02, 40); aK = terminal(bK, K, 4, 4, 512); lF = logF(aK)
    f = make_P(lF, m, 4, 4, 512)
    print("K=%2d b_K=%.4f range log F_K = %6.2f  a_2..a_4 = %s | zero-free y around [0,1]: %.4f | around [0.1,1]: %.4f | pi/range = %.4f"
          % (K, bK, -lF.min(), np.round(aK[2:5], 4), delta_from(f, m, 0.0), delta_from(f, m, 0.1), np.pi / (-lF.min())), flush=True)
print("RESULT done")
