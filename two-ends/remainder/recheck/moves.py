"""One-link moves: remainder change dR = d log rho' - sum k_i dO_i, coefficients from fit.log. Run: python3 moves.py"""
import numpy as np
m = np.vstack([np.loadtxt(f, usecols=range(1, 12)) for f in ("moves_a.txt", "moves_b.txt")])
th, D, DA, DB, dO = m[:, 2], m[:, 3], m[:, 4], m[:, 5], m[:, 6:10]
k2 = np.array([1.696, 3.038, 0, 0]); k4 = np.array([1.881, 2.531, -0.247, 0.477])
rng = np.random.default_rng(1)
def rms_boot(x):
    r = np.sqrt((x ** 2).mean()); bs = [np.sqrt((x[rng.integers(0, len(x), len(x))] ** 2).mean()) for _ in range(4000)]
    return r, np.std(bs)
noise = (DA - DB) / 2
print("%d moves at b = 2.3, block 4 x 4^3; rms angle %.2f; rms full change of log rho' %.2f; rms statistical error per move %.3f"
      % (len(D), np.sqrt((th ** 2).mean()), np.sqrt((D ** 2).mean()), np.sqrt((noise ** 2).mean())))
for name, k in (("n = 2", k2), ("n = 4", k4)):
    dR = D - dO @ k
    r, e = rms_boot(dR)
    r2 = np.sqrt(max((dR ** 2).mean() - (noise ** 2).mean(), 0))
    print("%s: rms dR = %.2f +- %.2f (noise removed: %.2f), largest |dR| %.2f" % (name, r, e, r2, np.abs(dR).max()))
