"""Force fit for the re-check. Reads the output of `mid force`. Unbiased force remainder
phi = sqrt(<grad R_A . grad R_B> / <G_A . G_B>), coefficients by least squares, jackknife over configurations.
Planted test: replace the force by the exact gradient of a KNOWN action plus the measured noise of the run;
the method must recover the coefficients, and must report a remainder for a list that lacks a term.
Run: python3 fit.py force_b2.3.txt"""
import sys
import numpy as np

d = np.loadtxt(sys.argv[1], usecols=range(1, 27))
conf = d[:, 0].astype(int)
GA = d[:, [2, 6, 10]]; GB = d[:, [3, 7, 11]]; nA = d[:, [4, 8, 12]]; nB = d[:, [5, 9, 13]]
g = d[:, 14:26].reshape(-1, 4, 3)          # terms: O_E, O_M, sum w_E^2, sum w_M^2
names = ["w_E", "w_M", "w_E^2", "w_M^2"]
confs = np.unique(conf)

def fit(GA, GB, terms, sel):
    X = g[sel][:, terms, :].transpose(0, 2, 1).reshape(-1, len(terms))
    a = GA[sel].reshape(-1); bb = GB[sel].reshape(-1)
    k = np.linalg.lstsq(X, (a + bb) / 2, rcond=None)[0]
    ra = a - X @ k; rb = bb - X @ k
    return k, np.sqrt(max(ra @ rb, 0) / (a @ bb))

def jack(GA, GB, terms):
    k0, p0 = fit(GA, GB, terms, np.ones(len(conf), bool))
    ks, ps = [], []
    for c in confs:
        k, p = fit(GA, GB, terms, conf != c); ks.append(k); ps.append(p)
    n = len(confs); ks = np.array(ks); ps = np.array(ps)
    ek = np.sqrt((n - 1) * ((ks - ks.mean(0)) ** 2).mean(0)); ep = np.sqrt((n - 1) * ((ps - ps.mean()) ** 2).mean())
    return k0, ek, p0, ep

out = []
noise = np.sqrt(((GA - GB) ** 2).sum() / 2 / (GA * GB).sum())
out.append("exact force, b = 2.3, %d block fields of 4 x 4^3, %d link-directions; noise/force (one half) %.3f" % (len(confs), GA.size, noise))
for terms in ([0, 1], [0, 1, 2, 3]):
    k, ek, p, ep = jack(GA, GB, terms)
    out.append("n = %d: phi = %.1f +- %.1f per cent; coefficients %s" % (len(terms), 100 * p, 100 * ep,
               ", ".join("%s %.3f(%d)" % (names[t], k[i], round(1000 * ek[i])) for i, t in enumerate(terms))))
# planted: known action 0.9 O_E + 1.2 O_M + 0.3 sum w_E^2, plus the measured noise
kstar = np.array([0.9, 1.2, 0.3, 0.0])
exact = np.einsum("t,ntc->nc", kstar, g)
PA, PB = exact + nA, exact + nB
k, ek, p, ep = jack(PA, PB, [0, 1, 2, 3])
ok4 = np.all(np.abs(k - kstar) < 4 * ek + 1e-3) and p < 0.01
out.append("PLANTED known action (0.9, 1.2, 0.3, 0): recovered %s, phi = %.2f +- %.2f per cent -> %s" % (
    ", ".join("%.3f(%d)" % (x, round(1000 * e)) for x, e in zip(k, ek)), 100 * p, 100 * ep, "recovered" if ok4 else "NOT recovered"))
k2, ek2, p2, ep2 = jack(PA, PB, [0, 1])
out.append("PLANTED, list without w_E^2: phi = %.1f +- %.1f per cent -> %s" % (100 * p2, 100 * ep2, "remainder seen" if p2 > 5 * ep2 else "NOT seen"))
print("\n".join(out))
