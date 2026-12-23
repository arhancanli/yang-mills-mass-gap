"""Hierarchical model, real t: (1) box number D(m) = (mv tl) log P(1,m) - log P(1,m+1) at t = 1 (the conclusion of Lemma Z');
(2) the a-priori zero-free width delta_var(m) = 1/sup_t sd_t(log rho) = 1/sup_t sqrt((log P)''(t)) (PROVED bound), against the true width (mkz.py)."""
import numpy as np
exec(open(__file__.replace("mkd.py", "mkz.py")).read().split("if __name__")[0])
for dim, rh, K in ((4, 0.7, 6), (5, 0.6, 4), (5, 0.05, 4)):
    mv, tl, NF = (4, 4, 512) if dim == 4 else (8, 4, 1024)
    bK = brentq(lambda b: terminal(b, K, mv, tl, NF)[1] - rh, 0.02, 40); lF = logF(terminal(bK, K, mv, tl, NF))
    Ds, dv = [], []
    for m in range(1, 8 if dim == 4 else 6):
        f0, f1 = make_P(lF, m, mv, tl, NF), make_P(lF, m + 1, mv, tl, NF)
        Ds.append(mv * tl * logP_real(f0, m, mv, tl, [1.0])[0] - logP_real(f1, m + 1, mv, tl, [1.0])[0])
        ts = np.linspace(-0.1, 1.1, 25); hh = 1e-3
        L = lambda x: logP_real(f0, m, mv, tl, x)
        var = (L(ts + hh) - 2 * L(ts) + L(ts - hh)) / hh ** 2
        dv.append(1 / np.sqrt(var.max()))
    print("d=%d r_h=%.2f K=%d: D(m) at t=1, m = 1..: %s" % (dim, rh, K, " ".join("%.3e" % x for x in Ds)))
    print("      a-priori width 1/sup sd_t: %s   (ratio per doubling of M: %s)" % (" ".join("%.2e" % x for x in dv), " ".join("%.3f" % (dv[i + 1] / dv[i]) for i in range(len(dv) - 1))))
print("RESULT done")
