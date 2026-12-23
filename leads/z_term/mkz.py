"""(Z_term) test on the Migdal-Kadanoff (hierarchical) model, where the blocked density is exact.
rho_K = prod_p F_K(U_p): F_K = plaquette weight after K exact blocking steps from bare coupling b_K, tuned so that the
terminal ratio a_1 = c_{1/2}/c_0 of F_K equals r_h (fixed terminal coupling, uniform in K).
P_K(t,m) = int prod_p F_K(U_p)^t dU on the level-m hierarchical lattice (side M = 2^m) = (normalisers) x (torus sum).
Question (d): distance delta(m) of the zeros of t -> P_K(t,m) from [0,1], as m grows, with and without a gap.
Zeros are COUNTED by the argument principle for the entire function P (windings of all normalisers, as in zeros/referee1).
"""
import numpy as np, sys
J = 64; NT = 512
th = (np.arange(NT) + 0.5) * np.pi / NT
wq = 2 / np.pi * np.sin(th) ** 2 * np.pi / NT
d = np.arange(1, J + 1)
CH = np.array([np.sin((j + 1) * th) / np.sin(th) for j in range(J)])      # chi_j(theta), j = 2*spin
A = (CH * wq / d[:, None]).T                                              # c_j = (1/d_j) int G chi_j

def chain(a, m, mv, tl, NF):
    """a: normalised coefficients (rows); m levels of bond moving (power mv) + decimation (coefficients^tl)."""
    Q = []
    for k in range(m):
        u = a * d; f = np.zeros((len(a), NF), complex); s = u.copy()
        for j in range(J - 3, -1, -1): s[:, j] += s[:, j + 2]
        f[:, :J] = s; f[:, NF - J + 1:] = s[:, 1:][:, ::-1]
        h = np.fft.ifft(np.fft.fft(f, axis=1) ** mv, axis=1)
        g = (h[:, :J] - h[:, 2:J + 2]) / d
        q = g[:, 0].copy(); Q.append(q); a = (g / q[:, None]) ** tl
    return a, Q

def terminal(b, K, mv, tl, NF):
    a = (np.exp(b * (np.cos(th) - 1)) @ A)[None, :]; a = a / a[:, :1]      # Wilson weight, by the same quadrature
    a, _ = chain(a.astype(complex), K, mv, tl, NF)
    return a[0].real

def brentq(f, lo, hi, xtol=1e-12):
    flo = f(lo)
    if flo * f(hi) > 0: raise ValueError
    while hi - lo > xtol * max(1, abs(lo)):
        mid = (lo + hi) / 2; fm = f(mid)
        if fm * flo > 0: lo, flo = mid, fm
        else: hi = mid
    return (lo + hi) / 2

def logF(aK):
    F = (aK * d) @ CH
    assert F.min() > 0, "terminal weight not positive"
    return np.log(F / F.max())

def make_P(lF, m, mv, tl, NF):
    """returns fun(t) -> rows [c_0(t), Q_1..Q_m, S_m] for complex t"""
    def fun(t):
        out = []
        for tc in np.array_split(np.atleast_1d(t), max(1, len(np.atleast_1d(t)) // 1500)):
            G = np.exp(tc[:, None] * lF[None, :]); c = G @ A
            c0 = c[:, 0].copy(); a = c / c0[:, None]
            a, Q = chain(a, m, mv, tl, NF)
            out.append(np.vstack([c0] + Q + [a.sum(1)]))
        return np.hstack(out)
    return fun

def wind(fun, cs, step=0.002):
    tot = 0
    for p, q in zip(cs[:-1], cs[1:]):
        t = np.linspace(0, 1, int(abs(q - p) / step) + 2); v = fun(p + (q - p) * t)
        for it in range(16):
            if not np.all(np.isfinite(v)) or np.any(v == 0): return None
            st = np.abs(np.angle(v[:, 1:] / v[:, :-1])).max(0); bad = np.where(st > 0.6)[0]
            if len(bad) == 0: break
            tn = (t[bad] + t[bad + 1]) / 2; vn = fun(p + (q - p) * tn)
            t = np.insert(t, bad + 1, tn); v = np.insert(v, bad + 1, vn, axis=1)
        else: return None
        tot = tot + np.angle(v[:, 1:] / v[:, :-1]).sum(1)
    return tot / (2 * np.pi)

def count(fun, m, mv, tl, y, x0=None, x1=None):
    """zeros of the entire function P in the rectangle [x0,x1] x [0,y] (P > 0 on the real axis)"""
    x0 = -y if x0 is None else x0; x1 = 1 + y if x1 is None else x1
    w = wind(fun, [x0, x1, x1 + 1j * y, x0 + 1j * y, x0])
    if w is None: return None
    W = w[0]
    for q in w[1:m + 1]: W = mv * tl * W + tl * q
    return int(round(W + w[m + 1]))

def delta(fun, m, mv, tl, ymax=0.8):
    """largest y (to 1%) with no zero in [-y,1+y] x (0,y]: then dist(zeros,[0,1]) is in [y, sqrt(2) y]"""
    lo, hi = 0.0, ymax
    n = count(fun, m, mv, tl, ymax)
    if n == 0: return ymax, "none below ymax"
    while hi - lo > 0.01 * hi:
        mid = (lo + hi) / 2; n = count(fun, m, mv, tl, mid)
        if n == 0: lo = mid
        else: hi = mid
    return lo, ("zero" if n else "")

def logP_real(fun, m, mv, tl, t):
    v = fun(np.asarray(t, complex)).real
    logC = np.log(v[0])
    for q in v[1:m + 1]: logC = mv * tl * logC + tl * np.log(q)
    return logC + np.log(v[m + 1])

if __name__ == "__main__":
    import time; T0 = time.time()
    # usage: mkz.py dim r_h K1,K2,.. m1,m2,..    dim 4: SU(2) d=4 MK (every real b confines); dim 5: SU(2) d=5 MK (transition at b_c = 0.3636)
    dim, rh = int(sys.argv[1]), float(sys.argv[2]); Ks = [int(x) for x in sys.argv[3].split(",")]; ms = [int(x) for x in sys.argv[4].split(",")]
    mv, tl, NF = (4, 4, 512) if dim == 4 else (8, 4, 1024)
    if dim == 4:   # self-check against zeros/referee1: one zero of Z_16 (Wilson, b plane) at 1.070821 + 0.344969 i
        f = make_P(np.cos(th) - 1, 4, mv, tl, NF)
        print("check: zeros of Z_16 in [1.06,1.08] x [0.33,0.36] =", count(f, 4, mv, tl, 0.36, 1.06, 1.08) - count(f, 4, mv, tl, 0.33, 1.06, 1.08), "(expect 1)")
    for K in Ks:
        bK = brentq(lambda b: terminal(b, K, mv, tl, NF)[1] - rh, 0.02, 40)
        lF = logF(terminal(bK, K, mv, tl, NF))
        row = []
        for m in ms:
            fun = make_P(lF, m, mv, tl, NF)
            y, why = delta(fun, m, mv, tl)
            row.append("%d:%.4f%s" % (m, y, "" if why == "zero" else "*"))
        print("d=%d r_h=%.2f K=%d b_K=%.6f range(log F)=%.2f | zero-free y at m=log2 M: %s [%.0fs]" % (dim, rh, K, bK, -lF.min(), " ".join(row), time.time() - T0), flush=True)
    print("RESULT done %.0fs  (* = bisection ended on a contour where the winding could not be resolved: overflow, so y is a lower bound)" % (time.time() - T0))
