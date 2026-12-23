"""Idea 1 test: is the box number uniformly bounded (in L) for complex coupling in a strip, in an
asymptotically free model with a gap at every coupling?  2D O(N) model at N = infinity (exact saddle).

Torus n (time) x w (space).  f(n,w;beta) = extremum over lambda of
     -(1/2) sum_k log(lambda + khat^2) + (beta/2) lambda n w,      saddle: beta = (1/(n w)) sum_k 1/(lambda + khat^2)
(terms linear in the volume cancel in P).  P/N = 2 f(L, 2L) - f(2L, 2L).
Real beta: m^2 ~ 32 exp(-4 pi beta), so m ~ exp(-C beta), C = 2 pi.  Scaling predicts that P/N stays
bounded uniformly in L for |Im beta| < pi/(2C) = 1/4 and grows without bound beyond (Re m < 0).
lambda(beta + i eta) is continued in eta from the real saddle in small steps (Newton).
"""
import numpy as np

def khat2(n, w):
    kt = 4 * np.sin(np.pi * np.arange(n) / n) ** 2
    ks = 4 * np.sin(np.pi * np.arange(w) / w) ** 2
    return (kt[:, None] + ks[None, :]).ravel()

def saddle(K, V, beta, lam0):
    lam = lam0
    for _ in range(100):
        r = 1 / (lam + K)
        F = r.sum() / V - beta
        dF = -(r ** 2).sum() / V
        step = F / dF
        # damped Newton in log(lambda) keeps the zero mode away from the cut
        lam_new = lam * np.exp(-step / lam) if abs(step / lam) < 0.5 else lam - 0.5 * step
        if abs(lam_new - lam) < 1e-14 * abs(lam):
            lam = lam_new; break
        lam = lam_new
    return lam

def fval(K, V, beta, lam):
    return -0.5 * np.sum(np.log(lam + K)) + 0.5 * beta * lam * V

def P_over_N(L, beta_r, etas):
    out = []
    boxes = [(L, 2 * L), (2 * L, 2 * L)]
    data = [(khat2(n, w), n * w) for n, w in boxes]
    lams = []
    for K, V in data:   # real saddle: bisection-free start from the infinite-volume guess
        lam = 32 * np.exp(-4 * np.pi * beta_r) + 0j
        lam = saddle(K, V, beta_r, lam)
        lams.append(lam)
    eta_prev = 0.0
    for eta in etas:
        # continue from eta_prev to eta in steps of 0.005
        for e in np.linspace(eta_prev, eta, int(abs(eta - eta_prev) / 0.005) + 2)[1:]:
            lams = [saddle(K, V, beta_r + 1j * e, lm) for (K, V), lm in zip(data, lams)]
        eta_prev = eta
        f1 = fval(*data[0], beta_r + 1j * eta, lams[0]); f2 = fval(*data[1], beta_r + 1j * eta, lams[1])
        out.append((2 * f1 - f2, lams[1]))
    return out

if __name__ == "__main__":
    etas = [0.0, 0.10, 0.20, 0.23, 0.27, 0.30]
    ok = True
    for beta_r in (0.5, 0.7, 0.9):
        m_inf = np.sqrt(32) * np.exp(-2 * np.pi * beta_r)
        print(f"beta = {beta_r}: m(infinite volume, estimate) = {m_inf:.3g}, xi = {1/m_inf:.3g}")
        rows = {}
        for L in (8, 16, 32, 64, 128, 256):
            res = P_over_N(L, beta_r, etas)
            rows[L] = res
            print(f"   L = {L:4d}: |P/N| at eta = " + ", ".join(f"{e:.2f}: {abs(p):.3e}" for e, (p, _) in zip(etas, res))
                  + f" | arg(lambda) at eta = 0.30: {np.angle(res[-1][1])/np.pi:+.3f} pi")
        # bounded and decaying for eta < 1/4, growing for eta > 1/4 at large L
        dec = [abs(rows[256][i][0]) < abs(rows[64][i][0]) for i in range(4)]
        grow = [abs(rows[256][i][0]) > abs(rows[64][i][0]) for i in range(4, 6)]
        print(f"   decays from L = 64 to 256 for eta < 1/4: {dec}; grows for eta > 1/4: {grow}")
    print("RESULT done")
