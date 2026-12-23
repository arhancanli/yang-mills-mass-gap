"""Exact c* for one quantum rotor on the circle (numpy only).

H = -(1/2) d^2/dx^2 + U(x), U even.  nu = psi_0^2, L = H - E_0 on L^2(nu).
v = perturbation of the potential, g = L^(-1)(v - <v>).
In one dimension every admissible field is A = (2 G + c)/nu, G(x) = int_0^x nu g, c free
(the circulation), and S = A'.  c*_+ = min_c sup_x A',  c*_- = min_c sup_x (-A').
Levels: E_k, flows dE_k/ds = <k|v|k> - <0|v|0>.  Lemma T is checked for every level.
Examples:
  single  : U = beta (1 - cos x),           v = 1 - cos x   (plaquette-like rotor; rare field x = pi)
  double  : U = (beta/2)(1 - cos 2x),       v = cos x       (two vacua; v odd under x -> x + pi)
  pocket  : U = beta (1 - cos x) - 0.8 beta (1 - cos 2x)/4 ... metastable well at pi above E_0
"""
import numpy as np

N = 4096
x = np.arange(N) * 2 * np.pi / N
h = 2 * np.pi / N

def levels(U, M=160, K=12):
    """Even-U rotor: cos and sin blocks; return energies and (psi, psi') on the grid, sorted."""
    out = []
    for kind in ('cos', 'sin'):
        ms = np.arange(0 if kind == 'cos' else 1, M + 1)
        if kind == 'cos':
            B = np.cos(np.outer(ms, x)); B[0] *= 1 / np.sqrt(2)
            dB = -ms[:, None] * np.sin(np.outer(ms, x)); dB[0] = 0
        else:
            B = np.sin(np.outer(ms, x)); dB = ms[:, None] * np.cos(np.outer(ms, x))
        B /= np.sqrt(np.pi); dB /= np.sqrt(np.pi)
        Hm = (B * U) @ B.T * h + np.diag(ms ** 2 / 2.0)
        E, V = np.linalg.eigh(Hm)
        for j in range(min(K, len(E))):
            out.append((E[j], V[:, j] @ B, V[:, j] @ dB))
    out.sort(key=lambda t: t[0])
    E = np.array([o[0] for o in out[:K]])
    P = np.array([o[1] for o in out[:K]]); dP = np.array([o[2] for o in out[:K]])
    s = np.sign(P[0].sum()); P[0] *= s; dP[0] *= s
    return E, P, dP

def cumint(f):   # int_0^(x_i) f for i = 0..N (periodic trapezoid; entry N is the full circle)
    steps = (f + np.roll(f, -1)) / 2 * h
    return np.concatenate(([0.0], np.cumsum(steps)))

def analyse(U, v, label, show=True):
    E, P, dP = levels(U)
    psi0, dpsi0 = P[0], dP[0]
    nu = psi0 ** 2; nu /= nu.sum() * h
    norm = np.sqrt((P[0] ** 2).sum() * h)
    dnu = 2 * psi0 * dpsi0 / norm ** 2
    vbar = (nu * v).sum() * h
    F = -2 * cumint(nu * (v - vbar))[:N]
    C = -(F / nu).sum() / (1 / nu).sum()
    gp = (F + C) / nu
    g = cumint(gp)[:N]; g -= (nu * g).sum() * h
    flows = np.array([((P[k] ** 2) * v).sum() * h / ((P[k] ** 2).sum() * h) for k in range(len(E))]) - vbar
    Ek = E - E[0]
    # field A for a given anchor x*: 2G + c = 2 int_(x*)^x nu g, integrated from x* both ways
    w = nu * g
    def Aprime(istar):
        r = np.roll(w, -istar)                       # r[j] = w(x* + j h)
        st = (r + np.roll(r, -1)) / 2 * h            # step j: from x* + j h to x* + (j+1) h
        fw = np.concatenate(([0.0], np.cumsum(st)))[:N]        # int_(x*)^(x* + i h)
        bw = -np.concatenate((np.cumsum(st[::-1])[::-1], [0.0]))[:N]  # int_(x*)^(x* + i h - 2 pi), summed from x* backwards
        q = np.where(np.arange(N) <= N // 2, fw, bw)
        q = np.roll(q, istar)
        return 2 * g - 2 * q * dnu / nu ** 2, 2 * q / nu
    best_p = (np.inf, None); best_m = (np.inf, None)
    cand = np.arange(0, N, 8)
    for i in cand:
        Ap, A = Aprime(i)
        if Ap.max() < best_p[0]: best_p = (Ap.max(), i)
        if (-Ap).max() < best_m[0]: best_m = (( -Ap).max(), i)
    for which in ('p', 'm'):
        b = best_p if which == 'p' else best_m
        for i in range(max(0, b[1] - 8), min(N, b[1] + 9)):
            Ap, _ = Aprime(i)
            val = Ap.max() if which == 'p' else (-Ap).max()
            if val < b[0]: b = (val, i)
        if which == 'p': best_p = b
        else: best_m = b
    # Lemma T check at the c*_+ field: -E_nu[A' r_k'^2] = dE_k/ds
    Ap, A = Aprime(best_p[1])
    errT = 0.0
    for k in range(1, len(E)):
        rk_p = (dP[k] * psi0 - P[k] * dpsi0) / psi0 ** 2 * np.sqrt(((P[0] ** 2).sum() * h) / ((P[k] ** 2).sum() * h))
        lhs = -(nu * Ap * rk_p ** 2).sum() * h
        errT = max(errT, abs(lhs - flows[k]) / (2 * Ek[k] * max(np.abs(Ap).max(), 1e-12)))
    q_plus = max(np.max(-flows[1:] / (2 * Ek[1:])), 0)
    q_minus = max(np.max(flows[1:] / (2 * Ek[1:])), 0)
    L1 = (nu * np.clip(Ap, 0, None)).sum() * h
    nmin = nu.min() / nu.max()
    if show:
        print(f"{label}: E1-E0 = {Ek[1]:.3e}, nu_min/nu_max = {nmin:.1e} | c*_+ = {best_p[0]:.4e}, "
              f"max_k(-dE_k/ds)/(2E_k) = {q_plus:.4e} | c*_- = {best_m[0]:.4e}, max_k(dE_k/ds)/(2E_k) = {q_minus:.4e} | "
              f"L1(nu) of A'_+ = {L1:.3e} | Lemma T err/(2E sup|S|) {errT:.1e} | 2g at x=0, pi: {2*g[0]:.3e}, {2*g[N//2]:.3e}")
    return dict(Ek=Ek, flows=flows, cp=best_p[0], cm=best_m[0], qp=q_plus, qm=q_minus, nmin=nmin, L1=L1, errT=errT,
                nu=nu, g=g)

if __name__ == "__main__":
    ok = True
    print("== single well, rotor U = beta(1 - cos x), v = 1 - cos x (s = beta) ==")
    for beta in (1, 4, 16, 64):
        r = analyse(beta * (1 - np.cos(x)), 1 - np.cos(x), f"beta = {beta:4d}")
        ok &= r['cp'] >= r['qp'] - 1e-9 and r['cm'] >= r['qm'] - 1e-6 and r['errT'] < 1e-3
    print("== symmetric double well U = (beta/2)(1 - cos 2x), v = cos x (odd under x -> x + pi) ==")
    for beta in (2, 4, 8, 16, 32):
        r = analyse(beta / 2 * (1 - np.cos(2 * x)), np.cos(x), f"beta = {beta:4d}")
        ok &= np.max(np.abs(r['flows'])) < 1e-9 and r['errT'] < 1e-3
        # explicit lower bound (Proposition P1) at the barriers x = pi/2, 3 pi/2 with delta = 0.3
        nu, g = r['nu'], r['g']
        Phi = abs((nu * g)[(x > np.pi / 2) & (x < 3 * np.pi / 2)].sum() * h)
        bnds = []
        for xb in (np.pi / 2, 3 * np.pi / 2):
            ib = int(round(xb / h)); d = int(round(0.3 / h))
            nb = nu[ib]; nd = min(nu[ib - d], nu[ib + d])
            eps = (nu[ib - d: ib + d + 1] * np.abs(g[ib - d: ib + d + 1])).sum() * h
            bnds.append((Phi * (1 / nb - 1 / nd) - 2 * eps / nd) / 0.3)
        P1 = min(bnds)
        ok &= r['cp'] >= P1 * (1 - 1e-6)
        print(f"      flux Phi = {Phi:.3e}; P1 lower bound {P1:.3e}; all |flows| = {np.max(np.abs(r['flows'])):.1e}")
    print("== pocket: U = beta[(1 - cos x) + 0.5 (1 - cos 2x)]: local minimum at pi, bottom 2 beta, barrier 2.25 beta; v = 1 - cos x ==")
    for beta in (4, 8, 16):
        U = beta * ((1 - np.cos(x)) + 0.5 * (1 - np.cos(2 * x)))
        r = analyse(U, 1 - np.cos(x), f"beta = {beta:4d}")
        ok &= r['cp'] >= r['qp'] - 1e-9 and r['errT'] < 1e-3
        nu = r['nu']; i = np.arange(N)
        locmin = [j for j in range(N) if nu[j] < nu[j - 1] and nu[j] < nu[(j + 1) % N]]
        Uloc = [j for j in range(N) if U[j] < U[j - 1] and U[j] < U[(j + 1) % N]]
        print(f"      local minima of U at x = {[round(float(x[j]), 3) for j in Uloc]}; of nu: {[round(float(x[j]), 3) for j in locmin]} (the pocket of U leaves no pocket in nu)")
        ok &= len(locmin) == 1
    print("RESULT", "OK" if ok else "FAIL")
