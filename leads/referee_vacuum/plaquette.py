"""One SU(2) plaquette (Hamiltonian: H = -(1/2) Laplacian on S^3 + b (1 - cos theta), cos theta = tr U / 2).

The problem is invariant under conjugation (SO(3)), so averaging an admissible field over SO(3)
keeps it admissible and does not raise sup lambda_max(S) (lambda_max is convex). The only invariant
fields are A = a(theta) d/dtheta, and the constraint fixes a uniquely:
    a = 2 G / m,  G(theta) = int_0^theta m g,  m = chi_0^2 = nu sin^2 theta (normalised),
    m g' = F,  F = -2 int_0^theta m (v - <v>),  int m g = 0.
S has eigenvalues a' (radial) and a cot(theta) (twice).  So c*_+ = sup max(a', a cot) EXACTLY, likewise c*_-.
Levels: chi = sin(theta) psi, -(1/2)(chi'' + chi) + l(l+1) chi/(2 sin^2) + U chi = E chi, chi(0) = chi(pi) = 0.
v = dU/db = 1 - cos theta.  Flows dE/db = <k|v|k> - <0|v|0>, all l = 0..5, 6 levels each.
Also checked: the constraint tr S + a (log nu)' = 2 g everywhere, and the identity tr S = 2 g at the two critical
points of nu, theta = 0 (most likely field) and theta = pi (plaquette at -1), where S = (2g/3) * identity.
"""
import numpy as np
N = 1600
th = np.arange(1, N + 1) * np.pi / (N + 1); hh = np.pi / (N + 1)

def radial(b, l, K=6):
    d = 1 / hh ** 2 - 0.5 + l * (l + 1) / (2 * np.sin(th) ** 2) + b * (1 - np.cos(th))
    H = np.diag(d) + np.diag(-0.5 / hh ** 2 * np.ones(N - 1), 1) + np.diag(-0.5 / hh ** 2 * np.ones(N - 1), -1)
    E, V = np.linalg.eigh(H)
    return E[:K], V[:, :K] / np.sqrt(hh)

def cum_fw(f):  # int_0^theta, trapezoid with f(0) = 0 at the end point
    return np.cumsum(np.concatenate(([f[0] / 2], (f[1:] + f[:-1]) / 2))) * hh
def cum_bw(f):  # int_theta^pi
    return np.cumsum(np.concatenate(([f[-1] / 2], (f[::-1][1:] + f[::-1][:-1]) / 2)))[::-1] * hh

ok = True
v = 1 - np.cos(th)
print(" b   | E1-E0  | c*_+ (exact) | max_k(-dE/db)/2E | c*_-  (exact) | max_k(dE/db)/2E | ratio c*_-/q_- | 2g(0), 2g(pi) | where c*_- is attained")
for b in (0.5, 1, 2, 4, 9, 16, 25, 36):
    levels = []
    for l in range(6):
        E, V = radial(b, l)
        for k in range(len(E)):
            levels.append((E[k], l, V[:, k]))
    levels.sort(key=lambda t: t[0])
    E0, _, chi0 = levels[0]
    chi0 = chi0 * np.sign(chi0.sum())
    m = chi0 ** 2; m /= m.sum() * hh
    vbar = (m * v).sum() * hh
    flows = np.array([((c ** 2) * v).sum() * hh / ((c ** 2).sum() * hh) - vbar for (_, _, c) in levels[1:]])
    Ek = np.array([e - E0 for (e, _, _) in levels[1:]])
    mid = N // 2
    F = np.where(np.arange(N) < mid, -2 * cum_fw(m * (v - vbar)), 2 * cum_bw(m * (v - vbar)))
    gp = F / m
    g = cum_fw(gp); g -= (m * g).sum() * hh
    G = np.where(np.arange(N) < mid, cum_fw(m * g), -cum_bw(m * g))
    a = 2 * G / m
    ap = np.gradient(a, hh)
    lam1, lam2 = ap, a / np.tan(th)
    inner = slice(5, N - 5)
    cp = max(lam1[inner].max(), lam2[inner].max())
    cm = max((-lam1[inner]).max(), (-lam2[inner]).max())
    qp = max(np.max(-flows / (2 * Ek)), 0.0); qm = max(np.max(flows / (2 * Ek)), 0.0)
    trS = ap + 2 * a / np.tan(th)
    dlognu = np.gradient(np.log(m), hh) - 2 / np.tan(th)
    errtr = np.max(np.abs(trS + a * dlognu - 2 * g)[20:N - 20]) / np.max(np.abs(2 * g))
    pole0 = abs(trS[5] - 2 * g[5]) / abs(2 * g[5]); polepi = abs(trS[-6] - 2 * g[-6]) / abs(2 * g[-6])
    ok &= cp >= qp - 1e-9 and cm >= qm - 1e-6 and errtr < 1e-2 and pole0 < 1e-2 and polepi < 1e-2
    ok &= abs(cp - 2 * g[-1] / 3) / cp < 2e-2
    j = np.argmax(np.maximum(-lam1, -lam2)[inner]) + 5
    print(f"     constraint error {errtr:.1e}; tr S = 2g at theta = 0, pi to {pole0:.1e}, {polepi:.1e}; c*_+ / (2 g(pi)/3) = {cp/(2*g[-1]/3):.4f}")
    print(f"{b:4.1f} | {Ek[0]:6.3f} | {cp:11.4e} | {qp:15.4e} | {cm:12.4e} | {qm:15.4e} | {cm/qm:13.2f} | {2*g[0]:+.3e}, {2*g[-1]:+.3e} | theta = {th[j]:.2f}")
print("RESULT", "OK" if ok else "FAIL")
