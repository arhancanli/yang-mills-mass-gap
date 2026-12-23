"""2D Ising on the torus (2T) x T and (2T) x 2T: exact box number from the
row transfer matrix (width w = 2T, dimension 2^w), T = D^(1/2) K D^(1/2).

A. Low temperature (beta = 0.6 > beta_c), field h > 0: the minus phase is a
   metastable phase just above the plus phase. For each T: h_ref with
   P = 0.03, the perturbation e_x = -eps s_x (field h -> h - eps) that makes
   P = 0.058, and C = d log P / d eps. Compared with the two-phase formula
   C = 2 m* V_T, V_T = 2T^2 sites, eps_c = 0.684 / (2 m* V_T).
B. High temperature (beta = 0.2), h = 0: P carried by particles. Response to
   the spatial coupling e_x = -eps s_x s_{x+1}: C = |d log P / d eps|.
   Exact gap m = 2 (K_t* - K_s), tanh K_t* = exp(-2 K_t), so |dm/deps| = 2:
   a particle response C = 2T + const is expected. No volume factor.
"""
import numpy as np

def eigs(w, beta, beta_s, h):
    n = 1 << w
    s = 1 - 2 * ((np.arange(n)[:, None] >> np.arange(w)) & 1)
    d = beta_s * (s * np.roll(s, 1, axis=1)).sum(1) + h * s.sum(1)
    k1 = np.array([[np.exp(beta), np.exp(-beta)], [np.exp(-beta), np.exp(beta)]])
    K = np.array([[1.0]])
    for _ in range(w):
        K = np.kron(K, k1)
    e = np.exp(0.5 * (d - d.max()))
    lam = np.linalg.eigvalsh(e[:, None] * K * e[None, :])
    return lam[::-1] / lam[-1]

def P_of(lam, T):
    lam = np.clip(lam, 0, None)
    return 2 * np.log((lam ** T).sum()) - np.log((lam ** (2 * T)).sum())

def solve(f, a, b, target, it=60):
    fa = f(a) - target
    for _ in range(it):
        c = 0.5 * (a + b); fc = f(c) - target
        if (fc > 0) == (fa > 0):
            a, fa = c, fc
        else:
            b = c
    return 0.5 * (a + b)

beta = 0.6
mstar = (1 - np.sinh(2 * beta) ** -4) ** 0.125
print(f"A. beta = {beta}, spontaneous magnetisation m* = {mstar:.5f}")
print(f"{'T':>2} {'V_T':>4} {'h_ref':>9} {'eps_c':>10} {'pred':>10} {'C':>8} {'2m*V_T':>8}")
for T in (2, 3, 4, 5):
    w = 2 * T
    PT = lambda h: P_of(eigs(w, beta, beta, h), T)
    href = solve(PT, 1e-4, 2.0, 0.03)
    eps_c = href - solve(PT, 1e-5, href, 0.058)
    dh = 1e-4 * href
    C = (np.log(PT(href - dh)) - np.log(PT(href + dh))) / (2 * dh)
    VT = 2 * T * T
    print(f"{T:2d} {VT:4d} {href:9.5f} {eps_c:10.3e} {0.684/(2*mstar*VT):10.3e} {C:8.2f} {2*mstar*VT:8.2f}")

beta = 0.2
print(f"\nB. beta = {beta}, h = 0, e_x = -eps s_x s_x+1 (spatial bonds)")
print(f"{'T':>2} {'P':>9} {'C':>8} {'C/T':>7} {'C-2T':>7} {'C/V_T':>7}")
for T in (2, 3, 4, 5, 6):
    w = 2 * T
    f = lambda e: P_of(eigs(w, beta, beta + e, 0.0), T)
    P0 = f(0.0); de = 1e-4
    C = abs(np.log(f(de)) - np.log(f(-de))) / (2 * de)
    print(f"{T:2d} {P0:9.5f} {C:8.3f} {C/T:7.3f} {C-2*T:7.3f} {C/(2*T*T):7.3f}")
