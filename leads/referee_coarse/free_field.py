"""Free lattice scalar on the slice N^3 (N = 2L), continuous time, k = e^(-L H).

(1) Coarse variable = block averages of phi (block side l, K = L/l).
    Exact Gaussian formulas (REPORT Section 5):
      P  = sum_{k != 0} log coth(w_k L / 2)
      Dc = 1/2 sum_Q log((a_Q + b_Q)/(a_Q - b_Q)),
      a_Q +- b_Q = sum_{k in class Q} |s(k)|^2 coth^{+-1}(w_k L/2) / (2 w_k)
    F = P - Dc. Shown for fixed K as N grows (cutoff removed at fixed
    physical box), massless (zero mode dropped from both; it cancels
    exactly) and massive (mL fixed).
(2) Coarse variable = any even function of phi (e.g. block averages of
    phi^2). Theorem 4 with G = {1, phi -> -phi}: F >= -log p_even,
    p_even = (1 + prod_k tanh(w_k L / 2)) / 2.
"""
import numpy as np

def setup(N, mL):
    L = N // 2
    n = np.arange(N); kk = 2 * np.pi * n / N
    w2 = 4 * np.sin(kk / 2) ** 2
    W = np.sqrt((mL / L) ** 2 + w2[:, None, None] + w2[None, :, None] + w2[None, None, :])
    return L, kk, W

def P_and_Dc(N, lb, mL):
    L, kk, W = setup(N, mL)
    Kb = N // lb
    with np.errstate(divide='ignore', invalid='ignore'):
        s1 = np.where(np.arange(N) == 0, 1.0,
                      np.sin(kk * lb / 2) ** 2 / (lb ** 2 * np.sin(kk / 2) ** 2))
    s2 = s1[:, None, None] * s1[None, :, None] * s1[None, None, :]
    x = W * L / 2
    zero = (W == 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        cth = np.where(zero, 0, 1 / np.tanh(x)); th = np.tanh(x)
        Pterm = np.where(zero, 0, np.log(cth))
        ap = np.where(zero, 0, s2 * cth / (2 * W))
        am = np.where(zero, 0, s2 * th / (2 * W))
    P = Pterm.sum()
    sh = (lb, Kb, lb, Kb, lb, Kb)
    Ap = ap.reshape(sh).sum(axis=(0, 2, 4)); Am = am.reshape(sh).sum(axis=(0, 2, 4))
    if mL == 0:
        Ap[0, 0, 0] = Am[0, 0, 0] = 1.0  # zero mode: identical in P and Dc, dropped
    return P, 0.5 * np.log(Ap / Am).sum()

def p_even(N, mL):
    L, kk, W = setup(N, mL)
    t = np.tanh(W * L / 2)
    if mL == 0:
        t = t[W > 0]
    return (1 + np.exp(np.log(t).sum())) / 2

print("(1) block averages of phi: F = P - Dc")
print(f"{'mL':>4} {'K':>3} {'N':>4} {'P':>9} {'Dc':>9} {'F':>10} {'F/P':>8}")
for mL in (0.0, 3.0, 6.0):
    for K in (1, 2, 3, 4, 6):
        for N in (24, 48, 96):
            if (N // 2) % K:  # need l = L/K integer
                continue
            lb = (N // 2) // K
            P, Dc = P_and_Dc(N, lb, mL)
            print(f"{mL:4.1f} {K:3d} {N:4d} {P:9.5f} {Dc:9.5f} {P-Dc:10.3e} {(P-Dc)/P:8.4f}")
print()
print("(2) even coarse variables: F >= -log p_even")
print(f"{'mL':>4} {'N':>4} {'P':>9} {'-log p_even':>12}")
for mL in (0.0, 1.0, 3.0, 6.0):
    for N in (24, 48, 96):
        P, _ = P_and_Dc(N, 1, mL)
        print(f"{mL:4.1f} {N:4d} {P:9.5f} {-np.log(p_even(N, mL)):12.5f}")
