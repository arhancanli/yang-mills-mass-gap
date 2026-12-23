"""referee6: own check of the counterexample in leads/referee_response/REPORT.md, table of section 1. 2D Ising, ring of w=2T sites,
weight exp(beta sum ss' + h sum s), P(T) = 2 log Z(T;2T) - log Z(2T;2T). Symmetric transfer matrix by explicit spins; own code."""
import numpy as np, math
def levels(w, b, h):
    n = 1 << w; s = 1-2*((np.arange(n)[:, None] >> np.arange(w)) & 1)
    D = 0.5*(b*(s*np.roll(s, 1, 1)).sum(1) + h*s.sum(1)); K = b*(s@s.T).astype(float) + D[:, None] + D[None, :]
    m = K.max(); return np.sort(np.linalg.eigvalsh(np.exp(K-m)))[::-1]
def P(T, b, h):
    l = levels(2*T, b, h); l = l/l[0]; return 2*math.log((l**T).sum()) - math.log((l**(2*T)).sum())
def solve(T, b, p, lo=1e-4, hi=3.0):
    for _ in range(45):
        m = (lo+hi)/2
        if P(T, b, m) > p: lo = m
        else: hi = m
    return (lo+hi)/2
b = .6; ms = (1-math.sinh(2*b)**-4)**.125; print('m* = %.4f' % ms)
for T in (2, 3, 4, 5):
    h1 = solve(T, b, .03); h2 = solve(T, b, .058); V = T*2*T; d = 1e-4*h1
    C = -(math.log(P(T, b, h1+d))-math.log(P(T, b, h1-d)))/(2*d)
    print('T %d  V_T %3d  h_ref %.4f  eps_c %.3e  0.674/(2 m* V_T) %.3e  C %.1f  2 m* V_T %.1f' % (T, V, h1, h1-h2, .674/(2*ms*V), C, 2*ms*V))
# general bound of RESPONSE, Theorem G: t'(T) <= exp(2 V_T eps) t(T) for a field change eps
for T in (3, 4, 5):
    h1 = solve(T, b, .029); h2 = solve(T, b, .058); t = lambda h: (lambda l: ((l/l[0])**T).sum()-1)(levels(2*T, b, h))
    print('T %d  log(t2/t1)/(2 V_T eps) = %.3f (Theorem G says <= 1)' % (T, math.log(t(h2)/t(h1))/(2*2*T*T*(h1-h2))))
