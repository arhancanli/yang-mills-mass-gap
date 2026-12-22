#!/usr/bin/env python3
# Theorem 4 of STEP.md on one coarse cell (2^4 torus, 96 plaquettes, 4 coarse links fixed): direct Monte Carlo over Haar measure.
import numpy as np, itertools
from scipy.special import ive
rng = np.random.default_rng(11)
def mul(a, b):
    return np.stack([a[..., 0]*b[..., 0]-a[..., 1]*b[..., 1]-a[..., 2]*b[..., 2]-a[..., 3]*b[..., 3], a[..., 0]*b[..., 1]+a[..., 1]*b[..., 0]+a[..., 2]*b[..., 3]-a[..., 3]*b[..., 2],
                     a[..., 0]*b[..., 2]+a[..., 2]*b[..., 0]+a[..., 3]*b[..., 1]-a[..., 1]*b[..., 3], a[..., 0]*b[..., 3]+a[..., 3]*b[..., 0]+a[..., 1]*b[..., 2]-a[..., 2]*b[..., 1]], -1)
cj = lambda a: a*np.array([1, -1, -1, -1.])
S = list(itertools.product((0, 1), repeat=4)); Id = {(s, m): i for i, (s, m) in enumerate((s, m) for s in S for m in range(4))}
fl = lambda s, m: tuple(x ^ (i == m) for i, x in enumerate(s))
P = [[Id[s, m], Id[fl(s, m), n], Id[fl(s, n), m], Id[s, n]] for s in S for m in range(4) for n in range(m)]
cl = lambda s, m: max(sum(s), sum(fl(s, m)))
kinds = [tuple(sorted(cl(*k) for k, v in Id.items() if v in p)) for p in P]; print("plaquettes by link classes:", {k: kinds.count(k) for k in set(kinds)}, "(expected 24, 48, 24)")
def sample(n, V):
    U = rng.normal(size=(64, n, 4)); U /= np.linalg.norm(U, axis=-1, keepdims=True)
    for m in range(4): z = (0,)*4; U[Id[fl(z, m), m]] = mul(cj(U[Id[z, m]]), np.broadcast_to(V[m], (n, 4)))
    return sum(1-mul(mul(U[a], U[b]), mul(cj(U[c]), cj(U[d])))[..., 0] for a, b, c, d in P)
lz = lambda x: np.log(2*ive(1, x)/x)
up = lambda b, f=1: 7*lz(24*b/7)+20*lz(12*b/5)+18*lz(f*4*b/3)
for name, V in (("V = 1", np.tile([1., 0, 0, 0], (4, 1))), ("V random", (lambda x: x/np.linalg.norm(x, axis=1, keepdims=True))(rng.normal(size=(4, 4))))):
    s = np.concatenate([sample(20000, V) for _ in range(20)])
    for b in (0.1, 0.2, 0.3):
        w = np.exp(-b*(s-96)); z = np.log(w.mean())-96*b; e = w.std()/w.mean()/np.sqrt(len(s))
        print("%-9s b=%.1f  log Z(V) = %.3f +- %.3f  upper bound %.3f %s | planted 8b/3 in the last stage: %.3f %s%s" % (name, b, z, e, up(b), "ok" if z <= up(b) else "VIOLATED", up(b, 2), "caught" if z > up(b, 2) else "NOT CAUGHT",
              " | lower bound 45 log zeta(6b) = %.2f" % (45*lz(6*b)) if name == "V = 1" else ""))
print("asymptotic width per coarse cell: %.2f" % (1.5*(7*np.log(7/4)+20*np.log(5/2)+18*np.log(9/2))))
