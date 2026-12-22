#!/usr/bin/env python3
# Independent floating-point checks of STEP.md (no code shared with cell_certificate.py). Quaternions as arrays (w,x,y,z).
import numpy as np, sys, time
from scipy.optimize import minimize
from scipy.special import ive
from scipy.integrate import quad
rng = np.random.default_rng(7); t0 = time.time(); sys.stdout.reconfigure(line_buffering=True)
def mul(a, b):
    w = a[..., 0]*b[..., 0] - (a[..., 1:]*b[..., 1:]).sum(-1)
    v = a[..., :1]*b[..., 1:] + b[..., :1]*a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate([w[..., None], v], -1)
def conj(a): return a*np.array([1, -1, -1, -1.])
def expq(Y):
    n = np.linalg.norm(Y, axis=-1, keepdims=True); return np.concatenate([np.cos(n), np.sinc(n/np.pi)*Y], -1)
opp = lambda i: i ^ 1
E = np.array([(i, j) for i in range(8) for j in range(i+1, 8) if j != opp(i)]); I, J = E.T
def S(U, W): return 24 - mul(mul(U[..., I, :], W), conj(U[..., J, :]))[..., 0].sum(-1)
def randq(n): x = rng.normal(size=n+(4,)); return x/np.linalg.norm(x, axis=-1, keepdims=True)
# 1. Hessian formula against finite differences
err = 0
for _ in range(20):
    U, W, Y = randq((8,)), randq((24,)), rng.normal(size=(8, 3)); q = mul(mul(U[I], W), conj(U[J])); e = 1e-3
    fd = (-S(mul(expq(2*e*Y), U), W)+16*S(mul(expq(e*Y), U), W)-30*S(U, W)+16*S(mul(expq(-e*Y), U), W)-S(mul(expq(-2*e*Y), U), W))/(12*e*e)
    ex = (q[:, 0]*((Y[I]-Y[J])**2).sum(-1) + 2*(q[:, 1:]*np.cross(Y[I], Y[J])).sum(-1)).sum(); err = max(err, abs(fd-ex))
print("1. Hessian formula vs finite differences, 20 random cases, max error %.1e" % err)
# 2. worst case of the convexity bound over walls, spokes and horizontal directions with cell action <= h
def worst(h, dim, n=12):
    # dim=3: directions Y (Theorem 1); dim=4: quaternions z (Theorem 2). For given Y the best plaquettes align v against Y_i x Y_j.
    def f(x):
        Y = x[:8*dim].reshape(8, dim); Y = Y-Y.mean(0); Y = Y/np.linalg.norm(Y)
        r = x[8*dim:]**2; ep = h*r/r.sum(); ep = np.minimum(ep, 2)
        d2 = ((Y[I]-Y[J])**2).sum(-1); G = (Y[I]**2).sum(-1)*(Y[J]**2).sum(-1)-(Y[I]*Y[J]).sum(-1)**2
        return ((1-ep)*d2).sum() - 2*(np.sqrt(ep*(2-ep))*np.sqrt(np.maximum(G, 0)+1e-18)).sum()
    return min(minimize(f, np.concatenate([rng.normal(size=8*dim), rng.uniform(.2, 1, 24)]), method="L-BFGS-B", options=dict(maxiter=300)).fun for _ in range(n))
bd = lambda h, c: 7-h-np.sqrt(1+h*h)-np.sqrt(c*h)
for h in (0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0):
    w3, w4 = worst(h, 3), worst(h, 4)
    print("2. h=%.1f  convexity: worst found %.4f, bound %.4f | uniqueness: %.4f, %.4f  %s" % (h, w3, bd(h, 8/3), w4, bd(h, 3), "ok" if w3 >= bd(h, 8/3) and w4 >= bd(h, 3) else "VIOLATED"))
w = worst(1.0, 3); planted = 6-1.0-np.sqrt(8/3.)/3
print("   planted wrong bound 6-h-sqrt(8h/3)/3 at h=1: %.4f, worst found %.4f -> %s" % (planted, w, "caught" if w < planted else "NOT CAUGHT"))
# 3. exact flat-wall partition function by a Gaussian auxiliary field, against the two-sided bound
zeta = lambda x: 2*ive(1, x)/x
def Zflat(b):
    c, wt = np.polynomial.legendre.leggauss(400); ch = (c+1)*np.pi/2; wt = wt*np.pi/2; k = np.cos(ch/2)
    def lz(r): # log of pair integral with exp(8b)-type factors removed
        a = 2*r*k; lM = np.log(np.where(a > 1e-8, 2*ive(1, np.maximum(a, 1e-8))/np.maximum(a, 1e-8), 1.0))+a
        e = lM-2*b*k*k; m = e.max(); return m+np.log((wt*2/np.pi*np.sin(ch)**2*np.exp(e-m)).sum())
    f = lambda r: 3*np.log(r)-r*r/(2*b)+4*lz(r)-24*b+np.log(2*np.pi**2)-2*np.log(2*np.pi*b)
    rs = np.linspace(1e-3, 8*b+12*np.sqrt(8*b)+20, 6001); v = np.array([f(r) for r in rs]); m = v.max()
    return m+np.log(np.trapezoid(np.exp(v-m), rs))
print("3. flat walls: b, 7log zeta(6b) <= log Z <= 7log zeta(24b/7)")
for b in (0.5, 2, 10, 30, 100):
    lo, z, hi = 7*np.log(zeta(6*b)), Zflat(b), 7*np.log(zeta(24*b/7)); hp = 7*np.log(zeta(36*b/7))
    print("   b=%-5s %.5f <= %.5f <= %.5f  %s" % (b, lo, z, hi, "ok" if lo <= z <= hi else "VIOLATED"), "| planted 36b/7: %.4f %s" % (hp, "caught" if z > hp else "not caught at this b"))
mc = np.exp(-0.5*S(randq((400000, 8)), np.tile(np.array([1., 0, 0, 0]), (24, 1)))); print("   direct Monte Carlo at b=0.5: log Z = %.4f +- %.4f" % (np.log(mc.mean()), mc.std()/mc.mean()/np.sqrt(4e5)))
# 4. heat bath in one cell with given walls
def vmf(kap):  # cos(theta) on S^3 with density exp(kap t) sqrt(1-t^2): rejection (Kennedy-Pendleton)
    out = np.zeros_like(kap); todo = np.ones(kap.shape, bool)
    while todo.any():
        n = todo.sum(); r = 1-rng.random((3, n)); x = -(np.log(r[0])+np.cos(2*np.pi*r[1])**2*np.log(r[2]))/kap[todo]
        acc = (rng.random(n)**2 <= 1-x/2) & (x <= 2); k = np.flatnonzero(todo)[acc]; out.flat[k] = 1-x[acc]; todo.flat[k] = False
    return out
def staple(U, W, i):
    A = 0
    for p, (a, c) in enumerate(E):
        if a == i: A = A+mul(U[:, c], conj(W[..., p, :]))
        elif c == i: A = A+mul(U[:, a], W[..., p, :])
    return A
def sample_dir(A, b):
    k = np.linalg.norm(A, axis=-1); t = vmf(b*np.maximum(k, 1e-9)); n = rng.normal(size=(len(k), 3)); n /= np.linalg.norm(n, axis=-1, keepdims=True)
    h = np.concatenate([t[:, None], np.sqrt(np.maximum(1-t*t, 0))[:, None]*n], -1); return mul(h, A/k[:, None])
def minS(W, n=300):
    U = np.tile(np.array([1., 0, 0, 0]), (1, 8, 1))
    for _ in range(n):
        for i in range(8): A = staple(U, W, i); U[:, i] = A/np.linalg.norm(A, axis=-1, keepdims=True)
    return S(U, W)[0]
print("4. one cell, 4000 replicas; bound from Theorem 3 at h=2; test Var(f)(2+0.454b) <= E|grad f|^2 (f = Re q_p, all p)")
for b, sig in ((21, 0.0), (21, 0.085), (32, 0.12), (10, 0.0)):
    W = expq(sig*rng.normal(size=(24, 3))); m = minS(W); U = np.tile(np.array([1., 0, 0, 0]), (4000, 8, 1)); cnt = tot = 0; r = []
    for s in range(120):
        for i in range(8): U[:, i] = sample_dir(staple(U, W, i), b)
        if s >= 40 and s % 4 == 0:
            St = S(U, W); cnt += (St >= 2).sum(); tot += len(St); q = mul(mul(U[:, I], W), conj(U[:, J])); r.append(q)
    q = np.concatenate(r); q = q[(1-q[..., 0]).sum(-1) <= 2]; ratio = (q[..., 0].var(0)*(2+.454*b)/(2*(1-q[..., 0]**2).mean(0))).max()
    ln = 10.5-b*(2-m)+10.5*np.log(b*2/6)-7*np.log(np.sqrt(2*np.pi*6*b)*ive(1, 6*b))
    print("   b=%d min S=%.4f  P(S>=2): measured %.2e (%d of %d), bound %.2e  | mean S=%.4f, min S + 10.5/b = %.4f | max ratio %.3f" % (b, m, cnt/tot, cnt, tot, np.exp(min(ln, 0)), (1-np.concatenate(r)[..., 0]).sum(-1).mean(), m+10.5/b, ratio))
print("time %.0f s" % (time.time()-t0))
