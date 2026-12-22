#!/usr/bin/env python3
# How often do thermal walls lie in the region of STEP.md? 4D SU(2) Wilson heat bath on 4^4, cold start (floating point, evidence only).
import numpy as np, time
import sys; rng = np.random.default_rng(3); L = 4; R = 6; t0 = time.time(); sys.stdout.reconfigure(line_buffering=True)
def mul(a, b):
    return np.stack([a[..., 0]*b[..., 0]-a[..., 1]*b[..., 1]-a[..., 2]*b[..., 2]-a[..., 3]*b[..., 3], a[..., 0]*b[..., 1]+a[..., 1]*b[..., 0]+a[..., 2]*b[..., 3]-a[..., 3]*b[..., 2],
                     a[..., 0]*b[..., 2]+a[..., 2]*b[..., 0]+a[..., 3]*b[..., 1]-a[..., 1]*b[..., 3], a[..., 0]*b[..., 3]+a[..., 3]*b[..., 0]+a[..., 1]*b[..., 2]-a[..., 2]*b[..., 1]], -1)
cj = lambda a: a*np.array([1, -1, -1, -1.])
par = np.indices((L,)*4).sum(0) % 2
def vmf(kap):
    out = np.zeros_like(kap); todo = np.ones(kap.shape, bool)
    while todo.any():
        n = todo.sum(); r = 1-rng.random((3, n)); x = -(np.log(r[0])+np.cos(2*np.pi*r[1])**2*np.log(r[2]))/kap[todo]
        acc = (rng.random(n)**2 <= 1-x/2) & (x <= 2); k = np.flatnonzero(todo)[acc]; out.flat[k] = 1-x[acc]; todo.flat[k] = False
    return out
def staple(U, m):   # sum over plaquettes, action = sum(1 - Re U_m(x) A(x))
    A = 0
    for n in range(4):
        if n == m: continue
        s = lambda X, d, a: np.roll(X, -d, axis=a+1)
        A = A+mul(mul(s(U[n], 1, m), cj(s(U[m], 1, n))), cj(U[n]))
        dn = s(U[n], -1, n); A = A+mul(mul(cj(s(dn, 1, m)), cj(s(U[m], -1, n))), dn)
    return A
def sweep(U, b, heat=True, mask=None):
    for m in range(4):
        for p in (0, 1):
            A = staple(U, m); k = np.linalg.norm(A, axis=-1)
            if heat:
                t = vmf(b*k); n = rng.normal(size=k.shape+(3,)); n /= np.linalg.norm(n, axis=-1, keepdims=True)
                h = np.concatenate([t[..., None], np.sqrt(np.maximum(1-t*t, 0))[..., None]*n], -1)
            else: h = np.zeros(k.shape+(4,)); h[..., 0] = 1
            new = mul(h, cj(A)/k[..., None]); sel = (par == p)[None] if mask is None else (par == p)[None] & mask[m][None]
            U[m] = np.where(sel[..., None], new, U[m])
def cellaction(U):  # sum of the 24 inner plaquettes for the 16 cells with centres at odd sites
    tot = np.zeros((R,)+(L,)*4)
    for m in range(4):
        for n in range(m):
            s = lambda X, d, a: np.roll(X, -d, axis=a+1)
            e = 1-mul(mul(U[m], s(U[n], 1, m)), mul(cj(s(U[m], 1, n)), cj(U[n])))[..., 0]
            for a in (0, 1):
                for c in (0, 1): tot += s(s(e, -a, m), -c, n)   # plaquettes with corner x, x-m, x-n, x-m-n
    return tot[:, 1::2, 1::2, 1::2, 1::2]
idx = np.indices((L,)*4) % 2
spoke = [np.all([idx[n] == 1 for n in range(4) if n != m], axis=0) for m in range(4)]
print("  b   cells   mean S   (18/b)   mean min S  (7.5/b) | P(min S>1/4)  P(min S>1/2)  P(min S>3/4) | P(S>=3/2)  P(S>=2)")
for b in (12, 16, 21, 26, 30, 40):
    U = np.zeros((4, R)+(L,)*4+(4,)); U[..., 0] = 1; ss, ms = [], []
    for t in range(240):
        sweep(U, b)
        if t >= 80 and t % 8 == 0:
            ss.append(cellaction(U).ravel()); V = U.copy()
            for _ in range(60): sweep(V, b, heat=False, mask=spoke)
            ms.append(cellaction(V).ravel())
    s, m = np.concatenate(ss), np.concatenate(ms)
    print(" %3d  %5d   %.4f   %.4f   %.4f     %.4f  | %.4f        %.4f        %.4f       | %.4f     %.4f" % (b, len(s), s.mean(), 18/b, m.mean(), 7.5/b, (m > .25).mean(), (m > .5).mean(), (m > .75).mean(), (s >= 1.5).mean(), (s >= 2).mean()))
print("time %.0f s" % (time.time()-t0))
