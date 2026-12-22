# Referee 1 of STAGE2.md, program C: Theorem D (counts and numbers), lattice bookkeeping of section 4, a real lattice test of the constant 2.06.
import itertools, math, sys, time
import numpy as np
from flint import arb, ctx, fmpq
ctx.prec = 128; Q = fmpq; t0 = time.time(); bad = 0; rng = np.random.default_rng(3)
def rep(name, good, planted=False):
    global bad
    r = bool(good) != planted; bad += (not r); print(('ok    ' if r else 'WRONG ')+('[planted] ' if planted else '')+name, flush=True)
# ---- D1 lattice of side 4: classes, faces in two cells, sum G_c = S_4 + S_3, independent plaquettes
L = 4; sites = list(itertools.product(range(L), repeat=4)); sid = {s: k for k, s in enumerate(sites)}; E = np.eye(4, dtype=int)
def sh(s, *mus): t = np.array(s); [t.__iadd__(E[m]) for m in mus]; return tuple(t % L)
odd = lambda s: sum(x % 2 for x in s); lk = lambda s, m: 4*sid[s]+m; cl = np.array([max(odd(s), odd(sh(s, m))) for s in sites for m in range(4)])
pl = [(s, m, n) for s in sites for m in range(4) for n in range(m+1, 4)]; top = np.array([max(odd(s), odd(sh(s, m)), odd(sh(s, n)), odd(sh(s, m, n))) for s, m, n in pl])
D = np.zeros((len(pl), 4*L**4), np.int8)
for k, (s, m, n) in enumerate(pl): D[k, lk(s, m)] = 1; D[k, lk(sh(s, m), n)] = 1; D[k, lk(sh(s, n), m)] = -1; D[k, lk(s, n)] = -1
rk = lambda M: int(np.linalg.matrix_rank(M.astype(np.float32), tol=1e-2)); r2, rall = rk(D[top == 2]), rk(D); N = 16
rep('D1 class-2 plaquettes 24N = %d, independent %d = 21N-3; all plaquettes %d = 3(16N-1)' % ((top == 2).sum(), r2, rall), (top == 2).sum() == 24*N and r2 == 21*N-3 and rall == 3*(16*N-1))
cen = [s for s in sites if odd(s) == 4]; cube = lambda c: {tuple((np.array(c)+np.array(e)) % L) for e in itertools.product((-1, 0, 1), repeat=4)}
def corners(p): s, m, n = p; return {s, sh(s, m), sh(s, n), sh(s, m, n)}
inc = np.array([[corners(p) <= cube(c) for p in pl] for c in cen]); wG = (inc*(1.*(top == 4)+.5*(top == 3))).sum(0)
rep('D1 every S_4 plaquette in one cell, every S_3 plaquette in two: sum of G_c = S_4 + S_3', np.allclose(wG[top >= 3], 1) and set(inc.sum(0)[top == 2]) == {4})
# ---- D2 lattice Hessian (both classes free) for smooth random fields with max G_c = 0.22: lowest 2-stage constant, no per-cell argument used
def qm(p, q): return np.stack([p[..., 0]*q[..., 0]-(p[..., 1:]*q[..., 1:]).sum(-1), *(np.moveaxis(p[..., :1]*q[..., 1:]+q[..., :1]*p[..., 1:]+np.cross(p[..., 1:], q[..., 1:]), -1, 0))], -1)
cj = lambda q: q*np.array([1, -1, -1, -1.]); ex = lambda v: (lambda t: np.concatenate([np.cos(t), v*np.sinc(t/np.pi)], -1))(np.linalg.norm(v, axis=-1, keepdims=True))
def R(u): e = np.eye(3); return np.stack([qm(qm(u, np.r_[0, x]), cj(u))[1:] for x in e], 1)      # adjoint matrix
hat = lambda v: np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
free = np.where(cl >= 3)[0]; pos = -np.ones(len(cl), int); order = np.r_[np.where(cl == 4)[0], np.where(cl == 3)[0]]; pos[order] = range(len(order)); n4 = (cl == 4).sum()
def outward(l): s, m = sites[l//4], l % 4; return odd(s) == cl[l]                                 # oriented from the centre (end with more odd coordinates)
ACT = [k for k in range(len(pl)) if top[k] >= 3]
def lattice_hess(V):                     # quadratic form of S_4+S_3 along U_l -> e^{sX_l}U_l (links in lattice orientation; X_l at the start)
    n = len(order); H = np.zeros((3*n, 3*n)); I = np.eye(3)
    for k in ACT:
        s, m, nn = pl[k]; ls = [lk(s, m), lk(sh(s, m), nn), lk(sh(s, nn), m), lk(s, nn)]; a, b, c, d = V[ls]
        ab = qm(a, b); q = qm(qm(ab, cj(c)), cj(d)); g = qm(d, c)                                     # q = e^{X1} a e^{X2} b (e^{X3}c)^-1 (e^{X4}d)^-1 at s = 0
        # product e^{T1}e^{T2} q e^{-T3'}e^{-T4}, T1 = X1, T2 = Ad(a)X2, T3 = Ad(d)X3 placed left of q^-1, T4 = X4
        Ms = [I, R(a), R(d), I]; B = np.zeros((3, 3*n)); T = []
        for t, l in enumerate(ls):
            X = np.zeros((3, 3*n))
            if pos[l] >= 0: X[:, 3*pos[l]:3*pos[l]+3] = Ms[t]
            T.append(X)
        c0, v = q[0], hat(q[1:]); dl = T[0]+T[1]-T[2]-T[3]; idx = np.where(np.abs(np.vstack(T)).sum(0) > 0)[0]; t1, t2, t3, t4 = [x[:, idx] for x in T]; dl = dl[:, idx]
        # B = 2[T1 x T2 + T3 x T4 + (T1+T2) x (T4+T3)] ; v.(x x y) = -x^T hat(v) y
        F = lambda x, y: -x.T@v@y
        G_ = c0*dl.T@dl+2*(F(t1, t2)+F(t3, t4)+F(t1+t2, t4+t3)); H[np.ix_(idx, idx)] += (G_+G_.T)/2
    return H
def action(V):
    val = np.zeros(len(pl))
    for k, (s, m, n) in enumerate(pl): val[k] = 1-qm(qm(qm(V[lk(s, m)], V[lk(sh(s, m), n)]), cj(V[lk(sh(s, n), m)])), cj(V[lk(s, n)]))[0]
    return val
def horiz(V):                            # basis of horizontal vectors in lattice orientation: sum over spokes of a centre of the outward vector = 0
    n = len(order); C = []
    for s in sites:
        if odd(s) < 3: continue
        r = np.zeros((3, 3*n))
        for m in range(4):
            for l, out in ((lk(s, m), True), (lk(sh(s, *([m]*(L-1))), m), False)):
                if pos[l] < 0 or cl[l] != odd(s): continue
                r[:, 3*pos[l]:3*pos[l]+3] = np.eye(3) if out else -R(cj(V[l]))                    # inward link: U^-1 -> e^{X'}U^-1 , X' = -Ad(U^-1)X
        C.append(r)
    return np.vstack(C)
import scipy.linalg as sl
A0 = rng.normal(size=(4*L**4, 3)); 
def chk(kind):
    X = A0.copy()
    if kind == 'smooth':                 # a few low modes and one local spike
        x = np.array(sites); X = np.zeros((L**4, 4, 3))
        for _ in range(4): p = rng.integers(-1, 2, 4)*np.pi/2; X += np.cos(x@p+rng.random()*6.3)[:, None, None]*rng.normal(size=(4, 3))
        X = X.reshape(-1, 3); X[rng.integers(len(X), size=6)] += 2*rng.normal(size=(6, 3))
    lo, hi = 0., 1.
    for _ in range(14):
        m = (lo+hi)/2; g = inc@(action(ex(m*X))*(1.*(top == 4)+.5*(top == 3))); lo, hi = (m, hi) if g.max() < .22 else (lo, m)
    V = ex(lo*X); g = inc@(action(V)*(1.*(top == 4)+.5*(top == 3))); H = lattice_hess(V)
    # finite-difference test of the lattice Hessian
    z = rng.normal(size=H.shape[0]); f = lambda s: (lambda W: action(np.array(W))[top >= 3].sum())([qm(ex(s*z[3*pos[l]:3*pos[l]+3]), V[l]) if pos[l] >= 0 else V[l] for l in range(len(V))]); e = 2e-3
    fd = (-f(2*e)+16*f(e)-30*f(0)+16*f(-e)-f(-2*e))/(12*e*e); dev = abs(fd-z@H@z)/abs(fd)
    C = horiz(V); B = sl.null_space(C); r4 = np.linalg.matrix_rank(C); HB = B.T@H@B; M = B[3*n4:].T@B[3*n4:]                # |Y|^2 on the horizontal space
    lam = 1/sl.eigh(M, HB, eigvals_only=True, subset_by_index=[M.shape[0]-1]*2)[0]; return g.max(), dev, lam, np.linalg.eigvalsh(HB)[0]
for kind in ('noise', 'smooth'):
    g, dev, lam, mn = chk(kind); rep('D2 %s field, max G_c %.4f: Hessian vs finite differences %.0e, lowest eigenvalue %.3f, constant on |Y|^2 = %.4f >= 2.06   (%.0f s)' % (kind, g, dev, mn, lam, time.time()-t0), dev < 1e-6 and mn > 0 and lam >= 2.06)
rep('D2 constant 4 at G_c = 0.22', lam >= 4, True)
# ---- D3 numbers of Theorem D
lz = lambda x: (lambda x: (2*(-x).exp()*x.bessel_i(arb(1))/x).log())(arb(x))
def leps(b, h, N, cb=0): b = Q(b); b0 = Q(81, 2)/h; m = 21*N-3; return -arb((b-b0)*h)+7*lz(24*b0/7)+20*lz(12*b0/5)+(m*lz(24*N*b/m)-(48*N+1)*lz(6*b))/N
def first(h, N, t):
    lo, hi = int(float((Q(81, 2)/h).p)/float((Q(81, 2)/h).q))+1, 10**5
    while hi-lo > 1: mid = (lo+hi)//2; lo, hi = (lo, mid) if leps(mid, h, N) < arb(t).log() else (mid, hi)
    return hi
for h, a, b in ((Q(22, 100), 889, 936), (Q(1, 2), 391, 412), (Q(1), 196, 206)):
    x, y = first(h, 256, '0.004'), first(h, 256, '1e-6'); rep('D3 h = %s: first b for 0.004: %d, for 1e-6: %d (printed %d, %d)' % (h, x, y, a, b), (x, y) == (a, b))
rep('D3 b = 860 at h = 0.22', leps(860, Q(22, 100), 256) < arb('0.004').log(), True)
W = 72*math.log(6)-31.5*math.log(8/7)-10.5*math.log(24/7)-30*math.log(12/5); print('  window %.3f = %.3f + %.3f + %.3f' % (W, 10.5*math.log(7/4), 30*math.log(2.5), 31.5*math.log(5.25)))
x = 41.
while math.exp(-x+40.5+40.5*math.log(x/40.5)) > .004: x += .001
print('  without the window: exp(-bh+40.5+40.5 log(bh/40.5)) = 0.004 at b h = %.2f; value at 63: %.4f' % (x, math.exp(-63+40.5+40.5*math.log(63/40.5))))
y = 41.
while math.exp(-y+40.5+40.5*math.log(y/40.5)+W) > .004: y += .001
print('  with it at b h = %.2f, that is b = %.1f for h = 0.22; h = 0.4: %.0f' % (y, y/.22, first(Q(2, 5), 256, '0.004')))
print('  b (derivative of -log of the bound): decreasing in b once h > %.4f/b' % float((48+1/256)*1.5))
print('RESULT', 'OK' if not bad else 'PROBLEMS %d' % bad, '%.0f s' % (time.time()-t0))
