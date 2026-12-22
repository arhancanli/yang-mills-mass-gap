# Floating-point checks for STAGE2.md, written on lattice coordinates (not on the index scheme of coupling_certificate.py).
import numpy as np, itertools, json, os, sys, time
rng = np.random.default_rng(11); t0 = time.time(); here = os.path.dirname(os.path.abspath(sys.argv[0]))
def mul(a, b): return np.concatenate([a[..., :1]*b[..., :1]-(a[..., 1:]*b[..., 1:]).sum(-1, keepdims=True), a[..., :1]*b[..., 1:]+b[..., :1]*a[..., 1:]+np.cross(a[..., 1:], b[..., 1:])], -1)
cj = lambda a: a*np.array([1, -1, -1, -1.])
def ex(y):
    t = np.linalg.norm(y)+1e-300; return np.concatenate([[np.cos(t)], np.sin(t)/t*y])
def rq(s): return ex(s*rng.normal(size=3))
# ---- closed cell [0,2]^4, centre c = (1,1,1,1); oriented links (x, x') as pairs of points
pts = list(itertools.product(range(3), repeat=4)); odd = lambda x: sum(v == 1 for v in x)
def step(x, m, s): return x[:m]+(x[m]+s,)+x[m+1:]
def links_from(x): return [step(x, m, s) for m in range(4) if x[m] == 1 for s in (-1, 1)]   # towards fewer odd coordinates
Lk = [(x, z) for x in pts for z in links_from(x)]
def plaq(k):    # plaquettes with top corner of class k: centre x, two spokes to z1, z2 (different directions), far corner z
    out = []
    for x in pts:
        if odd(x) != k: continue
        S = links_from(x)
        for a, b in itertools.combinations(S, 2):
            ma = [m for m in range(4) if a[m] != x[m]][0]; mb = [m for m in range(4) if b[m] != x[m]][0]
            if ma != mb: out.append((x, a, b, step(a, mb, b[mb]-x[mb])))
    return out
P4, P3 = plaq(4), plaq(3)
def act(u): return sum(1-hol(u, p)[0] for p in P4)+.5*sum(1-hol(u, p)[0] for p in P3)
def hol(u, p): x, a, b, z = p; return mul(mul(u[x, a], u[a, z]), cj(mul(u[x, b], u[b, z])))
print('closed cell: links of class 4, 3, 2: ', [sum(odd(x) == k for x, z in Lk) for k in (4, 3, 2)], ' plaquettes S4, S3 (faces):', len(P4), len(P3))
fac = [x for x in pts if odd(x) == 3]; cen = (1,)*4
var = {(cen, f): i for i, f in enumerate(fac)}; k = 8
for f in fac:
    for z in links_from(f): var[f, z] = k; k += 1
def form(u):    # 168 x 168 matrix of G_c'' ; tangent vectors of face links are rotated into the frame of the centre
    M = np.zeros((168, 168)); ad = {f: u[cen, f] for f in fac}
    eps = np.zeros((3, 3, 3))
    for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)): eps[a, b, c] = 1; eps[a, c, b] = -1
    def add(i, j, W): M[3*i:3*i+3, 3*j:3*j+3] += W/2; M[3*j:3*j+3, 3*i:3*i+3] += W.T/2
    def cross(i, j, v, w): add(i, j, w*2*np.einsum('a,abc->bc', v, eps))          # 2 v.(z_i x z_j)
    for x, a, b, z in P4:
        q = hol(u, (x, a, b, z)); y, yp, Y, Yp = var[x, a], var[x, b], var[a, z], var[b, z]; D = {y: 1, Y: 1, yp: -1, Yp: -1}
        for i in D:
            for j in D: M[3*i:3*i+3, 3*j:3*j+3] += q[0]*D[i]*D[j]*np.eye(3)
        v = q[1:]
        for i, j, s in ((y, Y, 1), (y, Yp, 1), (yp, Y, -1), (yp, Yp, -1), (y, yp, 1), (Y, Yp, 1)): cross(i, j, s*v, 1)
    for x, a, b, z in P3:
        q = hol(u, (x, a, b, z)); g = ad[x]; q = mul(mul(g, q), cj(g)); i, j = var[x, a], var[x, b]
        for p, r, s in ((i, i, 1), (j, j, 1), (i, j, -1), (j, i, -1)): M[3*p:3*p+3, 3*r:3*r+3] += .5*s*q[0]*np.eye(3)
        cross(i, j, q[1:], .5)
    return M
def rand_cfg(s): return {l: rq(s) for l in Lk}
err = 0
for tr in range(6):
    u = rand_cfg(1.5); z = rng.normal(size=(56, 3)); e = 1e-3
    def mv(t):
        w = dict(u)
        for l, i in var.items():
            if i < 8: w[l] = mul(ex(t*z[i]), u[l])
            else:
                g = u[cen, l[0]]; h = mul(mul(cj(g), np.r_[0, z[i]]), g)[1:]; w[l] = mul(ex(t*h), u[l])
        return act(w)
    d2 = (-mv(2*e)+16*mv(e)-30*mv(0)+16*mv(-e)-mv(-2*e))/(12*e*e); zz = z.ravel(); err = max(err, abs(d2-zz@form(u)@zz)/abs(d2))
print("1. G_c'' formula against finite differences, 6 random fields: relative error %.1e" % err)
C = [];
for t in range(3):
    r = np.zeros(168); r[[3*i+t for i in range(8)]] = 1; C.append(r)
    for f in fac:
        r = np.zeros(168); r[[3*var[f, z]+t for z in links_from(f)]] = 1; C.append(r)
C = np.array(C); Hy = np.linalg.svd(C[::9][:, :24])[2][3:]; CY = np.delete(C, [0, 9, 18], 0)[:, 24:]; HY = np.linalg.svd(CY)[2][24:]
def kap(u):
    M = form(u); a = Hy@M[:24, :24]@Hy.T; b = Hy@M[:24, 24:]@HY.T; d = HY@M[24:, 24:]@HY.T
    return 2*np.linalg.eigvalsh(d-b.T@np.linalg.solve(a, b))[0], np.linalg.eigvalsh(a)[0]
cert = {.1: 2.89, .22: 2.06, .5: .19}; worst = {h: 9 for h in cert}
def at_level(gen, h):       # scale the angles of all links of a field until G_c = h
    lo, hi = 0., 1.
    for _ in range(40):
        t = (lo+hi)/2
        if act({l: ex(t*gen[l]) for l in Lk}) < h: lo = t
        else: hi = t
    return {l: ex(lo*gen[l]) for l in Lk}
for h in cert:
    for tr in range(14):
        w = rng.random(len(Lk))**rng.choice([.2, 3, 30]); 
        if tr % 2: w = np.array([(l in var)*1. for l in Lk])*w
        if tr % 7 == 3: w = np.zeros(len(Lk)); w[rng.integers(8, 56)] = 1   # one link carries everything
        gen = {l: w[i]*rng.normal(size=3)*3 for i, l in enumerate(Lk)}; worst[h] = min(worst[h], kap(at_level(gen, h))[0])
print('2. real lattice fields at G_c = h, smallest stage-2 constant found:', {h: round(float(v), 3) for h, v in worst.items()}, ' certified lower bounds:', cert, ' OK' if all(worst[h] > cert[h] for h in cert) else ' VIOLATED')
print('   planted bound 3.9 at h = 0.1:', 'violated, as it must be' if worst[.1] < 3.9 else 'NOT REFUSED', ' (%.0f s)' % (time.time()-t0), flush=True)
# ---- 3. thermal lattice 4^4
L = 4; R = 6; par = np.indices((L,)*4).sum(0) % 2; idx = np.indices((L,)*4) % 2
sh = lambda X, d, a: np.roll(X, -d, axis=a+1)
def staple(U, m):
    A = 0
    for n in range(4):
        if n == m: continue
        A = A+mul(mul(sh(U[n], 1, m), cj(sh(U[m], 1, n))), cj(U[n])); dn = sh(U[n], -1, n); A = A+mul(mul(cj(sh(dn, 1, m)), cj(sh(U[m], -1, n))), dn)
    return A
def vmf(kp):
    out = np.zeros_like(kp); todo = np.ones(kp.shape, bool)
    while todo.any():
        n = todo.sum(); r = 1-rng.random((3, n)); x = -(np.log(r[0])+np.cos(2*np.pi*r[1])**2*np.log(r[2]))/kp[todo]
        acc = (rng.random(n)**2 <= 1-x/2) & (x <= 2); q = np.flatnonzero(todo)[acc]; out.flat[q] = 1-x[acc]; todo.flat[q] = False
    return out
def sweep(U, b, heat=True, mask=None):
    for m in range(4):
        for p in (0, 1):
            A = staple(U, m); kk = np.linalg.norm(A, axis=-1)
            if heat:
                t = vmf(b*kk); n = rng.normal(size=kk.shape+(3,)); n /= np.linalg.norm(n, axis=-1, keepdims=True)
                h = np.concatenate([t[..., None], np.sqrt(np.maximum(1-t*t, 0))[..., None]*n], -1)
            else: h = np.zeros(kk.shape+(4,)); h[..., 0] = 1
            new = mul(h, cj(A)/kk[..., None]); sel = (par == p)[None] if mask is None else (par == p)[None] & mask[m][None]
            U[m] = np.where(sel[..., None], new, U[m])
def cells(U):       # S4(c) and G_c
    T = np.zeros((2, R)+(L,)*4)
    for m in range(4):
        for n in range(m):
            e = 1-mul(mul(U[m], sh(U[n], 1, m)), mul(cj(sh(U[m], 1, n)), cj(U[n])))[..., 0]
            e = sum(sh(sh(e, -a, m), -c, n) for a in (0, 1) for c in (0, 1))      # the 4 plaquettes around x in the plane (m, n)
            T[0] += e; T[1] += e
            for r in range(4):
                if r not in (m, n): T[1] += .5*(sh(e, 1, r)+sh(e, -1, r))
    return T[:, :, 1::2, 1::2, 1::2, 1::2].reshape(2, -1)
spoke = [np.all([idx[n] == 1 for n in range(4) if n != m], axis=0) for m in range(4)]
print('3. heat bath on 4^4, 960 cells per b, cold start (evidence only)')
for b, mode in ((11, 'A'), (13, 'A'), (15, 'A'), (17, 'A'), (40, 'B'), (60, 'B'), (100, 'B'), (250, 'B')):
    U = np.zeros((4, R)+(L,)*4+(4,)); U[..., 0] = 1; G, ms = [], []
    for t in range(140):
        sweep(U, b)
        if t >= 60 and t % 8 == 0:
            G.append(cells(U))
            if mode == 'A':
                V = U.copy()
                for _ in range(50): sweep(V, b, heat=False, mask=spoke)
                ms.append(cells(V)[0])
    G = np.concatenate(G, 1)
    if mode == 'A': m = np.concatenate(ms); print('   b=%3d  P(m(W) > 1/2, 3/4, 1, 3/2) = %.4f %.4f %.4f %.4f   P(S_4 >= 4) = %.4f' % ((b,)+tuple((m > x).mean() for x in (.5, .75, 1, 1.5))+((G[0] >= 4).mean(),)), flush=True)
    else: print('   b=%3d  mean G_c %.4f (40.5/b = %.4f), max %.3f   P(G_c > 0.22, 1/2, 1) = %.4f %.4f %.4f' % ((b, G[1].mean(), 40.5/b, G[1].max())+tuple((G[1] > x).mean() for x in (.22, .5, 1))), flush=True)
print('time %.0f s' % (time.time()-t0))
