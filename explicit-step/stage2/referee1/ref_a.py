# Referee 1 of STAGE2.md, program A (written from the statements, not from the lane's code).
# A1 Hessian; A2 own ball-arithmetic bound for Phi_d(h); A3 adversarial search; A4 tails of stage 1; planted wrong constants.
import itertools, math, sys, time
import numpy as np
from scipy.optimize import minimize, root
from flint import arb, ctx, fmpq
ctx.prec = 128; np.seterr(all='ignore'); rng = np.random.default_rng(20261222); t0 = time.time(); bad = 0
def rep(name, good, planted=False):
    global bad
    r = bool(good) != planted; bad += (not r)
    print(('ok    ' if r else 'WRONG ') + ('[planted] ' if planted else '') + name, flush=True)
def cells(d): return [(i, j) for i in range(2*d) for j in range(i+1, 2*d) if j != i+1 or i % 2]
def qm(p, q): return np.r_[p[0]*q[0]-p[1:]@q[1:], p[0]*q[1:]+q[0]*p[1:]+np.cross(p[1:], q[1:])]
def ex(v): t = np.linalg.norm(v); return np.r_[math.cos(t), v*np.sinc(t/math.pi)]
cj = lambda q: q*np.array([1, -1, -1, -1])
# ---- A1
w = 0
for _ in range(20):
    d = int(rng.integers(2, 5)); Y = rng.normal(size=(2*d, 3)); f = lambda s: 0
    qs = [ex(rng.normal(size=3)*2) for _ in cells(d)]
    S = lambda s: sum(1-qm(qm(ex(s*Y[i]), q), cj(ex(s*Y[j])))[0] for q, (i, j) in zip(qs, cells(d)))
    e = 1e-3; fd = (-S(2*e)+16*S(e)-30*S(0)+16*S(-e)-S(-2*e))/(12*e*e)
    ex_ = sum(q[0]*((Y[i]-Y[j])**2).sum()+2*q[1:]@np.cross(Y[i], Y[j]) for q, (i, j) in zip(qs, cells(d)))
    w = max(w, abs(fd-ex_)/(1+abs(ex_)))
rep('A1 Hessian formula, largest relative deviation %.1e' % w, w < 1e-6)
# ---- A2  Phi: enumerate ALL choices of plaquettes (no use of transitivity), reduce by a canonical form of the linear part
def canon(l, d): return tuple(sorted(tuple(sorted((l[2*k], l[2*k+1]))) for k in range(d)))
def linear_parts(d, h):
    k = math.ceil(h/2) if h > 0 else 1; r = h-2*(k-1); E = cells(d); out = {}
    for full in itertools.combinations(range(len(E)), k-1):
        for e in range(len(E)):
            if e in full: continue
            l = [fmpq(0)]*(2*d)
            for f in full:
                for i in E[f]: l[i] += 2
            for i in E[e]: l[i] += r
            key = tuple(sorted(tuple(sorted((str(l[2*a]), str(l[2*a+1])))) for a in range(d)))
            out.setdefault(key, l)
    return list(out.values())
def value(x, l, d, h):
    X = x[::2]+x[1::2]; T = x.sum(); return 2*np.sqrt(x[::2]*x[1::2]).sum()+l@x+2*math.sqrt(h*max(T*T-(X*X).sum(), 0))
def bound(d, hq):                      # sup over simplex of a concave 1-homogeneous function <= max gradient entry at any point
    h = float(hq.p)/float(hq.q); best = None; num = -9; cnt = 0
    for l in linear_parts(d, hq if True else 0):
        lf = np.array([float(c.p)/float(c.q) for c in l]); cnt += 1; z = lf-lf.max()
        def F(z):
            x = np.exp(z-np.log(np.exp(z).sum())); X = np.repeat(x[::2]+x[1::2], 2); R = math.sqrt(1-(X[::2]**2).sum())
            g = np.sqrt(x[np.arange(2*d) ^ 1]/x)+lf+2*math.sqrt(h)*(1-X)/R; v = g@x
            return -v, -(g*x-v*x)
        spread = lambda z: (lambda x: (np.sqrt(x[np.arange(2*d) ^ 1]/x)+lf+2*math.sqrt(h)*(1-np.repeat(x[::2]+x[1::2], 2))/math.sqrt(1-((x[::2]+x[1::2])**2).sum())).max())(np.exp(z-np.log(np.exp(z).sum())))
        cand = []
        for a in (1., .5, .25, .1):    # several starts; any point gives a valid bound, keep the best one
            y = a*(lf-lf.max())
            for _ in range(4): y = minimize(F, y, jac=True, method='BFGS', options=dict(gtol=1e-13, maxiter=2000)).x
            cand.append(y)
        z = min(cand, key=spread)
        def eqs(u):                    # stationarity: all gradient entries equal u[-1]; last log-weight fixed
            y = np.clip(np.r_[u[:-1], 0.], -40, 40); x = np.exp(y-np.log(np.exp(y).sum())); X = np.repeat(x[::2]+x[1::2], 2)
            return np.sqrt(x[np.arange(2*d) ^ 1]/x)+lf+2*math.sqrt(h)*(1-X)/math.sqrt(max(1-(X[::2]**2).sum(), 1e-30))-u[-1]
        for y in list(cand):
            r = root(eqs, np.r_[y[:-1]-y[-1], spread(y)], tol=1e-14).x; y2 = np.r_[r[:-1], 0.]
            if np.all(np.isfinite(y2)) and np.abs(y2).max() < 40 and spread(y2) < spread(z): z = y2
        x = np.exp(z-np.log(np.exp(z).sum())); num = max(num, value(x, lf, d, h))
        xq = [fmpq(int(c*2**50)+1, 2**50) for c in x]; X = [xq[2*k]+xq[2*k+1] for k in range(d)]; T = sum(X, fmpq(0))
        R = arb(T*T-sum((c*c for c in X), fmpq(0))).sqrt()
        for i in range(2*d):
            g = arb(xq[i ^ 1]/xq[i]).sqrt()+arb(l[i])+2*arb(hq).sqrt()*arb(T-X[i//2])/R
            best = g if best is None else arb.max(best, g)
    return 2*d-1-best, 2*d-1-num, cnt
math_ceil = math.ceil
def _ceil(x): return math_ceil(float(x.p)/float(x.q)) if isinstance(x, fmpq) else math_ceil(x)
math.ceil = _ceil
Q = fmpq; T = [(4, Q(1), '3.87', 4.068), (4, Q(3, 2), '3.20', 3.479), (4, Q(2), '2.55', 2.764), (4, Q(5, 2), '2.05', 2.261), (4, Q(3), '1.54', 1.807), (4, Q(7, 2), '1.02', 1.324),
     (4, Q(4), '0.48', .838), (4, Q(17, 4), '0.15', None), (3, Q(1, 4), '3.09', None), (3, Q(1, 2), '2.64', 2.691), (3, Q(3, 4), '2.25', None), (3, Q(1), '1.90', 2.068),
     (3, Q(3, 2), '1.22', 1.488), (3, Q(2), '0.56', .764), (3, Q(5, 2), '0.06', .263), (2, Q(1, 4), '1.16', 1.179), (2, Q(1, 2), '0.71', .782), (2, Q(3, 4), '0.33', .459), (2, Q(9, 10), '0.10', None)]
# ---- A3 search: alternate (lowest horizontal eigenvector) and (optimal plaquettes for fixed Y, sum s = h)
def best_s(P, C, h, wt=None):          # maximise sum w[(1-cos t)P + sin t C] with sum w(1-cos t) = h ; cot t = (lam-P)/C
    wt = np.ones(len(P)) if wt is None else wt; C = np.maximum(C, 1e-13); lo, hi = P.min()-1e4, P.max()+1e4
    th = lambda lam: np.arctan2(C, lam-P)
    for _ in range(90):
        mid = (lo+hi)/2
        if (wt*(1-np.cos(th(mid)))).sum() > h: lo = mid
        else: hi = mid
    return th(hi)
def search(d, h, starts, its=250):
    E = np.array(cells(d)); n = 2*d; J = np.linalg.qr(np.c_[np.ones(n), np.eye(n)[:, 1:]])[0][:, 1:]; B = np.kron(J, np.eye(3)); best = (9, None)
    for st in range(starts):
        Y = rng.normal(size=(n, 3)); 
        if st % 3 == 1: Y = np.outer(rng.normal(size=n), [0, 0, 1.])+1e-3*Y
        if st % 3 == 2: Y[rng.permutation(n)[:n-3]] *= .1
        if st % 6 == 5: Y = .15*rng.normal(size=(n, 3)); Y[0] += [0, 0, 2]; Y[2] += [0, 0, -1]; Y[4 if d > 2 else 3] += [0, 0, -1]
        Y -= Y.mean(0); old = 9
        for it in range(its):
            D = Y[E[:, 0]]-Y[E[:, 1]]; X = np.cross(Y[E[:, 0]], Y[E[:, 1]]); nx = np.linalg.norm(X, axis=1)
            th = best_s((D*D).sum(1), 2*nx, h); e = np.where(nx[:, None] > 1e-12, -X/np.maximum(nx, 1e-300)[:, None], rng.normal(size=(len(E), 3))*0+np.array([0, 0, 1.]))
            c = np.cos(th); v = np.sin(th)[:, None]*e; H = np.zeros((3*n, 3*n))
            for (i, j), cc, vv in zip(E, c, v):
                K = np.array([[0, vv[2], -vv[1]], [-vv[2], 0, vv[0]], [vv[1], -vv[0], 0]])   # v.(a x b) = a.K b
                I = cc*np.eye(3); si, sj = slice(3*i, 3*i+3), slice(3*j, 3*j+3)
                H[si, si] += I; H[sj, sj] += I; H[si, sj] += K-I; H[sj, si] += K.T-I
            lam, V = np.linalg.eigh(B.T@H@B); Y = (B@V[:, 0]).reshape(n, 3)
            if old-lam[0] < 1e-10: break
            old = lam[0]
        if lam[0] < best[0]: best = (lam[0], np.sort(1-c)[::-1][:4].round(3))
    return best
def search3(d, h, B, its=500, alpha=.15):         # vectorised alternation, started from random concentrated plaquettes
    E = np.array(cells(d)); I, Jj = E.T; n = 2*d; m = len(E); J = np.linalg.qr(np.c_[np.ones(n), np.eye(n)[:, 1:]])[0][:, 1:]; Bs = np.kron(J, np.eye(3))
    s = np.minimum(2, h*rng.dirichlet(np.ones(m)*alpha, size=B)); e = rng.normal(size=(B, m, 3)); e /= np.linalg.norm(e, axis=2, keepdims=True); th = np.arccos(1-s)
    D = np.zeros((m, n)); D[np.arange(m), I] = 1; D[np.arange(m), Jj] = -1; A = np.einsum('ea,eb->eab', D, D); K = np.zeros((m, n, n)); K[np.arange(m), I, Jj] = 1; K[np.arange(m), Jj, I] = -1
    eps = np.zeros((3, 3, 3)); eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1; eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1
    for _ in range(its):
        H = np.einsum('se,eab,xy->saxby', np.cos(th), A, np.eye(3), optimize=True)+np.einsum('sek,eab,kxy->saxby', np.sin(th)[..., None]*e, K, eps, optimize=True)
        lam, V = np.linalg.eigh(Bs.T@H.reshape(B, 3*n, 3*n)@Bs); Y = (V[:, :, 0]@Bs.T).reshape(B, n, 3)
        X = np.cross(Y[:, I], Y[:, Jj]); nx = np.linalg.norm(X, axis=2); P = ((Y[:, I]-Y[:, Jj])**2).sum(2); C = np.maximum(2*nx, 1e-13)
        lo = np.full(B, -1e3); hi = np.full(B, 1e3)
        for _ in range(60):
            mid = (lo+hi)/2; over = (1-np.cos(np.arctan2(C, mid[:, None]-P))).sum(1) > h; lo = np.where(over, mid, lo); hi = np.where(over, hi, mid)
        th = np.arctan2(C, hi[:, None]-P); e = -X/np.maximum(nx, 1e-300)[..., None]
    k = lam[:, 0].argmin(); return lam[k, 0], np.sort(1-np.cos(th[k]))[::-1][:4].round(3)
def search2(d, h, starts):              # quasi-Newton in Y; the inner maximum over the plaquettes is differentiated by the envelope theorem
    E = np.array(cells(d)); n = 2*d; I, Jj = E.T; best = 9
    par = np.array([[i, i+1] for i in range(0, n, 2)])
    def f(u):
        Z = u.reshape(n, 3); Z = Z-Z.mean(0); N = (Z*Z).sum(); D = Z[I]-Z[Jj]; X = np.cross(Z[I], Z[Jj]); nx = np.linalg.norm(X, axis=1)
        P = (D*D).sum(1); t = best_s(P, 2*nx, h); s = 1-np.cos(t); v = np.sin(t); val = (P*(1-s)).sum()-(2*nx*v).sum(); q = val/N
        e = X/np.maximum(nx, 1e-14)[:, None]; G = np.zeros((n, 3)); a = 2*(1-s)[:, None]*D; np.add.at(G, I, a); np.add.at(G, Jj, -a)
        w = (2*v)[:, None]; np.add.at(G, I, -w*np.cross(Z[Jj], e)); np.add.at(G, Jj, -w*np.cross(e, Z[I])); G = (G-2*q*Z)/N
        return q, (G-G.mean(0)).ravel()
    for st in range(starts):
        Y = rng.normal(size=(n, 3))*rng.choice([.03, .3, 1.], size=(n, 1))
        if st % 2: Y = np.outer(rng.normal(size=n)*rng.choice([.1, 1.], size=n), [0, 0, 1.])+.05*Y
        r = minimize(f, Y.ravel(), jac=True, method='L-BFGS-B', options=dict(maxiter=400)); best = min(best, r.fun)
    return best
print('  d  h      own certified  max Phi (numerical)  search   printed(bound, search)')
found = {}; cert = {}
for d, h, p, s in T:
    lo, nu, cnt = bound(d, h); hf = float(h.p)/float(h.q); f3, sh = search3(d, hf, 60 if d == 4 else 40, 150); fs = (search(d, hf, 6)[0], search2(d, hf, 15), f3); found[d, hf] = f = min(fs); cert[d, hf] = lo
    good = lo > arb(p) and f > nu-1e-9; off = [] if d == 4 and h == 1 else off; off += [(d, str(h), s, round(float(f), 4))] if s and abs(f-s) > 2e-3 else []
    rep('A2/3 d=%d h=%-5s %s  %.5f  %.4f   (%s, %s) cases %d largest s %s' % (d, h, lo.str(6, radius=False), nu, f, p, s, cnt, sh), good)
print('  printed search values not reproduced (d, h, printed, lowest of three methods here):', off)
rep('Lambda_4(4) >= 0.84', found[4, 4.0] >= .84, True); rep('Lambda_4(2) >= 2.77', found[4, 2.0] >= 2.77, True)
rep('Lambda_3(1) >= 2.10', found[3, 1.0] >= 2.10, True); rep('Lambda_2(1/2) >= 0.80', found[2, .5] >= .80, True)
rep('certificate also accepts Lambda_4(5) > 0', bound(4, Q(5))[0] > 0, True)
print('  sharp values: 5-sqrt5 = %.6f, 4-sqrt10 = %.6f; found %.6f, %.6f' % (5-5**.5, 4-10**.5, found[4, 2.0], found[4, 4.0]))
lam1 = lambda d, h: 2*d-1-h-math.sqrt(1+h*h)-math.sqrt(8*h/3)
print('  STEP.md bound minus Lambda_d at small h:', [(d, h, round(float(lam1(d, h)-bound(d, Q(int(h*1e4), 10000))[1]), 5)) for d in (4, 3, 2) for h in (.001, .01, .02, .1)])
# ---- A4 tails (Theorem 3 of STEP.md, zeta by ball arithmetic)
def zeta(x): x = arb(x); return 2*(-x).exp()*x.bessel_i(arb(1))/x
def tail(d, h, m, b):
    n = 2*d-1; E = 2*d*(d-1); b0 = Q(3*n, 2)/h; return (-(arb((b-b0)*h)-arb(b*m))).exp()*(zeta(b0*E/n)/zeta(b*(2*d-2)))**n
def first(d, h, m, tgt='0.004'):
    b = 1
    while not (b*(h-m) > Q(3*(2*d-1), 2) and tail(d, h, m, Q(b)) < arb(tgt)): b += 1
    return b, tail(d, h, m, Q(b)).str(2, radius=False)
print('  tails d=4 (m = 1/2, 3/4, 1, 3/2):', {str(h): [first(4, h, m) for m in (Q(1, 2), Q(3, 4), Q(1), Q(3, 2))] for h in (Q(4), Q(3), Q(2))})
print('  d=3, S<=2, m = 1/8, 1/4, 1/2:', [first(3, Q(2), m) for m in (Q(1, 8), Q(1, 4), Q(1, 2))], ' d=2, S<=3/4, m = 1/16, 1/8:', [first(2, Q(3, 4), m) for m in (Q(1, 16), Q(1, 8))])
rep('b = 10 for walls <= 3/4 and S <= 4', tail(4, Q(4), Q(3, 4), Q(10)) < arb('0.004'), True)
print('RESULT', 'OK' if not bad else 'PROBLEMS %d' % bad, '%.0f s' % (time.time()-t0))
