# Referee 1 of STAGE2.md, program B: Lemma B (exact integer arithmetic), search for the joint form, literal coupling lemma, Lemma C1.
import itertools, json, math, os, sys, time
import numpy as np
from scipy.optimize import minimize
from flint import arb, ctx, fmpq, fmpz
ctx.prec = 128; rng = np.random.default_rng(7); t0 = time.time(); bad = 0; Q = fmpq
def rep(name, good, planted=False):
    global bad
    r = bool(good) != planted; bad += (not r); print(('ok    ' if r else 'WRONG ')+('[planted] ' if planted else '')+name, flush=True)
opp = lambda i: i ^ 1
var = {('y', i): i for i in range(8)}
for i in range(8):
    for j in range(8):
        if j not in (i, opp(i)): var['Y', i, j] = len(var)
N = len(var); inv = {v: k for k, v in var.items()}
p4 = [(i, j) for i in range(8) for j in range(i+1, 8) if j != opp(i)]
p3 = [(i, j, k) for i in range(8) for j in range(8) for k in range(j+1, 8) if i not in (j, k, opp(j), opp(k)) and k != opp(j)]
# each plaquette: weight, local variables, A (scalar form), K (v.B = sum K_ab v.(z_a x z_b)), derived by hand: B = 2[a x b + b' x a' + (a+b) x (a'+b')]
def pl4(i, j):
    ix = [var['y', i], var['Y', i, j], var['y', j], var['Y', j, i]]; e = np.array([1, 1, -1, -1]); K = np.zeros((4, 4), int)
    for a, b in ((0, 1), (3, 2), (0, 2), (0, 3), (1, 2), (1, 3)): K[a, b] += 1; K[b, a] -= 1
    return 1, ix, np.outer(e, e), K
def pl3(i, j, k): return .5, [var['Y', i, j], var['Y', i, k]], np.array([[1, -1], [-1, 1]]), np.array([[0, 1], [-1, 0]])
P = [pl4(*t) for t in p4]+[pl3(*t) for t in p3]; W = np.array([p[0] for p in P]); print('  plaquettes', len(p4), len(p3), 'variables', N)
# ---- B1 finite differences for the closed cell: independent U_i, A_ij, W; geodesics U -> e^{sy}U, A -> e^{sY}A
def qm(p, q): return np.r_[p[0]*q[0]-p[1:]@q[1:], p[0]*q[1:]+q[0]*p[1:]+np.cross(p[1:], q[1:])]
def ex(v): t = np.linalg.norm(v); return np.r_[math.cos(t), v*np.sinc(t/math.pi)]
cj = lambda q: q*np.array([1, -1, -1, -1]); ru = lambda: (lambda q: q/np.linalg.norm(q))(rng.normal(size=4))
rot = lambda u, x: qm(qm(u, np.r_[0, x]), cj(u))[1:]
def joint(vals, z): return sum(w*(q[0]*np.einsum('ab,ax,bx', A, z[ix], z[ix])+np.einsum('ab,x,abx', K, q[1:], np.cross(z[ix][:, None], z[ix][None]))) for (w, ix, A, K), q in zip(P, vals))
dev = 0
for _ in range(3):
    U = [ru() for _ in range(8)]; Aq = {k: ru() for k in var if k[0] == 'Y'}; Wq = {t: ru() for t in p3}; y = rng.normal(size=(8, 3)); Yq = {k: rng.normal(size=3) for k in Aq}
    def G(s, parts=False):
        u = [qm(ex(s*y[i]), U[i]) for i in range(8)]; a = {k: qm(ex(s*Yq[k]), Aq[k]) for k in Aq}; r4 = [qm(qm(u[i], a['Y', i, j]), cj(qm(u[j], a['Y', j, i]))) for i, j in p4]
        r3 = [qm(qm(a['Y', i, j], Wq[i, j, k]), cj(a['Y', i, k])) for i, j, k in p3]
        return (r4, r3) if parts else sum(1-q[0] for q in r4)+.5*sum(1-q[0] for q in r3)
    e = 1e-3; fd = (-G(2*e)+16*G(e)-30*G(0)+16*G(-e)-G(-2*e))/(12*e*e); r4, r3 = G(0, True); z = np.zeros((N, 3)); z[:8] = y
    for k in Aq: z[var[k]] = rot(U[k[1]], Yq[k])                                   # rotated to the frame of the centre
    r3 = [np.r_[q[0], rot(U[t[0]], q[1:])] for q, t in zip(r3, p3)]; dev = max(dev, abs(fd-joint(r4+r3, z))/abs(fd))
rep('B1 joint second derivative against finite differences %.1e' % dev, dev < 1e-6)
# ---- B2 the matrices of lmi_solution.json, exact: integer Bareiss elimination, all leading minors > 0
gens = []
for a in range(3):
    p = list(range(8)); p[2*a], p[2*a+2], p[2*a+1], p[2*a+3] = p[2*a+2], p[2*a], p[2*a+3], p[2*a+1]; gens.append(p)
gens.append([1, 0, 2, 3, 4, 5, 6, 7]); act = [[var[('y', g[k[1]])] if k[0] == 'y' else var['Y', g[k[1]], g[k[2]]] for k in (inv[t] for t in range(N))] for g in gens]
orb = -np.ones((N, N), int); no = 0
for a in range(N):
    for b in range(a, N):
        if orb[a, b] >= 0: continue
        st = [(a, b)]; orb[a, b] = orb[b, a] = no
        while st:
            u, v = st.pop()
            for g in act:
                if orb[g[u], g[v]] < 0: orb[g[u], g[v]] = orb[g[v], g[u]] = no; st.append((g[u], g[v]))
        no += 1
sol = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lmi_solution.json')))['sol']; ONE = 2**24
def pd(M):                              # M: symmetric, Python integers
    A = [[fmpz(int(x)) for x in r] for r in M]; n = len(A); prev = fmpz(1)
    for k in range(n):
        if not A[k][k] > 0: return False
        for i in range(k+1, n):
            Aki = A[k][i]
            for j in range(i, n): A[i][j] = (A[k][k]*A[i][j]-Aki*A[k][j])//prev
        prev = A[k][k]
    return True
perm4 = [0, 2, 1, 3]                    # their local order is y_i, y_j, Y_ij, Y_ji ; ours y_i, Y_ij, y_j, Y_ji
def lemmaB(key, h, kap, kapy, Kfac=4, blocks=True):
    s = sol[key]; M = np.array(s['m'], object)[orb]; T4, G4 = [np.array(s[k], object)[np.ix_(perm4, perm4)] for k in ('T4', 'G4')]; T3, G3 = [np.array(s[k], object) for k in ('T3', 'G3')]
    for X in (T4, G4, T3, G3): assert (X == X.T).all()
    if not pd(M): return 'M'
    den = 200*int(h.q); Z = -M*int(h.p)*200                                   # everything times 2^24 * den
    for w, ix, A, K in P:
        T = T4 if len(ix) == 4 else T3
        Z[np.ix_(ix, ix)] += (A.astype(object)*ONE-T)*(den if w == 1 else den//2)
    for a in range(N): c = (kapy if a < 8 else kap)*ONE*den; assert c.q == 1; Z[a, a] -= int(c.p)
    H = np.zeros((47, N), object); r = 0
    for grp in [list(range(8))]+[[var['Y', i, j] for j in range(8) if ('Y', i, j) in var] for i in range(8)]:
        for a, b in zip(grp, grp[1:]): H[r, a] = 1; H[r, b] = -1; r += 1
    if r != 47 or not pd(H.dot(Z).dot(H.T)): return 'sum'
    if blocks:
        for w, ix, A, K in P:
            q = len(ix); T, G = (T4, G4) if q == 4 else (T3, G3); Bk = np.zeros((q+N, q+N), object); Bk[:q, :q] = T; Bk[q:, q:] = 2*M
            jx = [q+t for t in ix]; Bk[np.ix_(jx, jx)] += T-2*ONE*A.astype(object); C = (Kfac*ONE//4)*K.astype(object)+G; Bk[np.ix_(range(q), jx)] = C; Bk[np.ix_(jx, range(q))] = C.T
            if not pd(Bk): return 'plaquette'
    return True
for key, h, tk in (('0.22', Q(22, 100), Q(206, 100)), ('0.5', Q(1, 2), Q(19, 100)), ('0.1', Q(1, 10), Q(289, 100))):
    r = lemmaB(key, h, tk/2, Q(1, 200)); rep('B2 Lemma B exact, G_c <= %s: kappa = %s, 1/200 : %s   (%.0f s)' % (h, tk/2, r, time.time()-t0), r is True)
rep('B2 kappa = 1.05 for 1.03 at h = 0.22', lemmaB('0.22', Q(22, 100), Q(105, 100), Q(1, 200), blocks=False) is True, True)
rep('B2 h = 0.23 for 0.22', lemmaB('0.22', Q(23, 100), Q(103, 100), Q(1, 200), blocks=False) is True, True)
rep('B2 cross term 5/4 too large (blocks only)', lemmaB('0.22', Q(22, 100), Q(103, 100), Q(1, 200), Kfac=5) is True, True)
# ---- B3 adversarial search: joint form over all plaquette values with G_c = h (Bianchi identities ignored)
eps = np.zeros((3, 3, 3)); eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1; eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1
def ortho(n): return np.linalg.qr(np.c_[np.ones(n), np.eye(n)[:, 1:]])[0][:, 1:]
By = np.zeros((N, 7)); By[:8] = ortho(8); BY = np.zeros((N, 40))
for i in range(8): BY[np.ix_([var[k] for k in var if k[0] == 'Y' and k[1] == i], range(5*i, 5*i+5))] = ortho(6)
Hb = np.kron(np.c_[By, BY], np.eye(3)); ny = 21
def full(c, v, use):                    # projected Hessian from plaquettes in the list use
    H = np.zeros((N, 3, N, 3))
    for t in use:
        w, ix, A, K = P[t]; a, b = np.meshgrid(ix, ix, indexing='ij'); H[a, :, b, :] += w*(c[t]*A[..., None, None]*np.eye(3)+K[..., None, None]*np.einsum('k,kxy->xy', v[t], eps))
    return Hb.T@H.reshape(3*N, 3*N)@Hb
def low(H):                             # min over y, then lowest eigenvalue in Y (|Y| = 1); returns value and full vector
    a, b, c = H[:ny, :ny], H[:ny, ny:], H[ny:, ny:]; X = np.linalg.solve(a, b); lam, V = np.linalg.eigh(c-b.T@X); Y = V[:, 0]; return lam[0], (Hb@np.r_[-X@Y, Y]).reshape(N, 3), np.linalg.eigvalsh(a)[0]
def forms(z, use):
    a = []; B = []
    for t in use: w, ix, A, K = P[t]; Z = z[ix]; a.append(np.einsum('ab,ax,bx', A, Z, Z)); B.append(np.einsum('ab,ax,by,kxy->k', K, Z, Z, eps, optimize=True))
    return np.array(a), np.array(B)
allp = range(len(P))
def jsearch(h, starts, its=60):
    best = 9
    for st in range(starts):
        s = np.minimum(1.9, h*rng.dirichlet(np.ones(120)*rng.choice([.03, .3, 3.]))/W); e = rng.normal(size=(120, 3)); e /= np.linalg.norm(e, axis=1)[:, None]; th = np.arccos(1-s); old = 9
        for _ in range(its):
            lam, z, m0 = low(full(np.cos(th), np.sin(th)[:, None]*e, allp))
            if old-lam < 1e-7: break
            old = lam; a, B = forms(z, allp); C = np.maximum(np.linalg.norm(B, axis=1), 1e-13); lo, hi = -1e3, 1e3
            for _ in range(70):
                mid = (lo+hi)/2
                if (W*(1-np.cos(np.arctan2(C, mid-a)))).sum() > h: lo = mid
                else: hi = mid
            th = np.arctan2(C, hi-a); e = -B/C[:, None]
        best = min(best, lam)
    return 2*best
js = {h: jsearch(h, k) for h, k in ((.1, 4), (.22, 6), (.25, 5), (.5, 5), (.8, 4), (1., 4), (1.1, 6))}
print('  B3 lowest 2 x eigenvalue found:', {h: round(float(x), 4) for h, x in js.items()}, ' lane: .1: 3.5250, .25: 3.1839, .5: 2.4238, .8: 1.3567, 1: 0.5649   (%.0f s)' % (time.time()-t0))
rep('B3 search stays above Lemma B', js[.1] > 2.89 and js[.22] > 2.06 and js[.5] > .19); rep('B3 constant 3.4 at h = 0.22', js[.22] > 3.4, True)
# ---- B4 the literal coupling lemma: Hess of m(W).  At the minimiser the vectors v_e of the plaquettes form a circulation on the graph (sum_j v_ij = 0),
#      and every small circulation occurs (walls are free).  Certificate of minimality: Lambda_4(h) > 0.
I0, J0 = np.array(p4).T; D = np.zeros((8, 24)); D[I0, range(24)] = 1; D[J0, range(24)] = -1
Nl = np.linalg.svd(D)[2][7:].T; use4 = range(24)                                  # 24 x 17 cycle space
def hessm(v):
    c = np.sqrt(1-(v*v).sum(1)); lam, z, m0 = low(full(c, v, use4)); a, B = forms(z, use4); return lam, B-a[:, None]*v/c[:, None], c, m0
def scale(p, h):
    v = Nl@p.reshape(17, 3); r = np.linalg.norm(v, axis=1).max(); lo, hi = 0, (1-1e-12)/r
    if (1-np.sqrt(1-(hi*v)**2 @ np.ones(3))).sum() < h: return None
    for _ in range(60):
        m = (lo+hi)/2; lo, hi = (m, hi) if (1-np.sqrt(np.maximum(0, 1-((m*v)**2).sum(1)))).sum() < h else (lo, m)
    return lo
def obj(p, h):
    al = scale(p, h)
    if al is None: return 5., np.zeros_like(p)
    v = al*(Nl@p.reshape(17, 3)); lam, g, c, _ = hessm(v); dS = v/c[:, None]; gp = (Nl.T@g).ravel(); sp = (Nl.T@dS).ravel(); return lam, al*gp-(gp@p)*al*sp/(sp@p)
cx = {}
for h, k in ((.0005, 3), (.005, 3), (.05, 3), (.2, 5), (.22, 3), (.25, 5), (.5, 5), (1., 4)):
    best = (9, None)
    for st in range(k):
        p0 = rng.normal(size=(17, 3))
        if st % 2 == 0:                 # start near one short cycle
            tri = np.zeros(24); a, b, c_ = 0, 2, 4
            for (i, j), sg in (((a, b), 1), ((b, c_), 1), ((a, c_), -1)): tri[p4.index((i, j))] = sg
            p0 = np.outer(Nl.T@tri, [0, 0, 1.])+.1*p0
        r = minimize(obj, p0.ravel(), args=(h,), jac=True, method='L-BFGS-B', options=dict(maxiter=120)); best = min(best, (r.fun, tuple(r.x)))
    cx['p', h] = np.array(best[1]); v = scale(np.array(best[1]), h)*(Nl@np.array(best[1]).reshape(17, 3)); lam, _, c, m0 = hessm(v); cx[h] = 2*lam
    print('  B4 m(W) = %.4f: 2 x lowest eigenvalue of Hess m(W) = %.4f; critical to %.0e; action %.4f; lowest y-eigenvalue %.2f; largest s %s   (%.0f s)' % (h, 2*lam, np.abs(D@v).max(), (1-c).sum(), m0, np.sort(1-c)[::-1][:5].round(3), time.time()-t0), flush=True)
print('  B4 loss / sqrt(m):', {h: round(-cx[h]/math.sqrt(h), 3) for h in (.0005, .005, .05)}, ' loss / m:', {h: round(-cx[h]/h, 2) for h in (.05, .2, .25, .5, 1.)})
rep('B4 eta_0 < 0.95 fails at m(W) = 0.25', cx[.25] < -.95); rep('B4 already below -1.2 at 0.25', cx[.25] < -1.2, True)
for nm, cyc in (('triangle', (0, 2, 4)), ('square', (0, 2, 1, 3))):              # explicit walls: one closed cycle of equal rotations about one axis
    f = np.zeros(24)
    for a, b in zip(cyc, cyc[1:]+cyc[:1]): f[p4.index((min(a, b), max(a, b)))] = 1 if a < b else -1
    out = []
    for m in (.1, .2, .25, .3, .5, 1.): s = m/len(cyc); out.append((m, round(float(2*hessm(np.outer(f, [0, 0, math.sqrt(s*(2-s))]))[0]), 4)))
    print('  B4 explicit %s of equal plaquettes: (m, 2 x lowest eigenvalue)' % nm, out)
# rigorous version: rational circulation v, rational horizontal (y, Y); Hess m(Y) <= joint second derivative at any y ; balls only for c = sqrt(1-|v|^2)
def certify(hs, h, tgt):
    p = cx['p', hs]; v = scale(p, hs)*(Nl@p.reshape(17, 3))*.9999; lam, z, _ = low(full(np.sqrt(1-(v*v).sum(1)), v, use4)); R = 2**30; vq = [[Q(int(round(x*R)), R) for x in r] for r in v]
    tree = [p4.index(tuple(sorted(e))) for e in ((0, 2), (0, 3), (0, 4), (0, 5), (0, 6), (0, 7), (1, 2))]     # solve the seven tree plaquettes from the others
    for node, t in ((1, tree[6]), (3, tree[1]), (4, tree[2]), (5, tree[3]), (6, tree[4]), (7, tree[5]), (2, tree[0])):
        for k in range(3):
            tot = sum((vq[e][k]*int(D[node, e]) for e in range(24) if e != t), Q(0)); vq[t][k] = -tot*int(D[node, t])
    circ = all(sum((vq[e][k]*int(D[n, e]) for e in range(24)), Q(0)) == 0 for n in range(8) for k in range(3))
    zq = [[Q(int(round(x*R)), R) for x in r] for r in z]
    for grp in [list(range(8))]+[[var[k] for k in var if k[0] == 'Y' and k[1] == i] for i in range(8)]:
        for k in range(3): m = sum((zq[g][k] for g in grp), Q(0))/len(grp); [zq[g].__setitem__(k, zq[g][k]-m) for g in grp]
    c = [arb(1-sum((x*x for x in r), Q(0))).sqrt() for r in vq]; act = sum((1-x for x in c), arb(0)); q = arb(0)
    for t in use4:
        w, ix, A, K = P[t]; Z = [zq[i] for i in ix]; n = len(ix)
        q += c[t]*arb(sum((int(A[a, b])*sum((Z[a][k]*Z[b][k] for k in range(3)), Q(0)) for a in range(n) for b in range(n)), Q(0)))
        q += arb(sum((int(K[a, b])*(vq[t][0]*(Z[a][1]*Z[b][2]-Z[a][2]*Z[b][1])+vq[t][1]*(Z[a][2]*Z[b][0]-Z[a][0]*Z[b][2])+vq[t][2]*(Z[a][0]*Z[b][1]-Z[a][1]*Z[b][0])) for a in range(n) for b in range(n)), Q(0)))
    r = 2*q/arb(sum((x*x for row in zq[8:] for x in row), Q(0))); return circ and act < arb(h) and r < arb(tgt), act.str(6, radius=False), r.str(6, radius=False)
r = certify(.25, Q(1, 4), '-1.04'); rep('B4 CERTIFIED: a wall with m(W) < 1/4 and 2 x Hess m < -1.04: %s' % (r,), r[0])
rep('B4 the same wall with -1.06', certify(.25, Q(1, 4), '-1.06')[0], True)
# ---- C1 constants of Lemma C1, own adaptive ball arithmetic
nu3 = lambda m, r: 5-m-(1+m*m).sqrt()-arb(3).sqrt()*r          # r = sqrt(m)
def allpos(f, lo, hi, depth=0):          # f(ball) > 0 on [lo,hi], bisection
    if f(arb((lo+hi)/2, (hi-lo)/2*1.0000001+1e-15)) > 0: return True
    if depth > 16: return False
    m = (lo+hi)/2; return allpos(f, lo, m, depth+1) and allpos(f, m, hi, depth+1)
S = arb(Q(44, 100)); c1 = lambda c: allpos(lambda r: arb(c)*nu3(r*r, r)-4*(1-r*r/S), 0., math.sqrt(.44))
rep('C1 sigma_f <= 1.03 S_3/2', c1('1.03')); rep('C1 the same with 1.02', c1('1.02'), True)
sg = arb('1.03')*Q(22, 100); mz = (1-sg/6).sqrt(); fc = 2/(1+mz); th = fc*sg; rho2 = 1-th/4
def pathc(lam):
    def f(r):
        mu = r*r; one = 1-mu; tau = 4*fc*one/nu3(mu*S, r*S.sqrt()); return arb(lam)*(arb(lam)-arb.max(tau-one, arb(0)))-tau
    return allpos(f, 0., 1.)
rep('C1 1.0097 and 0.229', fc < arb('1.0097') and th < arb('0.229')); rep('C1 lam = 1.07', pathc('1.07')); rep('C1 lam = 1.05', pathc('1.05'), True)
print('  C1 level on the path', (arb(Q(22, 100))*arb('2.07')/rho2).str(6, radius=False)); rep('C1 path below 0.4831', arb(Q(22, 100))*arb('2.07')/rho2 < arb('0.4831'))
# random closed cells scaled to G_c = 0.22: largest G_c met on the path of the proof
def cell(z, U, Aq, Wq):
    r4 = sum(1-qm(qm(U[i], Aq[i, j]), cj(qm(U[j], Aq[j, i])))[0] for i, j in p4); r3 = sum(1-qm(qm(Aq[i, j], Wq[i, j, k]), cj(Aq[i, k]))[0] for i, j, k in p3); return r4+.5*r3
nb = lambda i: [j for j in range(8) if j not in (i, opp(i))]; mx = 0
for tr in range(6):
    a0, w0 = {(i, j): rng.normal(size=3) for i in range(8) for j in nb(i)}, {t: rng.normal(size=3)*rng.choice([0, .3, 1]) for t in p3}; u0 = rng.normal(size=(8, 3))*(tr % 3); sc = lambda x: ([ex(x*t) for t in u0], {k: ex(x*t) for k, t in a0.items()}, {k: ex(x*t) for k, t in w0.items()})
    lo, hi = 0., .3
    for _ in range(18): m = (lo+hi)/2; lo, hi = (m, hi) if cell(0, *sc(m)) < .22 else (lo, m)
    U, Aq, Wq = sc(lo); A0 = dict(Aq)
    for _ in range(40):
        for i in range(8):
            for j in nb(i):
                t = sum(qm(A0[i, k], cj(Wq[i, j, k])) if j < k else qm(A0[i, k], Wq[i, k, j]) for k in nb(i) if k not in (j, opp(j))); A0[i, j] = t/np.linalg.norm(t)
    B0 = {}
    for i in range(8):
        k_ = sum(qm(Aq[i, j], cj(A0[i, j])) for j in nb(i)); k_ /= np.linalg.norm(k_)
        for j in nb(i): B0[i, j] = qm(k_, A0[i, j])
    for s_ in np.linspace(0, 1, 9): mx = max(mx, cell(0, U, {k: (lambda t: t/np.linalg.norm(t))((1-s_)*Aq[k]+s_*B0[k]) for k in Aq}, Wq))
print('  C1 random cells at G_c = 0.22: largest value on the path %.4f (bound 0.4831)' % mx); rep('C1 path test', mx < .4831)
print('RESULT', 'OK' if not bad else 'PROBLEMS %d' % bad, '%.0f s' % (time.time()-t0))
