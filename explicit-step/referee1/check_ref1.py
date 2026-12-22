# Referee 1, own program for ../STEP.md. Written from the statements, not from the lane's code.
# Parts: A cell structure, B Hessian, C search against Theorem 1, D table rows (ball arithmetic),
# E exact two-dimensional cell against Theorem 3, F free-field gaps and wall statistics, G identity of Theorem 2, H section 6.
import itertools, math, sys, time
import numpy as np
from scipy.special import ive
from flint import arb, ctx
rng = np.random.default_rng(20261222); t0 = time.time(); bad = 0
def say(ok, text, planted=False):
    global bad
    good = (not ok) if planted else ok
    bad += (not good)
    print(("PLANTED refused  " if planted and good else "PLANTED ACCEPTED " if planted else "ok    " if good else "FAIL  ") + text)

# ---------- quaternions, arrays (...,4)
def mul(p, q):
    a, u = p[..., :1], p[..., 1:]; b, v = q[..., :1], q[..., 1:]
    return np.concatenate([a*b - (u*v).sum(-1, keepdims=True), a*v + b*u + np.cross(u, v)], -1)
def con(p): return p*np.array([1., -1, -1, -1])
def haar(*s):
    x = rng.normal(size=s+(4,)); return x/np.linalg.norm(x, axis=-1, keepdims=True)
def ex(y):
    r = np.linalg.norm(y, axis=-1, keepdims=True); return np.concatenate([np.cos(r), np.sinc(r/np.pi)*y], -1)
def m2(q):  # 2x2 complex matrix of a quaternion
    a, x, y, z = np.moveaxis(q, -1, 0)
    return np.stack([np.stack([a-1j*z, -y-1j*x], -1), np.stack([y-1j*x, a+1j*z], -1)], -2)   # i,j,k -> -i sigma, a homomorphism

# ---------- A. structure on tori with even sides
def structure(L):
    sites = list(itertools.product(*[range(l) for l in L]))
    odd = lambda x: sum(c % 2 for c in x)
    sh = lambda x, m, s=1: tuple((c+s*(i == m)) % L[i] for i, c in enumerate(x))
    cls = {(x, m): max(odd(x), odd(sh(x, m))) for x in sites for m in range(4)}
    N = len(sites)//16
    nl = [sum(v == k for v in cls.values())/N for k in (1, 2, 3, 4)]
    np_ = {2: 0, 3: 0, 4: 0}; cells = {}; okp = True
    for x in sites:
        for m, n in itertools.combinations(range(4), 2):
            pl = [(x, m), (sh(x, m), n), (sh(x, n), m), (x, n)]
            corners = [x, sh(x, m), sh(x, n), sh(sh(x, m), n)]
            top = max(corners, key=odd); k = odd(top)
            okp &= sorted(cls[l] for l in pl) == [k-1, k-1, k, k] and len(set(pl)) == 4
            sp = [l for l in pl if cls[l] == k]
            okp &= all(top in (l[0], sh(*l)) for l in sp)
            np_[k] += 1; cells.setdefault((k, top), []).append((frozenset(sp), frozenset(set(pl)-set(sp))))
    okc = True; nc = {2: 0, 3: 0, 4: 0}
    for (k, c), es in cells.items():
        nc[k] += 1; sp = set().union(*[e[0] for e in es]); w = [l for e in es for l in e[1]]
        deg = {s: sum(s in e[0] for e in es) for s in sp}
        okc &= len(sp) == 2*k and len(es) == 2*k*(k-1) and set(deg.values()) == {2*k-2}
        if min(L) >= 4: okc &= len(w) == len(set(w))
    used = [s for (k, c), es in cells.items() for s in set().union(*[e[0] for e in es])]
    okc &= len(used) == len(set(used))      # spokes of different cells are different links
    return nl, [np_[k]/N for k in (2, 3, 4)], [nc[k]/N for k in (2, 3, 4)], okp, okc
for L in [(4, 4, 4, 4), (2, 2, 2, 2), (2, 4, 6, 2)]:
    nl, npl, nc, okp, okc = structure(L)
    say(nl == [8, 24, 24, 8] and npl == [24, 48, 24] and nc == [6, 4, 1] and okp and okc,
        f"A torus {L}: links per class 1..4 {nl}, plaquettes S2,S3,S4 {npl}, cells of dim 2,3,4 {nc}, products over cells")
say(structure((4, 4, 4, 4))[1] == [32, 32, 32], "A planted: 32+32+32 plaquettes", planted=True)

# cocktail-party graph
def edges(d): return [(i, j) for i in range(2*d) for j in range(i+1, 2*d) if j != i+d]
for d in (2, 3, 4):
    e = edges(d); B = np.zeros((len(e), 2*d)); B[range(len(e)), [i for i, j in e]] = 1; B[range(len(e)), [j for i, j in e]] = -1
    Lp = B.T@B; ev = np.round(np.linalg.eigvalsh(Lp), 9); R = np.einsum('ei,ij,ej->e', B, np.linalg.pinv(Lp), B)
    say(np.allclose(sorted(ev), [0]+[2*d-2]*d+[2*d]*(d-1)) and np.allclose(R, (2*d-1)/len(e)),
        f"A graph d={d}: spectrum 0,{2*d-2}^{d},{2*d}^{d-1}; tree weight n/E={2*d-1}/{len(e)}; gap with one spoke fixed {np.linalg.eigvalsh(Lp[1:,1:])[0]:.4f}")

p_, q_ = haar(5), haar(5); say(np.allclose(m2(p_)@m2(q_), m2(mul(p_, q_))), 'B the matrix map is a homomorphism')
# ---------- B. Hessian: 2x2 matrices, central differences in the parameter s, against the formula
def Hform(q, Y, e):
    I = [a for a, b in e]; J = [b for a, b in e]
    return (q[:, 0]*((Y[I]-Y[J])**2).sum(1) + 2*(q[:, 1:]*np.cross(Y[I], Y[J])).sum(1)).sum()
err = errp = 0
for d in (2, 3, 4):
    e = edges(d); I = [a for a, b in e]; J = [b for a, b in e]
    for _ in range(20):
        U = haar(2*d); W = haar(len(e)); Y = rng.normal(size=(2*d, 3))
        def S(s):
            V = m2(mul(ex(s*Y), U)); return sum(1-0.5*np.trace(V[a]@m2(W[k])@V[b].conj().T).real for k, (a, b) in enumerate(e))
        hh = 1e-3; fd = (-S(2*hh)+16*S(hh)-30*S(0)+16*S(-hh)-S(-2*hh))/(12*hh*hh)
        q = mul(mul(U[I], W), con(U[J])); f = Hform(q, Y, e); qf = q*np.array([1, -1, -1, -1.])
        err = max(err, abs(f-fd)); errp = max(errp, abs(Hform(qf, Y, e)-fd))
say(err < 1e-5, f"B Hessian formula, 60 random cases, d=2,3,4: largest error {err:.1e}")
say(errp < 1e-5, f"B planted: opposite sign of the cross term, error {errp:.2f}", planted=True)

# ---------- C. alternating minimisation over Y (lowest eigenvector) and over all plaquettes with S <= h
eps3 = np.zeros((3, 3, 3))
for a, b, c in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]: eps3[a, b, c] = 1; eps3[b, a, c] = -1
def search(d, h, starts, iters, single=False, seedscale=1.0):
    e = edges(d); nE = len(e); I = np.array([a for a, b in e]); J = np.array([b for a, b in e]); n = 2*d
    P = np.kron(np.eye(n)-np.ones((n, n))/n, np.eye(3)); Y = rng.normal(size=(starts, n, 3)); Y -= Y.mean(1, keepdims=True)
    Y /= np.sqrt((Y**2).sum((1, 2)))[:, None, None]
    mask = np.zeros(nE, bool); mask[0] = True
    for it in range(iters):
        a = ((Y[:, I]-Y[:, J])**2).sum(-1); X = np.cross(Y[:, I], Y[:, J]); nx = np.linalg.norm(X, axis=-1)+1e-300; b = 2*nx
        if single: a = np.where(mask, a, -1e9); b = np.where(mask, b, 0)
        if h is None: mu = np.zeros((starts, 1))
        else:       # maximise the gain at fixed sum(1-c): c=(mu-a)/sqrt((mu-a)^2+b^2), bisection in mu
            lo = np.full((starts, 1), -5.); hi = np.full((starts, 1), 1e4)
            for _ in range(70):
                mu = (lo+hi)/2; r = np.sqrt((mu-a)**2+b**2)+1e-300; s = (1-(mu-a)/r).sum(1, keepdims=True)
                lo = np.where(s > h, mu, lo); hi = np.where(s > h, hi, mu)
            mu = hi
        r = np.sqrt((mu-a)**2+b**2)+1e-300; c = (mu-a)/r; v = -(b/r)[..., None]*X/nx[..., None]
        if single: c = np.where(mask, c, 1.); v = np.where(mask[:, None], v, 0.)
        M = np.zeros((starts, n, 3, n, 3)); cI = c[..., None, None]*np.eye(3); K = np.einsum('ske,abe->skab', v, eps3)
        for k in range(nE):
            i, j = I[k], J[k]
            M[:, i, :, i] += cI[:, k]; M[:, j, :, j] += cI[:, k]
            M[:, i, :, j] += -cI[:, k]+K[:, k]; M[:, j, :, i] += (-cI[:, k]+K[:, k]).transpose(0, 2, 1)
        M = M.reshape(starts, 3*n, 3*n); w, V = np.linalg.eigh(P@M@P+1e3*(np.eye(3*n)-P))
        Y = V[:, :, 0].reshape(starts, n, 3)
    k = w[:, 0].argmin(); used = (1-c[k]).sum()
    return w[k, 0], used, np.sort(1-c[k])[::-1][:4]
lam = lambda d, h: 2*d-1-h-math.sqrt(1+h*h)-math.sqrt(8*h/3)
ok = True; num = {}
for d, hs in [(2, (.25, .5, 1)), (3, (.5, 1, 2)), (4, (.5, 1, 1.5, 2, 3, 4, 4.5, 4.8, 5))]:
    for h in hs:
        w, u, top = search(d, h, 60 if d == 4 else 100, 60); num[d, h] = w; ok &= w >= lam(d, h)-1e-9 and u <= h+1e-6
        print(f"      C d={d} h={h}: lowest horizontal eigenvalue found {w:.4f} (Theorem 1: {lam(d,h):.4f}); largest 1-c: {np.round(top,3)}")
say(ok, "C no counterexample to Theorem 1")
say(num[4, 1] >= 7-1-math.sqrt(2)-math.sqrt(8/3)/4, "C planted: a quarter of the cross term at h=1", planted=True)
for h in (.25, .5, 1., 1.5, 2.):
    w, u, _ = search(4, h, 60, 60, single=True)
    print(f"      C one plaquette carries h={h}: lowest eigenvalue {w:.4f}; section 1 says {7-h-math.sqrt(1+h*h):.4f}  {'AGREES' if abs(w-(7-h-math.sqrt(1+h*h)))<2e-3 else 'section 1 WRONG'}")
w, _, _ = search(4, None, 300, 80); print(f"      C lowest eigenvalue over ALL plaquette values: {w:.4f}, so 2 + b*S'' > 0 up to b = {2/-w:.4f} (section 5 says 1/6 = 0.1667)")
print(f"      time {time.time()-t0:.0f} s")

# ---------- D. rows of the table with balls; exact zeta, no use of g <= 1
ctx.prec = 120
def A(x): return arb(x)
def zeta(x): return 2*(-x).exp()*x.bessel_i(A(1))/x
def tail(d, h, m, b):
    n = 2*d-1; E = 2*d*(d-1); h, m, b = A(h), A(m), A(b); D = A(3*n)/2; b0 = D/h
    ex_ = (-(b-b0)*h).exp()*(zeta(b0*E/n)**n)/((-b*m).exp()*zeta((2*d-2)*b)**n)
    x = (2*d-2)*b; g = zeta(x)*x**(A(3)/2)*(arb.pi()/2).sqrt()
    pr = (D-b*(h-m)).exp()*((2*d-1)*b*h/(d*D))**D/g**n
    mono = D/b < h-m and b*h >= D
    return ex_, pr, mono
q = lambda s: arb(s.split('/')[0])/arb(s.split('/')[1]) if '/' in s else arb(s)
rows = [(4,'2','1/4','21','0.004'),(4,'2','1/2','26','0.004'),(4,'2','3/4','32','0.010'),(4,'2','3/4','40','5e-6'),(4,'3/2','1/4','30','0.003'),(3,'1','1/8','32','0.004'),(2,'1/2','1/16','48','0.001')]
for d, h, m, b, e_ in rows:
    x, p, mono = tail(d, q(h), q(m), q(b)); say(bool(p < arb(e_)) and bool(x <= p) and mono, f"D d={d} h={h} m<={m} b>={b}: printed formula {p.str(4)} < {e_}; same with exact zeta {x.str(4)}")
say(bool(tail(4, q('2'), q('1/2'), q('25'))[1] < arb('0.004')), "D planted: b=25 for walls <= 1/2", planted=True)
lb = lambda d, h: 2*d-1-h-(1+h*h).sqrt()-(8*h/3).sqrt()
say(bool(lb(4, q('3/2')) > q('1.69')) and bool(lb(4, q('2')) > q('0.454')) and bool(lb(3, q('1')) > q('0.95')) and bool(lb(2, q('1/2')) > q('0.22'))
    and bool(7-q('2.1')-(1+q('2.1')**2).sqrt()-(3*q('2.1')).sqrt() > 0), "D the four values lambda_d(h) and nu_4(2.1) > 0")

# ---------- E. d=2: the cell is a 4-cycle, Z_W is a class function of the holonomy: exact character sum
def Zex(b, phi):
    k = np.arange(1, 400); be = 2*k*ive(k, b)/b
    chi = np.where(abs(np.sin(phi)) < 1e-9, k*np.sign(np.cos(phi))**(k-1), np.sin(k*phi)/(np.sin(phi) if abs(np.sin(phi)) > 1e-9 else 1))
    return (be**4/k**3*chi).sum()
z = lambda x: 2*ive(1, x)/x
okl = oku = True; planted = True; wmax = 0
for b in (.3, 1, 3, 10, 30, 100):
    for phi in np.linspace(0, math.pi, 13):
        m = 4*(1-math.cos(phi/4)); Z = Zex(b, phi)
        if Z < 1e-13*Zex(b, 0): continue
        okl &= math.exp(-b*m)*z(2*b)**3 <= Z*(1+1e-9)
        oku &= all(Z <= math.exp(-(b-b0)*m)*z(4*b0/3)**3*(1+1e-9) for b0 in np.linspace(.02, 1, 25)*b)
        planted &= Z <= z(8*b/3)**3
say(okl and oku, "E d=2 exact Z_W: both bounds of Theorem 3 for all holonomies, b=0.3..100"); say(planted, "E planted: 8b/3 for 4b/3", planted=True)
okt = True
for d in (2,):       # exact tail for one wall: sample q1,q2,q3, q4 fixed by the holonomy
    for b, h in ((8, 1.5), (12, 1.5)):
        phi = .8; m = 4*(1-math.cos(phi/4)); y = rng.normal(size=(400000, 3, 3))*math.sqrt(1.4/b); r = np.linalg.norm(y, axis=-1); u4 = np.array([math.cos(phi/4), math.sin(phi/4), 0, 0])
        lw = (np.log(np.sinc(r/np.pi)**2+1e-300)-math.log(2*math.pi**2)+r*r*b/2.8+1.5*math.log(2*math.pi*1.4/b)).sum(1); lw[(r > math.pi).any(1)] = -np.inf
        Q = mul(ex(y), u4*np.ones((400000, 3, 1))); q4 = mul(con(mul(mul(Q[:, 0], Q[:, 1]), Q[:, 2])), np.array([math.cos(phi), math.sin(phi), 0, 0]))
        S = 4-Q[..., 0].sum(1)-q4[:, 0]; w = np.exp(-b*S+lw); p = w[S >= h].sum()/w.sum(); x, pr, _ = tail(2, arb(h), arb(m), arb(b)); okt &= p <= float(pr.mid())
        print(f"      E d=2 b={b} h={h} m={m:.4f}: P(S>=h) by sampling {p:.2e}, bound {float(pr.mid()):.2e}; Z sampled/exact {w.mean()/Zex(b,phi):.3f}")
say(okt, "E tail bound against sampling")

# ---------- F. free field, period-2 fibre at coarse momentum k
bits = list(itertools.product((0, 1), repeat=4)); ix = {x: i for i, x in enumerate(bits)}
def curl(k):
    F = np.zeros((96, 64), complex); G = np.zeros((64, 16), complex); r = 0
    def st(x, m):
        y = list(x); y[m] += 1; ph = 1
        if y[m] == 2: y[m] = 0; ph = np.exp(1j*k[m])
        return tuple(y), ph
    for x in bits:
        for m in range(4):
            y, ph = st(x, m); G[4*ix[x]+m, ix[y]] += ph; G[4*ix[x]+m, ix[x]] -= 1
        for m, n in itertools.combinations(range(4), 2):
            y, p = st(x, m); y2, p2 = st(x, n)
            F[r, 4*ix[x]+m] += 1; F[r, 4*ix[y]+n] += p; F[r, 4*ix[y2]+m] -= p2; F[r, 4*ix[x]+n] -= 1; r += 1
    return F, G
cl = np.array([max(sum(x), sum(x)+(1 if x[m] == 0 else -1)) for x in bits for m in range(4)]); od = np.array([sum(x) for x in bits])
pcl = np.array([max(sum(x), sum(x)+(1-2*x[m]), sum(x)+(1-2*x[n]), sum(x)+(1-2*x[m])+(1-2*x[n])) for x in bits for m, n in itertools.combinations(range(4), 2)])
def null(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M); return vh[(s > tol).sum():].conj().T
def gaps(k):
    F, G = curl(k); out = []; M = F.conj().T@F
    for c in (4, 3, 2):
        up = cl > c; a = cl == c; Ma = M[np.ix_(a, a)]
        if up.any(): Ma = Ma-M[np.ix_(a, up)]@np.linalg.pinv(M[np.ix_(up, up)], rcond=1e-10)@M[np.ix_(up, a)]
        Hh = null(G[np.ix_(a, od == c)].conj().T); out.append(np.linalg.eigvalsh(Hh.conj().T@Ma@Hh)[0])
    C = np.zeros((4, 64), complex)
    for m in range(4):
        x = [0]*4; C[m, m] = 1; x[m] = 1; C[m, 4*ix[tuple(x)]+m] = 1
    Hh = null(np.vstack([C, G[:, od > 0].conj().T])); out.append(np.linalg.eigvalsh(Hh.conj().T@M@Hh)[0]); return out, Hh.shape[1]
g = [gaps(k) for k in [np.zeros(4)]+[rng.uniform(-np.pi, np.pi, 4) for _ in range(150)]+[np.pi*np.array(x) for x in itertools.product((0, 1), repeat=4)]]
mn = np.min([a for a, _ in g], 0); dims = {b for _, b in g}
print(f"      F lowest gaps over 167 momenta (not on the lane's grid): stages {np.round(mn[:3],4)}, one shot {mn[3]:.4f}; at k=0 {np.round(g[0][0],4)}; fibre dimension {dims}")
say(np.all(mn[:3] >= np.array([6, 4, 2])-1e-8) and dims == {45}, "F stage gaps at least 6, 4, 2; 45 free links")
say(mn[1] >= 4.5, "F planted: second gap 4.5", planted=True)
# Gaussian wall statistics on a fine 8^4 torus
L = 8; ks = 2*np.pi*np.fft.fftfreq(L); K = np.stack(np.meshgrid(ks, ks, ks, ks, indexing='ij')); kh = np.sqrt((4*np.sin(K/2)**2).sum(0)); kh[0, 0, 0, 0] = np.inf
stat = {2: [], 3: [], 4: []}; co = np.stack(np.meshgrid(*[np.arange(L)]*4, indexing='ij'))
for rep in range(60):
    x = rng.normal(size=(3, 4)+(L,)*4); Af = np.fft.ifftn(np.fft.fftn(x, axes=(2, 3, 4, 5))/kh, axes=(2, 3, 4, 5)).real    # b=1
    Fl = {}
    for m, n in itertools.combinations(range(4), 2):
        Fl[m, n] = np.roll(Af[:, n], -1, 1+m)-Af[:, n]-np.roll(Af[:, m], -1, 1+n)+Af[:, m]
    for k in (2, 3, 4):
        for dirs in itertools.combinations(range(4), k):
            ctr = np.all([(co[m] % 2 == (1 if m in dirs else 0)) for m in range(4)], 0)
            e = edges(k); B = np.zeros((len(e), 2*k)); f = []
            for r, (i, j) in enumerate(e):
                (a, sa), (c, sc) = (i % k, 1-2*(i//k)), (j % k, 1-2*(j//k)); m, n = dirs[a], dirs[c]
                s1 = 1
                if m > n: m, n, sa, sc, s1 = n, m, sc, sa, -1
                X = Fl[m, n]
                if sa < 0: X = np.roll(X, 1, 1+m)
                if sc < 0: X = np.roll(X, 1, 1+n)
                f.append(s1*sa*sc*X[:, ctr]); B[r, i] = 1; B[r, j] = -1
            f = np.array(f); Q = np.eye(len(e))-B@np.linalg.pinv(B); stat[k].append(0.5*(np.tensordot(Q, f, 1)*f).sum((0, 1)))
for k, b, m in ((4, 26, .5), (4, 21, .25), (3, 32, 1/8), (2, 48, 1/16)):
    s = np.concatenate(stat[k])/b; print(f"      F Gaussian walls d={k} b={b}: mean m(W) = {s.mean()*b:.3f}/b = {s.mean():.4f}, P(m(W) > {m}) = {(s>m).mean():.4f} of {s.size}")

for k, h, tg, printed in ((3, '1', .004, 32), (2, '1/2', .001, 48)):
    qm = float(np.quantile(np.concatenate(stat[k]), .997))
    for b in np.arange(10, 400, .5):
        x, p, mono = tail(k, q(h), arb(qm/b), arb(b))
        if mono and float(p.mid()) < tg: break
    print(f"      F d={k}: 99.7 per cent of Gaussian walls have m(W) <= {qm:.2f}/b; the tail bound at h={h} is then below {tg} from b = {b} on (table: {printed})")
# ---------- G. Theorem 2: identity and inequality at true critical points
d = 4; e = edges(d); I = np.array([a for a, b in e]); J = np.array([b for a, b in e]); mi = 9; idm = 0; crit = 0
nu = lambda d, h: 2*d-1-h-math.sqrt(1+h*h)-math.sqrt(3*h)
def act(U, W): return (1-mul(mul(U[I], W), con(U[J]))[:, 0]).sum()
for t in range(12):
    W = ex(rng.normal(size=(24, 3))*rng.uniform(.05, .35)); U = haar(1).repeat(8, 0)
    for sw in range(3000):
        for i in range(8):
            f = np.zeros(4)
            for r in np.where(I == i)[0]: f += mul(U[J[r]], con(W[r]))
            for r in np.where(J == i)[0]: f += mul(U[I[r]], W[r])
            U[i] = f/np.linalg.norm(f)
        if sw % 50 == 49:
            q_ = mul(mul(U[I], W), con(U[J])); gr = np.zeros((8, 3)); np.add.at(gr, I, q_[:, 1:]); np.add.at(gr, J, -q_[:, 1:])
            if abs(gr).max() < 1e-13: break
    crit = max(crit, abs(gr).max()); S0 = act(U, W); av = np.zeros(8); np.add.at(av, I, q_[:, 0]); np.add.at(av, J, q_[:, 0])
    for _ in range(60):
        zz = haar(8) if _ % 2 else ex(rng.normal(size=(8, 3))*.3); dS = act(mul(zz, U), W)-S0; zb = zz-zz.mean(0)
        Q = (av*(zb**2).sum(1)).sum()-2*mul(mul(zb[I], q_), con(zb[J]))[:, 0].sum(); idm = max(idm, abs(Q/2-dS))
        if nu(4, S0) > 0: mi = min(mi, dS/(.5*nu(4, S0)*(zb**2).sum()))
say(idm < 1e-9 and mi >= 1, f"G Theorem 2: identity error {idm:.1e} (gradient {crit:.0e}), smallest ratio (S(U')-S(U))/bound {mi:.3f}")

# ---------- H. section 6: what 'the coupling costs half of the gap' does to the thresholds
def thr(d, h, mrel, target):
    for b in np.arange(5, 2000, .5):
        x, p, mono = tail(d, arb(h), arb(h*mrel), arb(b))
        if mono and float(p.mid()) < target: return b
for d, cost, mrel, tg in ((3, 2., 1/8, .004), (2, 1., 1/8, .001)):
    hs = np.linspace(.01, 1.5, 1491); hh = max(h for h in hs if lam(d, h) > cost)
    print(f"      H d={d}: gap {2*d-2}, half of it {cost}: Theorem 1 leaves something only for h < {hh:.3f}; tail bound then needs b >= {thr(d, hh, mrel, tg)} (walls <= h/8, same probability)")
print(f"      H margins available at the table's h: lambda_3(1) = {lam(3,1):.3f} of 4, lambda_2(1/2) = {lam(2,.5):.3f} of 2; numerically {num[3,1]:.3f} and {num[2,.5]:.3f}")
wid = 1.5*(7*math.log(7/4)+20*math.log(5/2)+18*math.log(9/2)); print(f"      H width of Theorem 4 at S_min=0: {wid:.2f}; of Theorem 3: {10.5*math.log(7/4):.3f}")
print(f"      H 6 cot(pi/8) = {6/math.tan(math.pi/8):.3f}; (50-1/3)/0.2575 = {(50-1/3)/.2575:.1f}, /0.172 = {(50-1/3)/.172:.1f}; 2.692*50/log 10 = {2.692*50/math.log(10):.1f}; C(76,4) = {math.comb(76,4)}")
print(f"RESULT {'OK' if bad == 0 else str(bad)+' UNEXPECTED'}   time {time.time()-t0:.0f} s")
