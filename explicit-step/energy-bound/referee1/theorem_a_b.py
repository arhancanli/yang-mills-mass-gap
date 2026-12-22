# Referee program 1 for ENERGY.md: Theorem A and the domination lemma / Theorem B.  Written from the statements only.
import numpy as np, itertools, sys, time
from mpmath import mp, mpf, besseli, exp as mexp
from scipy.special import ive
mp.dps = 40; rng = np.random.default_rng(20261222); OK = True
def say(name, cond, info='', planted=False):
    global OK
    good = (not cond) if planted else bool(cond); OK &= good
    print(('PASS ' if good else 'FAIL ')+('[planted, refused] ' if planted else '')+name+'  '+info, flush=True)
t0 = time.time()
# ---- 1. ratio of Bessel functions
mult = lambda r, x: 2*mexp(-x)*besseli(r, x)/x                     # multiplier of e^{-x(1-Re q)} on the r-dimensional representation
good = True
for b in (mpf('.3'), 1, 4, 20, 300):
    for f in (mpf('.01'), mpf('.3'), mpf('.9')):
        q = [mult(r, b*f)/mult(r, b) for r in range(1, 25)]; good &= all(q[i+1] < q[i] for i in range(23))
say('1. I_r(x)/I_r(b) decreases in r = 1..24, x < b', good)
# ---- 2. 2D torus, exact spin sum, random couplings per plaquette
worst = 0; worstp = 0
for _ in range(400):
    A = int(rng.integers(1, 9)); b = float(np.exp(rng.uniform(-1, 3.5))); nu = b*rng.random(A)*.98*(rng.random(A) < .6)
    r = np.arange(1, 300); h = lambda x: ive(r, x)*2/x
    with np.errstate(all='ignore'):
        R = np.where(h(b) > 1e-250, np.prod([h(b-v)/h(b) for v in nu], 0), 0); w = (h(b)/h(b)[0])**A
        e = np.nansum(w*R)/w.sum()
    B = np.prod([h(b-v)[0]/h(b)[0] for v in nu]); worst = max(worst, e/B); worstp = max(worstp, e/(B*.99))
say('2. 2D torus, exact, 400 random sets of couplings: exact/bound <= 1', worst <= 1+1e-12, 'largest %.12f' % worst)
say('   bound reduced by 1 per cent', worstp <= 1, planted=True)
# ---- 3. exact three-dimensional tori 1 x 1 x n and 1 x 2 x n with a finite subgroup of SU(2) (sum over the group instead of Haar measure)
def qmul(a, b):
    a0,a1,a2,a3 = np.moveaxis(a,-1,0); b0,b1,b2,b3 = np.moveaxis(b,-1,0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2, a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0], -1)
conj = lambda a: a*np.array([1,-1,-1,-1.])
def group(name):
    q8 = [s*np.eye(4)[i] for i in range(4) for s in (1,-1)]
    if name == 'Q8': return np.array(q8)
    t = q8+[np.array(s)/2 for s in itertools.product((1.,-1.), repeat=4)]
    if name == '2T': return np.array(t)
    o = list(t)
    for i,j in itertools.combinations(range(4),2):
        for s,u in itertools.product((1,-1), repeat=2): v = np.zeros(4); v[i], v[j] = s/2**.5, u/2**.5; o.append(v)
    return np.array(o)
def tables(G):
    n = len(G); P = qmul(G[:,None], G[None]).reshape(-1,4); T = (P@G.T).argmax(1).reshape(n,n); I = (conj(G)@G.T).argmax(1); return T, I
def three_d(name, sites, n, b, trials):
    """slice = 1 x sites torus: links a_x (closed in the direction of side 1) and c_x (x -> x+1).  Exact traces."""
    G = group(name); T, I = tables(G); N = len(G); s = 1-G[:,0]; nl = 2*sites; D = N**nl
    idx = np.array(np.unravel_index(np.arange(D), (N,)*nl)); a, c = idx[:sites], idx[sites:]
    slab = []                                                       # plaquettes a_x c_x a_{x+...}: a_x c_x a_{x+1}^-1 c_x^-1
    for x in range(sites): slab.append(s[T[T[a[x], c[x]], T[I[a[(x+1)%sites]], I[c[x]]]]])
    kern = lambda x: np.exp(-x*s[T[I[:,None], np.arange(N)[None]]])/N   # k(U^-1 U')
    Pj = np.zeros((D,D)) if D <= 4096 else None
    for g in itertools.product(range(N), repeat=sites):             # gauge average: a_x -> g_x a_x g_x^-1, c_x -> g_x c_x g_{x+1}^-1
        im = [T[T[g[x], a[x]], I[g[x]]] for x in range(sites)]+[T[T[g[x], c[x]], I[g[(x+1)%sites]]] for x in range(sites)]
        Pj[np.arange(D), np.ravel_multi_index(im, (N,)*nl)] += 1
    Pj /= N**sites
    ch = np.linalg.eigvalsh(kern(b)); assert ch.min() > 0
    def ratio(x):                                                   # largest ratio of multipliers and value at the trivial representation
        w, V = np.linalg.eigh(kern(b)); h = V/np.sqrt(w); return np.linalg.eigvalsh(h.T@kern(x)@h).max(), kern(x).sum(1)[0]/kern(b).sum(1)[0]
    def Z(nt, ns):
        M = Pj
        for t in range(n):
            M = M*np.exp(-sum((b-ns[t][x])*slab[x] for x in range(sites)))[None]
            K = np.ones((1,1))
            for l in range(nl): K = np.kron(K, kern(b-nt[t][l]))
            M = M@K
        return np.trace(M)
    Z0 = Z(np.zeros((n,nl)), np.zeros((n,sites))); out = -99.
    for _ in range(trials):
        nt = b*rng.random((n,nl))*.95*(rng.random((n,nl)) < .5); ns = b*rng.random((n,sites))*.95*(rng.random((n,sites)) < .5); nt[0,0] = b*rng.uniform(.3,.95)
        lb = sum(np.log(ratio(b-v)[0]) for v in np.concatenate([nt.ravel(), ns.ravel()])); out = max(out, np.log(Z(nt,ns)/Z0)-lb)
    triv = all(abs(ratio(x*b)[0]-ratio(x*b)[1]) < 1e-9 for x in (.1,.4,.8))
    return out, triv
for name, sites, n, b, tr in (('2T',1,1,2.,30),('2T',1,2,2.,30),('2T',1,3,4.,20)):
    m, triv = three_d(name, sites, n, b, tr)
    say('3. 3D torus 1 x %d x %d, group %s, b = %g, exact traces, random couplings on all plaquettes' % (sites, n, name, b), m <= 1e-10, 'largest log(exact/bound) = %.2e; largest multiplier ratio is the trivial one: %s' % (m, triv))
# ---- 4. domination lemma with matrices
def ps(M, p): w, V = np.linalg.eigh((M+M.T)/2); return (V*np.maximum(w,0)**p)@V.T
top = -9; topp = -9
for trial in range(300):
    m, n = int(rng.integers(3,9)), int(rng.integers(1,6)); x = rng.normal(size=(m,2)); K = np.exp(-((x[:,None]-x[None])**2).sum(-1)*rng.uniform(.1,2))
    A2 = [np.exp(rng.normal(size=m)*2) for _ in range(n)]; C = np.exp(rng.normal(size=n)); L = np.eye(m); lb = 0; same = trial % 3 == 0
    if same: A2 = [A2[0]]*n
    for t in range(n):
        y = rng.normal(size=(m,3))*rng.uniform(0,1); H = np.exp(-((y[:,None]-y[None])**2).sum(-1))         # positive type, entries in (0,1]
        if same: H = np.ones((m,m))
        Nt = C[t]*H*K; W = np.linalg.qr(rng.normal(size=(m,m)))[0] if not same else np.eye(m); h = ps(Nt,.5); Kt = h@W@h
        L = L@Kt@np.diag(A2[t]); lb += np.log(C[t])+np.log(np.trace(np.linalg.matrix_power(K@np.diag(A2[t]), n)))/n
    v = np.log(abs(np.trace(L)))-lb; top = max(top, v); topp = max(topp, v+n*.001)
say('4. domination lemma, 300 random matrix systems (K_t = N^(1/2) W N^(1/2), 0 <= N_t <= C_t K entrywise)', top <= 1e-9, 'largest log(lhs/rhs) = %.2e' % top)
say('   constants C_t reduced by 0.1 per cent', topp <= 1e-9, planted=True)
# the pointwise hypothesis alone does not cover a lowered coupling with the constant zeta(b-nu)/zeta(b):
b, nu = 10., 5.; z = lambda x: 2*ive(1,x)/x
say('   k_(b-nu) <= [zeta(b-nu)/zeta(b)] k_b pointwise (hypothesis of the lemma as printed), b = 10, nu = 5', np.exp(2*nu) <= z(b-nu)/z(b), 'needed %.0f, printed constant %.2f' % (np.exp(2*nu), z(b-nu)/z(b)), planted=True)
# ---- 5. the averages over the random frame
def sphere(n): v = rng.normal(size=(n,4)); return v/np.linalg.norm(v,axis=1,keepdims=True)
def vmf(x, n):                                                      # density e^{x Re v} on SU(2), by rejection from the exact angular law on a grid
    th = np.linspace(0,np.pi,40001); th = (th[1:]+th[:-1])/2; w = np.exp(x*(np.cos(th)-1))*np.sin(th)**2; cdf = np.cumsum(w)/w.sum()
    a = th[np.searchsorted(cdf, rng.random(n)).clip(0,len(th)-1)]; u = rng.normal(size=(n,3)); u /= np.linalg.norm(u,axis=1,keepdims=True)
    return np.concatenate([np.cos(a)[:,None], np.sin(a)[:,None]*u], 1)
def Ad(g, X): Y = np.concatenate([np.zeros(X.shape[:-1]+(1,)), X], -1); return qmul(qmul(g, Y), conj(g))[...,1:]
th = (np.arange(400000)+.5)*np.pi/400000; w = np.sin(th)**2*2/np.pi*(np.pi/400000); err = 0
for x in (.5, 6., 80.):
    e = np.exp(x*(np.cos(th)-1)); chi = np.sin(3*th)/np.sin(th)/3; c1 = (e*w*chi).sum()/(e*w).sum(); err = max(err, abs(c1-(1-4*ive(2,x)/(x*ive(1,x)))), abs((e*w).sum()-2*ive(1,x)/x))
say('5. J(x) = 2 I_1(x)/x and c(x) = 1 - 4 I_2(x)/(x I_1(x)) against quadrature', err < 1e-9, 'error %.1e' % err)
U, U2 = np.array([1.,0,0,0]), np.array([np.cos(.7),np.sin(.7),0,0]); kap = 3.; g = sphere(2000000); wt = np.exp(kap*(g@U+g@U2-2)); J = lambda x: 2*ive(1,x)*np.exp(x)/x
mean = (Ad(g, np.tile([0,1.,0],(len(g),1)))*wt[:,None]).mean(0)/wt.mean(); mid = (U+U2)/np.linalg.norm(U+U2); xx = 2*kap*np.cos(.35); pred = (1-4*ive(2,xx)/(xx*ive(1,xx)))*Ad(mid[None], np.array([[0,1.,0]]))[0]
say('   given U, U\' at angle 0.7, kappa = 3: mean of Ad(g) = c(x) Ad(Umid), weight = G J(2 kappa)', np.abs(mean-pred).max() < 3e-3 and abs(wt.mean()/(J(xx)*np.exp(-2*kap))-1) < 3e-3, 'errors %.1e, %.1e' % (np.abs(mean-pred).max(), abs(wt.mean()/(J(xx)*np.exp(-2*kap))-1)))
# ---- 6. Theorem B, extremal (uncoupled) slice: parallel plaquettes l1, l2 joined by a frame link i, one time step
def thB(U1, X1, X2, si, sl, b, kap, Bfrac, nu, nui, Sfac=1.):
    """U1 = (U_i, U_i') ; returns lhs samples and rhs"""
    m = U1[0]+U1[1]; n_ = np.linalg.norm(m,axis=-1); x = kap*n_; c = lambda y: 1-4*ive(2,y)/(y*ive(1,y)); c0 = c(2*kap)
    G = (ive(1,x)/x)/(ive(1,2*kap)/(2*kap))*np.exp(x-2*kap); Psi = (X1+(c(x)/c0)[...,None]*Ad(m/n_[...,None], X2))/2
    S = (1+c0**-2)/4*Sfac; B = Bfrac*(b-nu)/S; L = np.exp(B*(Psi**2).sum(-1)/2+nui*si+nu*sl)*G
    return L, (1-Bfrac)**-1.5*(z(b-nui)/z(b))*(z(b-nu)/z(b))**2, B, S
N = 2000000
for b, kf, Bf in ((60.,.3,.4),(2000.,.05,.4)):
    q1, q2, qi = vmf(b,N), vmf(b,N), vmf(b,N); Ui = sphere(N); L, R, B, S = thB((Ui, qmul(Ui,qi)), q1[:,1:], q2[:,1:], 1-qi[:,0], 0*q1[:,0], b, kf*b, Bf, 0., 0.)
    say('6. Theorem B, one time step, uncoupled slice, b = %g, kappa = %g b, B S/b = %.1f' % (b,kf,Bf), L.mean()+3*L.std()/N**.5 <= R, 'lhs %.4f +- %.4f, rhs %.4f' % (L.mean(), L.std()/N**.5, R))
R2 = (1-B*S*.9/b)**-1.5; say('   S replaced by 0.9 S in the bound (b = 2000)', L.mean()-3*L.std()/N**.5 <= R2, 'planted rhs %.4f' % R2, planted=True)
# ---- 7. Theorems A and B on the torus 2^4 and 2^3 by Monte Carlo (own heat bath)
def heat(d, b, R, sweeps):
    L = 2; U = np.zeros((d,)+(L,)*d+(R,4)); U[...,0] = 1; par = np.indices((L,)*d).sum(0) % 2
    roll = lambda a, m, s: np.roll(a, -s, axis=m)
    for _ in range(sweeps):
        for m in range(d):
            for p in (0,1):
                st = 0
                for n in range(d):
                    if n == m: continue
                    st = st+qmul(qmul(roll(U[n],m,1), conj(roll(U[m],n,1))), conj(U[n]))
                    dn = roll(U[n],n,-1); st = st+qmul(qmul(conj(roll(dn,m,1)), conj(roll(U[m],n,-1))), dn)
                A = st[par==p]; k = np.linalg.norm(A,axis=-1); al = b*k; x0 = np.zeros_like(k); todo = np.ones(k.shape,bool)
                while todo.any():                                   # Creutz/Kennedy-Pendleton: s = 1-x0 ~ Gamma(3/2)/al, accept sqrt(1-s/2)
                    s_ = rng.gamma(1.5, 1/al); acc = (s_ < 2) & (rng.random(k.shape)**2 < 1-s_/2) & todo; x0 = np.where(acc, 1-s_, x0); todo &= ~acc
                v = rng.normal(size=k.shape+(3,)); v *= (np.sqrt(1-x0**2)/np.linalg.norm(v,axis=-1))[...,None]
                U[m][par==p] = qmul(np.concatenate([x0[...,None],v],-1), conj(A)/k[...,None])
    return U
def plq(U, m, n): r = lambda a, k: np.roll(a,-1,axis=k); return qmul(qmul(U[m], r(U[n],m)), conj(qmul(U[n], r(U[m],n))))
for d, b, R in ((3,3.,30000),(4,6.,5000),(4,60.,5000)):
    U = heat(d, b, R, 40); s = {pl: 1-plq(U,*pl)[...,0] for pl in itertools.combinations(range(d),2)}; o = (0,)*d; f = .6
    def est(x): return x.mean(), x.std()/len(x)**.5*2
    one, e1 = est(np.exp(f*b*s[(0,1)][o])); cube = sum(s[pl][o]+np.roll(s[pl],-1,axis=[k for k in range(3) if k not in pl][0])[o] for pl in s if max(pl) < 3); six, e6 = est(np.exp(f*b*cube)); r = z(b*(1-f))/z(b)
    say('7. Theorem A, torus 2^%d, b = %g: E exp(0.6 b s), one plaquette and the six of a cube' % (d,b), one+2*e1 <= r and six+2*e6 <= r**6, '%.3f <= %.3f, %.2f <= %.2f; b<s> = %.2f' % (one, r, six, r**6, b*np.mean([v.mean() for v in s.values()])))
    e, m_, n_ = 0, 1, 2; T = U[e]; rl = lambda a, k: np.roll(a,-1,axis=k); nxt = lambda q: qmul(qmul(T, rl(U[q],e)), conj(rl(T,q)))
    X = qmul(nxt(m_), conj(U[m_]))[...,1:]; X1, X2 = X[o], rl(X,n_)[o]; pi = (U[n_][o], nxt(n_)[o]); si = 1-(pi[0]*pi[1]).sum(-1); sl = 1-qmul(nxt(m_), conj(U[m_]))[...,0]; sl = sl[o]+rl(sl,n_)[o]
    L, Rr, B, S = thB(pi, X1, X2, si, sl, b, .3*b, .5, .2*b, .15*b); a, ea = est(L)
    say('   Theorem B on the same fields, kappa = 0.3 b, B S/(b-nu) = 0.5, nu = 0.2 b and 0.15 b', a+2*ea <= Rr, '%.3f <= %.3f' % (a, Rr))
print('time %.0f s' % (time.time()-t0)); print('RESULT', 'OK' if OK else 'FAIL')
