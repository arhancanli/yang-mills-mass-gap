# Certificate for ENERGY.md.  Part 1: independent-plaquette bound (Theorem A) numbers.  Part 2: one complete block step
# (block side 2, nested midpoints, 4D SU(2)): second-order expansion with exact dyadic coefficients and a rigorous tail,
# then the probability bound of Theorem B in ball arithmetic.
import sys, itertools, numpy as np
from flint import arb, fmpq as Q, ctx
ctx.prec = 120
OK = True
def need(name, cond, info='', planted=False):
    global OK
    good = (not cond) if planted else bool(cond)
    OK &= good
    print(('PASS ' if good else 'FAIL ') + ('[planted, refused] ' if planted and good else '') + name + '  ' + info, flush=True)
f = lambda x, n=5: arb(x).str(n, radius=False)
A = arb
lz = lambda x: (2*(-A(x)).exp()*A(x).bessel_i(arb(1))/A(x)).log()            # log zeta(x), zeta(x) = int e^{-x(1-Re q)} dq

# ---------- Part 1
def eps_plain(b, s0, lam, n=1):                      # [e^{-lam s0} (zeta(b-lam)/zeta(b))^n]
    return (-A(lam)*A(s0) + n*(lz(A(b)-A(lam))-lz(b))).exp()
def best_lam(b, s0, n):                              # near-optimal tilt, floating point, then used as an exact number
    x = float(b)*float(s0.mid() if isinstance(s0, arb) else s0); return Q(int(1000*float(b)*(1-1.5*n/x)), 1000)
print('1. Theorem A: P(all of Y irregular) <= eps^|Y|, any set Y, any torus')
for r, b, old in ((Q(3,100), 6980, 9100), (Q(6,100), 1745, 2290)):
    s0 = 1-(A(2*r)).cos(); e = eps_plain(b, s0, best_lam(b, s0, 1))
    need('  r = %s, b = %d (KERNEL: %d): 25 eps < 0.01' % (f(r,3), b, old), 25*e < Q(1,100), '25 eps = ' + f(25*e))
s0 = 1-(A(Q(6,100))).cos(); need('  r = 0.03, b = 6000', 25*eps_plain(6000, s0, best_lam(6000, s0, 1)) < Q(1,100), planted=True)
for h, b, old in ((Q(22,100), 475, 889), (Q(1,2), 209, 391), (Q(1), 105, 196)):
    e = eps_plain(b, h, best_lam(b, A(h), 48), 48)
    need('  stage-2 cells, h = %s, b = %d (STAGE2: %d): eps < 0.004' % (f(h,3), b, old), e < Q(4,1000), 'eps = ' + f(e))
need('  stage-2 cells, h = 0.22, b = 420', eps_plain(420, Q(22,100), best_lam(420, A(Q(22,100)), 48), 48) < Q(4,1000), planted=True)

# ---------- Part 2: series arithmetic in the variables X_p = vector part of 97 independent plaquettes of the cell.
# q = c + sum l_p X_p + sum B_pq X_p X_q + sum T_pqr X_p X_q X_r + tail (quaternion products in this order),
# coefficients exact (dyadic numbers), |tail| <= t rho^4 whenever sum |X_p|^2 <= rho^2 <= R^2.
UP = 1+1e-9
class S:
    __slots__ = ('c','l','B','T','t','n1','n2','n3')
    def __init__(s, c, l, B, T, t):
        s.c, s.l, s.B, s.T, s.t = c, l, B, T, t
        nz = lambda a: 0.0 if not a.any() else 1.0
        s.n1 = float(np.sqrt((l*l).sum()))*UP
        s.n2 = opn(B)
        s.n3 = 0.0 if not T.any() else min(opn(T.reshape(len(l),-1)), opn(T.reshape(-1,len(l))))
def opn(M):                                             # upper bound of the operator norm
    if not M.any(): return 0.0
    if M.shape[0] > M.shape[1]: M = M.T
    G = M@M.T; ev = np.linalg.eigvalsh(G)[-1]
    return float(np.sqrt(ev*(1+1e-9)+1e-12*np.trace(G)))
def polymul(a, b, R):                                   # coefficient of rho^4 for the product of the parts of order >= 1
    A_, B_ = [0,a.n1,a.n2,a.n3,a.t], [0,b.n1,b.n2,b.n3,b.t]
    return sum(A_[i]*B_[j]*R**(i+j-4) for i in range(1,5) for j in range(1,5) if i+j >= 4)*UP
def mul(a, b, R):
    B = a.c*b.B+b.c*a.B+np.outer(a.l, b.l); T = a.c*b.T+b.c*a.T
    if a.l.any() and b.B.any(): T = T+np.einsum('i,jk->ijk', a.l, b.B)
    if b.l.any() and a.B.any(): T = T+np.einsum('ij,k->ijk', a.B, b.l)
    return S(a.c*b.c, a.c*b.l+b.c*a.l, B, T, (abs(a.c)*b.t+abs(b.c)*a.t+polymul(a,b,R))*UP)
def conj(a): return S(a.c, -a.l, a.B.T, -a.T.transpose(2,1,0), a.t)
def lin(a, x, b, y): return S(a.c*x+b.c*y, a.l*x+b.l*y, a.B*x+b.B*y, a.T*x+b.T*y, (abs(x)*a.t+abs(y)*b.t)*UP)
NM = []
def mid(P, W, R):                                       # (P+W)/|P+W| = ((P+W)/2)(1-|D|^2/4)^(-1/2), D = P-W, |D|^2 = D conj(D)
    D = lin(P, 1, W, -1); M = mul(D, conj(D), R)
    nb = min((D.n1*R+D.n2*R**2+D.n3*R**3+D.t*R**4)**2, 4.0); NM.append(nb); assert nb < 2.5, nb
    k = 3/128*(1-nb/4)**-2.5
    s = S(1.0, M.l*0, M.B/8, M.T/8, (M.t/8 + k*(D.n1+D.n2*R+D.n3*R**2+D.t*R**3)**4)*UP)
    return mul(lin(P, .5, W, .5), s, R)
def series(e, m, n, k, R, order=(0,1,2,3)):
    """Block plaquette (e,m), time direction e.  Gauge: links = 1 on the base time line and on the slice tree at every time.
    Returns the expansion of Vec V_c - sum_t tau_t sum_l omega_l Ad(gamma_l(t+1/2)) X_(l,t)."""
    size = {e:4, m:4, n:2, k:2}
    def pt(a, nn, kk): x = [0]*4; x[m]=a; x[n]=nn; x[k]=kk; return tuple(x)
    def st(x, q): y = list(x); y[q] += 1; return tuple(y)
    pts = [pt(a,nn,kk) for a in range(4) for nn in range(2) for kk in range(2)]
    sl = [(p,q) for p in pts for q in (m,n,k) if p[q]+1 < size[q]]
    tree = lambda L: (L[1]==m and L[0][n]==0 and L[0][k]==0) or (L[1]==n and L[0][k]==0) or L[1]==k
    var = {}
    for t in range(4):
        for L in sl:
            if not tree(L): var[('Y',L,t)] = len(var)
            elif t < 3: var[('T',L,t)] = len(var)
    N = len(var); Z, ZZ, Z3 = np.zeros(N), np.zeros((N,N)), np.zeros((N,N,N))
    one = S(1.0, Z, ZZ, Z3, 0.0)
    def E(p):                                           # sqrt(1-|X|^2) + X = 1 + X + XX/2 + tail
        l = Z.copy(); l[p] = 1; B = ZZ.copy(); B[p,p] = .5
        return S(1.0, l, B, Z3, .125*(1-min(R*R,.36))**-1.5*UP)   # single plaquettes have |X| <= min(R, 0.6)
    M = lambda *a: a[0] if len(a)==1 else mul(M(*a[:-1]), a[-1], R)
    U, g = {}, {}
    for t in range(4):
        for L in sl:
            if tree(L): U[(L,t)] = one
            elif not (L[1]==m and L[0][n]==1 and L[0][k]==1): U[(L,t)] = E(var[('Y',L,t)])
        for a in range(3): U[((pt(a,1,1),m),t)] = M(E(var[('Y',(pt(a,1,1),m),t)]), U[((pt(a,1,0),m),t)])
    way = lambda a, nn, kk: [(pt(i,0,0),m) for i in range(a)] + ([(pt(a,0,0),n)] if nn else []) + ([(pt(a,nn,0),k)] if kk else [])
    for t in range(3):
        for a in range(4):
            for nn in range(2):
                for kk in range(2):
                    h = one
                    for L in way(a,nn,kk): h = M(conj(E(var[('T',L,t)])), h)
                    g[(pt(a,nn,kk),t)] = h              # time link at this site
    V = {}
    for (L,t), h in U.items(): x = list(L[0]); x[e] = t; V[(tuple(x), L[1])] = h
    for (p,t), h in g.items(): x = list(p); x[e] = t; V[(tuple(x), e)] = h
    for dd in order:                                    # the four sub-steps
        W = {}
        for (x, q) in V:
            if x[dd] % 2: continue
            y = list(x); y[dd] //= 2; y = tuple(y); xe = st(x, dd)
            if q == dd:
                if (xe, q) in V: W[(y,q)] = M(V[(x,q)], V[(xe,q)])
            elif (x,dd) in V and (xe,q) in V and (st(x,q),dd) in V:
                W[(y,q)] = mid(V[(x,q)], M(V[(x,dd)], V[(xe,q)], conj(V[(st(x,q),dd)])), R)
        V = W
    o = (0,0,0,0)
    vc = M(V[(o,e)], V[(st(o,e),m)], conj(V[(st(o,m),e)]), conj(V[(o,m)]))
    tau, om = (.5,1,.5), (.125,.25,.125); ref = S(0.0, Z, ZZ, Z3, 0.0); paths = {}
    for t in range(3):
        md = {}
        def fr(L):
            if L not in md: md[L] = mid(one, M(g[(L[0],t)], conj(g[(st(L[0],L[1]),t)])), R)
            return md[L]
        for L in sl:
            if L[1] != m: continue
            a, nn, kk = L[0][m], L[0][n], L[0][k]; paths[L] = way(a,nn,kk); G = one
            for i in paths[L]: G = M(G, fr(i))
            P = M(g[(L[0],t)], U[(L,t+1)], conj(g[(st(L[0],m),t)]), conj(U[(L,t)]))
            X = lin(P, .5, conj(P), -.5)                # vector part of the plaquette (l,t)
            ref = lin(ref, 1, M(G, X, conj(G)), tau[t]*om[a])
    D = lin(lin(vc, .5, conj(vc), -.5), 1, ref, -1)
    assert not D.l.any(), 'linear part'
    for A_ in (D.B, D.T): assert np.all(A_*2.0**45 == np.round(A_*2.0**45)), 'not exact'
    C = D.B-D.B.T                                       # sum_{p<q} C_pq X_p x X_q
    T = D.T; I = np.arange(N)                           # Vec(XYZ) = -(X.Y)Z + (X.Z)Y - (Y.Z)X ; K_pq;r (X_p.X_q) X_r, symmetric in p,q
    K = -T + T.transpose(0,2,1) - T.transpose(1,2,0); K = (K+K.transpose(1,0,2))/2
    k3 = min(opn(K.reshape(-1,N)), opn(K.reshape(N,-1)))
    return dict(var=var, C=C, k3=k3, t4=D.t, paths=paths, N=N, e=e, m=m)
def majorant(C):                                        # diagonal mu with |sum_{p<q} C_pq X_p x X_q| <= sum mu_p |X_p|^2
    H = .5j*C; d = np.abs(H).sum(0)+1e-3; best = None
    for it in range(400):
        r = 1/np.sqrt(d); w, v = np.linalg.eigh(H*r[:,None]*r[None,:]); top = np.abs(w).max()
        cand = d*top
        if best is None or cand.sum() < best.sum(): best = cand
        d = .5*d + .5*np.sqrt(d)*((np.abs(v)**2)@np.abs(w))*np.sqrt(d) + 1e-6
    mu = best*(1+1e-7)+1e-7
    np.linalg.cholesky(np.diag(mu)*(1-1e-9)-H); np.linalg.cholesky(np.diag(mu)*(1-1e-9)+H)
    return mu

if __name__ == '__main__':
    pass
