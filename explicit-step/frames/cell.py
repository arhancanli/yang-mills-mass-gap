# Bound for the block plaquette after j nested-midpoint steps:  |2 Vec(V_c^(1/2))| <= |Psi| + sum_p R_p c_p^2  when all c_p <= d,
# Psi = sum_l w_l Ad(gamma_l(Umid)) x_l with thin frames (base time line, then n, k, m in the slice) and ONE base point.
# Every estimate is a product of non-negative linear forms in the plaquette angles; only row sums are kept.
import numpy as np, sys
PL = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]; IX = {p:i for i,p in enumerate(PL)}
ix = lambda a,b: IX[(a,b) if a<b else (b,a)]
SAFE = 1+1e-9
class Cell:
    def __init__(s, j, e, m, d, order=None, quad=1.0, order_dirs=(0,1,2,3)):
        s.j, s.e, s.m, s.d = j, e, m, d; n = s.n = 2**(j+1); L = s.L = 2**j
        s.rho = 2*np.arcsin(d/2)/d; s.quad = quad
        o = [q for q in range(4) if q not in (e,m)]; s.order = order or (e, o[0], o[1], m)
        box = (6,)+(n,)*4; z = (0,)*4
        s.A = [np.zeros(box) for _ in PL]                    # angle(plaquette of the current lattice) <= A . angles
        for i in range(6): s.A[i][(i,)+z] = 1
        s.Dev = [np.zeros(box) for _ in range(4)]            # angle(averaged link, straight thin line)
        s.W = np.zeros((n,)*4); s.W[z] = 1; s.R = np.zeros(box); s.sp = [1]*4; s.t = ix(e,m)
        s.log = []
        for step in range(j):
            for D in order_dirs: s.sub(D)
            s.log.append((s.R.sum(), s.A[s.t].sum(), (s.W**2).sum(), s.W.sum()))
        # from Vec V to 2 Vec(V^(1/2)): 2 sin(a/2) - sin(a) <= a^3/8
        s.R += s.quad*s.q2(s.A[s.t], s.A[s.t], s.sup(s.A[s.t])/8)
        # frames: Umid instead of U(t) on the slice part of gamma_l; rotation by half of an electric plaquette angle, factor 2
        g = np.indices(s.W.shape); s.len = sum(g[q] for q in s.order[1:]); s.R[s.t] += .5*s.rho*s.W*s.len*s.quad
        for i, q in list(enumerate(s.order))[1:]:            # path order e, n, k, m: links in direction q at positions (Y_<q, l), l < Y_q
            s.spread(s.R, ix(e,q), i, q, .5*s.rho*s.quad*s.W)
        s.R *= SAFE
    def spread(s, R, plane, i, q, X, D=None, k=1):
        """add X_l to every link position in direction q of the path to l (times k positions in direction D)"""
        rest = tuple(s.order[i+1:]); Wm = X.sum(axis=rest, keepdims=True) if rest else X
        cum = np.flip(np.cumsum(np.flip(Wm, q), q), q) - Wm  # sum over Y_q > position
        sl = [slice(None)]*4
        for r in rest: sl[r] = slice(0,1)
        if D is not None: sl[D] = slice(0,k)
        R[plane][tuple(sl)] += cum
    def sh(s, a, D, k):
        ax = a.ndim-4+D; out = np.zeros_like(a); sl = [slice(None)]*a.ndim; so = list(sl); sl[ax] = slice(k,None); so[ax] = slice(0,s.n-k)
        cut = [slice(None)]*a.ndim; cut[ax] = slice(s.n-k,None); assert not a[tuple(cut)].any(), 'box too small'
        out[tuple(sl)] = a[tuple(so)]; return out
    def sup(s, A): return A.sum()*s.rho*s.d
    def q2(s, A, B, c): return c*s.rho**2*.5*(A*B.sum()+B*A.sum())      # c (A.angles)(B.angles) as a sum over c_p^2
    def rotated(s, D, k, T, c):
        """c sum_l W_l x_l at distance k in direction D with frames T gamma_l (T averaged links): price of going back to the standard path"""
        R = np.zeros_like(s.R); lin = s.rho*c*s.quad; g = np.indices(s.W.shape); pre = s.order[:s.order.index(D)]
        R += lin*s.W.sum()*T
        for i, q in enumerate(pre): s.spread(R, ix(q,D), i, q, lin*s.W, D, k)     # rectangle [0,Y_q) x [0,k) at the position Y_<q
        own = lin*s.W*(T.sum()+k*sum((g[q] for q in pre), np.zeros_like(s.W))); R[s.t] += s.sh(own, D, k)
        return R
    def sub(s, D):
        k = s.sp[D]; Aold = s.A; new = [None]*6
        for (q,r) in PL:
            i = ix(q,r); A = Aold[i]
            if D in (q,r):
                a1, a2, a3 = A, s.sh(A,D,k), s.sh(A,D,2*k); new[i] = (.5*a1+a2+.5*a3)*SAFE
                if i == s.t:
                    am = s.sup(A); err = s.q2(a3,a2,.5*(1+am))+s.q2(a1,a3,.25*(1+am))+s.q2(a1,a2,.5*(1+am))+s.q2(a1,a1,am/15)+s.q2(a3,a3,am/15)
                    T1 = s.Dev[D]; T2 = T1+s.sh(T1,D,k)
                    newR = .5*s.R+s.sh(s.R,D,k)+.5*s.sh(s.R,D,2*k)+s.quad*err+s.rotated(D,k,T1,1.)+s.rotated(D,2*k,T2,.5)
                    newW = .5*s.W+s.sh(s.W,D,k)+.5*s.sh(s.W,D,2*k)
            else:
                hp, hm = A, s.sh(A,D,k); kq, kr = s.sp[q], s.sp[r]
                pq, pr = Aold[ix(D,q)], Aold[ix(D,r)]        # pin angles (twice t) of the links q at x, r at x+q, r at x, q at x+r
                P1, P2, P3, P4 = pq, s.sh(pr,q,kq), pr, s.sh(pq,r,kr)
                av = s.sup(A)+s.sup(pq)+s.sup(pr)            # angle h_V <= angle h_+ + the four half pin angles (triangle inequality)
                pairs = [(hp,P3+P4,.25),(hm,P3+P4,.25),(P1,P2,.25),(P3,P4,.25),(P1,P1,av/8),(P2,P2,av/8)]
                lin = .5*(hp+hm)
                for X, Y, c in pairs: lin = lin + c*(.5*s.sup(X)*Y+.5*s.sup(Y)*X)
                cap = lin.sum()*s.rho*s.d; assert cap < .999 and av < np.pi/2, 'angles too large'
                new[i] = lin*(np.arcsin(cap)/cap)*SAFE
                if i == s.t:
                    err = sum(s.q2(X,Y,c) for X,Y,c in pairs)
                    newR = .5*(s.R+s.sh(s.R,D,k))+s.quad*err+s.rotated(D,k,s.Dev[D],.5)
                    newW = .5*(s.W+s.sh(s.W,D,k))
        s.Dev = [(s.Dev[q]+s.sh(s.Dev[q],D,k) if q == D else s.Dev[q]+.5*Aold[ix(D,q)])*SAFE for q in range(4)]
        s.A, s.R, s.W = new, newR*SAFE, newW; s.sp[D] *= 2
def exponent(C, b, th, lam, chi=.5, parts=False, cost=1.0):
    """log of the Chernoff bound on the event that all c_p <= d; of 2 lam R_p at most chi b goes into the exponential moment, the rest is paid with c_p <= d"""
    R, W = C.R, C.W; sel = W > 0; w = W[sel]; ln = C.len[sel]
    eps = 2.04*ln/((1-chi)*b)                                # frame clouds: 4 x (E tau)/2, E tau <= phi/(b' sin phi), phi <= 0.3, b' >= (1-chi) b
    kap = np.sqrt(2/b); full = 2*lam*R*(1+lam*w.max()/((1-chi)*b))   # last factor: centre of the bridge against Umid
    add = lam*w*eps; n1 = full[C.t].copy(); n1[sel] += add/kap; full[C.t] = n1
    nu = np.minimum(full, chi*b); rest = .5*(full-nu).sum()*C.d**2
    nl = b-nu[C.t][sel]; s = lam*w/nl
    if C.rho*C.d+1.05*s.max() > .3: return np.inf            # bridge end points within 0.3 (bridge.py)
    g = (nl*(1-np.sqrt(1-s**2))).sum(); x = lam*2*np.sin(th/2)
    fr = .5*(add*kap).sum(); noise = -1.5*np.log1p(-nu/b).sum(); lead = -(x-np.log(2*x)+np.log1p(-np.exp(-2*x)))
    t = lead+cost*g+fr+noise+rest
    return (t, lead, g, fr, noise, rest) if parts else t
def best(C, b, th, cost=1.0):
    s2 = (C.W**2).sum(); return min((exponent(C,b,th,f*b*th/s2,chi,cost=cost), f*b*th/s2, chi) for f in np.linspace(.1,1.1,26) for chi in (.02,.08,.25,.5))
def nplaq(C): return int((C.A[C.t]+C.R > 0).sum())           # plaquettes that occur in the bound
def tailA(b, d):                                             # Theorem A: P(c_p >= d) <= min e^(-nu d^2/2) (b/(b-nu))^(3/2)
    x = b*d*d/2; return (x/1.5)**1.5*np.exp(1.5-x) if x > 1.5 else 1.
CACHE = {}
def cell(j, e, m, d, quad=1.0):
    key = (j,e,m,round(d,6),quad)
    if key not in CACHE: CACHE[key] = Cell(j,e,m,d,quad=quad)
    return CACHE[key]
def total(j, e, m, b, th, d, cost=1.0, quad=1.0):
    C = cell(j,e,m,d,quad); t, lam, chi = best(C,b,th,cost); return np.exp(min(t,50))+nplaq(C)*tailA(b,d), lam, C
if __name__ == '__main__':
    import time
    for j in (1,2,3):
        t0 = time.time()
        for (e,m) in ((0,1),(1,0),(0,2),(2,0),(0,3),(3,0),(1,2),(2,1),(1,3),(3,1),(2,3),(3,2)) if j < 3 else ((3,0),(3,2)):
            C = Cell(j,e,m,.02 if j<3 else .002); print(j,(e,m),'sum R=%.1f max R=%.2f sum A=%.2f sum w=%.2f sum w^2=%.4f N=%d' % (C.R.sum(),C.R.max(),C.A[C.t].sum(),C.W.sum(),(C.W**2).sum(),nplaq(C)), flush=True)
        print('time %.1f' % (time.time()-t0))
