# Second order in the free measure: Q = second-order part of 2 Vec(V_c^(1/2)) - Psi for nested midpoints, by momentum sums.
# U = exp(A), exp(A)exp(B) = exp(A + B + A x B + ...).  Free covariance of one colour, Feynman gauge: G(k) = 1/(b sum 4 sin^2(k/2)).
# For A = X e_mu e^(ikx) + Y e_nu e^(ik'x) (X, Y orthogonal colours) let Z_mu,nu(k,k') be the colour X x Y part. Then b^2 E|Q|^2 = 3 int int sum |Z|^2 G G'.
import numpy as np, sys, time
class Waves:
    """first-order link fields a (momentum k), b (momentum q) and second-order field c (momentum k+q), at base point 0; [sample, mu, nu, direction]"""
    def __init__(s, k, q):
        N = len(k); s.k, s.q = k, q; s.sp = np.ones(4)
        s.a = np.zeros((N,4,1,4), complex); s.b = np.zeros((N,1,4,4), complex)
        for m in range(4): s.a[:,m,0,m] = 1; s.b[:,0,m,m] = 1
        s.c = np.zeros((N,4,4,4), complex)
    def ph(s, D, n=1): return [np.exp(1j*n*s.sp[D]*p[:,D])[:,None,None] for p in (s.k, s.q, s.k+s.q)]
    def link(s, m, D=None, n=1):
        f = (s.a[...,m], s.b[...,m], s.c[...,m]); return f if D is None else tuple(x*p for x,p in zip(f, s.ph(D,n)))
def mul(*fs):                                                # log of a product of group elements to second order
    a, b, c = fs[0]
    for (a2,b2,c2) in fs[1:]: a, b, c = a+a2, b+b2, c+c2+a*b2-b*a2
    return a, b, c
neg = lambda f: tuple(-x for x in f)
mean = lambda f, g: tuple(.5*(x+y) for x,y in zip(f,g))      # the midpoint has no second-order term
def rot(T, v): return v[0], v[1], v[2]+2*(T[0]*v[1]-T[1]*v[0])   # Ad(exp T) v
def shift(w, v, D, n=1): return tuple(x*p for x,p in zip(v, w.ph(D,n)))
def step(w, D, psi, e, m):
    """one sub-step; psi = flux with averaged frames (recursion of section 3): h1/2 + h2 + h3/2 or the mean of the two copies, transported"""
    U = w.link(D); U2 = w.link(D, D)
    if D in (e,m):
        T2 = mul(U,U2); p1, p2 = rot(U, shift(w,psi,D)), rot(T2, shift(w,psi,D,2)); new = tuple(.5*x+y+.5*z for x,y,z in zip(psi,p1,p2))
    else: new = mean(psi, rot(U, shift(w,psi,D)))
    out = [None]*4
    for d in range(4): out[d] = mul(U,U2) if d == D else mean(w.link(d), mul(U, w.link(d,D), neg(w.link(D,d))))
    for i, f in enumerate('abc'): setattr(w, f, np.stack(np.broadcast_arrays(*[o[i] for o in out]), -1))
    w.sp[D] *= 2; return new
def plaq(w, e, m): return mul(w.link(e), w.link(m,e), neg(w.link(e,m)), neg(w.link(m)))
def thin(k, q, L, e, n, kk, m, mid=True):
    """second order of Psi with thin frames: base time line, then n, k, m in the slice with midpoint links; weights tent(t) tent(a)/L^4"""
    N = len(k); one = np.arange(2*L-1); tent = lambda T: L-abs(T-L+1); T = np.arange(2*L-1); S = np.arange(L)
    E = lambda p, d, X: np.exp(1j*np.multiply.outer(p[:,d], X)); w = Waves(k,q); x = plaq(w,e,m); r = k+q
    sm = lambda p, d, X, W: (E(p,d,X)*W).sum(1)
    We, Wn = tent(T), np.ones(L)
    dirs = [(e,T,We),(n,S,Wn),(kk,S,Wn),(m,T,We)]
    lin = lambda p: np.prod([sm(p,d,X,W) for d,X,W in dirs], 0)/L**4
    tot = lin(r)[:,None,None]*x[2]
    def pre(p, d, X): c = np.cumsum(E(p,d,X),1); return np.concatenate([0*c[:,:1], c[:,:-1]],1)   # sum over the links before position X
    for i,(d,X,W) in enumerate(dirs):                        # frame links in direction d with momentum p, flux with momentum p'
        for (p, p2, fr, fl, sg) in ((k,q,w.a,x[1],1),(q,k,w.b,x[0],-1)):
            f = np.ones(N, complex)
            for j2,(d2,X2,W2) in enumerate(dirs):
                f = f*(sm(p+p2,d2,X2,W2) if j2 < i else (pre(p,d,X)*E(p2,d,X)*W).sum(1) if j2 == i else sm(p2,d2,X2,W2))
            g = fr[...,d]
            if d != e and mid:                               # midpoint of U(t) and U(t+1) carried by the time links
                pe = np.exp(1j*p[:,e])[:,None,None]; pd = np.exp(1j*p[:,d])[:,None,None]; g = .5*(g+g*pe+fr[...,e]*(1-pd))
            tot = tot+sg*2*(f/L**4)[:,None,None]*g*fl
    return tot
def dens(r, J, alias):                                      # density w.r.t. dk/(2 pi)^4 of the multi-scale law; alias: shifted by 2 pi n/2^i, n in {-1,0,1}^4
    wrap = lambda x: abs((x+np.pi)%(2*np.pi)-np.pi); out = 0
    for s in range(J+1):
        if not alias: out = out+2.**(4*s)*(wrap(r).max(1) <= np.pi/2**s); continue
        for i in range(J+1):
            h = sum((wrap(r-2*np.pi*n/2**i) <= np.pi/2**s) for n in (-1,0,1))/3; out = out+2.**(4*s)*np.prod(h,1)/(J+1)
    return out/(J+1)
def draw(rng, N, J, alias):
    s = rng.integers(0,J+1,N); r = rng.uniform(-np.pi,np.pi,(N,4))/2.**s[:,None]
    if alias: r = r+2*np.pi*rng.integers(-1,2,(N,4))/2.**rng.integers(0,J+1,N)[:,None]
    return r
def sample(rng, N, J, side=None):
    """pairs (k,q): half independent, half with k+q small modulo the reciprocal lattices of the coarse levels; returns weights for both integrals"""
    if side:
        n = rng.integers(0, side**4-1, (2,N))+1; f = lambda x: 2*np.pi*np.stack([(x//side**i)%side for i in range(4)],1)/side
        c = 1-side**-4.; return f(n[0]), f(n[1]), c*c*np.ones(N), c*np.ones(N)
    k = draw(rng,N,J,False); q = draw(rng,N,J,False); B = rng.random(N) < .6; r = draw(rng,N,J,True); q = np.where(B[:,None], r-k, q)
    q = (q+np.pi)%(2*np.pi)-np.pi; fk = dens(k,J,False); return k, q, 1/(fk*(.4*dens(q,J,False)+.6*dens(k+q,J,True))), 1/fk
def run(j, N, e, m, rng, side=None, scales=False, only='all'):
    k, q, wkq, wk = sample(rng, N, j, side)
    G = lambda p: 1/np.maximum((4*np.sin(p/2)**2).sum(1),1e-30); wt = wkq*G(k)*G(q); w = Waves(k,q); psi = plaq(w,e,m); recs = []
    o = [d for d in range(4) if d not in (e,m)]
    for i in range(j):
        for D in range(4): psi = step(w, D, psi, e, m)
        v = plaq(w,e,m); recs.append(v)
    L = 2**j; Qav = v[2]-psi[2]; Qth = v[2]-thin(k,q,L,e,o[0],o[1],m)
    f = lambda Q: 3*(abs(Q)**2).sum((1,2))*wt
    v1 = ((abs(v[0])**2).sum((1,2))*wk*G(k))             # b x variance per colour
    r = [f(Qav), f(Qth), v1]; return [(x.mean(), x.std()/np.sqrt(N)) for x in r]
def slope(J, N, e, m, rng):                                  # averaged frames only, the same samples for every number of steps
    k, q, wkq, wk = sample(rng, N, J); G = lambda p: 1/np.maximum((4*np.sin(p/2)**2).sum(1),1e-30); wt = 3*wkq*G(k)*G(q); w = Waves(k,q); psi = plaq(w,e,m); out = []
    for i in range(J):
        for D in range(4): psi = step(w, D, psi, e, m)
        Q = plaq(w,e,m)[2]-psi[2]; out.append((abs(Q)**2).sum((1,2))*wt)
    return np.array(out)
if __name__ == '__main__' and len(sys.argv) > 2:
    rng = np.random.default_rng(int(sys.argv[2])); t0 = time.time(); print('averaged frames, common samples: b^2 E|Q|^2 after j = 1..5 steps')
    for (e,m) in ((3,0),(1,0),(3,2)):
        X = np.concatenate([slope(5, 5000, e, m, rng) for _ in range(int(sys.argv[1])//5000)], 1); n = X.shape[1]
        print('  plane (%d,%d): ' % (e,m)+', '.join('%.3f +- %.3f' % (x.mean(), x.std()/n**.5) for x in X)+'; increments '+', '.join('%.3f +- %.3f' % (d.mean(), d.std()/n**.5) for d in np.diff(X,axis=0)), flush=True)
    print('time %.0f s' % (time.time()-t0))
elif __name__ == '__main__':
    t0 = time.time(); rng = np.random.default_rng(5)
    # invariance test: a pure gauge change must rotate V and Psi in the same way, so Q does not change when a gradient is added to one wave
    k = rng.uniform(-2,2,(50,4)); q = rng.uniform(-2,2,(50,4)); L = 4
    def Q(k,q,gauge):
        w = Waves(k,q)
        if gauge:                                            # replace the polarisation mu = 0 of the first wave by e_0 + gradient: e^(ik_d) - 1
            w.a[:,0,0,:] += .7*(np.exp(1j*k)-1)
            if gauge == 2: pass
        a0 = w.a.copy(); psi = plaq(w,3,0)
        if gauge:                                            # second-order gauge change of the links: exp(X e(x)) U exp(-X e(x+d))
            lam = -.7*np.ones(50)[:,None,None]
            for d in range(4):
                pd = np.exp(1j*k[:,d])[:,None,None]
                # links exp(l) exp(Y b) exp(-l') : colour X x Y part  l*b + b*l'  (l = -0.7 e^(ikx))
                w.c[:,0:1,:,d] += (lam*w.b[...,d] + w.b[...,d]*lam*pd)
            psi = plaq(w,3,0)
        for i in range(2):
            for D in range(4): psi = step(w,D,psi,3,0)
        return (plaq(w,3,0)[2]-psi[2])[:,0]
    err = abs(Q(k,q,0)-Q(k,q,1)).max(); print('gauge invariance of Q (averaged frames): %.1e' % err); assert err < 1e-9
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 40000
    print('b^2 E|Q|^2 (sum of three components), infinite lattice; b x variance of the flux per colour')
    for (e,m) in ((3,0),(1,0),(3,2)):
        for j in range(1,6):
            R = [run(j, N//8, e, m, rng) for _ in range(8)]; M = [np.mean([r[i][0] for r in R]) for i in range(3)]; S = [np.sqrt(sum(r[i][1]**2 for r in R))/8 for i in range(3)]
            print('  plane (%d,%d) j=%d: averaged frames %.4f +- %.4f; thin frames %.3f +- %.3f; variance %.4f +- %.4f' % (e,m,j,M[0],S[0],M[1],S[1],M[2],S[2]), flush=True)
    for j in (1,2):
        R = [run(j, N//8, 3, 0, rng, side=8) for _ in range(8)]; M = [np.mean([r[i][0] for r in R]) for i in range(3)]; S = [np.sqrt(sum(r[i][1]**2 for r in R))/8 for i in range(3)]
        print('  8^4, plane (3,0) j=%d: averaged frames %.4f +- %.4f; thin %.3f +- %.3f; variance %.4f +- %.4f' % (j,M[0],S[0],M[1],S[1],M[2],S[2]), flush=True)
    print('time %.0f s' % (time.time()-t0))
