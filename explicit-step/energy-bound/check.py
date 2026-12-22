# Floating-point checks for ENERGY.md, written without the series code of certificate.py.
import warnings; warnings.filterwarnings('ignore')
import numpy as np, itertools, sys, time, os, io, contextlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
with contextlib.redirect_stdout(io.StringIO()): import certificate as cert
from scipy.special import ive, iv
rng = np.random.default_rng(7)
def qm(a, b):
    a0,a1,a2,a3 = np.moveaxis(a,-1,0); b0,b1,b2,b3 = np.moveaxis(b,-1,0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2, a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0], -1)
def qc(a): return a*np.array([1,-1,-1,-1.])
def nrm(a): return a/np.linalg.norm(a, axis=-1, keepdims=True)
def ex(v): n = np.linalg.norm(v, axis=-1, keepdims=True); return np.concatenate([np.cos(n), np.sinc(n/np.pi)*v], -1)
# lattice fields: U[mu] with axes (x0,x1,x2,x3,replica,4), periodic
def sh(a, mu, s=1): return np.roll(a, -s, axis=mu)
def plaq(U, m, n): return qm(qm(U[m], sh(U[n],m)), qm(qc(sh(U[m],n)), qc(U[n])))
def block(U, d):                                             # one midpoint sub-step in direction d
    ev = tuple(slice(0,None,2) if i == d else slice(None) for i in range(4)); W = [None]*4
    for m in range(4):
        if m == d: W[m] = qm(U[d], sh(U[d],d))[ev]
        else: W[m] = nrm(U[m] + qm(qm(U[d], sh(U[m],d)), qc(sh(U[d],m))))[ev]
    return W
def flux(U, e, m, n, k):
    """|Phi_t| for t = 0,1,2 of the cell at every even site, frames as in Theorem B (base time line, then mid-slice tree n, k)."""
    T0 = U[e]                                                # links to the next slice
    def nxt(q): return qm(qm(T0, sh(U[q],e)), qc(sh(T0,q)))  # link q of the next slice carried to this slice
    midl = {q: nrm(U[q]+nxt(q)) for q in (m,n,k)}
    X = qm(nxt(m), qc(U[m]))*np.array([0,1,1,1.])            # vector part of the plaquette (link m at x; time step) at x
    out = 0
    for a, w in ((0,.125),(1,.25),(2,.125)):
        for nn in range(2):
            for kk in range(2):
                G = None; pos = [0]*4
                def at(f): 
                    for ax in range(4): f = sh(f, ax, pos[ax])
                    return f
                for q in [m]*a+[n]*nn+[k]*kk:
                    g = at(midl[q]); G = g if G is None else qm(G, g); pos[q] += 1
                x = at(X); out = out + w*(x if G is None else qm(qm(G, x), qc(G)))
    return out
def cell_quantities(U, e, m, n, k):
    P = flux(U, e, m, n, k); base = U[e]; vec = .5*P; G = None
    for t, tau in ((1,1.),(2,.5)):
        G = base if G is None else qm(G, sh(base, e, 1)); vec = vec + tau*qm(qm(G, sh(P, e, t)), qc(G))
    norms = .5*np.linalg.norm(P,axis=-1) + np.linalg.norm(sh(P,e,1),axis=-1) + .5*np.linalg.norm(sh(P,e,2),axis=-1)
    V = U
    for d in range(4): V = block(V, d)
    vp = plaq(V, e, m); ev = (slice(0,None,2),)*4
    return vp, vec[ev], norms[ev]
def cell_action(U, e, m):                                    # 2 sum of s over ALL plaquettes in the cell (4 x 4 x 2 x 2)
    tot = 0; size = [4 if i in (e,m) else 2 for i in range(4)]
    for a, b in itertools.combinations(range(4), 2):
        s = 1-plaq(U,a,b)[...,0]
        for off in itertools.product(*[range(size[i]-(1 if i in (a,b) else 0)) for i in range(4)]):
            f = s
            for ax in range(4): f = sh(f, ax, off[ax])
            tot = tot+2*f
    return tot[(slice(0,None,2),)*4]
def heat(U, b, sweeps):                                      # Kennedy-Pendleton heat bath, even side
    L = U[0].shape[:4]; par = np.indices(L).sum(0)%2
    for _ in range(sweeps):
        for m in range(4):
            for p in (0,1):
                st = 0
                for n in range(4):
                    if n == m: continue
                    st = st + qm(qm(sh(U[n],m), qc(sh(U[m],n))), qc(U[n]))
                    un = sh(U[n],n,-1); st = st + qm(qm(qc(sh(un,m)), qc(sh(U[m],n,-1))), un)
                A = st[par==p]; k = np.linalg.norm(A,axis=-1); al = b*k
                x0 = np.zeros_like(k); todo = np.ones(k.shape, bool)
                while todo.any():
                    r = 1-rng.random((3,)+k.shape); lam2 = -(np.log(r[0])+np.cos(2*np.pi*r[1])**2*np.log(r[2]))/(2*al)
                    acc = (rng.random(k.shape)**2 <= 1-lam2) & todo; x0 = np.where(acc, 1-2*lam2, x0); todo &= ~acc
                v = rng.normal(size=k.shape+(3,)); v *= (np.sqrt(1-x0**2)/np.linalg.norm(v,axis=-1))[...,None]
                X = np.concatenate([x0[...,None], v], -1); U[m][par==p] = qm(X, qc(A)/k[...,None])
    return U
def cold(R, L=4): return [np.tile(np.array([1.,0,0,0]), (L,L,L,L,R,1)) for _ in range(4)]
t0 = time.time()
print('1. Theorem B, Monte Carlo on 4^4 (cells 4 x 4 x 2 x 2), Wilson action; exact second-order defect and size of the flux')
for b, R, sw in ((40,40,60),(400,40,60),(4000,40,60)):
    U = heat(cold(R), float(b), sw)
    if b == 40:
        g = [nrm(rng.normal(size=U[0].shape)) for _ in range(1)][0]
        U2 = [qm(qm(g,U[m]), qc(sh(g,m))) for m in range(4)]
        a1, a2 = cell_quantities(U,3,0,1,2), cell_quantities(U2,3,0,1,2)
        print('   gauge invariance of |V|, |Phi|: %.1e %.1e' % (abs(a1[0][...,0]-a2[0][...,0]).max(), abs(a1[2]-a2[2]).max()))
    sp = np.mean([(1-plaq(U,m,n)[...,0]).mean() for m,n in itertools.combinations(range(4),2)])
    for e,m,n,k in ((3,0,1,2),(1,0,2,3),(3,2,0,1)):
        vp, vec, no = cell_quantities(U,e,m,n,k); sv = np.linalg.norm(vp[...,1:],axis=-1); fl = np.linalg.norm(vec[...,1:],axis=-1)
        N = cell_action(U,e,m)
        print('   b=%5d (t,m)=(%d,%d): b mean s = %.3f; b E|Phi|^2/3 = %.3f (bound 0.5625); b E sin^2/3 = %.3f; b x defect | |Vec V|-|Phi| |: mean %.2f max %.2f; b mean N(all) = %.0f'
              % (b,e,m,b*sp, b*(fl**2).mean()/3, b*(sv**2).mean()/3, b*abs(sv-fl).mean(), b*abs(sv-fl).max(), b*N.mean()), flush=True)
        for y in (2.,4.,8.):                                 # tail against the bounds: 3 components, 9 components
            th = np.sqrt(y*.5625/b); P1 = (fl>=th).mean(); P2 = (no>=th).mean()
            B1 = min(1,(y/3)**1.5*np.exp(-(y-3)/2)) if y>3 else 1; B2 = min(1,(y/9)**4.5*np.exp(-(y-9)/2)) if y>9 else 1
            assert P1 <= B1 and P2 <= B2
            if e==3 and m==0: print('      y=%g: P(|Phi| >= th) = %.4f (bound %.3f), per time step %.4f (bound %.3f)' % (y,P1,B1,P2,B2))
    for lam in (.3,.6):                                      # Theorem A: exponential moments of plaquette sums
        s = [1-plaq(U,m,n)[...,0] for m,n in itertools.combinations(range(4),2)]
        c = sum(x[:2,:2,0,0] for x in s).sum((0,1)); n = 24
        z = lambda x: 2*ive(1,x)/x
        print('      log E exp(%.1f b sum of 24 plaquettes) = %.2f, bound %.2f' % (lam, np.log(np.exp(lam*b*c).mean()), n*np.log(z(b*(1-lam))/z(b))))
print('   time %.0f s' % (time.time()-t0))
print('2. 2D SU(2) torus, exact: E prod phi against M^n (A plaquettes, spin sum), phi = e^(lam s) on n plaquettes')
for b, lam, n, Ar in ((4.,2.,4,16),(4.,2.,16,16),(20.,10.,16,16),(1.,.5,16,64)):
    nu = np.arange(1,400); h = lambda x: ive(nu,x)*2/x       # coefficient int k chi_j / d_j, up to the common factor
    r = h(b-lam)/h(b); w = (h(b)/h(b)[0])**Ar; r = np.where(w>0,r,0)
    ex_ = (w*r**n).sum()/w.sum(); print('   b=%g lam=%g n=%d area=%d: %.6g <= %.6g ' % (b,lam,n,Ar,ex_,r[0]**n)); assert ex_ <= r[0]**n*(1+1e-12)
print('3. Gaussian theory, one colour, orientation (0,1), infinite-volume momentum integral: thick flux after j steps')
def gauss(L, M=8):
    q = 2*np.pi*(np.arange(M*L)+.5)/(M*L); s = 4*np.sin(q/2)**2; F = np.where(True, np.sin(L*q/2)**2/(L*np.sin(q/2))**2, 0)
    # block flux = sum of weights x fine flux; |weight|^2 = L^4 F0^2 F1^2 F2 F3; covariance of F_01 = (s0+s1)/(b sum s)
    if L*M > 64: return None
    s4 = s[:,None,None,None]+s[None,:,None,None]+s[None,None,:,None]+s[None,None,None,:]
    W = (F**2)[:,None,None,None]*(F**2)[None,:,None,None]*F[None,None,:,None]*F[None,None,None,:]*L**4*(s[:,None,None,None]+s[None,:,None,None])/s4
    # fold to block momenta: spectrum of the covariance on the block lattice
    C = W.reshape(L,M,L,M,L,M,L,M).sum((0,2,4,6))/L**4
    w2 = ((2*L*L+1)/(3*L*L))**2
    return C.mean(), C.max(), w2, [-.5*np.log(1-lam*C).mean() for lam in (.5,.9,.99)]
for L in (1,2,4,8): g = gauss(L); print('   L=%d: b x variance per block %.4f (bound |w|^2 = %.4f), largest eigenvalue %.4f (bound 1), log E exp(lam b/2 sum Phi^2) per block and colour at lam=.5,.9,.99: %.4f %.4f %.4f; bound %.3f %.3f %.3f'
    % ((L,)+(g[0],g[2],g[1])+tuple(g[3])+tuple(-.5*np.log(1-np.array([.5,.9,.99])))), flush=True)
print('4. The exact inequality of section 4 (matrix M from certificate.py) on fields: |Vec V| - sum w_g |Psi_g| <= c^T M c, angle V <= sum Abs angle')
def psi(U, e, m, n, k):
    T0 = U[e]; nxt = lambda q: qm(qm(T0, sh(U[q],e)), qc(sh(T0,q)))
    mn, mk = nrm(U[n]+nxt(n)), nrm(U[k]+nxt(k)); X = qm(nxt(m), qc(U[m]))*np.array([0,1,1,1.])
    a = X + qm(qm(mn, sh(X,n)), qc(mn)) + qm(qm(mk, sh(X,k)), qc(mk)); g = qm(mn, sh(mk,n)); return (a+qm(qm(g, sh(sh(X,n),k)), qc(g)))/4
def ineq(U, pl, d):
    (e,m,n,k), comb = cert.PL[pl]; E = cert.expansion(e,m,n,k,d,comb); V = U
    for D in range(4): V = block(V, D)
    v = plaq(V,*pl)[0,0,0,0]; P = np.linalg.norm(psi(U,e,m,n,k), axis=-1); main = 0
    for (t,a), g in E['groups'].items():
        x = [0]*4; x[e], x[m] = t, a; main = main+4*g[0][2]*P[tuple(x)]
    pq = {(q,r): plaq(U,q,r)[...,0] for q in range(4) for r in range(q+1,4)}
    c = np.stack([np.sqrt(np.maximum(0,2*(1-pq[(q,r)][x]))) for (x,q,r) in E['idx']]); ok = c.max(0) <= d
    quad = np.einsum('pr,pq,qr->r', c, E['M'], c); ang = np.arccos(np.clip(v[...,0],-1,1))
    lhs = np.linalg.norm(v[...,1:],axis=-1)-main
    return (lhs[ok]/quad[ok]).max(), (ang[ok]/(E['Abs']@(2*np.arcsin(c/2)))[ok]).max(), (lhs[ok]).max(), ok.mean()
worst = {}
for pl in cert.PL:
    rr = []
    for kind in ('thermal','sparse','smooth'):
        R = 300
        if kind == 'thermal': U = heat(cold(40), 3000., 30); d = .1
        else:
            U = cold(R); d = .2
            if kind == 'sparse':
                for mu in range(4): U[mu] = ex(rng.normal(size=U[mu].shape[:-1]+(3,))*.05*(rng.random(U[mu].shape[:-1]+(1,)) < .04))
            else:                                            # constant non-commuting field strengths plus constant links
                xs = np.stack(np.indices((4,4,4,4)))[...,None,None]; B = rng.normal(size=(4,4,R,3))*.03; a0 = rng.normal(size=(4,R,3))*.1*rng.random((1,R,1))
                for mu in range(4): U[mu] = ex(sum(xs[nu]*B[mu,nu][None,None,None,None] for nu in range(4))+a0[mu][None,None,None,None])
        rr.append(ineq(U, pl, d))
    a = [max(r[i] for r in rr) for i in range(3)]; worst[pl] = a
    print('   plane %s: largest ratio defect / c^T M c = %.3f, angle / linear bound = %.3f, fields in the region: %s' % (pl, a[0], a[1], ['%.2f' % r[3] for r in rr]), flush=True)
    assert a[0] <= 1 and a[1] <= 1
print('   [planted] M/20 would be enough:', 'refused' if max(w[0] for w in worst.values()) > .05 else 'NOT refused', '; [planted] without M:', 'refused' if max(w[2] for w in worst.values()) > 0 else 'NOT refused')
print('   the two sub-step inequalities of section 4 on random group elements:', end=' ')
R = 200000; rv = lambda s: ex(rng.normal(size=(R,3))*s*rng.random((R,1))); an = lambda q: 2*np.arcsin(np.minimum(1,np.linalg.norm(q-np.array([1,0,0,0.]),axis=-1)/2)); V3 = lambda q: q[...,1:]
nn_ = lambda x: np.linalg.norm(x,axis=-1); rt = lambda q: nrm(q+np.array([1,0,0,0.])); top = [0,0]
for sc in (.02,.1,.25):
    h1,h2,h3 = rv(sc),rv(sc),rv(sc); a1,a2,a3 = an(h1),an(h2),an(h3); pb = np.maximum(a1,np.maximum(a2,a3))
    l = nn_(V3(qm(qm(rt(h3),h2),rt(h1)))-V3(h1)/2-V3(h2)-V3(h3)/2); top[0] = max(top[0], (l/((1+pb)*(a3*a2/2+a1*a3/4+a1*a2/2)+pb/15*(a1**2+a3**2))).max())
    Vq,Vr1,Vr = rv(1.),rv(1.),rv(1.); Vq1 = qm(qm(qc(Vr),rv(sc)),qm(Vq,Vr1)); u = [rv(sc) for _ in range(4)]   # q, r at x+q, r, q at x+r
    cp = lambda s_: [qm(v, w if s_ > 0 else qc(w)) for v,w in zip((Vq,Vr1,Vr,Vq1),u)]
    hol = lambda L: qm(qm(L[0],L[1]), qc(qm(L[2],L[3]))); hv, hp, hm = hol((Vq,Vr1,Vr,Vq1)), hol(cp(1)), hol(cp(-1)); t = [an(x) for x in u]
    rhs = .5*(an(hp)+an(hm))*(t[2]+t[3])+t[0]*t[1]+t[2]*t[3]+.5*(t[0]**2+t[1]**2)*nn_(V3(hv))
    top[1] = max(top[1], (nn_(V3(hv)-V3(hp)/2-V3(hm)/2)/rhs).max())
print('largest ratio %.3f (in the plane), %.3f (two copies)' % tuple(top)); assert max(top) <= 1
print('5. Two complete steps, 8^4: thick flux with thin frames against the block plaquette')
def thick(U, e, m, n, k, L):
    T0 = U[e]; nxt = lambda q: qm(qm(T0, sh(U[q],e)), qc(sh(T0,q))); mid = {q: nrm(U[q]+nxt(q)) for q in (m,n,k)}
    X = qm(nxt(m), qc(U[m]))*np.array([0,1,1,1.]); tent = lambda a: L-abs(a-L+1); out = 0; one = np.zeros_like(X); one[...,0] = 1
    def line(q, r):                                          # products of r mid links from every site
        g = one
        for i in range(r): g = qm(g, sh(mid[q], q, i))
        return g
    N_, K_ = [line(n,i) for i in range(L)], [line(k,i) for i in range(L)]; perp = 0
    for i in range(L):
        for j in range(L): g = qm(N_[i], sh(K_[j], n, i)); perp = perp+qm(qm(g, sh(sh(X,n,i),k,j)), qc(g))
    for a in range(2*L-1): g = line(m,a); out = out+tent(a)*qm(qm(g, sh(perp,m,a)), qc(g))
    G = one; tot = 0
    for t in range(2*L-1): tot = tot+tent(t)*qm(qm(G, sh(out,e,t)), qc(G)); G = qm(G, sh(T0,e,t))
    return tot/L**4
for b in (40., 400.):
    U = heat(cold(6,8), b, 60); V = U
    for j in (1,2):
        for D in range(4): V = block(V, D)
        L = 2**j; f_ = thick(U,3,0,1,2,L)[(slice(0,None,L),)*4]; v = plaq(V,3,0)
        df = np.linalg.norm(np.abs(np.linalg.norm(v[...,1:],axis=-1)-np.linalg.norm(f_[...,1:],axis=-1))[...,None],axis=-1)
        print('   b = %3.0f, steps %d: b E|Phi|^2/3 = %.3f, b E sin^2/3 = %.3f, b x mean defect = %.2f, max %.2f' % (b, j, b*(f_**2).sum(-1).mean()/3, b*(v[...,1:]**2).sum(-1).mean()/3, b*df.mean(), b*df.max()), flush=True)
print('time %.0f s' % (time.time()-t0))
