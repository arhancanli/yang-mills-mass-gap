# Floating-point checks for FRAMES.md. Blocking, fluxes and heat bath are written here; only the matrix rows R come from cell.py.
import numpy as np, itertools, time, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cell import Cell, PL
from scipy.special import ive
from scipy.linalg import expm, sqrtm
rng = np.random.default_rng(3); t0 = time.time(); V3 = lambda q: q[...,1:]; nn = lambda x: np.linalg.norm(x,axis=-1)
def mul(a,b):
    v, w = a[...,1:], b[...,1:]; r = np.empty(np.broadcast_shapes(a.shape,b.shape)); r[...,0] = a[...,0]*b[...,0]-(v*w).sum(-1)
    r[...,1:] = a[...,:1]*w+b[...,:1]*v+np.cross(v,w); return r
cj = lambda a: a*np.array([1,-1,-1,-1.]); un = lambda a: a/np.linalg.norm(a,axis=-1,keepdims=True)
def ad(g,v): q = np.zeros(v.shape[:-1]+(4,)); q[...,1:] = v; return mul(mul(g,q),cj(g))[...,1:]
ex = lambda v: np.concatenate([np.cos(nn(v))[...,None], np.sinc(nn(v)/np.pi)[...,None]*v],-1)
sh = lambda a,d,n=1: np.roll(a,-n,axis=d)
def plaq(U,m,n,s): return mul(mul(U[m],sh(U[n],m,s[m])),mul(cj(sh(U[m],n,s[n])),cj(U[n])))   # lattice with spacings s, stored on all sites
def substep(U, D, s, psi=None, e=0, m=0):
    """midpoint sub-step kept on every site (translates); psi[x] = flux with averaged frames based at x"""
    T = sh(U[D],D,s[D]); T2 = mul(U[D],T); W = [None]*4
    for d in range(4): W[d] = T2 if d == D else un(U[d]+mul(mul(U[D],sh(U[d],D,s[D])),cj(sh(U[D],d,s[d]))))
    if psi is not None:
        a = ad(U[D],sh(psi,D,s[D])); psi = .5*psi+a+.5*ad(T2,sh(psi,D,2*s[D])) if D in (e,m) else .5*(psi+a)
    s = list(s); s[D] *= 2; return W, s, psi
def heat(U, b, sweeps):
    L = U[0].shape[:4]; par = np.indices(L).sum(0)%2
    for _ in range(sweeps):
        for m in range(4):
            for p in (0,1):
                st = 0
                for n in range(4):
                    if n != m:
                        o = sh(U[n],n,-1); st = st+mul(mul(sh(U[n],m),cj(sh(U[m],n))),cj(U[n]))+mul(mul(cj(sh(o,m)),cj(sh(U[m],n,-1))),o)
                A = st[par==p]; k = nn(A); x0 = np.zeros_like(k); todo = np.ones(k.shape,bool)
                while todo.any():                            # Kennedy-Pendleton
                    r = 1-rng.random((3,)+k.shape); l2 = -(np.log(r[0])+np.cos(2*np.pi*r[1])**2*np.log(r[2]))/(2*b*k)
                    ok = (rng.random(k.shape)**2 <= 1-l2)&todo; x0 = np.where(ok,1-2*l2,x0); todo &= ~ok
                v = rng.normal(size=k.shape+(3,)); v *= (np.sqrt(1-x0**2)/nn(v))[...,None]
                U[m][par==p] = mul(np.concatenate([x0[...,None],v],-1),cj(A)/k[...,None])
    return U
def cold(L,R): return [np.tile(np.array([1.,0,0,0]),(L,)*4+(R,1)) for _ in range(4)]
def thin(U, e, m, L):
    """Psi: thin frames, base time line, then n, k, m with midpoints of U(t) and U(t+1); one base point"""
    n, k = [q for q in range(4) if q not in (e,m)]; nxt = lambda q: mul(mul(U[e],sh(U[q],e)),cj(sh(U[e],q))); mid = {q: un(U[q]+nxt(q)) for q in (n,k,m)}
    f = V3(mul(nxt(m),cj(U[m]))); tent = L-abs(np.arange(2*L-1)-L+1)
    for q, w in ((m,tent),(k,np.ones(L)),(n,np.ones(L)),(e,tent)):
        g = mid[q] if q != e else U[e]; out = 0; G = None
        for a in range(len(w)): out = out+w[a]*(sh(f,q,a) if G is None else ad(G,sh(f,q,a))); G = g if G is None else mul(G,sh(g,q,a))
        f = out
    return f/L**4
chord = lambda V: V3(V)/np.sqrt((1+np.maximum(V[...,:1],-1+1e-12))/2)          # 2 Vec(V^(1/2))
def block_all(U, e, m, j):
    s = [1]*4; psi = V3(plaq(U,e,m,s)); r = []
    for i in range(j):
        for D in range(4): U, s, psi = substep(U,D,s,psi,e,m)
        r.append((chord(plaq(U,e,m,s)), psi))
    return r
PART = sys.argv[1] if len(sys.argv) > 1 else '123'
if '1' in PART: print('1. The inequality |2 Vec V^(1/2)| <= |Psi| + sum R c^2, one and two complete steps, on 8^4')
worst = {1:0,2:0}; less = {1:0,2:0}
for j in (1,2) if '1' in PART else ():
    for (e,m) in ((3,0),(0,1),(3,2),(1,2)):
        for kind in ('thermal','sparse','smooth','twist'):
            d = .02 if j == 2 else .06; C = Cell(j,e,m,d); R = 12
            if kind == 'thermal': U = heat(cold(8,3),(5.5/d)**2,25)
            else:
                U = cold(8,R); amp = d*np.array([.3,1.])[rng.integers(0,2,R)][:,None]
                xs = np.stack(np.indices((8,)*4))[...,None,None]; B = rng.normal(size=(4,4,R,3)); B = (B-B.transpose(1,0,2,3))*.18*amp; a0 = rng.normal(size=(4,R,3))*.3*rng.random((1,R,1))
                for q in range(4):
                    if kind == 'sparse': U[q] = ex(rng.normal(size=U[q].shape[:-1]+(3,))*.25*amp*(rng.random(U[q].shape[:-1]+(1,)) < .03))
                    if kind == 'smooth': U[q] = ex(sum(xs[p]*B[p,q] for p in range(4)))
                    if kind == 'twist': U[q] = mul(ex(sum(xs[p]*B[p,q]*.5 for p in range(4))), ex(np.broadcast_to(.06*a0[q],U[q].shape[:-1]+(3,))))
            v = nn(block_all(U,e,m,j)[-1][0]); p = nn(thin(U,e,m,2**j)); c = np.stack([np.sqrt(np.maximum(0,2*(1-plaq(U,q,r,[1]*4)[...,0]))) for q,r in PL])
            sub = (slice(0,8,2 if j==1 else 4),)*4 if kind == 'thermal' else (slice(0,1),)*4; n = C.n
            for x in itertools.product(*[range(*z.indices(8)) for z in sub]):
                cc = c[(slice(None),)+np.ix_(*[(np.arange(n)+y)%8 for y in x])] if n < 8 else np.roll(c,[-y for y in x],axis=(1,2,3,4)); good = (cc*((C.R+C.A[C.t])>0)[...,None]).max((0,1,2,3,4)) <= d
                q = np.einsum('abcde,abcdef->f',C.R,cc**2); lhs = v[x]-p[x]
                if good.any(): worst[j] = max(worst[j],(lhs[good]/q[good]).max()); less[j] = max(less[j],lhs[good].max()/d)
    print('   steps %d: largest ratio (|2 Vec V^(1/2)| - |Psi|)/sum R c^2 = %.4f; [planted] without the quadratic term: %s; [planted] R/500: %s' % (j,worst[j],'refused' if less[j] > 0 else 'NOT refused','refused' if worst[j] > 1/500 else 'NOT refused'),flush=True); assert worst[j] <= 1
if '2' in PART: print('2. Heat bath on 8^4 against the free second order: b^2 E|Q|^2 (three components), Q = 2 Vec V^(1/2) - Psi; and b^2 (E|V|^2 - E|Psi|^2)')
for b in (40.,400.) if '2' in PART else ():
    acc = {}
    U = heat(cold(8,6),b,40)
    for rep in range(4):
        U = heat(U,b,12)
        for (e,m) in ((3,0),(1,0),(3,2)):
            for j,(v,psi) in enumerate(block_all(U,e,m,2),1):
                th = thin(U,e,m,2**j); f = lambda x: (x**2).sum(-1).mean((0,1,2,3)); acc.setdefault((j,(e,m)),[]).append(np.array([f(v-psi)*b*b,f(v-th)*b*b,f(v)*b/3,(f(v)-f(psi))*b*b]))
    for (j,p),x in sorted(acc.items()):
        x = np.concatenate(x,1); n = x.shape[1]; a, s = x.mean(1), x.std(1)/n**.5
        print('   b=%3.0f steps %d plane %s: averaged frames %.3f +- %.3f; thin %.2f +- %.2f; b x variance per colour %.4f; b^2 (E|V|^2 - E|Psi_av|^2) = %.2f +- %.2f' % (b,j,p,a[0],s[0],a[1],s[1],a[2],a[3],s[3]),flush=True)
print('   time %.0f s' % (time.time()-t0))
if '3' not in PART: sys.exit()
print('3. Frame lemma in a finite model: G = quaternion group, slice = 2 links (link 1 is the frame of link 2), random potentials, 3 time steps, trace')
Q8 = [np.array(v,float)*s for v in ((1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)) for s in (1,-1)]; idx = lambda q: int(np.argmin([np.abs(q-g).sum() for g in Q8]))
T8 = np.array([[idx(mul(a,b)) for b in Q8] for a in Q8]); inv = [idx(cj(a)) for a in Q8]
A8 = np.zeros((8,8)); [A8.__setitem__((T8[g,x],x),1/6) for x in range(8) for g in range(2,8)]; k1 = expm(1.1*(A8-np.eye(8))); h1 = expm(.55*(A8-np.eye(8)))
K, H = np.kron(k1,k1), np.kron(h1,h1); I = np.arange(64); a, c = I//8, I%8
S = np.zeros((64,64)); S[I, a*8+np.array([T8[T8[T8[x,2],inv[x]],y] for x,y in zip(a,c)])] = 1       # (Sf)(m1,m2) = f(m1, m1 i m1^-1 m2)
bad = np.zeros((64,64)); bad[I, c] = 1                                                             # collapses link 1 to the unit element: not measure preserving
top = [0,0,0]
def ratio(X, P):
    num = np.eye(64); den = np.eye(64)
    for q in P: num = num@(H@X@H*q); den = den@(K*q)
    return np.trace(num)/np.trace(den)
for rep in range(900):
    if rep%2: P = np.exp(-rng.normal(size=64)*rng.uniform(0,4))
    else: P = np.where(rng.random(64) < rng.uniform(.02,.5), 1., 10.**-rng.uniform(1,5))                # wells
    top[0] = max(top[0], ratio(S,[P]*3)); top[1] = max(top[1], ratio(bad,[P]*3)); top[2] = max(top[2], ratio(S,[P,P[rng.permutation(64)],P[rng.permutation(64)]]))
print('   largest E prod (T/K) = %.6f (bound 1); [planted] frame map that does not preserve the measure: %.3f, %s; [planted] slice factors that change with time: %.3f, %s' % (top[0],top[1],'refused' if top[1] > 1 else 'NOT refused',top[2],'refused' if top[2] > 1 else 'NOT refused'))
assert top[0] <= 1+1e-12 and top[1] > 1 and top[2] > 1
print('4. Two dimensions, SU(2), exact: E S(lam |Psi|) <= exp(lam^2 n/(2b)) for n independent plaquettes, and what happens after j steps')
x = (np.arange(20000)+.5)*np.pi/20000; Sx = lambda y: np.where(y > 1e-9, np.sinh(np.maximum(y,1e-9))/np.maximum(y,1e-9), 1)
for b, n, y in ((50.,16,3.),(400.,16,4.),(400.,64,4.)):
    lam = y*np.sqrt(b/n); w = np.sin(x)**2*np.exp(-b*(1-np.cos(x))); M = n*np.log((w*Sx(lam*np.sin(x))).sum()/w.sum()); B = lam**2*n/(2*b)
    print('   b=%3.0f n=%2d lam=%.1f: log E = %.4f, bound %.4f; [planted] 0.9 of the bound: %s' % (b,n,lam,M,B,'refused' if M > .9*B else 'NOT refused')); assert M <= B
for b in (400.,):
    r = np.arange(1,400); co = lambda j: (ive(r,b)/ive(1,b))**(4**j)
    tail = [1-((2/np.pi)*(np.sin(x)*(r[:,None]*co(j)[:,None]*np.sin(r[:,None]*x)).sum(0))[x < .25].sum()*np.pi/20000) for j in range(6)]
    print('   2D, b = 400, P(angle >= 0.25) after j = 0..5 steps: '+', '.join('%.3f' % t for t in tail)+'; Haar value %.3f' % (1-.25/np.pi+np.sin(.5)/(2*np.pi)))
print('5. U(1): the frames are trivial and the block angle is the linear flux; largest |angle V - Psi| after two steps on smooth random fields:', end=' ')
A = rng.normal(size=(4,8,8,8,8))*.02; F = lambda A,m,n,s: A[m]+np.roll(A[n],-s[m],m)-np.roll(A[m],-s[n],n)-A[n]; s = [1]*4; B = A.copy(); psi = F(A,3,0,s)
for i in range(2):
    for D in range(4):
        N = [None]*4
        for d in range(4): N[d] = B[D]+np.roll(B[D],-s[D],D) if d == D else .5*(B[d]+B[D]+np.roll(B[d],-s[D],D)-np.roll(B[D],-s[d],d))
        psi = .5*psi+np.roll(psi,-s[D],D)+.5*np.roll(psi,-2*s[D],D) if D in (3,0) else .5*(psi+np.roll(psi,-s[D],D)); B = np.array(N); s[D] *= 2
print('%.1e' % abs(F(B,3,0,s)-psi).max()); print('time %.0f s, RESULT OK' % (time.time()-t0))
