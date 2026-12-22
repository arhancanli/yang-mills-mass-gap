# Referee program 2 for ENERGY.md: the matrix M of Lemma 1, recomputed.  Own derivation (top-down recursion with memory, sparse forms, no box:
# the support is an output).  Then exact SU(2) fields on the cell: every intermediate inequality of the recursion, and an ascent on the final one.
import numpy as np, itertools, sys, math
from functools import lru_cache
ORDER = (0,1,2,3)
PLANES = {(0,1):((1,0,3,2),(1,0)), (0,2):((2,0,3,1),(2,0)), (0,3):((3,0,2,1),(3,0)), (1,2):((1,2,3,0),(2,1)), (1,3):((3,1,2,0),(3,1)), (2,3):((2,3,1,0),(2,3))}
def add(x, q, r=1): y = list(x); y[q] += r; return tuple(y)
def lin(*parts):
    o = {}
    for c, f in parts:
        if c:
            for k, v in f.items(): o[k] = o.get(k,0.)+c*v
    return o
def quad(*parts):                                                   # sum of c * (f tensor g)
    o = {}
    for p in parts:
        if len(p) == 2: c, F = p; it = F.items()
        else: c, f, g = p; it = (((a,b), u*v) for a,u in f.items() for b,v in g.items())
        if c:
            for k, v in it: o[k] = o.get(k,0.)+c*v
    return o
tot = lambda f: sum(f.values())
class Cell:
    """level L: directions 0..L-1 are blocked.  link (L,x,q), plaquette (L,x,q,r) q<r, x = fine coordinates."""
    def __init__(s, pl, d, sharp=True):
        s.pl, s.d = pl, d; (s.e,s.m,s.n,s.k), s.comb = PLANES[pl]; s.sharp = sharp; s.margin = s.margin2 = 9.; s.mem = {}
        s.stretch = 2*math.asin(d/2)/d                              # angle <= stretch * chord for chords <= d
    def st(s, L, q): return 2 if q < L else 1
    def memo(s, key, f):
        if key not in s.mem: s.mem[key] = f()
        return s.mem[key]
    def ang(s, L, x, q, r):                                         # angle of a plaquette of level L, linear form in the fine angles
        q, r = min(q,r), max(q,r); return s.memo(('a',L,x,q,r), lambda: s._ang(L,x,q,r))
    def pins(s, L, x, q, r):                                        # level L-1 pins of the four links: (x;q),(x+q;r) | (x;r),(x+r;q)
        D = L-1; return [s.ang(D,v,f,D) for v,f in ((x,q),(add(x,q,s.st(L,q)),r),(x,r),(add(x,r,s.st(L,r)),q))]
    def _ang(s, L, x, q, r):
        if L == 0: return {(x,q,r): 1.}
        D = L-1; a = s.ang(D,x,q,r); b = s.ang(D,add(x,D),q,r)
        if D in (q,r): return lin((.5,a),(1,b),(.5,s.ang(D,add(x,D,2),q,r)))
        P = s.pins(L,x,q,r); pb = max(map(tot,P))*s.d*s.stretch; co = math.cos(pb/2)**2
        lead = lin((.5/co,a),(.5/co,b),*[(pb/8/co,p) for p in P])   # chord of h_V <= [mean chord of the copies + (p1 p2 + p3 p4)/4]/cos^2
        y = tot(lead)*s.d*s.stretch; assert y < 1.9; f = 2*math.asin(y/2)/y if y > 1e-9 else 1.
        pv = 1.1*max(pb, (tot(a)+tot(b))/2*s.d*1.01); doc = (1+pv*pv/20)/math.cos(max(map(tot,P))*s.d*1.01/2)**2
        s.margin = min(s.margin, doc/(f/co))                        # document's factor / factor obtained with chord <= angle
        am, Em = (tot(a)+tot(b))/2*s.d*s.stretch, pb/8*sum(map(tot,P))*s.d*s.stretch                       # sharper: mean chord <= 2 sin(mean angle/2)
        aa, EE = np.meshgrid(np.linspace(0,am,41), np.linspace(0,Em,41)); aa, EE = aa.ravel()[1:], EE.ravel()[1:]
        s.margin2 = min(s.margin2, float(np.min(doc*(aa+EE)/(2*np.arcsin((2*np.sin(aa/2)+EE)/co/2)))))
        return lin((f,lead))
    def path(s, L, x, q):                                           # representative path of fine links
        if L == 0: return [(x,q)]
        D = L-1; return s.path(D,x,D)+s.path(D,add(x,D),D) if q == D else s.path(D,x,q)
    def dev(s, L, x, q):
        if L == 0: return {}
        D = L-1
        return s.memo(('d',L,x,q), lambda: lin((1,s.dev(D,x,D)),(1,s.dev(D,add(x,D),D))) if q == D else lin((1,s.dev(D,x,q)),(.5,s.ang(D,x,q,D))))
    def late(s, L): return any(j >= L for j in (s.n,s.k))           # an average over copies still to come after level L
    def terms(s, L, x):                                             # Vec h_L(x) = sum w Ad(path) Vec X_p + rest; entries (plaquette, w, path, start of the path)
        if L == 0: return [((x,)+s.pl, 1., [], x)]
        D = L-1; y, z = add(x,D), add(x,D,2)
        if D in s.pl:
            if not s.late(L): return [(p,w/2,g,o) for p,w,g,o in s.terms(D,x)]+s.terms(D,y)+[(p,w/2,g,o) for p,w,g,o in s.terms(D,z)]
            a, b = s.path(D,x,D), s.path(D,y,D)
            return [(p,w/2,g,x) for p,w,g,o in s.terms(D,x)]+[(p,w,a+g,x) for p,w,g,o in s.terms(D,y)]+[(p,w/2,a+b+g,x) for p,w,g,o in s.terms(D,z)]
        return [(p,w/2,g,x) for p,w,g,o in s.terms(D,x)]+[(p,w/2,s.path(D,x,D)+g,x) for p,w,g,o in s.terms(D,y)]
    def wt(s, L, x): return lin(*[(w,{p:1.}) for p,w,_,_ in s.terms(L,x)])
    def rest(s, L, x): return s.memo(('r',L,x), lambda: s._rest(L,x))
    def _rest(s, L, x):
        if L == 0: return {}
        D = L-1; y, z = add(x,D), add(x,D,2)
        if D in s.pl:
            a, b, c = (s.ang(D,v,*s.pl) for v in (x,y,z)); pb = max(tot(a),tot(b),tot(c))*s.d*s.stretch
            R = [(1,s.rest(D,y)),(.5,s.rest(D,x)),(.5,s.rest(D,z)),(.5+pb/4,c,b),(.25,a,c),(.5,b,a),(pb/16,a,a),(pb/16,c,c)]
            if s.late(L): u, v = s.dev(D,x,D), s.dev(D,y,D); R += [(2,u,s.wt(D,y)),(1,lin((1,u),(1,v)),s.wt(D,z))]
            return quad(*R)
        P = s.pins(L,x,*s.pl); pb = max(map(tot,P))*s.d*s.stretch; hp, hm = s.ang(D,x,*s.pl), s.ang(D,y,*s.pl)
        return quad((.5,s.rest(D,x)),(.5,s.rest(D,y)),(.25,lin((1,hp),(1,hm)),lin((1,P[2]),(1,P[3]))),(.25,P[0],P[1]),(.25,P[2],P[3]),
                    (pb/8,lin((1,P[0]),(1,P[1])),s.ang(L,x,*s.pl)),(1,s.dev(D,x,D),s.wt(D,y)))
    def sweep(s, link, base):                                       # angle of a fine link in the comb gauge based at `base`
        x, q = link; ax = list(s.comb)+[s.n,s.k]; o = {}; i = ax.index(q)
        for j in (3,2,1,0):
            if j <= i: break
            while x[ax[j]] != base[ax[j]]:
                assert x[ax[j]] > base[ax[j]]; x = add(x,ax[j],-1); p = (x,min(q,ax[j]),max(q,ax[j])); o[p] = o.get(p,0)+1.
        return o
    def final(s):
        o = (0,0,0,0); parts = [(1,s.rest(4,o))]; W = {}; tree = set(); groups = {}
        for p, w, g, start in s.terms(4,o):
            x = p[0]; W[p] = W.get(p,0)+w; v = [(1,s.sweep(l,start)) for l in g]; b0 = list(start); b0[s.e], b0[s.m] = x[s.e], x[s.m]; b0 = tuple(b0)
            assert start[s.n] == start[s.k] == 0
            way = ([(b0,s.n)] if x[s.n] else [])+([(add(b0,s.n,x[s.n]),s.k)] if x[s.k] else [])
            for y, q in way: t = (y,min(q,s.e),max(q,s.e)); tree.add(t); v.append((.5,{t:1.}))
            parts.append((2*w, lin(*v), {p:1.})); groups.setdefault((x[s.e],x[s.m]), {}).setdefault(p, 0.); groups[(x[s.e],x[s.m])][p] += w
        M = quad(*parts); S = {}
        for (a,b), c in M.items(): S[(a,b)] = S.get((a,b),0)+c/2*s.stretch**2; S[(b,a)] = S.get((b,a),0)+c/2*s.stretch**2
        return dict(M=S, W=W, tree=sorted(tree), groups=groups, abs=s.ang(4,o,*s.pl))
# ------------------------------------------------------------ exact fields on the cell
def qm(a, b):
    a0,a1,a2,a3 = np.moveaxis(a,-1,0); b0,b1,b2,b3 = np.moveaxis(b,-1,0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2, a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0], -1)
qc = lambda a: a*np.array([1,-1,-1,-1.]); un = lambda a: a/np.linalg.norm(a,axis=-1,keepdims=True); V3 = lambda q: q[...,1:]; nn = lambda v: np.linalg.norm(v,axis=-1)
def ex(v): n = nn(v)[...,None]; return np.concatenate([np.cos(n), np.sinc(n/np.pi)*v], -1)
ANG = lambda q: 2*np.arcsin(np.minimum(1, nn(q-np.array([1,0,0,0.]))/2))
rot = lambda g, X: V3(qm(qm(g, np.concatenate([np.zeros(X.shape[:-1]+(1,)),X],-1)), qc(g)))
class Field:
    def __init__(s, U): s.U, s.mem = U, {}
    def link(s, L, x, q):
        if L == 0: return s.U[(x,q)]
        k = (L,x,q)
        if k not in s.mem:
            D = L-1; a = s.link(D,x,D)
            if q == D: s.mem[k] = qm(a, s.link(D,add(x,D),D))
            else: s.mem[k] = un(s.link(D,x,q)+qm(qm(a, s.link(D,add(x,D),q)), qc(s.link(D,add(x,q,2 if q < D else 1),D))))
        return s.mem[k]
    def plaq(s, L, x, q, r):
        f = lambda j: 2 if j < L else 1
        return qm(qm(s.link(L,x,q), s.link(L,add(x,q,f(q)),r)), qc(qm(s.link(L,x,r), s.link(L,add(x,r,f(r)),q))))
    def walk(s, g):
        o = None
        for x, q in g: o = s.U[(x,q)] if o is None else qm(o, s.U[(x,q)])
        return o
def box(pl): return [4 if i in pl else 2 for i in range(4)]
def links(pl): B = box(pl); return [(x,q) for x in itertools.product(*map(range,B)) for q in range(4) if x[q]+1 < B[q]]
def plaqs(pl): B = box(pl); return [(x,q,r) for x in itertools.product(*map(range,B)) for q in range(4) for r in range(q+1,4) if x[q]+1 < B[q] and x[r]+1 < B[r]]
def main_terms(F, C, G):
    """sum over groups of |sum over p of w_p Ad(gamma_p(Umid)) X_p|"""
    e, out = C.e, 0
    for (t,a), g in G['groups'].items():
        acc = 0
        for (x,_,_), w in g.items():
            b0 = [0]*4; b0[e], b0[C.m] = t, a; b0 = tuple(b0); fr = None
            for y, q in ([(b0,C.n)] if x[C.n] else [])+([(add(b0,C.n,x[C.n]),C.k)] if x[C.k] else []):
                u = F.U[(y,q)]; u2 = qm(qm(F.U[(y,e)], F.U[(add(y,e),q)]), qc(F.U[(add(y,q),e)])); mid = un(u+u2); fr = mid if fr is None else qm(fr, mid)
            X = V3(F.plaq(0,x,*C.pl)); acc = acc+w*(X if fr is None else rot(fr, X))
        out = out+nn(acc)
    return out
def test_fields(rng, pl, R, kind, d):
    U = {}
    for (x,q) in links(pl):
        if kind == 'rough': v = rng.normal(size=(R,3))*.02
        elif kind == 'sparse': v = rng.normal(size=(R,3))*.05*(rng.random((R,1)) < .05)
        else: v = SM[q]+sum(x[r]*SB[q][r] for r in range(4))
        U[(x,q)] = ex(v)
    return Field(U)
if __name__ == '__main__':
    import os; sys.dont_write_bytecode = True; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); import certificate as doc
    ok = True; rng = np.random.default_rng(5); d = .08
    print('1. M recomputed at d = %.2f against certificate.py' % d)
    for pl in PLANES:
        C = Cell(pl, d); G = C.final(); E = doc.expansion(*PLANES[pl][0], d, PLANES[pl][1]); P = plaqs(pl); inv = {p:i for p,i in E['idx'].items()}
        A = np.zeros((E['NP'],)*2)
        for (a,b), c in G['M'].items(): A[inv[a],inv[b]] = c
        both = np.maximum(A, E['M']) > 1e-12; ratio = (A[both]/np.maximum(E['M'][both],1e-300)); ab = np.zeros(E['NP'])
        for p, c in G['abs'].items(): ab[inv[p]] = c
        good = ratio.max() <= 1+1e-9 and (ab <= E['Abs']*(1+1e-9)).all() and set(inv) == set(P) and len(P) == 148 and C.margin2 >= 1 and \
               sorted(inv[t] for t in G['tree']) == E['tree'] and all(abs(E['W'][inv[p]]-w) < 1e-12 for p,w in G['W'].items()) and abs(sum(G['W'].values())-4) < 1e-12
        ok &= good
        print('   plane %s: sum M mine %.2f, document %.2f; entrywise mine/document between %.4f and %.4f; sum a_p %.3f / %.3f; angle factor of the document is safe by %.4f; tree, weights, 148 plaquettes agree: %s'
              % (pl, A.sum(), E['M'].sum(), ratio.min(), ratio.max(), ab.sum(), E['Abs'].sum(), C.margin, good), flush=True)
    print('   factor (1 + pv^2/20)/cos^2 of the document against the factor needed, smallest quotient over all uses')
    for name, d1 in (('th 0.01',6.3/390000**.5),('th 0.03',6.3/54500**.5),('th 0.06',6.3/17700**.5),('th 0.12',6.3/6400**.5),('th 0.25',6.3/2400**.5),('sets 0.06',16/80000**.5),('sets 0.12',16/29000**.5),('sets 0.25',16/9500**.5)):
        q = []
        for pl in PLANES: C = Cell(pl, d1); C.final(); q.append((C.margin, C.margin2))
        ok &= min(x[1] for x in q) >= 1; print('      %-9s d = %.4f: %.6f with chord <= angle, %.6f with mean chord <= 2 sin(mean angle/2)' % (name, d1, min(x[0] for x in q), min(x[1] for x in q)))
    print('2. Every intermediate inequality on exact fields of the cell (largest ratio left/right; must be <= 1)')
    for pl in PLANES:
        C = Cell(pl, .16); G = C.final(); top = dict(angle=0, dev=0, rest=0, final=-9); PL_ = plaqs(pl); kinds = 0
        for kind in ('rough','sparse','smooth'):
            R = 400; sc = .1*rng.random((R,1)); SM = [rng.normal(size=(R,3))*sc for _ in range(4)]; SB = [[rng.normal(size=(R,3))*.012 for _ in range(4)] for _ in range(4)]
            F = test_fields(rng, pl, R, kind, .16); an = {p: ANG(F.plaq(0,*p)) for p in PL_}; ch = {p: 2*np.sin(an[p]/2) for p in PL_}
            good = np.max([ch[p] for p in PL_], 0) <= .16; kinds += good.mean()/3
            ev = lambda f: sum(c*an[p] for p,c in f.items()) if f else np.zeros(R); eq = lambda f: sum(c*an[a]*an[b] for (a,b),c in f.items()) if f else np.zeros(R)
            rr = lambda l, r: float(np.where(good & (l > 1e-7), l/np.maximum(r,1e-300), 0).max())
            for key in list(C.mem):
                if key[0] == 'a' and key[1] > 0: top['angle'] = max(top['angle'], rr(ANG(F.plaq(*key[1:])), ev(C.mem[key])))
                if key[0] == 'd' and key[1] > 0: top['dev'] = max(top['dev'], rr(ANG(qm(F.link(*key[1:]), qc(F.walk(C.path(*key[1:]))))), ev(C.mem[key])))
                if key[0] == 'r' and key[1] > 0 and (C.late(key[1]) or C.late(key[1]-1) or key[1] < 4 and not any(D < key[1] and D in pl and not C.late(D+1) for D in range(4))):
                    s = 0
                    for p, w, g, o in C.terms(key[1],key[2]): X = V3(F.plaq(0,*p)); s = s+w*(rot(F.walk(g),X) if g else X)
                    top['rest'] = max(top['rest'], rr(nn(V3(F.plaq(key[1],key[2],*pl))-s), eq(C.mem[key])))
            lhs = nn(V3(F.plaq(4,(0,0,0,0),*pl)))-main_terms(F,C,G); rhs = sum(c*ch[a]*ch[b] for (a,b),c in G['M'].items()); top['final'] = max(top['final'], float((lhs/rhs)[good].max()))
        ok &= max(top.values()) <= 1+1e-6                             # equality occurs (one non-trivial pin), rounding only
        print('   plane %s: angle %.7f, frame deviation %.7f, remainder of Vec h %.3f, final inequality %.3f   (share of fields inside c <= d: %.2f)' % (pl, top['angle'], top['dev'], top['rest'], top['final'], kinds), flush=True)
    print('3. Ascent on the final ratio (random directions, 60 restarts x 400 steps), fields of size about 0.02')
    for pl in ((0,1),(2,3)):
        C = Cell(pl, .16); G = C.final(); LK = links(pl); R = 60; A = rng.normal(size=(len(LK),R,3)); Mk = list(G['M'].items()); PL_ = plaqs(pl); ix = {p:i for i,p in enumerate(PL_)}
        Mm = np.zeros((148,148)); [Mm.__setitem__((ix[a],ix[b]), c) for (a,b),c in Mk]
        def val(A):
            A = .3*A/np.sqrt((A**2).sum((0,2)))[None,:,None]; F = Field({l: ex(A[i]) for i,l in enumerate(LK)}); c = np.stack([2*np.sin(ANG(F.plaq(0,*p))/2) for p in PL_])
            return (nn(V3(F.plaq(4,(0,0,0,0),*pl)))-main_terms(F,C,G))/np.einsum('pr,pq,qr->r', c, Mm, c)
        best = val(A); step = np.full(R, .3)
        for it in range(400):
            m = rng.random((len(LK),R,1)) < (.02 if it % 2 else 1.); B = A+rng.normal(size=A.shape)*m*step[None,:,None]*(5 if it % 2 else 1); v = val(B); up = v > best
            A = np.where(up[None,:,None], B, A); best = np.where(up, v, best); step = np.clip(np.where(up, step*1.5, step*.97), 1e-3, 1.)
        ok &= best.max() <= 1; print('   plane %s: largest ratio reached %.3f' % (pl, best.max()), flush=True)
    print('RESULT', 'OK' if ok else 'FAIL')
