# Independent check of cert2.py: other interval library (mpmath.iv), Bessel functions by their own series, 2D integrals as traces of dense
# integer matrices, label sets rebuilt as cycle + 2 x occupation numbers, cycle enumerators by a sum over Ising spins, tables from enum.c.
# No code or number is taken from cert2.py; only the lists of cells (cover2.log, cover2_080.log) are read, and every cell is evaluated again.
import sys, os, re, itertools
from functools import lru_cache
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..'))
from mpmath import iv, mpf
import check as c1                                              # first version of the second program (Bessel series, tails over the cycle space)
iv.prec = 90; I = iv.mpf; N = c1.N; ERR = I([-1e-15, 1e-15]); top = lambda x: I(x.b); bot = lambda x: I(x.a); sq = lambda x: x*x
big = lambda *a: max((top(x) for x in a), key=lambda x: mpf(x.a)); small = lambda *a: min((top(x) for x in a), key=lambda x: mpf(x.a)); nn = lambda x: I([max(x.a, 0), max(x.b, 0)])
def rt(x): return iv.sqrt(nn(x))
SZ = 24                                                          # labels kept in the 2D sums; the rest is below 1e-15 for couplings <= 1.8
AD = np.array([[int(abs(i-j) == 1) for j in range(SZ+12)] for i in range(SZ+12)], dtype=object); ONE_ = np.array([[int(i == j) for j in range(SZ+12)] for i in range(SZ+12)], dtype=object)
@lru_cache(None)
def S(k, h=0):                                                   # chi_1^k chi_2^h acting on characters
    m = ONE_
    for _ in range(k): m = m.dot(AD)
    for _ in range(h): m = m.dot(AD.dot(AD)-ONE_)
    return m
class Torus:                                                      # 2 x 2 torus, V at coupling x, twisted plaquette outside the insertions if t = 1
    def __init__(s, x, t):
        q = c1.ser(x)[0]; s.t = t; s.face = {0: [q[n] for n in range(SZ+4)]}
        for k in range(1, 5): p = s.face[k-1]; s.face[k] = [((n*p[n-1] if n else 0)+(n+2)*p[n+1])/(n+1) for n in range(len(p)-1)]
        s.c = {}
    def reg(s, ins, n):
        r = I(1)
        for k in ins: r *= s.face[k][n]
        return r
    def ring(s, ins, k=0, h=0):                                   # one region: insertions list (4 plaquettes), closed string chi_1^k chi_2^h
        key = ('r', tuple(sorted(ins)), k, h)
        if key not in s.c:
            M = S(k, h); s.c[key] = abs(sum((M[n, n]*(-1)**(s.t*n)*s.reg(ins, n) for n in range(SZ) if M[n, n]), I(0))+ERR)
        return s.c[key]
    def pair(s, i1, i2, A, B):                                    # two regions with insertion lists, strings A = (k,h), B between them
        key = ('p', tuple(sorted(i1)), tuple(sorted(i2)), A, B)
        if key not in s.c:
            M = S(*A)*S(*B); r1 = [s.reg(i1, n)*(-1)**(s.t*n) for n in range(SZ)]; r2 = [s.reg(i2, n) for n in range(SZ)]
            v = sum((M[n, m]*r1[n]*r2[m] for n in range(SZ) for m in range(max(0, n-8), min(SZ, n+9)) if M[n, m]), I(0)); s.c[key] = abs(v+ERR)
        return s.c[key]
    def D(s, a): return sum(((n+1)**2*s.face[0][n]**a for n in range(SZ)), I(0))+ERR
def weights(ns):                                                   # invariants in a product of spins: c_0 - c_2 of the weight count
    c = {0: 1}
    for n in ns:
        e = {}
        for j, z in c.items():
            for t in range(-n, n+1, 2): e[j+t] = e.get(j+t, 0)+z
        c = e
    return c.get(0, 0)-c.get(2, 0)
@lru_cache(None)
def labelsets(E0, E1):
    L = [((x, y), ((x+1) % 2, y)) for x in (0, 1) for y in (0, 1)]+[((x, y), (x, (y+1) % 2)) for x in (0, 1) for y in (0, 1)]
    side = [((x, y), (x, (y-1) % 2)) for x in (0, 1) for y in (0, 1)]+[((x, y), ((x-1) % 2, y)) for x in (0, 1) for y in (0, 1)]   # plaquettes (lower corner) on both sides
    V = [(x, y) for x in (0, 1) for y in (0, 1)]; r = {}
    for c in itertools.product((0, 1), repeat=8):
        if any(sum(c[i] for i in range(8) if v in L[i]) % 2 for v in V): continue
        for d in range(max(0, (E0-sum(c)+1)//2), (E1-sum(c))//2+1):
            for co in itertools.combinations(range(d+7), 7):
                k = [b-a-1 for a, b in zip((-1,)+co, co+(d+7,))]; n = [x+2*y for x, y in zip(c, k)]; mu = 1
                for v in V: mu *= weights([n[i] for i in range(8) if v in L[i] and n[i]])
                if not mu: continue
                todo = set(V); ar = []
                while todo:
                    st = [todo.pop()]; a = 1
                    while st:
                        f = st.pop()
                        for i in range(8):
                            if n[i] == 0 and f in side[i]:
                                for g in side[i]:
                                    if g in todo: todo.discard(g); st.append(g); a += 1
                    ar.append(a)
                key = (sum(n), tuple(n.count(j) for j in range(1, 11)), tuple(sorted(ar))); r[key] = r.get(key, 0)+mu
    return r
@lru_cache(None)
def windings():
    """All simple loops t of 4 links with flux on the 2 x 2 torus, found by search, with the topology that SEEDS2.md, section 4 uses. For each t and each of the
    straight strings x0, x1, y0, y1: 'near' (cut along both, the layer is a disc of 1 plaquette and an annulus of 3) or 'far' (one disc of 4 plaquettes, and
    each of the two loops has a link of its own). Anything else is an error."""
    sites = list(itertools.product((0, 1), repeat=2)); links = [(d, x, y) for d in 'xy' for x, y in sites]
    ends = {(d, x, y): ((x, y), ((x+1) % 2, y) if d == 'x' else (x, (y+1) % 2)) for d, x, y in links}
    faces = {(d, x, y): ((x, y), (x, (y-1) % 2) if d == 'x' else ((x-1) % 2, y)) for d, x, y in links}                # the plaquettes on the two sides
    def pieces(cut):                                              # (area, Euler characteristic) of the open pieces of the layer cut along the links in cut
        left = set(sites); out = []
        while left:
            comp = {left.pop()}; grow = True
            while grow:
                more = {g for l in links if l not in cut for g in faces[l] if set(faces[l]) & comp}-comp; grow = bool(more); comp |= more
            left -= comp; inner = [l for l in links if l not in cut and faces[l][0] in comp]
            free = [v for v in sites if not any(v in ends[l] for l in cut) and any(v in ends[l] for l in inner)]; out.append((len(comp), len(comp)-len(inner)+len(free)))
        return sorted(out)
    strings = [{('x', 0, a), ('x', 1, a)} for a in (0, 1)]+[{('y', a, 0), ('y', a, 1)} for a in (0, 1)]; found = []
    for t in map(set, itertools.combinations(links, 4)):
        if any(sum(v in ends[l] for l in t) != 2 for v in sites): continue
        reach = {(0, 0)}
        for _ in range(4): reach |= {v for l in t if set(ends[l]) & reach for v in ends[l]}
        flux = (sum(l[:2] == ('x', 0) for l in t) % 2, sum(l[0] == 'y' and l[2] == 0 for l in t) % 2)
        if len(reach) < 4 or flux == (0, 0): continue             # two separate strings; a plaquette
        assert pieces(t) == [(4, 0)]; rel = []                    # an annulus with all 4 plaquettes
        for g in strings:
            p = pieces(t | g); assert p in ([(1, 1), (3, 0)], [(4, 1)]) and t-g and g-t; rel.append('near' if len(p) == 2 else 'far')
        found.append((flux, tuple(rel)))
    assert sorted(found) == sorted([((1, 0), ('near',)*2+('far',)*2)]*4+[((0, 1), ('far',)*2+('near',)*2)]*4+[((1, 1), ('far',)*4)]*4)
    return tuple(sorted(set(r for _, r in found)))
TAB = c1.Table(); tabsum = c1.tab; rest = c1.rest
class Layered:                                                    # torus 2^3 as two layers; t: twist inside the layers
    def __init__(s, x, t, T=TAB):
        q, c = c1.ser(x); s.x = x; s.u, s.v = u, v = q[1], q[2]; s.f = f = Torus(x, t); s.g = g = Torus(2*x, t); s.r = r = (c1.ser(2*x)[1]/c**2)**4
        z4 = [0]*4; s.V0 = f.ring(z4); s.Vp = f.ring([1, 0, 0, 0]); s.Va = f.pair([0, 0], [0, 0], (1, 0), (1, 0)); s.V2 = f.ring(z4, 0, 1); s.VL = f.ring(z4, 2); s.Vt = f.pair([0], [0]*3, (1, 0), (1, 0))
        s.g0, s.gp, s.ga, s.gX, s.gL, s.gD = [r*y for y in (g.ring(z4), g.ring([2, 0, 0, 0]), g.pair([0, 0], [0, 0], (2, 0), (2, 0)), g.ring(z4, 0, 2), g.ring(z4, 2), g.D(4))]
        def shellsum(E0, E1, pw):
            agg = {}
            for (E, lab, ar), k in labelsets(E0, E1).items():
                y = I(k)
                for a in ar: y *= g.D(a)
                p = agg.setdefault((E, lab), [I(0), 0]); p[0] += y; p[1] += k
            z = I(0)
            for (E, lab), (y, k) in agg.items():
                w = I(1)
                for j, m in enumerate(lab): w *= q[j+1]**(pw*m)
                row = [a for a in T.t2 if a[1] == E and tuple(a[2:8])+(0,)*4 == lab]; assert sum(a[8] for a in row) == k
                z += w*small(y*r, sum(a[9] for a in row)*s.g0)
            return top(z+(tabsum(T.t2, x, 12, pw)+rest(x, 2, 14, pw))*s.g0)
        s.tail2, s.tail1 = shellsum(6, 10, 2), shellsum(6, 10, 1)
        s.neut = 4*s.gp+2*s.ga; s.char = 12*s.gL+8*s.gD
        s.sg = 160*u**8+36*v**4+top(sum((tabsum(T.t2, x, E, 2) for E in (6, 8, 10, 12)), I(0))+rest(x, 2, 14, 2))
        p2, pq = f.ring([2, 0, 0, 0]), f.ring([1, 1, 0, 0]); pa, pX = f.pair([1, 0], [0, 0], (1, 0), (1, 0)), f.ring([1, 0, 0, 0], 0, 1); s.pa, s.pX, s.p2, s.pq = pa, pX, p2, pq
        a2, x2 = f.pair([0, 0], [0, 0], (2, 0), (2, 0)), f.ring(z4, 0, 2)
        nn44 = u**8*(4*sq(p2)+12*sq(pq)+16*sq(pa)+4*sq(a2))+u**4*v**2*(32*sq(pX)+8*sq(f.pair([0, 0], [0, 0], (1, 1), (1, 0)))+8*a2*x2)+v**4*(12*sq(x2)+4*sq(f.pair([0, 0], [0, 0], (0, 1), (0, 1))))
        s.low4 = u**4*(4*sq(s.Vp)+2*sq(s.Va))+4*v**2*sq(s.V2); s.r0 = nn(s.g0-sq(s.V0)-4*sq(s.Vp)-2*sq(s.Va)-4*sq(s.V2)); s.r2 = nn(s.gL-sq(s.VL)-sq(s.Va)-4*sq(s.Vt))
        s.pos = top(2*u**6*s.r0+nn44+2*u**10*(s.neut+s.char)+8*v**2*u**6*s.gX+s.tail2)
        w = 2-f.D(4); s.F1 = [4*u**8*sq(s.VL), 4*u**8*s.gL]; s.F2 = [u**8*(4*sq(s.VL)+8*sq(w)), u**8*(4*s.gL+8*s.gD)]
        s.all = top(s.pos+2*s.F1[1]+s.F2[1]+8*u**8*s.r2); s.R1 = top(s.bounds(1, 1)[1]-sq(s.V0)); s.d = {}
    def bounds(s, sa, sb):                                        # sa, sb = +-1: sign of the twist in the two vertical planes
        u = s.u; base = sq(s.V0)+2*s.low4+(sa+sb)*(2*u**4*(sq(s.VL)+sq(s.Va))+16*u**6*sq(s.Vt)); up, dn = base+s.pos, base
        for sgn, F in ((sa, s.F1), (sb, s.F1), (sa*sb, s.F2)): up += sgn*F[1 if sgn > 0 else 0]; dn += sgn*F[0 if sgn > 0 else 1]
        if sa+sb > 0: up += 8*u**8*s.r2
        if (sa, sb) != (1, 1): dn -= s.pos+8*u**8*s.r2
        return bot(dn), top(up)
    def plaquette(s, sa, sb):
        u, v, f = s.u, s.v, s.f; e = [1, 0]; q1, q3 = f.pair([1], [0]*3, (1, 0), (1, 0)), f.pair([0], [1, 0, 0], (1, 0), (1, 0))
        m = s.Vp*s.V0+2*u**4*(s.Vp*(s.p2+3*s.pq)+2*s.pa*s.Va)+8*v**2*s.pX*s.V2+(sa+sb)*(2*u**4*(f.ring([1, 0, 0, 0], 2)*s.VL+s.pa*s.Va)+u**6*s.Vt*(4*q1+12*q3))
        rp = 4*(2*u**6*s.g0+8*u**8*s.gL+u**8*(s.neut+s.char)+4*v**2*u**4*s.gX+2*u**10*(s.neut+s.char)+8*v**2*u**6*s.gX+(tabsum(TAB.t2, s.x, 6, 2)+tabsum(TAB.t2, s.x, 8, 2)+tabsum(TAB.t2, s.x, 10, 2)+tabsum(TAB.t2, s.x, 12, 2)+rest(s.x, 2, 14, 2))*s.g0)
        r = rt(s.all*rp); return bot(m-r), top(m+r)
    def crude(s, m, g, sub=True): return 2*s.u**4*(nn(g-sq(m)) if sub else g)+(16*s.u**4+s.sg)*g
    def alone(s, m, g, sub=True): return top(m*s.V0+rt(s.crude(m, g, sub)*s.R1))
    def table(s, A):                                              # A = ('p', k1, k2..) insertions, or ('s', (k,h), (k',h')) strings
        if A not in s.d:
            f, u = s.f, s.u
            if A[0] == 'p':
                k = list(A[1:])+[0]*(5-len(A)); m = f.ring(k); g = s.r*s.g.ring([2*z for z in k]); pl = [f.ring(k[:i]+[k[i]+1]+k[i+1:]) for i in range(4)]
                a = big(f.pair(k[:2], k[2:], (1, 0), (1, 0)), f.pair([k[0], k[2]], [k[1], k[3]], (1, 0), (1, 0)))
                L4 = pl+[a, a]; LX = [f.ring(k, 0, 1)]*4; L2 = [f.ring(k, 2)]*4+[a]*4
            else:
                (a, h), (b, l) = A[1:]; z = [0, 0]; m = f.pair(z, z, (a, h), (b, l)); g = s.r*s.g.pair(z, z, (2*a, 2*h), (2*b, 2*l)); H = lambda k, h: int(S(k, h)[0, 0])
                dens = f.D(4) if (b, l) == (0, 0) else sq(f.D(2)); r2 = I(H(2*a, 2*h)*H(2*b, 2*l))
                y = dens*H(a, 0)*H(b, 0) if h == l == 0 and a % 2 == b % 2 == 0 else dens*rt(2*r2); yX = dens*rt(r2)
                L4 = [f.pair([1, 0], z, (a, h), (b, l))]*2+[f.pair(z, [1, 0], (a, h), (b, l))]*2+[f.pair(z, z, (a+1, h), (b+1, l)), y]; LX = [f.pair(z, z, (a, h+1), (b, l)), f.pair(z, z, (a, h), (b, l+1)), yX, yX]
                L2 = [f.pair(z, z, (a+2, h), (b, l)), f.pair(z, z, (a, h), (b+2, l))]+[f.pair(z, z, (a+1, h), (b+1, l))]*2+[y]*4
            key = lambda z: -mpf(z.b); s.d[A] = (m, sorted(L4, key=key), sorted(LX, key=key), sorted(L2, key=key), s.all+32*u**6*sq(s.Vt) if A == ('p',) else (34*u**6+s.sg)*g)
        return s.d[A]
    def corr(s, A, B=('p',)):
        a, b = s.table(A), s.table(B); dot = lambda i: sum((top(x)*top(y) for x, y in zip(a[i], b[i])), I(0))
        return top(a[0]*b[0]+2*s.u**4*dot(1)+2*s.v**2*dot(2)+s.u**4*dot(3)+rt(a[4]*b[4]))
    def winding(s, drop=False):                                   # >= int W t^2 for every loop t of windings(); drop: planted error, int V t^2 L^2 = 0 for the near strings
        f, no = s.f, [0]*4; mean, face = f.ring(no, 2), f.ring([1, 0, 0, 0], 2); disc = f.D(4); near = I(0) if drop else f.pair([0], [0]*3, (2, 0), (2, 0)); r = []
        for rel in windings():
            sq_ = [near if a == 'near' else disc for a in rel]    # int V t^2 S^2 for the four straight strings S
            mix = [rt(sq_[0]*sq_[1]), rt(sq_[2]*sq_[3])]          # int V t^2 S S' for the two parallel pairs, by Cauchy-Schwarz
            two = [big(near, mean) if a == 'near' else rt(I(2))*disc for a in rel]   # int V t^2 (S^2 - 1); in a disc the Haar mean of t^2 |chi_2| is at most 2^(1/2)
            order = lambda z: sorted(z, key=lambda e: -mpf(e.b)); key = ('t', rel, drop)
            s.d[key] = (mean, order([face]*4+mix), order(two), order(sq_+mix+mix), (34*s.u**6+s.sg)*s.r*s.g.ring(no, 4)); r.append(s.corr(key))
        return big(*r)
    def flux(s, a, b, fac=2):                                     # a = (with L_0, with L_1, square)
        u = s.u; r = lambda a: 2*u**4*nn(a[2]-sq(a[0])-sq(a[1]))+(32*u**6+s.sg)*a[2]
        return top(fac*u**2*(a[0]*b[0]+a[1]*b[1])+rt(r(a)*r(b)))
class NotCovered(ValueError): pass
def correlators(x, T=TAB):
    Y = [Layered(x, 0, T), Layered(x, 1, T)]; M = lambda h: big(*(h(y) for y in Y)); z = [0, 0]; s1, s2, no, xx = (1, 0), (2, 0), (0, 0), (0, 1); C = {'Y': Y}
    pr = lambda y, A, B, i=0: y.f.pair(z, z, A, B); G = lambda y, A, B: y.r*y.g.pair(z, z, A, B)
    e0 = lambda y: (y.VL, y.Va, y.gL); e1 = lambda y: (y.Va, y.VL, y.gL)
    for name, A in dict(LL=[('s', s2, no)], X=[('s', xx, no)], pp=[('p', 2)], p1=[('p', 1, 1)], p2=[('p', 1), ('p', 1)], aa=[('s', s2, s2)], par=[('s', s1, s1)]*2, DD=[('s', s2, no)]*2,
                        XX=[('s', (0, 2), no)], X1=[('s', xx, xx)], X2=[('s', xx, no)]*2, aX=[('s', (1, 1), s1)], aY=[('s', s1, s1), ('s', xx, no)]).items(): C[name] = M(lambda y: y.corr(*A))
    C['ad'] = small(M(lambda y: y.corr(('s', s1, s1))), M(lambda y: y.flux(e0(y), e0(y)))); C['at'] = M(lambda y: y.flux(e0(y), e0(y), 0)); C['dg'] = M(lambda y: y.flux(e0(y), e1(y)))
    C['in'] = M(lambda y: y.alone(y.Vt, y.r*y.g.pair([0], [0]*3, s2, s2))); C['pr'] = M(lambda y: y.flux(e0(y), (y.Vt, y.Vt, y.gL)))
    q = lambda y: (pr(y, (3, 0), s1), pr(y, s2, s2), G(y, (4, 0), s2)); C['ab'] = M(lambda y: y.flux(q(y), e0(y))); C['aD'] = M(lambda y: y.flux(q(y), e1(y)))
    C['DX'] = M(lambda y: y.flux((y.f.ring([0]*4, 2, 1), pr(y, (1, 1), s1), y.r*y.g.ring([0]*4, 2, 2)), e1(y))); C['DY'] = M(lambda y: y.flux(e0(y), (pr(y, (1, 1), s1), pr(y, s2, xx), G(y, s2, (0, 2)))))
    C['tt'] = M(lambda y: y.winding()); C['cr'] = M(lambda y: y.alone(2*y.f.D(4), I(64)/9*y.gD, False)); return C
def upper(x, T=TAB, pick=None, plant=None):
    q, c = c1.ser(x); u, v = q[1], q[2]; w = correlators(x, T); Y = w['Y']; pre = (c1.ser(2*x)[1]/c**2)**24; d = correlators(2*x, T); G = top(pre*d['Y'][0].bounds(1, 1)[1]); g = {k: top(pre*d[k]) for k in ('LL', 'pp', 'aa', 'DD', 'XX', 'cr')}
    loop = [w['tt'], d['tt']]                                     # int W t^2 for deformed strings and staircases, at x and at 2x
    if plant:                                                     # planted error: another number, refused if it is below the proved one
        for i, C in enumerate((w, d)):
            if not plant(C).a >= loop[i].b: raise NotCovered('int W t^2 at %s: %s is below the proved bound %s' % (('b', '2b')[i], iv.nstr(plant(C).b, 6), iv.nstr(loop[i].b, 6)))
            loop[i] = plant(C)
    loop[1] = top(pre*loop[1])
    hexa, corner, join, fuse = [], [], [], []; r3 = rt(I(3)); s_a = sum((q[k]**2 for k in range(1, N)), I(0))+ERR; s_b = sum(((n+1)*q[n]**2 for n in range(1, N)), I(0))+ERR
    for y in Y:
        t4 = u**4*(y.neut+y.char)+4*v**2*y.gX+y.tail1; r = u**4*nn(2*y.g0-2*sq(y.V0)-sq(y.Vp)/2)+u**4*(sq(y.VL)+sq(y.Va)+2*sq(y.Vt))+16*u**6*y.g0+8*u**6*y.gL+2*u**4*t4
        hexa.append(top(u**2*(2*sq(y.V0)+sq(y.Vp)/2)+r)); corner.append(top(2*u**2*y.V0*y.Vp+r))
        big2 = lambda s: 2*u**4*s+(16*u**4+y.sg)*s
        join.append(top((r3*u**2+4/r3*s_a*s_b)*y.V0+rt(big2(small(I(16)/3*y.g0, y.r*sq(y.g.D(2))))*y.R1))); fuse.append(top(2/r3*abs(y.Vt-y.Vp/2)*y.V0+rt(big2(small(12*y.g0, y.r*y.g.D(1)*y.g.D(3)))*y.R1)))
    c6 = u**6*(96*sq(big(*hexa))+32*sq(big(*corner))+96*sq(w['pr']))+u**4*v*(48*sq(big(*join))+96*sq(big(*fuse)))
    P = u**8*(8*sq(w['pp'])+24*sq(w['p1'])+32*sq(w['p2']))
    R = u**8*(4*sq(w['aa'])+6*sq(w['par'])+8*sq(w['ab'])+2*sq(w['DD'])+16*sq(w['aD']))+u**4*v**2*(16*sq(w['aX'])+16*sq(w['aY'])+8*sq(w['DX'])+8*sq(w['DY']))+v**4*(4*sq(w['XX'])+4*sq(w['X1'])+8*sq(w['X2']))
    j44 = top(9*sq(rt(P)+rt(R))); j46 = 2*u**10*(24*g['pp']+12*g['aa']+6*g['DD'])+24*v**2*u**6*g['XX']
    sh = lambda cl, n: (sum((tabsum(T.t3, x, E, 2, cl) for E in (6, 8, 10)), I(0))/n)*G+rest(x, 3, 12, 2, (1,)*cl+(0,)*(3-cl))*G
    j66 = top(sh(0, 1)); j2 = top(j44+j46+j66); j = top(rt(j2))
    A2 = u**4*(4*sq(w['LL'])+8*sq(w['ad'])+4*sq(w['dg'])); An = u**2*(w['LL']+2*w['ad']+w['dg']); B2 = 32*u**6*(sq(w['in'])+sq(w['pr']))+4*u**8*g['LL']
    D2 = sq(16*u**4*loop[0])+32*u**10*loop[1]+sh(1, 3); T1 = sq(An*rt(A2)+B2)+sq(D2+B2)+2*B2*sq(An+rt(D2))
    T2 = sq(8*u**4*(w['cr']+w['DD']+loop[0]))+16*u**10*(g['cr']+g['DD']+loop[1])+sh(2, 3); ch = 3*T1+3*sq(T2)+sq(sh(3, 1))
    h = I(1)/16; cp, cm = c1.ser(x+h)[1], c1.ser(x-h)[1]; Up = [Layered(x+h, t, T) for t in (0, 1)]; Dn = [Layered(x-h, t, T) for t in (0, 1)]; z = []
    for k in range(4):
        m = [1]*k+[0]*(3-k); ori = [(m[i], *[1-2*m[l] for l in range(3) if l != i]) for i in range(3)]; bd = lambda F: [F[o[0]].bounds(o[1], o[2]) for o in ori]
        up = small(*(y[1] for y in bd(Y))); dn = I(max(y[0].a for y in bd(Y))); pl = [Y[o[0]].plaquette(o[1], o[2]) for o in ori]; wm = big(*(p[1] for p in pl))
        YY = top((small(*(y[1] for y in bd(Up)))*(cp/c)**24+small(*(y[1] for y in bd(Dn)))*(cm/c)**24-2*dn)/h**2)
        cP = 8*u**4*sum((sq(p[1]) for p in pl), I(0)); c8 = u**8*(G-sq(dn)-8*sum((sq(p[0]) for p in pl), I(0))); c4 = u**4*(4*(3-k)*sq(w['ad'])+4*k*sq(w['at'])+6*sq(w['dg']))+12*v**2*sq(w['X'])
        cc = top(cP+c4+c6+c8); gP = 2*u**4*wm*rt(YY)+8*u**4*sum((wm-p[0] for p in pl), I(0))*rt(w['pp'])
        gB = small(u**4*(4*((3-k)*w['ad']+k*w['at'])*rt(w['aa'])+6*w['dg']*rt(w['DD']))+12*v**2*w['X']*rt(w['XX']), rt(rt(j44)*c4)); qJ = top(sq(gP+gB+rt(rt(j66)*(c6+c8))))
        if not (j.b < dn.a and (cc/sq(dn)+2*qJ/dn**3+3*cc*j2/(sq(dn)*sq(dn-j))).b < 1): raise ValueError
        lam = up+cc/up+qJ/sq(up)+cc*j2/(sq(up)*(up-j)); z.append(top(lam**4+sq(j2+sq(cc)/sq(dn))+ch))
    if pick is not None: z = [z[pick]]*4                                                          # planted error: one twist class in place of the average
    y0, y1 = (sq(z[0])+2*sq(z[1])+sq(z[2]))/4, (sq(z[1])+2*sq(z[2])+sq(z[3]))/4; return top(iv.log((sq(y0)+sq(y1))/2))
@lru_cache(None)
def ising(kind):                                                    # number of even subgraphs by size: 2^-V sum over spins of prod (1 + x s s')
    if kind == 'ladder': E = [(2*i+a, 2*((i+1) % 4)+a) for i in range(4) for a in (0, 1)]+[(2*i, 2*i+1) for i in range(4)]; V = 8
    else: E = [(4*i+j, 4*((i+1) % 4)+j) for i in range(4) for j in range(4)]+[(4*i+j, 4*i+(j+1) % 4) for i in range(4) for j in range(4)]; V = 16
    s = np.arange(1 << V); k = sum(((s >> a) ^ (s >> b)) & 1 for a, b in E); cnt = np.bincount(k, minlength=len(E)+1); r = [0]*(len(E)+1)
    for m, c in enumerate(cnt):
        if c:
            p = [1]
            for i in range(len(E)): e = -1 if i < m else 1; p = [(p[j] if j < len(p) else 0)+(e*p[j-1] if j else 0) for j in range(len(p)+1)]
            r = [a+int(c)*b for a, b in zip(r, p)]
    assert all(a % (1 << V) == 0 for a in r); return len(E), [a >> V for a in r]
def graphtail(x, kind, E0, fac):
    q = c1.ser(x)[0]; nl, cnt = ising(kind); g = [fac(n)*q[n]**2 for n in range(N)]; ev, od = sum(g[2::2], I(1))+ERR, sum(g[1::2], I(0))+ERR; tot = I(0)
    def poly(base, k):
        r = {0: I(1)}
        for _ in range(k):
            t = {}
            for a, y in r.items():
                for b, z in base.items():
                    if a+b < E0: t[a+b] = t.get(a+b, I(0))+y*z
            r = t
        return r
    be = {n: (g[n] if n else I(1)) for n in range(0, E0, 2)}; bo = {n: g[n] for n in range(1, E0, 2)}
    for w, c in enumerate(cnt):
        if c:
            t = ev**(nl-w)*od**w
            if w < E0: a, b = poly(be, nl-w), poly(bo, w); t -= sum((y*z for i, y in a.items() for k, z in b.items() if i+k < E0), I(0))
            tot += c*top(t)
    return top(tot)
def lower(x, show=False):
    q, c = c1.ser(x); u, v = q[1], q[2]; rho = c1.ser(2*x)[1]/c**2; p = c1.ser(2*x)[0]; R = range(SZ)
    def ball(a, A):                                                 # loop chi_A dividing the surface of the cube into a and 6-a faces
        M = S(*A); return sum((int(M[n, m])*(n+1)*(m+1)*q[n]**a*q[m]**(6-a) for n in R for m in R if M[n, m]), I(0))+ERR
    I3 = ball(3, (0, 0)); assert abs(I3-sum(((n+1)**2*q[n]**6 for n in R), I(0))).b < 1e-14
    caps = sum((q[n]**4*sq(sum(((m+1)*q[m] for m in R if abs(n-m) == 1), I(0))) for n in R), I(0))+ERR
    I4 = bot(sq(I3)+6*u**4*sq(ball(1, (1, 0)))+12*u**6*sq(ball(2, (1, 0)))+(4*u**6+6*u**8)*sq(ball(3, (1, 0)))+6*v**4*sq(ball(1, (0, 1)))+3*u**8*sq(caps))
    K = 12; mat = [[q[n]*q[m]*sum((k+1)*q[k] for k in range(abs(n-m), n+m+1, 2)) for m in range(K)] for n in range(K)]
    mm = [[mat[n][m]*q[n]*q[m] for m in range(K)] for n in range(K)]; m2 = [[sum((mm[a][k]*mm[k][b] for k in range(K)), I(0)) for b in range(K)] for a in range(K)]
    ring = top(sum((sq(m2[a][b]) for a in range(K) for b in range(K)), I(0))+ERR); x1 = ring-1
    fc = {0: p}
    for k in (1, 2): fc[k] = [((n*fc[k-1][n-1] if n else 0)+(n+2)*fc[k-1][n+1])/(n+1) for n in range(len(fc[k-1])-1)]
    f1 = [((n*q[n-1] if n else 0)+(n+2)*q[n+1])/(n+1) for n in range(len(q)-1)]; f2 = [((n*f1[n-1] if n else 0)+(n+2)*f1[n+1])/(n+1) for n in range(len(f1)-1)]
    nl, cnt = ising('ladder'); assert cnt[2] == 0 and cnt[4] == 6; J = top(rho**4*(u**8*(4*fc[2][0]+2)+4*cnt[6]*u**12+graphtail(x, 'ladder', 8, lambda n: (n+1)**2))); jn = rt(J)
    qa = sq(rt(4*u**10*(4*f2[0]+48*u**2))+rt(jn*nn(x1-16*u**6))); l1 = 1+x1+qa+x1*J/(1-jn); lay = top(l1**4+sq(J+sq(x1)))
    tr = lambda h, e, base: sum((base[n]**(16-e)*h(n) for n in R), I(0))+ERR
    a = tr(lambda n: 1, 0, q); G16 = rho**16*tr(lambda n: 1, 0, p); V1, V2, V11 = tr(lambda n: f1[n], 1, q), tr(lambda n: f2[n], 1, q), tr(lambda n: sq(f1[n]), 2, q)
    nl, cnt = ising('4x4'); assert cnt[4] == 24; x2 = top(lay-sq(a)); cr = nn(x2-16*u**4*sq(V1))
    J3 = top(rho**16*u**8*(16*tr(lambda n: fc[2][n], 1, p)+8*tr(lambda n: 2 if n else 1, 0, p))+4*cnt[6]*u**12*G16+graphtail(x, '4x4', 8, lambda n: (n+1)*rt(I(n+1)))*G16); jn = rt(J3)
    l2 = a+x2/a+sq(rt(u**8*sq(V1)*(16*V2+240*V11))+rt(jn*cr))/sq(a)+x2*J3/(sq(a)*(a-jn)); cube = top(l2**4+sq(J3+sq(x2)/sq(a)))
    if show: print([iv.nstr(y, 9) for y in (iv.log(I4), iv.log(I3), iv.log(ring), iv.log(lay), iv.log(cube), J, J3, qa, cr)])
    return bot(256*iv.log(I4)-256*iv.log(I3)-64*iv.log(ring)-16*iv.log(lay)-4*iv.log(cube))
def cells(name):
    return [re.findall(r'[\d.]+', L)[:2] for L in open(os.path.join(HERE, name)) if L.startswith('[')]
def cover(cl, end, thr, show=True):
    """every b in (0, end]: P(2;b) <= 2 upper(right end) - lower(left end) < thr on each cell; the cells must join up from 0 to end"""
    prev, worst = 0, I(0); num = lambda s: round(float(s)*10000)
    for lo, hi in cl:
        if num(lo) != prev or num(hi) <= prev: raise ValueError('cells do not join up at %s' % lo)
        prev = num(hi); p = top(2*upper(I(hi))-(lower(I(lo)) if num(lo) else 0)); worst = big(worst, p); ok = p.b < I(thr).a
        if show: print('cell [%s, %s] P <= %s' % (lo, hi, iv.nstr(p.b, 7)), '' if ok else 'FAILS', flush=True)
        if not ok: raise ValueError('cell [%s, %s] is not below %s' % (lo, hi, thr))
    if prev != num(end): raise ValueError('cells end at %s, not at %s' % (prev/1e4, end))
    return worst
if __name__ == '__main__':
    dec = lambda s: I(s); thr = I('0.0445'); bad = 0; P = lambda b, **k: top(2*upper(dec(b), **k)-lower(dec(b)))
    for s in ('0.3', '0.6', '0.77', '0.8', '0.82', '0.85'): print('b =', s, 'P(2;b) <=', iv.nstr(P(s).b, 8), flush=True)
    for s in ('0.85', '1.7'): C = correlators(dec(s)); print('int W t^2 at coupling', s, ': straight string', iv.nstr(C['LL'].b, 7), ' deformed string and staircase', iv.nstr(C['tt'].b, 7), flush=True)
    for name, end, t in (('cover2.log', '0.85', '0.0445'), ('cover2_080.log', '0.8', '0.02171')):
        cl = cells(name)
        try: print('RESULT cover: %d cells of %s, every b in (0, %s], P(2;b) <= %s < %s' % (len(cl), name, end, iv.nstr(cover(cl, end, t).b, 7), t), flush=True)
        except ValueError as e: bad += 1; print('FAILS:', name, e, flush=True)
    def planted(name, f, want=False):
        global bad
        try: ok, why = bool(f()), ''
        except (ValueError, AssertionError) as e: ok, why = False, '(%s)' % e
        bad += ok != want; print('control:' if want else 'must fail:', name, '-> accepted' if ok else '-> rejected', why, '' if ok == want else 'ERROR', flush=True)
    planted('number of a straight string for the loops t, b = 0.5', lambda: P('0.5', plant=lambda C: C['LL']).b < thr.a, True)
    planted('number of a straight string for the loops t, b = 0.85', lambda: P('0.85', plant=lambda C: C['LL']).b < thr.a)
    planted('terms y dropped in the bound for the loops t, b = 0.85', lambda: P('0.85', plant=lambda C: big(*(y.winding(True) for y in C['Y']))).b < thr.a)
    planted('b = 0.856', lambda: P('0.856').b < thr.a)
    planted('only the class with three twists (contradicts P >= 0)', lambda: P('0.15', pick=3).b >= 0)
    T = c1.Table(); T.t3 = [r[:9]+((r[9]*1000,) if r[0] == 1 and r[1] == 6 else (r[9],)) for r in T.t3]
    planted('corrupted table (bound for one flux, E = 6, times 1000)', lambda: P('0.85', T=T).b < thr.a)
    cl = cells('cover2.log'); planted('list of cells with one cell left out', lambda: cover(cl[:1]+cl[2:], '0.85', '0.0445', False).b > 0)
    print('RESULT check2:', 'OK' if not bad else 'FAILED'); sys.exit(bad > 0)
