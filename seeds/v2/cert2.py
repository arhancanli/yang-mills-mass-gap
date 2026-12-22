# Certified upper bound for P(2;b) = 2 log Z(2,4,4,4) - log Z(4,4,4,4), 4D SU(2) Wilson action, b = 4/g^2 (second version).
# Ball arithmetic (python-flint). Statements and proofs: SEEDS2.md (same names).  All norms are for the normalised plaquette weight
# w(g) = exp((b/2) chi_1(g))/c0(b) = sum_n (n+1) u_n chi_n(g), u_n = I_{n+1}(b)/I_1(b), c0 = 2 I_1(b)/b.
import json, sys, os, itertools
from functools import lru_cache
from flint import arb, arb_mat, ctx
ctx.prec = 128
A = arb; NM = 34; EPS = A(0, 1e-15)          # EPS covers the terms n >= NM (u_n <= (x/2)^n e^{x^2/(4n+8)}/(n+1)!, x <= 4)
HERE = os.path.dirname(os.path.abspath(__file__)); OLD = os.path.join(HERE, '..')
hi = lambda x: A(x.upper()); lo = lambda x: A(x.lower())
fl = lambda x: float(x.mid())
def mx(*v): return max((hi(x) for x in v), key=lambda x: float(x.upper()))
def mn(*v): return min((hi(x) for x in v), key=lambda x: float(x.upper()))
def pos(x): return A(0) if x.upper() <= 0 else hi(x)
_c = {}
def U(b):
    k = str(b)
    if k not in _c:
        I = [b.bessel_i(n) for n in range(NM+10)]
        _c[k] = ([I[n+1]/I[1] for n in range(NM+8)], 2*I[1]/b)
    return _c[k]
# integer band matrices N_1 (fusion with spin 1/2), N_2 = N_1^2 - 1 and products, as {(n,m): integer}
SZ = NM+8
def mul(a, b):
    r = {}
    for (i, k), x in a.items():
        for j in range(max(0, k-2), min(SZ, k+3)):
            y = b.get((k, j))
            if y: r[i, j] = r.get((i, j), 0)+x*y
    return r
ID = {(i, i): 1 for i in range(SZ)}; N1 = {(i, j): 1 for i in range(SZ) for j in (i-1, i+1) if 0 <= j < SZ}
N2 = {k: v for k, v in ((k, v-(k[0] == k[1])) for k, v in mul(N1, N1).items()) if v}
@lru_cache(None)
def W(k1, k2=0):                             # N_1^k1 N_2^k2
    r = ID
    for _ in range(k1): r = mul(r, N1)
    for _ in range(k2): r = mul(r, N2)
    return r
class Flat:
    """exact integrals over the 2 x 2 torus of the normalised weight V (4 plaquettes) times loops; sg = 1: one plaquette carries a twist"""
    def __init__(s, b, sg=0):
        s.q, _ = U(b); q = s.q; s.sg = sg; R = range(NM+3)
        up = lambda a: [((n*a[n-1] if n else 0)+(n+2)*a[n+1])/(n+1) for n in range(len(a)-1)]
        s.f = [q]; [s.f.append(up(s.f[-1])) for _ in range(4)]            # f[k]: face with chi_1^k inserted
        s.m = {}
    def one(s, *ins, loop=(0, 0)):           # insertions on different plaquettes (all in one region), closed string with matrix W(loop)
        k = ('o', tuple(sorted(ins, reverse=True)), loop)
        if k not in s.m:
            M = W(*loop); t = A(0)
            for n in range(NM):
                c = M.get((n, n), 0)
                if c:
                    x = s.q[n]**(4-len(ins))
                    for i in ins: x *= s.f[i][n]
                    t += c*x*(-1 if s.sg and n % 2 else 1)
            s.m[k] = abs(t)+EPS
        return s.m[k]
    def two(s, a, b, i=(), j=(), areas=(2, 2)):   # strings at both positions, matrices W(a), W(b); i, j: insertions chi^k in the two regions
        k = ('t', a, b, i, j, areas)
        if s.sg and a[0] % 2 and i == j and areas == (2, 2): return A(0)      # exchange of the two regions changes the sign
        if k not in s.m:
            Ma, Mb = W(*a), W(*b); t = A(0)
            for (n, m), c in Ma.items():
                d = Mb.get((n, m), 0)
                if d and n < NM and m < NM:
                    x = c*d*s.q[n]**(areas[0]-len(i))*s.q[m]**(areas[1]-len(j))
                    for e in i: x *= s.f[e][n]
                    for e in j: x *= s.f[e][m]
                    t += -x if s.sg and n % 2 else x
            s.m[k] = abs(t)+EPS
        return s.m[k]
    def disc(s, k): return sum(s.q[n]**k*(n+1)**2 for n in range(NM))+EPS       # sup of the weight of a disc with k plaquettes
    def cross(s): return s.disc(4)                                            # >= int V L_x^2 L_y^2
def pmul(p, r, D):
    s = [A(0)]*(D+1)
    for i, x in enumerate(p):
        for j, y in enumerate(r):
            if i+j <= D: s[i+j] += x*y
    return s
def prod(it):
    r = A(1)
    for x in it: r *= x
    return r
def dimv(n, legs):
    v = {0: 1}
    for _ in range(legs):
        w = {}
        for j, c in v.items():
            for t in range(abs(j-n), j+n+1, 2): w[t] = w.get(t, 0)+c
        v = w
    return v.get(0, 0)
@lru_cache(None)
def cyc(kind, sector=None):
    """weight enumerator of the cycle space (mod 2) of a graph, with given flux parity; ('t',D): torus 2^D, 'r4': ladder ring, 't4': torus 4 x 4"""
    if kind == 'r4': V = [(x, z) for x in range(4) for z in (0, 1)]; L = [((x, z), ((x+1) % 4, z), None) for x in range(4) for z in (0, 1)]+[((x, 0), (x, 1), None) for x in range(4)]
    elif kind == 't4': V = [(x, y) for x in range(4) for y in range(4)]; L = [(v, ((v[0]+1) % 4, v[1]), None) for v in V]+[(v, (v[0], (v[1]+1) % 4), None) for v in V]
    else:
        V = list(itertools.product((0, 1), repeat=kind[1])); L = []
        for v in V:
            for m in range(kind[1]): w = list(v); w[m] ^= 1; L.append((v, tuple(w), m if v[m] == 0 else None))
    par = {}; tree = set()                   # spanning forest, fundamental cycles as bit masks
    par[V[0]] = 0; ch = True
    while ch:
        ch = False
        for i, l in enumerate(L):
            for a, b in ((l[0], l[1]), (l[1], l[0])):
                if a in par and b not in par: par[b] = par[a] | 1 << i; tree.add(i); ch = True
    path = {v: 0 for v in V}
    def pm(v): return path[v]
    seen = {V[0]}; ch = True
    while ch:
        ch = False
        for i in tree:
            a, b = L[i][0], L[i][1]
            for a, b in ((a, b), (b, a)):
                if a in seen and b not in seen: path[b] = path[a] ^ (1 << i); seen.add(b); ch = True
    B = [(1 << i) ^ pm(l[0]) ^ pm(l[1]) for i, l in enumerate(L) if i not in tree]; h = {}; x = 0
    fm = [sum(1 << i for i, l in enumerate(L) if l[2] == m) for m in range(3)]
    for k in range(1 << len(B)):
        if k: x ^= B[(k & -k).bit_length()-1]
        if sector is None or all(bin(x & fm[m]).count('1') % 2 == e for m, e in enumerate(sector)):
            w = bin(x).count('1'); h[w] = h.get(w, 0)+1
    return len(L), h
def tail(b, kind, E0, power=2, sector=None, legs=None):
    """Sum over label sets with E >= E0 of prod_l (n_l+1) u_n^power prod_v dim Inv_v (Hoelder at the vertices; legs = 3: at most one invariant, factor (n+1)^2)"""
    q, _ = U(b); legs = legs or 2*kind[1]; nl, hist = cyc(kind, sector); f = []
    for n in range(NM):
        g = A(n+1) if legs == 3 else A(dimv(n, legs) if n <= 12 else (n+1)**(legs-2))**(A(2)/legs)
        f.append((n+1)*g*q[n]**power)
    ev = sum(f[0::2])+EPS; od = sum(f[1::2])+EPS; tot = A(0); one = [A(1)]+[A(0)]*(E0-1)
    pe, po = [one], [one]; e0 = [f[i] if i % 2 == 0 else A(0) for i in range(E0)]; o0 = [f[i] if i % 2 else A(0) for i in range(E0)]
    for _ in range(nl): pe.append(pmul(pe[-1], e0, E0-1))
    for _ in range(E0): po.append(pmul(po[-1], o0, E0-1))
    for w, c in hist.items():
        t = ev**(nl-w)*od**w
        if w < E0: t -= sum(pmul(pe[nl-w], po[w], E0-1))
        tot += c*hi(t)
    return hi(tot)
_tab = {}
def table(name):
    if name not in _tab: _tab[name] = json.load(open(os.path.join(OLD, name)))
    return _tab[name]
def shell(name, b, cls, E, power, col=4):
    q, _ = U(b); s = A(0)
    for r in table(name):
        if (cls is None or r[0] == cls) and r[1] == E:
            t = A(r[col])
            for n, m in r[2]: t *= q[n]**(power*m)
            s += t
    return s
ONE = ((0, 0), (0, 0), ())
@lru_cache(None)
def flatsets(E0, E1):
    """label sets on the 2 x 2 torus with E0 <= E <= E1: {(E, {label: number}, areas of the faces left by the labelled links): number of invariant states}"""
    V = [(0, 0), (1, 0), (0, 1), (1, 1)]; L = [(v, m) for v in V for m in (0, 1)]; r = {}         # link from v in direction m
    inc = {v: [i for i, (w, m) in enumerate(L) if w == v or ((w[0]+(m == 0)) % 2, (w[1]+(m == 1)) % 2) == v] for v in V}
    face = lambda i: [L[i][0], (L[i][0][0]-(L[i][1] == 1), L[i][0][1]-(L[i][1] == 0))]           # the two plaquettes (named by the lower corner) at link i
    def inv(ns):
        v = {0: 1}
        for n in ns:
            w = {}
            for j, c in v.items():
                for t in range(abs(j-n), j+n+1, 2): w[t] = w.get(t, 0)+c
            v = w
        return v.get(0, 0)
    def rec(i, n, E):
        if i == 8:
            if E < E0 or any(sum(n[l] for l in inc[v]) % 2 for v in V): return
            mu = 1
            for v in V: mu *= inv([n[l] for l in inc[v]])
            if mu:
                lab = {v: v for v in V}
                for l in range(8):
                    if n[l] == 0:
                        a, b = [(x % 2, y % 2) for x, y in face(l)]; a, b = lab[a], lab[b]
                        for v in V: lab[v] = a if lab[v] == b else lab[v]
                k = (E, tuple(sorted((x, n.count(x)) for x in set(n) if x)), tuple(sorted(list(lab.values()).count(x) for x in set(lab.values())))); r[k] = r.get(k, 0)+mu
            return
        for x in range(E1-E+1): rec(i+1, n+[x], E+x)
    rec(0, [], 0); return r
class Slab:
    """3D torus 2^3 at coupling b read as two 2 x 2 layers; sg: twist inside the layers"""
    def __init__(s, b, sg=0):
        s.b, s.sg = b, sg; q, c = U(b); s.u, s.v = u, v = q[1], q[2]; s.I = I = Flat(b, sg); s.H = H = Flat(2*b, sg); s.r4 = r4 = (U(2*b)[1]/c**2)**4
        s.g1 = lambda *a, **k: r4*H.one(*a, **k); s.g2 = lambda *a, **k: r4*H.two(*a, **k); s.gc = r4*H.cross()
        s.s2 = hi(sum(shell('shells2.json', b, None, E, 2) for E in (6, 8, 10, 12))+tail(b, ('t', 2), 14))          # Sum_{E>=6} K^2 sup rho
        def dens(E0, E1, pw):                # >= Sum over E0 <= E <= E1 of K^pw int V^2 phi^2: per label content the better of sup rho * int V^2 and (density of V^2 on the labelled links) * states
            t = {}; m = {}
            for (E, lab, ar), k in flatsets(E0, E1).items(): t[E, lab] = t.get((E, lab), A(0))+k*r4*prod(H.disc(a) for a in ar); m[E, lab] = m.get((E, lab), 0)+k
            z = A(0)
            for (E, lab), x in t.items():
                rows = [r for r in table('shells2.json') if r[1] == E and tuple(map(tuple, r[2])) == lab]; assert sum(r[3] for r in rows) == m[E, lab]
                z += prod(q[n]**(pw*k) for n, k in lab)*mn(x, sum(r[4] for r in rows)*s.g1())
            return hi(z)
        s.dens = dens
        s.d2 = hi(s.dens(6, 10, 2)+shell('shells2.json', b, None, 12, 2)*s.g1()+tail(b, ('t', 2), 14)*s.g1())                    # >= Sum_{E>=6} K_i^2 int V^2 phi_i^2 (density of V^2 on the labelled links)
        s.sig4 = u**8*(16*4+2*16+4*16)+36*v**4+s.s2; s.sig = 16*u**4+s.sig4
        o, t = I.one, I.two; s.I1, s.Ip, s.Ia, s.IX = o(), o(1), t((1, 0), (1, 0)), o(loop=(0, 1)); s.L2, s.Lt = o(loop=(2, 0)), t((1, 0), (1, 0), areas=(1, 3))
        s.GL = s.g1(loop=(2, 0)); s.G1 = s.g1()
        s.e04 = u**4*(4*s.Ip**2+2*s.Ia**2)+4*v**2*s.IX**2; s.r0 = pos(s.G1-s.I1**2-4*s.Ip**2-2*s.Ia**2-4*s.IX**2)
        s.r2 = pos(s.GL-s.L2**2-s.Ia**2-4*s.Lt**2); Ia2, IX2 = t((2, 0), (2, 0)), o(loop=(0, 2))
        s.e44n = (u**8*(4*o(2)**2+12*o(1, 1)**2+16*t((1, 0), (1, 0), (1,))**2+4*Ia2**2)
                  +2*u**4*v**2*(16*o(1, loop=(0, 1))**2+4*t((1, 1), (1, 0))**2+4*Ia2*IX2)+v**4*(12*IX2**2+4*t((0, 1), (0, 1))**2))
        s.row4 = 12*s.GL+8*s.gc; dl = 2-I.disc(4); s.rn = 4*s.g1(2)+2*s.g2((2, 0), (2, 0))
        s.t1 = (4*u**8*s.L2**2, 4*u**8*s.GL); s.t11 = (u**8*(4*s.L2**2+8*dl**2), u**8*(4*s.GL+8*s.gc))   # (E=4,E=4), one flux (one direction) / two fluxes: lower, upper
        s.er0 = hi(2*u**6*s.r0+s.e44n+2*u**10*(s.rn+s.row4)+8*v**2*u**6*s.g1(loop=(0, 2))+s.d2); s.err = hi(s.er0+2*s.t1[1]+s.t11[1])
        s.memo = {}; s.up0 = s.Z(0, 0)[1]; s.R1 = hi(s.up0-s.I1**2)
    def Z(s, al, be):
        """(lower, upper) bound of the twisted Z_3; al, be = 1: twist in the plane (x,z), (y,z)"""
        k = (-1)**al+(-1)**be; u = s.u; q = (-1)**(al+be)
        x = s.I1**2+2*s.e04+2*k*u**4*(s.L2**2+s.Ia**2)+16*k*u**6*s.Lt**2
        up = x+s.er0+k*s.t1[k > 0]+q*s.t11[q > 0]+(4*u**8*k*s.r2 if k > 0 else 0)
        return lo(x+k*s.t1[k < 0]+q*s.t11[q < 0]-(0 if k == 2 else s.er0+8*u**8*s.r2)), hi(up)
    def plaq(s, al, be):
        """(lower, upper) bound of |W_0p|, p inside a layer"""
        u, v, I = s.u, s.v, s.I; k = (-1)**al+(-1)**be; o, t = I.one, I.two; pa = t((1, 0), (1, 0), (1,))
        Q1, Q3 = t((1, 0), (1, 0), (1,), areas=(1, 3)), t((1, 0), (1, 0), (1,), areas=(3, 1))
        x = s.Ip*s.I1+2*u**4*(s.Ip*(o(2)+3*o(1, 1))+2*pa*s.Ia)+8*v**2*o(1, loop=(0, 1))*s.IX
        y = 2*k*u**4*(o(1, loop=(2, 0))*s.L2+pa*s.Ia)+2*k*u**6*s.Lt*(2*Q1+6*Q3)
        rV = s.err+8*u**8*s.r2
        rP = 4*(2*u**6*s.G1+8*u**8*s.GL+u**8*(s.rn+4*v**2/u**4*s.g1(loop=(0, 2))+s.row4)+2*u**10*(s.rn+s.row4)+8*v**2*u**6*s.g1(loop=(0, 2))+s.s2*s.G1)
        r = (rV*rP).sqrt(); return lo(x+y-r), hi(x+y+r)
    def R(s, m, g): return 2*s.u**4*pos(g-m*m)+s.sig*g                        # all pairs (i,j) != (0,0), no explicit terms
    def data(s, T):
        """A = (a, b, i): L_0^.. L_1^.. (matrices W(a), W(b)) times insertions chi^k on different plaquettes (i nonempty only if there is no string).
        Returns the mean, the explicit terms (0,E=4) and (2,2), a bound of the rest, and int V^2 A^2"""
        if T not in s.memo:
            a, b, i = T; o, t = s.I.one, s.I.two; ad = lambda x, y: (x[0]+y[0], x[1]+y[1]); u, v = s.u, s.v; S1, S2, X2 = (1, 0), (2, 0), (0, 1)
            if a == b == (0, 0):
                m = o(*i); g = s.g1(*(2*k for k in i)); free = 4-len(i)
                e4 = [(0, o(*[k+(j == l) for j, k in enumerate(i)])) for l in range(len(i))]+[(0, o(*i, 1))]*free
                ax = t(S1, S1, i) if len(i) < 2 else mx(t(S1, S1, i), t(S1, S1, i[:1], i[1:]))
                e4 += [(0, ax)]*2+[(1, o(*i, loop=X2))]*4; e2 = [o(*i, loop=S2)]*4+[ax]*4
            else:
                c0 = lambda x: W(*x).get((0, 0), 0); m = t(a, b); aa, bb = ad(a, a), ad(b, b); g = s.g2(aa, bb)
                k = s.I.disc(4) if (0, 0) in (a, b) else s.I.disc(2)**2; even = a[0] % 2 == 0 and a[1] == 0 and b[0] % 2 == 0 and b[1] == 0
                Y = k*c0(a)*c0(b) if even else k*A(2*c0(aa)*c0(bb)).sqrt(); YX = k*A(c0(aa)*c0(bb)).sqrt()
                e4 = [(0, t(a, b, (1,)))]*2+[(0, t(a, b, (), (1,)))]*2+[(0, t(ad(a, S1), ad(b, S1))), (0, Y), (1, t(ad(a, X2), b)), (1, t(a, ad(b, X2))), (1, YX), (1, YX)]
                e2 = [t(ad(a, S2), b), t(a, ad(b, S2))]+[t(ad(a, S1), ad(b, S1))]*2+[Y]*4
            rest = (34*u**6+s.sig4)*g if T != ONE else s.err+8*u**8*s.r2+32*u**6*s.Lt*s.Lt
            s.memo[T] = (m, e4, e2, hi(rest), g)
        return s.memo[T]
    def X(s, a, b=None):
        """upper bound of int W A B, A in layer 0, B in layer 1 (None: B = 1), both neutral"""
        x, y = s.data(a), s.data(b or ONE); u = s.u
        key = lambda z: -fl(z); r = x[0]*y[0]                       # sorted lists: an upper bound for every pairing
        for w, sel in ((u**4, 0), (s.v**2, 1)):
            p, q = sorted((z for k, z in x[1] if k == sel), key=key), sorted((z for k, z in y[1] if k == sel), key=key); assert len(p) == len(q); r += 2*w*sum(hi(i)*hi(j) for i, j in zip(p, q))
        r += u**4*sum(hi(i)*hi(j) for i, j in zip(sorted(x[2], key=key), sorted(y[2], key=key)))
        return hi(r+(x[3]*y[3]).sqrt())
    def loop(s, kind, y=True):
        """data (as in s.data) of A = t^2 for a loop t of length 4 with flux, B = 1 in the other layer; kind 'bent': deformed string, 'stair': staircase.
        SEEDS2.md, section 4: the layer cut along t is an annulus of area 4; t and a parallel straight string bound one plaquette; the layer cut along t and a string
        that crosses it is a disc.  y = False drops the terms int V t^2 L_i^2 (planted error)"""
        o, u = s.I.one, s.u; mean, pl, g = o(loop=(2, 0)), o(1, loop=(2, 0)), s.g1(loop=(4, 0)); d = s.I.disc(4); dX = d*A(2).sqrt()
        yy = s.I.two((2, 0), (2, 0), areas=(1, 3)) if y else A(0)
        near = [(0, yy), (1, mx(yy, mean)), (1, mx(yy, mean))] if kind == 'bent' else [(0, d), (1, dX), (1, dX)]          # L_0 L_1, chi_2(L_0), chi_2(L_1)
        s.memo[kind, y] = (mean, [(0, pl)]*4+near+[(0, d), (1, dX), (1, dX)], ([yy]*4 if kind == 'bent' else [d]*4)+[d]*4, hi((34*u**6+s.sig4)*g), g)
        return kind, y
    def Y(s, m, g, exact=True): return hi(m*s.I1+(s.R(m if exact else A(0), g)*s.R1).sqrt())    # A known only by its mean (or a bound of it) and square
    def C(s, a, b, tw=0):
        """A in layer 0, B in layer 1, both of flux x; a = (int V A L_0, int V A L_1, int V^2 A^2); tw = 1: the plane (x,z) is twisted"""
        u = s.u; rest = lambda a: 2*u**4*pos(a[2]-a[0]**2-a[1]**2)+(32*u**6+s.sig4)*a[2]
        return hi((0 if tw else 2)*u**2*(a[0]*b[0]+a[1]*b[1])+(rest(a)*rest(b)).sqrt())
class Corr:
    """upper bounds of the 3D correlators W_st at coupling b (maximum over the twist in the layers)"""
    def __init__(s, b):
        s.S = [Slab(b, 0), Slab(b, 1)]; S = s.S
        M = lambda f: mx(*(f(x) for x in S))
        o = lambda x, *a, **k: x.I.one(*a, **k); t = lambda x, *a, **k: x.I.two(*a, **k)
        a_, X_ = (1, 0), (0, 1); s.zu = S[0].up0; s.zl = S[0].Z(0, 0)[0]
        L0 = lambda x: (x.L2, x.Ia, x.GL); L1 = lambda x: (x.Ia, x.L2, x.GL); T0 = lambda x: (x.Lt, x.Lt, x.GL)
        P = lambda *i: ((0, 0), (0, 0), i); st = lambda a, b=(0, 0): (a, b, ()); O, S2 = (0, 0), (2, 0); x2 = lambda *d: M(lambda x: x.X(*d))
        s.LL = x2(st(S2)); s.ad = mn(x2(st(a_, a_)), M(lambda x: x.C(L0(x), L0(x)))); s.dg = M(lambda x: x.C(L0(x), L1(x))); s.at = M(lambda x: x.C(L0(x), L0(x), 1))   # simple closed string squared; adjacent; diagonal
        s.X = x2(st(X_)); s.in_ = M(lambda x: x.Y(x.Lt, x.g2(S2, S2, areas=(1, 3)))); s.pr = M(lambda x: x.C(L0(x), T0(x)))
        s.pp, s.p1, s.p2 = x2(P(2)), x2(P(1, 1)), x2(P(1), P(1))
        s.aa, s.par, s.DD = x2(st(S2, S2)), x2(st(a_, a_), st(a_, a_)), x2(st(S2), st(S2))
        A21 = lambda x: (t(x, (3, 0), a_), t(x, S2, S2), x.g2((4, 0), S2))                    # L_0^2 L_1
        s.ab = M(lambda x: x.C(A21(x), L0(x))); s.aD = M(lambda x: x.C(A21(x), L1(x)))
        s.XX, s.X1, s.X2 = x2(st((0, 2))), x2(st(X_, X_)), x2(st(X_), st(X_)); s.aX, s.aY = x2(st((1, 1), a_)), x2(st(a_, a_), st(X_))
        s.DX = M(lambda x: x.C((o(x, loop=(2, 1)), t(x, (1, 1), a_), x.g1(loop=(2, 2))), L1(x)))
        s.DY = M(lambda x: x.C(L0(x), (t(x, (1, 1), a_), t(x, S2, X_), x.g2(S2, (0, 2)))))
        s.tt = s.loops(); s.cr = M(lambda x: x.Y(2*x.I.cross(), A(64)/9*x.gc, False))                           # both states of L_x, L_y crossing in one layer
    def loops(s, y=True): return mx(*(x.X(x.loop(k, y)) for x in s.S for k in ('bent', 'stair')))        # >= int W t^2, t a deformed string or a staircase
class NotCovered(ValueError): pass
def upper(b, detail=False, plant=None, pick=None):
    """upper bound of log Z(2,4,4,4) (normalised). For the tests: plant = function of Corr giving another number for the loops t; pick = one twist class only"""
    q, c = U(b); u, v = q[1], q[2]; W3 = Corr(b); S = W3.S; pre = (U(2*b)[1]/c**2)**24; D = Corr(2*b); G = hi(pre*D.zu); zu, zl = W3.zu, W3.zl
    g = {k: hi(pre*getattr(D, k)) for k in ('LL', 'pp', 'aa', 'DD', 'XX', 'cr')}
    tt, gt = W3.tt, D.tt                                                        # int W t^2 at b and at 2b
    if plant:
        for n, C in (('b', W3), ('2b', D)):
            if not plant(C) >= C.tt: raise NotCovered('int W t^2 at %s: %.5f is below the proved bound %.5f' % (n, fl(plant(C)), fl(C.tt)))
        tt, gt = plant(W3), plant(D)
    gt = hi(pre*gt)
    # ---- the column c (states with E = 4 other than plaquettes, E = 6, E >= 8), the same bound for every twist
    ww = []; wp = []
    for x in S:
        s4 = hi(u**4*(x.rn+x.row4)+4*v**2*x.g1(loop=(0, 2))+x.dens(6, 10, 1)+shell('shells2.json', b, None, 12, 1)*x.G1+tail(b, ('t', 2), 14, 1)*x.G1)      # Sum_{E>=4} K int V^2 phi^2 on the 2 x 2 torus
        rest = (u**4*pos(2*x.G1-2*x.I1**2-x.Ip**2/2)+u**4*(x.L2**2+x.Ia**2+2*x.Lt**2)+16*u**6*x.G1+8*u**6*x.GL+2*u**4*s4)
        ww.append(u**2*(2*x.I1**2+x.Ip**2/2)+rest); wp.append(2*u**2*x.I1*x.Ip+rest)
    Wb, Wp = mx(*ww), mx(*wp)
    sk = sum(q[k]**2 for k in range(1, NM))+EPS; sn = sum((n+1)*q[n]**2 for n in range(1, NM))+EPS
    WD = mx(*(hi((A(3).sqrt()*u**2+4/A(3).sqrt()*sk*sn)*x.I1+(x.R(A(0), mn(A(16)/3*x.G1, x.r4*x.H.disc(2)**2))*x.R1).sqrt()) for x in S))
    WE = mx(*(hi(2/A(3).sqrt()*abs(x.Lt-x.Ip/2)*x.I1+(x.R(A(0), mn(12*x.G1, x.r4*x.H.disc(1)*x.H.disc(3)))*x.R1).sqrt()) for x in S))
    c6 = hi(u**6*(96*Wb**2+32*Wp**2+96*W3.pr**2)+u**4*v*(48*WD**2+96*WE**2))
    # ---- the block J (neutral sector), Hilbert-Schmidt
    PP = u**8*(8*W3.pp**2+24*W3.p1**2+32*W3.p2**2)
    RR = (u**8*(4*W3.aa**2+4*W3.par**2+8*W3.ab**2+2*W3.DD**2+2*W3.par**2+16*W3.aD**2)
          +u**4*v**2*(16*W3.aX**2+16*W3.aY**2+8*W3.DX**2+8*W3.DY**2)+v**4*(4*W3.XX**2+4*W3.X1**2+8*W3.X2**2))
    j44 = hi((3*PP.sqrt()+3*RR.sqrt())**2)
    j46 = hi(2*u**10*(24*g['pp']+12*g['aa']+6*g['DD'])+2*v**2*u**6*12*g['XX'])
    sh = lambda cl, E: shell('shells.json', b, cl, E, 2)*G
    T3 = [tail(b, ('t', 3), 12, 2, e)*G for e in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1))]
    j66 = hi(sh('N', 6)+sh('N', 8)+sh('N', 10)+T3[0]); j2 = hi(j44+j46+j66); j = hi(j2.sqrt())
    # ---- charged sectors, traces of T^4
    a2 = hi(u**4*(4*W3.LL**2+8*W3.ad**2+4*W3.dg**2)); an = hi(u**2*(W3.LL+2*W3.ad+W3.dg))
    be = hi(4*u**6*(8*W3.in_**2+8*W3.pr**2)+4*u**8*g['LL'])
    de = hi((16*u**4*tt)**2+32*u**10*gt+(sh('C1', 6)+sh('C1', 8)+sh('C1', 10))/3+T3[1])
    t1 = hi((an*a2.sqrt()+be)**2+(de+be)**2+2*be*(an+de.sqrt())**2)
    s2 = 8*(W3.cr+W3.DD+tt); G2 = 8*(g['cr']+g['DD']+gt)
    t2 = hi((u**4*s2)**2+2*u**10*G2+(sh('C2', 6)+sh('C2', 8)+sh('C2', 10))/3+T3[2]); t3 = hi(sh('C3', 6)+sh('C3', 8)+sh('C3', 10)+T3[3])
    ch = hi(3*t1+3*t2**2+t3**2)
    # ---- second moment of Y = sum of all 24 chi/2
    h = A(1)/16; cp, cm = U(b+h)[1], U(b-h)[1]; Sp = [Slab(b+h, 0), Slab(b+h, 1)]; Sm = [Slab(b-h, 0), Slab(b-h, 1)]
    wpp = W3.pp; out = []
    for k in range(4):                                                         # twist classes: k of the three planes are twisted
        m = [1]*k+[0]*(3-k); ori = [(m[i], *[m[l] for l in range(3) if l != i]) for i in range(3)]
        au = mn(*(S[o[0]].Z(o[1], o[2])[1] for o in ori)); al = max((S[o[0]].Z(o[1], o[2])[0] for o in ori), key=fl)
        wb = [S[o[0]].plaq(o[1], o[2]) for o in ori]; w = [x[1] for x in wb]; c8 = hi(u**8*(G-al**2-8*sum(x[0]**2 for x in wb))); cP = hi(8*u**4*sum(x*x for x in w))
        zp = mn(*(Sp[o[0]].Z(o[1], o[2])[1] for o in ori)); zm = mn(*(Sm[o[0]].Z(o[1], o[2])[1] for o in ori))
        YY = hi((zp*(cp/c)**24+zm*(cm/c)**24-2*al)/h**2)
        wm = mx(*w); gP = 2*u**4*wm*YY.sqrt()+8*u**4*sum(wm-x[0] for x in wb)*wpp.sqrt()   # sqrt of c_P^T J c_P
        c4 = hi(u**4*(4*(3-k)*W3.ad**2+4*k*W3.at**2+6*W3.dg**2)+12*v**2*W3.X**2)                       # adjacent parallel strings in an untwisted / twisted plane
        cc = hi(cP+c4+c6+c8)
        gB = mn(u**4*(4*((3-k)*W3.ad+k*W3.at)*W3.aa.sqrt()+6*W3.dg*W3.DD.sqrt())+12*v**2*W3.X*W3.XX.sqrt(), (j44.sqrt()*c4).sqrt())
        qJ = hi((gP+gB+(j66.sqrt()*(c6+c8)).sqrt())**2)
        assert j < al and cc/al**2+2*qJ/al**3+3*cc*j2/(al**2*(al-j)**2) < 1
        lam = hi(au+cc/au+qJ/au**2+cc*j2/(au**2*(au-j)))
        z = hi(lam**4+(j2+cc**2/al**2)**2+ch); out.append((z, au, al, cP, qJ, lam, w))
    z = [o[0] for o in out] if pick is None else [out[pick][0]]*4
    y0 = (z[0]**2+2*z[1]**2+z[2]**2)/4; y1 = (z[1]**2+2*z[2]**2+z[3]**2)/4; r = hi(((y0**2+y1**2)/2).log())
    if detail:
        F = lambda *v: ' '.join('%.3g' % fl(x) for x in v)
        print(' Z3 (4 twists) up', ' '.join('%.6f' % fl(o[1]) for o in out), 'low', ' '.join('%.6f' % fl(o[2]) for o in out))
        print(' plaq/2', ' '.join('%.5f' % fl(x/2) for x in out[0][6]), ' u %.5f' % fl(u), ' lambda', ' '.join('%.6f' % fl(o[5]) for o in out))
        print(' G', F(G), 'GL', F(g['LL']), '| cP', F(out[0][3]), 'c4', F(c4), 'c6', F(c6), 'c8', F(c8), 'qJ', F(*(o[4] for o in out)), '| j44', F(j44), 'j46', F(j46), 'j66', F(j66))
        print(' E6: bent %s corner %s pair %s joined %s fused %s' % tuple(F(x) for x in (Wb, Wp, W3.pr, WD, WE)), '| parts of c6:', F(u**6*96*Wb**2, u**6*32*Wp**2, u**6*96*W3.pr**2, u**4*v*48*WD**2, u**4*v*96*WE**2))
        print(' charged: Tr T^4 one flux', F(t1), '(a2 %s be %s de %s)' % (F(a2), F(be), F(de)), 'two', F(t2**2), 'three', F(t3**2), ' W: LL %.5f tt %.5f (at 2b: %.4f, %.4f)' % (fl(W3.LL), fl(W3.tt), fl(D.LL), fl(D.tt)), 'adj', F(W3.ad), 'dia', F(W3.dg), 'pp', F(W3.pp, W3.p1, W3.p2), 'aa', F(W3.aa))
        print(' log z', ' '.join('%.6f' % fl(x.log()) for x in z), ' log Z(2,4,4,4) <= %.6f' % fl(r))
    return r
def cubes(b, detail=False):
    """lower bound of log Z(4,4,4,4) from open blocks: I = one lattice step with free ends"""
    q, c = U(b); u, v = q[1], q[2]; n = range(NM); rho = U(2*b)[1]/c**2; q2 = U(2*b)[0]; R1 = lambda x: x+EPS
    sph = lambda a1, a2, mat: R1(sum(cf*(i+1)*(j+1)*q[i]**a1*q[j]**a2 for (i, j), cf in mat.items() if i < NM and j < NM))
    I3 = sum((k+1)**2*q[k]**6 for k in n)+EPS
    opp = sum(q[k]**4*sum((m+1)*q[m] for m in (k-1, k+1) if m >= 0)**2 for k in n)+EPS
    I4 = lo(I3**2+6*u**4*sph(5, 1, N1)**2+12*u**6*sph(4, 2, N1)**2+4*u**6*sph(3, 3, N1)**2+6*v**4*sph(5, 1, N2)**2+3*u**8*opp**2+6*u**8*sph(3, 3, N1)**2)
    N0 = 14; M = arb_mat(N0, N0, [q[i]**2*q[j]**2*sum((k+1)*q[k] for k in range(abs(i-j), i+j+1, 2)) for i in range(N0) for j in range(N0)])
    M2 = M*M; ring = hi((M2*M2).trace()+EPS)                                                # Z(4 x I^2)
    # Z(4^2 x I): slice = ladder ring with 4 rungs; vacuum entry 1, column norm ring-1
    f2 = [((k*q2[k-1] if k else 0)+(k+2)*q2[k+1])/(k+1) for k in range(NM+3)]; f22 = [((k*f2[k-1] if k else 0)+(k+2)*f2[k+1])/(k+1) for k in range(NM)]
    w2 = f22[0]*rho                                                                          # int w^2 chi_1^2
    h = cyc('r4')[1]; assert h[4] == 6; cc1 = ring-1
    j1 = hi(u**8*(4*rho**3*w2+2*rho**4)+h[6]*u**12*4*rho**4+tail(b, 'r4', 8, legs=3)*rho**4); jj = hi(j1.sqrt())
    f1 = [((k*q[k-1] if k else 0)+(k+2)*q[k+1])/(k+1) for k in range(3)]; wcc = 2*f1[1]              # int w chi_1^2
    q1 = hi(((u**8*4*u**2*(4*wcc+12*4*u**2)).sqrt()+(jj*pos(cc1-16*u**6)).sqrt())**2)
    l1 = hi(1+cc1+q1+cc1*j1/(1-jj)); lay = hi(l1**4+(j1+cc1**2)**2)
    # Z(4^3): slice = torus 4 x 4, exact 2D integrals
    a = sum(q[k]**16 for k in n)+EPS; G16 = rho**16*(sum(q2[k]**16 for k in n)+EPS); fp = [((k*q[k-1] if k else 0)+(k+2)*q[k+1])/(k+1) for k in range(NM+3)]
    fpp = [((k*fp[k-1] if k else 0)+(k+2)*fp[k+1])/(k+1) for k in n]
    V0p = sum(q[k]**15*fp[k] for k in n)+EPS; Vpp = sum(q[k]**15*fpp[k] for k in n)+EPS; Vpq = sum(q[k]**14*fp[k]**2 for k in n)+EPS
    cc2 = hi(lay-a**2); cr = pos(cc2-16*u**4*V0p**2); h = cyc('t4')[1]; assert h[4] == 24
    j3 = hi(u**8*rho**16*(16*(sum(q2[k]**15*f22[k] for k in n)+EPS)+8*(sum(q2[k]**16*(1+(k > 0)) for k in n)+EPS))+h[6]*u**12*4*G16+tail(b, 't4', 8, legs=4)*G16); jj3 = hi(j3.sqrt())
    qj = hi(((u**8*V0p**2*(16*Vpp+240*Vpq)).sqrt()+(jj3*cr).sqrt())**2)
    l2 = hi(a+cc2/a+qj/a**2+cc2*j3/(a**2*(a-jj3))); tor = hi(l2**4+(j3+cc2**2/a**2)**2)
    r = lo(256*I4.log()-256*I3.log()-64*ring.log()-16*lay.log()-4*tor.log())
    if detail: print(' open blocks: log I^4 %.9g I^3 %.9g ring %.9g layer %.9g (j %.4g) torus4^3 %.9g (j %.4g, rest of the column %.4g) -> log Z(4^4) >= %.6f; 4096 u^6 = %.6f, +36864 u^10 = %.6f' % (*(fl(x) for x in (I4.log(), I3.log(), ring.log(), lay.log(), jj, tor.log(), jj3, cr, r, 4096*u**6, 4096*u**6+36864*u**10)),))
    return r
def cover(b_end, thr, first=2500):
    """cells [b1,b2] in units of 1/10000: P(2;b) <= 2 up(b2) - low(b1) < thr, because the normalised Z of every periodic box is nondecreasing in b"""
    q = lambda k: A(k)/10000; end = round(float(b_end)*10000); cur = 0; nx = first; out = []
    while cur < end:
        while True:
            try: p = hi(2*upper(q(nx))-(cubes(q(cur)) if cur else 0)); ok = p < A(thr)
            except (ValueError, AssertionError): ok = False
            if ok: break
            step = (nx-cur)*3//4
            if step < 1: raise SystemExit('cover fails at %d/10000' % cur)
            nx = cur+step
        out.append((cur, nx, p)); step = max(1, (nx-cur)*5//4); cur, nx = nx, min(end, nx+step)
    return out
def planted():
    """wrong inputs that must be rejected; the first line is a control that must be accepted"""
    bad = 0; thr = A('0.0445'); P = lambda b, **k: hi(2*upper(A(b), **k)-cubes(A(b)))
    def test(name, f, want=False):
        nonlocal bad
        try: ok, why = f(), ''
        except (ValueError, AssertionError) as e: ok, why = False, '(%s)' % e
        bad += ok != want; print('planted:', name, '->', 'accepted' if ok else 'rejected', why, '' if ok == want else 'ERROR', flush=True)
    test('CONTROL, must be accepted: number of a straight string for the loops t, b = 0.5', lambda: P('0.5', plant=lambda C: C.LL) < thr, True)
    test('number of a straight string for the loops t, b = 0.85', lambda: P('0.85', plant=lambda C: C.LL) < thr)
    test('terms y dropped in the bound for the loops t, b = 0.85', lambda: P('0.85', plant=lambda C: C.loops(False)) < thr)
    test('b = 0.856', lambda: P('0.856') < thr)
    test('only the class with three twists (contradicts P >= 0), b = 0.15', lambda: P('0.15', pick=3) >= 0)
    old = table('shells.json'); _tab['shells.json'] = [r[:4]+[r[4]*1000]+r[5:] if r[0] == 'C1' and r[1] == 6 else r for r in old]
    test('corrupted table (bound for one flux, E = 6, times 1000), b = 0.85', lambda: P('0.85') < thr); _tab['shells.json'] = old
    print('RESULT planted:', 'all wrong inputs rejected' if not bad else 'FAILED'); return bad
if __name__ == '__main__':
    if sys.argv[1] == 'planted': sys.exit(planted() > 0)
    if sys.argv[1] == 'gap':                                                   # Theorem 1 of version 1 at size 2
        sys.path.insert(0, OLD); from threshold import run
        for e in sys.argv[2:]: ok, g = run(A(e), 2); print('P(2;b) <=', e, ':', 'gap >= %.4f (rounded down)' % (int(float(g.lower())*1e4)/1e4) if ok else 'rejected')
        sys.exit()
    if sys.argv[1] == 'cover':
        c = cover(sys.argv[2], sys.argv[3])
        for x, y, p in c: print('[%.4f, %.4f] P <= %s' % (x/1e4, y/1e4, p.str(6, radius=False)))
        m = max(c, key=lambda t: float(t[2].upper()))
        print('RESULT cover: %d cells, every b in (0, %s], P(2;b) <= %s < %s' % (len(c), sys.argv[2], m[2].str(6, radius=False), sys.argv[3])); sys.exit()
    for s in sys.argv[1:]:
        b = A(s); up = upper(b, True); lw = cubes(b, True)
        print('b =', s, ' 2 log Z(2,4,4,4) <=', (2*up).str(7, radius=False), ' log Z(4^4) >=', lw.str(7, radius=False), ' P(2;b) <=', hi(2*up-lw).str(5, radius=False), flush=True)
