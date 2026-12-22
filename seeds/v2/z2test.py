# The new lemmas of SEEDS2.md in Z_2 gauge theory (labels 0, 1; u_1 = u; L^2 = 1), against exact numbers. The idea of this test is the referee's (../referee1/z2.py); own code.
# Gauge-invariant functions on a slice = elements of the cycle space (bit masks of links); W_st = What(s xor t), K = u^|s|. A twist flips the sign of one stack of plaquettes per plane.
import itertools, sys
import numpy as np
bad = 0
def ok(name, c, msg=''):
    global bad; bad += not c; print('ok  ' if c else 'FAIL', name, msg)
def wht(a):
    a = a.astype(float).copy(); h = 1
    while h < len(a): a = a.reshape(-1, 2, h); a = np.stack([a[:, 0]+a[:, 1], a[:, 0]-a[:, 1]], 1).reshape(-1); h *= 2
    return a
class Slab:
    def __init__(s, sides, u, tw=(), open_=()):                   # tw: list of twisted planes (m,n); open_: directions with free ends
        D = len(sides); V = list(itertools.product(*map(range, sides))); s.L = {}; s.u = u
        step = lambda v, m: tuple((v[i]+(i == m)) % sides[i] for i in range(D)); s.step = step
        for v in V:
            for m in range(D):
                if m in open_ and v[m] == sides[m]-1: continue
                s.L[v, m] = len(s.L)
        E = [(v, step(v, m)) for v, m in s.L]; root = {v: v for v in V}
        def f(x):
            while root[x] != x: x = root[x]
            return x
        tree, free = [], []
        for i, (a, b) in enumerate(E):
            a, b = f(a), f(b)
            if a != b: root[a] = b; tree.append(i)
            else: free.append(i)
        path = {V[0]: 0}; todo = True
        while todo:
            todo = False
            for i in tree:
                a, b = E[i]
                for a, b in ((a, b), (b, a)):
                    if a in path and b not in path: path[b] = path[a] ^ (1 << i); todo = True
        full = np.zeros(1, dtype=np.int64)
        for i in free: full = np.concatenate([full, full ^ ((1 << i) ^ path[E[i][0]] ^ path[E[i][1]])])
        s.free = free; s.full = full; s.E = np.bitwise_count(full).astype(int); s.K = float(u)**s.E; n = len(full); y = np.arange(n)
        s.flux = sum(((np.bitwise_count(full & sum(1 << i for (v, k), i in s.L.items() if k == m and v[m] == 0)) & 1).astype(int) << m) if m not in open_ else 0*full for m in range(D))
        W = np.ones(n); s.pl = {}
        for v in V:
            for m in range(D):
                for k in range(m+1, D):
                    if any(d in open_ and v[d] == sides[d]-1 for d in (m, k)): continue
                    p = s.co([(v, m), (step(v, m), k), (step(v, k), m), (v, k)]); s.pl[v, m, k] = p; g = -1 if (m, k) in tw and v[m] == v[k] == 0 else 1
                    W *= 1+u*g*(1-2*(np.bitwise_count(y & p) & 1).astype(int))
        s.Wd = W; s.Wh = wht(W)/n; s.W2 = wht(W*W)/n
    def co(s, ls):                                                 # coordinates of a closed link set
        r = 0
        for l in ls: r ^= (1 << s.free.index(s.L[l])) if s.L[l] in s.free else 0
        return r
    def ap(s, x, e): k = np.sqrt(s.K)*e; return k*wht(wht(k*x)*s.Wd)/len(k)
    def spec(s, e, k=14):                                           # leading eigenvalues on the sector e (0/1 vector) and Tr T^2
        r = np.random.default_rng(1).normal(size=(k, len(s.K)))*np.sqrt(s.K)*e
        for _ in range(14): r = np.linalg.qr(r.T)[0].T; r = np.array([s.ap(x, e) for x in r])
        r = np.linalg.qr(r.T)[0].T; l = np.sort(np.linalg.eigvalsh(r@np.array([s.ap(x, e) for x in r]).T))[::-1]
        kk = s.K*e; return l, (kk*wht(wht(kk)*wht(s.Wh**2))/len(kk)).sum()
def tr4(s, e): l, t = s.spec(e); r = max(0, t-(l**2).sum()); return (l**4).sum(), (l**4).sum()+r*r
XY, XZ, YZ = (0, 1), (0, 2), (1, 2)
for u in (0.1, 0.2, 0.3):
    print('--- u =', u)
    # three dimensions: twist average for the doubling (4;2,2) -> (4;4,2) and -> (4;4,4)
    z = [sum(tr4(Slab((2, 2), u, t), Slab((2, 2), u).flux == e)[0] for e in range(4)) for t in ((), (XY,))]
    A = Slab((4, 2), u); Z442 = sum(tr4(A, A.flux == e)[0] for e in range(4)); B = Slab((4, 4), u); Z444 = sum(tr4(B, B.flux == e)[0] for e in range(4))
    y = (z[0]**2+z[1]**2)/2; ok('twist average, 3D: Z(4,4,2) <= (z0^2+z1^2)/2', Z442 <= y+1e-12, '%.7f <= %.7f (without twists %.7f)' % (Z442, y, z[0]**2)); ok('second doubling', Z444 <= Z442**2 <= y*y+1e-12)
    # exact Parseval: flux weights of the slice (4,2), two time steps, from the two twist classes
    t2 = [sum(A.spec(A.flux == e)[1] for e in range(4) if (e >> 1 & 1) == k) for k in (0, 1)]; ok('flux weights from twists', abs(t2[0]+t2[1]-z[0]) < 1e-7 and abs(t2[0]-t2[1]-z[1]) < 1e-7, '%.6e %.6e' % tuple(t2))
    # open blocks in 3D: log Z(4^3) >= 64 log Z(I^3) - 64 log Z(I^2) - 16 log Z(4 x I) - 4 log Z(4^2)
    cube = 1+u**6; ring = 1.0; tor = B.Wh[0]; lay = 1+4*0                                          # Z(I^2) = Z(4 x I) = 1 in the normalised weight
    lb = 64*np.log(cube)-64*np.log(1.0)-16*np.log(ring)-4*np.log(tor); ok('open blocks, 3D', lb <= np.log(Z444), '%.6f <= %.6f' % (lb, np.log(Z444)))
    # slice 2^3, all twist classes: spectrum bound, remainder, block inequality, two-layer sums
    G1 = (1+u*u)**4*(1+(2*u/(1+u*u))**4)
    for k, tw in enumerate(((), (XY,), (XY, XZ), (XY, XZ, YZ))):
        S = Slab((2, 2, 2), u, tw); n0 = S.flux == 0; ex = n0.copy(); ex[0] = False; a = S.Wh[0]; c = np.sqrt(S.K)*S.Wh*ex; cc = c@c; Jc = S.ap(c, ex); q = c@Jc
        kk = S.K*ex; j2 = (kk*wht(wht(kk)*wht(S.Wh**2))/len(kk)).sum(); j = np.sqrt(j2); lam = S.spec(n0)
        F = a+cc/a+q/a**2+cc*j2/(a*a*(a-j)); r = lam[1]-lam[0][0]**2; ok('class %d: lambda and remainder' % k, lam[0][0] <= F+1e-13 and r <= j2+cc**2/a**2+1e-13, '%.8f <= %.8f, %.2e <= %.2e' % (lam[0][0], F, r, j2+cc**2/a**2))
        e1 = (S.flux == 1).astype(float); lo2 = e1*(S.E == 2); hi2 = e1-lo2; idx = np.flatnonzero(lo2); K = np.sqrt(S.K); M = K[idx][:, None]*S.Wh[idx[:, None] ^ idx]*K[idx]; B2 = sum((S.K[i]*S.K*hi2*S.Wh[np.arange(len(S.K)) ^ i]**2).sum() for i in idx)
        kk = S.K*hi2; D2 = (kk*wht(wht(kk)*wht(S.Wh**2))/len(kk)).sum(); an = np.linalg.norm(M, 2); bd = (np.linalg.norm(M@M)+B2)**2+(D2+B2)**2+2*B2*(an+np.sqrt(D2))**2; ex4 = tr4(S, e1)[0]
        ok('class %d: block inequality for one flux' % k, ex4 <= bd+1e-14, '%.3e <= %.3e (square of the trace %.3e)' % (ex4, bd, S.spec(e1)[1]**2))
        # layers perpendicular to z: signs al (plane xz), be (plane yz), twist sg inside the layers
        sg, al, be = XY in tw, XZ in tw, YZ in tw; P = Slab((2, 2), u, (XY,) if sg else ()); n = np.arange(len(P.K)); sign = np.where(P.flux & 1, (-1)**al, 1)*np.where(P.flux >> 1 & 1, (-1)**be, 1)
        VV = P.Wh[n[:, None] ^ n]; ok('class %d: Z_3 = sum of signed squares' % k, abs((sign*P.K@VV**2@P.K)-a) < 1e-12)
        I1, Ip, Ia = P.Wh[0], abs(P.Wh[P.pl[(1, 1), 0, 1]]), abs(P.Wh[P.co([((0, 0), 0), ((1, 0), 0), ((0, 1), 0), ((1, 1), 0)])]); kz = (-1)**al+(-1)**be; Lt = Ip
        x = I1**2+2*u**4*(4*Ip**2+2*Ia**2)+2*kz*u**4*(I1**2+Ia**2)+16*kz*u**6*Lt**2; n4, c1, c11 = (P.E == 4) & (P.flux == 0), (P.E == 4) & (P.flux == 1), (P.E == 4) & (P.flux == 3); GG = P.W2[0]
        assert (n4.sum(), c1.sum(), c11.sum()) == (6, 4, 8); T1 = (4*u**8*I1**2, 4*u**8*GG); T11 = (8*u**8*I1**2, 8*u**8*GG); s2 = (P.K[P.E >= 6]**2).sum(); r0 = GG-I1**2-4*Ip**2-2*Ia**2; r2 = GG-I1**2-Ia**2-4*Lt**2
        pos = 2*u**6*r0+u**8*6*GG+2*u**10*18*GG+s2*GG; qz = (-1)**(al+be)
        up = x+pos+kz*T1[kz > 0]+qz*T11[qz > 0]+4*u**8*max(kz, 0)*r2; dn = x+kz*T1[kz < 0]+qz*T11[qz < 0]-(0 if kz == 2 else pos+8*u**8*r2); ok('class %d: bounds of Z_3' % k, dn <= a+1e-13 and a <= up+1e-13, '%.8f <= %.8f <= %.8f' % (dn, a, up))
        # flux rule and adjacent strings in an untwisted / twisted plane, rest of a charged function
        st = lambda y, z: S.co([((0, y, z), 0), ((1, y, z), 0)]); w = S.Wh[st(0, 0) ^ st(0, 1)]; L0 = P.co([((0, 0), 0), ((1, 0), 0)]); Al = P.Wh[L0 ^ n[:, None] ^ n]; e2 = P.E == 2
        ok('class %d: flux rule, no term with two E = 2 states' % k, np.abs(Al[np.ix_(e2, e2)]).max() < 1e-15)
        rest = 2*u**4*(GG-I1**2-Ia**2)+(32*u**6/4+(P.K[P.E >= 4]**2).sum())*GG; m = (0 if al else 2)*u**2*(I1**2+Ia**2); ok('class %d: adjacent strings, plane xz %s' % (k, 'twisted' if al else 'plain'), abs(w) <= m+rest+1e-14, '%.5f <= %.5f' % (abs(w), m+rest))
        # hexagon: two perpendicular plaquettes with a common z-link, new remainder
        h = S.co([((1, 1, 0), 0), ((1, 1, 0), 1), ((0, 1, 0), 2), ((1, 0, 0), 2), ((1, 1, 1), 0), ((1, 1, 1), 1)]); w = abs(S.Wh[h])
        b = u**2*(I1**2+Ip**2)+u**4*(GG-I1**2-Ip**2)+u**4*2*(I1**2+Ia**2+2*Lt**2)+8*u**6*GG+4*u**6*GG+u**4*P.K[(P.E >= 4)].sum()*GG
        ok('class %d: hexagon' % k, w <= b, '%.5f <= %.5f' % (w, b))
    ok('planted: twisted classes left out in the wrong way (z1 alone) is below the exact value', Z442 > z[1]**2)
print('RESULT z2test:', 'all ok' if not bad else '%d failures' % bad)
