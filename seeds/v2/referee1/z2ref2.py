# Referee: exact Z_2 gauge theory on the slice 2^3 (2^17 gauge-invariant states, all twist classes), for the steps of SEEDS2.md that z2test.py does not test:
# twisted plaquette W_0p (explicit terms, rest), corner hexagon, group bound |M|_HS <= sum |M_gg|_HS, c^T J c with unequal plaquettes, E >= 8 in the column,
# int (W^m)^2 <= int W^2, one- and two-flux traces, and the whole chain z_k, with planted errors. Own code. Z_2: chi_n^2 = 1, no label 2.
import itertools, numpy as np
bad = 0; pop = np.bitwise_count
def ok(n, t, m=''):
    global bad; bad += not t; print('ok  ' if t else 'FAIL', n, m)
def wht(a):
    a = a.astype(float).copy(); h = 1
    while h < len(a): a = a.reshape(-1, 2, h); a = np.concatenate([a[:, :1]+a[:, 1:], a[:, :1]-a[:, 1:]], 1).reshape(-1); h *= 2
    return a
class T:
    """torus 2^D: states = closed link sets; link (v, m) has number D*v+m, v = bit mask"""
    def __init__(s, D):
        s.D = D; nv = 1 << D; s.lk = lambda v, m: 1 << (D*v+m); s.nl = D*nv
        cyc = [s.lk(v, m) | s.lk(v ^ 1 << m, m) for m in range(D) for v in range(nv) if not v >> m & 1]+[s.pl(v, m, n) for v in range(nv) for m in range(D) for n in range(m+1, D)]
        B = []
        for x in cyc:
            for y in B: x = min(x, x ^ y)
            if x: B.append(x)
        B.sort(reverse=True)
        for i in range(len(B)):                                           # reduced basis, pivots = leading bits
            for j in range(i): B[j] = min(B[j], B[j] ^ B[i])
        s.B = B; s.piv = [x.bit_length()-1 for x in B]; a = np.zeros(1, dtype=np.int64)
        for x in B: a = np.concatenate([a, a ^ x])
        s.a = a; s.n = len(a); s.E = pop(a).astype(int); s.fl = sum(((pop(a & sum(s.lk(v, m) for v in range(nv) if not v >> m & 1)) & 1).astype(int)) << m for m in range(D))
    def pl(s, v, m, n): return s.lk(v, m) ^ s.lk(v ^ 1 << m, n) ^ s.lk(v ^ 1 << n, m) ^ s.lk(v, n)
    def ix(s, x): return sum(1 << i for i, p in enumerate(s.piv) if x >> p & 1)
    def weight(s, u, tw):
        W = np.ones(s.n); y = np.arange(s.n); s.Y = np.zeros(s.n)
        for v in range(1 << s.D):
            for m in range(s.D):
                for n in range(m+1, s.D):
                    g = -1 if (m, n) in tw and not v >> m & 1 and not v >> n & 1 else 1; q = 1-2.*(pop(y & s.ix(s.pl(v, m, n))) & 1); W *= 1+u*g*q; s.Y += g*q
        return W
S3, S2 = T(3), T(2); assert (S3.n, S2.n) == (2**17, 2**5)
def spec(K, W, sel, k=10):
    n = len(K); r = np.sqrt(K)*sel; ap = lambda x: r*wht(wht(r*x)*W)/n; R = np.random.default_rng(2).normal(size=(k, n))*r
    for _ in range(5): R = np.array([ap(x) for x in np.linalg.qr(R.T)[0].T])
    R = np.linalg.qr(R.T)[0].T; l = np.sort(np.linalg.eigvalsh(R@np.array([ap(x) for x in R]).T))[::-1]; kk = K*sel; t2 = (kk*wht(wht(kk)*wht((wht(W)/n)**2))/n).sum(); return l, t2
def hs2(ka, kb, Wh): return (ka*wht(wht(kb)*wht(Wh**2))/len(Wh)).sum()       # sum K_s K_t W_st^2
for u in (0.15, 0.3):
    print('--- u =', u, flush=True); z, zb = [], []; K3, K2 = float(u)**S3.E, float(u)**S2.E; G0 = (wht(S3.weight(u, ())**2)/S3.n)[0]
    for k, tw in enumerate(((), ((0, 1),), ((0, 1), (0, 2)), ((0, 1), (0, 2), (1, 2)))):
        W = S3.weight(u, tw); Y = S3.Y.copy(); Wh = wht(W)/S3.n; a = Wh[0]; W2 = wht(W*W)/S3.n; G = W2[0]; ok('class %d: int (W^m)^2 <= int W^2' % k, G <= G0+1e-13)
        n0 = S3.fl == 0; low = {}
        # --- plaquette: layers = plane pq, vertical planes with signs al, be
        for (p, q) in ((0, 1), (0, 2), (1, 2)):
            r = 3-p-q; t = lambda m, n: (min(m, n), max(m, n)) in tw; al, be = (-1)**t(p, r), (-1)**t(q, r); V = S2.weight(u, ((0, 1),) if t(p, q) else ()); Vh = wht(V)/S2.n; g = (wht(V*V)/S2.n)[0]
            n = np.arange(S2.n); P = S2.ix(S2.pl(3, 0, 1)); A_ = np.abs(Vh[n[:, None] ^ n]); Bp = np.abs(Vh[P ^ n[:, None] ^ n]); KK = K2[:, None]*K2; e, fl = S2.E, S2.fl
            sg = np.where(fl & 1, al, 1)*np.where(fl >> 1 & 1, be, 1); n4, L = (e == 4) & (fl == 0), e == 2; kz = al+be; o = lambda x, y: Bp[x, y]*A_[x, y]
            l0, l1, d1 = [S2.ix(S2.lk(v, 0) | S2.lk(v ^ 1, 0)) for v in (0, 2)]+[None]; st = (l0, l1); df = [i for i in n if e[i] == 4 and fl[i] == 1]
            Lt = A_[l0, df[0]]; q13 = [Bp[l, d] for l in st for d in df]; q1, q3 = min(q13), max(q13); I1, Ip = A_[0, 0], Bp[0, 0]
            assert len(df) == 4 and sum(abs(x-q1) < 1e-13 for x in q13) >= 2
            # the explicit formula of the document, with Z_2 values: the pairs (string, deformed string) with p in the small region are 2 of 8
            cl = lambda l, d: Bp[l, d]; Q1 = [cl(l, d) for l in st for d in df if (S2.a[l] ^ S2.a[d]) == S2.pl(3, 0, 1)]; Q3 = [cl(l, d) for l in st for d in df if (S2.a[l] ^ S2.a[d]) != S2.pl(3, 0, 1)]; assert len(Q1) in (2, 4) or t(p, q)
            pairs = [(l, d) for l in st for d in df]; y = 2*kz*u**4*(o(l0, l0)+o(l0, l1))+kz*u**6*2*sum(o(l, d) for l, d in pairs)
            x = Ip*I1+2*u**4*sum(o(0, i) for i in n if n4[i]); r0 = g-I1**2-sum(A_[0, i]**2 for i in n if n4[i]); r2 = g-A_[l0, l0]**2-A_[l0, l1]**2-4*Lt**2; s2 = (K2[e >= 6]**2).sum()
            rV = 2*u**6*r0+6*6*u**8*g+2*u**10*(6+20)*g+s2*g+2*4*u**8*g+8*u**8*g+8*u**8*r2; rP = (2*u**6+8*u**8+26*u**8+2*u**10*26+s2)*g; rest = np.sqrt(rV*rP)
            tru = [abs(Wh[S3.ix(S3.pl(v, p, q))]) for v in range(8)]; low[p, q] = (x+y-rest, x+y+rest, max(tru)); assert np.ptp(tru) < 1e-13
            ok('class %d: W_0p, plane %d%d%s' % (k, p, q, ' (twisted)' if t(p, q) else ''), x+y-rest-1e-13 <= tru[0] <= x+y+rest+1e-13, '%.7f <= %.7f <= %.7f' % (x+y-rest, tru[0], x+y+rest))
            if u == 0.3 and k == 3 and (p, q) == (0, 1): ok('planted: signs of the vertical twists left out -> detected', not (x-y-rest-1e-13 <= tru[0] <= x-y+rest+1e-13))
        # --- corner hexagon, all 32, layers perpendicular to each axis: here z
        V = S2.weight(u, ((0, 1),) if (0, 1) in tw else ()); Vh = np.abs(wht(V)/S2.n); g = (wht(V*V)/S2.n)[0]; e, fl = S2.E, S2.fl; I1, Ip = Vh[0], Vh[S2.ix(S2.pl(3, 0, 1))]; l0, l1 = [S2.ix(S2.lk(v, 0) | S2.lk(v ^ 1, 0)) for v in (0, 2)]
        Ia = Vh[l0 ^ l1]; Lt = max(Vh[l0 ^ i] for i in range(S2.n) if e[i] == 4 and fl[i] == 1); rest = u**4*(g-I1**2-Ip**2)+2*u**4*(I1**2+Ia**2+2*Lt**2)+8*u**6*g+4*u**6*g+u**4*K2[e >= 4].sum()*g
        cub = [S3.ix(S3.lk(v, 0) ^ S3.lk(v ^ 1, 1) ^ S3.lk(v ^ 3, 2) ^ S3.lk(v, 2) ^ S3.lk(v ^ 4, 1) ^ S3.lk(v ^ 6, 0)) for v in range(8)]; w = max(abs(Wh[i]) for i in cub); assert all(S3.E[i] == 6 for i in cub)
        ok('class %d: corner hexagon' % k, w <= 2*u*u*I1*Ip+rest+1e-13, '%.5f <= %.5f' % (w, 2*u*u*I1*Ip+rest)); 
        if k == 0: ok('planted: half of the vacuum term and no rest -> detected', w > u*u*I1*Ip)
        # --- column, block of the states with E = 4, groups
        i4 = np.flatnonzero(n0 & (S3.E == 4)); assert len(i4) == 42; M = u**4*Wh[i4[:, None] ^ i4]; pls = {S3.ix(S3.pl(v, p, q)): (p, q) for v in range(8) for p, q in ((0, 1), (0, 2), (1, 2))}
        grp = [pls.get(i, None) for i in i4]; ax = [None if g_ else next(m for m in range(3) if S3.a[i] & sum(S3.lk(v, m) for v in range(8))) for i, g_ in zip(i4, grp)]; keys = [g_ or m for g_, m in zip(grp, ax)]
        parts = [np.array([kk == q for kk in keys]) for q in ((0, 1), (0, 2), (1, 2), 0, 1, 2)]; assert [p.sum() for p in parts] == [8]*3+[6]*3
        hs = np.linalg.norm(M); gb = sum(np.linalg.norm(M[np.ix_(p, p)]) for p in parts); ok('class %d: |M|_HS <= sum over 6 groups' % k, hs <= gb, '%.6f <= %.6f; diagonal blocks alone %.6f' % (hs, gb, np.sqrt(sum(np.linalg.norm(M[np.ix_(p, p)])**2 for p in parts))))
        ex = n0.copy(); ex[0] = False; c2 = K3*Wh**2; cc = c2[ex].sum(); hi8 = c2[n0 & (S3.E >= 8)].sum(); b8 = u**8*(G0-a*a-8*sum(max(0, low[p][0])**2 for p in low)); ok('class %d: E >= 8 in the column' % k, hi8 <= b8, '%.3e <= %.3e' % (hi8, b8))
        cP = np.zeros(S3.n); ip = np.array(list(pls)); cP[ip] = np.sqrt(K3[ip])*Wh[ip]; ap = lambda x: np.sqrt(K3)*wht(wht(np.sqrt(K3)*x)*W)/S3.n; q = cP@ap(cP); wm = max(abs(Wh[ip])); YY = (W*Y*Y).mean()
        gP = u**4*wm*np.sqrt(YY)+u**4*sum(wm-abs(Wh[i]) for i in ip)*np.sqrt(a); ok('class %d: plaquette part of c^T J c' % k, q <= gP**2+1e-15, '%.4e <= %.4e' % (q, gP**2))
        # --- traces
        l, t2 = spec(K3, W, n0); lam = l[0]; r = t2-(l**2).sum(); z0 = (l**4).sum()+max(r, 0)**2*0
        fx = {}
        for F in range(1, 8): l, t = spec(K3, W, S3.fl == F); fx[F] = ((l**4).sum(), t)
        flux = fx.get; two = flux(3); tot = z0+sum(flux(F)[0] for F in range(1, 8)); z.append(tot)     # tot: leading eigenvalues of every sector, a lower bound of Tr T^4
        h2 = lambda A_, B_: hs2(K3*A_, K3*B_, Wh); f1 = S3.fl == 1; D2 = h2(f1 & (S3.E >= 4), f1 & (S3.E >= 4)); t16 = np.flatnonzero(f1 & (S3.E == 4)); t24 = (S3.fl == 3) & (S3.E == 4); assert (len(t16), t24.sum()) == (16, 24)
        bd = (16*u**4*a)**2+32*u**10*G0+(K3[f1 & (S3.E >= 6)]**2).sum()*G0; ok('class %d: delta for one flux; two fluxes' % k, D2 <= bd and two[1] <= (24*u**4*a)**2+2*u**10*24*G0+(K3[(S3.fl == 3) & (S3.E >= 6)]**2).sum()*G0, '%.3e <= %.3e' % (D2, bd))
        # chain: lambda and remainder with the bounds of this file; sectors with Tr T^4 <= (Tr T^2)^2 where the document does so
        c4 = c2[n0 & (S3.E == 4)].sum(); c6 = c2[n0 & (S3.E == 6)].sum(); ccb = c4+c6+b8; o6 = n0 & (S3.E >= 6); e4 = n0 & (S3.E == 4); j66 = (K3[o6]**2).sum()*G0; j2 = gb**2+2*u**10*42*G0+j66; j = np.sqrt(j2)
        if ccb < .5 and j < a:
            c4v = np.where(e4, np.sqrt(K3)*Wh, 0)-cP; qJ = (gP+np.sqrt(np.sqrt(j2)*(c4v@c4v))+np.sqrt(np.sqrt(j66)*(c6+b8)))**2; lb = a+ccb/a+qJ/a**2+ccb*j2/(a*a*(a-j)); zb.append(lb**4+(j2+ccb**2/a**2)**2+sum((flux(F)[1])**2 for F in range(1, 8))); ok('class %d: z_k <= bound' % k, tot <= zb[-1], '%.8f <= %.8f' % (tot, zb[-1]))
print('RESULT z2ref2:', 'all ok' if not bad else '%d failures' % bad)
