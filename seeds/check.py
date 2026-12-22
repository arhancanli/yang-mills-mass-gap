# Independent check of cert.py: other interval library (mpmath.iv), own Bessel series, 2D integrals as matrix traces,
# tables from enum.c, tails from the weight enumerator of the cycle space. No code or number is taken from cert.py;
# only the list of cells (cover.log) is read, and every cell is evaluated again.
import sys, os, itertools
from mpmath import iv, mpf
iv.prec = 110; I = iv.mpf
HERE = os.path.dirname(os.path.abspath(__file__)); N = 30; ERR = I([-1e-15, 1e-15])
top = lambda x: I(x.b); bot = lambda x: I(x.a)
def rows(f): return [tuple(map(int, l.split())) for l in open(os.path.join(HERE, f))]
class Table:
    def __init__(s, f2='enum2.txt', f3='enum3.txt'): s.t2, s.t3 = rows(f2), rows(f3)
def bes(n, x):
    t = I(1)
    for k in range(1, n+1): t = t*x/2/k
    s = I(0); k = 0
    while k < 45: s += t; k += 1; t = t*x*x/4/(k*(k+n))
    return s+I([0, 1])*2*t                                                  # ratio of later terms < 1/2 for x <= 4
memo = {}
def ser(x):
    k = (str(x.a), str(x.b))
    if k not in memo:
        i1 = bes(1, x); memo[k] = ([bes(n+1, x)/i1 for n in range(N+8)], 2*i1/x)
    return memo[k]
# integer matrices: powers of the adjacency matrix of the half line (cut far above N)
M = N+8
def mm(a, b): return [[sum(a[i][k]*b[k][j] for k in range(M) if a[i][k] and b[k][j]) for j in range(M)] for i in range(M)]
Ad = [[int(abs(i-j) == 1) for j in range(M)] for i in range(M)]; Id = [[int(i == j) for j in range(M)] for i in range(M)]
P1 = Ad; P2 = mm(Ad, Ad); P4 = mm(P2, P2); T1 = [[P2[i][j]-Id[i][j] for j in range(M)] for i in range(M)]; T2 = mm(T1, T1); T4 = mm(T2, T2)
class Flat:                                                                 # 2 x 2 torus
    def __init__(s, x):
        q = ser(x)[0]; R = range(N); d4 = [q[n]**4 for n in R]
        tr = lambda K: sum((d4[n]*K[n][n] for n in R), I(0))+ERR
        s.one, s.L2, s.L4, s.X, s.X2, s.X4 = tr(Id), tr(P2), tr(P4), tr(T1), tr(T2), tr(T4)
        s.a, s.a2, s.a4 = [sum((q[n]**2*q[m]**2*K[n][m]**2 for n in R for m in R if K[n][m]), I(0))+ERR for K in (P1, P2, P4)]
        w = [(m+1)*q[m] for m in range(M)]
        s.p, s.p2, s.p4 = [sum((q[n]**3/(n+1)*sum(K[n][m]*w[m] for m in range(M) if K[n][m]) for n in R), I(0))+ERR for K in (P1, P2, P4)]
        s.t, s.tt = [sum((q[n]**3*q[m]*K[n][m]**2 for n in R for m in R if K[n][m]), I(0))+ERR for K in (P1, P2)]
        s.c = sum(((n+1)**2*d4[n] for n in R), I(0))+ERR; s.c4 = 4*s.c
def cycles(D):                                                              # {(flux class vector, weight): number} of the cycle space
    V = 1 << D; L = [(v, v ^ (1 << m), m, v >> m & 1) for v in range(V) for m in range(D)]; cnt = {}
    tree = {0}; T = []; par = {0: (0, 0)}
    for v in range(1, V):                                                    # spanning tree: remove the lowest bit
        m = [k for k in range(D) if v >> k & 1][0]; u = v & (v-1)
        T.append(next(i for i, l in enumerate(L) if {l[0], l[1]} == {u, v})); par[v] = (u, T[-1])
    def pathmask(v):
        x = 0
        while v: v, e = par[v]; x ^= 1 << e
        return x
    B = [(1 << i) ^ pathmask(l[0]) ^ pathmask(l[1]) for i, l in enumerate(L) if i not in T]
    fm = [sum(1 << i for i, l in enumerate(L) if l[2] == m and l[3] == 0) for m in range(D)]
    x = 0
    for k in range(1 << len(B)):
        if k: x ^= B[(k & -k).bit_length()-1]
        key = (tuple(bin(x & f).count('1') & 1 for f in fm), bin(x).count('1')); cnt[key] = cnt.get(key, 0)+1
    return cnt
CYC = {2: cycles(2), 3: cycles(3)}
def dim0(n, k):                                                             # dimension of the invariants of k spins n: c_0 - c_2
    c = {0: 1}
    for _ in range(k):
        e = {}
        for j, z in c.items():
            for t in range(n+1): e[j+t] = e.get(j+t, 0)+z
        c = e
    s = n*k
    return 0 if s % 2 else c[s//2]-c.get(s//2-1, 0)
def rest(x, D, E0, pw, sect=None):                                          # generic sum over all label sets with E >= E0
    q = ser(x)[0]; leg = 2*D; nl = D << D
    g = [(n+1)*iv.exp(iv.log(I(dim0(n, leg) if n <= 12 else (n+1)**(leg-2)))*2/leg)*q[n]**pw if n and (n*leg) % 2 == 0 else I(1) for n in range(N)]
    ev = sum(g[2::2], I(1))+ERR; od = sum(g[1::2], I(0))+ERR; tot = I(0)
    def pw_poly(base, k):                                                   # base: {power of z: coefficient}, truncated below E0
        r = {0: I(1)}
        for _ in range(k):
            s = {}
            for a, y in r.items():
                for b, z in base.items():
                    if a+b < E0: s[a+b] = s.get(a+b, I(0))+y*z
            r = s
        return r
    be = {n: g[n] for n in range(0, E0, 2)}; bo = {n: g[n] for n in range(1, E0, 2)}
    for w in {k[1] for k in CYC[D]}:
        c = sum(v for k, v in CYC[D].items() if k[1] == w and (sect is None or k[0] == sect))
        if c:
            t = ev**(nl-w)*od**w
            if w < E0:
                a, b = pw_poly(be, nl-w), pw_poly(bo, w)
                t -= sum((y*z for i, y in a.items() for j, z in b.items() if i+j < E0), I(0))
            tot += c*t
    return top(tot)
def tab(rowsx, x, E, pw, cl=None):
    q = ser(x)[0]; s = I(0)
    for r in rowsx:
        if r[1] == E and (cl is None or r[0] == cl):
            t = I(r[9])
            for n in range(6): t *= q[n+1]**(pw*r[2+n])
            s += t
    return s
class Cube:                                                                 # 3D torus 2^3
    def __init__(s, x, T):
        q, c = ser(x); s.u, s.v = u, v = q[1], q[2]; s.F = f = Flat(x); s.K = k = Flat(2*x); s.r = r = (ser(2*x)[1]/c**2)**4
        s.s6 = top(sum((tab(T.t2, x, E, 2) for E in (6, 8, 10, 12)), I(0))+rest(x, 2, 14, 2))
        even = f.one**2+8*u**4*f.p**2+4*u**4*f.a**2+8*v**2*f.X**2+4*u**4*(f.L2**2+f.a**2)+32*u**6*f.t**2
        s.lo = bot(even); xs = r*(4*k.c+8*k.one)/3
        s.hi = top(even+2*u**6*(r*k.one-f.one**2-4*f.p**2-2*f.a**2-4*f.X**2)+8*u**8*(r*k.L2-f.L2**2-f.a**2-4*f.t**2)
                   +u**8*(r*(4*k.p2+12*k.L2+2*k.a2)+4*xs)+4*v**4*r*k.X2+s.s6*r*k.one)
        s.e = top(s.hi-f.one**2); s.z4 = 160*u**8+36*v**4+s.s6; s.z = 16*u**4+s.z4; s.xs = xs
        g = r*k.L2; S = (32*u**6+s.z4)*g
        s.L = top(2*u**2*(f.L2**2+f.a**2)+2*u**4*(g-f.L2**2-f.a**2)+S); s.Lt = top(4*u**2*f.t**2+2*u**4*(g-2*f.t**2)+S)
    def one(s, m, g, sub=True): return top(m*s.F.one+iv.sqrt((2*s.u**4*(g-(m*m if sub else 0))+s.z*g)*s.e))
    def two(s, m, g): return top(m*m+2*s.u**4*(g-m*m)+s.z*g)
def upper(x, T, strings=16):
    q, c = ser(x); u, v = q[1], q[2]; A = Cube(x, T); B = Cube(2*x, T); f, k, r = A.F, A.K, A.r; f2, k2, r2 = B.F, B.K, B.r
    pre = (ser(2*x)[1]/c**2)**24; G = top(pre*B.hi)
    m = None
    for n in (64, 128, 256):
        h = I(1)/n; t = top((iv.log(Cube(x+h, T).hi/A.lo)+24*iv.log(ser(x+h)[1]/c))*n/24)
        if m is None or t.b < m.b: m = t
    yy = top(64*(Cube(x+I(1)/8, T).hi*(ser(x+I(1)/8)[1]/c)**24+Cube(x-I(1)/8, T).hi*(ser(x-I(1)/8)[1]/c)**24-2*A.lo))
    wp = top(2*m*A.hi); wa = A.one(f.a, r*k.a2); wd = A.L; w2 = A.one(f.X, r*k.X2); xc = top(iv.sqrt(A.L*A.Lt)); wi = A.one(f.t, r*k.tt)
    s1 = sum((tab(T.t2, x, E, 1) for E in (6, 8, 10, 12)), I(0))+rest(x, 2, 14, 1)
    jn = 2*u**2*(4*u**2*r*k.L2+u**4*(r*(4*k.p2+12*k.L2+2*k.a2)+4*A.xs)+4*v**2*r*k.X2+s1*r*k.one)
    r0 = u**4*(2*r*k.one-2*f.one**2-f.p**2/2)
    wb = top(u**2*(2*f.one**2+f.p**2/2)+r0+jn); wq = top(2*u**2*f.one*f.p+r0+jn)
    s3 = iv.sqrt(I(3)); wj = A.one(s3*u**2+4/s3*(sum(q[n]**2 for n in range(1, N))+ERR)*(sum((n+1)*q[n]**2 for n in range(1, N))+ERR), I(16)/3*r*k.one, False)
    df = f.t-f.p/2; wf = A.one(I(max(abs(df.a), abs(df.b)))*2/s3, 12*r*k.one)
    cP = 24*u**4*wp**2
    cR = top(u**4*(12*wa**2+6*wd**2)+12*v**2*w2**2+u**6*(96*wb**2+32*wq**2+96*xc**2)+u**4*v*(48*wj**2+96*wf**2)+u**8*(G-A.lo**2*(1+96*u**2)))
    cc = top(cP+cR)
    gp, ga, gx, gl = [top(pre*B.one(a, r2*b)) for a, b in ((f2.p2, k2.p4), (f2.a2, k2.a4), (f2.X2, k2.X4), (f2.L2, k2.L4))]
    gd = top(pre*B.two(f2.L2, r2*k2.L4)); gc = top(pre*B.one(f2.c, r2*k2.c4, False))
    H = lambda cl, sec: G*(sum((tab(T.t3, x, E, 2, cl) for E in (6, 8, 10)), I(0))/(1, 3, 3, 1)[cl]+rest(x, 3, 12, 2, sec))
    J2 = top(u**8*(24*gp+12*ga+6*gd)+12*v**4*gx+H(0, (0,0,0))); J = top(iv.sqrt(J2))
    if not J.b < A.lo.a: return None
    qj = top((2*u**4*wp*iv.sqrt(yy)+iv.sqrt(J*cR))**2)
    if not (cc/A.lo**2+2*qj/A.lo**3+3*cc*J2/(A.lo**2*(A.lo-J)**2)).b < 1: return None
    if not (cc/(A.lo-J)**2).b < 1: return None
    l1 = A.hi+cc/A.hi+qj/A.hi**2+cc*J2/(A.hi**2*(A.hi-J)); l2 = A.hi+cc/(A.hi-J); lam = I(min(l1.b, l2.b))
    e1 = top(4*u**4*((A.hi+w2)**2+2*wa**2+wd**2)+8*u**2*(8*u**4*(wi**2+xc**2)+u**6*(gl-A.lo**2))+16*u**8*gl+H(1, (1,0,0)))
    e2 = top(8*u**8*(gl+(4*gc+8*G)/3+gd)+H(2, (1,1,0))); e3 = top(H(3, (1,1,1)))
    z = top(lam**4+(cc+J2)**2+3*e1**2+3*e2**2+e3**2)
    a = bot(8*u**4*(1+4*u**4+64*u**6)**2); b = bot(4*u**8)
    if not (z.b < 2 and (z-2*a-b).a > 1): return None
    z = top((z-2*a-b)**2+2*a**2+b**2); a = bot(strings*u**4*(1+128*u**6)**2); b = bot(8*u**8)
    if not (z.b < 2 and (z-a-2*b).a > 1): return None
    return top(iv.log((z-a-2*b)**2+a**2+2*b**2))
def lower(x):
    u = ser(x)[0][1]; return bot(16*iv.log(1+64*u**6)+4*iv.log(1+768*u**6))
def threshold(e, s=2, K=400):
    """does D(s;2s,2s,2s) <= e propagate?  variable t = -log rho"""
    f = lambda t: 2*iv.log(1+iv.exp(-t))-iv.log(1+iv.exp(-2*t))
    def back(y): w = iv.exp(y)-1; return -iv.log(w/(1+iv.sqrt(1-w*w)))
    lim = f(iv.log(I(4))); g = lambda r: (1+r)/(1-r)*((1+r*r)*iv.log(1+r)/r-r*iv.log(r)); best = None
    if not (I(e)).b < lim.a: return None
    t = bot(back(I(e)))
    for n in range(s, K):
        best = t/n if best is None or (t/n).a < best.a else best; x = 1+I(1)/n
        for _ in range(3):
            y = 2*x*iv.log(1+iv.exp(-t))-iv.log(1+iv.exp(-2*x*t))
            if not y.b < lim.a: return None
            t = bot(back(y))
        t = bot(t*x)
    r = iv.exp(-t); u1 = r*iv.exp(g(r)/K); u2 = u1*iv.exp(g(u1)/K); c = g(r)+g(u1)+g(u2)
    if not ((u2*iv.exp(g(u2)/K)).b < 0.25 and (t-c*K/(K-1)).a > 0): return None
    e = (t-c*K/(K-1))/K; return e if e.a < best.a else best
if __name__ == '__main__':
    T = Table(); bad = []; x4 = lambda k: I(k)/10000
    for name, END, THR in (('cover_075.log', 7500, '0.0330'), ('cover.log', 7700, '0.0445')):
        cells = [(round(float(l[1:7])*1e4), round(float(l[9:15])*1e4)) for l in open(os.path.join(HERE, name)) if l[0] == '[']
        ok = cells[0][0] == 0 and cells[-1][1] == END and all(a[1] == b[0] for a, b in zip(cells, cells[1:])); bad += [not ok]
        worst = 0
        for a, b in cells:
            p = upper(x4(b), T); p = None if p is None else 2*p-(lower(x4(a)) if a else 0); good = p is not None and p.b < I(THR).a; bad += [not good]; worst = max(worst, float(p.b))
        print('%s: %d cells join up: %s; largest cell bound for b <= %.2f: %.6f < %s: %s' % (name, len(cells), ok, END/1e4, worst, THR, not any(bad)))
    p = 2*upper(x4(7700), T)-lower(x4(7700)); print('P(2;0.77) <= %.6f' % float(p.b))
    iv.prec = 1200                                                            # rho_n falls below 1e-100: the recursion needs more digits
    for e in ('0.0330', '0.044423', THR):
        g = threshold(e); print('threshold', e, 'propagates:', g is not None, ' gap > %.5f' % float(g.a)); bad += [g is None]
    iv.prec = 110
    # must-fail inputs
    F = []
    F += [('b = 0.78 at threshold 0.0445', not (2*upper(x4(7800), T)-lower(x4(7800))).b < I(THR).a)]
    F += [('threshold 0.0446', threshold('0.0446') is None), ('threshold 0.05', threshold('0.05') is None)]
    Tb = Table(); Tb.t3 = [r if not (r[0] == 0 and r[1] == 6) else r[:9]+(r[9]*1000,) for r in Tb.t3]
    q = upper(x4(7700), Tb); F += [('corrupted table (bound for neutral E = 6 times 1000)', q is None or not (2*q-lower(x4(7700))).b < I(THR).a)]
    y = I(3)/20; p16, p17 = [2*upper(y, T, k)-lower(y) for k in (16, 17)]              # P >= 0 always; leading term 480 u^8
    print('b = 0.15: bound %.3e, 480 u^8 = %.3e' % (float(p16.b), float((480*ser(y)[0][1]**8).b))); bad += [not p16.a > (480*ser(y)[0][1]**8).b]
    F += [('17 flux strings in place of 16 (contradicts P >= 0)', p17.b < 0)]
    for n, y in F: print('must fail:', n, '->', 'rejected' if y else 'ACCEPTED'); bad += [not y]
    print('RESULT check:', 'OK' if not any(bad) else 'FAILED')
