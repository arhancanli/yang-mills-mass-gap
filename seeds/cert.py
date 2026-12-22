# Certified upper bound for P(2;b) = 2 log Z(2,4,4,4) - log Z(4,4,4,4), 4D SU(2) Wilson action, b = 4/g^2.
# Ball arithmetic (python-flint). Statements and proofs: SEEDS.md, section 4 (same names).
# Normalised plaquette weight w(g) = exp((b/2) chi_1(g))/c0(b) = sum_n (n+1) u_n chi_n(g), u_n = I_{n+1}(b)/I_1(b), c0 = 2 I_1(b)/b.
import json, sys, itertools, os
from flint import arb, ctx
ctx.prec = 128
A = arb; NM = 40
EPS = A(0, 1e-15)        # covers all terms n >= NM: u_n <= (x/2)^n e^{x^2/(4n+8)}/(n+1)! < 1e-37 for x <= 4
HERE = os.path.dirname(os.path.abspath(__file__))
def hi(x): return A(x.upper())
def lo(x): return A(x.lower())
_c = {}
def U(b):
    k = str(b)
    if k not in _c:
        I = [b.bessel_i(n) for n in range(NM+6)]
        _c[k] = ([I[n+1]/I[1] for n in range(NM+4)], 2*I[1]/b)
    return _c[k]
def path(n, m, k, spin2=False):           # int chi_n chi_m chi_1^k, or chi_2^k
    v = {n: 1}
    for _ in range(k):
        w = {}
        for j, c in v.items():
            for t in ((abs(j-2), j, j+2) if spin2 and j >= 2 else (1, 3) if spin2 and j == 1 else (2,) if spin2 else (j-1, j+1)):
                if t >= 0: w[t] = w.get(t, 0)+c
        v = w
    return v.get(m, 0)
def two_d(b):
    """exact integrals over the 2 x 2 torus of the normalised weight (4 plaquettes) times loops"""
    q, _ = U(b); R = range(NM); r = {}
    a = [[(n+1)*q[n] for n in range(NM+4)]]
    for k in range(4): a.append([(a[k][n-1] if n else 0)+a[k][n+1] for n in range(NM+3-k)])
    plaq = lambda k: sum(q[n]**3*a[k][n]/(n+1) for n in R)
    loop = lambda k: sum(q[n]**4*path(n,n,k) for n in R)
    two = lambda k: sum(q[n]**2*q[m]**2*path(n,m,k)**2 for n in R for m in range(max(0,n-k),n+k+1) if path(n,m,k))
    r['1'] = sum(q[n]**4 for n in R); r['p'], r['p2'], r['p4'] = plaq(1), plaq(2), plaq(4)
    r['L2'], r['L4'] = loop(2), loop(4)                                   # straight loop (or any simple non-contractible loop)
    r['a'], r['a2'], r['a4'] = two(1), two(2), two(4)                     # product of two adjacent parallel loops, its square, 4th power
    r['X'], r['X2'], r['X4'] = [sum(q[n]**4*path(n,n,k,True) for n in R) for k in (1,2,4)]     # chi_2 of a loop
    r['c2'] = sum(q[n]**4*(n+1)**2 for n in R); r['c4'] = 4*r['c2']      # >= L_x^2 L_y^2, L_x^4 L_y^4
    r['Lt'], r['Lt2'] = [sum(q[n]**3*q[m]*path(n,m,k)**2 for n in R for m in range(max(0,n-k),n+k+1)) for k in (1,2)]
    return {k: v+EPS for k, v in r.items()}
def pmul(p, r, D):
    s = [A(0)]*(D+1)
    for i, x in enumerate(p):
        for j, y in enumerate(r):
            if i+j <= D: s[i+j] += x*y
    return s
def tail(b, dim, E0, power=2, sector=None):
    """Sum over label sets with E >= E0 (in one flux sector, if given) of prod_l (n_l+1) u_n^power * prod_v dim Inv_v (Hoelder at the vertices)"""
    q, _ = U(b); legs = 2*dim; nl = dim*2**dim; f = []
    for n in range(NM):
        if n <= 12:
            v = {0: 1}
            for _ in range(legs):
                w = {}
                for j, c in v.items():
                    for t in range(abs(j-n), j+n+1, 2): w[t] = w.get(t, 0)+c
                v = w
            m = v.get(0, 0)
        else: m = (n+1)**(legs-2)
        f.append((n+1)*(A(m)**(A(2)/legs))*q[n]**power)
    ev = [f[n] if n % 2 == 0 else A(0) for n in range(NM)]; od = [f[n] if n % 2 else A(0) for n in range(NM)]
    V = list(itertools.product((0, 1), repeat=dim)); hist = {}
    for sg in itertools.product((1, -1), repeat=len(V)):
        S = dict(zip(V, sg))
        for tw in itertools.product((1, -1), repeat=dim if sector else 0):
            k = 0; ch = 1
            for t, e in zip(tw, sector or ()): ch *= t**e
            for v in V:
                for m in range(dim):
                    w = list(v); w[m] ^= 1; s = S[v]*S[tuple(w)]
                    if sector and v[m] == 0: s *= tw[m]
                    k += s < 0
            hist[k] = hist.get(k, 0)+ch
    norm = 2**(len(V)+(dim if sector else 0)); fe = sum(ev)+EPS; fo = sum(od)+EPS; tot = A(0); low = [A(0)]*E0
    P = [ev[i]+od[i] for i in range(E0)]; Mi = [ev[i]-od[i] for i in range(E0)]
    one = [A(1)]+[A(0)]*(E0-1); pp = [one]; mm = [one]
    for _ in range(nl): pp.append(pmul(pp[-1], P, E0-1)); mm.append(pmul(mm[-1], Mi, E0-1))
    for k, c in hist.items():
        tot += c*(fe+fo)**(nl-k)*(fe-fo)**k
        low = [x+c*y for x, y in zip(low, pmul(pp[nl-k], mm[k], E0-1))]
    return hi((tot-sum(low))/norm)
_tab = {}
def shell(name, b, cls, E, power, col=4):
    if name not in _tab: _tab[name] = json.load(open(os.path.join(HERE, name)))
    q, _ = U(b); s = A(0)
    for r in _tab[name]:
        if (cls is None or r[0] == cls) and r[1] == E:
            t = A(r[col])
            for n, m in r[2]: t *= q[n]**(power*m)
            s += t
    return s
class ThreeD:
    """bounds for the 3D torus 2^3 at coupling b, read as two 2 x 2 layers"""
    def __init__(s, b):
        q, c = U(b); q2, c2 = U(2*b); s.u = u = q[1]; s.u2 = u2 = q[2]
        s.I = I = two_d(b); r4 = (c2/c**2)**4; s.G = G = {k: r4*v for k, v in two_d(2*b).items()}      # G[k] = int V^2 (loop)
        s.t2 = hi(sum(shell('shells2.json', b, None, E, 2) for E in (6, 8, 10, 12))+tail(b, 2, 14))     # Sum_{E>=6} K^2 sup rho, 2 x 2 slice
        cross = (4*G['c2']+8*G['1'])/3                                    # two loops of different direction sharing a vertex, both states
        first = u**4*(4*I['p']**2+2*I['a']**2)+u2**2*4*I['X']**2; m4 = 4*I['p']**2+2*I['a']**2+4*I['X']**2
        e22 = u**4*(4*I['L2']**2+4*I['a']**2)
        rest = G['L2']-I['L2']**2-I['a']**2-4*I['Lt']**2
        s.low = lo(I['1']**2+2*first+e22+32*u**6*I['Lt']**2)
        s.up = hi(I['1']**2+2*first+2*u**6*(G['1']-I['1']**2-m4)+e22+8*u**2*(4*u**4*I['Lt']**2+u**6*rest)
                  +u**8*(4*G['p2']+12*G['L2']+2*G['a2']+4*cross)+4*u2**4*G['X2']+s.t2*G['1'])
        s.R1 = hi(s.up-I['1']**2)
        s.sig4 = u**8*(16*4+2*16+4*16)+36*u2**4+s.t2; s.sig = 16*u**4+s.sig4
        SL = 32*u**6*G['L2']+s.sig4*G['L2']
        s.RL = hi(2*u**2*(I['L2']**2+I['a']**2)+2*u**4*(G['L2']-I['L2']**2-I['a']**2)+SL)
        s.Rt = hi(4*u**2*I['Lt']**2+2*u**4*(G['L2']-2*I['Lt']**2)+SL)
    def X(s, m, sq, m2=None, sq2=None, exact=True):
        """neutral A in layer 0 with 2D mean m, sq = int V^2 A^2; same for B in layer 1 (None: B = 1): upper bound of int W A B.
        exact=False: m is only an upper bound of the mean, so its square is not subtracted"""
        R = lambda m, g: 2*s.u**4*(g-m*m if exact else g)+s.sig*g
        return hi(m*s.I['1']+(R(m, sq)*s.R1).sqrt()) if m2 is None else hi(m*m2+(R(m, sq)*R(m2, sq2)).sqrt())
def up_24444(b, detail=False):
    """upper bound of log Z(2,4,4,4) (normalised)"""
    q, c = U(b); u, u2 = q[1], q[2]; T = ThreeD(b); D = ThreeD(2*b); I, Gm, J, H = T.I, T.G, D.I, D.G
    zu, zl = T.up, T.low; pre = (U(2*b)[1]/c**2)**24; G = hi(pre*D.up); lc = c.log()
    # mean plaquette (convexity of log Z) and second moment of Y = sum chi/2 (cosh(hY)-1 >= h^2 Y^2/2)
    mean = None
    for h in (A(1)/64, A(1)/128, A(1)/256):
        x = hi(((ThreeD(b+h).up/zl).log()+24*(U(b+h)[1]/c).log())/(24*h)); mean = x if mean is None or x < mean else mean
    h = A(1)/8
    YY = hi((ThreeD(b+h).up*(U(b+h)[1]/c)**24+ThreeD(b-h).up*(U(b-h)[1]/c)**24-2*zl)/h**2)
    W0p = hi(2*mean*zu); Wa = T.X(I['a'], Gm['a2']); Wd = T.RL; WX = T.X(I['X'], Gm['X2']); Wss = zu+WX
    XC = hi((T.RL*T.Rt).sqrt()); Win = T.X(I['Lt'], Gm['Lt2'])
    # neutral states with E = 6
    v00, v0p = I['1'], I['p']
    s1 = sum(shell('shells2.json', b, None, E, 1) for E in (6, 8, 10, 12))+tail(b, 2, 14, 1)
    cross = (4*Gm['c2']+8*Gm['1'])/3
    jp = hi(2*u**2*(4*u**2*Gm['L2']+u**4*(4*Gm['p2']+12*Gm['L2']+2*Gm['a2']+4*cross)+4*u2**2*Gm['X2']+s1*Gm['1']))
    r0 = u**4*(2*Gm['1']-2*v00**2-v0p**2/2)
    Wb = hi(u**2*(2*v00**2+v0p**2/2)+r0+jp); Wp = hi(2*u**2*v00*v0p+r0+jp)
    sk = sum(q[k]**2 for k in range(1, NM))+EPS; sn = sum((n+1)*q[n]**2 for n in range(1, NM))+EPS
    WD = T.X(A(3).sqrt()*u**2+4/A(3).sqrt()*sk*sn, A(16)/3*Gm['1'], exact=False)
    WE = T.X(2/A(3).sqrt()*abs(I['Lt']-v0p/2), 12*Gm['1'])
    # vacuum column c
    m4low = 24*(2*u*zl)**2
    cP = 24*u**4*W0p**2
    c6 = u**6*(96*Wb**2+32*Wp**2+96*XC**2)+u**4*u2*(48*WD**2+96*WE**2)
    c8 = u**8*(G-zl**2-m4low)
    cperp = hi(u**4*(12*Wa**2+6*Wd**2)+12*u2**2*WX**2+c6+c8); cc = hi(cP+cperp)
    # block J (Hilbert-Schmidt)
    X = lambda k, k2, *a, **w: hi(pre*D.X(J[k], H[k2], *a, **w))
    Gp, Ga, GX, GL = X('p2', 'p4'), X('a2', 'a4'), X('X2', 'X4'), X('L2', 'L4')
    Gd = X('L2', 'L4', J['L2'], H['L4']); Gc = X('c2', 'c4', exact=False)
    jE4 = u**8*(24*Gp+12*Ga+6*Gd)+12*u2**4*GX; jE6 = shell('shells.json', b, 'N', 6, 2)*G; jE8 = (shell('shells.json', b, 'N', 8, 2)+shell('shells.json', b, 'N', 10, 2))*G
    tN, tC1, tC2, tC3 = [tail(b, 3, 12, 2, e)*G for e in ((0,0,0), (1,0,0), (1,1,0), (1,1,1))]
    j2 = hi(jE4+jE6+jE8+tN); j = hi(j2.sqrt())
    if not j < zl: raise ValueError('block J too large')
    qJ = hi(((4*u**8*W0p**2*YY).sqrt()+(j*cperp).sqrt())**2)
    assert cc/zl**2+2*qJ/zl**3+3*cc*j2/(zl**2*(zl-j)**2) < 1                  # the bound below increases with the vacuum entry
    assert cc/(zl-j)**2 < 1                  # the second bound, a + cc/(a-j), increases too (referee1, item 8)
    lam = hi(zu+cc/zu+qJ/zu**2+cc*j2/(zu**2*(zu-j)))
    lam = min(lam, hi(zu+cc/(zu-j)), key=lambda x: float(x.mid()))
    A0 = hi(lam**4+(cc+j2)**2)
    # charged sectors, traces of T^2
    sh = lambda cl, E: shell('shells.json', b, cl, E, 2)*G
    eps4 = 8*Win**2+8*XC**2
    t1 = hi(u**4*(4*Wss**2+8*Wa**2+4*Wd**2)+8*u**2*(u**4*eps4+u**6*(GL-zl**2))+16*u**8*GL+(sh('C1', 6)+sh('C1', 8)+sh('C1', 10))/3+tC1)
    t2 = hi(8*u**8*(GL+(4*Gc+8*G)/3+Gd)+(sh('C2', 6)+sh('C2', 8)+sh('C2', 10))/3+tC2); t3 = hi(sh('C3', 6)+sh('C3', 8)+sh('C3', 10)+tC3)
    Z1 = hi(A0+3*t1**2+3*t2**2+t3**2)
    a = lo(8*u**4*(1+4*u**4+64*u**6)**2); a1 = lo(4*u**8); assert Z1 < 2 and Z1 > 2*a+a1+1
    Z2 = hi((Z1-2*a-a1)**2+2*a**2+a1**2)
    a = lo(16*u**4*(1+128*u**6)**2); a1 = lo(8*u**8); assert Z2 < 2 and Z2 > a+2*a1+1
    Z3 = hi((Z2-a-2*a1)**2+a**2+2*a1**2)
    if detail:
        f = lambda x: float(x.mid())
        print(' 3D: Z3 in [%.6f, %.6f], <chi/2> <= %.5f (u = %.5f), W_a %.4f W_d %.4f chi2 %.4f YY %.3f' % (f(zl), f(zu), f(mean), f(u), f(Wa), f(Wd), f(WX), f(YY)))
        print(' E = 6: bent %.4f Petrie %.4f pair %.4f joined %.4f fused %.4f (2u^2 = %.4f), s1 = %.3f' % (f(Wb), f(Wp), f(XC), f(WD), f(WE), f(2*u*u), f(s1)))
        print(' G = %.3f; c: plaq %.2e, E4 rest %.2e, E6 %.2e, E>=8 %.2e; J^2: E4 %.1e E6 %.1e E8 %.1e rest %.1e; qJ %.1e' % (f(G), f(cP), f(cperp-c6-c8), f(c6), f(c8), f(jE4), f(jE6), f(jE8), f(tN), f(qJ)))
        print(' lambda0(2^3) <= %.6f; charged %.2e %.2e %.2e; log Z1 = %.5f, log Z2 = %.5f, log Z(2,4,4,4) <= %.6f' % (f(lam), f(t1), f(t2), f(t3), f(Z1.log()), f(Z2.log()), f(Z3.log())))
    return hi(Z3.log())
def low_4444(b):
    """lower bound of log Z(4,4,4,4) (normalised)"""
    u = U(b)[0][1]
    return lo(4*(4*(1+64*u**6).log()+(1+768*u**6).log()))
def cover(b_end, thr, first='0.2'):
    """cells [b1,b2]: P(2;b) <= 2 up(b2) - low(b1) <= thr, because the normalised Z of every box is nondecreasing in b"""
    from fractions import Fraction as F
    D = 10000; q = lambda k: A(k)/D; end = round(F(b_end)*D); cur = 0; nx = round(F(first)*D); out = []
    while cur < end:
        while True:
            try: p = hi(2*up_24444(q(nx))-(low_4444(q(cur)) if cur else 0)); ok = p < A(thr)
            except (ValueError, AssertionError): ok = False
            if ok: break
            step = (nx-cur)*3//4
            if step < 1: raise SystemExit('cover fails at %d/10000' % cur)
            nx = cur+step
        out.append((cur, nx, p)); step = max(1, (nx-cur)*5//4); cur, nx = nx, min(end, nx+step)
    return out
if __name__ == '__main__':
    if sys.argv[1] == 'cover':
        c = cover(sys.argv[2], sys.argv[3])
        for x, y, p in c: print('[%.4f, %.4f] P <= %s' % (x/1e4, y/1e4, p.str(5, radius=False)))
        m = max(c, key=lambda t: float(t[2].upper()))
        print('RESULT cover: %d cells, every b in (0, %s], P(2;b) <= %s < %s' % (len(c), sys.argv[2], m[2].str(6, radius=False), sys.argv[3]))
    else:
        for s in sys.argv[1:]:
            b = A(s); up = up_24444(b, True); lw = low_4444(b)
            print('b =', s, ' 2 log Z(2,4,4,4) <=', (2*up).str(8, radius=False), ' log Z(4^4) >=', lw.str(8, radius=False), ' P(2;b) <=', hi(2*up-lw).str(6, radius=False), flush=True)
