# Certified upper bound for P(2;b) = 2 log Z(2,4,4,4) - log Z(4,4,4,4), 4D SU(2) Wilson, b = 4/g^2. Ball arithmetic.
# Notation and proofs: SEEDS.md. Weights are normalised: w(g) = exp((b/2) chi_1(g))/c0(b) = sum (n+1) u_n chi_n(g).
import json, sys, itertools, os
from flint import arb, ctx
ctx.prec = 128
NM = 40; EPS = arb(0, 1e-15)          # EPS covers every tail n > NM (checked in tails())
A = arb
def hi(x): return arb(x.upper())
def lo(x): return arb(x.lower())
_c = {}
def U(b):
    k = str(b)
    if k not in _c:
        I = [b.bessel_i(n) for n in range(NM+4)]
        _c[k] = ([I[n+1]/I[1] for n in range(NM+2)], 2*I[1]/b)
    return _c[k]
def adjpow(n, m, k):                   # (Adj^k)_{nm} on the half line = int chi_n chi_m chi_1^k
    v = {n: 1}
    for _ in range(k):
        w = {}
        for j, c in v.items():
            for t in (j-1, j+1):
                if t >= 0: w[t] = w.get(t, 0)+c
        v = w
    return v.get(m, 0)
def two_d(b):
    """integrals over the 2 x 2 torus (4 plaquettes) of the normalised weight times loops"""
    q, _ = U(b); R = range(NM)
    a1 = [(n*q[n-1] if n else 0)+(n+2)*q[n+1] for n in range(NM+1)]
    a2 = [(a1[n-1] if n else 0)+a1[n+1] for n in R]
    r = {}
    r['1'] = sum(q[n]**4 for n in R)
    r['p'] = sum(q[n]**3*a1[n]/(n+1) for n in R)
    r['pp'] = sum(q[n]**3*a2[n]/(n+1) for n in R)
    r['LL'] = sum(q[n]**4*adjpow(n,n,2) for n in R)              # L^2, same loop
    r['L4'] = sum(q[n]**4*adjpow(n,n,4) for n in R)
    r['La'] = sum(q[n]**2*q[m]**2 for n in R for m in (n-1,n+1) if m >= 0)      # two adjacent loops
    r['LLaa'] = sum(q[n]**2*q[m]**2*adjpow(n,m,2)**2 for n in R for m in (n-2,n,n+2) if m >= 0)
    r['X'] = sum(q[n]**4 for n in range(1,NM))                   # chi_2(L)
    r['XX'] = sum(q[n]**4*(1+(n>=1)+(n>=2)) for n in R)
    r['cross'] = sum(q[n]**4*(n+1)**2 for n in R)                # L_x^2 L_y^2, upper bound
    return {k: v+EPS for k, v in r.items()}
def pmul(p, r, D):
    s = [A(0)]*(D+1)
    for i, x in enumerate(p):
        for j, y in enumerate(r):
            if i+j <= D: s[i+j] += x*y
    return s
def tail(b, dim, E0, neutral=None):
    """Sum over label sets with total E >= E0 of prod u_n^2 * (sup bound). dim = 2: 2^2 torus, dim = 3: 2^3 torus."""
    q, _ = U(b); legs = 2*dim; nl = dim*2**dim
    f = []
    for n in range(NM):
        v = {0: 1}
        for _ in range(legs):
            w = {}
            for j, c in v.items():
                for t in range(abs(j-n), j+n+1, 2): w[t] = w.get(t, 0)+c
            v = w
            if n > 12: break
        m = v.get(0, 0) if n <= 12 else (n+1)**(legs-2)           # crude for large n: dim Inv <= (n+1)^(legs-2)
        f.append((n+1)*(A(m)**(A(2)/legs))*q[n]**2)
    ev = [f[n] if n % 2 == 0 else A(0) for n in range(NM)]; od = [f[n] if n % 2 else A(0) for n in range(NM)]
    V = list(itertools.product((0, 1), repeat=dim)); hist = {}
    for sg in itertools.product((1, -1), repeat=len(V)):
        S = dict(zip(V, sg))
        for tw in itertools.product((1, -1), repeat=dim if neutral else 0):
            k = 0
            for v in V:
                for m in range(dim):
                    w = list(v); w[m] ^= 1; s = S[v]*S[tuple(w)]
                    if neutral and v[m] == 0: s *= tw[m]
                    k += s < 0
            hist[k] = hist.get(k, 0)+1
    norm = sum(hist.values()); fe = sum(ev)+EPS; fo = sum(od)+EPS; tot = A(0); low = [A(0)]*E0
    P = [ev[i]+od[i] for i in range(E0)]; Mi = [ev[i]-od[i] for i in range(E0)]
    pp = [[A(1)]+[A(0)]*(E0-1)]; mm = [[A(1)]+[A(0)]*(E0-1)]
    for _ in range(nl): pp.append(pmul(pp[-1], P, E0-1)); mm.append(pmul(mm[-1], Mi, E0-1))
    for k, c in hist.items():
        tot += c*(fe+fo)**(nl-k)*(fe-fo)**k
        low = [x+c*y for x, y in zip(low, pmul(pp[nl-k], mm[k], E0-1))]
    return hi((tot-sum(low))/norm)
class ThreeD:
    """the 2^3 torus in 3D, read on 2 x 2 slices at coupling b: upper and lower bounds"""
    def __init__(s, b):
        q, c = U(b); q2, c2 = U(2*b); s.b = b; s.u = q[1]; s.u2 = q[2]; s.r = c2/c**2
        s.I = two_d(b); r4 = s.r**4; s.G = {k: r4*v for k, v in two_d(2*b).items()}   # int V^2 (...)
        I, G, u, u2 = s.I, s.G, s.u, s.u2
        m4 = 4*I['p']**2+2*I['La']**2+4*I['X']**2
        first = u**4*(4*I['p']**2+2*I['La']**2)+u2**2*4*I['X']**2
        s.low = I['1']**2+2*first+u**4*(4*I['LL']**2+4*I['La']**2)
        s.t2 = tail(b, 2, 6)
        cross = (4*G['cross']+16*G['1']-8*G['LL'])/3
        S = (u**4*(4*I['LL']**2+4*I['La']**2)+8*u**6*(G['LL']-I['LL']**2-I['La']**2)
             + u**8*(4*G['pp']+12*G['LL']+2*G['LLaa']+4*cross)+4*u2**4*G['XX']+s.t2*G['1'])
        s.up = hi(I['1']**2+2*first+2*u**6*(G['1']-I['1']**2-m4)+S)
        s.low = lo(s.low)
        s.R1 = s.up-I['1']**2
        s.sig = 16*u**4+u**8*(16*4+2*16+4*16)+36*u2**4+s.t2
    def X(s, a, aa, b0, bb, charged=False):
        """upper bound of the 3D integral of A (layer 0) times B (layer 1); a, b0 = 2D means, aa, bb = keys of A^2, B^2; bb None: B = 1"""
        def R(m, k): return 2*s.u**(2 if charged else 4)*(s.G[k]-m*m)+s.sig*s.G[k]
        ra = R(a, aa); rb = s.R1 if bb is None else R(b0, bb)
        return hi(a*b0+(ra*rb).sqrt())
def up_24444(b, detail=False, shells='shells.json'):
    """upper bound of log Z(2,4,4,4) (normalised)"""
    q, c = U(b); u, u2 = q[1], q[2]; T = ThreeD(b); D = ThreeD(2*b); I = T.I; J = D.I
    zu, zl = T.up, T.low; pre = (U(2*b)[1]/c**2)**24
    h = A(1)/256; Th = ThreeD(b+h)
    mean = ((Th.up.log()+24*U(b+h)[1].log())-(zl.log()+24*c.log()))/(24*h)      # >= < chi/2 >, by convexity
    W0p = hi(2*mean*zu)
    Wadj = T.X(I['La'], 'LLaa', I['1'], None); Wdia = T.X(A(0), 'LL', A(0), 'LL', True); WX = T.X(I['X'], 'XX', I['1'], None)
    Wss = zu+WX
    G = pre*D.up
    # squares under W^2: only upper bounds of <A^2>_{2b}; sup norms where the fourth power is not tabulated
    def X2(a, a4, b0=None, b4=None):                                             # a = 2D mean of A^2, a4 = sup of A^4
        ra = 2*D.u**4*(a4*D.G['1']-a*a)+D.sig*a4*D.G['1']
        if b0 is None: b0 = J['1']; rb = D.R1
        else: rb = 2*D.u**4*(b4*D.G['1']-b0*b0)+D.sig*b4*D.G['1']
        return hi(pre*(a*b0+(ra*rb).sqrt()))
    GLL = hi(pre*D.X(J['LL'], 'L4', J['1'], None)); Gp = X2(J['pp'], 16); GX = X2(J['XX'], 81)
    Gad = X2(J['LLaa'], 256); Gdi = hi(pre*D.X(J['LL'], 'L4', J['LL'], 'L4'))
    c4 = 24*u**4*W0p**2+u**4*(12*Wadj**2+6*Wdia**2)+12*u2**2*WX**2
    m4low = 24*(2*u*zl)**2
    c6 = u**6*(G-zl**2-m4low)
    cc = hi(c4+c6)
    tab = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), shells)))
    def shell(cls, E):
        s = A(0)
        for k, e, lab, mu, su in tab:
            if k == cls and e == E:
                t = A(su)
                for n, m in lab: t *= q[n]**(2*m)
                s += t
        return s*G
    tN = tail(b, 3, 10, True)*G; tA = tail(b, 3, 10)*G
    j2 = hi(u**8*(24*Gp+12*Gad+6*Gdi)+12*u2**4*GX+shell('N', 6)+shell('N', 8)+tN)
    lam = hi(zu+cc/(zu-j2.sqrt()))
    if not j2.sqrt() < zl: raise ValueError('J too large')
    A0 = hi(lam**4+(cc+j2)**2)
    t1 = hi(u**4*(4*Wss**2+8*Wadj**2+4*Wdia**2)+8*u**6*(GLL-zl**2)+16*u**8*GLL+(shell('C1',6)+shell('C1',8))/3+tA)
    t2 = hi(shell('C2',4)/3+(shell('C2',6)+shell('C2',8))/3+tA); t3 = hi(shell('C3',6)+shell('C3',8)+tA)
    Z1 = hi(A0+3*t1**2+3*t2**2+t3**2)
    a = lo(8*u**4*(1+4*u**4+64*u**6)**2); a1 = lo(4*u**8)
    Z2 = hi((Z1-2*a-a1)**2+2*a**2+a1**2)
    a = lo(16*u**4*(1+128*u**6)**2); a1 = lo(8*u**8)
    Z3 = hi((Z2-a-2*a1)**2+a**2+2*a1**2)
    if detail:
        f = lambda x: float(x.mid())
        print(' 3D: Z3 in [%.6f, %.6f], <chi/2> <= %.5f (u = %.5f), W_adj %.4f W_diag %.4f chi2(L) %.4f' % (f(zl), f(zu), f(mean), f(u), f(Wadj), f(Wdia), f(WX)))
        print(' G = %.3f, E=4 part %.3e, tail part %.3e, |J| <= %.4f (E4 %.1e, E6 %.1e, E8 %.1e, rest %.1e)' % (f(G), f(c4), f(c6), f(j2.sqrt()), f(u**8*(24*Gp+12*Gad+6*Gdi)), f(shell('N',6)), f(shell('N',8)), f(tN)))
        print(' charged traces %.2e %.2e %.2e;  log Z1 = %.5f, log Z2 = %.5f, log Z(2,4,4,4) <= %.6f' % (f(t1), f(t2), f(t3), f(Z1.log()), f(Z2.log()), f(Z3.log())))
    return hi(Z3.log())
def low_4444(b):
    """lower bound of log Z(4,4,4,4) (normalised), Rayleigh"""
    u = U(b)[0][1]
    return lo(4*(4*(1+64*u**6).log()+(1+768*u**6).log()))
if __name__ == '__main__':
    for s in sys.argv[1:]:
        b = A(s); up = up_24444(b, True); lw = low_4444(b)
        print('b =', s, ' 2 log Z(2,4,4,4) <=', (2*up).str(8, radius=False), ' log Z(4^4) >=', lw.str(8, radius=False), ' P(2;b) <=', hi(2*up-lw).str(6, radius=False), flush=True)
