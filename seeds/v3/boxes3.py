# (1) low(b): lower bound of log Z(4^4) by open blocks with shifted trial couplings (SEEDS3, section 5).  No tables needed.
# (2) corr: what the two doublings lose, from below: Tr T^4 = (Tr T^2)^2 - 2 e_2(T^2), e_2(T^2) >= sum over pairs S of states det(M_SS)^2 (interlacing, Cauchy-Binet).
#     Slices (4,2,2) and (4,4,2), read as rings of 2 or 4 layers 2 x 2 or 4 x 2 with closed states.   usage (through guard.sh): boxes3.py b dir layer_program ; boxes3.py z442 dir layer_program b... ; boxes3.py low b...
import sys, os, json, itertools, subprocess
import numpy as np
from flint import arb, arb_mat, ctx
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'v2')); _a = sys.argv; sys.argv = ['x']; import cert2; sys.argv = _a
ctx.prec = 128; A = arb; hi, lo, fl, U, EPS, NM = cert2.hi, cert2.lo, cert2.fl, cert2.U, cert2.EPS, cert2.NM
up1 = lambda q: [((n*q[n-1] if n else 0)+(n+2)*q[n+1])/(n+1) for n in range(len(q)-1)]
def ring(bs, b1, b2):
    """Z(4 x I x I), exact: square with coupling bs, the four side plaquettes with b1, b1, b2, b2"""
    q, p, r = U(bs)[0], U(b1)[0], U(b2)[0]; N = 14; M = arb_mat(N, N, [p[i]*r[i]*p[j]*r[j]*sum((k+1)*q[k] for k in range(abs(i-j), i+j+1, 2)) for i in range(N) for j in range(N)]); M = M*M; return hi((M*M).trace()+EPS)
def layer(b2, b3):
    """upper bound of Z(I x 4 x 4): planes with the short side at coupling b2, the plane (4,4) at b3 >= b2 (same steps as cert2.cubes; the block bounds are taken at b3)"""
    q, c = U(b3); u = q[1]; rho = U(2*b3)[1]/c**2; q2 = U(2*b3)[0]; f1 = up1(q); w2 = up1(up1(q2))[0]*rho; h = cert2.cyc('r4')[1]; cc = hi(ring(b2, b2, b3)-1)
    j = hi(u**8*(4*rho**3*w2+2*rho**4)+h[6]*u**12*4*rho**4+cert2.tail(b3, 'r4', 8, legs=3)*rho**4); jj = hi(j.sqrt()); wcc = 2*f1[1]
    q1 = hi(((u**8*4*u**2*(4*wcc+12*4*u**2)).sqrt()+(jj*cert2.pos(cc-16*U(b2)[0][1]**4*u**2)).sqrt())**2); l = hi(1+cc+q1+cc*j/(1-jj)); return hi(l**4+(j+cc**2)**2)
def torus(b, z442=None):
    """upper bound of Z(4^3); z442 >= Z(4,4,2) at a coupling >= b: then the square norm of the block off the vacuum is Z(4,4,2) - a^2 - 2|c|^2, without a tail"""
    q, c = U(b); u = q[1]; rho = U(2*b)[1]/c**2; q2 = U(2*b)[0]; n = range(NM); f2 = up1(up1(q2)); a = sum(q[k]**16 for k in n)+EPS; G = rho**16*(sum(q2[k]**16 for k in n)+EPS); fp = up1(q); fpp = up1(fp)
    V0p = sum(q[k]**15*fp[k] for k in n)+EPS; Vpp = sum(q[k]**15*fpp[k] for k in n)+EPS; Vpq = sum(q[k]**14*fp[k]**2 for k in n)+EPS; lay = layer(b, b); cc = hi(lay-a**2); cr = cert2.pos(cc-16*u**4*V0p**2); h = cert2.cyc('t4')[1]
    j = hi(u**8*rho**16*(16*(sum(q2[k]**15*f2[k] for k in n)+EPS)+8*(sum(q2[k]**16*(1+(k > 0)) for k in n)+EPS))+h[6]*u**12*4*G+cert2.tail(b, 't4', 8, legs=4)*G)
    if z442 is not None: j = cert2.mn(j, z442-a**2-32*u**4*V0p**2)
    jj = hi(j.sqrt()); qj = hi(((u**8*V0p**2*(16*Vpp+240*Vpq)).sqrt()+(jj*cr).sqrt())**2); l = hi(a+cc/a+qj/a**2+cc*j/(a**2*(a-jj))); return hi(l**4+(j+cc**2/a**2)**2)
def low(b, x=None, z442=None):
    """log Z(4^4) >= 256 L(I^4; b+2d) - 256 L(I^3; b+3d) - 64 L(I^2 x 4) - 16 L(I x 4^2) - 4 L(4^3; b+2d), L = log of the unnormalised Z; d = x u^5"""
    b = A(b); u = U(b)[0][1]
    if x is None: return max((low(b, y, z442) for y in (0, 3, 4, 5)), key=lambda t: float(t.lower()))
    d = A(x)*u**5; b2, b3 = b+2*d, b+3*d
    if z442 is not None: z442 = z442(b2)
    lc = lambda t: U(t)[1].log(); q = U(b2)[0]; u1, v = q[1], q[2]; n = range(NM)
    sph = lambda a1, a2, mat: sum(cf*(i+1)*(j+1)*q[i]**a1*q[j]**a2 for (i, j), cf in mat.items() if i < NM and j < NM)+EPS
    I3 = lambda p: sum((k+1)**2*p[k]**6 for k in n)+EPS; opp = sum(q[k]**4*sum((m+1)*q[m] for m in (k-1, k+1) if m >= 0)**2 for k in n)+EPS; N1, N2 = cert2.N1, cert2.N2
    I4 = lo(I3(q)**2+6*u1**4*sph(5, 1, N1)**2+12*u1**6*sph(4, 2, N1)**2+4*u1**6*sph(3, 3, N1)**2+6*v**4*sph(5, 1, N2)**2+3*u1**8*opp**2+6*u1**8*sph(3, 3, N1)**2)
    r = 256*(I4.log()+24*lc(b2))-256*(I3(U(b3)[0]).log()+6*lc(b3))-64*(ring(b2, b3, b3).log()+4*lc(b2)+16*lc(b3))-16*(layer(b2, b3).log()+32*lc(b2)+32*lc(b3))-4*(torus(b2, z442).log()+192*lc(b2))-1536*lc(b)
    return lo(r)
def cycles(LX, LY):
    """weight enumerator of the even subgraphs of the LX x LY torus"""
    L = [(x+LX*y, (x+1) % LX+LX*y) for y in range(LY) for x in range(LX)]+[(x+LX*y, x+LX*((y+1) % LY)) for y in range(LY) for x in range(LX)]; st = {0: {0: 1}}
    for a, b in L:                                                       # st: set of odd vertices -> {number of links: number of subgraphs}
        t = {}
        for v, p in st.items():
            for k, c in p.items():
                for w, d in ((v, 0), (v ^ (1 << a) ^ (1 << b), 1)): q = t.setdefault(w, {}); q[k+d] = q.get(k+d, 0)+c
        st = t
    return len(L), st[0]
def suptail(b, LX, LY, E0):
    """sum over label sets with E >= E0 of prod (n+1) u_n prod_v dim Inv_v, an upper bound for the sum of K sup rho (cert2.tail for this graph, first power)"""
    q = U(b)[0]; nl, hist = cycles(LX, LY); f = [(n+1)*A(cert2.dimv(n, 4) if n <= 12 else (n+1)**2).sqrt()*q[n] for n in range(NM)]; ev, od = sum(f[0::2])+EPS, sum(f[1::2])+EPS; tot = A(0); one = [A(1)]+[A(0)]*(E0-1); pe, po = [one], [one]
    e0 = [f[i] if i % 2 == 0 else A(0) for i in range(E0)]; o0 = [f[i] if i % 2 else A(0) for i in range(E0)]
    for _ in range(nl): pe.append(cert2.pmul(pe[-1], e0, E0-1)); po.append(cert2.pmul(po[-1], o0, E0-1))
    for w, c in hist.items(): tot += c*hi(ev**(nl-w)*od**w-(sum(cert2.pmul(pe[nl-w], po[w], E0-1)) if w < E0 else 0))
    return hi(tot)
class Ring:
    """closed layer tables LX x LY up to E = ET: matrices X[a,b] = K^(1/2) <a phi_I|V|b phi_I'> K^(1/2) on the states with E <= EM; a, b = functions with E <= ET - EM together"""
    def __init__(s, LX, LY, ET, b, exe, tmp, NMx):
        z = [0]*(LX*LY); f = os.path.join(tmp, 'ring.bin'); s.LX, s.LY, s.ET, s.b = LX, LY, ET, A(b)
        def g(*a):
            r = subprocess.run([exe]+[str(x) for x in a], capture_output=True, text=True)
            if r.returncode: raise SystemExit(r.stderr.strip())
            print('  '+r.stdout.strip(), flush=True); d = open(f, 'rb').read(); os.remove(f); return d
        d = g('V', LX, LY, *z, ET, ET, NMx, b, f); n, NL = (int(x) for x in np.frombuffer(d, '<i4', 2, 0)); s.lab = np.frombuffer(d, 'u1', n*NL, 16).reshape(n, NL).astype(int); s.n = n; s.V = np.frombuffer(d, '<f8', 8*n*n, 2*(16+n*NL)).reshape(8, n, n); s.E = s.lab.sum(1)
        d = g('F', LX, LY, *z, *z, *z, ET, 4, ET, f); o = 0
        for _ in range(3): k, NL = (int(x) for x in np.frombuffer(d, '<i4', 2, o)); o += 16+k*NL
        c = int(np.frombuffer(d, '<i8', 1, o)[0]); r = np.frombuffer(d, np.dtype([('i', '<i4', 4), ('v', '<f8')]), c, o+8); s.F = [r['i'][:, j].copy() for j in range(3)]+[r['v'].copy()]
        q, c0 = U(s.b); s.un = np.array([float(q[k].mid()) for k in range(12)]); s.K = np.prod(s.un[s.lab], axis=1); s.u = float(q[1].upper()); nf = LX*LY; s.pre = float(((U(2*s.b)[1]/c0**2)**nf).upper())
        eta = lambda x: sum((k+1)**2*U(x)[0][k] for k in range(NMx+1, 34)); wm = lambda x: (-x).exp()/U(x)[1]; s.nc = float((nf*eta(s.b)/wm(s.b)).upper()); nc2 = float((nf*eta(2*s.b)/wm(2*s.b)).upper()); assert nc2 < .3, nc2
        s.T = [s.pre*(1+2*nc2)*(float(s.K @ np.diag(s.V[6+t]))+max(s.V[6][0, 0], s.V[7][0, 0])*float(suptail(s.b, LX, LY, ET+2).upper())) for t in (0, 1)]       # >= sum over all I' of K_I' int V^2 phi_I'^2
        X = lambda x, y: x % LX+LX*(y % LY); Y = lambda x, y: nf+X(x, y); s.find = {tuple(l): i for i, l in reversed(list(enumerate(s.lab)))}; lb = lambda *l: tuple(np.bincount(l, minlength=2*nf)); st = [lb(*[Y(x, y) for y in range(LY)]) for x in range(LX)]
        s.plaq = [s.find[lb(X(x, y), Y(x+1, y), X(x, y+1), Y(x, y))] for y in range(LY) for x in range(LX)]; s.str = [s.find[l] for l in st]; s.two = [s.find[tuple(2*v for v in l)] for l in st]; s.memo = {}; s.fy = s.lab[:, nf:nf+LX].sum(1) % 2; s.fx = s.lab[:, :nf:LX].sum(1) % 2
    def X(s, tw, EM, a=(), b=()):
        k = (tw, EM, a, b)
        if k not in s.memo:
            m = int((s.E <= EM).sum())
            def side(fs):
                M = np.eye(s.n)[:, :m]
                for i in fs: A_, B_, D_, v = s.F; q = B_ == i; Q = np.zeros((s.n, s.n)); Q[D_[q], A_[q]] = v[q]; M = Q @ M
                assert EM+sum(s.E[i] for i in fs) <= s.ET; return M
            h = np.sqrt(s.K[:m]); s.memo[k] = h[:, None]*(side(a).T @ s.V[tw] @ side(b))*h[None, :]
        return s.memo[k]
    def h(s, tw, EM, sup=1.): return (s.u**(EM+2)*sup*sup*s.T[tw])**.5            # >= |Q X[A]|_HS, Q = projection on E > EM, sup >= sup |A|
    def tr(s, tw, EM, ops, sg=None):
        """trace around a ring of layers, ops = list of (a, b, sup of the function), sg = centre signs on one bond; returns (value, error): telescoping sum over the first bond in Q"""
        M = [s.X(tw, EM, a, b) for a, b, _ in ops]; P = M[0] if sg is None else sg[:len(M[0]), None]*M[0]
        for x in M[1:]: P = P @ x
        nt = (float((s.X(tw, EM)**2).sum())+2*s.h(tw, EM)**2)**.5; H = [s.h(tw, EM, x[2]) for x in ops]; n = len(ops); t = float(np.trace(P))
        e = sum(H[i]*H[(i+1) % n]*float(np.prod([ops[j][2]*nt for j in range(n) if j not in (i, (i+1) % n)])) for i in range(n)); return t, e+1e-9+2*s.nc*float(np.prod([max(1., x[2]) for x in ops]))*1.1
def z442_table(d):
    """function b -> upper bound of Z(4,4,2) from the files z442_<b>.json (Z is nondecreasing in b: the next larger coupling is used)"""
    t = sorted((float(j['b']), j['b'], j['up']) for j in (json.load(open(os.path.join(d, f))) for f in os.listdir(d) if f.startswith('z442_')))
    def f(b):
        for x, s, up in t:
            if A(s) >= b: return A(up)
        return None
    return f
def z442(b, tmp, exe, ET=6):
    T = Ring(4, 2, ET, b, exe, tmp, 7 if ET == 6 else 6); t, e = T.tr(0, ET, [((), (), 1.)]*4); json.dump(dict(b=b, val=t, err=e, up=(t+e)*(1+1e-9)), open(os.path.join(tmp, 'z442_%s.json' % b), 'w')); return T, t, e
def e2sum(R, tw, L, EM, u, u2, posi):
    """strings along the short direction (R.LX positions in each of the L layers): single strings of the charged sector and neutral states with E = 4 made of them; lower bound of their part of 2 e_2.
    posi: use int W s^2 >= int W for these states (static charges; valid without twist)"""
    O = ((), (), 1.); a, ea = R.tr(tw, EM, [O]*L); al = a-ea; res = 0.; memo = {}
    def cor(k):
        ops = [O]*L
        if k[0] == 0: ops[0] = ((R.str[k[1]],), (R.str[k[2]],), 4.)
        else: ops[0] = ((), (R.str[k[1]],), 2.); ops[k[0]] = ((), (R.str[k[2]],), 2.)
        return R.tr(tw, EM, ops)
    d, ed = cor((0, 0, 0)); dl = max(al, d-ed) if posi else d-ed
    for i, j in itertools.combinations([(t, x) for t in range(L) for x in range(R.LX)], 2):
        k = (j[0]-i[0], i[1], j[1])
        if k not in memo:
            c, ec = cor(k); c = abs(c)+ec; ss = al
            if not posi:
                ops = [O]*L
                if k[0] == 0: ops[0] = ((R.str[k[1]], R.str[k[2]]), (R.str[k[1]], R.str[k[2]]), 16.)
                else: ops[0] = ((R.str[k[1]],), (R.str[k[1]],), 4.); ops[k[0]] = ((R.str[k[2]],), (R.str[k[2]],), 4.)
                v, e = R.tr(tw, EM, ops); ss = v-e
            memo[k] = (2*u**8*max(dl*dl-c*c, 0)**2, 2*u**8*max(al*ss-c*c, 0)**2)
        res += sum(memo[k])
    EM = min(EM, R.ET-4); ops = [O]*L; ops[0] = ((), (R.two[0],), 3.); c, ec = R.tr(tw, EM, ops); c = abs(c)+ec; ss = al
    if not posi: ops[0] = ((R.two[0],), (R.two[0],), 9.); v, e = R.tr(tw, EM, ops); ss = v-e
    return res+L*R.LX*2*u2**4*max(al*ss-c*c, 0)**2
def plaq(R, tw, L, EM, u, sg=None):
    """2 det^2 for one plaquette of a layer against the vacuum (smallest over the plaquettes)"""
    O = ((), (), 1.); EM = min(EM, R.ET-4); a, ea = R.tr(tw, EM, [O]*L, sg); best = 1e9
    for p in R.plaq: ops = [O]*L; ops[0] = ((), (p,), 2.); c, ec = R.tr(tw, EM, ops, sg); ops[0] = ((p,), (p,), 4.); v, e = R.tr(tw, EM, ops, sg); best = min(best, max((a-ea)*(v-e)-(abs(c)+ec)**2, 0))
    return 2*u**8*best**2
def corr(b, tmp, exe):
    """lower bounds R1(m_yz = 0, 1), R2: Z(4,4,2,2;m) <= average of squares - R1(m), Z(4,4,4,2) <= average of squares - R2"""
    q = U(A(b))[0]; u, u2 = float(q[1].lower())*(1-1e-15), float(q[2].lower())*(1-1e-15); S = Ring(2, 2, 8, b, exe, tmp, 9); T = z442(b, tmp, exe, 8)[0]; R1 = []; info = []
    for tw in (0, 1):                                                    # slice (4,2,2), directions (t,y,z), twist in (y,z): strings along y and z; plaquettes (y,z); plaquettes (t,y), (t,z) from two layers (t,y), twist = sign on one bond
        r, p, w = 2*e2sum(S, tw, 4, 4, u, u2, False), 16*plaq(S, tw, 4, 4, u), 32*plaq(T, 0, 2, 4, u, 1.-2*T.fy if tw else None); R1.append(r+p+w); info.append((r, p, w))
    r, p = e2sum(T, 0, 4, 6, u, u2, True), 64*plaq(T, 0, 4, 4, u); info.append((r, p)); f = 1-1e-9; return [R1[0]*f, R1[1]*f], (r+p)*f, info      # slice (4,4,2): strings along z, plaquettes (t,z), (x,z)
if __name__ == '__main__':
    if sys.argv[1] == 'low':
        for b in sys.argv[2:]:
            o = fl(cert2.cubes(A(b))); u = fl(U(A(b))[0][1]); print('b %s: old %.6f, shifted %s, series 4096u^6+36864u^10 = %.6f' % (b, o, ' '.join('%g:%.6f' % (x, fl(low(b, x))) for x in (0, 1, 2, 3, 4, 5, 6)), 4096*u**6+36864*u**10))
        sys.exit()
    if sys.argv[1] == 'z442':
        for b in sys.argv[4:]: os.makedirs(sys.argv[2], exist_ok=True); _, t, e = z442(b, sys.argv[2], sys.argv[3]); u = float(U(A(b))[0][1].mid()); print('b %s: Z(4,4,2) = %.6f +- %.1e, series exp(128 u^6) = %.6f' % (b, t, e, np.exp(128*u**6)))
        sys.exit()
    b, tmp, exe = sys.argv[1:4]; os.makedirs(tmp, exist_ok=True); r1, r2, info = corr(b, tmp, exe); u = float(U(A(b))[0][1].mid()); json.dump(dict(b=b, R1=r1, R2=r2), open(os.path.join(tmp, 'corr_%s.json' % b), 'w'))
    print('b %s: doubling corrections R1 = %.4g, %.4g, R2 = %.4g ; in units u^8: %.0f %.0f %.0f ; parts/u^8 %s' % (b, *r1, r2, *(x/u**8 for x in (*r1, r2)), [tuple(round(y/u**8) for y in x) for x in info]))
