# (1) low(b): lower bound of log Z(4^4) by open blocks with shifted trial couplings (SEEDS3, section 5).  No tables needed.
# (2) corr: what the two doublings lose, from below: Tr T^4 = (Tr T^2)^2 - 2 e_2(T^2), e_2(T^2) >= sum over pairs S of states det(M_SS)^2 (interlacing, Cauchy-Binet).
#     Slices (4,2,2) and (4,4,2), read as rings of 2 or 4 layers 2 x 2 or 4 x 2 with closed states.   usage: boxes3.py b dir layer_program ; boxes3.py low b...
import sys, os, json, itertools, subprocess
import numpy as np
from flint import arb, arb_mat, ctx
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'v2')); _a = sys.argv; sys.argv = ['x']; import cert2; sys.argv = _a
ctx.prec = 128; A = arb; hi, lo, fl, U, EPS, NM = cert2.hi, cert2.lo, cert2.fl, cert2.U, cert2.EPS, cert2.NM
up1 = lambda q: [((n*q[n-1] if n else 0)+(n+2)*q[n+1])/(n+1) for n in range(len(q)-1)]
def ring(bs, b1, b2):
    """Z(4 x I x I), exact: square with coupling bs, the four side plaquettes with b1, b1, b2, b2"""
    q, p, r = U(bs)[0], U(b1)[0], U(b2)[0]; N = 14; M = arb_mat(N, N, [p[i]*r[i]*sum((k+1)*q[k] for k in range(abs(i-j), i+j+1, 2)) for i in range(N) for j in range(N)]); M = M*M; return hi((M*M).trace()+EPS)
def layer(b2, b3):
    """upper bound of Z(I x 4 x 4): planes with the short side at coupling b2, the plane (4,4) at b3 >= b2 (same steps as cert2.cubes; the block bounds are taken at b3)"""
    q, c = U(b3); u = q[1]; rho = U(2*b3)[1]/c**2; q2 = U(2*b3)[0]; f1 = up1(q); w2 = up1(up1(q2))[0]*rho; h = cert2.cyc('r4')[1]; cc = hi(ring(b2, b2, b3)-1)
    j = hi(u**8*(4*rho**3*w2+2*rho**4)+h[6]*u**12*4*rho**4+cert2.tail(b3, 'r4', 8, legs=3)*rho**4); jj = hi(j.sqrt()); wcc = 2*f1[1]
    q1 = hi(((u**8*4*u**2*(4*wcc+12*4*u**2)).sqrt()+(jj*cert2.pos(cc-16*U(b2)[0][1]**4*u**2)).sqrt())**2); l = hi(1+cc+q1+cc*j/(1-jj)); return hi(l**4+(j+cc**2)**2)
def torus(b):
    """upper bound of Z(4^3)"""
    q, c = U(b); u = q[1]; rho = U(2*b)[1]/c**2; q2 = U(2*b)[0]; n = range(NM); f2 = up1(up1(q2)); a = sum(q[k]**16 for k in n)+EPS; G = rho**16*(sum(q2[k]**16 for k in n)+EPS); fp = up1(q); fpp = up1(fp)
    V0p = sum(q[k]**15*fp[k] for k in n)+EPS; Vpp = sum(q[k]**15*fpp[k] for k in n)+EPS; Vpq = sum(q[k]**14*fp[k]**2 for k in n)+EPS; lay = layer(b, b); cc = hi(lay-a**2); cr = cert2.pos(cc-16*u**4*V0p**2); h = cert2.cyc('t4')[1]
    j = hi(u**8*rho**16*(16*(sum(q2[k]**15*f2[k] for k in n)+EPS)+8*(sum(q2[k]**16*(1+(k > 0)) for k in n)+EPS))+h[6]*u**12*4*G+cert2.tail(b, 't4', 8, legs=4)*G); jj = hi(j.sqrt())
    qj = hi(((u**8*V0p**2*(16*Vpp+240*Vpq)).sqrt()+(jj*cr).sqrt())**2); l = hi(a+cc/a+qj/a**2+cc*j/(a**2*(a-jj))); return hi(l**4+(j+cc**2/a**2)**2)
def low(b, x=None, detail=False):
    """log Z(4^4) >= 256 L(I^4; b+2d) - 256 L(I^3; b+3d) - 64 L(I^2 x 4) - 16 L(I x 4^2) - 4 L(4^3; b+2d), L = log of the unnormalised Z; d = x u^5"""
    b = A(b); u = U(b)[0][1]
    if x is None: return max((low(b, y) for y in (0, 2, 3, 4, 5, 6)), key=lambda t: float(t.lower()))
    d = A(x)*u**5; b2, b3 = b+2*d, b+3*d; lc = lambda t: U(t)[1].log(); q = U(b2)[0]; u1, v = q[1], q[2]; n = range(NM)
    sph = lambda a1, a2, mat: sum(cf*(i+1)*(j+1)*q[i]**a1*q[j]**a2 for (i, j), cf in mat.items() if i < NM and j < NM)+EPS
    I3 = lambda p: sum((k+1)**2*p[k]**6 for k in n)+EPS; opp = sum(q[k]**4*sum((m+1)*q[m] for m in (k-1, k+1) if m >= 0)**2 for k in n)+EPS; N1, N2 = cert2.N1, cert2.N2
    I4 = lo(I3(q)**2+6*u1**4*sph(5, 1, N1)**2+12*u1**6*sph(4, 2, N1)**2+4*u1**6*sph(3, 3, N1)**2+6*v**4*sph(5, 1, N2)**2+3*u1**8*opp**2+6*u1**8*sph(3, 3, N1)**2)
    r = 256*(I4.log()+24*lc(b2))-256*(I3(U(b3)[0]).log()+6*lc(b3))-64*(ring(b2, b3, b3).log()+4*lc(b2)+16*lc(b3))-16*(layer(b2, b3).log()+32*lc(b2)+32*lc(b3))-4*(torus(b2).log()+192*lc(b2))-1536*lc(b)
    return lo(r)
class Ring:
    """closed layer tables LX x LY as matrices X[A] = K^(1/2) V A K^(1/2), rows and columns with E <= EM; A = product of low functions phi_i"""
    def __init__(s, LX, LY, EM, b, exe, tmp, NMx):
        z = [0]*(LX*LY); g = lambda *a: subprocess.run([os.path.join(HERE, 'guard.sh'), tmp, exe]+[str(x) for x in a], capture_output=True, text=True); f = os.path.join(tmp, 'ring.bin'); s.LX, s.LY = LX, LY
        r = g('V', LX, LY, *z, EM, EM+4, NMx, b, f)
        if r.returncode: raise SystemExit(r.stderr)
        print('  '+r.stdout.strip()); d = open(f, 'rb').read(); os.remove(f); o = 0; st = []
        for _ in range(2): n, NL = np.frombuffer(d, '<i4', 2, o); o += 16; st.append(np.frombuffer(d, 'u1', n*NL, o).reshape(n, NL).astype(int)); o += n*NL
        s.lab, s.la = st; s.n, s.na = len(s.lab), len(s.la); V = np.frombuffer(d, '<f8', 8*s.n*s.na, o).reshape(8, s.n, s.na); s.V = V[0:2].copy(); s.diag2 = np.array([[V[6+t][i, i] for i in range(s.n)] for t in (0, 1)])
        r = g('F', LX, LY, *z, *z, *z, EM+4, 4, EM+4, f)
        if r.returncode: raise SystemExit(r.stderr)
        d = open(f, 'rb').read(); os.remove(f); o = 0
        for _ in range(3): k, NL = np.frombuffer(d, '<i4', 2, o); o += 16+k*NL
        c = int(np.frombuffer(d, '<i8', 1, o)[0]); r = np.frombuffer(d, np.dtype([('i', '<i4', 4), ('v', '<f8')]), c, o+8); s.F = (r['i'][:, 0].copy(), r['i'][:, 1].copy(), r['i'][:, 2].copy(), r['v'].copy())
        q = U(A(b))[0]; s.un = np.array([float(q[k].mid()) for k in range(12)]); s.Kh = np.sqrt(np.prod(s.un[s.lab], axis=1)); s.b = A(b); s.E = s.lab.sum(1); s.EM = EM; NL = 2*LX*LY
        X = lambda x, y: x % LX+LX*(y % LY); Y = lambda x, y: LX*LY+X(x, y); s.idx = {tuple(l): i for i, l in reversed(list(enumerate(s.la)))}
        lab = lambda *ls: tuple(np.bincount(ls, minlength=NL)); s.find = lambda l: s.idx[l]; s.plaq = [s.find(lab(X(x, y), Y(x+1, y), X(x, y+1), Y(x, y))) for y in range(LY) for x in range(LX)]
        s.sy = [lab(*[Y(x, y) for y in range(LY)]) for x in range(LX)]; s.memo = {}
    def mult(s, i):
        """matrix of the multiplication by phi_i on states with E <= EM into states with E <= EM + 4 (E of phi_i at most 4)"""
        a, b, d, v = s.F; M = np.zeros((s.na, s.na)); k = b == i; M[d[k], a[k]] = v[k]; return M
    def X(s, tw, fs=()):
        """fs = indices of functions with total E <= 4 (one or two factors); one more factor pair is allowed through the left side"""
        k = (tw, fs)
        if k not in s.memo:
            R = np.eye(s.na)[:, :s.n]; Lm = np.eye(s.na)[:, :s.n]
            for j, i in enumerate(fs):
                if j % 2 == 0: R = s.mult(i) @ R
                else: Lm = s.mult(i) @ Lm
            if len(fs) < 2: M = s.V[tw] @ R
            else: M = s.full(tw, Lm, R)
            s.memo[k] = s.Kh[:, None]*M*s.Kh[None, :]
        return s.memo[k]
    def full(s, tw, Lm, R): return Lm.T @ s.Vf(tw) @ R
    def Vf(s, tw):
        """V on E <= EM + 4 is known only for one index <= EM; the missing corner (both > EM) is bounded, not computed: returns the table with zeros there"""
        M = np.zeros((s.na, s.na)); M[:s.n] = s.V[tw]; M[:, :s.n] = s.V[tw].T; return M
