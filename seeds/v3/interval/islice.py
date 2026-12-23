# Overlap sums of the slice 2^3 with a proved bound for every rounding error.  Same formulas and the same output file as ../slice3.py (SEEDS3.md, sections 2, 3);
# the error analysis is in INTERVAL.md, section 2.  Every number written here is an upper bound, or a value with a radius that contains rounding and truncation.
# usage: islice.py b outdir ilayer kern.so [largest E of the column] [0: no blocks, 1: with blocks, 2: doubled coupling only] [NM] [drop: planted error]
import sys, os, json, itertools, time, ctypes, subprocess
import numpy as np, scipy.sparse as sp
from flint import arb, ctx
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); _a = sys.argv; sys.argv = ['x']; import slice3 as S3; sys.argv = _a; cert2 = S3.cert2
ctx.prec = 128; U53 = 2.**-53; UP = 1+1e-9; DN = 1-1e-9; EXE = KERN = None
def up(x): return float(x.upper())*(1+1e-15)
def gam(n): return 1.01*n*U53                                                          # n u/(1 - n u) for n < 1e10; n = largest number of roundings any one term goes through
def setup(exe, so):
    global EXE, KERN
    EXE = exe; KERN = ctypes.CDLL(so).gram; P = ctypes.POINTER(ctypes.c_double); KERN.argtypes = [P, P, P, ctypes.c_long, ctypes.c_long, ctypes.c_long, P]; KERN.restype = None
def gram(A, B, w):
    """A^T diag(w) B by plain sums: at most rows + 24 roundings per term"""
    A, B, w = (np.ascontiguousarray(x, dtype=np.float64) for x in (A, B, w)); W = np.empty((A.shape[1], B.shape[1])); p = lambda x: x.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    KERN(p(A), p(B), p(w), A.shape[0], A.shape[1], B.shape[1], p(W)); return W
def weights(b):
    """u_n, first and second derivative, as balls"""
    q, c = cert2.U(b); L = lambda n: arb(n+1)/b+q[n+1]/q[n]; d2 = lambda n: 1+arb((n+1)**2)/b**2-L(n)/b-L(n)**2                # L = I'/I, d2 = (log I)'' for I = I_{n+1}(b)
    u = [q[n] for n in range(12)]; l = [L(n)-L(0) if n else arb(0) for n in range(12)]; du = [u[n]*l[n] for n in range(12)]; dd = [u[n]*(l[n]*l[n]+d2(n)-d2(0)) if n else arb(0) for n in range(12)]
    assert all(float(x.rad()) <= 1e-25*abs(float(x.mid())) for x in u+du+dd); return u, du, dd
def wfile(b, NM, f):
    u, du, dd = weights(b); u2 = cert2.U(2*b)[0]; np.array([[float(((n+1)*x[n]).mid()) for n in range(NM+1)] for x in (u, du, dd, u2)]).tofile(f)
def call(args, maj=0, wf=None):
    e = dict(os.environ, MAJ=str(maj)); e.update({'WFILE': wf} if wf else {}); r = subprocess.run([EXE]+[str(x) for x in args], capture_output=True, text=True, env=e)
    if r.returncode: raise SystemExit('ilayer: '+r.stderr.strip())
    if os.environ.get('VERBOSE'): print('  '+r.stdout.strip(), flush=True)
    return r.stdout
def readst(h):
    n, NL = (int(x) for x in np.fromfile(h, '<i4', 4)[:2]); return np.fromfile(h, 'u1', n*NL).reshape(n, NL).astype(int)
def tables(LX, LY, J, EM, NM, b, tmp):
    """labels, V (8 pieces), majorants (4 pieces: value, first, second derivative, 2b; valid for both twists), gamma: |V - exact| <= gamma x majorant"""
    f = os.path.join(tmp, 'V.bin'); wf = os.path.join(tmp, 'w.bin'); wfile(arb(b), NM, wf); a = ['V', LX, LY, *J, EM, EM, NM, b, f]; rows = 0; out = []
    for maj in (0, 1):
        o = call(a, maj, wf); rows = max(rows, int(o.split()[-1])); h = open(f, 'rb'); lab = readst(h); readst(h); n = len(lab); k = 4 if maj else 8; out.append(np.fromfile(h, '<f8', k*n*n).reshape(k, n, n)); h.close(); os.remove(f)
    NS = LX*LY; NF = NS//2; N = (8*NS+1+NS*2*146+5*NF+2)+(8*NS+1+NS*651+5*NF+2+(NM+1)**NF)+5+rows; g = gam(N); V, M = out; M *= UP
    for q in range(8):                                                                   # gate: the two orders (c even, a odd half) and (a even, c odd half) are different sums
        bad = np.abs(V[q]-V[q].T)-g*(M[q//2]+M[q//2].T)
        if bad.max() > 0: raise SystemExit('REJECTED: table not symmetric within the proved error, piece %d, excess %.2e' % (q, bad.max()))
    u = weights(arb(b))[0]
    for t in ((0, 1) if sum(J) == 0 else ()):
        x = sum(((-1)**(n*t))*u[n]**(2*NF) for n in range(NM+1)); d = abs(arb(float(V[t][0, 0]))-x)
        if not d <= arb(g*M[0][0, 0]): raise SystemExit('REJECTED: vacuum element')
    return lab, V, M, g, N
def fusion(LX, LY, J1, J2, J3, ES, EB, ED, tmp):
    f = os.path.join(tmp, 'F.bin'); call(['F', LX, LY, *J1, *J2, *J3, ES, EB, ED, f]); h = open(f, 'rb'); n = [len(readst(h)) for _ in range(3)]; c = int(np.fromfile(h, '<i8', 1)[0]); r = np.fromfile(h, np.dtype([('i', '<i4', 4), ('v', '<f8'), ('m', '<f8')]), c); h.close(); os.remove(f)
    return n, r['i'][:, 0].copy(), r['i'][:, 1].copy(), r['i'][:, 2].copy(), r['v'].copy(), r['m']*UP
def nfus(NS): return NS*446+8*NS+2
def rowmax(M): return int(np.diff(M.indptr).max()) if M.shape[0] else 0
class Lay:
    def __init__(s, name, J, mult, EM, e, b, NM, tmp):
        s.name, s.J, s.mult, s.EM, s.e = name, J, mult, EM, e; s.dp = float(np.prod([j+1 for j in J])); z = (0, 0, 0, 0)
        s.lab, s.V, s.M, s.gV, s.NV = tables(2, 2, J, EM, NM, b, tmp); s.n = len(s.lab); s.E = s.lab.sum(1); s.F = fusion(2, 2, J, z, J, EM, EM, EM, tmp); s.G = fusion(2, 2, J, J, z, 8, 8, 10, tmp) if name != 'c' else None
        s.ex, s.ey = s.lab[:, :4].sum(1), s.lab[:, 4:].sum(1); s.fx, s.fy = (s.lab[:, 0]+s.lab[:, 2]) % 2, (s.lab[:, 4]+s.lab[:, 5]) % 2; s.fl = s.fx+2*s.fy
SG = np.array([[(-1)**((z & 1)*(c & 1)+(z >> 1)*(c >> 1)) for c in range(4)] for z in range(4)], float)       # sign of the closed bond state of flux c for the twists z in the planes xz, yz
class Slice:
    def __init__(s, bs, tmp, NM):
        s.bs, s.tmp, s.NM = bs, tmp, NM; s.b = b = arb(bs); q, c0 = cert2.U(b); s.u = up(q[1]); s.pre = up((cert2.U(2*b)[1]/c0**2)**4); f = lambda v: np.array([float(x.mid()) for x in v]); s.un, s.du, s.ddu = map(f, weights(b))
        eta = lambda x, m: sum((n+1)**2*cert2.U(x)[0][n] for n in range(m+1, 34)); wm = lambda x: (-x).exp()/cert2.U(x)[1]
        s.ncut = up((1-eta(b, NM)/wm(b))**-8-1); s.ncut2 = up((1-eta(2*b, NM)/wm(2*b))**-4-1); assert 0 < s.ncut2 < .1        # cut weight W': W <= W'/(1-x)^n for n faces (referee1, item 4)
        s6 = lambda x: cert2.hi(sum(cert2.shell('shells2.json', x, None, E, 1) for E in (6, 8, 10, 12))+cert2.tail(x, ('t', 2), 14, 1)); s.s6 = up(s6(b))
        rs = up(s6(b*arb('1.2')))/float(s6(b).lower())*(1+1e-12); ef = max(10., 6+6.2*rs, 8+2.7*rs)*(1+1e-12); bl = float(b.lower())*(1-1e-15); s.C1 = (ef/bl+8*(1+s.u))*(1+1e-12); s.C2 = (s.C1**2+ef*(1/bl**2+1)+2)*(1+1e-12); s.D = {}; s.diag = {}; s.str = {}; s.R = {}; s.perr = {}; s.drop = False
    def K(s, l): return np.prod(s.un[l], axis=1)
    def lg(s, l): return np.sum((s.du/s.un)[l], axis=1)                                   # all terms >= 0 (u_n increases)
    def ddK(s, l, maj=False):
        K = s.K(l); r = s.ddu/s.un; t = (s.du/s.un)**2; return K*(s.lg(l)**2+(np.sum((np.abs(r)+t)[l], axis=1) if maj else np.sum(r[l]-t[l], axis=1)))
    def prepare(s, L):
        c = s.c; n, A, B, D, v, vm = L.F; ok = L.E[A]+c.E[B] <= L.e; key = c.fl[B[ok]].astype(np.int64)*10**10+A[ok].astype(np.int64)*c.n+B[ok]; pk, inv = np.unique(key, return_inverse=True); pk %= 10**10      # pairs sorted by the flux of I'
        L.pI, L.pJ = pk//c.n, pk % c.n; csr = lambda x: sp.csr_matrix((x, (inv, D[ok])), shape=(len(pk), L.n)); P, Pm = csr(v[ok]), csr(vm[ok]); f = c.fl[L.pJ]; L.cl = [slice(int(np.searchsorted(f, k)), int(np.searchsorted(f, k+1))) for k in range(4)]; assert (np.diff(f) >= 0).all()
        L.KK = s.K(L.lab[L.pI])*s.K(c.lab[L.pJ]); L.dKK = L.KK*(s.lg(L.lab[L.pI])+s.lg(c.lab[L.pJ])); L.Ka = s.K(L.lab); L.X = [P @ L.V[q] for q in range(4)]; L.Xm = [Pm @ L.M[q] for q in (0, 1)]
        NX = nfus(4)+L.NV+rowmax(P)+4; gX = gam(NX); L.gW = gam(2*NX+len(pk)+200)*1.001
        assert (L.dKK/L.KK).max()+1 <= s.C1                                                # used for the rounding of the derivative (INTERVAL.md, 2.5)
        kk = L.KK[:, None]; hx = np.sum(kk*L.Xm[0]**2, axis=0)*UP; hy = np.sum(kk*L.Xm[1]**2, axis=0)*UP; L.rnd, L.rnd1 = L.gW*hx, L.gW*(hx+hy)
        # tails: N(a,I') = int V^2 |a phi_I'|^2 from the table at 2b
        L.tau, L.tau0, L.g = [], [], []; E1 = L.e+2; u = s.u; m = s.pre*(1+s.ncut2)*(1+s.ncut)*UP; rho = {0: 1., 2: 16., 4: 260.}
        def quad(i1, i2, d, v, vm, shape, T, Tm, gT):
            Q = sp.csr_matrix((v, (i1, d)), shape=shape); Qm = sp.csr_matrix((vm, (i1, d)), shape=shape); g = gam(2*nfus(4)+2*rowmax(Q)+10)+gT*1.001
            r = [np.concatenate([np.asarray(M[i:i+500].multiply(M[i:i+500] @ t).sum(1)).ravel() for i in range(0, shape[0], 500)]) for M, t in ((Q, T), (Qm, Tm))]; return np.maximum(r[0]+g*r[1]*UP, 0)      # upper bound of v^T T v for each row
        kall = A.astype(np.int64)*c.n+B; low = c.E[B] <= 4; uk, iv = np.unique(kall[low], return_inverse=True); ua, ub = uk//c.n, uk % c.n; xm2 = L.Xm[0]**2; Er = c.E[L.pJ]
        if L.G: n2, A2, B2, D2, v2, vm2 = L.G; w2, i2 = np.unique(A2.astype(np.int64)*L.n+B2, return_inverse=True); a2, I2 = w2//L.n, w2 % L.n
        low_ = lambda x2, r: np.maximum(x2[r].sum(0)*DN-2.1*gX*xm2[r].sum(0)*UP, 0)            # lower bound of the explicit part
        for tw in (0, 1):
            NN = m*quad(iv, None, D[low], v[low], vm[low], (len(uk), L.n), L.V[6+tw], L.M[3], L.gV); g = np.zeros(L.n); g[ua[ub == 0]] = NN[ub == 0]; x2 = L.X[tw]**2; t = np.zeros(L.n); t0 = np.zeros(L.n); assert (g > 0).all()
            for r in (0, 2, 4):
                sm = c.E[ub] == r; N = np.zeros(L.n); np.add.at(N, ua[sm], NN[sm]); N = np.where(L.E+r <= L.EM, N, rho[r]*g); f = (2 if L.name == 'c' else 1)*u**E1; t += f*np.maximum(N*UP-low_(x2, Er == r), 0); t0 += f*N
            if L.name == 'c': r0 = u**6*s.s6*g; t += r0; t0 += r0
            else:
                N2 = L.dp*m*quad(i2, None, D2, v2, vm2, (len(w2), c.n), c.V[6+tw], c.M[3], c.gV); em = int(L.E.min()); best = None; acc = np.zeros(L.n); acc0 = np.zeros(L.n)
                for r in range(em, 7, 2):
                    N = np.zeros(L.n); sm = L.E[I2] == r; np.add.at(N, a2[sm], N2[sm]); N = np.where(L.E+r <= 8, N, (L.E == r).sum()*2.**r*g)
                    if E1-r <= 0: break
                    acc = acc+u**E1*np.maximum(N*UP-low_(x2, L.E[L.pI] == r), 0); acc0 = acc0+u**E1*N; rest = u**(r+2)*s.s6*g; cand = (acc+rest, acc0+rest); best = cand if best is None else tuple(np.minimum(x, y) for x, y in zip(best, cand))
                t += best[0]; t0 += best[1]
            L.tau.append((t*UP+L.rnd)*UP); L.tau0.append((t0*UP+L.rnd1)*UP); L.g.append(g)
        L.F = L.G = None
    def Z(s, m):
        c = s.c; tw = m[0]; sg = (1.-2*c.fx)**m[1]*(1.-2*c.fy)**m[2]; K = s.K(c.lab); d = K*s.lg(c.lab); dd, ddm = s.ddK(c.lab), s.ddK(c.lab, True); g = gam(2*c.NV+2*c.n+400)
        def f(K, d, dd, V, V1, V2, sg):
            k = K @ (V*V*sg); return float(k @ K), float(2*(k @ d)+2*(K @ (V*V1*sg) @ K)), float(2*(k @ dd)+2*(d @ (V*V*sg) @ d)+8*(d @ (V*V1*sg) @ K)+2*(K @ ((V1*V1+V*V2)*sg) @ K))
        a, a1, a2 = f(K, d, dd, c.V[tw], c.V[2+tw], c.V[4+tw], sg); e = [g*x*UP for x in f(K, d, ddm, c.M[0], c.M[1], c.M[2], 1.)]; V = c.V[tw]
        NN = s.pre*(1+s.ncut2)*(1+s.ncut)*UP*(np.diag(c.V[6+tw])+c.gV*np.diag(c.M[3])); E1 = c.EM+2; ex = np.maximum((V*V).sum(0)*DN-2.1*c.gV*(c.M[0]**2).sum(0)*UP, 0); t = 2*s.u**E1*float(K @ np.maximum(NN-ex, 0)); t0 = 2*s.u**E1*float(K @ NN); r = s.u**E1*s.s6*c.g[tw][0]; t, t0 = (t+r)*UP, (t0+r)*UP
        s.zr = max(getattr(s, 'zr', 0), e[0]); return a, (t+1e-10+a*s.ncut+e[0])*UP, a1, (s.C1*t0+1e-9+e[1])*UP, a2, (s.C2*t0+1e-8+e[2])*UP
    def column(s, L, Emax):
        u24 = 24*s.un[1]; ep = sum(L.J); Kp = float(np.prod(s.un[list(L.J)])); q2 = L.dp**.5
        for f in range(4):
            a = np.nonzero((L.E <= Emax-ep) & (L.fl == f))[0]
            if s.drop and L.name == 'p2' and f == 0: a = a[1:]                                # planted error: one state missing
            if not len(a): continue
            sel = L.E[a][:, None]+L.E[a][None, :]+ep <= Emax; key = ((L.ex[a][:, None]+L.ex[a][None, :])*100+L.ey[a][:, None]+L.ey[a][None, :])[sel]; ks, ki = np.unique(key, return_inverse=True); KS = (L.Ka[a][:, None]*L.Ka[a][None, :])[sel]*Kp
            for tw in (0, 1):
                X, Y = L.X[tw][:, a], L.X[2+tw][:, a]; t, t0 = L.tau[tw][a], L.tau0[tw][a]; e0 = L.dp*KS*(t[:, None]*t[None, :])[sel]; e1 = L.dp*(2*(s.C1+24*s.u))**2*KS*(t0[:, None]*t0[None, :])[sel]; rr = L.dp*KS*(L.rnd[a][:, None]*L.rnd[a][None, :])[sel]; W = []
                for c in L.cl: T = gram(X[c], Y[c], L.KK[c]); W.append((gram(X[c], X[c], L.KK[c]), gram(X[c], X[c], L.dKK[c])+T+T.T))
                for z in range(4):
                    W0 = q2*sum(SG[z, c]*W[c][0] for c in range(4))[sel]; W1 = 2*(q2*sum(SG[z, c]*W[c][1] for c in range(4))[sel]+u24*W0)
                    v = np.stack([np.bincount(ki, y, len(ks)) for y in (KS*W0*W0, KS*W0*W1, KS*W1*W1, np.ones(len(KS)), e0, e1, rr)], 1)*L.mult
                    s.perr[L.name] = s.perr.get(L.name, 0)+v[:, 4:6].sum(0)
                    for k, row in zip(ks, v): q = (tw, z & 1, z >> 1, int(k)//100, int(k) % 100, ep); s.R[q] = s.R.get(q, 0)+row
    def colsum(s, Emax):
        out = {}
        for m in itertools.product((0, 1), repeat=3):
            for E in range(4, Emax+1, 2):
                r = np.zeros(7)
                for ex in range(0, E+1, 2):
                    for ey in range(0, E-ex+1, 2): e, mm = S3.canon((ex, ey, E-ex-ey), m); r = r+s.R.get((*mm, *e), 0)
                r[1] += 1e-9*(r[0]*r[2])**.5; r[[0, 2, 4, 5, 6]] *= UP; out[m, E] = r                         # upper bounds; the sums have fewer than 4e6 terms
        return out
    def blocks(s, L):
        c = s.c; D = s.D; small = [i for i in range(c.n) if c.E[i] <= 6]; S = [(i, j) for i in small for j in small if c.E[i]+c.E[j] in (2, 4, 6)]; ep = sum(L.J); Kp = float(np.prod(s.un[list(L.J)])); n, A, B, dd, v, vm = L.Fb; Kc = s.K(c.lab); q2 = L.dp**.5
        XS = {}
        for i in small:
            Ei = int(c.E[i]); am = {0: 8, 2: 8, 4: 6, 6: 4}[Ei]
            if Ei == 6 and ep == 0: continue
            sm = (B == i) & (L.E[A] <= am); a = np.nonzero(L.E <= min(am, L.EM-Ei))[0]; M, Mm = (sp.csr_matrix((x[sm], (dd[sm], A[sm])), shape=(L.n, L.n))[:, a] for x in (v, vm)); g = L.gW+2*gam(nfus(4)+rowmax(M.T.tocsr())+4)
            hx = np.sum(L.KK[:, None]*np.asarray((Mm.T @ L.Xm[0].T).T)**2, axis=0)*UP; XS[i] = (a, [np.ascontiguousarray((M.T @ L.X[tw].T).T) for tw in (0, 1)], [({0: 1., 2: 4., 4: 16., 6: 64.}[Ei]*L.tau0[tw][a]+g*hx)*UP for tw in (0, 1)])
        for i, j in S:
            Es = int(c.E[i]+c.E[j]); Et = {2: 8, 4: 6, 6: 4}[Es]
            if Es == 6 and ep == 0: continue
            (a, Xa, ta), (b, Xb, tb) = XS[i], XS[j]; mE = Et-ep-L.E.min(); ia, ib = np.nonzero(L.E[a] <= mE)[0], np.nonzero(L.E[b] <= mE)[0]; a1, b1 = a[ia], b[ib]; fs = (int(c.fx[i]+c.fx[j]) % 2, int(c.fy[i]+c.fy[j]) % 2); par = L.E[a1][:, None]+L.E[b1][None, :]+ep
            sel = (par <= Et) & (par > 0) & ((L.fx[a1][:, None]+L.fx[b1][None, :]) % 2 == fs[0]) & ((L.fy[a1][:, None]+L.fy[b1][None, :]) % 2 == fs[1])
            if not sel.any(): continue
            Kst = float(Kc[i]*Kc[j]); KA = (L.Ka[a1][:, None]*L.Ka[b1][None, :])[sel]*Kp*Kst; key = ((L.ex[a1][:, None]+L.ex[b1][None, :])*100+L.ey[a1][:, None]+L.ey[b1][None, :])[sel]; ks, ki = np.unique(key, return_inverse=True); es = (int(c.ex[i]+c.ex[j]), int(c.ey[i]+c.ey[j]), 0)
            for tw in (0, 1):
                P, Q = Xa[tw][:, ia], Xb[tw][:, ib]; ta1, tb1 = ta[tw][ia], tb[tw][ib]; er = L.dp*(ta1[:, None]*tb1[None, :])[sel]; Wc = [gram(P[k], Q[k], L.KK[k]) for k in L.cl]
                for z in range(4):
                    W = q2*sum(SG[z, k]*Wc[k] for k in range(4)); W2 = W[sel]; v3 = np.stack([np.bincount(ki, y, len(ks)) for y in (KA*W2*W2*UP, KA*er*UP, np.ones(len(KA)))], 1)*L.mult; tz = (tw, z & 1, z >> 1)
                    for k, row in zip(ks, v3): q = (tz, es, (int(k)//100, int(k) % 100, ep), fs); D[q] = D.get(q, 0)+row
                    if ep == 0 and Es in (2, 4):
                        el = lambda x, y: (float(W[x, y]), float((ta1[x]*tb1[y])**.5)*UP); at = lambda r, g: int(np.nonzero(r == g)[0][0]); s.diag.setdefault((tz, es, fs), []).append((*el(at(a1, i), at(b1, j)), Kst))
                        if Es == 2 and fs == (1, 0): s.str.setdefault(tz, []).extend(el(at(a1, x), at(b1, y)) for x, y in S if c.E[x]+c.E[y] == 2 and (c.fx[x]+c.fx[y]) % 2 == 1)
def main():
    bs, out, exe, so = sys.argv[1:5]; EC = int(sys.argv[5]); bl = int(sys.argv[6]); NM = int(sys.argv[7]); drop = 'drop' in sys.argv; setup(exe, so); os.makedirs(out, exist_ok=True); t = time.time(); S = Slice(bs, out, NM); S.drop = drop; ms = list(itertools.product((0, 1), repeat=3)); mk = lambda m: '%d%d%d' % m; R = dict(b=bs, NM=NM, EC=EC, ncut=S.ncut, u=S.u, pre=S.pre); info = []
    for p in ([('c', (0, 0, 0, 0), 1, 8, 8)] if bl == 2 else S3.PAT):
        L = Lay(*p, bs, NM, out)
        if p[0] == 'c': S.c = L
        L.Fb = L.F; S.prepare(L)
        if p[0] == 'c': R['Z'] = {mk(m): S.Z(m) for m in ms}
        else: L.V = L.M = None
        if bl < 2: S.column(L, EC)
        if bl: S.blocks(L)
        info.append((p[0], L.n, len(L.pI), L.NV, float(L.gV), float(L.gW), float(max((L.M[0].max() if L.M is not None else 0), 0)), float(L.rnd.max()))); L.X = L.Xm = L.Fb = None; print('  %s: %d states, %d pairs, roundings N_V %d, gamma_V %.1e, gamma_W %.1e, largest rounding part of tau %.1e, %.0f s' % (*info[-1][:6], info[-1][7], time.time()-t), flush=True)
    C = S.colsum(EC) if bl < 2 else {}; R['col'] = {mk(m)+'_%d' % E: [float(x) for x in v[:6]] for (m, E), v in C.items()}; R['rnd'] = {mk(m)+'_%d' % E: float(v[6]) for (m, E), v in C.items()}; R['zrnd'] = S.zr; R['perr'] = {k: [float(x) for x in v] for k, v in S.perr.items()}
    if bl == 1:
        fl = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1)]; R['blk'] = {}
        for m in ms:
            for f in fl:
                for p in (((4, 4), (4, 6)) if sum(f) == 0 else ((2, 2), (2, 4), (2, 6), (2, 8), (4, 4), (4, 6)) if sum(f) == 1 else ((4, 4), (4, 6))): R['blk']['%s_%s_%d_%d' % (mk(m), mk(f), *p)] = [float(x) for x in S3.total(S.D, m, *p, f)]
    R['diag'] = {mk(m)+'_%d%d%d_%d%d' % (*e, *f): v for (m, e, f), v in S.diag.items()}; R['str'] = {mk(m): v for m, v in S.str.items()}; R['time'] = time.time()-t; json.dump(R, open(os.path.join(out, 'sums_%s.json' % bs), 'w'))
    print('b %s: Z_3 %.9f +- %.1e, rounding part %.1e' % (bs, *R['Z']['000'][:2], S.zr), *(['column %s, errors squared %s, rounding part %s' % tuple(['%.3g' % x for x in v] for v in ([R['col']['000_%d' % E][0] for E in range(4, EC+1, 2)], [R['col']['000_%d' % E][4] for E in range(4, EC+1, 2)], [R['rnd']['000_%d' % E] for E in range(4, EC+1, 2)]))] if bl < 2 else []), '%.0f s' % R['time'], flush=True)
if __name__ == '__main__': main()
