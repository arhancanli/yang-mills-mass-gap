# Second program for the two ring inputs (corr_<b>.json, z442_<b>.json in outdir/s2): the tables of the layers 2 x 2 and 4 x 2 come from second.c (other algorithm, other basis);
# the bounds themselves are the formulas of ../boxes3.py, whose class Ring gets these tables.   usage: second_rings.py b outdir second.so [z]
import sys, os, json, ctypes
import numpy as np, mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..')); _a = sys.argv; sys.argv = ['x']; import boxes3 as B, second as S; sys.argv = _a
b, out, so = sys.argv[1:4]; os.makedirs(out+'/s2', exist_ok=True)
class R2(B.Ring):
    def __init__(s, LX, LY, ET, b, exe, tmp, NMx):
        lib = S.Lib(so, 0); nf = LX*LY; lib.L.setup(LX, LY, 0); ptr = S.ptr; mk = lambda E: S.VP(lib.L.mkset((ctypes.c_int*nf)(*[0]*nf), E)); D, A = mk(2*ET), mk(ET); n = lib.L.nstates(A); s.LX, s.LY, s.ET, s.b, s.n = LX, LY, ET, B.A(b), n; x = mp.mpf(b)
        r = [S.ratios(x, k) for k in range(16)]; r2 = [S.ratios(2*x, k)[0] for k in range(40)]; W = np.array([[[float((k+1)*(r[k][q] if q < 3 else r2[k])) for k in range(NMx+1)] for q in range(4)]]); X = np.zeros((lib.L.nstates(D), 8)); lib.L.xvec(D, NMx, 1, ptr(W), ptr(X)); V = np.zeros((n, n, 8)); lib.L.fuse(A, A, D, ptr(X), 8, 99, 0, 0, ptr(V)); s.V = np.moveaxis(V, 2, 0).copy()
        lab = np.zeros((n, 2*nf), 'u1'); q = np.zeros(n, 'i4'); lib.L.labels(A, ptr(lab), ptr(q)); s.lab = lab.astype(int); s.E = s.lab.sum(1); m = lib.L.products(A, A, A, ET, 4, None, None, None, None); i, j, k = (np.zeros(m, 'i4') for _ in range(3)); v = np.zeros(m); lib.L.products(A, A, A, ET, 4, ptr(i), ptr(j), ptr(k), ptr(v)); s.F = [i, j, k, v]
        s.un = np.array([float(y[0]) for y in r]); s.K = np.prod(s.un[s.lab], axis=1); s.u = s.un[1]*(1+1e-12); c0 = lambda y: 2*mp.besseli(1, y)/y; s.pre = float((c0(2*x)/c0(x)**2)**nf)*(1+1e-12); face = lambda y: sum((k+1)**2*mp.besseli(k+1, y)/mp.besseli(1, y) for k in range(NMx+1, NMx+30))*c0(y)*mp.exp(y); s.nc = float((1-face(x))**(-4*nf)-1)/2; nc2 = float((1-face(2*x))**-nf-1); assert nc2 < .3
        s.T = [s.pre*(1+2*nc2)*(float(s.K @ np.diag(s.V[6+t]))+max(s.V[6][0, 0], s.V[7][0, 0])*float(B.suptail(s.b, LX, LY, ET+2).upper())) for t in (0, 1)]
        key = {tuple(l): h for h, l in reversed(list(enumerate(s.lab)))}; cnt = lambda *l: tuple(int(y) for y in np.bincount(l, minlength=2*nf)); hx = lambda p, q: p % LX+LX*(q % LY); st = [cnt(*[nf+hx(p, q) for q in range(LY)]) for p in range(LX)]; s.plaq = [key[cnt(hx(p, q), nf+hx(p+1, q), hx(p, q+1), nf+hx(p, q))] for q in range(LY) for p in range(LX)]; s.str = [key[l] for l in st]; s.two = [key[tuple(2*y for y in l)] for l in st]; s.memo = {}; s.fy = s.lab[:, nf:nf+LX].sum(1) % 2; s.fx = s.lab[:, :nf:LX].sum(1) % 2
B.Ring = R2; load = lambda p, n: json.load(open('%s/%s_%s.json' % (p, n, b))); bad = 0
if len(sys.argv) > 4: B.z442(b, out+'/s2', '')
else:
    r1, r2, _ = B.corr(b, out+'/s2', ''); json.dump(dict(b=b, R1=r1, R2=r2), open(out+'/s2/corr_%s.json' % b, 'w')); x = load(out, 'corr'); d = max(abs(p-q) for p, q in zip(x['R1']+[x['R2']], [*r1, r2])); bad += d > 1e-10; print('b %s: second tables, R1 = %.10g, %.10g, R2 = %.10g; differ from iboxes.py by at most %.1e' % (b, *r1, r2, d))
x, y = load(out, 'z442'), load(out+'/s2', 'z442'); d = abs(x['val']-y['val']), abs(x['up']-y['up']); bad += max(d) > 1e-8; print('b %s: second tables, Z(4,4,2) = %.12f, <= %.9f; differ from iboxes.py by %.1e, %.1e%s' % (b, y['val'], y['up'], *d, '  DISAGREE' if bad else '')); sys.exit(1 if bad else 0)
