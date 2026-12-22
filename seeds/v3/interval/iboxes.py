# The two inputs of ../boxes3.py that use layer tables (corr_<b>.json: doubling corrections R1, R2; z442_<b>.json: upper bound of Z(4,4,2)), with proved rounding errors.
# boxes3.py is used unchanged except for its class Ring: here the tables come from ilayer.c with majorants, and every trace carries gamma x (the same trace of the majorants).
# usage: iboxes.py b outdir ilayer kern.so ;  iboxes.py z442 outdir ilayer kern.so b...
import sys, os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); _a = sys.argv; sys.argv = ['x']; import islice as I, boxes3 as B; sys.argv = _a
A, U, UP, gam = B.A, B.U, I.UP, I.gam
def mm(X, Y): return I.gram(X.T, Y, np.ones(X.shape[1]))
class IRing(B.Ring):
    def __init__(s, LX, LY, ET, b, exe, tmp, NMx):
        z = [0]*(LX*LY); s.LX, s.LY, s.ET, s.b = LX, LY, ET, A(b); s.lab, s.V, s.M, s.gV, s.NV = I.tables(LX, LY, z, ET, NMx, b, tmp); s.n = len(s.lab); s.E = s.lab.sum(1); _, *f = I.fusion(LX, LY, z, z, z, ET, 4, ET, tmp); s.F, s.Fm = f[:4], f[:3]+f[4:]; s.NF = I.nfus(LX*LY)
        q, c0 = U(s.b); s.un = np.array([float(q[k].mid()) for k in range(12)]); s.K = np.prod(s.un[s.lab], axis=1); s.u = I.up(q[1]); nf = LX*LY; s.pre = I.up((U(2*s.b)[1]/c0**2)**nf)
        eta = lambda x: sum((k+1)**2*U(x)[0][k] for k in range(NMx+1, 34)); wm = lambda x: (-x).exp()/U(x)[1]; s.nc = I.up((1-eta(s.b)/wm(s.b))**(-4*nf)-1)/2; nc2 = I.up((1-eta(2*s.b)/wm(2*s.b))**-nf-1);          # tr uses 2 nc for the whole ring: at most 4 layers
        assert nc2 < .3; dg = [np.diag(s.V[6+t])+s.gV*np.diag(s.M[3]) for t in (0, 1)]
        s.T = [s.pre*(1+2*nc2)*(float(s.K @ dg[t])+max(dg[0][0], dg[1][0])*I.up(B.suptail(s.b, LX, LY, ET+2)))*UP for t in (0, 1)]
        X = lambda x, y: x % LX+LX*(y % LY); Y = lambda x, y: nf+X(x, y); s.find = {tuple(l): i for i, l in reversed(list(enumerate(s.lab)))}; lb = lambda *l: tuple(np.bincount(l, minlength=2*nf)); st = [lb(*[Y(x, y) for y in range(LY)]) for x in range(LX)]
        s.plaq = [s.find[lb(X(x, y), Y(x+1, y), X(x, y+1), Y(x, y))] for y in range(LY) for x in range(LX)]; s.str = [s.find[l] for l in st]; s.two = [s.find[tuple(2*v for v in l)] for l in st]; s.memo = {}; s.fy = s.lab[:, nf:nf+LX].sum(1) % 2; s.fx = s.lab[:, :nf:LX].sum(1) % 2
    def XM(s, tw, EM, a=(), b=()):
        k = (tw, EM, a, b)
        if k not in s.memo:
            m = int((s.E <= EM).sum()); h = np.sqrt(s.K[:m])
            def side(fs, F):
                M = np.eye(s.n)[:, :m]
                for i in fs: A_, B_, D_, v = F; q = B_ == i; Q = np.zeros((s.n, s.n)); Q[D_[q], A_[q]] = v[q]; M = mm(Q, M)
                assert EM+sum(s.E[i] for i in fs) <= s.ET; return M
            s.memo[k] = tuple(h[:, None]*mm(side(a, F).T, mm(V, side(b, F)))*h[None, :] for V, F in ((s.V[tw], s.F), (s.M[0], s.Fm)))
        return s.memo[k]
    def h(s, tw, EM, sup=1.): return (s.u**(EM+2)*sup*sup*s.T[tw])**.5*UP
    def tr(s, tw, EM, ops, sg=None):
        M = [s.XM(tw, EM, a, b) for a, b, _ in ops]; P = M[0][0] if sg is None else sg[:len(M[0][0]), None]*M[0][0]; Q = M[0][1]
        for x, y in M[1:]: P, Q = mm(P, x), mm(Q, y)
        n = len(ops); g = gam(n*(s.NV+4*(s.NF+s.n+24)+2*(s.n+24)+60)+n*(s.n+24)+s.n); e0 = g*float(np.trace(Q))*UP; X0, X1 = s.XM(tw, EM); nt = ((float((X0**2).sum())**.5+g*float((X1**2).sum())**.5)**2+2*s.h(tw, EM)**2)**.5*UP
        H = [s.h(tw, EM, x[2]) for x in ops]; t = float(np.trace(P)); e = sum(H[i]*H[(i+1) % n]*float(np.prod([ops[j][2]*nt for j in range(n) if j not in (i, (i+1) % n)])) for i in range(n)); s.last = e0; s.big = max(getattr(s, 'big', 0), e0)
        return t, (e+1e-9+2*s.nc*float(np.prod([max(1., x[2]) for x in ops]))*1.1+e0)*UP
rings = []
def make(*a): rings.append(IRing(*a)); return rings[-1]
B.Ring = make
if __name__ == '__main__':
    if sys.argv[1] == 'z442':
        I.setup(*sys.argv[3:5])
        for b in sys.argv[5:]: _, t, e = B.z442(b, sys.argv[2], sys.argv[3]); print('b %s: Z(4,4,2) = %.9f +- %.2e, rounding part %.1e' % (b, t, e, rings[-1].big), flush=True)
        sys.exit()
    b, tmp, exe, so = sys.argv[1:5]; I.setup(exe, so); os.makedirs(tmp, exist_ok=True); r1, r2, info = B.corr(b, tmp, exe); json.dump(dict(b=b, R1=r1, R2=r2), open(os.path.join(tmp, 'corr_%s.json' % b), 'w')); print('b %s: R1 = %.6g, %.6g, R2 = %.6g, largest rounding part of a trace %.1e' % (b, *r1, r2, max(r.big for r in rings)))
