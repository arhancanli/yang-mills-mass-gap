# Overlaps of the slice weight W on 2^3 from layer tables (layer.c): vacuum column and blocks, with an error bound for every truncation.
# One run = one coupling b.  Output: a small JSON file with sums over classes of states; cert3.py does the inequality and trusts only that file.
#
# States t of the slice with vertical links in one bond only: t = (a, b; p), a, b layer states with outer spins p.  With unit invariants
#   W_0t = d_p^(1/2) sum_{I,I'} eps(I') K_I K_I' x_II'[a] x_II'[b],   x_II'[a] = int V a phi_I phi_I' ,  d_p = prod (p_x+1),
# I with outer spins p (bond that carries the vertical links), I' closed (other bond); eps = centre signs of the twists in the planes xz, yz.
# For s = (s0, s1) without vertical links: W_st = the same with a -> s0 a, b -> s1 b.
# Every state with E <= 10 has a direction with at most 2 units on its links, so the patterns p below and permutations of the axes give all states.
# (run it through guard.sh)  usage: slice3.py b outdir layer_program [largest E of the column] [0: no blocks, 1: blocks, 2: only the numbers needed at the doubled coupling] [NM]
import sys, os, json, subprocess, itertools, time
import numpy as np, scipy.sparse as sp
from flint import arb, ctx
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'v2')); _a = sys.argv; sys.argv = ['x']; import cert2; sys.argv = _a
ctx.prec = 128
UP = 1+1e-9                                                       # rounding allowance: all sums below have fewer than 1e7 terms of size <= 1 (relative error < 1e-9)
def up(x): return float(x.upper())*(1+1e-15)
PAT = [('c', (0, 0, 0, 0), 1, 10, 8), ('px', (1, 1, 0, 0), 4, 7, 7), ('py', (1, 0, 1, 0), 4, 7, 7), ('pd', (1, 0, 0, 1), 4, 8, 8), ('p2', (2, 0, 0, 0), 8, 8, 8)]
# name, outer spins at the sites (0,0),(1,0),(0,1),(1,1), number of images (translations of the layer, two bonds), largest E of the tables, e = cut of E_I + E_I'
def run(args, exe, tmp):
    r = subprocess.run([exe]+[str(x) for x in args], capture_output=True, text=True)
    if r.returncode: raise SystemExit('layer: '+r.stderr.strip())
    print('  '+r.stdout.strip(), flush=True)
class Lay:
    """tables of one pattern"""
    def __init__(s, name, J, mult, EM, e, b, NM, exe, tmp):
        s.name, s.J, s.mult, s.EM, s.e = name, J, mult, EM, e; s.dp = float(np.prod([j+1 for j in J])); z = (0, 0, 0, 0); f = os.path.join(tmp, 'V_%s.bin' % name)
        run(['V', 2, 2, *J, EM, EM, NM, b, f], exe, tmp); h = open(f, 'rb'); st = []
        for _ in range(2): n, NL = (int(x) for x in np.fromfile(h, '<i4', 4)[:2]); st.append(np.fromfile(h, 'u1', n*NL).reshape(n, NL).astype(int))
        s.lab = st[0]; s.n = len(s.lab); s.V = np.fromfile(h, '<f8', 8*s.n*s.n).reshape(8, s.n, s.n); h.close(); os.remove(f); s.E = s.lab.sum(1); s.F = s.fuse(J, z, J, EM, EM, EM, exe, tmp)
        if name != 'c': s.G = s.fuse(J, J, z, 8, 8, 10, exe, tmp)
        s.ex, s.ey = s.lab[:, :4].sum(1), s.lab[:, 4:].sum(1); s.fx, s.fy = (s.lab[:, 0]+s.lab[:, 2]) % 2, (s.lab[:, 4]+s.lab[:, 5]) % 2
    def fuse(s, J1, J2, J3, ES, EB, ED, exe, tmp):
        f = os.path.join(tmp, 'F.bin'); run(['F', 2, 2, *J1, *J2, *J3, ES, EB, ED, f], exe, tmp); d = open(f, 'rb').read(); os.remove(f); o = 0; n = []
        for _ in range(3): k, NL = (int(x) for x in np.frombuffer(d, '<i4', 2, o)); o += 16+k*NL; n.append(k)
        c = int(np.frombuffer(d, '<i8', 1, o)[0]); r = np.frombuffer(d, np.dtype([('i', '<i4', 4), ('v', '<f8')]), c, o+8); return n, r['i'][:, 0].copy(), r['i'][:, 1].copy(), r['i'][:, 2].copy(), r['v'].copy()
class Slice:
    def __init__(s, bs, exe, tmp, NM=8, pats=PAT):
        s.b = arb(bs); s.t0 = time.time(); q, c0 = cert2.U(s.b); s.q = q; s.uA = q[1]; s.u = up(q[1]); nl = range(12); s.pre = up((cert2.U(2*s.b)[1]/c0**2)**4)
        s.un = np.array([float(q[n].mid()) for n in nl]); h = arb(1)/2**20
        s.du = np.array([float((q[n]*(arb(n)/s.b-q[1]+(q[n+1]/q[n]))).mid()) for n in nl])     # d/db u_n = u_n (n/b + I_{n+2}/I_{n+1} - I_2/I_1)
        s.ddu = np.array([0.0]*12)
        for n in range(1, 12): r = lambda x: (lambda Q: Q[n]*(arb(n)/x-Q[1]+Q[n+1]/Q[n]))(cert2.U(x)[0]); s.ddu[n] = float(((r(s.b+h)-r(s.b-h))/(2*h)).mid())
        eta = lambda x, m: sum((n+1)**2*cert2.U(x)[0][n] for n in range(m+1, 34)); wm = lambda x: (-x).exp()/cert2.U(x)[1]
        s.ncut = up(8*eta(s.b, NM)/wm(s.b)); s.ncut2 = up(4*eta(2*s.b, NM)/wm(2*s.b)); assert s.ncut2 < 0.1, s.ncut2       # relative error of W and of V^2 from the cut of the face labels
        s6 = lambda x: cert2.hi(sum(cert2.shell('shells2.json', x, None, E, 1) for E in (6, 8, 10, 12))+cert2.tail(x, ('t', 2), 14, 1)); s.s6 = up(s6(s.b))
        ef = max(10., 6+6.2*up(s6(s.b*arb('1.2')))/float(s6(s.b).lower())); s.C1 = ef/float(s.b.mid())+8*(1+s.u); s.C2 = s.C1**2+ef*(1/float(s.b.mid())**2+1)+2     # bounds for derivatives of the tails (SEEDS3, section 3)
        s.L = {p[0]: Lay(*p, bs, NM, exe, tmp) for p in pats}; s.c = s.L['c']
        for L in s.L.values():
            s.prepare(L)
            if L is not s.c: L.V = None
    def K(s, lab): return np.prod(s.un[lab], axis=1)
    def dK(s, lab): K = s.K(lab); return K*sum(s.du[lab[:, l]]/s.un[lab[:, l]] for l in range(lab.shape[1]))
    def ddK(s, lab):
        K = s.K(lab); g = sum(s.du[lab[:, l]]/s.un[lab[:, l]] for l in range(8)); h = sum(s.ddu[lab[:, l]]/s.un[lab[:, l]]-(s.du[lab[:, l]]/s.un[lab[:, l]])**2 for l in range(8)); return K*(g*g+h)
    def prepare(s, L):
        c = s.c; n, A, B, D, v = L.F; ok = L.E[A]+c.E[B] <= L.e; key = A[ok].astype(np.int64)*c.n+B[ok]; pk, inv = np.unique(key, return_inverse=True)
        L.pI, L.pJ = pk//c.n, pk % c.n; L.P = sp.csr_matrix((v[ok], (inv, D[ok])), shape=(len(pk), L.n)); L.KK = s.K(L.lab[L.pI])*s.K(c.lab[L.pJ])
        L.dKK = s.dK(L.lab[L.pI])*s.K(c.lab[L.pJ])+s.K(L.lab[L.pI])*s.dK(c.lab[L.pJ]); L.eps = [np.ones(len(pk)), 1.-2*c.fx[L.pJ], 1.-2*c.fy[L.pJ]]; L.eps.append(L.eps[1]*L.eps[2]); L.Ka = s.K(L.lab)
        L.X = [L.P @ L.V[q] for q in range(4)]                                                # x_II'[a]; [twist in the layer], then the derivative
        # exact norms N(a,I') = int V^2 |a phi_I'|^2 from the table at 2b, for E_a + E_I' <= EM; otherwise sup rho * int V^2 a^2
        L.tau, L.tau0 = [], []; E1 = L.e+2; u = s.u; m = s.pre*(1+s.ncut2)*UP; rho = {0: 1., 2: 16., 4: 260.}
        kall = A.astype(np.int64)*c.n+B; uk, iv = np.unique(kall, return_inverse=True); Q = sp.csr_matrix((v, (iv, D)), shape=(len(uk), L.n)); ua, ub = uk//c.n, uk % c.n
        low4 = c.E[ub] <= 4; Q, ua, ub = Q[low4], ua[low4], ub[low4]; quad = lambda M, T: np.concatenate([np.asarray(M[i:i+1000].multiply(M[i:i+1000] @ T).sum(1)).ravel() for i in range(0, M.shape[0], 1000)])      # row by row <v|T|v>
        for tw in (0, 1):
            NN = m*quad(Q, L.V[6+tw]); g = np.zeros(L.n); g[ua[ub == 0]] = NN[ub == 0]; x2 = (L.X[tw])**2; t = np.zeros(L.n); t0 = np.zeros(L.n)
            for r in (0, 2, 4):
                sm = (c.E[ub] == r); N = np.zeros(L.n); np.add.at(N, ua[sm], NN[sm]); N = np.where(L.E+r <= L.EM, N, rho[r]*g); ex = x2[c.E[L.pJ] == r].sum(0)
                f = (2 if L.name == 'c' else 1)*u**E1; t += f*np.maximum(N*UP-ex, 0); t0 += f*N
            if L.name == 'c': r0 = u**6*s.s6*g; t += r0; t0 += r0
            else:
                n2, A2, B2, D2, v2 = L.G; k2 = A2.astype(np.int64)*L.n+B2; w2, i2 = np.unique(k2, return_inverse=True); Q2 = sp.csr_matrix((v2, (i2, D2)), shape=(len(w2), c.n)); a2, I2 = w2//L.n, w2 % L.n
                N2 = L.dp*m*quad(Q2, c.V[6+tw]); em = int(L.E.min()); best = None; acc = np.zeros(L.n); acc0 = np.zeros(L.n)
                for r in range(em, 7, 2):                                                    # I small, I' large; then both large
                    N = np.zeros(L.n); sm = L.E[I2] == r; np.add.at(N, a2[sm], N2[sm]); N = np.where(L.E+r <= 8, N, (L.E == r).sum()*2.**r*g)
                    if E1-r <= 0: break
                    acc = acc+u**E1*np.maximum(N*UP-x2[L.E[L.pI] == r].sum(0), 0); acc0 = acc0+u**E1*N; rest = u**(r+2)*s.s6*g; cand = (acc+rest, acc0+rest)
                    best = cand if best is None else (np.minimum(best[0], cand[0]), np.minimum(best[1], cand[1]))
                t += best[0]; t0 += best[1]
            L.tau.append(t*UP); L.tau0.append(t0*UP); L.g = getattr(L, 'g', [])+[g]
    def Z(s, m):
        """interval of a = Z_3 (twists m = (xy, xz, yz)) and of its first two derivatives"""
        c = s.c; tw = m[0]; sg = (1.-2*c.fx)**m[1]*(1.-2*c.fy)**m[2]; K, d, dd = s.K(c.lab), s.dK(c.lab), s.ddK(c.lab); V, V1, V2 = c.V[tw], c.V[2+tw], c.V[4+tw]; W = V*V*sg; k = K @ W
        a = float(k @ K); a1 = float(2*(k @ d)+2*(K @ (V*V1*sg) @ K)); a2 = float(2*(k @ dd)+2*(d @ W @ d)+8*(d @ (V*V1*sg) @ K)+2*(K @ ((V1*V1+V*V2)*sg) @ K))
        NN = s.pre*(1+s.ncut2)*UP*np.diag(c.V[6+tw]); E1 = c.EM+2; t = 2*s.u**E1*float(K @ np.maximum(NN-(V*V).sum(0), 0)); t0 = 2*s.u**E1*float(K @ NN); r = s.u**E1*s.s6*s.c.g[tw][0]; t, t0 = (t+r)*UP, (t0+r)*UP
        return (a, t+1e-10+a*s.ncut, a1, s.C1*t0+1e-9, a2, s.C2*t0+1e-8)
    def column(s, Emax):
        """sums over all neutral t with E_t = 4..Emax: sum K W^2, sum K W W', sum K W'^2 with W' = int W Y t (Y = sum of the 24 characters), number of states, and the squared norms of the errors"""
        R = {}; u24 = 24*s.un[1]
        for L in s.L.values():
            ep = sum(L.J); Kp = float(np.prod(s.un[list(L.J)])); a = np.nonzero(L.E <= Emax-ep)[0]; par = L.E[a][:, None]+L.E[a][None, :]
            fx, fy = (L.fx[a][:, None]+L.fx[a][None, :]) % 2, (L.fy[a][:, None]+L.fy[a][None, :]) % 2; KA = L.Ka[a][:, None]*L.Ka[a][None, :]*Kp
            sel = (par+ep <= Emax) & (fx == 0) & (fy == 0); ex, ey = L.ex[a][:, None]+L.ex[a][None, :], L.ey[a][:, None]+L.ey[a][None, :]; key = (ex*100+ey)[sel]; ks, ki = np.unique(key, return_inverse=True)
            for tw in (0, 1):
                X, Y = L.X[tw][:, a], L.X[2+tw][:, a]; t, t0 = L.tau[tw][a], L.tau0[tw][a]
                e0 = L.dp*(KA*(t[:, None]*t[None, :]))[sel]; e1 = L.dp*(2*(s.C1+24*s.u))**2*(KA*(t0[:, None]*t0[None, :]))[sel]
                for z in range(4):
                    w = L.eps[z]*L.KK; W0 = L.dp**.5*(X.T @ (w[:, None]*X)); T = X.T @ (w[:, None]*Y); W1 = L.dp**.5*(X.T @ ((L.eps[z]*L.dKK)[:, None]*X)+T+T.T); W1 = 2*(W1+u24*W0); W0, W1, KS = W0[sel], W1[sel], KA[sel]
                    v = np.stack([np.bincount(ki, y, len(ks)) for y in (KS*W0*W0, KS*W0*W1, KS*W1*W1, np.ones(len(KS)), e0, e1)], 1)*L.mult
                    for k, row in zip(ks, v): q = (tw, z & 1, z >> 1, int(k)//100, int(k) % 100, ep); R[q] = R.get(q, 0)+row
        s.col = R; out = {}
        for m in itertools.product((0, 1), repeat=3):
            for E in range(4, Emax+1, 2):
                r = np.zeros(6)
                for ex in range(0, E+1, 2):
                    for ey in range(0, E-ex+1, 2):
                        e, mm = canon((ex, ey, E-ex-ey), m); r = r+R.get((*mm, *e), 0)
                out[m, E] = r
        return out
    def blocks(s):
        """D[twists][energies of s][energies of t][flux of s] = [sum K_s K_t W_st^2, errors, pairs, sum K_s^2 W_ss^2 part], s without vertical links"""
        c = s.c; D = {}; small = [i for i in range(c.n) if c.E[i] <= 6]; n, A, B, dd, v = c.F
        S = [(i, j) for i in small for j in small if c.E[i]+c.E[j] in (2, 4, 6)]
        for L in s.L.values():
            ep = sum(L.J); Kp = float(np.prod(s.un[list(L.J)])); n, A, B, dd, v = L.F
            for tw in (0, 1):
                XS = {}
                for i in small:                                                               # x_II'[phi_i a]
                    Ei = int(c.E[i]); am = {0: 8, 2: 8, 4: 6, 6: 4}[Ei]
                    if Ei == 6 and ep == 0: continue
                    sm = (B == i) & (L.E[A] <= am); a = np.nonzero(L.E <= min(am, L.EM-Ei))[0]; M = sp.csr_matrix((v[sm], (dd[sm], A[sm])), shape=(L.n, L.n))[:, a]
                    XS[i] = (a, (M.T @ L.X[tw].T).T, {0: 1., 2: 4., 4: 16., 6: 64.}[Ei]*L.tau0[tw][a])
                for i, j in S:
                    Es = int(c.E[i]+c.E[j]); Et = {2: 8, 4: 6, 6: 4}[Es]
                    if Es == 6 and ep == 0: continue
                    (a, Xa, ta), (b, Xb, tb) = XS[i], XS[j]; mE = Et-ep-L.E.min(); ia, ib = np.nonzero(L.E[a] <= mE)[0], np.nonzero(L.E[b] <= mE)[0]; a1, b1 = a[ia], b[ib]
                    fs = (int(c.fx[i]+c.fx[j]) % 2, int(c.fy[i]+c.fy[j]) % 2); par = L.E[a1][:, None]+L.E[b1][None, :]+ep
                    sel = (par <= Et) & (par > 0) & ((L.fx[a1][:, None]+L.fx[b1][None, :]) % 2 == fs[0]) & ((L.fy[a1][:, None]+L.fy[b1][None, :]) % 2 == fs[1])
                    if not sel.any(): continue
                    Kst = float(s.K(c.lab[[i]])[0]*s.K(c.lab[[j]])[0]); KA = (L.Ka[a1][:, None]*L.Ka[b1][None, :])[sel]*Kp*Kst; key = ((L.ex[a1][:, None]+L.ex[b1][None, :])*100+L.ey[a1][:, None]+L.ey[b1][None, :])[sel]; ks, ki = np.unique(key, return_inverse=True)
                    P, Q = Xa[:, ia], Xb[:, ib]; ta1, tb1 = ta[ia], tb[ib]; er = L.dp*(ta1[:, None]*tb1[None, :])[sel]; es = (int(c.ex[i]+c.ex[j]), int(c.ey[i]+c.ey[j]), 0)
                    for z in range(4):
                        W = L.dp**.5*(P.T @ ((L.eps[z]*L.KK)[:, None]*Q)); W2 = W[sel]; v3 = np.stack([np.bincount(ki, y, len(ks)) for y in (KA*W2*W2, KA*er, np.ones(len(KA)))], 1)*L.mult; tz = (tw, z & 1, z >> 1)
                        for k, row in zip(ks, v3): q = (tz, es, (int(k)//100, int(k) % 100, ep), fs); D[q] = D.get(q, 0)+row
                        if ep == 0 and Es in (2, 4):                                          # diagonal element; matrix between single strings
                            el = lambda x, y: (float(W[x, y]), float((ta1[x]*tb1[y])**.5)); at = lambda r, g: int(np.nonzero(r == g)[0][0]); s.diag.setdefault((tz, es, fs), []).append((*el(at(a1, i), at(b1, j)), Kst))
                            if Es == 2 and fs == (1, 0): s.str.setdefault(tz, []).extend(el(at(a1, x), at(b1, y)) for x, y in S if c.E[x]+c.E[y] == 2 and (c.fx[x]+c.fx[y]) % 2 == 1)
        return D
def canon(e, m):
    """permute the axes so that the third energy is the smallest; m = twists of the planes (xy, xz, yz)"""
    d = max(range(3), key=lambda i: (-e[i], i)); return permute(e, m, d)
def permute(e, m, d):
    o = [i for i in range(3) if i != d]+[d]; pl = {(0, 1): m[0], (0, 2): m[1], (1, 2): m[2]}; f = lambda i, j: pl[tuple(sorted((o[i], o[j])))]; return tuple(e[i] for i in o), (f(0, 1), f(0, 2), f(1, 2))
def total(D, m, Es, Et, flux):
    """sum over all pairs (s,t) of one flux sector (flux = 3 numbers), E_s, E_t given; [value, error, pairs]"""
    r = np.zeros(3); en = lambda E: [(x, y, E-x-y) for x in range(0, E+1, 2) for y in range(0, E-x+1, 2)]
    for es in en(Es):
        for et in en(Et):
            for sw in (0, 1):
                a, b = (et, es) if sw else (es, et); done = False
                for d in (2, 1, 0):
                    if a[d] == 0 and b[d] <= 2 and flux[d] == 0 and sum(a) <= 6 and sum(b) <= {2: 8, 4: 6, 6: 4}[sum(a)] and not (sum(a) == 6 and b[d] == 0):
                        a1, mm = permute(a, m, d); b1, _ = permute(b, m, d); f1, _ = permute(flux, m, d); r = r+D.get((mm, a1, b1, f1[:2]), 0); done = True; break
                if done: break
            if not done and all((x > 0 or not f) and (y > 0 or not f) for x, y, f in zip(es, et, flux)): raise ValueError('pair not covered', es, et, flux)
    return r
def main():
    bs, out, exe = sys.argv[1:4]; EC = int(sys.argv[4]) if len(sys.argv) > 4 else 10; bl = int(sys.argv[5]) if len(sys.argv) > 5 else 1; NM = int(sys.argv[6]) if len(sys.argv) > 6 else 8
    os.makedirs(out, exist_ok=True); t = time.time(); S = Slice(bs, exe, out, NM, [('c', (0, 0, 0, 0), 1, 8, 8)] if bl == 2 else PAT); S.diag, S.str = {}, {}; ms = list(itertools.product((0, 1), repeat=3)); mk = lambda m: '%d%d%d' % m
    R = dict(b=bs, NM=NM, EC=EC, ncut=S.ncut, u=S.u, pre=S.pre, Z={mk(m): S.Z(m) for m in ms}); C = S.column(EC) if bl < 2 else {}; R['col'] = {mk(m)+'_%d' % E: [float(x) for x in v] for (m, E), v in C.items()}; R['time_col'] = time.time()-t
    if bl:
        D = S.blocks(); fl = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1)]; R['blk'] = {}
        for m in (ms if bl == 1 else []):
            for f in fl:
                for p in (((4, 4), (4, 6)) if sum(f) == 0 else ((2, 2), (2, 4), (2, 6), (2, 8), (4, 4), (4, 6)) if sum(f) == 1 else ((4, 4), (4, 6))): R['blk']['%s_%s_%d_%d' % (mk(m), mk(f), *p)] = [float(x) for x in total(D, m, *p, f)]
        R['diag'] = {mk(m)+'_%d%d%d_%d%d' % (*e, *f): v for (m, e, f), v in S.diag.items()}; R['str'] = {mk(m): v for m, v in S.str.items()}
    R['time'] = time.time()-t; json.dump(R, open(os.path.join(out, 'sums_%s.json' % bs), 'w'))
    print('b %s: Z_3 %.6f (+- %.1e)' % (bs, *R['Z']['000'][:2]), *(['states %s, column %s, squared errors %s' % ([int(R['col']['000_%d' % E][3]) for E in range(4, EC+1, 2)], ['%.3g' % R['col']['000_%d' % E][0] for E in range(4, EC+1, 2)], ['%.1e' % R['col']['000_%d' % E][4] for E in range(4, EC+1, 2)])] if bl < 2 else []), '%.1f s' % R['time'])
if __name__ == '__main__': main()
