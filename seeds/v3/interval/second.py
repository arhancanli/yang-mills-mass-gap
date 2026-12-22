# Second program for the overlap sums of the slice 2^3: tables of second.c, sums and tails written from the text of ../SEEDS3.md (sections 2, 3).  No code of slice3.py, layer.c or islice.py.
# Double precision with the allowance 1e-9 (it confirms the enclosures of islice.py; the proof of the rounding errors is in islice.py).
# The column of the closed pattern is summed in another order: Gram matrices of the bond states first, no overlap W_0t is formed.
# usage: second.py b outdir second.so mode NM [plant | drop]     mode 1: column to E = 10 and all blocks; mode 2: doubled coupling (Z_3 and diagonal elements)
import sys, os, json, time, itertools, ctypes
import numpy as np, scipy.sparse as sp
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', '..', 'v2')); _a = sys.argv; sys.argv = ['x']; import check2 as C2; sys.argv = _a
mp.mp.dps = 40; AL = 1+1e-9; VP = ctypes.c_void_p; ptr = lambda a: a.ctypes.data_as(VP)
def ratios(b, n):
    """(u, u', u'') for u = I_{n+1}(b)/I_1(b), from I_v' = (I_{v-1}+I_{v+1})/2"""
    I = lambda v: mp.besseli(abs(v), b); f = lambda v: (I(v), (I(v-1)+I(v+1))/2, (I(v-2)+2*I(v)+I(v+2))/4); N, D = f(n+1), f(1); u = N[0]/D[0]; u1 = (N[1]-u*D[1])/D[0]; return u, u1, (N[2]-2*u1*D[1]-u*D[2])/D[0]
class Lib:
    def __init__(s, so, plant):
        s.L = ctypes.CDLL(so); s.L.mkset.restype = VP; s.L.products.restype = ctypes.c_long; s.L.setup(2, 2, plant)
    def mk(s, J, E): h = VP(s.L.mkset((ctypes.c_int*4)(*J), E)); n = s.L.nstates(h); l = np.zeros((n, 8), 'u1'); q = np.zeros(n, 'i4'); s.L.labels(h, ptr(l), ptr(q)); return Set(h, n, l.astype(int), J)
    def fuse(s, A, B, D, X, ES=99, sym=False):
        o = np.zeros((A.n, B.n, X.shape[1])); s.L.fuse(A.h, B.h, D.h, ptr(X), X.shape[1], ES, 0, int(sym), ptr(o))
        if sym:
            for p in range(X.shape[1]): m = np.tril(o[:, :, p]); o[:, :, p] = m+np.tril(m, -1).T
        return o
    def prod(s, A, B, D, ES, EB=99):
        n = s.L.products(A.h, B.h, D.h, ES, EB, None, None, None, None); i, j, k = (np.zeros(n, 'i4') for _ in range(3)); v = np.zeros(n); s.L.products(A.h, B.h, D.h, ES, EB, ptr(i), ptr(j), ptr(k), ptr(v)); return i, j, k, v
class Set:
    def __init__(s, h, n, l, J): s.h, s.n, s.l, s.J = h, n, l, J; s.ex, s.ey = l[:, :4].sum(1), l[:, 4:].sum(1); s.E = s.ex+s.ey; s.fl = (l[:, 0]+l[:, 2]) % 2+2*((l[:, 4]+l[:, 5]) % 2)      # flux through the sections x = 0 and y = 0
def twist(m, o):                                                         # twists (xy, xz, yz) after the axes are renamed; o = old names of the new x, y, z
    t = {frozenset((0, 1)): m[0], frozenset((0, 2)): m[1], frozenset((1, 2)): m[2]}; return t[frozenset(o[:2])], t[frozenset((o[0], o[2]))], t[frozenset(o[1:])]
SIGN = np.array([[(-1.)**((z & 1)*(f & 1)+(z >> 1)*(f >> 1)) for f in range(4)] for z in range(4)])
TW = list(itertools.product((0, 1), repeat=3)); name = lambda t: ''.join(map(str, t))
def main():
    bs, out, so, mode, NM = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]); plant = int('plant' in sys.argv); drop = 'drop' in sys.argv; t0 = time.time(); os.makedirs(out, exist_ok=True); b = mp.mpf(bs); lib = Lib(so, plant); EC = 10 if mode == 1 else 8
    r = [ratios(b, n) for n in range(16)]; r2 = [ratios(2*b, n)[0] for n in range(40)]; un, du, dd = (np.array([float(x[k]) for x in r]) for k in range(3)); u = un[1]; W = np.array([[[float((n+1)*(r[n][k] if k < 3 else r2[n])) for n in range(NM+1)] for k in range(4)]])
    c0 = lambda x: 2*mp.besseli(1, x)/x; pre = float((c0(2*b)/c0(b)**2)**4); eta = lambda x: sum((n+1)**2*mp.besseli(n+1, x)/mp.besseli(1, x) for n in range(NM+1, NM+30)); ncut = float(8*eta(b)*c0(b)*mp.exp(b))*AL; nc2 = float(4*eta(2*b)*c0(2*b)*mp.exp(2*b))*AL; pre *= (1+nc2)*AL
    s6 = lambda x: float(C2.top(sum((C2.tabsum(C2.TAB.t2, x, E, 1) for E in (6, 8, 10, 12)), C2.I(0))+C2.rest(x, 2, 14, 1)).b); S6 = s6(mp.iv.mpf(bs)); ef = max(10., 6+6.2*s6(mp.iv.mpf(bs)*mp.iv.mpf('1.2'))/(S6*(1-1e-6))); fb = float(b); c1 = ef/fb+8*(1+u); c2 = c1**2+ef*(1/fb**2+1)+2
    K = lambda S: np.prod(un[S.l], axis=1); LG = lambda S: (du/un)[S.l].sum(1); u24 = 24*u
    D = lib.mk((0, 0, 0, 0), 2*EC); X = np.zeros((D.n, 8)); lib.L.xvec(D.h, NM, 1, ptr(W), ptr(X)); C = lib.mk((0, 0, 0, 0), EC); VC = lib.fuse(C, C, D, X, sym=True); Kc = K(C); print('  closed networks to E = %d: %d, table %d x %d, %.0f s' % (2*EC, D.n, C.n, C.n, time.time()-t0), flush=True)
    R = {'b': bs, 'NM': NM, 'EC': EC, 'ncut': ncut, 'Z': {}, 'col': {}, 'blk': {}, 'str': {}, 'diagsum': {}}; col = {}; blk = {}; dsum = {}
    # Z_3 and derivatives
    g0 = pre*max(VC[0, 0, 6], VC[0, 0, 7]); l1, l2 = LG(C), ((dd/un-(du/un)**2)[C.l]).sum(1); d1, d2 = Kc*l1, Kc*(l1**2+l2); u12 = u**(EC+2)
    for m in TW:
        V, V1, V2 = (VC[:, :, 2*k+m[0]] for k in range(3)); s = SIGN[m[1]+2*m[2]][C.fl]; H0, H1, H2 = V*V*s, 2*V*V1*s, 2*(V1*V1+V*V2)*s; q = lambda x, H, y: float(np.einsum('i,ij,j', x, H, y, optimize=True))
        nn = pre*np.diag(VC[:, :, 6+m[0]])*AL; ta = u12*(2*float(Kc @ np.maximum(nn-(V*V).sum(0), 0))+S6*g0)*AL; tb = u12*(2*float(Kc @ nn)+S6*g0)*AL
        z = q(Kc, H0, Kc); R['Z'][name(m)] = (z, ta+1e-10+z*ncut, q(Kc, H1, Kc)+2*q(d1, H0, Kc), c1*tb+1e-9, q(Kc, H2, Kc)+4*q(d1, H1, Kc)+2*q(d2, H0, Kc)+2*q(d1, H0, d1), c2*tb+1e-8)
    # patterns of vertical links in one bond: outer spins at the sites, number of images, largest E of a, cut e of E_I + E_I'
    for J, mult, EM, e in [((0, 0, 0, 0), 1, EC, 8), ((1, 1, 0, 0), 4, 7, 7), ((1, 0, 1, 0), 4, 7, 7), ((1, 0, 0, 1), 4, 8, 8), ((2, 0, 0, 0), 8, 8, 8)][:5 if mode == 1 else 1]:
        if drop and max(J) == 2: continue
        ep = sum(J); closed = ep == 0; dj = float(np.prod([j+1 for j in J])); A = C if closed else lib.mk(J, EM); V = VC if closed else lib.fuse(A, A, D, X, sym=True); Ka = K(A)*np.prod(un[list(J)]); Kb = K(A)
        i, j, k, v = lib.prod(A, C, A, EM); Ei, Ej = A.E[i], C.E[j]; w = Ei+Ej <= e; key = i.astype('i8')*C.n+j; pk, pi = np.unique(key[w], return_inverse=True); I, I1 = pk//C.n, pk % C.n; F = sp.csr_matrix((v[w], (pi, k[w])), shape=(len(pk), A.n)); x = [F @ V[:, :, p] for p in range(4)]; kk = Kb[I]*Kc[I1]; dk = kk*(LG(A)[I]+LG(C)[I1]); fP = A.fl[I]^C.fl[I1]; f1 = C.fl[I1]
        # tails (section 3): int V^2 |a phi_I'|^2 from the table at 2b
        nrm = lambda Q, T: np.concatenate([np.asarray(Q[a:a+400].multiply(Q[a:a+400] @ T).sum(1)).ravel() for a in range(0, Q.shape[0], 400)]); tau = []; tau0 = []; ue = u**(e+2)
        if not closed: a_, i_, k_, v_ = lib.prod(A, A, C, 8)
        for tw in (0, 1):
            g = pre*np.diag(V[:, :, 6+tw]); X2 = x[tw]**2; t = np.zeros(A.n); tt = np.zeros(A.n)
            for q, sup in ((0, 1.), (2, 16.), (4, 196.)):                               # sup of the sum of phi^2 over the states with E = 2, 4 of a layer: 4 x 4; 16+36+32+64+48
                s = Ej == q; ky, r_ = np.unique(key[s], return_inverse=True); N = pre*np.bincount(ky//C.n, nrm(sp.csr_matrix((v[s], (r_, k[s])), shape=(len(ky), A.n)), V[:, :, 6+tw]), A.n); N = np.where(A.E+q <= EM, N, sup*g)*AL; t += (1+closed)*ue*np.maximum(N-X2[C.E[I1] == q].sum(0), 0); tt += (1+closed)*ue*N
            if closed: t += u**6*S6*g; tt += u**6*S6*g
            else:
                acc = acc0 = 0.; best = None
                for q in range(int(A.E.min()), 7, 2):
                    s = A.E[i_] == q; ky = a_[s].astype('i8')*A.n+i_[s]; ky, r_ = np.unique(ky, return_inverse=True); N = pre/dj*np.bincount(ky//A.n, nrm(sp.csr_matrix((v_[s], (r_, k_[s])), shape=(len(ky), C.n)), VC[:, :, 6+tw]), A.n) if len(ky) else 0*g; N = np.where(A.E+q <= 8, N, (A.E == q).sum()*2.**q*g)*AL
                    acc = acc+ue*np.maximum(N-X2[A.E[I] == q].sum(0), 0); acc0 = acc0+ue*N; y = u**(q+2)*S6*g; best = (acc+y, acc0+y) if best is None else (np.minimum(best[0], acc+y), np.minimum(best[1], acc0+y))
                t += best[0]; tt += best[1]
            tau.append(t*AL); tau0.append(tt*AL)
        if mode == 1:
            for tw, f in itertools.product((0, 1), range(4)):                              # column
                P = np.nonzero(fP == f)[0]; a = np.nonzero((A.fl == f) & (A.E <= EC-ep-A.E.min()))[0]
                if not len(a): continue
                cl = A.ex[a]*100+A.ey[a]; a = a[np.argsort(cl, kind='stable')]; cl = A.ex[a]*100+A.ey[a]; gs, st = np.unique(cl, return_index=True); en = np.append(st[1:], len(a)); XA, YA = x[tw][np.ix_(P, a)], x[2+tw][np.ix_(P, a)]; wa = Ka[a]; wb = Kb[a]; bsum = lambda y: np.add.reduceat(y, st); eA = bsum(wa*tau[tw][a]), bsum(wa*tau0[tw][a]); eB = bsum(wb*tau[tw][a]), bsum(wb*tau0[tw][a])
                for z in range(4):
                    sg = SIGN[z][f1[P]]; Z2 = (sg*kk[P])[:, None]*XA; Z1 = (sg*dk[P])[:, None]*XA+(sg*kk[P])[:, None]*YA+u24*Z2; rows = []
                    if closed:
                        for q0, q1 in zip(st, en): Xq, Yq = XA[:, q0:q1], YA[:, q0:q1]; Gx, Gm, Gy = (Xq*wa[q0:q1]) @ Xq.T, (Xq*wa[q0:q1]) @ Yq.T, (Yq*wa[q0:q1]) @ Yq.T; T1, T2 = Gx @ Z1+Gm @ Z2, Gx @ Z2; rows.append([bsum(wb*y) for y in ((Z2*T2).sum(0), (Z2*T1).sum(0), (Z1*T1).sum(0)+(Z2*(Gm.T @ Z1+Gy @ Z2)).sum(0))])
                    else: W0 = XA.T @ Z2; Wh = XA.T @ Z1+YA.T @ Z2; q = [np.add.reduceat(bsum(wa[:, None]*y*wb), st, 1) for y in (W0*W0, W0*Wh, Wh*Wh)]; rows = [[y[h] for y in q] for h in range(len(gs))]
                    for h, ga in enumerate(gs):
                        for h2, gb in enumerate(gs):
                            ky = (tw, z & 1, z >> 1, int(ga//100+gb//100), int(ga % 100+gb % 100), ep)
                            if sum(ky[3:]) <= EC: q = rows[h]; col[ky] = col.get(ky, 0)+mult*dj*np.array([q[0][h2], 2*q[1][h2], 4*q[2][h2], (en[h]-st[h])*(en[h2]-st[h2])/dj, eA[0][h]*eB[0][h2], (2*(c1+u24))**2*eA[1][h]*eB[1][h2]])
        # blocks: columns (i, a) = phi_i a, i closed with E <= 6
        am = {0: 8, 2: 8, 4: 6, 6: 4}; i, a, k, v = lib.prod(C, A, A, EM); w = (C.E[i] <= (4 if closed else 6)) & (A.E[a] <= np.array([am.get(int(q), 0) for q in C.E])[i]); i, a, k, v = i[w], a[w], k[w], v[w]; ky, r_ = np.unique(i.astype('i8')*A.n+a, return_inverse=True); ri, ra = ky//A.n, ky % A.n; F = sp.csr_matrix((v, (r_, k)), shape=(len(ky), A.n)); fl = C.fl[ri]^A.fl[ra]; sup = 2.**C.E[ri]
        for f in range(4):
            q = np.nonzero(fl == f)[0]; P = np.nonzero(fP == f)[0]; g = np.stack([C.ex[ri[q]], C.ey[ri[q]], C.fl[ri[q]], A.ex[ra[q]], A.ey[ra[q]], A.fl[ra[q]]], 1)
            if not len(q): continue
            o = np.lexsort(g.T[::-1]); q, g = q[o], g[o]; gs, st = np.unique(g, axis=0, return_index=True); o = np.argsort(st); gs, st = gs[o], st[o]; Kq = Kc[ri[q]]*Kb[ra[q]]; cnt = np.diff(np.append(st, len(q))); G = [tuple(int(y) for y in h) for h in gs]; pairs = []
            for h, h2 in itertools.product(range(len(G)), repeat=2):
                p, p2 = G[h], G[h2]; es = (p[0]+p2[0], p[1]+p2[1]); et = (p[3]+p2[3], p[4]+p2[4], ep); Es, Et = sum(es), sum(et)
                if Es in (2, 4, 6) and 0 < Et <= {2: 8, 4: 6, 6: 4}[Es] and not (Es == 6 and closed): pairs.append((h, h2, es, et, p[2]^p2[2]))
            at = {(int(ri[y]), int(ra[y])): n for n, y in enumerate(q)}
            for tw in (0, 1):
                Y = (F[q] @ x[tw][P].T).T; tq = np.add.reduceat(Kq*sup[q]*tau0[tw][ra[q]], st); Wf = [Y[f1[P] == h].T @ (kk[P][f1[P] == h][:, None]*Y[f1[P] == h]) for h in range(4)]
                for z in range(4):
                    W = sum(SIGN[z][h]*Wf[h] for h in range(4)); S = np.add.reduceat(np.add.reduceat(Kq[:, None]*W*W*Kq, st, 0), st, 1); nz = np.prod(un[list(J)]); tz = (tw, z & 1, z >> 1)
                    for h, h2, es, et, fs in pairs: ky = (tz, es, et, fs); blk[ky] = blk.get(ky, 0)+mult*np.array([dj*nz*S[h, h2], dj*nz*tq[h]*tq[h2], cnt[h]*cnt[h2]])
                    if closed:                                                                 # diagonal elements, summed over classes of states; matrix between single strings of flux x
                        small = [y for y in range(C.n) if C.E[y] <= 4]
                        if f == 0:
                            for y, y2 in itertools.product(small, repeat=2):
                                if C.E[y]+C.E[y2] in (2, 4): ky = name(tz)+'_%d%d0_%d%d' % (C.ex[y]+C.ex[y2], C.ey[y]+C.ey[y2], (C.fl[y]^C.fl[y2]) & 1, (C.fl[y]^C.fl[y2]) >> 1); dsum[ky] = dsum.get(ky, 0)+W[at[y, y], at[y2, y2]]
                        s = [y for y in small if C.E[y] == 2 and C.fl[y] == 1]; ss = [(y, 0) for y in s]+[(0, y) for y in s]; M = R['str'].setdefault(name(tz), [None]*16)
                        for n1, (y, y2) in enumerate(ss):
                            for n2, (p, p2) in enumerate(ss):
                                if (y, p) in at: tq1 = lambda a, b: 2.**C.E[a]*tau0[tw][b]; M[4*n1+n2] = (float(W[at[y, p], at[y2, p2]]), float((tq1(y, p)*tq1(y2, p2))**.5))
        print('  outer spins %s: %d states, %d pairs, %.0f s' % (name(J), A.n, len(pk), time.time()-t0), flush=True)
    R['diagsum'] = {k: float(v) for k, v in dsum.items()}
    vec = lambda E: [(p, q, E-p-q) for p in range(0, E+1, 2) for q in range(0, E-p+1, 2)]
    if mode == 1:
        for m, E in itertools.product(TW, (4, 6, 8, 10)):                                # the axis with the smallest energy (0 or 2) is taken as the vertical one
            s = np.zeros(6)
            for v in vec(E): d = min(range(3), key=lambda q: v[q]); o = [q for q in range(3) if q != d]+[d]; s = s+col.get((*twist(m, o), v[o[0]], v[o[1]], v[d]), np.zeros(6))
            R['col'][name(m)+'_%d' % E] = [float(y) for y in s]
        def block(m, Es, Et, f):
            s = np.zeros(3)
            for vs, vt in itertools.product(vec(Es), vec(Et)):
                hit = False
                for (p, q), d in itertools.product(((vs, vt), (vt, vs)), range(3)):          # one of the two states without links along d
                    o = [h for h in range(3) if h != d]+[d]; ky = (twist(m, o), (p[o[0]], p[o[1]]), (q[o[0]], q[o[1]], q[d]), f[o[0]]+2*f[o[1]])
                    if p[d] == 0 and f[d] == 0 and q[d] <= 2 and sum(p) <= 6 and sum(q) <= {2: 8, 4: 6, 6: 4}[sum(p)] and not (sum(p) == 6 and q[d] == 0): s = s+blk.get(ky, np.zeros(3)); hit = True; break
                assert hit or any(f[h] and (vs[h] == 0 or vt[h] == 0) for h in range(3)), 'pair not covered'
            return [float(y) for y in s]
        for m, f in itertools.product(TW, [f for f in TW if sum(f) < 3]):
            for p in {0: ((4, 4), (4, 6)), 1: ((2, 2), (2, 4), (2, 6), (2, 8), (4, 4), (4, 6)), 2: ((4, 4), (4, 6))}[sum(f)]: R['blk']['%s_%s_%d_%d' % (name(m), name(f), *p)] = block(m, *p, f)
    R['time'] = time.time()-t0; json.dump(R, open(os.path.join(out, 'second_%s.json' % bs), 'w')); print('b %s: Z_3 %.12f, %s, recoupling numbers %d, %.0f s' % (bs, R['Z']['000'][0], 'column '+' '.join('%.6g (%d states)' % (R['col']['000_%d' % E][0], R['col']['000_%d' % E][3]) for E in (4, 6, 8, 10)) if mode == 1 else 'doubled coupling', lib.L.count9(), R['time']), flush=True)
if __name__ == '__main__': main()
