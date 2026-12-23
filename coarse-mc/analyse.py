"""Reads files of twolevel.c. For a set of coarse linear features: T = trace of Sigma^-1 C = sum of correlations of the two slices inside the span.
Weights in momentum space, blocks of side s: 'a' = average over the block, 'c' = value at the block corner (used for loops of smeared links)."""
import sys, glob, numpy as np
def load(files):
    A = []; S = 0; m = 0
    for f in files:
        h = np.fromfile(f, np.int32, 8); ds, n, L, no, nin, nl, nt, V = h; r = np.fromfile(f, np.float32, 2*nt*V*no, offset=32).reshape(no, 2, nt, V).astype(float)
        d = np.fromfile(f, np.float64, offset=32+4*2*nt*V*no); k = nt*nt*V; A.append(r); S = S+(d[:k]+1j*d[k:2*k]).reshape(nt, nt, V)/len(files); m = m+d[2*k:]/len(files)
    A = np.concatenate(A); sh = (n,)*ds; H = np.fft.fftn(A.reshape(A.shape[:3]+sh), axes=tuple(range(3, 3+ds))).reshape(A.shape)/np.sqrt(V)
    return dict(ds=ds, n=n, L=L, nin=nin, nl=nl, nt=nt, V=V, H=H, S=S, m=m)
def weights(D, s, kind):
    n, ds = D['n'], D['ds']; p = 2*np.pi*np.arange(n)/n; one = np.array([np.exp(1j*q*np.arange(s)).mean() for q in p]) if kind == 'a' else np.ones(n)
    w = np.ones(1)
    for _ in range(ds): w = np.multiply.outer(one, w).reshape(-1)                # index p = px + n py + n^2 pz
    return w
def trace(D, sets, s, nb=12, cut=1e-9):
    """sets = list of (types, kind). returns T, its jackknife error, list of eigenvalues at full statistics"""
    n, ds, V = D['n'], D['ds'], D['V']; H, S, m = D['H'], D['S'], D['m']; ty = [(t, k) for tt, k in sets for t in tt]; q = len(ty); idx = [t for t, _ in ty]
    w = np.array([weights(D, s, k) for _, k in ty]); nB = n//s
    pc = np.array([[(v//n**i) % n for i in range(ds)] for v in range(V)]); Pb = sum((pc[:, i] % nB)*nB**i for i in range(ds))
    N = len(H); a = H[:, 0][:, idx]*w; b = H[:, 1][:, idx]*w; Sg = S[np.ix_(idx, idx)]*w[:, None]*w[None].conj()
    mm = np.zeros((q, V), complex); mm[:, 0] = [m[t] for t in idx]; Sg = Sg-mm[:, None]*mm[None].conj()
    G = []                                                                         # G(p) = Sigma_block^-1 at the block momentum of p, applied to C(p)
    for B in range(nB**ds):
        M = Sg[:, :, Pb == B].sum(2); e, v = np.linalg.eigh((M+M.conj().T)/2); g = e > cut*max(e.max(), 1e-300); g &= e > 1e-14; G.append((v[:, g]/e[g])@v[:, g].conj().T)
    G = np.array(G)[Pb]                                                            # V x q x q
    # tr(G C) with C_ab = <a conj(b)> symmetrised; the p=0 part minus product of means
    quad = np.einsum('opA,pBA,opB->op', a.transpose(0, 2, 1), G, b.conj().transpose(0, 2, 1), optimize=True).real
    c = np.array([quad[i::1] for i in [0]])[0]; bl = np.array_split(np.arange(N), min(nb, N))
    def T(sel):
        x = quad[sel].mean(0).sum(); M = (a[sel][:, :, 0].mean(0)+b[sel][:, :, 0].mean(0))/2; return x-(M@G[0].T@M.conj()).real
    full = T(np.arange(N)); jk = np.array([T(np.setdiff1d(np.arange(N), q_)) for q_ in bl]); k = len(bl)
    ev = []
    for B in range(nB**ds):
        z = Pb == B; C = np.einsum('oAp,oBp->AB', a[:, :, z], b[:, :, z].conj())/N; C = (C+C.conj().T)/2
        if B == 0: M = (a[:, :, 0].mean(0)+b[:, :, 0].mean(0))/2; C = C-np.outer(M, M.conj())
        g = G[np.flatnonzero(z)[0]]; ev += list(np.linalg.eigvals(g@C).real)
    return full, np.sqrt((k-1)/k*((jk-full)**2).sum()), np.sort(ev)[::-1]
def standard(D):
    """ds = 3; per level 3 plaquettes, 3 2x2 loops (both contractible, flux 0) and 3 straight winding loops (flux e_i). Flux 0 and flux e_i are orthogonal, so T adds."""
    lv = range(D['nl']); pl = [9*l+t for l in lv for t in range(3)]; l2 = [9*l+3+t for l in lv for t in range(3)]; po = [9*l+6+t for l in lv for t in range(3)]; r = {}
    r['every site, contractible: plaquettes'] = ([([0, 1, 2], 'c')], 1); r['every site, contractible: all operators'] = ([(pl+l2, 'c')], 1)
    r['every site, winding: straight loops'] = ([([6, 7, 8], 'c')], 1); r['every site, winding: all levels'] = ([(po, 'c')], 1)
    for s in [s for s in (2, 3, 4, 6, 8) if D['n'] % s == 0]:
        r['block %d, contractible: plaquette averages' % s] = ([([0, 1, 2], 'a')], s); r['block %d, contractible: averages, all levels' % s] = ([(pl, 'a')], s)
        r['block %d, winding: loop averages' % s] = ([([6, 7, 8], 'a')], s); r['block %d, winding: averages, all levels' % s] = ([(po, 'a')], s)
        if s == 2 and D['nl'] > 1:
            r['block 2, contractible: loops of smeared block links'] = ([(l2[3:], 'c')], 2); r['block 2, winding: loops of smeared block links'] = ([(po[3:], 'c')], 2)
            r['block 2, contractible: averages and block links'] = ([(pl, 'a'), (l2[3:], 'c')], 2); r['block 2, winding: averages and block links'] = ([(po, 'a'), (po[3:], 'c')], 2)
    if D['nt'] > 9*D['nl']:
        k = 9*D['nl']; m = 12*(D['n']-1); wd = list(range(k, k+m)); ch = list(range(k+m, k+m+12))
        r['every site, contractible: all + bent loops'] = ([(pl+l2+ch, 'c')], 1); r['every site, winding: all levels + detours'] = ([(po+wd, 'c')], 1)
    return r
if __name__ == '__main__':
    D = load(sorted(sum([glob.glob(x) for x in sys.argv[1:]], []))); print('n %d L %d outer %d inner %d' % (D['n'], D['L'], len(D['H']), D['nin']))
    if D['ds'] == 1: print('rho = %.5f +- %.5f' % trace(D, [([0], 'c')], 1)[:2])
    else:
        for name, (st, s) in standard(D).items():
            t, e, ev = trace(D, st, s); print('%-52s T %.5f +- %.5f   features %5d  largest %s' % (name, t, e, len(ev), np.round(ev[:4], 4)))
