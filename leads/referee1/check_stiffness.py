# Referee check of STIFFNESS_4D.md: (P1) on random fields, the twist claim (P2), and the classical (b -> infinity) value of the cell
# response H_c(W;X)/b on the closed cell {0..L}^4 for flat walls W.  Floating point.  Run: python3 -I check_stiffness.py
import math, itertools, numpy as np
import scipy.sparse as sp, scipy.sparse.linalg as sl
rng = np.random.default_rng(11); ok = []
def chk(n, c): ok.append(bool(c)); print(("PASS " if c else "FAIL ") + n, flush=True)
def mul(a, b):
    a0, a1, a2, a3 = np.moveaxis(a, -1, 0); b0, b1, b2, b3 = np.moveaxis(b, -1, 0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2, a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0], -1)
inv = lambda a: a*np.array([1, -1, -1, -1.]); haar = lambda *s: (lambda q: q/np.linalg.norm(q, axis=-1, keepdims=True))(rng.normal(size=s+(4,)))
print("A. constants"); c1 = 11/(3*math.pi**2)
print("  c1=%.4f (2/3)c1=%.4f per doubling %.4f; c1 log2=%.4f; 1/pi=%.4f; (10/11)c1=%.4f; b/delta at (2/3)c1: %.4f; (2/3)/pi=%.4f" % (c1, 2*c1/3, 2*c1/3*math.log(2), c1*math.log(2), 1/math.pi, 10*c1/11, 1.5/c1, 2/3/math.pi))
chk("0.3715, 0.2477, 0.1717, 0.2575, 0.318, 0.338, 4.04 as printed", all(abs(x-y) < z for x, y, z in ((c1, .3715, 5e-5), (2*c1/3, .2477, 5e-5), (2*c1/3*math.log(2), .1717, 5e-5), (c1*math.log(2), .2575, 5e-5), (1/math.pi, .318, 5e-4), (10*c1/11, .338, 5e-4), (1.5/c1, 4.0376, 1e-4))))
print("B. (P1): mixed action with U_1=U_2=1 against the sum of bonds, 3 x 4 x 3 x 2 lattice")
U = haar(4, 3, 4, 3, 2); one = np.zeros((3, 4, 3, 2, 4)); one[..., 0] = 1
def mixed(U1, U2):
    L = [U1, U2, U[2], U[3]]; s = 0
    for i in (0, 1):
        for n in (2, 3): s += mul(mul(L[i], np.roll(L[n], -1, i)), mul(inv(np.roll(L[i], -1, n)), inv(L[n])))[..., 0].sum()
    return s
bonds = sum((U[n]*np.roll(U[n], -1, i)).sum() for n in (2, 3) for i in (0, 1))
chk("identity holds", abs(mixed(one, one)-bonds) < 1e-10); chk("PLANTED: identity without U_1=U_2=1 rejected", abs(mixed(U[0], U[1])-bonds) > 1)
print("C. (P2) on the 2 x 2 torus in two dimensions, b=1.5, twist Omega on the direction-1 links crossing one slice")
n = 400000; th = 1.1; Om = np.array([math.cos(th), 0, 0, math.sin(th)]); acc = []
for rep in range(8):
    V = haar(n, 2, 2, 2)                                   # sample, direction, x1, x2
    def plaq(V):
        a, c = V[:, 0], V[:, 1]; return mul(mul(a, np.roll(c, -1, 1)), mul(inv(np.roll(a, -1, 2)), inv(c)))[..., 0]
    W = V.copy(); W[:, 0, 1] = mul(V[:, 0, 1], np.broadcast_to(Om, V[:, 0, 1].shape))
    p, q = plaq(V), plaq(W); w, wt = np.exp(1.5*p.sum((1, 2))), np.exp(1.5*q.sum((1, 2)))
    acc.append([w.mean(), wt.mean(), (w*p[:, 1, 0]).sum()/w.sum(), (wt*p[:, 1, 0]).sum()/wt.sum(), (wt*q[:, 1, 0]).sum()/wt.sum()])
m, e = np.mean(acc, 0), np.std(acc, 0, ddof=1)/math.sqrt(8)
print("  Z=%.4f(%.4f) Z_twisted=%.4f(%.4f); plaquette on the slice: untwisted %.4f(%.4f), twisted theory with the plain plaquette %.4f(%.4f), with the twisted plaquette %.4f(%.4f)" % (m[0], e[0], m[1], e[1], m[2], e[2], m[3], e[3], m[4], e[4]))
chk("Z unchanged by the twist", abs(m[1]-m[0]) < 4*math.hypot(e[0], e[1])); chk("observable built from the twisted links unchanged", abs(m[4]-m[2]) < 4*math.hypot(e[2], e[4]))
chk("PLANTED (the text as printed) 'all gauge-invariant expectations equal' rejected", abs(m[3]-m[2]) > 10*math.hypot(e[2], e[3]))
print("D. classical cell response q(X) = min over interior links of sum over plaquettes |dA|^2, one colour; walls: all links in the 8 faces")
def cell(L):
    n = L+1; idx = {}; pts = list(itertools.product(range(n), repeat=4))
    for x in pts:
        for mu in range(4):
            if x[mu] < L: idx[(x, mu)] = len(idx)
    wall = np.zeros(len(idx), bool)
    for (x, mu), i in idx.items(): wall[i] = any(x[k] in (0, L) for k in range(4) if k != mu)
    ro, co, va, np_ = [], [], [], 0; typ = []
    up = lambda x, m: x[:m]+(x[m]+1,)+x[m+1:]
    for x in pts:
        for m1 in range(4):
            for m2 in range(m1+1, 4):
                if x[m1] < L and x[m2] < L:
                    ls = [idx[(x, m1)], idx[(up(x, m1), m2)], idx[(up(x, m2), m1)], idx[(x, m2)]]
                    ro += [np_]*4; co += ls; va += [1, 1, -1, -1]; typ.append(all(wall[l] for l in ls)); np_ += 1
    D = sp.csr_matrix((va, (ro, co)), shape=(np_, len(idx))); return idx, wall, D, np.array(typ)
def q(L, A, idx, wall, D, typ, inner):
    M = D[~typ] if inner else D
    K = (M.T@M).tocsr(); I = np.where(~wall)[0]; B = np.where(wall)[0]
    rhs = -K[I][:, B]@A[B]; x, info = sl.cg(K[I][:, I], rhs, rtol=1e-12, atol=0, maxiter=5000); F = A.copy(); F[I] = x
    direct = np.abs(M[:, B])@np.abs(A[B]); return float((M@F)@(M@F)), float((direct**2).sum())
tab = {}
for L in (2, 3, 4, 5, 6, 8):
    C = cell(L); idx, wall, D, typ = C; const, alt = np.zeros(len(idx)), np.zeros(len(idx)); rnd = np.zeros((4, len(idx)))
    sg = {x: rng.normal(size=(4, 3)) for x in itertools.product(range(L+1), repeat=4)}
    for (x, mu), i in idx.items():
        if mu == 1:
            a = x[0]-L/2; const[i] = a; alt[i] = a*(-1)**(x[0]+x[1]+1+x[2]+x[3]); v = sg[(x[0], x[1]+1, x[2], x[3])][0]; rnd[:3, i] = a*v/np.linalg.norm(v)
    row = []
    for inner in (True, False):
        N, dc = q(L, const, *C, inner); al, _ = q(L, alt, *C, inner); rn = sum(q(L, rnd[k], *C, inner)[0] for k in range(3)); row += [N, al/N, rn/N, dc/N]
    tab[L] = row
    print("  L=%d | interior plaquettes: N_L=%.2f, sign-changing gauge %.2f, random gauge %.2f, bound of (P3) %.2f | all plaquettes: N_L=%.2f, %.2f, %.2f, %.2f" % ((L,)+tuple(row)), flush=True)
chk("constant shape: N_L = number of (1,2) plaquettes counted, all-plaquette case (L^2 (L+1)^2)", all(abs(tab[L][4]-L*L*(L+1)**2) < 1e-6 for L in tab))
chk("PLANTED (warning (a) turned round) 'the ratio H_c(W;X)/(b N_L) stays bounded over flat walls W' rejected: it grows with L", all(tab[b][k] > tab[a][k] for a, b in ((3, 4), (4, 6), (6, 8)) for k in (1, 2, 5, 6)) and tab[8][5] > 1.8*tab[4][5]*.9)
chk("PLANTED '(P3) gives h <= C for all L' rejected: the bound grows with L", tab[8][7] > 1.7*tab[4][7]*.9 and tab[8][3] > tab[4][3])
print("SUMMARY %d of %d" % (sum(ok), len(ok)))
