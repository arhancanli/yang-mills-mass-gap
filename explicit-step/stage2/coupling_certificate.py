# Certificate for Lemma B, Lemma C1 and Theorem D of STAGE2.md: exact rational matrices, LDL^T in ball arithmetic (python-flint).
# Variables of one closed 4-cell: y_i (8 spokes, class 4), Y_ij (48 links of the 8 faces, class 3).  Forms act as (56 x 56) x 1_3.
import itertools, json, os, sys, time
from flint import arb, ctx, fmpq
ctx.prec = 120
t0 = time.time(); ok = True; U = 2**24
def claim(name, good, planted=False):
    global ok
    good = bool(good) != planted; ok &= good
    print(('PASS' if good else 'FAIL') + (' [planted, must be refused] ' if planted else ' ') + name, flush=True)
n = 8; N = 56
E = [(i, j) for i in range(n) for j in range(i+1, n) if i//2 != j//2]
L = [(i, j) for i in range(n) for j in range(n) if i//2 != j//2]; lid = {l: 8+k for k, l in enumerate(L)}
F = [(i, j, k) for i in range(n) for j in range(n) for k in range(j+1, n) if i//2 not in (j//2, k//2) and j//2 != k//2]
print('plaquettes: S4', len(E), ' S3 on the 8 faces', len(F), ' class-3 links', len(L))
loc4 = [[i, j, lid[i, j], lid[j, i]] for (i, j) in E]; loc3 = [[lid[i, j], lid[i, k]] for (i, j, k) in F]
# S'' = c A + v.B ; A = |D z|^2 ; v.B = sum_ab K_ab v.(z_a x z_b)
D4 = [1, -1, 1, -1]; A4 = [[a*b for b in D4] for a in D4]; A3 = [[1, -1], [-1, 1]]; K3 = [[0, 1], [-1, 0]]
K4 = [[0]*4 for _ in range(4)]
for a, b, c in ((0, 2, 1), (0, 3, 1), (1, 2, -1), (1, 3, -1), (0, 1, 1), (2, 3, 1)): K4[a][b] += c; K4[b][a] -= c
# orbits of the hyperoctahedral group on pairs of variables (same enumeration as the solver)
grp = []
for p in itertools.permutations(range(4)):
    for f in itertools.product((0, 1), repeat=4):
        g = [2*p[i//2]+((i % 2) ^ f[i//2]) for i in range(n)]; grp.append(g+[lid[g[i], g[j]] for (i, j) in L])
orb = [[-1]*N for _ in range(N)]; no = 0
for a in range(N):
    for b in range(a, N):
        if orb[a][b] < 0:
            for g in grp: orb[g[a]][g[b]] = no; orb[g[b]][g[a]] = no
            no += 1
def posdef(M):                                # LDL^T in balls; every pivot certified > 0 proves M > 0
    m = len(M); A = [[arb(M[i][j]) for j in range(i+1)] for i in range(m)]
    for k in range(m):
        if not (A[k][k] > 0): return False
        for i in range(k+1, m):
            if M[i] is None: continue
            c = A[i][k]/A[k][k]
            if c == 0: continue
            for j in range(k+1, i+1): A[i][j] = A[i][j] - c*A[j][k]
    return True
def Zmat(sol, h, kap, kapy):                  # Q0 - h M - sum w T - kap |Y|^2 - kapy |y|^2  on  sum y = 0, sum_j Y_ij = 0
    Z = [[-h*fmpq(sol['m'][orb[a][b]], U) for b in range(N)] for a in range(N)]
    for locs, A, T, w in ((loc4, A4, sol['T4'], fmpq(1)), (loc3, A3, sol['T3'], fmpq(1, 2))):
        for ix in locs:
            for a, x in enumerate(ix):
                for b, y in enumerate(ix): Z[x][y] += w*(fmpq(A[a][b])-fmpq(T[a][b], U))
    for a in range(N): Z[a][a] -= kapy if a < 8 else kap
    H = [{i: 1, 7: -1} for i in range(7)]
    for i in range(n):
        js = [j for j in range(n) if j//2 != i//2]; H += [{lid[i, j]: 1, lid[i, js[-1]]: -1} for j in js[:-1]]
    return [[sum((p*q*Z[a][b] for a, p in r.items() for b, q in s.items()), fmpq(0)) for s in H] for r in H]
def edge_block(sol, ix, A, K, T, G, kfac=1):  # [[T, K+G], [., 2(M-A)+T]] > 0
    q = len(ix); m = q+N; B = [[fmpq(0)]*m for _ in range(m)]
    for a in range(N):
        for b in range(N): B[a][b] = 2*fmpq(sol['m'][orb[a][b]], U)
    for a in range(q):
        for b in range(q):
            B[ix[a]][ix[b]] += fmpq(T[a][b], U)-2*A[a][b]; B[N+a][N+b] = fmpq(T[a][b], U)
            B[N+a][ix[b]] = kfac*fmpq(K[a][b])+fmpq(G[a][b], U); B[ix[b]][N+a] = B[N+a][ix[b]]
    return B                                  # big block first: LDL order y, Y, then the local copy
data = json.load(open(os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), 'lmi_solution.json')))['sol']
def Mpos(sol): return posdef([[fmpq(sol['m'][orb[a][b]], U) for b in range(N)] for a in range(N)])
def lemmaB(key, h, two_kap, kapy=fmpq(1, 200)):
    s = data[key]; good = Mpos(s) and posdef(Zmat(s, h, two_kap/2, kapy))
    for locs, A, K, T, G in ((loc4, A4, K4, 'T4', 'G4'), (loc3, A3, K3, 'T3', 'G3')):
        for t in locs:
            if not good: return False
            good = posdef(edge_block(s, t, A, K, s[T], s[G]))
    return good
claim("G_c <= 1/10 : G_c'' >= (2.89/2)|Y|^2 + |y|^2/200", lemmaB('0.1', fmpq(1, 10), fmpq(289, 100)))
claim("G_c <= 0.22 : G_c'' >= (2.06/2)|Y|^2 + |y|^2/200", lemmaB('0.22', fmpq(22, 100), fmpq(206, 100)))
claim("G_c <= 1/2  : G_c'' >= (0.19/2)|Y|^2 + |y|^2/200", lemmaB('0.5', fmpq(1, 2), fmpq(19, 100)))
claim("G_c <= 0.22 with 2 kappa = 2.10", posdef(Zmat(data['0.22'], fmpq(22, 100), fmpq(21, 20), fmpq(1, 200))), True)
claim("G_c <= 0.55 with 2 kappa = 0.19", posdef(Zmat(data['0.5'], fmpq(55, 100), fmpq(19, 200), fmpq(1, 200))), True)
s = data['0.22']; claim("cross term K taken 5/4 too large", posdef(edge_block(s, loc4[0], A4, K4, s['T4'], s['G4'], fmpq(5, 4))), True)
import numpy as np                            # second method: smallest eigenvalues in floating point
fl = lambda B: min(np.linalg.eigvalsh(np.array([[float(x.p)/float(x.q) for x in r] for r in B])))
for key, hh, tk in (('0.1', fmpq(1, 10), fmpq(289, 100)), ('0.22', fmpq(22, 100), fmpq(206, 100)), ('0.5', fmpq(1, 2), fmpq(19, 100))):
    s = data[key]; e = [fl(Zmat(s, hh, tk/2, fmpq(1, 200)))]+[min(fl(edge_block(s, t, A, K, s[T], s[G])) for t in locs) for locs, A, K, T, G in ((loc4, A4, K4, 'T4', 'G4'), (loc3, A3, K3, 'T3', 'G3'))]
    claim('  h = %s: smallest eigenvalues (numpy) of Z, S4 blocks, S3 blocks: %.1e %.1e %.1e' % ((hh,)+tuple(e)), min(e) > 0)
print('  %.0f s' % (time.time()-t0))
# ---- Lemma C1 (connected): constants
def nu3(r): return 5-r*r-(1+r**4).sqrt()-arb(3).sqrt()*r        # Theorem 2 of STEP.md, d = 3, m = r^2
def cover(c, S, k=4000):                                         # c nu3(m) >= 4 (1 - m/S) for 0 <= m <= S
    top = float(S)**.5*1.0001
    for i in range(k):
        r = arb(top*(i+.5)/k, top*.51/k)
        if not (arb(c)*nu3(r)-4*(1-r*r/arb(S)) > 0): return False
    return True
h = fmpq(22, 100); c1 = fmpq(103, 100)
claim('sigma_f <= 1.03 S_3(f)/2 for S_3(f) <= 0.44', cover(c1, 2*h))
claim('same with 1.02', cover(fmpq(102, 100), 2*h), True)
sig = c1*h; zb = (1-arb(sig)/6).sqrt(); fac = 2/(1+zb); rho2 = 1-fac*arb(sig)/4
def hull(lam, k=6000):                       # lam^2 - lam delta - tau >= 0 for all mu = m/S in [0,1], S <= 2h
    lam = arb(lam)
    for i in range(k):
        r = arb((i+.5)/k, .51/k); mu = r*r; one = arb.max(1-mu, arb(0)); tau = 4*fac*one/nu3(r*arb(2*h).sqrt()); dl = arb.max(tau-one, arb(0))
        if not (lam*lam-lam*dl-tau > 0): return False
    return True
claim('path: lam = 1.07 covers tau(mu), delta(mu) for every ratio mu = m_f/S_3(f)', hull(fmpq(107, 100)))
claim('path with lam = 1.05', hull(fmpq(105, 100)), True)
top = arb(h)*(1+arb(fmpq(107, 100)))/rho2
claim('path bound: G_c <= %s < 1/2 along the path, from G_c <= 0.22' % top.str(5, radius=False), top < arb(fmpq(1, 2)))
# ---- Theorem D: excluded probability (chessboard)
def lzeta(x): x = arb(x); return (2*x.bessel_i(arb(1))/x*(-x).exp()).log()
def leps(b, h, Nc, xup=6):             # log of the bound (T) in STAGE2.md
    b = fmpq(b); b0 = fmpq(81, 2)/h; m = 21*Nc-3
    return -arb((b-b0)*h)+7*lzeta(b0*fmpq(24, 7))+20*lzeta(b0*fmpq(12, 5))+(m*lzeta(24*Nc*b/m)-(48*Nc+1)*lzeta(xup*b))/Nc
def smallest(h, Nc, target='0.004'):
    b = 1
    lt = arb(target).log(); lo, hi = int(fmpq(81, 2)/h)+1, 40000
    while hi-lo > 1:
        mid = (lo+hi)//2
        if leps(mid, h, Nc) < lt: hi = mid
        else: lo = mid
    return hi
for hh in (fmpq(1, 10), fmpq(22, 100), fmpq(1, 2), fmpq(1)):
    print('  threshold h = %s: smallest b with eps < 0.004: N >= 16: %d, N >= 256: %d, N >= 4096: %d;  eps < 1e-6, N >= 256: %d' % (hh, smallest(hh, 16), smallest(hh, 256), smallest(hh, 4096), smallest(hh, 256, '1e-6')))
b2 = smallest(h, 256)
claim('eps < 0.004 for all b >= %d, N >= 256 cells, h = 0.22 (b > 72/h: decreasing)' % b2, leps(b2, h, 256) < arb('0.004').log() and fmpq(b2) > 72/h)
claim('eps < 0.004 at b = 600, h = 0.22', leps(600, h, 256) < arb('0.004').log(), True)
print('RESULT', 'OK' if ok else 'FAIL', ' %.0f s' % (time.time()-t0))
