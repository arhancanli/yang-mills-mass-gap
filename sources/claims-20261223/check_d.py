"""Check of Theorem 1 of Zenodo 25505276 on a two-level system:
Z_2 gauge theory in time x ONE spatial square (4 links, open), coupling b on all plaquettes.
p(x,y)=K(x,y)^2/Z(2L), K=T^L.  Claim: D* = 2 log Z(L) - log Z(2L) = int_0^inf E tr C_t dt.
Part 1: closed form of F_t for a kernel that depends on W(x),W(y) only, 4-dim trapezoidal rule (converges
exponentially here; Gauss-Hermite with 26 nodes was 1% off at t=2 and was dropped).
Part 2 (second route): full 16x16 enumeration, D'(t) by finite differences of 2 log A(t), plain Gaussian measure."""
import itertools, math, numpy as np
b, L = 0.6, 2
cfg = np.array(list(itertools.product([1, -1], repeat=4)), float)      # links of the square, in cyclic order
W = cfg.prod(1)
G = np.array(list(itertools.product([1, -1], repeat=4)), float)        # gauge transformations at the 4 corners
gl = G * np.roll(G, -1, axis=1)                                          # link factor g_i g_{i+1}
T = np.zeros((16, 16))
for g in gl:
    T += np.exp(b * (cfg * g) @ cfg.T) / 16
T = np.exp(b*W/2)[:, None] * T * np.exp(b*W/2)[None, :]
M = T / 16                                                               # kernel w.r.t. fair-sign probability
Z = lambda s: np.trace(np.linalg.matrix_power(M, s))
K = np.linalg.matrix_power(M, L) * 16                                    # kernel K(x,y)
p = K**2 / Z(2*L)
exact = 2*math.log(Z(L)) - math.log(Z(2*L))
Astar = np.sqrt(np.diag(p)).mean()
print('levels of T:', np.round(np.sort(np.linalg.eigvalsh(M))[::-1][:3], 6))
print('mass of p %.12f   D from traces %.10f   2 log A* %.10f' % (p.mean(), exact, 2*math.log(Astar)))
# expansion p = c00 + c01 (Wx+Wy) + c11 Wx Wy
c00 = p.mean(); c01 = (p*W[:, None]).mean(); c11 = (p*np.outer(W, W)).mean()
assert np.allclose(p, c00 + c01*(W[:, None]+W[None, :]) + c11*np.outer(W, W))
def grid(n):
    '''4-dim trapezoidal grid on [-7,7]^4, one point per orbit of the permutations of the four links'''
    x = np.linspace(-7, 7, n); w = np.exp(-x*x/2); w = w/w.sum()
    i = np.array(np.meshgrid(*[np.arange(n)]*2, indexing='ij')).reshape(2, -1); i = i[:, i[0] <= i[1]]
    idx = []
    for l in range(n):                       # i<=j<=k<=l
        for k in range(l+1):
            m = i[1] <= k; idx.append(np.stack([i[0][m], i[1][m], np.full(m.sum(), k), np.full(m.sum(), l)]))
    I = np.concatenate(idx, 1); mult = np.full(I.shape[1], 24.0)
    e = [(I[q] == I[q+1]) for q in range(3)]
    same = e[0].astype(int)*4 + e[1]*2 + e[2]
    div = np.array([1, 2, 2, 6, 2, 4, 6, 24])[same]
    return [x[I[q]] for q in range(4)], w[I].prod(0)*mult/div
g, ww = grid(81)
assert abs(ww.sum()-1) < 1e-12
def A_dD(t):
    a = [np.tanh(t + math.sqrt(t)*q) for q in g]
    num = den = 0.0; q01 = a[0]*a[1]; q23 = a[2]*a[3]; s0 = q01*q23
    r = [a[1]*q23, a[0]*q23, q01*a[3], q01*a[2]]                         # product of the other three
    for sg in (1, -1):
        s = sg*s0; Q = c00 + 2*c01*s + c11*s*s; f = np.sqrt(Q); tr = 0
        for k in range(4):
            exy = (c00*a[k]**2 + 2*c01*s + c11*r[k]**2)/Q
            ex = (c00*a[k] + c01*(a[k]*s + sg*r[k]) + c11*s*sg*r[k])/Q
            tr = tr + exy - ex**2
        num += 0.5*(ww*f*tr).sum(); den += 0.5*(ww*f).sum()
    return den, num/den
u, v = np.polynomial.legendre.leggauss(12)
cuts = [0, .25, 1, 3, 8, 30]; I = 0
for lo, hi in zip(cuts, cuts[1:]):
    for uu, vv in zip(u[::1], v):
        t = lo + (hi-lo)*(uu+1)/2; I += vv*(hi-lo)/2*A_dD(t)[1]
print('integral of E tr C_t over (0,30): %.8f   difference to D: %.1e' % (I, I-exact))
# second route
x2 = np.linspace(-8, 8, 40); w2 = np.exp(-x2*x2/2); w2 = w2/w2.sum()
def A_plain(t):
    h1 = np.exp(math.sqrt(t)*x2 - t/2); h2 = np.exp(-math.sqrt(t)*x2 - t/2)
    H = [np.where(cfg[i, k] > 0, 1, 0) for i in range(16) for k in range(4)]
    val = np.zeros((40,)*4)
    S = [[(h1 if cfg[i, k] > 0 else h2) for k in range(4)] for i in range(16)]
    P = np.array([np.einsum('i,j,k,l->ijkl', *S[i]) for i in range(16)]).reshape(16, -1)
    F = np.einsum('iz,ij,jz->z', P, p/256, P, optimize=True)
    return (np.einsum('i,j,k,l->ijkl', w2, w2, w2, w2).ravel()*np.sqrt(np.maximum(F, 0))).sum()
for t in (0.5, 1.0):
    e = 1e-3; fd = (2*math.log(A_plain(t+e)) - 2*math.log(A_plain(t-e)))/(2*e)
    print('t=%.1f  D\'(t): formula %.7f  finite difference by enumeration %.7f  D(t) %.6f <= D %.6f' % (t, A_dD(t)[1], fd, 2*math.log(A_plain(t)), exact))
# the authors' own binary square
c00, c01, c11 = 1.0, 0.0, 0.8
print("authors' table, binary square rho=.8, t=2: %.5f (they print 0.16407)" % A_dD(2.0)[1])
for n in (41, 101):
    g, ww = grid(n); print('  same with %d nodes per axis: %.6f' % (n, A_dD(2.0)[1]))
