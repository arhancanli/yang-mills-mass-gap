# Stage 2 planning: exact numbers of gauge-invariant states (spin networks) by total doubled spin E.
# 2^3: N(E) = coefficient of z^E in the integral over the 8 vertex rotations of prod over links sum_n z^n chi_n(h_x) chi_n(h_y); the sum is
# (1-z^2)/prod(1 - z t_x^+- t_y^+-), the torus is bipartite, so the integral is a 4-dimensional sum. Sectors: signs of z on the links of a cross-section.
# 2 x 2 layer: direct enumeration; "open": multiplets with arbitrary spins at the four sites (needed when links leave the layer).
import itertools, numpy as np
EM = 16; M = 40; KZ = 40; r = 0.2
t = np.exp(2j*np.pi*np.arange(M)/M)
def kern(z):
    a = t[:, None]*t[None, :]; b = t[:, None]/t[None, :]; return (1-z*z)/((1-z*a)*(1-z/a)*(1-z*b)*(1-z/b))
haar = (1-t**2)/M
odd = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]; even = [(0, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)]
def gen(z, sg):
    K = {s: kern(s*z) for s in (1, -1)}; tot = None; T = []
    for y in odd:                                                      # odd site y is joined to its neighbour in direction d by two links, one of them crossing the cut v_d = 0
        nb = []
        for d in range(3): x = list(y); x[d] ^= 1; nb.append((even.index(tuple(x)), K[1]*K[sg[d]]))
        nb.sort(key=lambda p: p[0]); T.append(([p[0] for p in nb], np.einsum('y,ya,yb,yc->abc', haar, nb[0][1], nb[1][1], nb[2][1], optimize=True)))
    return np.einsum('a,b,c,d,'+','.join(''.join('abcd'[i] for i in ix) for ix, _ in T)+'->', haar, haar, haar, haar, *[x for _, x in T], optimize=True)
zs = r*np.exp(2j*np.pi*np.arange(KZ)/KZ); res = {}
def coef(sg): v = np.array([gen(z, sg) for z in zs[:KZ//2+1]]); v = np.concatenate([v, np.conj(v[1:KZ//2][::-1])]); return (np.fft.fft(v)/KZ).real/r**np.arange(KZ)
C = {k: coef((-1,)*k+(1,)*(3-k)) for k in range(4)}
allst = C[0]; neutral = (C[0]+3*C[1]+3*C[2]+C[3])/8
print('2^3: E, all sectors, neutral'); 
for E in range(2, EM+1, 2): print('  %2d %14.1f %14.1f' % (E, allst[E], neutral[E]))
def dims(ns):                                                          # number of times spin J occurs in the product
    c = {0: 1}
    for n in ns:
        w = {}
        for j, m in c.items():
            for k in range(abs(j-n), j+n+1, 2): w[k] = w.get(k, 0)+m
        c = w
    return c
V = [(0, 0), (1, 0), (0, 1), (1, 1)]; L = [(v, ((v[0]+(m == 0)) % 2, (v[1]+(m == 1)) % 2)) for v in V for m in (0, 1)]; inc = [[i for i, l in enumerate(L) if v in l] for v in V]; cl, op, comp = {}, {}, {}
for d in range(7):
    for co in itertools.combinations(range(d+7), 7):
        n = [b-a-1 for a, b in zip((-1,)+co, co+(d+7,))]; x = [dims([n[i] for i in s]) for s in inc]
        a = int(np.prod([y.get(0, 0) for y in x])); cl[d] = cl.get(d, 0)+a; op[d] = op.get(d, 0)+int(np.prod([sum(y.values()) for y in x])); comp[d] = comp.get(d, 0)+int(np.prod([sum((j+1)*m for j, m in y.items()) for y in x]))
print('2 x 2 layer: E, closed states, open multiplets, components'); [print('  %2d %8d %10d %12d' % (d, cl[d], op[d], comp[d])) for d in range(7)]
