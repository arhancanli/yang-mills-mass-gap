#!/usr/bin/env python3
# Certificate for STEP.md, Theorems 1-3 (one 2^d cell, SU(2), d = 2, 3, 4). Integer and ball (arb) arithmetic only.
import sys
from fractions import Fraction as Q
from flint import arb, ctx
ctx.prec = 128
ok = True
def check(name, cond, planted=False):
    global ok
    good = bool(cond) != planted
    ok = ok and good
    print(("PASS " if good else "FAIL ") + ("[planted, must be refused] " if planted else "") + name)

# geometry: unit plaquettes of the cell [0,2]^4 that are not inside a wall
import itertools
def onwall(pts): return any(all(p[k] == s for p in pts) for k in range(4) for s in (0, 2))
sites = list(itertools.product(range(3), repeat=4))
def sh(x, m): y = list(x); y[m] += 1; return tuple(y)
links = [(x, m) for x in sites for m in range(4) if x[m] < 2]
free = [(x, m) for (x, m) in links if not onwall([x, sh(x, m)])]
plaq = [(x, m, n) for x in sites for m in range(4) for n in range(m) if x[m] < 2 and x[n] < 2]
inner = [(x, m, n) for (x, m, n) in plaq if not onwall([x, sh(x, m), sh(x, n), sh(sh(x, m), n)])]
idx = {l: i for i, l in enumerate(free)}
edges = []
for (x, m, n) in inner:
    e = [idx[l] for l in [(x, m), (sh(x, m), n), (sh(x, n), m), (x, n)] if l in idx]
    edges.append(tuple(sorted(e)))
wallpl = [p for p in plaq if p not in inner]
check("8 free links, 24 inner plaquettes, each with exactly 2 free links", len(free) == 8 and len(set(edges)) == 24 and all(len(e) == 2 for e in edges))
check("wall plaquettes contain no free link", all(l not in idx for (x, m, n) in wallpl for l in [(x, m), (sh(x, m), n), (sh(x, n), m), (x, n)]))
N = 8
L = [[0] * N for _ in range(N)]
for (i, j) in edges: L[i][i] += 1; L[j][j] += 1; L[i][j] -= 1; L[j][i] -= 1
def mul(A, B): return [[sum(A[i][k] * B[k][j] for k in range(N)) for j in range(N)] for i in range(N)]
def shift(A, c): return [[A[i][j] - (c if i == j else 0) for j in range(N)] for i in range(N)]
P3 = mul(mul(L, shift(L, 6)), shift(L, 8))
tr = sum(L[i][i] for i in range(N)); tr2 = sum(L[i][j] ** 2 for i in range(N) for j in range(N))
# spectrum {0,6,8}: 6a+8c = trace, 36a+64c = trace of square
c = Q(tr2 - 6 * tr, 16); a = Q(tr - 8 * c, 6)
check("graph Laplacian L(L-6)(L-8)=0, multiplicities 0:1, 6:4, 8:3", all(v == 0 for r in P3 for v in r) and (a, c) == (4, 3))
check("graph gap 13/2 instead of 6", all(v == 0 for r in mul(mul(L, shift(L, 7)), shift(L, 8)) for v in r), planted=True)
# every edge in the same number of spanning trees: resistance 7/24 (pseudo-inverse from the spectrum)
# L^+ = p(L) with p(6)=1/6, p(8)=1/8, p(0)=0: p(x)=x(alpha+beta x)
beta = (Q(1, 64) - Q(1, 36)) / 2; alpha = Q(1, 36) - 6 * beta
L2 = mul(L, L); Lp = [[alpha * L[i][j] + beta * L2[i][j] for j in range(N)] for i in range(N)]
R = {Lp[i][i] + Lp[j][j] - 2 * Lp[i][j] for (i, j) in edges}
check("edge resistance = 7/24 for all 24 edges (weight of an edge in the uniform spanning tree)", R == {Q(7, 24)})

for d in (2, 3):
    N = 2 * d; L = [[(2 * d - 2) if i == j else (0 if i ^ 1 == j else -1) for j in range(N)] for i in range(N)]
    M = mul(mul(L, shift(L, 2 * d - 2)), shift(L, 2 * d)); check("d=%d: L(L-%d)(L-%d) = 0" % (d, 2 * d - 2, 2 * d), all(v == 0 for r in M for v in r))
# constants for the d-dimensional cell (2d spokes, graph K_{2,..,2} with d pairs, E = 2d(d-1) plaquettes, n = 2d-1 free group elements)
def A(q): return arb(q.numerator) / q.denominator if isinstance(q, Q) else arb(q)
lam = lambda d, h: 2 * d - 1 - A(h) - (1 + A(h) ** 2).sqrt() - (8 * A(h) / 3).sqrt()   # convexity (Theorem 1)
uni = lambda d, h: 2 * d - 1 - A(h) - (1 + A(h) ** 2).sqrt() - (3 * A(h)).sqrt()       # uniqueness (Theorem 2)
for d, hs in ((4, (Q(1), Q(3, 2), Q(2), Q(21, 10))), (3, (Q(1, 2), Q(1), Q(5, 4))), (2, (Q(1, 4), Q(1, 2)))):
    for h in hs: print("  d = %d  h = %-5s convexity %s  uniqueness %s" % (d, h, lam(d, h).str(6, radius=False), uni(d, h).str(6, radius=False)))
check("d=4: convexity >= 1.69 at h=3/2, >= 0.454 at h=2; uniqueness > 0 at h=2", lam(4, Q(3, 2)) > arb("1.69") and lam(4, Q(2)) > arb("0.454") and uni(4, Q(2)) > 0)
check("d=4: uniqueness > 0 at h = 21/10", uni(4, Q(21, 10)) > 0)
check("d=3: convexity >= 0.95 at h=1, uniqueness > 0", lam(3, Q(1)) > arb("0.95") and uni(3, Q(1)) > 0)
check("d=2: convexity >= 0.22 at h=1/2, uniqueness > 0", lam(2, Q(1, 2)) > arb("0.22") and uni(2, Q(1, 2)) > 0)
check("d=4, h = 9/4: convexity > 0", lam(4, Q(9, 4)) > 0, planted=True)

def g(x):  # sqrt(2 pi x) e^-x I_1(x), increasing to 1
    x = arb(x); return (2 * arb.pi() * x).sqrt() * (-x).exp() * x.bessel_i(arb(1))
def eps(d, b, m, h):  # bound of Theorem 3 on P(S >= h | walls), min S <= m
    n = 2 * d - 1; D = A(Q(3 * n, 2)); b, m, h = A(b), A(m), A(h)
    return (D - b * (h - m)).exp() * (A(Q(2 * d - 1, d)) * b * h / D) ** D * g((2 * d - 2) * b) ** (-n)
for d, h, ms, bs in ((4, Q(3, 2), (0, Q(1, 4), Q(1, 2)), (24, 26, 30, 35, 40, 50)), (4, Q(2), (0, Q(1, 4), Q(1, 2), Q(3, 4)), (16, 18, 19, 21, 23, 26, 32, 40, 50)),
                     (3, Q(1), (0, Q(1, 8), Q(1, 4)), (24, 27, 32, 38, 50)), (2, Q(1, 2), (0, Q(1, 16), Q(1, 8)), (30, 35, 40, 48, 60))):
    print("  d = %d, h = %s: bound eps(b, m)" % (d, h))
    for b in bs: print("   b=%3d " % b + "  ".join("m<=%-4s %-8s" % (m, eps(d, b, m, h).str(3, radius=False)) for m in ms))
T = [(4, 18, 0, 2, "0.004"), (4, 21, Q(1, 4), 2, "0.004"), (4, 26, Q(1, 2), 2, "0.004"), (4, 32, Q(3, 4), 2, "0.010"), (4, 40, Q(3, 4), 2, "5e-6"), (4, 30, Q(1, 4), Q(3, 2), "0.003"),
     (3, 32, Q(1, 8), 1, "0.004"), (2, 48, Q(1, 16), Q(1, 2), "0.001")]
for (d, b, m, h, e) in T:
    # bound decreasing in b as soon as D/b < h-m, because g increases
    check("d=%d, h=%s, all b >= %d, walls with min S <= %s: eps < %s" % (d, h, b, m, e), eps(d, b, m, h) < arb(e) and Q(3 * (2 * d - 1), 2) / b < Q(h) - Q(m))
check("d=4, h=2, b = 14, m <= 1/4: eps < 0.004", eps(4, 14, Q(1, 4), 2) < arb("0.004"), planted=True)
print("  width of the two-sided bound on log Z per cell: 10.5 log(7/4) =", (arb("10.5") * (arb(7) / 4).log()).str(6, radius=False))
print("RESULT", "OK" if ok else "FAILED"); sys.exit(0 if ok else 1)
