#!/usr/bin/env python3
# Certificate for STEP.md, Theorems 1-3 (one 2^4 hypercube, 4D SU(2)). Integer and ball (arb) arithmetic only.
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

lam = lambda h: 6 - 2 * arb(h) - (arb(8) * h / 3).sqrt()     # convexity (Theorem 1)
uni = lambda h: 6 - 2 * arb(h) - (arb(3) * h).sqrt()         # uniqueness (Theorem 2)
def A(q): return arb(q.numerator) / q.denominator if isinstance(q, Q) else arb(q)
for h in (Q(1, 2), Q(1), Q(3, 2), Q(9, 5)):
    print("  h = %-4s convexity %s   uniqueness %s" % (h, lam(A(h)).str(8), uni(A(h)).str(8)))
check("h = 3/2: convexity constant >= 1 (exact: 6-3-2) and uniqueness constant > 0.878", 6 - 3 - 2 == 1 and Q(8, 3) * Q(3, 2) == 4 and uni(A(Q(3, 2))) > arb("0.878"))
check("h = 9/5: both > 0", lam(A(Q(9, 5))) > 0 and uni(A(Q(9, 5))) > 0)
check("h = 2: convexity > 0", lam(arb(2)) > 0, planted=True)

def g(x):  # sqrt(2 pi x) e^-x I_1(x), increasing to 1
    x = arb(x); return (2 * arb.pi() * x).sqrt() * (-x).exp() * x.bessel_i(arb(1))
def eps(b, m, h):  # bound of Theorem 3 on P(S >= h | walls), min S <= m
    b, m, h = A(b), A(m), A(h)
    return (arb("10.5") - b * (h - m)).exp() * (b * h / 6) ** arb("10.5") * g(6 * b) ** (-7)
print("  table of the bound eps(b, m) at h = 3/2")
H = Q(3, 2)
for b in (24, 26, 28, 30, 35, 40, 50, 60, 100):
    print("   b=%4d " % b + "  ".join("m<=%-4s %s" % (m, eps(b, m, H).str(3, radius=False)) for m in (Q(0), Q(1, 10), Q(1, 4), Q(1, 2))))
check("b = 26, m <= 1/10: eps < 0.0030", eps(26, Q(1, 10), H) < arb("0.0030"))
check("b = 30, m <= 1/4 : eps < 0.0040", eps(30, Q(1, 4), H) < arb("0.0040"))
check("b = 40, m <= 1/2 : eps < 0.0070", eps(40, Q(1, 2), H) < arb("0.0070"))
check("b = 50, m <= 1/2 : eps < 1e-5", eps(50, Q(1, 2), H) < arb("1e-5"))
# monotone in b: d/db log = -(h-m) + 10.5/b - 7 (log g)' with g increasing
check("bound decreasing for b >= 30 (m<=1/4), b >= 40 (m<=1/2): 10.5/b < h-m", Q(21, 60) < Q(5, 4) and Q(21, 80) < 1)
check("b = 20, m <= 1/4: eps < 0.0040", eps(20, Q(1, 4), H) < arb("0.0040"), planted=True)
def zeta(x): x = arb(x); return (-x).exp() * 2 * x.bessel_i(arb(1)) / x
print("  free energy window, flat walls: 7 log zeta(24b/7) - 7 log zeta(6b) at b = 30:", (7 * (zeta(arb(720) / 7) / zeta(180)).log()).str(6), " limit 10.5 log(7/4) =", (arb("10.5") * (arb(7) / 4).log()).str(6))
print("RESULT", "OK" if ok else "FAILED"); sys.exit(0 if ok else 1)
