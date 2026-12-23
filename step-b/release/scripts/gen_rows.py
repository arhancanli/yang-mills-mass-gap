#!/usr/bin/env python3
"""Writes RowsData.lean: tables of rational upper bounds for the recursion of the growth argument.

Nothing here is trusted: Lean checks every row with exact rational arithmetic (`chk` in Rows.lean).
Unit 1e-8.  A row for the time s is (r0, p0, r1, p1, r2, p2, r3, R): the three longer sides take
r0 -> r1 -> r2 -> r3, p_i is a lower bound for r_i^(2/s), and R is an upper bound for r3^((s+1)/s).
"""
import sys
from fractions import Fraction as Q
from math import log, exp, ceil
M = 10**8

def sub_ok(s, r, p, y):
    return ((2*r - 2*r*r + Q(2, 3)*r**3 + r**4/2)/s + r*r*(Q(1, s) + 1 - p)
            <= (y - r)*(4/(2 + r + y) - (r + y)))

def sub(s, a):
    r = Q(a, M)
    n = int(float(r)**(2/s)*M) - 2   # a lower bound is enough
    assert n**s*M*M <= a*a*M**s
    assert a*a*(s+2)**s <= s**s*M*M
    lo, hi = a, a + M//5
    while lo < hi:
        m = (lo + hi)//2
        if sub_ok(s, r, Q(n, M), Q(m, M)): hi = m
        else: lo = m + 1
    return n, lo

def row(s, a):
    out, x = [a], a
    for _ in range(3):
        n, x = sub(s, x)
        out += [n, x]
    R = int(float(Q(x, M))**((s+1)/s)*M) - 2
    while x**(s+1) > R**s*M: R += 1   # upper bound
    return out + [R]

def cmin(z):  # smallest 3C for zeta = z
    b = exp(-z)
    return 3*(2 - b + 1.5*b*b + 2*b*z)/(2/(1 + b) - 2*b)

def closing(R, s, m):
    """zeta, 3C (never below log 30) if the closed form can start at time s with rate m"""
    z = -log(R/M); ze = z - 3.45/s
    for _ in range(60): ze = z - max(cmin(ze), 3.4015)/s
    c = max(cmin(ze), 3.4015)
    return (ze, c) if m*s + c <= ze - 8e-5 else None

def table(name, s0, start, floor, n, m):
    """floor holds for the first n rows; stops at the first s where the closed form starts"""
    rows, r, s = [], start, s0
    while True:
        if s - s0 < n: r = max(r, floor)
        a = row(s, r); rows.append(a); r = a[-1]; s += 1
        if s - s0 >= n:
            g = closing(r, s, m)
            if g: break
        assert len(rows) < 1500 and r < M//5, (name, s, r)
    zeta = Q(ceil(min(g[0], float(m)*s + g[1])*1e5) - 1, 10**5); b = Q(ceil(exp(-float(zeta))*1e6) + 1, 10**6)
    C = max(Q(1133834, 10**6), Q(ceil((2 - b + Q(3, 2)*b*b + 2*b*zeta)/(2/(1 + b) - 2*b)*10**6), 10**6))
    assert 2 - b + Q(3, 2)*b*b + 2*b*zeta <= C*(2/(1 + b) - 2*b)
    x = Q(m)*s + 3*C*(1 + Q(1, s))
    assert zeta <= Q(m)*s + 3*C, (name, float(zeta), float(Q(m)*s + 3*C))
    assert r/M <= exp(-float(x)) , (name, r/M, exp(-float(x)))
    print(f"{name}: rows s={s0}..{s-1}, closes at {s}, end {r}, zeta {zeta}, b {b}, C {C}, x {x} = {float(x):.6f}, margin {exp(-float(x))*M/r-1:.2e}", file=sys.stderr)
    return name, rows, r

T = [table('A', 1, 1524000, 1524000, 5, Q(3, 100)), table('T2', 2, 2274000, 2274000, 1, Q(1, 200))]
# B: first row starts at 0.02514 (L = 3), the next ones at 0.02671 at least (L = 4..27)
def tableB():
    r1 = row(3, 2514000)
    t = table('B', 4, max(r1[-1], 2671000), 2671000, 24, Q(1, 400))
    return 'B', [r1] + t[1], t[2]
T += [tableB(), table('C17', 17, 2990000, 2990000, 3, Q(1, 17000)), table('C20', 20, 2990000, 2990000, 40, Q(1, 2000)),
      table('C60', 60, 2990000, 2990000, 60, Q(1, 6000)), table('C120', 120, 2990000, 2990000, 84, Q(1, 12000)),
      table('C204', 204, 2990000, 2990000, 52, Q(1, 20400))]
print("import LatticeGap.Rows\n\n/-! Written by `scripts/gen_rows.py`; every row is checked in `OneBox.lean` by the function `chk`. -/\n\nnamespace QV.Growth\n")
for name, rows, r in T:
    print(f"def tab{name} : List Row := [")
    print(",\n".join("  (" + ", ".join(map(str, a)) + ")" for a in rows) + "]\n")
print("end QV.Growth")
