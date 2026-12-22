"""Sanity checks for TRANSFER.md (floating point, with rational arithmetic where stated). Not part of the proof.
Run: python3 check_transfer.py   (needs numpy and mpmath)"""
import math, random
from fractions import Fraction as Fr
from math import comb
from collections import Counter
import numpy as np, mpmath as mp
random.seed(5); rng = np.random.default_rng(7); mp.mp.dps = 60
out = []
def rec(name, ok, info=''): out.append((name, bool(ok), info))

# Proposition 1: constants (rational)
tau = lambda u: 2*u*(1+2*u)
a = [Fr(1, 90)]
for _ in range(3): a.append(tau(a[-1]))
rec('three inputs stay below 0.06', all(x <= Fr(6, 100) for x in a[:3]), [round(float(x), 5) for x in a])
rec('square of the total factor <= 90', (a[3]*90)**2 <= 90, round(float((a[3]*90)**2), 4))
u = Fr(6, 100)
rec('polynomial inequality at u = 0.06', 2-4*u-u*u > (2+4*u)**2*(4*u+6*u*u+4*u**3+u**4))
def sigma(P):
    c = math.expm1(P); return c/(1+math.sqrt(1-c*c))
for P, m in ((1/46, 0.0109), (2.0**-13, 5.2)):
    s = sigma(P); rec('P = %.6f gives 90 sigma, log(1/(90 sigma))' % P, s <= 1/90 and -math.log(90*s) >= m, (round(90*s, 6), round(-math.log(90*s), 5)))
rec('exp(64x/90)-1 <= x on [0,0.9]', all(math.expm1(64*x/90) <= x+1e-15 for x in np.linspace(0, .9, 901)))

# Lemma 3.2 and Proposition 1 on the 4D massive lattice scalar (Z = Tr T^n in every direction)
def h(n, w, m2):
    s = 0.0
    for i in range(w[0]):
        for j in range(w[1]):
            for k in range(w[2]):
                x = m2+sum(2-2*math.cos(2*math.pi*p/q) for p, q in zip((i, j, k), w))
                s -= math.log1p(-math.exp(-n*math.acosh(1+x/2)))
    return s
mx, cnt = 0, 0
for m2 in (.05, .3, 1., 3.):
    for L in (2, 3):
        for w2 in (L, 2*L, 3*L):
            for w3 in (2*L, 4*L):
                base = h(L, (2*L, w2, w3), m2)
                for v in range(2*L, 4*L+1):
                    mx = max(mx, (2*h(L, (v, w2, w3), m2)-h(2*L, (v, w2, w3), m2))/(v/L*base)); cnt += 1
rec('Lemma 3.2, cases and largest ratio', mx <= 1+1e-12, (cnt, round(mx, 5)))
L = 2; w = (4*L, 2*L, 2*L)
rec('planted: Lemma 3.2 with half the constant is violated', 2*h(L, w, 3.)-h(2*L, w, 3.) > 2*h(L, (2*L,)*3, 3.))
n, m2 = 2, 80.0; sg = math.expm1(h(n, (2*n,)*3, m2)); ok = sg <= 1/90; worst = 0
for k in (0, 1):
    L = 2**k*n; x = (90*sg)**(2**k)
    for M in range(2*L, 4*L):
        if x <= .9: worst = max(worst, math.expm1(h(L, (M,)*3, m2))/x)
rec('Proposition 1 (3.3), sigma and largest ratio', ok and worst <= 1, (round(sg, 6), round(worst, 5)))

# Lemmas A, B and bound 6.1(a) on random positive operators
b1 = b2 = b3 = 0
for _ in range(3000):
    N = rng.integers(2, 7); w = int(rng.integers(0, 4)); M = 2*w+int(rng.integers(1, 8))
    r = np.sort(rng.random(N))[::-1]; r = r/r[0]
    X = (rng.normal(size=(N, N))+1j*rng.normal(size=(N, N)))*(r**(w/2))[:, None]*(r**(w/2))[None, :]
    Z = (r**M).sum(); mu = (np.diag(X)*r**(M-w)).sum()/Z; K = (r**(M-2*w)*(abs(X)**2).sum(0)).sum()/Z
    b1 += abs(mu-X[0, 0])**2 > (Z-1)*(K-abs(mu)**2)*(1+1e-9)+1e-12
    f = X[:, 0].copy(); f[0] = 0; g = rng.normal(size=N).astype(complex); g[0] = 0
    s1 = int(rng.integers(0, 3)); s = s1+int(rng.integers(0, 5))
    b2 += abs((f.conj()*r**s*g).sum()) > r[1]**(s-s1)*math.sqrt((abs(f)**2*r**s1).sum()*(abs(g)**2*r**s1).sum())*(1+1e-9)+1e-12
    q = int(rng.integers(1, N)); s = int(rng.integers(0, 4)); W = 2*w+s; M = 2*W+int(rng.integers(1, 5)); Z = (r**M).sum()
    Y = X.conj().T@np.diag(r**s)@X
    b3 += (r[q:]**(M-W)*np.diag(Y).real[q:]).sum()/Z > math.sqrt((r[q:]**M).sum()/Z*np.trace(Y.conj().T@Y@np.diag(r**(M-2*W))).real/Z)*(1+1e-9)
rec('Lemma A, violations', b1 == 0, int(b1)); rec('Lemma B, violations', b2 == 0, int(b2)); rec('6.1(a), violations', b3 == 0, int(b3))

# (L4) with real m, nodes B-K+1..B, and the sum bound 9^B
bad, big, cnt = 0, 0, 0
for _ in range(150):
    K = random.randint(2, 6); B = K+random.randint(0, 4); nd = [B-K+1+i for i in range(K)]; m = mp.mpf(B)*(1+mp.mpf(random.random()))
    z = sorted({mp.mpf(random.random())**random.choice([.05, 1, 3]) for _ in range(K)})
    if len(z) < K or m == B: continue
    A = mp.matrix(K, K); b = mp.matrix(K, 1)
    for i in range(K):
        b[i] = z[i]**m
        for j in range(K): A[i, j] = z[i]**nd[j]
    lam = mp.lu_solve(A, b); tot = mp.mpf(0); cnt += 1
    for j in range(K):
        l = mp.mpf(1)
        for i in range(K):
            if i != j: l *= (m-nd[i])/mp.mpf(nd[j]-nd[i])
        tot += abs(l); bad += abs(lam[j]) > abs(l)*(1+mp.mpf(10)**-15)
    big = max(big, float(tot/mp.mpf(9)**B))
rec('(L4), cases, violations, largest sum/9^B', bad == 0 and big <= 1, (cnt, bad, round(big, 4)))

# K(q), B, log10 A
def parts(n, m=None):
    m = m or n
    if n == 0: yield []; return
    for k in range(min(n, m), 0, -1):
        for p in parts(n-k, k): yield [k]+p
Kq = lambda q: sum(math.prod(comb(q+c-1, c) for c in Counter(p).values()) for p in parts(q+1))
tab = [(q, Kq(q), q+Kq(q)-1, round(math.log10(3)+(q+Kq(q)-1)*math.log10(9)+(q+1)*math.log10(2*q*(q+1)), 1)) for q in (1, 2, 3)]
rec('q, K, B, log10 A', [t[1] for t in tab] == [2, 10, 51], tab)
for name, ok, info in out: print('OK ' if ok else 'BAD', name, info)
print('RESULT', 'OK' if all(o[1] for o in out) else 'BAD', len(out), 'checks')
