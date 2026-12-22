# Sanity checks for COVER.md section 5 (not a proof). mpmath, 120 digits.
import sys, itertools, random
from math import comb, prod, factorial, log10
import mpmath as mp
mp.mp.dps = 120
def parts(n, m=None):
    m = m or n
    if n == 0: yield (); return
    for k in range(min(n, m), 0, -1):
        for r in parts(n-k, k): yield (k,)+r
def K(q):   # number of exponentials in F(b), counted as multisets per cycle type
    return sum(prod(comb(q+l.count(c)-1, l.count(c)) for c in set(l)) for l in parts(q+1))
def newton(P, k):  # P[1..k] power sums -> e_k
    e = [mp.mpf(1)]
    for n in range(1, k+1):
        e.append(sum((-1)**(i-1)*e[n-i]*P[i] for i in range(1, n+1))/n)
    return e[k]
print("== K(q), B(q)=max(q+K-1,8q), log10 A, A=3*9^B*(2q(q+1))^(q+1)")
for q in (1,2,3,4,8,27):
    if q == 27: print(q, "K has", len(str(K(q))), "digits"); continue
    B = max(q+K(q)-1, 8*q); print(q, K(q), B, round(log10(3)+B*log10(9)+(q+1)*log10(2*q*(q+1)), 1))
print("== lemma tests on random spectra (violations must be 0)")
rnd = random.Random(1); bad = [0]*5; T = 3000
for _ in range(T):
    q = rnd.randint(1, 5); n = rnd.randint(q+1, 14)
    x = sorted((10**(-rnd.random()*rnd.choice([0.2, 2, 8])) for _ in range(n)), reverse=True); x = [t/x[0] for t in x]
    e = lambda v, k: newton([0]+[mp.fsum(mp.mpf(t)**i for t in v) for i in range(1, k+1)], k)
    R = e(x, q+1); tol = mp.mpf(10)**-60
    if e([mp.mpf(t)**2 for t in x], q+1) > R*R+tol: bad[0] += 1
    if mp.fsum(mp.mpf(t)**q for t in x[q:]) > R+tol or mp.mpf(x[q])**q > R+tol: bad[1] += 1
    s = mp.fsum(x); r = R/s**(q+1)
    if r < mp.mpf(2)**-q/factorial(q+1) and R > (2*q)**(q+1)*r: bad[2] += 1
    sig = mp.fsum(x[q:])
    if R > sig*(q+sig)**q/factorial(q)+tol: bad[3] += 1
    k = rnd.randint(1, 8); z = [mp.mpf(rnd.random()) for _ in range(k)]; c = [mp.mpf(rnd.uniform(-1, 1)) for _ in range(k)]
    P = lambda b: mp.fsum(ci*zi**b for ci, zi in zip(c, z)); b0 = rnd.randint(1, 4); M = max(abs(P(b0+i)) for i in range(k)); m = rnd.randint(k, 30)
    if abs(P(b0+m)) > mp.mpf(3)**m*M+tol: bad[4] += 1
print("trials", T, "violations L1,L2,L3,converse,recurrence:", bad)
# ---- 2D Ising, exact on every torus
def ising(n, m, KK):
    KK = mp.mpf(KK); c = mp.cosh(2*KK)*mp.coth(2*KK)
    g = [2*KK+mp.log(mp.tanh(KK)) if l == 0 else mp.acosh(c-mp.cos(mp.pi*l/n)) for l in range(2*n)]
    pr = lambda f, s: mp.fprod(2*f(m*g[2*r+s]/2) for r in range(n))
    return (2*mp.sinh(2*KK))**(mp.mpf(n*m)/2)/2*(pr(mp.cosh, 1)+pr(mp.sinh, 1)+pr(mp.cosh, 0)+pr(mp.sinh, 0))
def brute(n, m, KK):
    Z = mp.mpf(0)
    for s in itertools.product((1, -1), repeat=n*m):
        E = sum(s[i*m+j]*(s[((i+1)%n)*m+j]+s[i*m+(j+1)%m]) for i in range(n) for j in range(m)); Z += mp.exp(mp.mpf(KK)*E)
    return Z
print("== Kaufman vs brute 3x4:", mp.nstr(abs(ising(3,4,.5)/brute(3,4,.5)-1), 3), " symmetry 6x10:", mp.nstr(abs(ising(6,10,.4)/ising(10,6,.4)-1), 3))
def rq(Z, q, L, w):   # e_{q+1}(T_w^L)/Z(L;w)^{q+1}
    P = [0]+[Z(c*L, *w) for c in range(1, q+2)]; return newton(P, q+1)/P[1]**(q+1)
Kc = mp.log(1+mp.sqrt(2))/2
phi = mp.mpf('0.0005')
models = {"low-T K=0.60 (2 states)": lambda n, m: ising(n, m, mp.mpf('0.6')),
          "high-T K=0.30 x two phases, bulk split 5e-4": lambda n, m: ising(n, m, mp.mpf('0.3'))*(1+mp.exp(-phi*n*m)),
          "critical (control)": lambda n, m: ising(n, m, Kc)}
print("== q=2: max over w in L{1,2,4,8} of r_2(L;w), and 2D D(L)=4logZ(L,L)-logZ(2L,2L)")
for name, Z in models.items():
    out = []
    for L in (4, 8, 16, 32):
        out.append((L, mp.nstr(max(rq(Z, 2, L, (L*b,)) for b in (1, 2, 4, 8)), 3), mp.nstr(4*mp.log(Z(L, L))-mp.log(Z(2*L, 2*L)), 5)))
    print(name, out)
# step lemma in 2D, q=2: r on sides (B,2B] against the bound C1*rho
q = 2; B = max(q+K(q)-1, 8*q); Z = models["low-T K=0.60 (2 states)"]; L = 8
r = {b: rq(Z, q, L, (L*b,)) for b in range(1, 2*B+1)}
rho = max(r[b] for b in range(1, B+1))*(2*q)**(q+1)
print("step lemma low-T L=8: max r known", mp.nstr(max(r[b] for b in range(1, B+1)), 3), " max r new", mp.nstr(max(r[b] for b in range(B+1, 2*B+1)), 3), " bound", mp.nstr(3*mp.mpf(9)**B*(q+1)**(q+1)*rho, 3))
# ---- 4D massive scalar gauged by a flat Z_2 connection: 8 near vacua on the 3-torus
def scal(m2):
    from functools import lru_cache
    @lru_cache(None)
    def logz(sides, tw):
        ks = [[2-2*mp.cos(2*mp.pi*(k+mp.mpf(t)/2)/n) for k in range(n)] for n, t in zip(sides, tw)]
        cnt = {}
        return -mp.fsum(mp.log(m2+a+b+c+d) for a in ks[0] for b in ks[1] for c in ks[2] for d in ks[3])/2
    def Z(*s):
        tot = mp.mpf(0)
        for tw in itertools.product((0, 1), repeat=4):
            p = sorted(zip(s, tw)); tot += mp.exp(logz(tuple(a for a, _ in p), tuple(b for _, b in p)))
        return tot/2
    return Z
mp.mp.dps = 40
Z = scal(mp.mpf(4))
for L in (2, 3):
    D = 16*mp.log(Z(L, L, L, L))-mp.log(Z(2*L, 2*L, 2*L, 2*L))
    print("4D scalar x flat Z_2, L=%d: D=%s (15 log 8=%s)  r_7=%s  r_8=%s" % (L, mp.nstr(D, 7), mp.nstr(15*mp.log(8), 7), mp.nstr(rq(Z, 7, L, (L, L, L)), 3), mp.nstr(rq(Z, 8, L, (L, L, L)), 3)))
