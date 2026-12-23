# Referee check of ONE_PLANE.md: exact 2D numbers (scaled Bessel functions from mpmath), completeness of the order-4 list,
# sign and size of Q, the column estimate, and the persistence step when the test is asked in several directions.
# Floating point; a proof only where the report says so.  Run: python3 -I check_one_plane.py
import math, itertools, mpmath as mp
from collections import Counter
mp.mp.dps = 120
ok = []
def chk(n, c): ok.append(bool(c)); print(("PASS " if c else "FAIL ") + n, flush=True)
def setup(b, N=16):
    I = [mp.besseli(n, b, derivative=0)*mp.exp(-b) for n in range(0, N+2)]
    lr = [mp.log(I[n]/I[1]) for n in range(1, N+1)]                       # log r_n, n = 1..N
    rho = [(I[n-1]+I[n+1])/I[n] - mp.mpf(2)/b for n in range(1, N+1)]      # 2 (log I_n)' - 2/b
    return lr, rho
def logZ(A, lr): return mp.log1p(sum(mp.exp(A*l) for l in lr[1:]))
def g(A, lr, rho): return sum(mp.exp(A*l)*r for l, r in zip(lr, rho))/sum(mp.exp(A*l) for l in lr)
def P0(T, lr): return 4*T*T*(2*logZ(2*T*T, lr)-logZ(4*T*T, lr))
def Q(T, lr, rho): return mp.mpf(T)**4/8*(g(2*T*T, lr, rho)**2-g(4*T*T, lr, rho)**2)
TH = mp.mpf(1)/46
print("A. base line")
doc = {100: (20, 1.8514e-2, 1.3815e-4), 10**4: (237, 2.1580e-2, 2.2725e-6), 10**6: (2690, 2.1614e-2, 2.9325e-8)}
base = {}
for b in (100, 10**4, 10**6, 10**9, 10**12):
    lr, rho = setup(b); T = int(1.2*math.sqrt(b))
    while P0(T, lr) > TH: T = max(T+1, int(T*1.01))
    while P0(T-1, lr) <= TH: T -= max(1, T//2000) if P0(T-max(1, T//2000), lr) <= TH else 1
    p, q = P0(T, lr), Q(T, lr, rho); base[b] = (T, lr, rho)
    print("b=%.0e T=%d T/sqrt b=%.3f, sqrt(log(368T^2)/3)=%.3f; P0=%.4e Q=%.4e; b Q/P0=%.4f; (3/16)T^2/b=%.4f"
          % (b, T, T/math.sqrt(b), math.sqrt(math.log(368*T*T)/3), p, q, b*q/p, 3*T*T/b/16))
    if b in doc: chk("documented T, P0, Q at b=%.0e" % b, T == doc[b][0] and abs(p/doc[b][1]-1) < 1e-3 and abs(q/doc[b][2]-1) < 1e-3)
r = [float(b*Q(base[b][0], *base[b][1:])/P0(base[b][0], base[b][1])) for b in base]
chk("PLANTED 'b Q/P(0) is bounded along the base' rejected (it grows like (1/16) log b)", r[-1] > 2.5*r[0] and all(y > x for x, y in zip(r, r[1:])))
print("B. sign of Q: rho_n increasing, r_n decreasing")
good = True
for b in (0.5, 2, 10, 100, 1e4):
    lr, rho = setup(b); good &= all(y > x for x, y in zip(rho, rho[1:])) and all(y < x for x, y in zip(lr, lr[1:])) and all(Q(T, lr, rho) > 0 for T in (1, 2, 3, 7))
chk("rho_n = 2 (log I_n)' - 2/b increases, r_n decreases, Q > 0 (b = 0.5..1e4)", good)
lr, rho = setup(2.0); w = lambda n: mp.exp(lr[n-1])
chk("rho_n equals ((n-1) r_(n-1) + (n+1) r_(n+1))/(n r_n)", all(abs(rho[n-1]-((n-1)*(w(n-1) if n > 1 else 0)+(n+1)*w(n+1))/(n*w(n))) < 1e-20 for n in range(1, 10)))
print("C. even sets of at most 4 mixed plaquettes in one column (torus L1 x L2, plaquettes = edges)")
def even_sets(L1, L2):
    E = [((x, y), ((x+1) % L1, y)) for x in range(L1) for y in range(L2)] + [((x, y), (x, (y+1) % L2)) for x in range(L1) for y in range(L2)]
    inc = {}
    for i, e in enumerate(E):
        for v in e: inc.setdefault(v, []).append(i)
    res = Counter()
    for k in (1, 2, 3, 4):
        seen = set()
        for i0 in range(len(E)):                      # distinct edges only; repeated edges reduce to smaller k
            def grow(S):
                deg = Counter(v for i in S for v in E[i]); odd = [v for v in deg if deg[v] % 2]
                if len(S) == k:
                    if not odd: seen.add(frozenset(S))
                    return
                for v in odd[:1]:
                    for j in inc[v]:
                        if j not in S: grow(S+[j])
            grow([i0])
        res[k] = len(seen)
    return [res[k] for k in (1, 2, 3, 4)]
want = {}
for T in (2, 3, 4, 5, 6):
    for a in (T, 2*T):
        got = even_sets(a, 2*T); want[(T, a)] = got
        wind = {3: [0, 0, 2*T if a == 3 else 0, 0], 4: [0, 0, 0, (2*T if a == 4 else 0)+(a if 2*T == 4 else 0)]}
        print("  T=%d box side %d x %d: sets of size 1..4 = %s, unit squares = %d" % (T, a, 2*T, got, a*2*T))
chk("T >= 3: only unit squares and straight windings of length 3 or 4 close",
    all(want[(T, a)] == [0, 0, 2*T if a == 3 else 0, 2*T*a + (2*T if a == 4 else 0)] for T in (3, 4, 5, 6) for a in (T, 2*T)))
chk("PLANTED 'the same list holds at T = 2' rejected", want[(2, 2)] != [0, 0, 0, 8])
print("D. order eps^T in M(eps) against the gauge theory: straight strip = 4 (1/4)^T per position")
for T in (3, 4, 5): print("  T=%d: P_M has the term 8T^2 * 2 * 2T * 4^(1-T) eps^T = %.4g eps^T; Theorem 2 (i),(iii): the gauge theory has 0 from strips" % (T, 8*T*T*2*2*T*4.0**(1-T)))
print("E. column estimate")
bt = [0.9193, 1.3914, 1.7339, 2.0064, 2.2435, 2.4745]; mt = [1, .5, .25, .125, .0625, .03125]
def m_of(e):
    if e <= bt[-1]:
        i = max(j for j in range(5) if bt[j] <= max(e, bt[0])); s = (e-bt[i])/(bt[i+1]-bt[i]); return math.exp(math.log(mt[i])*(1-s)+math.log(mt[i+1])*s)
    return 1.11*32*math.exp(math.pi/4-.5)*math.sqrt(e)*math.exp(-math.pi*e)
def bis(f, lo, hi):
    for _ in range(200):
        mid = (lo+hi)/2
        if f(mid) > 0: lo = mid
        else: hi = mid
    return lo
docE = {(100, 25): 1.239, (100, 40): 1.484, (10**4, 296): 2.205, (10**4, 474): 2.348, (10**6, 3362): 2.951, (10**6, 5380): 3.097}
one = lambda x: 8*math.exp(-x)*math.sqrt(2*x/math.pi); dev = []; sh = []
for (b, T), e0 in docE.items():
    room = float(TH-P0(T, base[b][1]))
    x1 = bis(lambda x: 8*T*T*0.0409*one(x)/one(6)-room, 1, 90); x2 = bis(lambda x: 8*T*T*(2*x/math.pi)*math.exp(-2*x)-room, 1, 90)
    e1 = bis(lambda e: m_of(e)-x1/T, .92, 12); e2 = bis(lambda e: m_of(e)-x2/T, .92, 12)
    dev.append(abs(e1-e0)); sh.append(e2-e1)
    print("  b=%.0e T=%d: one particle x=%.2f eps_c=%.3f (document %.3f) | even states only x=%.2f eps_c=%.3f, 1/(m^2 b)=%.3f | eps_c-(1/2pi)log b = %.3f"
          % (b, T, x1, e1, e0, x2, e2, 1/((x2/T)**2*b), e1-math.log(b)/2/math.pi))
xs = [(T, bis(lambda x: 8*T*T*0.0409*one(x)/one(6)-float(TH-P0(T, base[b][1])), 1, 90)) for (b, T) in docE]
print("  x - 2 log T at the six points:", " ".join("%.2f" % (x-2*math.log(T)) for T, x in xs))
chk("PLANTED (as printed) 'x = 2 log T + 6' rejected at all six points", all(x-2*math.log(T) > 9 for T, x in xs))
chk("documented eps_c reproduced within 0.01 from its own recipe", max(dev) < .01)
chk("PLANTED 'dropping the odd states moves eps_c by at most 0.05' rejected", min(sh) > .2)
bs = [1e2, 1e4, 1e6, 1e9, 1e12, 1e20, 1e40, 1e80]; c = []; w2 = []
for b in bs:
    T = math.sqrt(b)
    for _ in range(50): T = math.sqrt(b*math.log(368*T*T)/3)
    T *= 1.25; x = bis(lambda x: math.log(368*T*T*0.0409/one(6))+math.log(one(x)), 1, 1000); e = bis(lambda e: math.log(1.11*32*math.exp(math.pi/4-.5))+.5*math.log(e)-math.pi*e-math.log(x/T), .92, 1000)
    c.append(e-math.log(b)/2/math.pi); w2.append(c[-1]+math.log(math.log(b))/math.pi)
print("  eps_c-(1/2pi)log b for b=1e2..1e80:", " ".join("%.3f" % v for v in c)); print("  the same + (1/pi) log log b (should settle if the document's formula were right):", " ".join("%.3f" % v for v in w2))
chk("no log log b term: eps_c - (1/2pi) log b settles", abs(c[-1]-c[-3]) < .05)
chk("PLANTED formula with -(1/pi) log log b rejected", w2[-1]-w2[2] > .5)
print("F. persistence with different directions: per doubled side (1+t)^2/(1+t^2) <= (1+u)^4 (1+u^2)^(2a), a=0 equal directions, a=1 unequal")
def step(u, a):
    R = (1+u)**4*(1+u*u)**(2*a); return bis(lambda t: R-(1+t)**2/(1+t*t), 0, 1)
def full(s, order):
    for a in order: s = step(s, a)
    return s*s
s46 = bis(lambda t: (math.exp(1/46)-1)-2*t/(1+t*t), 0, 1); print("  P <= 1/46 gives t <= %.5f; after one doubling: equal %.5f, unequal directions %.5f" % (s46, full(s46, (0, 0, 0)), full(s46, (1, 1, 0))))
fix = bis(lambda s: s-full(s, (1, 1, 0)) , 1e-4, .02); print("  fixed point for unequal directions: t = %.5f, P = %.5f = 1/%.2f" % (fix, math.log((1+fix)**2/(1+fix*fix)), 1/math.log((1+fix)**2/(1+fix*fix))))
chk("asking P <= 1/46 in both kinds of direction still iterates", full(s46, (1, 1, 0)) < s46)
print("G. Monte Carlo of the document: excess of the loop rate over the flat-layer rate, in units of the true mass m, against 1/(m^2 b)")
ms = {1.0: .9452, 1.4: .4976, 1.8: .2128}; tab = {1.0: (1.0908, .0053, (1.2532, .0113), (1.1502, .0080), (1.1015, .0099)), 1.4: (.5927, .0042, (.8227, .0105), (.6869, .0060), (.6056, .0047)), 1.8: (.2735, .0016, (.5797, .0093), (.4012, .0027), (.3111, .0008))}
rows = sorted((1/ms[e]**2/b, e, b, (tab[e][2+i][0]-tab[e][0])/ms[e], math.hypot(tab[e][2+i][1], tab[e][1])/ms[e]) for e in ms for i, b in enumerate((10, 40, 160)))
for z, e, b, x, dx in rows: print("  1/(m^2 b)=%.3f  eps=%.1f b=%3d  excess/m = %.3f(%.3f)" % (z, e, b, x, dx))
chk("the nine points are increasing in 1/(m^2 b) within 2 sd (one curve)", all(y[3]-x[3] > -2*math.hypot(x[4], y[4]) for x, y in zip(rows, rows[1:])))
chk("PLANTED 'excess/m depends on b only' rejected", abs(rows[0][3]-[r for r in rows if r[1] == 1.8 and r[2] == 160][0][3]) > .1)
print("SUMMARY %d of %d" % (sum(ok), len(ok)))
