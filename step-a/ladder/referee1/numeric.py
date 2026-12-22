"""Numbers for referee1/REPORT.md. Floating point only. Run: python3 -I numeric.py  (numpy; about a minute, under 1 GB).

A. Z_2 gauge theory with the Wilson weight exp(-b sum_p (1 - s_p)), box number P(1;b) = 2 log Z(1,2,2,2) - log Z(2,2,2,2), exact.
   Z(2;2^3) = sum_z K(z)^2 (D*D)(z) over 2^24 spatial link fields, by Walsh-Hadamard transforms.
B. SU(2): b*(1) from the leading term 24 u^2 of P(1;b), and the bound 192 b.
C. The increments of b*(T) quoted in EVIDENCE.md against d = kappa log 2, for each starting size T0.
D. The constants of the Lean files and of PAPER.md 7.1, 7.2.
E. log 2 at a first-order point: P for two phases, any size.
"""
import math, time
import numpy as np
t0 = time.time()

# ---------- A ----------
sites = [(x, y, z) for x in range(2) for y in range(2) for z in range(2)]
idx = {s: i for i, s in enumerate(sites)}
def nxt(s, m):
    s = list(s); s[m] = (s[m] + 1) % 2; return tuple(s)
link = {(s, m): 3 * idx[s] + m for s in sites for m in range(3)}
NL = 24
def bits(*ls):
    r = 0
    for l in ls: r ^= 1 << l
    return r
plaq = [bits(link[s, m], link[nxt(s, m), n], link[nxt(s, n), m], link[s, n]) for s in sites for m in range(3) for n in range(m + 1, 3)]
star = [bits(*([link[s, m] for m in range(3)] + [link[nxt(s, m), m] for m in range(3)])) for s in sites]  # side 2: s-m = s+m
def wht(a):
    a = a.reshape((2,) * NL)
    for ax in range(NL):
        x = np.take(a, 0, ax); y = np.take(a, 1, ax)
        a = np.stack((x + y, x - y), ax)
    return a.reshape(-1)
def parity(v):
    v = v.copy()
    for k in (16, 8, 4, 2, 1): v ^= v >> k
    return (v & 1).astype(np.int8)
allv = np.arange(1 << NL, dtype=np.uint32)
nfr = np.zeros(1 << NL, dtype=np.int8)          # frustrated spatial plaquettes
for p in plaq: nfr += parity(allv & np.uint32(p))
closed = np.ones(1 << NL, dtype=bool)
for s in star: closed &= parity(allv & np.uint32(s)) == 0
wt = np.zeros(1 << NL, dtype=np.int8)
v = allv.copy()
for _ in range(NL): wt += (v & 1).astype(np.int8); v >>= 1
print("A. Z_2, exact on 2^24 fields; closed loops:", int(closed.sum()), "= 2^17:", closed.sum() == 1 << 17)
def logs(b):
    wp, wm = 1.0, math.exp(-2 * b)
    D = np.exp(-2.0 * b * nfr)                  # weight of one time slice
    c0, c1 = (wp + wm) / 2, (wp - wm) / 2
    Kh = np.where(closed, c0 ** (NL - wt.astype(float)) * c1 ** wt.astype(float), 0.0)
    K = wht(Kh)                                 # K(z) = average over temporal links of prod w(z_l g_i g_j)
    n = 1 << NL
    Z1 = K[0] * D.sum() / n                     # Tr of the kernel
    Dh = wht(D); DD = wht(Dh * Dh) / n          # (D*D)(z) = sum_x D(x) D(x+z)
    Z2 = float((K * K * DD).sum()) / n / n
    return math.log(Z1), math.log(Z2)
for b in (1 / 8832, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 4.0):
    l1, l2 = logs(b); P = 2 * l1 - l2
    print(f"   b={b:8.5f}  P(1;b)={P:.6f}  bound 192b={192*b:9.4f}  passes={P <= 1/46}")
lo, hi = 0.0, 0.5
for _ in range(9):
    m = (lo + hi) / 2; l1, l2 = logs(m)
    lo, hi = (m, hi) if 2 * l1 - l2 <= 1 / 46 else (lo, m)
print(f"   b*(1) in [{lo:.4f},{hi:.4f}];  limit b -> infinity: 3 log 2 = {3*math.log(2):.6f} (flat fields, any size)   [{time.time()-t0:.0f}s]")

# ---------- B ----------
def bessel(n, x): return sum((x / 2) ** (2 * k + n) / math.factorial(k) / math.factorial(k + n) for k in range(40))
u = lambda b: bessel(2, b) / bessel(1, b)
lo, hi = 0.0, 1.0
for _ in range(60):
    m = (lo + hi) / 2
    lo, hi = (m, hi) if 24 * u(m) ** 2 <= 1 / 46 else (lo, m)
print(f"B. SU(2): 24 u^2 = 1/46 at b = {lo:.4f} (EVIDENCE: b*(1) = 0.119); proved base range at T0=1: {1/8832:.6f}")

# ---------- C ----------
bs = {1: .119, 2: 1.28, 3: 1.90, 4: 2.08, 5: 2.18, 6: 2.257, 8: 2.371, 10: 2.448, 12: 2.506, 16: 2.597, 20: 2.668, 24: 2.729, 32: 2.837}
C0 = 24 * math.pi ** 2 / 88; kmin = 2 / (3 * C0); ln2 = math.log(2)
print(f"C. SU(2): C0 = {C0:.4f}; form 3 needs kappa > 2/(3 C0) = {kmin:.5f}, d > {kmin*ln2:.5f}; largest rate allowed by Corollary 2: 1/C0 = {1/C0:.4f}, d = {ln2/C0:.4f}")
for T0 in (1, 3, 5):
    r = [(T, bs[2 * T] - bs[T]) for T in sorted(bs) if 2 * T in bs and any(T == T0 * 2 ** k for k in range(6))]
    m = min(x[1] for x in r)
    print(f"   T0={T0}: increments " + ", ".join(f"{T}->{2*T} {x:.3f}" for T, x in r) + f"; smallest {m:.3f}, so data allow kappa up to about {m/ln2:.3f}")

# ---------- D ----------
print(f"D. 192*46 = {192*46}; exp(-0.01095) = {math.exp(-0.01095):.6f} >= 0.9891; kappa = 1/4.03: d = {ln2/4.03:.5f}; 0.172/log 2 = {0.172/ln2:.5f} > {kmin:.5f}; (3/2)C0*0.172/log 2 - 1 = {1.5*C0*0.172/ln2-1:.4f}")
bad = 0
for kap in (0.05, 0.248, 0.37, 1.0, 5.0):
    for T0_ in (1, 2, 7, 1012):
        for b in np.linspace(0, 12, 241):
            T = 2 ** math.ceil(b / (kap * ln2)) * T0_
            bad += not (T <= 2 * T0_ * math.exp(b / kap) * (1 + 1e-9) and 0.0109 / T >= 0.0109 / (2 * T0_) * math.exp(-b / kap) * (1 - 1e-9))
print("   size bound T(b) <= 2 T0 exp(b/kappa) and rate, 4820 cases, violations:", bad)

# ---------- E ----------
r = np.linspace(-30, 30, 6001)
print(f"E. two phases with free energy difference r per box: max over r of 2 log(1+e^-r) - log(1+e^-2r) = {np.max(2*np.log1p(np.exp(-r)) - np.log1p(np.exp(-2*r))):.6f} = log 2, at r = 0   [{time.time()-t0:.0f}s]")
