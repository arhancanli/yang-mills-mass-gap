# Referee 1 of INFRARED.md. Floating point, one process, no proof. Independent of ../check_infrared.py.
import math, itertools
import numpy as np
from math import log, exp, log1p, expm1
bad = 0
def check(name, ok, extra=""):
    global bad
    bad += (not ok)
    print(("ok   " if ok else "FAIL ") + name, extra)

# ---------- T2: Theorem 2 on non-free spectra symmetric in the four sides: products of sheet, vacua and lattice scalar models
def omega(w, m):
    g = np.meshgrid(*[2*np.pi*np.arange(n)/n for n in w], indexing="ij")
    s = m*m + sum(4*np.sin(k/2)**2 for k in g)
    return np.sort((2*np.arcsinh(np.sqrt(s)/2)).ravel())
def logZ_scalar(a, w, m):             # includes the zero-point energy, so that Z depends on the set of sides
    o = omega(w, m); return float(-a*o.sum()/2 - np.log1p(-np.exp(-a*o)).sum())
def lse(v):
    M = max(v); return M + log(sum(exp(x-M) for x in v))
def logZ_sheet(a, w, c):              # sum over orientations of (number of colours)^(side)
    return lse([n*log(c) for n in (a,)+tuple(w)])
class Model:
    def __init__(s, m=None, c=None, q=1): s.m, s.c, s.q = m, c, q
    def F(s, a, w):
        r = log(s.q)
        if s.m: r += logZ_scalar(a, w, s.m)
        if s.c: r += logZ_sheet(a, w, s.c)
        return r
    def top(s, w):                    # log of the largest transfer eigenvalue
        r = 0.
        if s.m: r += -omega(w, s.m).sum()/2
        if s.c: r += log(s.c)
        return r
    def gap(s, w):
        e = []
        if s.q > 1: e.append(0.)
        if s.m: e.append(omega(w, s.m)[0])
        if s.c: e.append(log(s.c))
        return min(e)
def p(M, a, w): return 2*M.F(a, w) - M.F(2*a, w)
def h(M, a, w): return M.F(a, w) - a*M.top(w)
v = cases = 0; worst = 0; sym = 0; planted = 0
for m in (None, .03, .1, .4, 1.2):
  for c in (None, 2, 3):
    for q in (1, 2, 8):
      if not (m or c or q > 1): continue
      M = Model(m, c, q)
      sym = max(sym, abs(M.F(4, (2, 6, 8))-M.F(8, (2, 6, 4))))
      for L in (2, 4, 6):
        P = p(M, L, (2*L,)*3); w4 = (4*L,)*3; H = h(M, L, w4)
        cases += 1
        v += H > p(M, L, w4)*(1+1e-9)+1e-9 or p(M, L, w4) > 27*P*(1+1e-9)+1e-9
        if expm1(h(M, 2*L, w4)) >= 1/90:
            g = L*M.gap(w4); v += g > log(90)+H+1e-9; worst = max(worst, g/(log(90)+H))
            planted += g > 0.02*(log(90)+H)      # planted wrong constant, must be caught
check("T2 L*Delta(4L) <= log 90 + h <= log 90 + 27P, %d cases" % cases, v == 0, "largest ratio %.3f, side-symmetry residual %.1e" % (worst, sym))
check("T2 planted wrong bound (factor 0.02) is caught", planted > 0, "%d violations" % planted)

# ---------- T3: formula (ii) as printed against the normalised form. Local theory = one gapped level system, hidden factor = sheet model.
print("T3 hidden sheet factor, cube side R, time R, slab width d = 1, A = 1, S(A) = 1:")
for R in (8, 16, 32, 64):
    n1 = 3*2.0**R                    # levels with eps = log 2
    p0 = 1/(1+n1*2.0**-R)            # weight of the lowest level (eps = 0); the others share 1 - p0
    d = 1; eps = log(2)
    printed = (1-p0)*(exp(-d*eps)-1)**2
    fixed = (1-p0)*(exp(d*eps)*exp(-d*eps)-1)**2
    print("   R=%2d  sum p_i |<i|1|i> - 1|^2 = %.4f (printed (ii) says -> 0);  with factor e^{d eps_i}: %.4f" % (R, printed, fixed))
check("T3 printed (ii) fails for A = 1 when typical levels have eps_i > 0", printed > .1 and fixed < 1e-12)

# ---------- IV: uniform torus gap, hidden levels, the excluding fact of row IV true for q = 1, delta < log 2, every (T_q) fails
print("IV  sheet factor: levels below delta = 0.5, and lower bound of R_q at time L, transverse (2L)^3")
okIV = True
for L in (1, 2, 4, 8, 16):
    lev = 3*2**(2*L)                  # levels with x/x_1 = 2^-L
    r = [math.comb(lev, q)*2.0**(-L*q) for q in (1, 2, 5)]
    okIV &= min(r) > 1
    print("   L=%2d  levels below delta: 1   R_1, R_2, R_5 >= %.3g, %.3g, %.3g" % (L, *r))
check("IV  all (T_q) fail although at most one level lies below delta", okIV)

# ---------- T6: massless generalised free field, (PL) fails, but G(l_k r)/G(l_k) converges to r^-2
def xK1(x):
    if x > 600: return 0.
    t = np.linspace(0, math.acosh(1+60/max(x, 1e-300)) if x > 0 else 1, 4001)
    if x < 1e-6: return 1.
    f = np.exp(-x*(np.cosh(t)-1))*np.cosh(t); return float(x*exp(-x)*np.sum((f[1:]+f[:-1])/2*np.diff(t)))
Ls = [100.0**(4**k) for k in range(0, 4)]   # L_{k+1} = L_k^4, masses 1/L_k, weights exp(-sqrt(L_k)), logs used below
def logG(s, ref=0.):                       # log(G(s)) + ref; ref is taken off inside to avoid cancellation of huge numbers
    t = []
    for L in Ls:
        x = s/L; y = xK1(x)
        if y > 0: t.append((ref-math.sqrt(L))+log(y)-log(4*math.pi**2)-2*log(s))
    return lse(t)
print("T6  masses 1/L_k, L_{k+1} = L_k^4, weights exp(-sqrt L_k); l_k = L_k^(7/8)")
dev = []
for k in (1, 2, 3):
    l = Ls[k]**.875; ref = math.sqrt(Ls[k])
    g = [exp(logG(l*r, ref)-logG(l, ref)+2*log(r)) for r in (.25, .5, 2, 4)]
    dev.append(max(abs(x-1) for x in g))
    print("   k=%d l=%.0e  r^2 G(rl)/G(l) at r=1/4,1/2,2,4: %s   -log G(l)/log l = %.3g" % (k, l, ["%.4f" % x for x in g], -logG(l)/log(l)))
mins = [min(-logG(s)/log(s) for s in np.geomspace(Ls[k]**.9, Ls[k+1]**.9, 160)) for k in range(0, 3)]
print("   min of -log G/log s on successive ranges:", ["%.3g" % x for x in mins])
check("T6  limit r^-2 reached while the power -log G/log s grows without bound", dev[2] < dev[1] < dev[0] and dev[2] < 1e-6 and mins[0] < mins[1] < mins[2])

# ---------- T5: constants, tensor algebra, E(2) invariants
xs = np.linspace(.05, 20, 800); kk = np.array([x**4*xK1(x) for x in xs])/(4*math.pi**2)
check("T5  sup x^5 K_1/(4 pi^2) < 0.332", kk.max() < .332, "%.4f" % kk.max())
eta = np.diag([1., -1, -1, -1]); 
def gens():  # null-translation generators fixing p = (1,0,0,1): J1 - K2 and J2 + K1 type, built numerically as Lorentz algebra elements killing p
    B = []
    for i in range(4):
        for j in range(i+1, 4):
            W = np.zeros((4, 4)); W[i, j] = 1; W[j, i] = -1; B.append(W@eta)      # Lambda = 1 + W eta, W antisymmetric
    pv = np.array([1., 0, 0, 1]); A = np.array([b@pv for b in B]).T
    u, s, vt = np.linalg.svd(A); ns = vt[(s > 1e-12).sum():]
    G = [sum(c*b for c, b in zip(row, B)) for row in ns]
    # keep the nilpotent ones: solve for combinations with zero rotation part (component 12)
    r = np.array([g[1, 2] for g in G]); _, _, v2 = np.linalg.svd(r.reshape(1, -1)); return [sum(c*g for c, g in zip(row, G)) for row in v2[1:]], pv
N, pv = gens()
check("T5  null translations: nilpotent and fix p", all(np.abs(np.linalg.matrix_power(g, 3)).max() < 1e-12 and np.abs(g@pv).max() < 1e-12 for g in N) and len(N) == 2)
S2 = []
for i in range(4):
    for j in range(i, 4):
        t = np.zeros((4, 4)); t[i, j] = t[j, i] = 1; S2.append(t)
rows = np.array([np.concatenate([(g@t+t@g.T).ravel() for g in N]) for t in S2]).T
s = np.linalg.svd(rows, compute_uv=False); dim = 10-(s > 1e-10).sum()
inv = [np.outer(pv, pv), eta]
check("T5  invariant symmetric tensors at p^2=0: dimension 2, spanned by pp and eta", dim == 2 and all(np.abs(g@t+t@g.T).max() < 1e-12 for g in N for t in inv))
# 00-component of spin 2 and spin 0 projectors
for M, P3 in ((.01, 1.3), (.5, .7)):
    q = np.array([math.hypot(M, P3), 0, 0, P3]); t = eta-np.outer(eta@q, eta@q)/M**2
    a0 = t[0, 0]**2; a2 = t[0, 0]**2*(1-1/3); assert abs(a0/(P3/M)**4-1) < 1e-6 and abs(np.trace(eta@t)-3) < 1e-6 and a2 > 0
check("T5  00-components (|p|/M)^4 and (2/3)(|p|/M)^4, trace of t = 3", True)

# ---------- charge parity
rmax = exp(-(4*log(4/3)-.575)); check("charge parity: D_0 < 0.575 gives P(odd) >= 0.218", (1-rmax)/2 >= .218, "%.4f" % ((1-rmax)/2))
print("planted wrong case caught; failures:", bad)
