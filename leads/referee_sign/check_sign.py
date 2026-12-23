"""Referee checks for box-number/sign/SIGN.md. Own code, numpy only, written without running filt.py.
(1) One open spatial plaquette, SU(2) Wilson, n time steps. Class functions of the holonomy, character basis.
    Link factors u_n and the plaquette matrix W are computed by midpoint quadrature in theta (no Bessel functions),
    so this is independent of filt.py, which uses scipy's Bessel functions.
    Analytic check: at large b the gap must tend to 2*arccosh(3) = 3.5255 (discrete-time oscillator, mass b/4 from 4 links,
    spring b); a continuum oscillator would give 4.  PLANTED: (a) 2 links instead of 4, (b) "the gap tends to 4".
(2) Proposition 4, hypothesis (Cov), for a free boson in 1+1 dimensions on a large circle:
    (1/L) log Tr exp(-B H + y P) against B p(sqrt(B^2 - y^2)); monotonicity under (B,y) -> (B+s,y+s); l^2 p(l) non-increasing.
    PLANTED: (Cov) with sqrt(B^2-y^2) in place of the prefactor B.
Floating point; not a proof."""
import numpy as np

M = 6000
th = np.pi * (np.arange(M) + 0.5) / M
mu = (2 / np.pi) * np.sin(th) ** 2 * (np.pi / M)          # Haar measure on class functions, midpoint weights

def chars(N):
    n = np.arange(N)[:, None]
    return np.sin((n + 1) * th[None, :]) / np.sin(th)[None, :]

def transfer(b, N=140, links=4):
    X = chars(N); w = np.exp(b * (np.cos(th) - 1))
    c = X @ (w * mu)                                         # c_n = int e^{b(cos-1)} chi_n dmu
    u = c / ((np.arange(N) + 1) * c[0])                      # u_n = I_{n+1}/I_1
    W = (X * (w * mu)) @ X.T                                 # <chi_m, e^{b cos} chi_n>
    d = u ** (links / 2)
    return d[:, None] * W * d[None, :], u

def spectrum(b, **k):
    T, _ = transfer(b, **k)
    e = np.sort(np.linalg.eigvalsh(T))[::-1]
    return np.maximum(e / e[0], 0)

def hP(e, n):
    h = lambda m: np.log1p(np.sum(e[1:] ** m))
    return 2 * h(n) - h(2 * n)

out = []
pr = lambda s: (print(s), out.append(s))
ok = True

# sanity: u_n against the large-b formula exp(-n(n+2)/(2b)) and the known value u_1(b)=I_2/I_1 at b=2 (I_2(2)/I_1(2)=0.4318)
from math import factorial
Iser = lambda nu, x: sum((x / 2) ** (2 * j + nu) / (factorial(j) * factorial(j + nu)) for j in range(60))   # power series
_, u = transfer(2.0)
ref = [Iser(n + 1, 2.0) / Iser(1, 2.0) for n in range(6)]
pr("sanity u_n(2), n=1..5, quadrature vs power series of I_{n+1}/I_1: max diff %.1e" % max(abs(u[n] - ref[n]) for n in range(1, 6)))
ok &= max(abs(u[n] - ref[n]) for n in range(1, 6)) < 1e-10

pr("(1) open plaquette: gap = -log(l1/l0); P = 2h(n)-h(2n); dP/db by central difference, relative step 1e-3")
neg_hi = True; pos_lo = True
for b in (0.5, 1, 2, 3, 4, 8, 16, 32):
    e = spectrum(b); ep = spectrum(b * 1.001); em = spectrum(b * 0.999)
    ds = [(hP(ep, n) - hP(em, n)) / (0.002 * b) for n in (1, 2, 4, 8, 16)]
    pr("  b=%-4g gap=%.5f  dP/db: " % (b, -np.log(e[1])) + " ".join("%+.2e" % x for x in ds))
    if b >= 4: neg_hi &= all(x < 0 for x in ds)
    if b <= 2: pos_lo &= all(x > 0 for x in ds)
pr("  claim 'positive for b<=2, negative for b=4..32 at n=1..16': %s / %s" % (pos_lo, neg_hi))
ok &= neg_hi and pos_lo

target = 2 * np.arccosh(3.0)
gaps = {b: -np.log(spectrum(b)[1]) for b in (32, 64, 128, 256)}
pr("  large b: " + ", ".join("b=%d %.5f" % (b, g) for b, g in gaps.items()) + "  target 2 arccosh 3 = %.5f" % target)
# extrapolate in 1/b from the last two points
g1, g2 = gaps[128], gaps[256]; ext = 2 * g2 - g1
pr("  linear extrapolation in 1/b: %.5f (diff %.1e)" % (ext, ext - target)); ok &= abs(ext - target) < 5e-3
pr("  PLANTED (b): 'gap tends to 4' -> extrapolation differs from 4 by %.3f: %s" % (4 - ext, "caught" if abs(4 - ext) > 0.1 else "MISSED"))
ok &= abs(4 - ext) > 0.1
gp = {b: -np.log(np.sort(np.linalg.eigvalsh(transfer(b, links=2)[0]))[::-1][1] / np.linalg.eigvalsh(transfer(b, links=2)[0]).max()) for b in (128, 256)}
ext2 = 2 * gp[256] - gp[128]
pr("  PLANTED (a): 2 links -> extrapolated gap %.4f, oscillator with mass b/2 gives 2 arccosh 2 = %.4f; differs from the 4-link value: %s"
   % (ext2, 2 * np.arccosh(2.0), "caught" if abs(ext2 - target) > 0.5 else "MISSED"))
ok &= abs(ext2 - target) > 0.5 and abs(ext2 - 2 * np.arccosh(2.0)) < 5e-3

pr("(2) Proposition 4, free boson in 1+1, mass m=1, circle L=4000 (sum over modes)")
L = 4000.0; k = 2 * np.pi * np.arange(-200000, 200001) / L; om = np.sqrt(k * k + 1.0)
lnZ = lambda B, y: -np.sum(np.log(-np.expm1(-B * om + y * k))) / L
def p(l):            # vacuum-subtracted pressure at inverse temperature l, infinite volume
    q = np.linspace(-60, 60, 400001); w = np.sqrt(q * q + 1); return -np.trapezoid(np.log(-np.expm1(-l * w)), q) / (2 * np.pi) / l
worst = 0; worst_pl = 0
for B, y in ((1, 0), (1, .5), (2, 1.2), (3, 2.5), (1.5, -1.0)):
    a = lnZ(B, y); c = B * p(np.sqrt(B * B - y * y)); c2 = np.sqrt(B * B - y * y) * p(np.sqrt(B * B - y * y))
    worst = max(worst, abs(a / c - 1)); worst_pl = max(worst_pl, abs(a / c2 - 1))
    pr("  B=%.1f y=%+.1f  (1/L)logTr=%.6f  B p(sqrt)=%.6f  planted sqrt p(sqrt)=%.6f" % (B, y, a, c, c2))
pr("  (Cov) relative error %.1e; planted prefactor relative error %.2f: %s" % (worst, worst_pl, "caught" if worst_pl > 0.05 else "MISSED"))
ok &= worst < 1e-3 and worst_pl > 0.05
mono = all(lnZ(B + s, y + s) <= lnZ(B, y) + 1e-12 for B, y in ((1, 0), (2, 1.2), (3, -2)) for s in (0.1, 0.5, 2))
ls = np.array([0.2, 0.5, 1, 2, 4, 8]); f = ls ** 2 * np.array([p(l) for l in ls])
pr("  monotone under (B,y)->(B+s,y+s): %s;  l^2 p(l) at l=%s: %s  non-increasing: %s" % (mono, ls.tolist(), np.round(f, 5).tolist(), bool(np.all(np.diff(f) <= 0))))
ok &= mono and bool(np.all(np.diff(f) <= 0))
pr("RESULT %s" % ("OK" if ok else "FAIL"))
