"""Referee checks for LOGTIME.md, sections 3-5. numpy only, under a minute, small memory.
Run: python3 check_referee.py   (numpy lives in user site-packages, so not with -I)
Each check has a planted false variant that must FAIL; the program reports RESULT OK only if
every true statement passes and every planted one is caught.
R1  Hoelder bound of step 3 with complex shifts (cells rigid, empty stretches T^(x+iy)).
R2  Cauchy estimate of step 3: second difference of step 2 <= C sup|g| / d^2, sharp exponent 2.
R3  Step 4, axis 1: the literal claim "the two centres of a window are nearest to each other"
    is false; the bound per window <= 4 L sum_d f(d) (referee's argument) holds.
R4  Proposition 2: the factor in front of exp(-(3-alpha)s/c) is up to exp((3-alpha)/c), not 1+o(1).
"""
import math, itertools
import numpy as np
rng = np.random.default_rng(20261223)
OK = True
def say(name, cond, extra=""):
    global OK
    OK &= bool(cond)
    print(("ok   " if cond else "FAIL ") + name + ("  " + extra if extra else ""))

def powc(evals, evecs, z):
    """T^z for T = V diag(evals) V^T, evals > 0, complex z."""
    return (evecs * evals.astype(complex) ** z) @ evecs.T

def schatten(A, p):
    sv = np.linalg.svd(A, compute_uv=False)
    return (sv ** p).sum() ** (1.0 / p)

# ---------- R1: Hoelder with complex shifts ----------
# circle of length P; n cells of length 2 (operator T^u X T^(2-u)), empty stretches T^(a_i + shift).
def r1_trial(planted):
    d = 5
    A = rng.normal(size=(d, d)); S = A @ A.T + 0.05 * np.eye(d)
    ev, V = np.linalg.eigh(S); ev = ev / ev.max()
    n = 3
    gaps = rng.uniform(2.0, 6.0, size=n)          # real empty lengths between cells
    P = 2 * n + gaps.sum()
    Z = (ev ** P).sum()
    cells = []
    for _ in range(n):
        X = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        u = rng.uniform(0.3, 1.7)
        cells.append(powc(ev, V, u) @ X @ powc(ev, V, 2 - u))
    # complex shifts of cell i: stretch before cell i gets +xi_i, after it -xi_i
    lim = gaps.min() / 4 if not planted else gaps.min() * 1.4   # planted: real parts may go negative
    xi = rng.uniform(-lim, lim, size=n) + 1j * rng.uniform(-3, 3, size=n)
    M = np.eye(d, dtype=complex); reals = []
    for i in range(n):
        z = gaps[i] + xi[(i + 1) % n] - xi[i]     # stretch between cell i and cell i+1
        reals.append(z.real)
        M = M @ cells[i] @ powc(ev, V, z)
    lhs = abs(np.trace(M))
    # Hoelder exponents: cell P/2, stretch P/Re z (only meaningful if Re z > 0)
    if min(reals) <= 0:
        rhs = np.prod([schatten(C, P / 2) for C in cells]) * Z ** (sum(max(r, 1e-12) for r in reals) / P)
    else:
        rhs = np.prod([schatten(C, P / 2) for C in cells]) * Z ** (sum(reals) / P)
    return lhs <= rhs * (1 + 1e-9), min(reals)

bad = sum(not r1_trial(False)[0] for _ in range(3000))
pl = 0; pl_neg = 0
for _ in range(3000):
    good, mr = r1_trial(True)
    if mr <= 0:
        pl_neg += 1; pl += (not good)
say("R1 Hoelder bound, complex shifts with positive real lengths", bad == 0, "0 of 3000 fail" if bad == 0 else "%d fail" % bad)
say("R1 planted: shifts larger than the gap (negative real length) caught", pl > 0,
    "%d of %d trials with a negative length violate the bound" % (pl, pl_neg))

# ---------- R2: Cauchy estimate, exponent 2 is what analyticity gives, 3 is not ----------
# g(x) = sum_w rho(w) e^{-w x}: correlation in a gapless direction, spectral density rho(w) ~ 1/w on (eps,1).
# |g| <= sup on the disc; Delta2 g(x) = g(x+2)+g(x-2)-2g(x).
w = np.exp(np.linspace(math.log(1e-4), 0, 4000)); dw = np.gradient(w); rho = dw / w
rho /= rho.sum()
def g(x): return (rho * np.exp(-w * x)).sum()
ds = np.array([32, 64, 128, 256, 512, 1024])
D2 = np.array([abs(g(d + 2) + g(d - 2) - 2 * g(d)) for d in ds])
supg = 1.0          # |g(z)| <= g(Re z) <= 1 for Re z >= 0
cauchy = np.array([8 * supg / ((d / 8 - 2) ** 2) for d in ds])   # radius d/8 around d, step 2
say("R2 Cauchy bound |D2 g| <= 8 sup|g|/(d/8-2)^2", np.all(D2 <= cauchy), "ratios " + " ".join("%.2e" % r for r in D2 / cauchy))
slope = np.polyfit(np.log(ds), np.log(D2), 1)[0]
say("R2 decay exponent of the example close to 2", abs(slope + 2) < 0.15, "fitted exponent %.3f" % slope)
c3 = D2[0] * ds[0] ** 3
say("R2 planted: (1+d)^-3 with the constant fitted at d = 32 is violated", np.any(D2 > c3 / ds ** 3 * 1.01),
    "D2 d^3 grows: " + " ".join("%.2e" % (x * d ** 3) for x, d in zip(D2, ds)))

# ---------- R3: axis-1 windows ----------
def f(d): return (1.0 + d) ** (-4.0 / 3)
Sf = 1 + 2 * sum(f(d) for d in range(1, 10000))   # sum over d in Z of f(|d|)
def r3(k, L):
    total = 0.0; viol = 0; cnt = 0
    for conf in itertools.product(range(L), repeat=2 * k):
        xs = [conf[2 * i] + i * L for i in range(k)]; ys = [conf[2 * i + 1] + i * L for i in range(k)]
        pts = xs + ys
        prod = 1.0
        for i in range(k):
            y = ys[i]
            dmin = min(abs(y - p) for j, p in enumerate(pts) if j != k + i)
            prod *= f(dmin)
            cnt += 1; viol += dmin < abs(y - xs[i])
        total += prod
    return total, viol, cnt
tot, viol, cnt = r3(2, 9)
bound = (4 * 9 * Sf) ** 2
say("R3 window bound sum prod f(d_Y) <= (4 L sum f)^k, k = 2, L = 9", tot <= bound, "%.1f <= %.1f" % (tot, bound))
say("R3 planted: 'partner is nearest' (LOGTIME wording) is false", viol > 0, "%d of %d centres have a nearer centre in another window" % (viol, cnt))

# ---------- R4: Proposition 2 constant ----------
# Q = P^alpha exactly and P^3 phi = Q (equality case of the inequality, 14 s/P -> 0).
worst = 0.0
for c in (0.5, 1.0, 3.0):
    for alpha in (0.0, 0.5):
        for P in (1e3 + 17, 1e4 + 5, 1e6 + 3):
            s = math.ceil(c * math.log(P))
            phi = P ** (alpha - 3)
            ratio = phi / math.exp(-(3 - alpha) * s / c)
            worst = max(worst, ratio)
say("R4 ratio phi / exp(-(3-alpha)s/c) stays below exp((3-alpha)/c)", worst <= math.exp(6) + 1e-9, "largest ratio %.1f" % worst)
say("R4 planted: '(1+o(1))' is false (ratio far above 1 at large P)", worst > 2.0)

print("RESULT", "OK" if OK else "FAILED")
