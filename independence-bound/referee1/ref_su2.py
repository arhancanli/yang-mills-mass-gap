# Referee program 2 for INDEPENDENCE.md: Theorem 3 (geometry of step 2, constants, table), Theorem 2 numbers, section 6.
# Own code; no import from the author's programs.  Run: python -I ref_su2.py
import numpy as np, itertools, math, time
from mpmath import mp, mpf, iv, quad, besseli, exp, sqrt, log, pi, sin, cos, e as E1
T0 = time.time(); rng = np.random.default_rng(77); fails = 0; mp.dps = 30
def out(ok, s):
    global fails; fails += (not ok); print(("ok    " if ok else "FAIL  ") + s, flush=True)
def planted(c, s): out(c, "[planted, must be refused] " + s)
# ---- A. step 2 on a real torus, derivative by finite differences, one plaquette at a time
def Q(a, b): return np.array([a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2], a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
C = lambda a: a * np.array([1, -1, -1, -1.]); V = lambda a: a * np.array([0, 1, 1, 1.]); one = np.array([1., 0, 0, 0])
def geometry(n, m, spread):
    st = lambda x, u, k=1: tuple((c + k * (i == u)) % n for i, c in enumerate(x)); S = list(itertools.product(range(n), repeat=4)); U = {}
    for x in S:
        for u in range(4):
            v = np.r_[1., spread * rng.normal(size=3)]; U[x, u] = v / np.linalg.norm(v)
    cen = lambda x: tuple(((c + n // 2) % n) - n // 2 for c in x); box = {x for x in S if all(-m <= c <= m for c in cen(x))}
    if n == 2 * m + 1: box = set(S)
    # comb gauge from its definition: path from x to 0, last coordinate first
    g = {}
    def G(x):
        if x in g: return g[x]
        c = cen(x); nz = [i for i in range(4) if c[i]]
        if not nz: g[x] = one; return one
        i = nz[-1]
        if c[i] > 0: y = st(x, i, -1); r = Q(C(U[y, i]), G(y))
        else: y = st(x, i); r = Q(U[x, i], G(y))
        g[x] = r; return r
    W = {(x, u): Q(Q(C(G(x)) if x in box else one, U[x, u]), G(st(x, u)) if st(x, u) in box else one) for x in S for u in range(4)}
    inb = {(x, u) for x in box for u in range(4) if st(x, u) in box and not (n == 2 * m + 1 and False)}
    tree = {l for l in inb if abs(W[l][0] - 1) < 1e-13}; free = inb - tree; a = {l: V(W[l]) for l in free}; q = lambda l: np.linalg.norm(W[l] - one) if l in inb else None
    eps = 1e-5
    def mv(l, h):
        if l not in free: return W[l]
        ang = h * np.linalg.norm(a[l]); d = a[l] / (np.linalg.norm(a[l]) + 1e-300); return Q(W[l], np.r_[math.cos(ang), math.sin(ang) * d[1:]])
    cnt = {}; e_in = e_out = 0; r2 = r2p = rs = 0
    for x in S:
        for u in range(4):
            for v in range(u + 1, 4):
                L = [(x, u), (st(x, u), v), (st(x, v), u), (x, v)]; k = sum(l in inb for l in L); inside = all(y in box for y in (x, st(x, u), st(x, v), st(st(x, u), v)))
                cnt[(inside, k)] = cnt.get((inside, k), 0) + 1
                P = lambda h: Q(Q(mv(L[0], h), mv(L[1], h)), Q(C(mv(L[2], h)), C(mv(L[3], h)))); D = -(P(eps)[0] - P(-eps)[0]) / (2 * eps); Up = P(0); F = V(Up)
                z = np.zeros(4); A = [a.get(l, z) for l in L]; Sg = A[0] + Q(Q(W[L[0]], A[1]), C(W[L[0]])) - Q(Q(W[L[3]], A[2]), C(W[L[3]])) - A[3]; Sw = A[0] + Q(Q(W[L[0]], A[1]), C(W[L[0]])) + Q(Q(W[L[3]], A[2]), C(W[L[3]])) - A[3]
                if inside:
                    e_in = max(e_in, abs(D - Sg @ F)); r2p = max(r2p, abs(D - Sw @ F)); qq = [np.linalg.norm(W[l] - one) for l in L]; e2 = sum(qq[i] * qq[j] for i in range(4) for j in range(i)); rs = max(rs, np.linalg.norm(F - Sg) / (e2 + 1e-300) if e2 > 1e-9 else 0)
                elif k: e_out = max(e_out, abs(D) - sum(np.linalg.norm(W[l] - one) for l in L if l in inb) * np.linalg.norm(F))
    # inequality before (1): q_l <= sum over i > mu of |1 - rectangle holonomy|
    worst = 0
    if n > 2 * m + 1:
        def line(x, i, k):
            r = one
            for _ in range(abs(k)):
                if k > 0: r = Q(r, U[x, i]); x = st(x, i)
                else: x = st(x, i, -1); r = Q(r, C(U[x, i]))
            return r, x
        for (x, u) in free:
            c = cen(x); s = 0; y = x
            for i in range(3, u, -1):
                r1, z1 = line(y, i, -c[i]); r2_, z2 = line(st(y, u), i, -c[i]); s += np.linalg.norm(Q(Q(Q(C(r1), U[y, u]), r2_), C(U[z1, u])) - one); y = z1
            worst = max(worst, np.linalg.norm(W[x, u] - one) / s)
    return cnt, len(tree), len(free), e_in, r2p, e_out, rs, worst
for n, m in ((4, 1), (5, 1), (6, 2)):
    c, t, f, ei, rp, eo, rs, w = geometry(n, m, .5); M = 2 * m + 1
    ok = t == M**4 - 1 and f == 3*M**4 - 4*M**3 + 1 and set(c) <= {(True, 4), (False, 0), (False, 1)} and c[(True, 4)] == 6*M*M*(M-1)**2 and c[(False, 1)] == 6 * 4 * M**3 * (M-1) - 4 * c[(True, 4)] and ei < 1e-8 and eo < 1e-8 and rs <= 1 + 1e-12 and w <= 1 + 1e-12
    out(ok, f"step 2 on {n}^4, box side {M}: tree {t}, free links {f}, plaquettes (inside, links in box) {c}; |X S_p - Sig.F| <= {ei:.0e}; sticking out: excess {eo:.0e}; |F-Sig|/e_2 <= {rs:.3f}; q_l/(sum of rectangles) <= {w:.3f}")
    if n == 4: planted(rp > .1, f"wrong sign of the third link in Sig_p: defect {rp:.2f}")
c, t, f, *_ = geometry(3, 1, .5); planted(any(k > 1 for (i, k) in c if not i) or c[(True, 4)] != 6 * 9 * 4, f"n = 2m+1 allowed (box wraps): {c}")
# ---- divergence and integration by parts for one link, weight exp(-b s): b E sin^2 = 3 E cos
for b in (1, 7): 
    I = lambda f: quad(lambda t: f(t) * exp(b * cos(t)) * sin(t) ** 2, [0, pi]); d3 = b * I(lambda t: sin(t) ** 2) - 3 * I(cos); d2 = b * I(lambda t: sin(t) ** 2) - 2 * I(cos)
    if b == 7: planted(abs(d2) > 1, "divergence 2 cos"); 
    out(abs(d3) < 1e-20, f"b E sin^2(theta) = 3 E cos(theta) at b = {b}")
# ---- B. lattice sums by plain enumeration of (x2,x3,x4); x1 enters only through multiplicities
def sums(ms):
    M = [2 * m + 1 for m in ms]; ax = [np.arange(-m, m + 1) for m in ms]; sh = (M[1], M[2], M[3]); r = [np.sqrt(np.abs(a)).astype(float) for a in ax]
    c = [None, r[1][:, None, None], r[2][None, :, None], r[3][None, None, :]]; rr = [None] + [np.abs(ax[i]) for i in (1, 2, 3)]
    def R(mu, shift=None):                                              # R_mu at x or at x + e_shift, on the whole grid
        s = np.zeros(sh)
        for i in range(mu + 1, 4):
            z = np.sqrt(np.abs(ax[i] + (1 if i == shift else 0))).astype(float); s = s + z.reshape([-1 if k == i else 1 for k in (1, 2, 3)])
        return s
    def cutoff(A, dirs):
        ix = [slice(None)] * 3
        for d in dirs:
            if d > 0: ix[d - 1] = slice(0, M[d] - 1)
        return A[tuple(ix)]
    Nin = Cu = Bo = Qs = 0
    for u in range(4):
        a = R(u); mult = (M[0] - 1) if u == 0 else M[0]; Qs += mult * (cutoff(a, [u]) ** 2).sum()
        for v in range(4):
            if v == u: continue
            if v == 0: Bo += 2 * cutoff(a, [u]).sum()
            else:
                A = cutoff(a, [u]); Bo += mult * (np.take(A, 0, axis=v - 1).sum() + np.take(A, -1, axis=v - 1).sum())
            if v > u:
                q = [cutoff(t, [u, v]) for t in (R(u), R(u, v), R(v), R(v, u))]; s1 = sum(q); s2 = sum(t * t for t in q)
                Cu += mult * ((s1 * s1 - s2) / 2).sum(); Nin += mult * q[0].size
    V4 = M[0] * M[1] * M[2] * M[3]; links = sum(V4 // M[i] * (M[i] - 1) for i in range(4)); N = links - (V4 - 1)
    return N / Nin, Bo / Nin, Cu / Nin, Qs / Nin
def bounds(b, x, S):
    nt, B, Cu, Qs = [mpf(t) for t in S]; b = mpf(b); x = mpf(x); rho = sqrt(2 * x / b); tail = 24 * b * (2 * b) ** (-mpf(1) / 2) * (2 * E1 / 3) ** (mpf(3) / 2) * (x + 1) * exp(-x); s2 = 8 / b * (2 ** mpf(1.5) - 1)
    return (3 * nt - tail) / (1 + B + rho * Cu + mpf(3) / 2 * Qs / b), (3 * nt + s2 + tail) / (1 - B - rho * Cu)
def sep(ms):                                                              # the same sums from one-dimensional means, 30 digits
    M = [2 * m + 1 for m in ms]; s = [[sqrt(mpf(k)) for k in range(m + 1)] for m in ms]; V4 = mpf(1); al = [2 * sum(z) / k for z, k in zip(s, M)]; be = [mpf(m * (m + 1)) / k for m, k in zip(ms, M)]
    for k in M: V4 *= k
    f = [mpf(k - 1) / k for k in M]; g = [(2 * sum(z) - z[-1]) / (2 * m) for z, m in zip(s, ms)]       # mean of r(x) over x = -m..m-1
    h = [sum(z[k] * z[k + 1] for k in range(m)) / m for z, m in zip(s, ms)]                             # mean of r(x) r(x+1)
    ab = lambda A, B: sum((be[i] if i == j else al[i] * al[j]) for i in A for j in B); Nin = sum(f[u] * f[v] for u in range(4) for v in range(u)); Cu = Bo = Qs = mpf(0)
    for u in range(4):
        H = [i for i in range(1, 4) if i > u]; Qs += f[u] * ab(H, H)
        for v in range(4):
            if v != u: Bo += f[u] * mpf(2) / M[v] * (sum(al[i] for i in H if i != v) + (s[v][-1] if v > u else 0))
        for v in range(u + 1, 4):                                             # e_2 = R R' + Rv^2 + 2 Rv (R + R'), R = A + r_v(x), R' = A + r_v(x+1)
            A = [i for i in H if i != v]; K = [i for i in range(1, 4) if i > v]; sA = sum(al[i] for i in A); sK = sum(al[i] for i in K)
            Cu += f[u] * f[v] * (ab(A, A) + 2 * sA * g[v] + h[v] + ab(K, K) + 2 * (2 * ab(K, A) + 2 * sK * g[v]))
    return (sum(f) - 1 + 1 / V4) / Nin, Bo / Nin, Cu / Nin, Qs / Nin
doc = {8: ((1320, 46, 33, 33), "1.005", "2.980", "0.99"), 9: ((2720, 95, 68, 68), "1.122", "2.282", "0.58"), 10: ((5760, 201, 144, 144), "1.217", "1.961", "0.37"), 12: ((25440, 890, 636, 636), "1.350", "1.688", "0.17"), 14: ((115200, 4031, 2880, 2880), "1.425", "1.583", "0.079")}
for k, (ms, lo, hi, J) in doc.items():
    b = 10 ** k; S = sep(ms)
    if k <= 9: S0 = sums(ms); out(max(abs(float(a) - c) for a, c in zip(S, S0)) < 1e-7 * max(map(float, S)), f"lattice sums of box {ms}: enumeration = one-dimensional means, {[round(c, 5) for c in S0]}")
    l, h, x = min(((*bounds(b, x, S), x) for x in np.arange(14, 40, .25)), key=lambda t: t[1] - t[0]); j = (h - l) / 2
    out(abs(l - mpf(lo)) < .004 and abs(h - mpf(hi)) < .004 and abs(j - mpf(J)) < .006, f"table, b = 1e{k}, box {ms}, needs n >= {2*ms[0]+2}: {float(l):.5f} <= 2 b sbar <= {float(h):.5f}, b J <= {float(j):.5f} (x = {x}); printed as bounds: " + ", ".join(f"{q} {'ok' if o else 'ROUNDED THE WRONG WAY'}" for q, o in ((lo, mpf(lo) <= l), (hi, mpf(hi) >= h), (J, mpf(J) >= j))))
    if k == 8: J8 = max(float((lambda t: (t[1] - t[0]) / 2)(bounds(b * mpf(10) ** f, x + .6 * math.log(10) * f, S))) for f in np.linspace(0, 6, 400)); out(J8 <= .99, f"same box for all b in [1e8, 1e14], x = x0 + 0.6 log(b/1e8): largest b J bound {J8:.4f}")
print("      isotropic boxes: worst constants against 3, 14.4, 5.3 of the text")
W = []
for m in (1, 2, 3, 4, 6, 9, 14, 25, 60):
    nt, B, Cu, Qs = sums((m,) * 4); W.append((B * m**.5, Cu / m, 1.5 * Qs / m, (nt * 3 - 1.5) * 2 * m))
W = np.array(W); out((W.max(0) <= [3, 14.4, 5.3, 1]).all(), f"sup over m = 1..60: {W.max(0).round(3)}; at m = 60: {W[-1].round(3)}")
def closed(b, c0=mpf('0.17'), kB=3, kC=mpf('14.4'), kQ=mpf('5.3')):
    b = mpf(b); L = log(b); t = (L / b) ** (mpf(1) / 6); m = mp.ceil(c0 / t**2); rho = sqrt(2 * L / b); eps = kB / sqrt(m) + kC * m * rho; de = kQ * m / b
    e1 = mpf('14.7') / b + mpf('41.5') * sqrt(b) * (L + 1) / b; hi = (mpf(3) / 2 + 1 / (2 * m) + e1) / (1 - eps); lo = (mpf(3) / 2 - e1) / (1 + eps + de); return float((hi - lo) / 2 / t), float((hi - mpf(3) / 2) / 2 / t), float((mpf(3) / 2 - lo) / 2 / t), int(m), float(eps)
r = {k: closed(mpf(10) ** k) for k in (9, 12, 15, 20, 40)}; out(all(r[k][0] <= 21 for k in r if k >= 12), "closed form, b J/(log b/b)^(1/6), upper and lower deviation, m, eps: " + "; ".join(f"1e{k}: {v[0]:.2f}, {v[1]:.2f}, {v[2]:.2f}, {v[3]}, {v[4]:.3f}" for k, v in r.items()))
g = [closed(mpf(10) ** k)[0] for k in np.arange(12, 60, .05)]; out(max(g) <= 21, f"scan 1e12..1e60: largest constant {max(g):.2f}"); planted(r[9][0] > 21, f"constant 21 at b = 1e9: {r[9][0]:.1f}")
b0 = next(k for k in np.arange(8, 13, .01) if closed(mpf(10) ** k)[0] <= 21); print(f"      the constant 21 holds from b = 10^{b0:.2f}; with the exact limits 7/3, 6.69, 1.64 of the lattice sums and m ~ 0.22 t^-2 it would be about {closed(mpf(10)**12, mpf('0.22'), mpf(7)/3, mpf('6.8'), mpf('1.7'))[0]:.1f}")
# ---- tail and moments from Theorem A
z = lambda x: 2 * besseli(1, x) * exp(-x) / x if x else mpf(1)
xs = [mpf(10) ** (mpf(k) / 8) for k in range(-16, 41)]; f = [z(x) * x ** mpf(1.5) for x in xs]; out(all(b > a for a, b in zip(f, f[1:])), "zeta(x) x^(3/2) increases, x from 0.01 to 1e5")
ok = all(min(exp(-nu * s0) * z(b - nu) / z(b) for nu in [b - mpf(3) / (2 * s0)]) <= (2 * E1 * b * s0 / 3) ** mpf(1.5) * exp(-b * s0) * (1 + mpf(10) ** -20) for b in (5, 50, 1000) for s0 in (mpf(2) / b, mpf(8) / b, mpf('.35')) if b * s0 >= 1.5); out(ok, "tail bound (2 e b s/3)^(3/2) e^(-b s) from Theorem A, b s >= 3/2")
out(all(log(1 / z(mpf(b))) <= min(mpf(b), 1 + mpf(3) / 2 * log(b)) for b in np.geomspace(1, 1e6, 60)), f"log 1/zeta <= min(b, 1 + 1.5 log b) for b >= 1; at b = 1: {float(log(1/z(mpf(1)))):.4f}")
P2 = lambda b, w: 6 * w * (-log(z(mpf(b))) - b * (1 - besseli(2, b) / besseli(1, b))); print(f"      Proposition 2 at T = 2 with the free mean: P <= {float(P2(.022, 64)):.5f} at b = 0.022, {float(P2(.023, 64)):.5f} at 0.023; leading form 48 b^2 = {48*.022**2:.5f}")
# ---- C. section 6
def coef(fn, r, dps=60):
    with mp.workdps(dps): return quad(lambda t: fn(cos(t)) * sin(r * t) * sin(t) * 2 / pi, [0, pi / 2, pi]) / r
F = lambda B, P: (lambda c: exp(B * (((1 + c) / 2) ** P - 1))); k1 = coef(F(mpf('.05'), mpf(3) / 2), 1, 30); k = [coef(F(mpf('.05'), mpf(3) / 2), r, 30) / k1 for r in range(1, 6)]
out(k[3] < 0, f"P = 3/2, B = 0.05: normalised coefficients {[float('%.3g' % t) for t in k]} (negative at 2j = 3)")
def ser(b, bA, rmax):                                                    # exp(b c + bA (4c^2-1)): exact Fourier-Bessel sums, high precision
    return [coef(lambda c: exp(b * (c - 1) + bA * (4 * c * c - 4)), r, 60) for r in range(1, rmax)]
for b, bA in ((2, mpf('-0.1')), (8, mpf('-0.5'))): c = ser(b, bA, 26); i = [r + 1 for r, v in enumerate(c) if v < 0]; out(bool(i), f"mixed action b = {b}, adjoint {float(bA)}: first negative coefficient at dimension r = {i[0] if i else None}, relative size {float(c[i[0]-1]/c[0]) if i else 0:.1e}")
q = [float(besseli(r, 12) / besseli(r, 10) / (besseli(1, 12) / besseli(1, 10))) for r in (1, 5, 20, 60)]; out(q[-1] > 1e3, f"raising 10 -> 12: multiplier ratio at r = 1, 5, 20, 60: {[float('%.3g' % t) for t in q]}")
# ---- D. Corollary 4: optimisation of x, all eta < del <= 3/4
bad = 0
for eta in np.linspace(0, .749, 76):
    for d in np.linspace(eta + 1e-6, .75, 200):
        D = d - eta; x1 = D / (1.5 + 2 * eta); x2 = 2 * D / 3; up = 6 * (x1 * (.75 + d) + (.75 + eta) * math.log1p(-x1)); lw = 6 * ((.75 - eta) * math.log1p(x2) - x2 * (.75 - d)); bad += up < D * D * (1 - 1e-6) - 1e-14 or lw < D * D * (1 - 1e-6) - 1e-14 or x1 > .5 or x2 > .5
eta2 = 21 * (2 * math.log(1e12) / 2e12) ** (1 / 6); out(bad == 0 and eta2 < .75, f"Corollary 4: with x = D/(3/2+2 eta) and x = 2D/3, D = del-eta: both exponents >= D^2; eta at b = 2e12: {eta2:.3f}")
# ---- D2. large plaquettes in EVERY surrounding: a link position with s_1 >= s0 costs at most 6 s0 more than the best one
W6 = rng.normal(size=(20000, 6, 4)) * np.array([1, 1, 1, 1.]) + rng.exponential(2, size=(20000, 1, 1)) * np.array([1, 0, 0, 0.]); W6 /= np.linalg.norm(W6, axis=2, keepdims=True); Ss = W6.sum(1); nS = np.linalg.norm(Ss, axis=1); v = Ss / nS[:, None]; mx = 0; okc = True
for s0 in (.1, .5, 1., 1.78):
    th0 = math.acos(1 - s0); w1 = W6[:, 0]; ca = np.clip((v * w1).sum(1), -1, 1); al_ = np.arccos(ca); perp = v - ca[:, None] * w1; perp /= np.linalg.norm(perp, axis=1, keepdims=True); t_ = np.maximum(al_, th0); u_ = np.cos(t_)[:, None] * w1 + np.sin(t_)[:, None] * perp
    okc &= bool(((u_ * w1).sum(1) <= 1 - s0 + 1e-12).all()); mx = max(mx, ((nS - (u_ * Ss).sum(1)) / (6 * s0)).max())
out(okc and mx <= 1 + 1e-9, f"one link, 20000 surroundings: extra action for s_p >= s0 at most 6 s0 (largest ratio {mx:.3f}); 6 s0 < 10.767 for s0 < {10.767/6:.3f}")
# ---- D3. fixed torus, b -> infinity: 6 V b sbar -> (9V-3)/2
print(f"      fixed n = 2: b sbar -> 3/4 - 1/64 = {.75-1/64:.5f}; 21 (log b/b)^(1/6) = {21*(math.log(1e21)/1e21)**(1/6):.5f} at b = 1e21, less than 1/64 = {1/64:.5f}")
# ---- E. Proposition 5 numbers
b = mpf('.515'); u = besseli(2, b) / besseli(1, b); S = mp.sinh(b) * b / (2 * besseli(1, b)); print(f"      b = 0.515: S_h/u = {float(S/u):.3f}, root {float(sqrt(S/u)):.3f}, break-even share {float(1 - log(1.83)/log(S/u)):.3f}, cube 4 + ... = {float(sum((2*j)**2*(besseli(2*j,b)/besseli(1,b))**6 for j in range(1,5))/u**6):.3f}, {float((S/u)**2):.1f}, {1.83**6:.1f}")
print(f"      exponents: 1/(2 b0 g^2) = {float(3*pi**2/11):.4f} b, 4 times = {float(12*pi**2/11):.3f} b")
print(f"RESULT {'OK' if not fails else str(fails) + ' FAILED'}  {time.time() - T0:.0f} s")
