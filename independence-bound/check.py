# Checks for INDEPENDENCE.md. Floating point = CHECKED; section W2 uses ball arithmetic (python-flint) = CERTIFIED.
# Run: python -I check.py   (about one minute, one process)
import numpy as np, itertools, math, time
from scipy.special import ive
from flint import arb, ctx
ctx.prec = 120
rng = np.random.default_rng(5); T0 = time.time(); bad = []
def line(name, ok, txt):
    print(("ok   " if ok else "FAIL ") + name + ": " + txt, flush=True)
    if not ok: bad.append(name)
def refused(name, caught, txt):
    print(("ok   planted, refused: " if caught else "FAIL planted, NOT refused: ") + name + ": " + txt, flush=True)
    if not caught: bad.append(name)

# ---------- T1: Theorem 1 on a non-abelian finite group (S3), torus n x 2 x 1, exact ----------
P3 = list(itertools.permutations(range(3))); idx = {p: i for i, p in enumerate(P3)}
mul = np.array([[idx[tuple(a[b[i]] for i in range(3))] for b in P3] for a in P3])
inv = np.array([[j for j in range(6) if mul[i, j] == idx[(0, 1, 2)]][0] for i in range(6)])
fix = np.array([sum(p[i] == i for i in range(3)) for p in P3])      # 3: unit, 1: transposition, 0: 3-cycle
cls = np.array([{3: 0, 1: 1, 0: 2}[f] for f in fix]); size = np.array([1, 3, 2])
CH = np.array([[1, 1, 1], [1, -1, 1], [1, 0, -0.5]])                # characters / dimension: trivial, sign, 2-dim
hat = lambda w: (CH * w * size).sum(1) / 6
st = np.array(list(itertools.product(range(6), repeat=4)))          # links a0:0->1, a1:1->0, b0, b1 (loops)
def Kop(ws):                                                        # tensor product of convolutions
    M = np.ones((1, 1))
    for w in ws: M = np.kron(M, w[cls[mul[:, inv]]] / 6)
    return M
a0, a1, b0, b1 = st.T
pl0 = cls[mul[mul[a0, b1], mul[inv[a0], inv[b0]]]]; pl1 = cls[mul[mul[a1, b0], mul[inv[a1], inv[b1]]]]
code = lambda s: s[0] * 216 + s[1] * 36 + s[2] * 6 + s[3]
PR = np.zeros((1296, 1296))
for g in range(6):
    for h in range(6):
        t = code((mul[mul[g, a0], inv[h]], mul[mul[h, a1], inv[g]], mul[mul[g, b0], inv[g]], mul[mul[h, b1], inv[h]]))
        PR[np.arange(1296), t] += 1 / 36
def Zf(tw, sw):                                                     # tw[t][4 links], sw[t][2 plaquettes]
    M = PR
    for t in range(len(tw)): M = (M @ Kop(tw[t])) * (sw[t][0][pl0] * sw[t][1][pl1])[None, :]
    return np.trace(M)
def ptype():                                                        # random positive-type, pointwise positive weight
    while True:
        c = rng.random(3) * np.array([1, .8, .8]); w = 6 * np.linalg.solve((CH * size), c)
        if w.min() > 0.02 * w.max(): return w / hat(w)[0]
mx = 0; mean_viol = 0; inh = 0; ntr = 60
for tr in range(ntr):
    n = 2 + tr % 2; kap = ptype(); eps = 10 ** rng.uniform(-2, 0.3)
    W = lambda: kap * np.exp(eps * rng.normal(size=3))
    tw = [[W() for _ in range(4)] for _ in range(n)]; sw = [[W() for _ in range(2)] for _ in range(n)]
    Z = Zf(tw, sw); Zk = Zf([[kap] * 4] * n, [[kap] * 2] * n); allw = [w for r in tw + sw for w in r]
    C = np.prod([np.max(np.abs(hat(w)) / hat(kap)) for w in allw]); C0 = np.prod([hat(w)[0] / hat(kap)[0] for w in allw])
    mx = max(mx, Z / (C * Zk)); mean_viol += Z > C0 * Zk * (1 + 1e-9)
line("T1 Theorem 1, S3, 60 random arrays", mx <= 1 + 1e-10, f"largest Z[w]/(prod C_p Z[kappa]) = {mx:.6f}")
refused("T1 constant taken from the trivial representation only", mean_viol > 0, f"{mean_viol} violations")
# a reference that is not of positive type
k = np.array([0.05, 1.9, 0.05]); k /= hat(k)[0]; w1 = np.ones(3)
r = Zf([[w1] * 4, [k] * 4, [k] * 4], [[k] * 2] * 3) / Zf([[k] * 4] * 3, [[k] * 2] * 3)
refused("T1 'cutting plaquettes lowers Z' without positive type", r > 1, f"ratio {r:.3f}, coefficients {hat(k).round(3)}")

# ---------- T2: ratio of coefficients increases with the coupling ----------
th = (np.arange(4000) + .5) * np.pi / 4000; sn = np.sin(th) ** 2 * 2 / np.pi * (np.pi / 4000)
def chi(j2): return np.sin((j2 + 1) * th) / np.sin(th) / (j2 + 1)
worst = 1
for P in (1, 2, 3, 5):
    ph = ((1 + np.cos(th)) / 2) ** P; prev = None
    for B in np.linspace(.1, 12, 60):
        e = np.exp(B * (ph - 1)) * sn; q = np.array([(e * chi(j)).sum() for j in range(9)]) / e.sum()
        if prev is not None: worst = min(worst, (q - prev)[1:].min())
        prev = q
line("T2 SU(2), exp(B((1+s)/2)^P), P = 1,2,3,5, 2j <= 8", worst > -1e-13, f"smallest increment {worst:.1e}")
ph = ((1 + np.cos(th)) / 2) ** 1.5; q = [(np.exp(.05 * ph) * sn * chi(j)).sum() for j in range(9)]
line("T2 P = 3/2 is not of positive type", min(q) < -1e-9, f"smallest coefficient {min(q):.1e} at B = 0.05")
N = 160; t = 2 * np.pi * (np.arange(N) + .5) / N; A, Bt = np.meshgrid(t, t + .0123, indexing='ij'); z = [np.exp(1j * A), np.exp(1j * Bt), np.exp(-1j * (A + Bt))]
V = lambda e: sum(np.linalg.det(np.eye(3)[list(p)]) * z[p[0]] ** e[0] * z[p[1]] ** e[1] * z[p[2]] ** e[2] for p in itertools.permutations(range(3)))
den = V((2, 1, 0)); mea = np.abs(den) ** 2; re3 = (sum(z)).real / 3; reps = [(p, q) for p in range(6) for q in range(6 - p) if p + q]
ch3 = [(V((p + q + 2, q + 1, 0)) / den).real / ((p + 1) * (q + 1) * (p + q + 2) / 2) for p, q in reps]; prev = None; worst = 1
for b in np.linspace(.2, 40, 80):
    e = np.exp(b * (re3 - 1)) * mea; q = np.array([(e * c).sum() for c in ch3]) / e.sum()
    if prev is not None: worst = min(worst, (q - prev).min())
    prev = q
line("T2 SU(3) Wilson, 20 representations, b <= 40", worst > -1e-13, f"smallest increment {worst:.1e} (CHECKED only)")

# ---------- W1: the dilation identity and its ingredients by Monte Carlo, SU(2), 6^4 ----------
def qm(a, b):
    return np.stack([a[..., 0] * b[..., 0] - (a[..., 1:] * b[..., 1:]).sum(-1)] + [a[..., 0] * b[..., i] + a[..., i] * b[..., 0]
        + a[..., 1 + i % 3] * b[..., 1 + (i + 1) % 3] - a[..., 1 + (i + 1) % 3] * b[..., 1 + i % 3] for i in (1, 2, 3)], -1)
qc = lambda a: a * np.array([1, -1, -1, -1.])
sh = lambda f, m, k=1: np.roll(f, -k, axis=m)
def rq(size):
    v = rng.normal(size=size + (4,)); return v / np.linalg.norm(v, axis=-1, keepdims=True)
W4 = rq((200000, 4)); lam = rng.random((200000, 4, 1)) ** 3; W4[..., 1:] *= lam; W4[..., 0] = np.sqrt(np.maximum(0, 1 - (W4[..., 1:] ** 2).sum(-1)))
Aq, Bq, Cq, Dq = [W4[:, i] for i in range(4)]; vec = lambda a: a * np.array([0, 1, 1, 1.])
Up = qm(qm(Aq, Bq), qm(qc(Cq), qc(Dq))); Sg = vec(Aq) + qm(qm(Aq, vec(Bq)), qc(Aq)) - qm(qm(Dq, vec(Cq)), qc(Dq)) - vec(Dq)
q4 = np.sqrt(((W4 - np.array([1, 0, 0, 0.])) ** 2).sum(-1)); e2 = (q4.sum(1) ** 2 - (q4 ** 2).sum(1)) / 2; rr = (np.linalg.norm(vec(Up) - Sg, axis=-1) / e2).max()
line("W1 |F - Sigma| <= e_2(q), 2e5 random plaquettes", rr <= 1, f"largest ratio {rr:.3f}")
refused("W1 the same with e_2/4", rr > .25, f"{rr:.3f} > 0.25")
n = 6; b = 24.; U = np.zeros((4,) + (n,) * 4 + (4,)); U[..., 0] = 1; par = np.indices((n,) * 4).sum(0) % 2
def staple(U, m):                                                   # U_l * staple = plaquette holonomies
    s = 0
    for v in range(4):
        if v == m: continue
        s = s + qm(qm(sh(U[v], m), qc(sh(U[m], v))), qc(U[v]))
        d = sh(U[v], v, -1); s = s + qm(qm(qc(sh(d, m)), qc(sh(U[m], v, -1))), d)
    return s
def heat(U):
    for m in range(4):
        for pa in (0, 1):
            S = staple(U, m); k = np.linalg.norm(S, axis=-1); Vd = qc(S / k[..., None]); a = b * k; todo = par == pa; x0 = np.zeros_like(k)
            while todo.any():                                       # Kennedy-Pendleton
                r = 1 - rng.random((3,) + k.shape); d = -(np.log(r[0]) + np.log(r[1]) * np.cos(2 * np.pi * r[2]) ** 2) / a
                acc = todo & (rng.random(k.shape) ** 2 <= 1 - d / 2) & (d < 2); x0[acc] = 1 - d[acc]; todo &= ~acc
            v = rng.normal(size=k.shape + (3,)); v /= np.linalg.norm(v, axis=-1, keepdims=True)
            X = np.concatenate([x0[..., None], v * np.sqrt(np.maximum(0, 1 - x0 ** 2))[..., None]], -1)
            U[m] = np.where((par == pa)[..., None], qm(X, Vd), U[m])
def comb(U, o):                                                     # comb gauge on the box o + {-2..2}^4, base o
    U = np.roll(U, [2 - c for c in o], axis=(1, 2, 3, 4)); g = np.zeros((5,) * 4 + (4,)); g[2, 2, 2, 2, 0] = 1
    for m in range(4):                                              # direction m on the plane where later coordinates vanish
        for s in (1, -1):
            for c in (1, 2):
                new = [slice(None)] * m + [2 + s * c] + [2] * (3 - m); old = [slice(None)] * m + [2 + s * (c - 1)] + [2] * (3 - m)
                L = U[m][tuple([slice(0, 5)] * m + ([1 + c] if s == 1 else [2 - c]) + [2] * (3 - m))]
                g[tuple(new)] = qm(qc(L) if s == 1 else L, g[tuple(old)])  # path from the point to the base
    G = np.zeros((n,) * 4 + (4,)); G[..., 0] = 1; G[:5, :5, :5, :5] = g; G = np.where(True, G, G)
    return np.stack([qm(qm(qc(G), U[m]), sh(G, m)) for m in range(4)])
I1 = []; I2 = []; sb = []; rec = {1: [], 2: [], 3: []}
for sw_ in range(260):
    heat(U)
    if sw_ < 60 or sw_ % 5: continue
    pp = [qm(U[m], 0 * U[m]) for m in range(0)]; tot = 0
    for m in range(4):
        for v in range(m): tot += 1 - qm(qm(U[m], sh(U[v], m)), qm(qc(sh(U[m], v)), qc(U[v])))[..., 0].mean()
    sb.append(tot / 6)
    for h in (1, 2, 3):
        L = np.zeros((n,) * 4 + (4,)); L[..., 0] = 1
        for k_ in range(h): L = qm(L, sh(U[3], 3, k_))
        rec[h].append(1 - qm(qm(U[0], sh(L, 0)), qm(qc(sh(U[0], 3, h)), qc(L)))[..., 0].mean())
    for _ in range(3):
        Vg = comb(U, rng.integers(0, n, 4)); i1 = i2 = 0; nt = 0
        for m in range(4):
            box = tuple(slice(0, 4 if v == m else 5) for v in range(4)); Ul = Vg[m]
            X = -qm(qm(Ul, vec(Ul)), staple(Vg, m))[..., 0]; i1 += b * X[box].sum(); s = Ul[..., 0][box]; tree = np.abs(1 - s) < 1e-12
            i2 += 3 * s[~tree].sum(); nt += (~tree).sum()
        I1.append(i1); I2.append(i2)
I1, I2 = np.array(I1), np.array(I2); d = (I1 - I2).reshape(-1, 3).mean(1); er = d.std() / np.sqrt(len(d)); sbm = np.mean(sb)
line("W1 number of non-tree links", nt == 3 * 5 ** 4 - 4 * 5 ** 3 + 1, f"{nt}")
line("W1 identity b E[X S] = 3 sum E(1 - s_l)", abs(d.mean()) < 4 * er + 1, f"{I1.mean():.1f} against {I2.mean():.1f}, error {er:.1f}; b sbar = {b*sbm:.4f}")
refused("W1 divergence 2 cos(theta) in place of 3 cos(theta)", abs((I1 - I2 * 2 / 3).mean()) > 20 * er, f"defect {(I1-I2*2/3).mean():.0f}")
rm = [np.mean(rec[h]) for h in (1, 2, 3)]
line("W1 rectangles: E(1 - W_m) <= m sbar", rm[1] <= 2 * rm[0] and rm[2] <= 3 * rm[0], f"b(1-W_m) = {b*rm[0]:.3f}, {b*rm[1]:.3f}, {b*rm[2]:.3f}")
refused("W1 E(1 - W_m) <= sqrt(m) sbar", rm[2] > 3 ** .5 * rm[0], f"{rm[2]/rm[0]:.3f} > 1.732")

# ---------- W2: numbers of Theorem 3, ball arithmetic ----------
def sums(ms, num):                                                  # exact lattice sums relative to P_in
    M = [2 * m + 1 for m in ms]; al, be, g1, h1, top = [], [], [], [], []
    for i, m in enumerate(ms):
        if i == 0: [q.append(num(0)) for q in (al, be, g1, h1, top)]; continue   # x_1 enters no height
        if num is float:
            r = np.sqrt(np.arange(m + 1.)); S1 = r.sum(); al.append(2 * S1 / (2 * m + 1)); be.append(m * (m + 1) / (2 * m + 1)); top.append(r[m])
            g1.append((2 * S1 - r[m]) / m); h1.append((r[1:] * r[:-1]).sum() / m); continue
        r = [num(k).sqrt() for k in range(m + 1)]
        al.append(2 * sum(r[1:], num(0)) / (2 * m + 1)); be.append(num(m * (m + 1)) / (2 * m + 1)); top.append(r[m])
        g1.append(2 * (2 * sum(r[1:], num(0)) - r[m]) / (2 * m)); h1.append(2 * sum((r[k] * r[k + 1] for k in range(m)), num(0)) / (2 * m))
    E = lambda A, B: sum(((be[i] if i == j else al[i] * al[j]) for i in A for j in B), num(0)); V = 1
    for x in M: V *= x
    H = lambda mu: list(range(mu + 1, 4)); f = [num(M[i] - 1) / M[i] for i in range(4)]
    Pin = sum(f[i] * f[j] for i in range(4) for j in range(i)); links = sum(f)
    Nt = links - 1 + num(1) / V; B = num(0); Cu = num(0); Q = num(0)
    for mu in range(4):
        Q += f[mu] * E(H(mu), H(mu))
        for nu in range(4):
            if nu != mu: B += 2 * f[mu] / M[nu] * (sum((al[i] for i in H(mu) if i != nu), num(0)) + (top[nu] if nu > mu else 0))
        for nu in range(mu + 1, 4):
            K = [i for i in H(mu) if i != nu]; R = H(nu); aK = sum((al[i] for i in K), num(0)); aR = sum((al[i] for i in R), num(0))
            Cu += f[mu] * f[nu] * (E(K, K) + aK * g1[nu] + h1[nu] + 2 * (2 * E(R, K) + aR * g1[nu]) + E(R, R))
    return [Nt / Pin, B / Pin, Cu / Pin, Q / Pin]
def brute(ms):
    M = [2 * m + 1 for m in ms]; X = [np.arange(-m, m + 1) for m in ms]; Rl = lambda mu, x: sum(math.sqrt(abs(x[i])) for i in range(mu + 1, 4)); P = Nt = 0; B = C = Q = 0.
    for x in itertools.product(*X):
        for mu in range(4):
            if x[mu] == ms[mu]: continue
            r = Rl(mu, x); Q += r * r; Nt += r > 0
            for nu in range(4):
                if nu != mu: B += r * ((x[nu] == ms[nu]) + (x[nu] == -ms[nu]))
                if nu > mu and x[nu] < ms[nu]:
                    y = list(x); y[nu] += 1; w = list(x); w[mu] += 1; q = [r, Rl(mu, y), Rl(nu, x), Rl(nu, w)]; P += 1; C += (sum(q) ** 2 - sum(t * t for t in q)) / 2
    return [Nt / P, B / P, C / P, Q / P]
s1, s2 = sums((3, 1, 2, 2), float), brute((3, 1, 2, 2)); line("W2 lattice sums against enumeration, box 7 x 3 x 5 x 5", np.allclose(s1, s2), str(np.round(s2, 5)))
def interval(b, ms, x, num, S=None):                                # bounds on 2 b sbar
    nt, B, Cu, Q = S or sums(ms, num); b = num(b); x = num(x); ex = (-x).exp() if num is arb else math.exp(-x)
    sq = (lambda y: y.sqrt()) if num is arb else math.sqrt; rho = sq(2 * x / b)
    c = (2 * num(1).exp() / 3) if num is arb else 2 * math.e / 3; tau = c * sq(c) * (x + 1) * ex / sq(2 * b); s2 = 8 * (2 * sq(num(2)) - 1) / (b * b)
    return (3 * nt + b * s2 + 24 * b * tau) / (1 - B - rho * Cu), (3 * nt - 24 * b * tau) / (1 + B + rho * Cu + num(3) * Q / (2 * b))
def best(b):
    res = None
    for dx in (9, 11, 13, 15):
        x = .5 * math.log(b) + dx; base = (b / (2 * x)) ** (1 / 3)
        for c4 in np.geomspace(.03, 1, 16):
            for c3 in (.5, .7, 1, 1.4):
                for c2 in (.5, .7, 1, 1.4):
                    m4 = max(1, int(c4 * base)); ms = (40 * m4, max(1, int(c2 * m4)), max(1, int(c3 * m4)), m4); S = sums(ms, float)
                    if 1 - S[1] - math.sqrt(2 * x / b) * S[2] <= 0: continue
                    u, l = interval(b, ms, x, float, S)
                    if res is None or u - l < res[0]: res = (u - l, ms, x)
    return res
print("     b | box half-sides | 2 b sbar between (limit 3/2) | b J <= | earlier bound b(r(6b) - r(b))")
for b_ in (3e7, 1e8, 1e9, 1e10, 1e12, 1e14):
    rs = best(b_); u, l = interval(int(b_), rs[1], arb(round(rs[2], 3)), arb); jb = (u - l) / 2
    print(f"     {b_:.0e} | {rs[1]} | {float(l.lower()):.3f}, {float(u.upper()):.3f} | {float(jb.upper()):.3f} | 1.250", flush=True)
    if b_ == 1e8: j8 = float(jb.upper())
    if b_ == 3e7: j7 = float(jb.upper())
line("W2 improvement on 5/4 from b = 1e8", j8 < 1.25, f"b J <= {j8:.3f}")
# closed form: t = (log b/b)^(1/6), x = log b, m = ceil(0.17/t^2)
def closed(b):
    b = arb(b); lb = b.log(); t = (lb / b) ** (arb(1) / 6); m = arb("0.17") / t ** 2; rho = (2 * lb / b).sqrt()
    ep = 3 / m.sqrt() + arb("14.4") * (m + 1) * rho; ep2 = ep + arb("5.3") * (m + 1) / b
    e1 = arb("14.7") / b + arb("41.5") * b.sqrt() * (lb + 1) / b
    return ((arb(3) / 2 * (ep + ep2) + arb(1) / (2 * m) + 2 * e1) / (1 - ep)) / (2 * t), ep
c12, ep = closed(10 ** 12); line("W2 closed form: b J <= 21 (log b/b)^(1/6) at b = 1e12", bool(c12 < 21), f"constant {float(c12.upper()):.2f}, eps = {float(ep.upper()):.3f}")
refused("W2 the same constant at b = 1e9", not bool(closed(10 ** 9)[0] < 21), f"constant {float(closed(10**9)[0].mid()):.1f}")

# ---------- S: strong coupling numbers ----------
b = .515; I1b, I2b, I3b = [ive(k, b) * math.exp(b) for k in (1, 2, 3)]; c = 2 * I1b / b; u = I2b / I1b; sup = math.sinh(b) / c
line("S  sup|f_h|/u and geometric mean at b = 0.515", abs(sup / u - 4.09) < .01, f"{sup/u:.3f}, {math.sqrt(sup/u):.3f} (star bound: 1.83)")
cube = sum((2 * j) ** 2 * (ive(2 * j, b) / ive(1, b)) ** 6 for j in range(1, 6)); bd = u ** 4 * sup ** 2
line("S  cube: exact <= operator bound <= star bound", cube <= bd <= (1.83 * u) ** 6, f"{cube/u**6:.2f}, {bd/u**6:.1f}, {1.83**6:.1f} times u^6")
refused("S  cube <= u^6", cube > u ** 6, f"{cube/u**6:.2f}")
print(f"RESULT {'OK' if not bad else 'FAIL ' + str(bad)}   {time.time()-T0:.0f} s")
