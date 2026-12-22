"""LOGTIME, program B. Independent of program A: direct mode sums, exact transfer spectra, random matrices.
Checks the finite inequalities used in LOGTIME.md, each with a planted false variant that must fail."""
import sys, math, itertools
import numpy as np
rng = np.random.default_rng(7); OK = True
def say(name, cond, extra=""):
    global OK; OK &= bool(cond); print(("ok   " if cond else "FAIL ")+name+"  "+extra)

# B1: E by direct summation over momenta, against numbers of the draft
def modes(P, mu, s):
    N = min(120, int(45*P/(2*math.pi*s))+2)
    k = 2*np.pi/P*np.arange(-N, N+1)
    return np.sqrt(mu*mu+k[:, None, None]**2+k[None, :, None]**2+k[None, None, :]**2)
w = modes(256, math.log(2), 16); a = 2*np.arctanh(np.exp(-16*w)).sum()
w = modes(65536, math.log(2), 48)[0:1]  # box too large for a direct sum: use the radial integral instead
q = np.linspace(0, 3, 300001); f = 2*np.arctanh(np.exp(-48*np.sqrt(math.log(2)**2+q*q)))*q*q
b = 65536.**3/(2*np.pi**2)*np.sum((f[1:]+f[:-1])/2)*(q[1]-q[0])
say("B1 massive scalar, direct sums", abs(a/0.344581-1) < 1e-5 and abs(b/2.32942e-4-1) < 1e-4, "%.6f, %.5e" % (a, b))
P, s = 60., 2.; N = 120; n = np.arange(-N, N+1); r = np.sqrt(n[:, None, None]**2+n[None, :, None]**2+n[None, None, :]**2.); r[N, N, N] = np.inf
c = 2*np.arctanh(np.exp(-2*np.pi*s/P*r)).sum()/(P/s)**3
say("B2 massless scalar, E s^3/P^3 -> pi^2/48", abs(c/(np.pi**2/48)-1) < 0.02, "%.5f against %.5f" % (c, np.pi**2/48))

# B3: Jensen step with remainder: tr(V^k S^r)/tr S^P >= (tr(V S^(P-L))/tr S^P)^k, P = kL + r, k even, V symmetric
def jensen(k, sym, trials):
    bad = 0
    for _ in range(trials):
        d = rng.integers(2, 6); A = rng.normal(size=(d, d)); S = A@A.T; S /= np.linalg.norm(S, 2)
        V = rng.normal(size=(d, d)); V = (V+V.T)/2 if sym else V
        L, r = int(rng.integers(1, 4)), int(rng.integers(0, 3)); P = k*L+r; pw = np.linalg.matrix_power; Z = np.trace(pw(S, P))
        x = np.trace(pw(V, k)@pw(S, r))/Z; u = np.trace(V@pw(S, P-L))/Z
        bad += (k % 2 == 0 and x < u**k-1e-9*(1+abs(x))) or (k % 2 == 1 and u > 0 and x < u**k-1e-9*(1+abs(x)))
    return bad
say("B3 Jensen step", jensen(2, True, 3000)+jensen(4, True, 3000) == 0, "0 of 6000 fail; planted: V not symmetric %d, k = 3 %d of 3000 fail" % (jensen(2, False, 3000), jensen(3, True, 3000)))
say("B3 planted variants fail", jensen(2, False, 3000) > 0 and jensen(3, True, 3000) > 0)

# B4: column bound and the interpolation used in the thermal step
bad = plant = 0
for _ in range(3000):
    d = 6; q = np.sort(rng.random(d))[::-1]**3; q /= q[0]; J = rng.normal(size=(d, d)); m, P = 1, int(rng.integers(5, 12))
    Z = (q**P).sum(); p = q**P/Z; I = rng.random(d) < 0.5
    w = J**2*(q**(P-2*m))[None, :]/Z; G = np.trace(np.linalg.matrix_power(J.T@J, 2)@np.diag(q**(P-4*m)))/Z
    lhs = w[:, I].sum(); bad += lhs > math.sqrt(p[I].sum()*G)*(1+1e-12); plant += lhs > p[I].sum()*math.sqrt(G)
    v = P//2-m; th = v/(P-2*m); x = lambda t: ((J**2)*np.outer(q**t, q**(P-2*m-t)))[:, I].sum()/Z
    bad += x(v) > x(0)**(1-th)*x(P-2*m)**th*(1+1e-12)
say("B4 column bound and interpolation", bad == 0 and plant > 0, "0 of 6000 fail; planted p(I) instead of sqrt p(I): %d fail" % plant)

# B5: sum over positions on a circle of M sites, weight prod (1+d_i)^(-4/3), d_i = distance to the nearest other index
fn = lambda u: (1.+u)**(-4/3); Cf = 1+2*sum(fn(u) for u in range(1, 200000))+2*3*(200000.)**(-1/3)
res = []
for k, M in ((1, 40), (2, 8), (2, 14), (3, 7)):
    pts = np.array(list(itertools.product(range(M), repeat=2*k-1)), dtype=np.int16); pts = np.c_[np.zeros(len(pts), dtype=np.int16), pts]
    D = np.abs(pts[:, :, None]-pts[:, None, :]); D = np.minimum(D, M-D).astype(float); D[:, range(2*k), range(2*k)] = 1e9
    tot = M*np.prod(fn(D.min(axis=2)), axis=1).sum(); res.append((k, M, tot/(16*Cf**2*M*k)**k))
say("B5 forest bound (16 C_f^2 M k)^k", all(r[2] <= 1 for r in res), "largest ratio %.1e" % max(r[2] for r in res))

# B6: exchange inequalities on exact 2D Ising spectra: (i) longer side; (ii) thermal excess phi(s) of the infinite section
def ising(K, wmax):
    out = {}
    for w in range(2, wmax+1):
        st = np.array(list(itertools.product((1, -1), repeat=w))); e = (st*np.roll(st, 1, axis=1)).sum(1) if w > 2 else 2*st[:, 0]*st[:, 1]
        T = np.exp(K*(st@st.T)+K/2*(e[:, None]+e[None, :])); out[w] = np.linalg.eigvalsh(T)[::-1].clip(0)
    return out
def onsager(K):
    kk = 2*np.sinh(2*K)/np.cosh(2*K)**2; t = (np.arange(200000)+.5)/200000*np.pi/2
    return math.log(2*np.cosh(2*K))+np.mean(np.log((1+np.sqrt(np.maximum(0, 1-(kk*np.sin(t))**2)))/2))/2
bad = pl = cnt = 0; worst = 0
for K in (0.30, 0.40, 0.4406868, 0.48):
    sp = ising(K, 11); f = onsager(K); F = lambda n, w: math.log((sp[w]**n).sum()); h = lambda n, w: F(n, w)-n*math.log(sp[w][0])
    for s in range(2, 6):
        phi = math.log(sp[s][0])-f*s
        for P in range(2*s, 12, 2):
            x = P*phi/((1+2*s/P)*h(s, P)); worst = max(worst, x); bad += x > 1+1e-9; cnt += 1; pl += P*phi > 0.5*h(s, P)
        for A in range(s+1, 12):
            for t in range(A, 12): bad += h(s, t) > t/(A-s)*h(s, A)*(1+1e-9); cnt += 1; pl += h(s, t) > 0.9*h(s, A)
say("B6 exchange inequalities, 2D Ising", bad == 0 and pl > 0, "0 of %d fail, largest ratio %.3f; planted constants fail %d times" % (cnt, worst, pl))

# B7: the same in four dimensions, lattice scalar of small mass; phi(s) from a 96^3 momentum grid
bad = 0; worst = 0; pl = 0
for mu in (0.1, 0.4, 1.0):
    def hs(s, P):
        k = 4*np.sin(np.pi*np.arange(P)/P)**2; o = 2*np.arcsinh(np.sqrt(mu*mu+k[:, None, None]+k[None, :, None]+k[None, None, :])/2)
        return -np.log1p(-np.exp(-s*o)).sum()
    for s in (2, 3, 4):
        phi = hs(s, 96)/96**3
        for P in (8, 12, 20): x = P**3*phi/((1+14*s/P)*hs(s, P)); worst = max(worst, x); bad += x > 1; pl += P**3*phi > 0.8*hs(s, P)
        for P in (8, 12):
            for Q in (16, 24): bad += hs(s, Q) > (Q/(P-s))**3*hs(s, P)
say("B7 exchange inequalities, 4D scalar", bad == 0 and pl > 0, "largest ratio %.3f; planted factor 0.8: %d fail" % (worst, pl))
print("RESULT", "OK" if OK else "FAILED"); sys.exit(0 if OK else 1)
