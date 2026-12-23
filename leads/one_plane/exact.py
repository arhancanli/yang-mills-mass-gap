# One-plane SU(2) theory: exact 2D quantities, the small-coupling expansion of the box number,
# and the decoupled-column (O(4)) estimate.  Floating point, one program; not a proof.
# Run: python3 exact.py
import math, numpy as np
rng = np.random.default_rng(7)
def pr(*a): print(*a, flush=True)
OK = []
def chk(name, cond):
    OK.append(bool(cond)); pr(("PASS " if cond else "FAIL ") + name)

# ---------- Bessel: log I_nu(x), power series (x<=60) or Hankel expansion (x>60)
def logI(nu, x, method=None):
    if method is None: method = 'series' if x <= 60 else 'hankel'
    if method == 'series':
        t = [(2*k+nu)*math.log(x/2) - math.lgamma(k+1) - math.lgamma(k+nu+1) for k in range(400)]
        m = max(t); return m + math.log(sum(math.exp(v-m) for v in t))
    s, term, mu = 1.0, 1.0, 4*nu*nu
    for k in range(1, 40):
        term *= -(mu - (2*k-1)**2)/(k*8*x)
        if abs(term) < 1e-18: break
        s += term
    return x - 0.5*math.log(2*math.pi*x) + math.log(s)
# log of r_n = w_hat(dim n)/w_hat(dim 1) = I_n(b)/I_1(b); dim n = 2j+1
def logr(b, nmax):
    l1 = logI(1, b); return np.array([logI(n, b) - l1 for n in range(1, nmax+1)])  # index 0 -> dim 1

chk("Bessel: series and Hankel agree at x=60 and x=100 (dims 1..14) to 1e-12",
    max(abs(logI(n,x,"series")-logI(n,x,"hankel")) for n in range(1,15) for x in (60.0,100.0)) < 1e-12)

# along the base A ~ 7b, so dims n contribute exp(-3.5(n^2-1)); n <= 14 is far more than enough
def nmax_for(b): return 14

# ---------- 2D torus of area A: Z = sum_n r_n^A (r_1 = 1) ; g(A) = <chi_1/2(U_p)>
# Written without cancellations: log Z = log1p(sum_{n>=2} r_n^A), and g(A) - g(inf) from D_n below.
def lZ2(A, lr):
    return math.log1p(float(np.exp(A*lr[1:]).sum()))
def Dn(lr):
    # index i <-> dimension n = i+1. D_n = w'_n - r_n w'_1 for n >= 2, with
    # w'_n = (d_{n-1} r_{n-1} + d_{n+1} r_{n+1})/d_n and w'_1 = 2 r_2. With e_n = r_n - 1 the constant
    # parts cancel exactly ((n-1)+(n+1) = 2n); truncation r_{N+1} = 0 is e_{N+1} = -1.
    e = np.append(np.expm1(lr), -1.0); N = len(lr); out = np.zeros(N)
    for i in range(1, N):
        n = i+1
        out[i] = ((n-1)*e[i-1] + (n+1)*e[i+1])/n - 2*(e[i] + e[1] + e[i]*e[1])
    return out
def g_inf(lr): return 2*math.exp(lr[1])
def g_minus_inf(A, lr):
    D = Dn(lr); return float((np.exp((A-1)*lr[1:])*D[1:]).sum()) / (1.0 + float(np.exp(A*lr[1:]).sum()))
def g_torus(A, lr): return g_inf(lr) + g_minus_inf(A, lr)

# Planted check of the torus formula against direct Monte Carlo on the 1x2 lattice torus (A=2) at b=1.5.
# 1x2 torus: links U1(0),U1(1) (direction 1, side 1 means each is a loop) and U2(0),U2(1).
def haar(n):
    q = rng.normal(size=(n,4)); return q/np.linalg.norm(q,axis=1)[:,None]
def qmul(a,b):
    a0,a1,a2,a3 = a.T; b0,b1,b2,b3 = b.T
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0],1)
def qinv(a): return a*np.array([1,-1,-1,-1])
def mc_torus12(b, n=1_000_000, reps=3):
  num=den=sq=0.0
  for _ in range(reps):
    a,c,e = _mc12(b,n); num+=a; den+=c; sq+=e
  return num/den, math.sqrt(sq/(reps*n)/(den/(reps*n))**2/(reps*n))
def _mc12(b, n):
    # side 1 in direction 1, side 2 in direction 2; sites (0,0),(0,1); plaquettes p_y = U1(y) U2(y) U1(y+1)^-1 U2(y)^-1
    U1 = [haar(n), haar(n)]; U2 = [haar(n), haar(n)]
    tr = []
    for y in range(2):
        p = qmul(qmul(qmul(U1[y], U2[y]), qinv(U1[(y+1)%2])), qinv(U2[y]))
        tr.append(2*p[:,0])
    w = np.exp(b*(tr[0]+tr[1])/2)
    return (w*tr[0]).sum(), w.sum(), ((w*tr[0])**2).sum()
lr15 = logr(1.5, 40)
gmc, gerr = mc_torus12(1.5)
d_true = abs(g_torus(2, lr15) - gmc)/gerr
# PLANTED: the sphere-type formula sum d_n^2 r_n^A (wrong for a torus)
def g_planted(A, lr):
    r = np.exp(lr); d = np.arange(1,len(r)+1); wp = np.array([((d[i-1]*r[i-1] if i else 0)+(d[i+1]*r[i+1] if i+1<len(r) else 0))/d[i] for i in range(len(r))])
    return float((d**2*r**(A-1)*wp).sum()/(d**2*r**A).sum())
d_pl = abs(g_planted(2, lr15) - gmc)/gerr
pr("torus 1x2, b=1.5: <chi(U_p)> MC %.5f +- %.5f ; formula %.5f (%.1f sd) ; PLANTED sphere weights %.5f (%.1f sd)"%(gmc,gerr,g_torus(2,lr15),d_true,g_planted(2,lr15),d_pl))
chk("torus formula agrees with direct MC within 3 sd", d_true < 3)
chk("PLANTED sphere-weight formula rejected (> 5 sd)", d_pl > 5)

# ---------- Haar tube identity: int dV1..dV4 prod_{i} (1/2)tr(A_i V_{i+1} B_i^-1 V_i^-1) = chi(U_a)chi(U_b)/256 with
# U_a = A_4 A_3 A_2 A_1 ... check numerically with random layer links around a plaquette.
def near1(): q = np.concatenate([[1.0], 0.35*rng.normal(size=3)]); return q/np.linalg.norm(q)
def tube_mc(n=1_000_000, reps=4):
    A = [near1() for _ in range(4)]; Bb = [near1() for _ in range(4)]
    vals = [tube_once(A, Bb, n) for _ in range(reps)]
    Ua = qmul(qmul(qmul(A[0][None,:],A[1][None,:]),qinv(A[2][None,:])),qinv(A[3][None,:]))[0]
    Ub = qmul(qmul(qmul(Bb[0][None,:],Bb[1][None,:]),qinv(Bb[2][None,:])),qinv(Bb[3][None,:]))[0]
    m = np.mean([v[0] for v in vals]); e = math.sqrt(np.mean([v[1]**2 for v in vals])/reps)
    return m, e, (2*Ua[0])*(2*Ub[0])/256
def tube_once(A, Bb, n):
    # layer a links around a plaquette: a1 (x->x+e1), a2 (x+e1->x+e1+e2), a3 (x+e2 -> x+e1+e2), a4 (x -> x+e2); same for layer b
    V = [haar(n) for _ in range(4)]   # transverse links at x, x+e1, x+e1+e2, x+e2
    rep = lambda q: np.repeat(q[None,:], n, 0)
    # plaquettes (1,3) at x: a1 V(x+e1) b1^-1 V(x)^-1 ; (2,3) at x+e1: a2 V(x+e1+e2) b2^-1 V(x+e1)^-1
    # (1,3) at x+e2: a3 V(x+e1+e2) b3^-1 V(x+e2)^-1 ; (2,3) at x: a4 V(x+e2) b4^-1 V(x)^-1
    def s(a, v1, bq, v0): return qmul(qmul(qmul(rep(a), v1), qinv(rep(bq))), qinv(v0))[:,0]   # (1/2) tr
    prod = s(A[0],V[1],Bb[0],V[0])*s(A[1],V[2],Bb[1],V[1])*s(A[2],V[2],Bb[2],V[3])*s(A[3],V[3],Bb[3],V[0])
    return prod.mean(), prod.std()/math.sqrt(n)
mcv, mce, pred = tube_mc()
pr("tube integral: MC %.3e +- %.1e ; chi_a chi_b/256 = %.3e ; PLANTED /64 = %.3e"%(mcv,mce,pred,4*pred))
chk("tube identity within 3 sd", abs(mcv-pred) < 3*mce)
chk("PLANTED factor 1/64 rejected (> 5 sd)", abs(mcv-4*pred) > 5*mce)

# ---------- one-plane box number at eps=0: P(T) = 4T^2 [2 log Z2(2T^2) - log Z2(4T^2)]
def P0(T, lr): return 4*T*T*(2*lZ2(2*T*T, lr) - lZ2(4*T*T, lr))
def Tpass(b, lr):
    T = 1
    while P0(T, lr) > 1/46: T += 1 if T < 50 else max(1, T//200)
    while T > 1 and P0(T-1, lr) <= 1/46: T -= 1
    return T
res = {}
for b in (1e2, 1e4, 1e6):
    lr = logr(b, nmax_for(b)); T = Tpass(b, lr); res[b] = (lr, T)
    pr("eps=0, b=%.0e: least passing T = %d (T/sqrt b = %.3f); P(T)=%.5f, P(T-1)=%.5f"%(b, T, T/math.sqrt(b), P0(T,lr), P0(T-1,lr)))
chk("passing sizes 20, 237, 2690 of the ladder referee reproduced (within 1)",
    all(abs(res[b][1]-v) <= 1 for b, v in ((1e2,20),(1e4,237),(1e6,2690))))

# ---------- quartic coefficient: P(eps) = P(0) + Q eps^4 + O(eps^6), Q = (T^4/8)[g(2T^2)^2 - g(4T^2)^2]
pr("\nquartic term along the base (T = least passing size, and 1.5x):")
pr("   b       T     P(0)        Q            Q/P(0)     eps where Q eps^4 = P(0)   (1/b)")
for b in (1e2, 1e4, 1e6):
    lr, T0 = res[b]
    for T in (T0, int(1.5*T0)):
        dA, dB = g_minus_inf(2*T*T, lr), g_minus_inf(4*T*T, lr)
        Q = T**4/8*(dA - dB)*(2*g_inf(lr) + dA + dB); p = P0(T, lr)
        e = (p/Q)**0.25 if Q > 0 else float('inf')
        pr("  %.0e  %5d  %.4e  %+.4e  %+.4e  %8.3f      %.1e"%(b, T, p, Q, Q/p, e, 1/b))
        if T == T0: res[b] = (lr, T0, Q/p)
chk("quartic coefficient is positive (switching on the planes makes the test worse) at all six points",
    all(res[b][2] > 0 for b in res))
# exact large-b form: the ratio Q/P(0) tends to a constant along T ~ c sqrt b (check that it does not grow with b)
pr("Q/P(0) at the least passing size: " + ", ".join("%.3e"%res[b][2] for b in (1e2,1e4,1e6)) + "  (b Q/P(0): " + ", ".join("%.3f"%(b*res[b][2]) for b in (1e2,1e4,1e6)) + ")")
chk("b Q/P(0) stays bounded along the base (within a factor 3 from b=1e2 to 1e6)",
    max(b*res[b][2] for b in res)/min(b*res[b][2] for b in res) < 3)

# ---------- decoupled-column estimate: P ~ P_layer(T;b) + 8T^2 P_O4(m(eps) T)
# P_O4(x): continuum table of ../../ladder/o4/O4.md 4.1 for x<=6 (QUOTED, CHECKED there), one-particle form beyond, matched at x=6.
xt = np.array([1.5,2,3,4,5,6]); Pt = np.array([1.68,1.225,0.5802,0.2490,0.1022,0.0409])
def PO4(x):
    if x <= 6: return float(math.exp(np.interp(x, xt, np.log(Pt))))
    one = lambda y: 8*math.exp(-y)*math.sqrt(2*y/math.pi)
    return 0.0409*one(x)/one(6.0)
# lattice O(4) mass m(b): from O4.md 4.2 (level x=4: m = 4/T at b*), extended by (Q4) with the measured 11% factor
bt = np.array([0.9193,1.3914,1.7339,2.0064,2.2435,2.4745]); mt = 4/np.array([4,8,16,32,64,128])
def m_of(b):
    if b <= bt[-1]: return float(math.exp(np.interp(b, bt, np.log(mt))))
    return 1.11*32*math.exp(math.pi/4-0.5)*math.sqrt(b)*math.exp(-math.pi*b)
def b_of_m(m):
    lo, hi = 0.9193, 12.0
    for _ in range(200):
        mid = (lo+hi)/2
        if m_of(mid) > m: lo = mid
        else: hi = mid
    return (lo+hi)/2
pr("\ndecoupled-column estimate (MODEL): coupling eps_c of the other four planes at which the box test fails")
pr("   b      T      P_layer    budget/(8T^2)   x=mT needed   m needed   eps_c   (1/2pi) log b")
for b in (1e2, 1e4, 1e6):
    lr, T0, _ = res[b]
    for f in (1.25, 1.5, 2.0):
        T = int(f*T0); pl = P0(T, lr); room = (1/46 - pl)/(8*T*T)
        lo, hi = 0.5, 80.0
        for _ in range(200):
            mid = (lo+hi)/2
            if PO4(mid) > room: lo = mid
            else: hi = mid
        x = hi; m = x/T; ec = b_of_m(m) if m < 1.0 else float('nan')
        pr("  %.0e %6d  %.3e   %.3e        %6.2f        %.4f    %s    %.3f"%(b, T, pl, room, x, m, ("%.3f"%ec) if ec==ec else " <0.92", math.log(b)/(2*math.pi)))
pr("\nSUMMARY: %d of %d checks passed"%(sum(OK), len(OK)))
