# Referee check for COMPARISON.md 3.2 and 3.5. Floating point; not a proof. One process, seconds.
import math, random
import numpy as np
log, exp = math.log, math.exp
ok = lambda name, c: print(('PASS ' if c else 'FAIL ') + name)
print('A. constants')
c1 = 11/(3*math.pi**2); b1 = 11*8/(24*math.pi**2); C0 = 1/b1
print(f'  c1={c1:.6f} b_1(text)={b1:.6f} C0={C0:.5f} 1.5C0={1.5*C0:.5f} kappa*=(2/3)c1={2*c1/3:.6f} drop*={2*c1/3*log(2):.6f} full drop={c1*log(2):.6f} 1/4.03={1/4.03:.6f}')
ok('c1 equals b_1', abs(c1-b1) < 1e-15); ok('1/4.03 above kappa*', 1/4.03 > 2*c1/3)
u = 32/63; f = lambda x: math.expm1(64*x)**2
ok('base+1.6e-4 below 1/4160', 3.36e-5+1.6e-4 < 1/4160)
x = [2e-4]
for _ in range(6): x.append(f(x[-1]))
print('  doublings from 2e-4:', ['%.3g' % y for y in x]); ok('two doublings reach 1/8192', x[2] <= 1/8192 < x[1])
print('B. box bound of Theorem 57, row 1/3, T=1012')
b, T, q = 1/3, 1012, 575769/500000; c = b/4; g = c*(1+c)/(1-4*c-6*c*c); lam = 6*g; R = (T-3)//2; m = 2*R-1
N = 24*m**3+132*m**2+240*m+684
B = 192*T**4*b*(1+q)*g*exp(-R*log(q))*N/(1-lam*q)
print(f'  lambda={lam:.6f} R={R} B={B:.4e} (printed 3.355e-5)'); ok('B matches', abs(B/3.355e-5-1) < 2e-3)
T, b = 100, 1/36; R = (T-3)//2; e = 96*T**4*b*16*2.0**(-R)
print(f'  elementary base: T=100, b<=1/36, psi <= {e:.2e}'); ok('elementary base below 1e-4', e < 1e-4)
print('C. form (c) from t(S)<=1/180 (S=1 unit): D(m) <= 1080 2^(-m/2S) for m >= 16 S; and from X(T0)<=1/8192: D(n) <= 0.5 u^(n/2T0), n >= 2T0')
worst = 0
for i in range(3, 8):
    t = 2.0**(-2**i)/90
    for m in np.linspace(2**(i+1), 2**(i+2)*(1-1e-9), 60):
        worst = max(worst, 30*math.expm1((2*m/2**i)**3*math.log1p(t))**2/(1080*2.0**(-m/2)))
print(f'  first form, largest ratio {worst:.3f}; at m = 32 S the bound is {30*math.expm1(512*math.log1p(2.0**-16/90))**2:.1e}'); ok('first form', worst <= 1)
xs = [1/8192]
for _ in range(8): xs.append(f(xs[-1]))
worst = max(30*math.expm1((2*n/2**i)**3*xs[i])**2/u**(n/2) for i in range(8) for n in np.linspace(2*2**i, 4*2**i*(1-1e-9), 50))
print(f'  second form, largest ratio {worst:.3f}'); ok('second form', worst <= 0.5)
print(f'  error budget with our doubling: log(1+1/90) - 3.36e-5 = {math.log1p(1/90)-3.36e-5:.5f}, {(math.log1p(1/90)-3.36e-5)/1.6e-4:.0f} times 1.6e-4')
print('D. free rungs: t -> 90 t^2, start 1/180, total error per block E')
def run(E, blocks=200000):
    t = 1/180
    for _ in range(blocks):
        t = 90*t*t + E
        if t > 1/90: return False, t
    return True, t
ok('E = 1/360 stays below 1/180', run(1/360)[0] and run(1/360)[1] <= 1/180+1e-12)
ok('planted wrong case E = 1.02/360 escapes', not run(1.02/360)[0])
t = 1/180; D = []
for k in range(5): D.append(2631*t*t); t = 90*t*t
print('  D(2T), T = 2^k S, t(S)=1/180:', ['%.3g' % d for d in D]); ok('D <= 1/92 from k = 2', D[2] < 1/92 < D[1])
for r in (2, 3, 4, 9): print(f'  r={r}: comparison drop needed > {2*c1/3*log(2)*(r+1)/r:.4f} ({2*(r+1)/(3*r):.4f} of one loop), error per rung {1/360/r:.2e}')
print(f'  drop 0.210, r=5: average {0.21*5/6:.4f} against {2*c1/3*log(2):.4f}, error per rung {1/1800:.2e}')
print('E. numbers in 3.2')
for d in (0.172, c1*log(2)): s = math.sqrt(4-4*d); print(f'  b^2/4 <= b-{d:.4f}: {2-s:.4f} .. {2+s:.4f}')
print('  slopes log2/drop for 0.210,0.254,0.217:', [round(log(2)/d, 2) for d in (.210, .254, .217)], 'limit', round(1.5*C0, 3))
def Xfree(T):
    k = 2*np.pi*np.arange(2*T)/(2*T); h = 4*np.sin(k/2)**2
    K = (h[:, None, None]+h[None, :, None]+h[None, None, :]).ravel()[1:]
    return -6*np.log1p(-np.exp(-T*np.arccosh(1+K/2))).sum()
X = {T: Xfree(T) for T in (8, 16, 32)}; print('  free nonzero modes, 3 colours:', {k: round(float(v), 4) for k, v in X.items()}, 'steps', round(float(X[16]-X[8]), 3), round(float(X[32]-X[16]), 3))
kap = 2*c1/3
for bb in (2.5, 5.0): n = math.ceil((bb-1/3)/(kap*log(2))); print(f'  b={bb}: rungs {n}, side S=1012*2^{n}={1012*2**n:.3g}')
print(f'  physical size per rung on the orbit: factor 2^(1-kappa/c1) = {2**(1/3):.4f}, spacing factor {2**(2/3):.4f}')
print('F. method of Cor. 7 and of Theorem 67 on (2T)^3 x T: largest X accepted')
best = 0
for Rr in np.linspace(2.001, 6, 400):
    for mm in np.linspace(1.001, min(Rr-1e-3, 4), 300):
        A = ((Rr*mm-mm)/(Rr-mm))**3; best = max(best, A**(-1/(mm-1))/(Rr-1)**3)
y = exp(-6)
for _ in range(50): y = log(1+exp(-6*y*exp(y)/math.expm1(y)))
print(f'  scan (first order) {best:.5f}, e^-6={exp(-6):.5f}, limit of Cor. 7 X={y:.6f} -> psi 1/{1/(2*y-3*y*y):.1f}; ratio 1/46: {(1/46)/(2*y-3*y*y):.2f}; Cor. 36: 1/{1/(2*.0020336-3*.0020336**2):.1f} ratio {(1/46)/(2*.0020336-3*.0020336**2):.2f}')
print('G. Lemma 14 (vacuum form and q-level form) and the combined decay bound, random matrices')
rng = np.random.default_rng(7); w1 = w2 = w3 = w4 = 0.0
for _ in range(4000):
    d = rng.integers(2, 7); r = np.sort(rng.uniform(0.2, 1, d))[::-1]; r[0] = 1; w = int(rng.integers(0, 3)); M = 2*w+2+int(rng.integers(0, 6))
    Xm = rng.normal(size=(d, d))+1j*rng.normal(size=(d, d))
    if rng.random() < .3: Xm = np.diag(np.diag(Xm))
    Z = (r**M).sum(); mu = (r**(M-w)*np.diag(Xm)).sum()/Z; two = (r**(M-2*w)*(abs(Xm)**2).sum(0)).sum()/Z; C = two-abs(mu)**2
    w1 = max(w1, abs(mu-Xm[0, 0])**2/((Z-1)*C)); w2 = max(w2, abs(mu-Xm[0, 0])**2/((Z-1)/2*C))
    q = int(rng.integers(1, d)); p = r**M/Z; a = np.diag(Xm)*r**(-w*1.0); P = p[:q].sum(); mq = (p[:q]*a[:q]).sum()/P
    w3 = max(w3, abs(mu-mq)**2/((1-P)/P*C))
    s1 = int(rng.integers(0, 4)); s = s1+int(rng.integers(0, 6)); Y = rng.normal(size=(d, d)); v = Xm[:, 0].copy(); z = Y[:, 0].astype(complex); v[0] = z[0] = 0
    lhs = abs((v.conj()*r**s*z).sum()); rhs = r[1]**(s-s1)*math.sqrt((r**s1*abs(v)**2).sum()*(r**s1*abs(z)**2).sum()); w4 = max(w4, lhs/rhs) if rhs > 0 else w4
print(f'  largest ratios: vacuum {w1:.4f}, q levels {w3:.4f}, decay {w4:.4f}; planted (Z-1)/2: {w2:.3f}')
print('  tail of a positive correlation (q-level step):', end=' ')
w5 = 0.0
for _ in range(3000):
    d = rng.integers(2, 7); r = np.sort(rng.uniform(0.2, 1, d))[::-1]; r[0] = 1; w = int(rng.integers(0, 3)); s = int(rng.integers(0, 4)); M = 2*(2*w+s)+2+int(rng.integers(0, 5))
    A = rng.normal(size=(d, d)); Z = (r**M).sum(); q = int(rng.integers(1, d)); Y = A.T@np.diag(r**s*1.0)@A
    tail = (r**(M-2*w-s)*np.diag(Y))[q:].sum()/Z; full = (r**(M-2*(2*w+s))*(Y**2).sum(0)).sum()/Z; w5 = max(w5, tail/math.sqrt((r**M)[q:].sum()/Z*full))
print(f'{w5:.4f}'); ok('tail bound <= 1', w5 <= 1+1e-9)
ok('Lemma 14, q-level form, decay <= 1', max(w1, w3, w4) <= 1+1e-9); ok('planted wrong constant is violated', w2 > 1)
