# Certificate for Theorem A and Table A of STAGE2.md.  Ball arithmetic (python-flint); floating point only proposes x0.
# Phi(x) = 2 sum_k sqrt(x_k x_k') + l.x + 2 sqrt(h ((sum x)^2 - sum_k X_k^2)), l = 2(p_e1+..+p_e(k-1)) + r p_ek
# is concave and homogeneous of degree 1 on x > 0, so max over the simplex <= max_i dPhi/dx_i (x0) for ANY x0 > 0.
import itertools, math, sys
import numpy as np
from scipy.optimize import minimize
from flint import arb, ctx, fmpq
ctx.prec = 100
ok = True
def A(q): return arb(fmpq(q)) if not isinstance(q, tuple) else arb(fmpq(*q))
def edges(d): return [(i, j) for i in range(2*d) for j in range(i+1, 2*d) if i//2 != j//2]
def transitive(d):
    seen = set()
    for p in itertools.permutations(range(d)):
        for f in itertools.product((0, 1), repeat=d):
            g = [2*p[i//2] + ((i % 2) ^ f[i//2]) for i in range(2*d)]
            seen.add(tuple(sorted((g[0], g[2]))))
    return seen == set(edges(d))
def dual(d, h, l, x):            # rigorous: max_i of the gradient at the rational point x
    X = [x[2*k] + x[2*k+1] for k in range(d)]; T = sum(X, fmpq(0))
    R = (arb(T*T - sum((c*c for c in X), fmpq(0)))).sqrt(); sh = arb(h).sqrt(); b = None
    for i in range(2*d):
        t = (arb(x[i ^ 1])/arb(x[i])).sqrt() + arb(l[i]) + 2*sh*arb(T - X[i//2])/R
        b = t if b is None else arb.max(b, t)
    return b
def Phi(d, h):                   # h = fmpq ; upper bound over all vertices of {0<=s<=2, sum s = h}
    E = edges(d); k = 1
    while h > 2*k: k += 1
    r = h - 2*(k-1); worst = None; arg = None; cache = {}
    for rest in itertools.permutations(E[1:] if E[0] == (0, 2) else None, k-1):
        for pos in range(1 if k == 1 else 2):     # e1=(0,2) is a full plaquette, or the light one
            T = (E[0],)+rest if pos == 0 else rest+(E[0],)
            if list(T[:-1]) != sorted(T[:-1]): continue
            l = [fmpq(0)]*(2*d)
            for a, e in zip([fmpq(2)]*(k-1)+[r], T):
                l[e[0]] += a; l[e[1]] += a
            key = tuple(sorted(tuple(sorted((float(l[2*q].p)/float(l[2*q].q), float(l[2*q+1].p)/float(l[2*q+1].q)))) for q in range(d)))
            if key in cache: continue             # same l up to the symmetry group: same maximum
            lf = np.array([float(c.p)/float(c.q) for c in l]); hf = float(h.p)/float(h.q)
            def f(z):
                x = np.exp(z - z.max()); X = x[::2] + x[1::2]; T0 = x.sum()
                g = np.sqrt(x[np.arange(2*d) ^ 1]/x) + lf + 2*math.sqrt(hf)*(T0 - np.repeat(X, 2))/math.sqrt(T0*T0 - (X**2).sum())
                m = g.max(); return m + 1e-3*math.log(np.exp((g-m)/1e-3).sum())
            def F(z):
                x = np.exp(z - z.max()); x /= x.sum(); X = x[::2] + x[1::2]
                return -(2*np.sqrt(x[::2]*x[1::2]).sum() + lf@x + 2*math.sqrt(hf*max(1e-300, 1-(X**2).sum())))
            z = minimize(F, lf - 1.0, method='BFGS', options=dict(gtol=1e-11)).x
            z = minimize(F, z, method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-15, maxiter=4000)).x
            x = np.exp(z - z.max()) + 1e-9
            b = dual(d, h, l, [fmpq(int(round(c*2**40))+1, 2**40) for c in x])
            cache[key] = b
            if worst is None or float(b.mid()) > float(worst.mid()): worst, arg = b, T
    m = None
    for b in cache.values(): m = b if m is None else arb.max(m, b)
    return m, arg, len(cache)
def claim(name, cond, planted=False):
    global ok
    good = bool(cond) != planted
    ok &= good
    print(('PASS' if good else 'FAIL') + (' [planted, must be refused] ' if planted else ' ') + name, flush=True)
def zeta_g(x):                   # g(x) with zeta(x) = sqrt(2/pi) x^(-3/2) g(x) = 2 e^(-x) I_1(x)/x
    x = arb(x); return 2*(-x).exp()*x.bessel_i(arb(1))/x * (arb.pi()/2).sqrt() * x*x.sqrt()
def eps(d, h, m, b):             # Theorem 3 of STEP.md with b0 = D/h and zeta kept exact in the numerator
    n = 2*d-1; D = arb(3*n)/2; h, m, b = arb(h), arb(m), arb(b); E = 2*d*(d-1)
    return (D - b*(h-m)).exp() * ((2*d-1)*b*h/(d*D))**D * (zeta_g(E*D/(h*n))/zeta_g((2*d-2)*b))**n
if __name__ == '__main__':
    for d in (2, 3, 4): claim('d=%d: symmetry group transitive on the %d plaquettes' % (d, len(edges(d))), transitive(d))
    lam = {}
    rows = [(4, (1,1), '3.87'), (4, (3,2), '3.20'), (4, (2,1), '2.55'), (4, (5,2), '2.05'), (4, (3,1), '1.54'), (4, (7,2), '1.02'), (4, (4,1), '0.48'), (4, (9,2), '0.011'),
            (3, (1,4), '3.09'), (3, (1,2), '2.70'), (3, (3,4), '2.37'), (3, (1,1), '2.05'), (3, (3,2), '1.22'), (3, (2,1), '0.56'), (3, (5,2), '0.06'),
            (2, (1,4), '1.16'), (2, (1,2), '0.71'), (2, (3,4), '0.33'), (2, (9,10), '0.10')]
    for d, h, v in rows:
        ph, T, nc = Phi(d, fmpq(*h)); lam[d, h] = 2*d-1-ph
        claim('Lambda_%d(%s) > %s   value %s  (%d cases, worst l from %s)' % (d, fmpq(*h), v, lam[d, h].str(6, radius=False), nc, T), lam[d, h] > arb(v))
    claim('Lambda_4(2) > 2.77 (false: one plaquette at -1 gives 5 - sqrt 5 = 2.7639)', lam[4, (2,1)] > arb('2.77'), True)
    claim('Lambda_4(4) > 0.84 (false: two plaquettes at -1 give 4 - sqrt 10 = 0.8377)', lam[4, (4,1)] > arb('0.84'), True)
    claim('Lambda_4(47/10) > 0', 7-Phi(4, fmpq(47, 10))[0] > 0, True)
    print('Table: d, h, m, smallest integer b with bound < 0.004; then bound at that b and K')
    for d, hs, ms in ((4, ((2,1),(3,1),(7,2),(4,1)), ((0,1),(1,4),(1,2),(3,4),(1,1),(3,2),(2,1))), (3, ((1,1),(3,2),(2,1)), ((0,1),(1,8),(1,4),(1,2),(3,4))), (2, ((1,2),(3,4),(9,10)), ((0,1),(1,16),(1,8),(1,4)))):
        for h in hs:
            out = []
            for m in ms:
                hm = fmpq(*h)-fmpq(*m)
                if hm <= 0: continue
                D = fmpq(3*(2*d-1), 2); b = 1
                while not (fmpq(b)*hm > D and fmpq(b)*fmpq(*h) >= D and eps(d, fmpq(*h), fmpq(*m), b) < arb('0.004')): b += 1
                out.append('m<=%s: b>=%d (%s; K>%s)' % (fmpq(*m), b, eps(d, fmpq(*h), fmpq(*m), b).str(2, radius=False), (2+b*lam[d, h]).str(3, radius=False)))
            print(' d=%d h=%s  ' % (d, fmpq(*h)) + '  '.join(out), flush=True)
    for b, m in ((11, (1,2)), (12, (3,4)), (13, (1,1)), (17, (3,2))):
        claim('d=4, h=4, all b >= %d, walls with min S <= %s: excluded < 0.006' % (b, fmpq(*m)), (fmpq(b)*(4-fmpq(*m)) > fmpq(21, 2)) and eps(4, fmpq(4), fmpq(*m), b) < arb('0.006'))
    claim('d=4, h=4, b = 9, m <= 1: excluded < 0.006', eps(4, fmpq(4), fmpq(1), 9) < arb('0.006'), True)
    print('RESULT', 'OK' if ok else 'FAIL')
