"""Check for APPENDIX.md, H, end of step 8: the rate 0.07/R_0 at the threshold 0.058.
Ball arithmetic (python-flint), so every printed comparison is a proved one for the stated recursion; the recursion itself is on paper.
Recursion: z_(s+1) >= (1+1/s)(z_s - c/s) while z_s >= z, c = 3C(h), h = e^-z in the limit and h = e^(-z+4/s) for finite L.  So z_s'/s' >= z_s/s - c sum_{k=s}^{s'-1} 1/k^2.
Limit L -> infinity: z' = (z-c) t'/t + c.  Finite L: sum 1/k^2 <= 1/(s-1) - 1/(s'-1)."""
import sys
from flint import arb, ctx
ctx.prec = 200
phi = lambda r: 2*(1+r).log() - (1+r*r).log()
C = lambda h: (1+h)/(1-h)*((1+h*h)*h.log1p()/h - h*h.log())
def start(p):                                   # upper bound r of phi^-1(p), by bisection on proved signs
    lo, hi = arb(0), arb(1)/4
    for _ in range(150):
        m = arb(((lo+hi)/2).mid())
        if phi(m) > p: hi = m
        else: lo = m
    assert phi(hi) > p and phi(hi) - p < arb(10)**-30
    return hi
T = [1, 2, 3, 5, 8, 14, 25]
def run(p, T, L=None, show=False):
    """proved lower bound of m*L (L finite) or m*R_0 (limit)"""
    z = -start(p).log(); z = z.lower() if hasattr(z, 'lower') else z; out = [z]
    up = lambda t: arb(0) if L is None else 4/(arb(t)*L)      # three longer sides raise r by a factor below e^(4/s): h = e^(-z + 4/s)
    for a, b in zip(T, T[1:]):
        c = 3*C((-z + up(a)).exp())
        if not z > c: return None
        if L is None: z1 = (z-c)*b/a + c
        else: s, t = arb(a*L), arb(b*L); z1 = t*(z/s - c*(1/(s-1) - 1/(t-1)))
        if not z1 > z: return None
        z = z1.lower(); out.append(z)
    c = 3*C((-z + up(T[-1])).exp())
    # for all later s: z_s/s >= z/s0 - c/(s0-1)
    m = (z-c)/T[-1] if L is None else L*(z/(T[-1]*L) - c/(T[-1]*L-1))
    if show: print('  z =', ' '.join(o.str(6, radius=False) for o in out), ' last c =', c.str(6, radius=False), ' m =', m.str(6, radius=False))
    return m
p = arb('0.058'); ok = []
m = run(p, T, None, True); ok.append(('limit, seven sizes, m > 0.07', m > arb('0.07')))
m = run(p, T, 10**6, True); ok.append(('L = 10^6, seven sizes, m > 0.07', m > arb('0.07')))
m = run(p, [1], None, True); ok.append(('one size, m > 0.035', m > arb('0.035')))
many = [arb(101)**k/arb(100)**k for k in range(700)]
m = run(p, many, None); print('  700 sizes with ratio 1.01: m =', m.str(6, radius=False)); ok.append(('many sizes, m > 0.09', m > arb('0.09')))
m = run(p, T); ok.append(('planted: 0.074 with seven sizes is not reached', not m > arb('0.074')))
ok.append(('planted: threshold 0.0595 fails', run(arb('0.0595'), T) is None))
# C increases on (0, 1/4]: checked on a grid of cells by the sign of the derivative enclosure
def dC(h): e = arb(10)**-20; return (C(h+e)-C(h))/e
ok.append(('C increases at 2000 grid points of (0,1/4] (check, not a proof; the proof is in step 6)', all(dC(arb(k)/8000) > 0 for k in range(1, 2001))))
for a, b in ok: print('OK  ' if b else 'FAIL', a)
print('RESULT', 'OK' if all(b for _, b in ok) else 'FAIL'); sys.exit(0 if all(b for _, b in ok) else 1)
