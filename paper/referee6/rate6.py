"""referee6: the rate 0.07/R_0 (Appendix H, end of step 8), own program, mpmath intervals + the exact recursion of step 5.
Differs from check_rate9.py: (A) rational interval arithmetic of the seven sizes with outward rounding (mpmath.iv), c taken at the START of
each stage; (B) the exact finite recursion r -> U_u(U_u(U_u(r)))^u with phi inverted by Newton, no bound C(h) used; (C) the limit equation
dz/dt = (z-c(z))/t; (D) numbers of steps 7, 8 and of the Main Theorem; (E) planted failures."""
import math, sys
from mpmath import iv, mp, mpf
iv.prec = 120; mp.prec = 120
ok = []
def T(name, b): ok.append((name, bool(b)))
# --- functions on intervals
def Phi(r): return 2*iv.log(1+r) - iv.log(1+r*r)
def C(h): return (1+h)/(1-h)*((1+h*h)*iv.log(1+h)/h - h*iv.log(h))
def invphi(p):          # upper bound of the root in (0,1/4]
    lo, hi = mpf(0), mpf(1)/4
    for _ in range(100):
        m = (lo+hi)/2
        if Phi(iv.mpf(m)).a > iv.mpf(p).b: hi = m
        else: lo = m
    return hi
def lo(x): return iv.mpf(x.a)
S = [1, 2, 3, 5, 8, 14, 25]
def seven(p, S):
    z = lo(-iv.log(iv.mpf(invphi(p)))); out = [z]
    for a, b in zip(S, S[1:]):
        c = 3*C(iv.mpf(iv.exp(-z).b))
        if not (z-c).a > 0: return None, out, c
        z = lo((z-c)*iv.mpf(b)/a + c); out.append(z)
    c = 3*C(iv.mpf(iv.exp(-z).b))
    return (z-c)/S[-1], out, c
m, out, c = seven('0.058', S)
f = lambda x: mp.nstr(mpf(x.a), 8)
print('A  z =', *[f(o) for o in out], ' c25 =', mp.nstr(mpf(c.b), 8), ' slope =', f(m))
T('A: slope > 0.0733', m.a > mpf('0.0733'))
for o, q in zip(out, ['3.5104', '3.545', '3.588', '3.683', '3.848', '4.217', '4.970']): T('A: z >= '+q, o.a >= mpf(q))
T('A: c25 <= 3.137', c.b <= mpf('3.137'))
# chain with the PRINTED (rounded down) z only, as a reader would do by hand
zp = ['3.5104', '3.545', '3.588', '3.683', '3.848', '4.217', '4.970']; good = True
for i in range(6):
    z = iv.mpf(zp[i]); cc = 3*C(iv.mpf(iv.exp(-z).b)); w = (z-cc)*iv.mpf(S[i+1])/S[i] + cc
    print('   from printed', zp[i], 'at', S[i], '->', f(w), 'printed', zp[i+1]); good &= w.a >= mpf(zp[i+1])
print('   printed values reproduce each other without carrying more digits:', good, '(remark in the report; not an error)')
# --- C increasing on (0,1/4], proof by hand: C = q(A+B), q=(1+h)/(1-h), q'/q = 2/(1-h^2) >= 2; A = (1+h^2)log(1+h)/h, A' >= -(1+h^2)/2 >= -17/32
#     because log(1+h)/h = int_0^1 dt/(1+ht) has derivative >= -1/2; B = -h log h, B' = -log h - 1 > 0; A+B >= 4 log(5/4). So C'/C >= 2-(17/32)/(4 log(5/4)) > 0
T('C increases on (0,1/4]: 2 - (17/32)/(4 log 1.25) > 0', (2-(iv.mpf(17)/32)/(4*iv.log(iv.mpf(5)/4))).a > 0)
T('C increases: 5000 grid differences', all(C(iv.mpf(k+1)/20000).a > C(iv.mpf(k)/20000).b for k in range(1, 5000)))
# --- B: exact finite recursion of step 5
def phi(r): return 2*math.log1p(r) - math.log1p(r*r)
def inv(P, r):
    for _ in range(40):
        d = (phi(r)-P)/(2*(1-r)/((1+r)*(1+r*r))); r -= d
        if abs(d) < 1e-17: break
    return r
def U(v, r): return inv(2*v*math.log1p(r) - math.log1p(r**(2*v)), r)
def rec(L, p, tmax):
    r = inv(p, 0.03); s = L; best = {}
    while s < tmax*L:
        u = 1+1/s
        for _ in range(3): r = U(u, r)
        if r > .25: return None
        r = r**u; s += 1
    z = -math.log(r); h = r; c = 3*float(mpf(C(iv.mpf(h)).b))
    # closing step 6 with h slightly above r*exp(c/s)
    h = r*math.exp(3.6/s)*1.0000001; c = 3*float(mpf(C(iv.mpf(h)).b)); m = (z - c*(1+1/s))/s
    return z, m*L, r*math.exp(c/s) < h
for L in (300, 1000):
    z, mm, cond = rec(L, 0.058, 25); print('B  exact recursion, L =', L, ': z(25L) = %.5f, closing slope*L = %.5f' % (z, mm), cond); T('B: L=%d slope > 0.07' % L, mm > 0.07 and cond)
# --- C: limit equation
def ode(p, t1=1e7, n=60000):
    z = -math.log(inv(p, 0.03)); g = lambda z: z-3*((1+math.exp(-z))/(1-math.exp(-z)))*((1+math.exp(-2*z))*math.log1p(math.exp(-z))*math.exp(z)+z*math.exp(-z))
    h = math.log(t1)/n; x = 0
    for _ in range(n):
        if g(z) <= 0: return None
        if z > 600: return (z-3)*math.exp(-x)
        k1 = g(z); k2 = g(z+h*k1/2); k3 = g(z+h*k2/2); k4 = g(z+h*k3); z += h*(k1+2*k2+2*k3+k4)/6; x += h
    return g(z)/t1
print('C  limit of infinitely many sizes: %.5f' % ode(0.058)); T('C: about 0.096', abs(ode(0.058)-0.0956) < 5e-4)
# --- D: numbers of the paper
F = lambda p: (lambda r: -iv.log(r) - 3*C(r))(iv.mpf(invphi(p)))
for p, q in (('0.058', '0.035'), (iv.mpf(1)/46, '1.30'), (iv.mpf(2)**-13, '6.70')):
    x = F(p); print('D  F at', p if isinstance(p, str) else mp.nstr(mpf(p.a), 6), '=', f(x)); T('D: F >= '+q, x.a >= mpf(q))
T('D: F(0.0594) > 0 > F(0.0595)', F('0.0594').a > 0 and F('0.0595').b < 0)
r = invphi('0.058'); c = 3*C(iv.mpf('0.0305')); print('D  r_L = %s, 3C(0.0305) = %s' % (mp.nstr(r, 8), f(c)))
T('D: step 7: r_L <= 0.0299, c <= 3.486', r <= mpf('0.0299') and c.b <= mpf('3.486'))
zL = -iv.log(iv.mpf('0.0299')); T('D: step 7: z_L >= 0.01 + c(1+1/256)', zL.a >= (iv.mpf('0.01')+iv.mpf('3.486')*(1+iv.mpf(1)/256)).b)
T('D: step 7: r_L e^(c/L) < h', (iv.mpf('0.0299')*iv.exp(iv.mpf('3.486')/256)).b < mpf('0.0305'))
T('D: 30 e^-12.5 < 2^-13 and < 1/6912', 30*math.exp(-12.5) < min(2**-13, 1/6912)); T('D: 2 e^-4.53 <= 1/46', 2*math.exp(-4.53) <= 1/46)
T('D: phi(r)<log2 on (0,1/4], (1-r^2)log(1/r)>=1 at 1/4', (15/16)*math.log(4) >= 1)
C0 = 24*math.pi**2/88; print('D  C_0 = %.5f, 1.5 C_0 = %.5f, 2/(3C_0) = %.5f, d = %.6f, log2/C_0 = %.6f' % (C0, 1.5*C0, 2/3/C0, 2/3/C0*math.log(2), math.log(2)/C0))
T('D: 2.692, 4.0376, 0.2477, 0.1717, 0.2575', abs(C0-2.692) < 5e-4 and abs(1.5*C0-4.0376) < 5e-5 and abs(2/3/C0-.2477) < 5e-5 and 2/3/C0*math.log(2) < .1717 and abs(math.log(2)/C0-.2575) < 5e-5)
# --- smaller boxes: least L where the finite recursion closes with 0.01/L; and 0.030 at small L
def closes(L, p, want, smax=60000):
    r = inv(p, 0.03); s = L
    while s < smax:
        z = -math.log(r); h = r*1.0000001
        for _ in range(6):
            c = 3*float(mpf(C(iv.mpf(min(h, .24))).b)) if s > 60 else 99; h = r*math.exp(min(c, 20)/s)*1.0000001
        if s > 60 and s % 20 == 0 and h < .25 and (z - c*(1+1/s))/s >= want/L: return s
        u = 1+1/s
        for _ in range(3):
            r = U(u, r)
            if r > .25: return None
        r = r**u; s += 1
    return None
print('D  closes with 0.058, 0.01/L: ', {L: closes(L, .058, .01, 4000) for L in (14, 15, 16, 17, 18, 19, 20, 64, 255)})
print('D  closes with 0.030, 0.03/L: ', {L: closes(L, .030, .03, 4000) for L in (1, 2, 3, 4, 8)})
# --- E planted
T('E planted: 0.0734 not reached', not m.a > mpf('0.0734')); T('E planted: 0.0595 fails', seven('0.0595', S)[0] is None)
for a, b in ok: print('OK  ' if b else 'FAIL', a)
print('RESULT', 'OK' if all(b for _, b in ok) else 'FAIL', sum(b for _, b in ok), 'of', len(ok))
