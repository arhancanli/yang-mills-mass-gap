# check_ref4.py : numbers of PAPER.md, version 6, recomputed from the statements in double
# precision, with a relative slack of 1e-13 in the recursion. Not interval arithmetic, so no proof.
# Run: python3 -I check_ref4.py   (standard library only, a few seconds)
from math import log, exp, pi, log1p
ok = True
def chk(name, cond, val=''):
    global ok
    ok = ok and bool(cond)
    print(('OK   ' if cond else 'BAD  ') + name, val)
phi = lambda r: 2*log1p(r) - log1p(r*r)
def inv(p, hi=0.25):
    a, b = 0.0, hi
    if phi(b) < p: return None
    for _ in range(200):
        m = (a+b)/2
        if phi(m) < p: a = m
        else: b = m
    return b*(1+1e-13)
C = lambda b: (1+b)/(1-b)*((1+b*b)*log1p(b)/b - b*log(b))
F = lambda r: -log(r) - 3*C(r)
# 1. constants of the main theorem
a, b = 1e-6, 0.25
for _ in range(200):
    m = (a+b)/2
    if F(m) > 0: a = m
    else: b = m
chk('end of the method p* = 0.0594', 0.0594 < phi(a) < 0.05943, phi(a))
for p, g in ((0.058, 0.035), (1/46, 1.30), (2**-13, 6.70)):
    chk(f'gap at p = {p:.6g} is >= {g}', F(inv(p)) >= g, F(inv(p)))
chk('e^-0.058 = 0.9436', abs(exp(-0.058) - 0.9436) < 5e-5, exp(-0.058))
# planted: the claims must fail for a gap constant slightly too large, and beyond p*
chk('planted: 0.036 at 0.058 is refused', F(inv(0.058)) < 0.036)
chk('planted: threshold 0.0595 is refused', F(inv(0.0595)) < 0)
# 2. recursion of the one-box theorem, sizes 1..400
def step(r, s):
    u = 1 + 1/s
    for _ in range(3):
        q = 2*u*log1p(r) - log1p(r**(2*u))
        r = inv(q)
        if r is None: return None
    return r**u*(1+1e-13)
def closes(P, L, gap, smax=6000):
    r = inv(P)
    if r is None: return False
    for s in range(L, smax):
        z = -log(r); B = r
        # closing test: bound b = r e^(c/s)(1+), z >= m s + c (1+1/s), m = gap/L
        for f in (1.02, 1.05, 1.1, 1.2):
            bb = min(0.25, r*f); c = 3*C(bb)
            if r*exp(c/s) < bb and z >= gap/L*s + c*(1+1/s):
                return True
        r = step(r, s)
        if r is None or r > 0.2: return False
        if -log(r) < gap*(s+1)/L: return False
    return False
bad = [L for L in range(17, 401) if not closes(0.058, L, 0.01)]
chk('0.058 with gap 0.01/L closes for L = 17..400', not bad, bad[:5])
chk('0.058 does not close at L = 16', not closes(0.058, 16, 0.0))
bad = [L for L in range(1, 401) if not closes(0.030, L, 0.0)]
chk('0.030 closes for L = 1..400', not bad, bad[:5])
bad = [L for L in range(4, 64) if not closes(0.052, L, 0.0)]
chk('0.052 closes for L = 4..63', not bad, bad[:5])
# 3. Lemma 3.1
chk('30 e^-12.5 < 2^-13', 30*exp(-12.5) < 2**-13, (30*exp(-12.5), 2**-13))
s = (1 - (1 - (exp(1/46)-1)**2)**0.5)/(exp(1/46)-1)
chk('1/46 gives s <= 0.01099, 90 s <= e^-0.01095', s <= 0.01099 and 90*s <= exp(-0.01095), (s, 90*s))
chk('2431/2025 e^(-0.01095*1024) < 2^-13', 2431/2025*exp(-0.01095*1024) < 2**-13, 2431/2025*exp(-0.01095*1024))
chk('n/L from which 0.058 gives P(n) <= 1/46: 2 e^(-0.01 n/L)', 2*exp(-0.01*453) <= 1/46, 100*log(92))
# 4. Remark 3.3
chk('tv 1/70', -4*log(1-1/70) < 0.058, -4*log(1-1/70))
chk('information 0.029', 2*0.029 <= 0.058)
# 3b. hypothesis (c): step 6 gives D <= 2^-14 for all N >= K, hence P <= 2^-14 at R_0 = M
chk('gap under (c): at 2^-14 above 6.70 (value)', F(inv(2**-14)) > 6.70, F(inv(2**-14)))
chk('0.058 at L >= 256 gives P(n) <= 1/46 for n >= 453 L', 2*exp(-4.53) <= 1/46 < 2*exp(-4.52))
chk('closing conditions at L = 256: r, b, c as in the text', inv(0.058) <= 0.0299 and 0.0299*exp(3.486/256) < 0.0305
    and 3*C(0.0305) <= 3.486 and -log(0.0299) >= 0.01 + 3.486*(1+1/256))
# 5. exponents
C0 = 12*pi**2/44
chk('C_0, 3/2 C_0, one loop drop', abs(C0-2.692) < 5e-4 and abs(1.5*C0-4.0376) < 5e-5 and abs(log(2)/C0-0.2575) < 5e-5, (C0, 1.5*C0, log(2)/C0))
chk('2/(3 C_0) = 0.2477, d = 0.1717', abs(2/(3*C0)-0.2477) < 5e-5 and 0.1716 < 2/(3*C0)*log(2) < 0.1717, (2/(3*C0), 2/(3*C0)*log(2)))
chk('room 0.19 and 4.9 per cent', abs(1.5*C0*0.172/log(2)-1.0019) < 1e-4 and abs(1.5*C0*0.18/log(2)-1.049) < 1e-3, (1.5*C0*0.172/log(2), 1.5*C0*0.18/log(2)))
chk('1/8832 = 1/(46*192)', 46*192 == 8832)
# 6. (b)
A = lambda q, K: 3*9.0**(q+K-1)*(2*q*(q+1))**(q+1)
for q, K, lo, hi in ((1, 2, -22.3, -22), (2, 10, -87.5, -86.5)):
    t = -(q+1)*log(2*q)/log(10) - 6*log(A(q, K))/log(10)
    chk(f'log10 tau_{q}', lo < t < hi, t)
chk('X_1 < tau_1 forces P far below 0.058', -log(1-2*10**-22.1) < 0.058)
# 7. section 8 / 9
chk('ranges 0.3626 to 0.8138 within three steps of 0.1717', (0.8138-0.3626)/0.1717 < 3, (0.8138-0.3626)/0.1717)
chk('665 -> 2.2 in steps of 0.2575: about 2570', abs((665-2.2)/0.2575-2574) < 5, (665-2.2)/0.2575)
chk('0.0445 at size 2 > 0.044; e^-P for 0.77', 0.044423 < 0.0445)
chk('Maloney: 1-e^-P = 1/48', abs(-log(1-1/48)-0.02105) < 1e-5, -log(1-1/48))
print('RESULT check_ref4:', 'OK' if ok else 'FAILED')
