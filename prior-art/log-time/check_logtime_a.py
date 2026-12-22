"""LOGTIME, program A. Closed formulas (Poisson / Bessel sums) at very large periods.
E(P,s) = log Z(s;P^3)^2/Z(2s;P^3).  Rule under test (d transverse dimensions, d = 3 or 1):
   a(c) = growth exponent of E(P, c log P) in P (0 if E does not grow);  if a(c) < 1 the rule certifies  gap >= d (1-a)/c.
A rule is REFUSED if it certifies more than the exact gap of a theory in the list."""
import sys
from mpmath import mp, mpf, log, exp, pi, sqrt, besselk, inf, ceil
mp.dps = 30
OK = True
def say(name, cond, extra=""):
    global OK
    OK &= bool(cond)
    print(("ok   " if cond else "FAIL ") + name + "  " + extra)

def shells(vmax):
    r = {}
    for a in range(-vmax, vmax+1):
        for b in range(-vmax, vmax+1):
            for c in range(-vmax, vmax+1):
                q = a*a+b*b+c*c
                r[q] = r.get(q, 0)+1
    return sorted(r.items())
SH = shells(3)

def E_massive(P, s, mu):          # one real scalar, 4D, continuum
    tot = mpf(0)
    for l in range(1, 60, 2):
        t = mpf(0)
        for q, m in SH:
            d2 = l*l*s*s + P*P*q
            x = mu*sqrt(d2)
            if x > 3000: continue
            t += m*besselk(2, x)/d2
        tot += t
        if l*mu*s > 90: break
    return P**3*mu**2*s/pi**2*tot

def E_massless(P, s):             # one massless scalar, zero mode left out (its own contribution is O(log))
    # sum over n != 0 of 2 artanh(exp(-2 pi s |n|/P)) = bulk (pi^2/48)(P/s)^3 + finite-size terms O(P/s)
    x = 2*pi*s/P
    if x > mpf('0.05'):
        tot = mpf(0); N = int(40/x)+2
        N = min(N, 60)
        for a in range(-N, N+1):
            for b in range(-N, N+1):
                for c in range(-N, N+1):
                    q = a*a+b*b+c*c
                    if q == 0: continue
                    y = float(x)*q**0.5
                    if y > 40: continue
                    import math
                    tot += 2*math.atanh(math.exp(-y))
        return mpf(tot)
    return pi**2/48*(P/s)**3

def E_su2_2d(P, s, g2=mpf(1)):    # 2D SU(2), heat kernel, circle P, time s
    def lz(t):
        return log(sum(exp(-g2/2*mpf(n*n-1)/4*t*P) for n in range(1, 40)))
    e = 2*lz(s)-lz(2*s)
    return e

def E_ising_ordered(P, s, m):     # 2D Ising scaling limit, T < T_c, kink mass m; periodic spins
    def Zs(t):
        # NS even + R even sectors, energies relative to the NS vacuum
        from mpmath import quad
        K = int(P*60/(2*pi*t))+5
        def prod(shift, sign):
            L = mpf(0)
            for n in range(-K, K):
                k = 2*pi*(n+shift)/P
                L += log(1+sign*exp(-t*sqrt(m*m+k*k)))
            return exp(L)
        dE = exp(-m*P)               # NS/R splitting, order exp(-mP): kept only as a tiny number
        ns = (prod(mpf(1)/2, 1)+prod(mpf(1)/2, -1))/2
        r = (prod(0, 1)+prod(0, -1))/2
        return ns+exp(-t*dE)*r
    return 2*log(Zs(s))-log(Zs(2*s))

def exponent(E, c, P1, P2, srule):
    e1, e2 = E(P1, srule(c, P1)), E(P2, srule(c, P2))
    if e2 <= max(e1, mpf(1)): return mpf(0)
    return max(mpf(0), (log(1+e2)-log(1+e1))/log(P2/P1))

LOGS = lambda c, P: ceil(c*log(P))
def certified(E, cs, P1, P2, d, srule=LOGS, bar=1, power=None):
    best = mpf(0); arg = None
    for c in cs:
        a = exponent(E, c, P1, P2, srule)
        if a < bar:
            g = d*(1-a/bar)/c
            if g > best: best, arg = g, (c, a)
    return best, arg

# T1: SYLforge's table for mu = log 2, P = 2^j, s = r j
tab = {(8,2):0.344581,(16,2):28.8172,(32,2):640972,(8,3):6.95336e-4,(16,3):2.32942e-4,(32,4):1.20323e-14,(128,3):9.80743e-6}
worst = max(abs(E_massive(mpf(2)**j, mpf(r*j), log(2))/v-1) for (j, r), v in tab.items())
say("T1 table of the draft reproduced", worst < 1e-5, "largest relative difference %.1e" % float(worst))

# T2: massive scalar, exact gap mu
mu = mpf(1); P1, P2 = mpf(2)**2000, mpf(2)**4000
cs = [mpf(k)/20 for k in range(1, 121)]
big = lambda P, s: 2*P**3*exp(-mu*s)*(mu/(2*pi*s))**1.5*(1+mpf(15)/(8*mu*s))  # leading term, l = 1, v = 0
chk = [abs(E_massive(mpf(2)**80, mpf(k), mu)/big(mpf(2)**80, mpf(k))-1) for k in (60, 120)]
say("T2a leading term against the full sum", max(chk) < 2e-3, "%.1e" % float(max(chk)))
g, arg = certified(big, cs, P1, P2, 3)
say("T2b massive scalar: certified <= exact gap", g <= mu*(1+mpf(1)/100), "certified %.4f of 1 at c = %s, exponent %.3f" % (float(g), arg[0], float(arg[1])))
ex = [(float(c), float(exponent(big, c, P1, P2, LOGS))) for c in (mpf(1), mpf(2), mpf('2.5'), mpf(3), mpf(4))]
say("T2c exponent is max(0, 3 - c mu)", all(abs(a-max(0, 3-c)) < 0.02 for c, a in ex), str([(c, round(a, 3)) for c, a in ex]))

# T3: massless scalar (exact gap 0)
r = E_massless(mpf(40), mpf(1))/(pi**2/48*mpf(40)**3)
say("T3a massless: bulk law (pi^2/48)(P/s)^3", abs(r-1) < 0.02, "ratio %.4f at P/s = 40" % float(r))
g, arg = certified(E_massless, cs+[mpf(10)**k for k in range(1, 6)], P1, P2, 3)
say("T3b massless: nothing certified", g == 0, "exponent %.4f at c = 3" % float(exponent(E_massless, mpf(3), P1, P2, LOGS)))

# T4: 2D SU(2): on the infinite line the only state is the vacuum (exact gap +infinity)
vals = [E_su2_2d(mpf(10)**k, ceil(mpf('0.01')*log(mpf(10)**k))) for k in (2, 4, 8)]
say("T4 2D SU(2): test passes at c = 0.01", vals[-1] < 1e-100 and vals[0] < 1, "E = %.1e, %.1e at P = 1e2, 1e4" % (float(vals[0]), float(vals[1])))

# T5: 2D Ising, two phases: every box number stays at log 2, the log-time rule (d = 1) still works. Exact local gap 2m
m = mpf(1)
box = [float(E_ising_ordered(2*T, T, m)) for T in (mpf(4), mpf(8), mpf(16))]
say("T5a ordered Ising: one-box number stays above 0.058", min(box) > 0.6, "P(T) = %s, log 2 = 0.6931" % [round(b, 4) for b in box])
lt = [(c, [float(E_ising_ordered(P, ceil(c*log(P)), m)) for P in (mpf(50), mpf(400))]) for c in (mpf(1), mpf(2))]
say("T5b same model at s = c log P: bounded", all(v[1] < 2.5 for _, v in lt), str([(float(c), [round(x, 3) for x in v]) for c, v in lt]))
def E_ising_big(P, s):            # same model, m = 1, splitting exp(-mP) dropped, exact kink sum over Bessel functions
    def lz(t):                     # Z = prod(1+x) + prod(1-x), sums over momenta replaced by integrals
        up = P/pi*sum((-1)**(l+1)*besselk(1, l*t)/l for l in range(1, 30))
        dn = -P/pi*sum(besselk(1, l*t)/l for l in range(1, 30))
        return up+log(1+exp(dn-up))
    return 2*lz(s)-lz(2*s)
d5 = abs(E_ising_big(mpf(400), mpf(6))/E_ising_ordered(mpf(400), mpf(6), m)-1)
g, arg = certified(E_ising_big, [mpf(k)/20 for k in range(1, 61)], mpf(2)**2000, mpf(2)**4000, 1)
say("T5c ordered Ising: certified gap m, exact local gap 2m", d5 < 1e-2 and abs(g-1) < 0.02 and g <= 2, "certified %.4f; two formulas agree to %.0e" % (float(g), float(d5)))

# T6: planted wrong rules; each must certify a massless theory and be refused
linear = lambda c, P: c*P
g, arg = certified(lambda P, s: E_massless(P, s), [mpf(1)/4, mpf(1)/2], mpf(400), mpf(1600), 3, srule=linear)
say("T6a wrong rule 's = c P' certifies the massless scalar -> REFUSED", g > 0, "claims gap >= %.1f, exact 0; E = %.3f at every P" % (float(g), float(E_massless(mpf(400), mpf(200)))))
g, arg = certified(E_massless, [mpf(3)], P1, P2, 3, bar=mpf('3.0001'))
say("T6b wrong rule 'E <= C P^3 is enough' certifies the massless scalar -> REFUSED", g > 0, "claims gap >= %.4f, exact 0" % float(g))
g, arg = certified(big, cs, P1, P2, 3.3)
say("T6c wrong constant 3.3 in place of 3 exceeds the exact gap -> REFUSED", g > mu*(1+mpf(1)/100), "claims %.3f, exact 1" % float(g))

# T7: sizes. gluons of SU(2): 6 free modes. Units: mass 1
print("     E at s = 3 log P:   P      allowed P^0.9    massless SU(2), 6 modes    massive scalar")
for k in (2, 3, 4, 6):
    P = mpf(10)**k; s = ceil(3*log(P))
    print("     %26.0e %14.3g %22.3g %20.3g" % (float(P), float(P**0.9), float(6*pi**2/48*(P/s)**3), float(E_massive(P, s, mu))))
print("RESULT", "OK" if OK else "FAILED"); sys.exit(0 if OK else 1)
