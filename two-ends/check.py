# Checks for TWO_ENDS.md. Run: python -I check.py   (needs numpy, scipy, python-flint). One process, under a minute.
# Part 1 ball arithmetic: constants of Theorems 1 and 3.  Parts 2-4 floating point tests on solvable models with planted wrong statements.
# Part 5 estimates for the table of section 5 (reads ../evidence/run_a.log if present).
import itertools, math, os, re, sys
import numpy as np
from scipy.special import ive
from scipy.optimize import brentq, minimize_scalar, least_squares
from scipy.stats import chi2
from flint import arb, ctx
ctx.prec = 200
OK = True
def chk(name, cond, planted=False):
    global OK
    good = bool(cond) != planted
    OK &= good
    print(('PASS' if good else 'FAIL') + (' (planted, refused)  ' if planted else '  ') + name)
rng = np.random.default_rng(20261222)

print('--- 1. constants (ball arithmetic)')
TH = arb(1)/46; TH2 = arb('0.058')
g1 = ((TH/2).exp()-1).sqrt(); g2 = ((TH2/2).exp()-1).sqrt()
chk('sqrt(e^(1/92)-1) < 0.1046', g1 < arb('0.1046')); chk('sqrt(e^0.029-1) < 0.1716', g2 < arb('0.1716'))
chk('sqrt(e^(1/92)-1) < 0.1040', g1 < arb('0.1040'), planted=True)
def total(a, g): return g*a + a*a/2
rows = {}
for name, th, g, frac, a in (('1/46, P_H=1/92', TH, g1, arb(1)/92, '0.0757'), ('1/46, P_H=0.1/46', TH, g1, arb(1)/460, '0.1191'),
                             ('0.058, P_H=1/46', TH2, g2, TH, '0.1477')):
    m = th-frac; chk(f'threshold {name}: a_s = {a} allowed by Theorem 3, crude value a = {float(m/2):.5f}, gain {float(arb(a)/(m/2)):.1f}', total(arb(a), g) < m)
    chk(f'threshold {name}: a_s = {a} times 1.02', total(arb(a)*arb('1.02'), g) < m, planted=True)
    rows[name] = (float(m/2), float(a))
print('  tolerance eps per block site (half oscillation):   T:      2         3         4         6')
for n, (c, a) in rows.items():
    print(f'   {n:18s} Theorem 1 (any fields)      ' + ' '.join(f'{c/(16*T**4):9.2e}' for T in (2, 3, 4, 6)))
    print(f'   {n:18s} Theorem 3 (short terms, T>=4)' + ' '.join(f'{a/(16*T**4):9.2e}' if T >= 4 else '     -   ' for T in (2, 3, 4, 6)))
g0 = arb('0.01095'); Ck = 30*arb(2401); small = 192*(512*g0).exp()
chk('length bound: 192 e^(512 gamma) < 30*2401, so C = 72030, p = 4', small < Ck)

print('--- 2. response bound (Theorem 2) on random positive kernels, slab of half the short side, adversarial F')
def model(kind, n):
    if kind == 0: A = rng.random((n, n))**rng.integers(1, 6); K = A@A.T
    elif kind == 1: v = rng.random(n)+.2; K = np.outer(v, v)+rng.random()*3*np.diag(rng.random(n))
    else:
        v = np.ones(n); K = np.outer(v, v)/n+10**rng.uniform(-2, 0)*np.eye(n)
    return K/np.linalg.eigvalsh(K)[-1]
worst = 0; worstsup = 0; viol4 = 0; exc = 0
for it in range(600):
    n = int(rng.integers(3, 40)); K = model(it % 3, n); r = 2                                  # short side N = 4 steps, slab of 2 steps
    K2 = K@K; Z1 = np.trace(np.linalg.matrix_power(K, 4)); Z2 = np.trace(np.linalg.matrix_power(K, 8)); P = 2*math.log(Z1)-math.log(Z2)
    M = K2/Z1-np.linalg.matrix_power(K, 6)/Z2
    for mode in range(3):
        if mode == 0: F = np.sign(M.T)[:, None, :]*np.ones((n, n, n))                           # largest first-order effect at |F| <= 1
        elif mode == 1: F = (M.T/K2)[:, None, :]*np.ones((n, n, n)); F = F/abs(F).max()          # extremal for the bound
        else: F = rng.uniform(-1, 1, (n, n, n))
        Fh = np.einsum('abc,ab,bc->ac', F, K, K); E1 = np.sum(Fh*K2.T)/Z1; E2 = np.sum(Fh*np.linalg.matrix_power(K, 6).T)/Z2
        cov = np.sum(Fh*Fh)/Z1-E1**2; D = abs(E1-E2)
        exc = max(exc, D-math.sqrt((math.exp(P/2)-1)*max(cov, 0.)))                              # absolute excess: rounding only
        if cov > 1e-6 and P > 1e-6: worst = max(worst, D/math.sqrt((math.exp(P/2)-1)*cov))
        worstsup = max(worstsup, D/math.sqrt(math.exp(P/2)-1))
        viol4 += D > math.sqrt((math.exp(P/4)-1)*cov)+1e-12
chk(f'|E1 F - E2 F| <= sqrt((e^(P/2)-1) Cov(F,theta F)): largest ratio {worst:.6f}, largest absolute excess {exc:.1e}; with sup norm {worstsup:.4f}', worst < 1+1e-7 and exc < 1e-9 and worstsup < 1)
chk(f'same with e^(P/4) in place of e^(P/2): {viol4} violations', viol4 == 0, planted=True)

print('--- 3. Theorem 3 inequality on chains: P_ex <= P_mod + a sqrt(e^(P_ex/2)-1) + a^2/2, local terms e(u_t,u_t+1), adversarial')
def Pof(K, T): return 2*math.log(np.trace(np.linalg.matrix_power(K, T)))-math.log(np.trace(np.linalg.matrix_power(K, 2*T)))
mx = 0; nolin = 0
for it in range(1500):
    n = int(rng.integers(3, 30)); T = 4; K = model(it % 3, n); eps = 10**rng.uniform(-4, -.3); a = 2*T*eps
    if it % 2: e = eps*rng.choice([-1., 1.], (n, n))
    else:
        K3 = np.linalg.matrix_power(K, 3); K7 = np.linalg.matrix_power(K, 7); e = eps*np.sign((K7/np.trace(K7@K)-K3/np.trace(K3@K)).T)
    Pex = Pof(K, T); Pmod = Pof(K*np.exp(e), T); rhs = a*math.sqrt(math.exp(Pex/2)-1)+a*a/2
    mx = max(mx, (Pex-Pmod)/rhs); nolin += (Pex-Pmod) > 0.05*rhs
chk(f'largest (P_ex-P_mod)/bound = {mx:.3f}', mx <= 1)
chk(f'same with 1/20 of the bound: {nolin} violations', nolin == 0, planted=True)

print('--- 4. exact blocking, 2D Ising, fine boxes 2x4 and 4x4, 2x2 majority with fair ties; block boxes 1x2 and 2x2')
def ising(Lx, Ly, J):
    s = np.array(list(itertools.product((-1, 1), repeat=Lx*Ly)), dtype=np.int8).reshape(-1, Lx, Ly)
    E = np.zeros(len(s))
    E += (s*np.roll(s, 1, 1)).sum((1, 2)) + (s*np.roll(s, 1, 2)).sum((1, 2)); return s, np.exp(J*E)
def block(s, w, normalised=True):
    n, Lx, Ly = s.shape; m = s.reshape(n, Lx//2, 2, Ly//2, 2).sum((2, 4)).reshape(n, -1); V = np.array(list(itertools.product((-1, 1), repeat=m.shape[1])))
    rho = np.zeros(len(V))
    for i, v in enumerate(V): rho[i] = (w*np.prod(np.where(m*v > 0, 1., np.where(m == 0, .5 if normalised else 1., 0.)), axis=1)).sum()
    return V, rho
def EV(V, Lx, Ly): v = V.reshape(-1, Lx, Ly); return (v*np.roll(v, 1, 1)).sum((1, 2))+(v*np.roll(v, 1, 2)).sum((1, 2))
allok = True; bad = 0; thm1 = 0; triv = 0
for J in (.05, .1, .2, .3, .44):
    s1, w1 = ising(2, 4, J); s2, w2 = ising(4, 4, J); Pf = 2*math.log(w1.sum())-math.log(w2.sum())
    V1, r1 = block(s1, w1); V2, r2 = block(s2, w2); Pb = 2*math.log(r1.sum())-math.log(r2.sum()); allok &= abs(Pf-Pb) < 1e-10
    _, q1 = block(s1, w1, False); _, q2 = block(s2, w2, False); bad += abs(2*math.log(q1.sum())-math.log(q2.sum())-Pf) > 1e-3
    for Jb in np.linspace(0, .8, 17):                                                          # Theorem 1 with H = -Jb sum v v', free constant v, Omega = everything
        h1 = np.log(r1)-Jb*EV(V1, 1, 2); h2 = np.log(r2)-Jb*EV(V2, 2, 2)
        def err(v): return 2*abs(h1-2*v).max()+abs(h2-4*v).max()                                 # = 2 (|B1| eps + omega_1) + (|B2| eps + omega_2)
        v = minimize_scalar(err, bounds=(h2.min()/4-3, h2.max()/4+3), method='bounded').x
        PH = 2*math.log(np.exp(Jb*EV(V1, 1, 2)).sum())-math.log(np.exp(Jb*EV(V2, 2, 2)).sum()); thm1 += Pf > PH+err(v)+1e-9
    PHt = 2*math.log(np.exp(.1*EV(V1, 1, 2)).sum())-math.log(np.exp(.1*EV(V2, 2, 2)).sum()); triv += abs(PHt-Pf) > 1e-3
chk('P of the block densities = P of the fine theory, five couplings', allok)
chk('same with a kernel that is not normalised', bad == 0, planted=True)
chk(f'Theorem 1 on 85 pairs (J, J_block): {thm1} violations', thm1 == 0)
chk('"block measure equal to the reference measure on both boxes implies equal P" (kernel V independent of U, reference coupling 0.1)', triv == 0, planted=True)

print('--- 5. estimates for the meeting point (nothing proved except the column "Thm A")')
c1 = 11/(3*math.pi**2); c2 = 32*(34/3*4)/(16*math.pi**2)**2
TS = {1: .119, 2: 1.28, 3: 1.904, 4: 2.084, 5: 2.182, 6: 2.257, 8: 2.371, 10: 2.448, 12: 2.506, 16: 2.597, 20: 2.668, 24: 2.729, 32: 2.837}   # EVIDENCE, section 4
F = lambda b: (b-c2/c1*math.log(c1*b+c2))/c1
def lnT(b):
    if b <= 2.837:
        t = sorted(TS); x = [TS[k] for k in t]; return math.log(next(k for k in t if TS[k] >= b-1e-9))
    return math.log(32)+F(b)-F(2.837)
u = lambda b: ive(2, b)/ive(1, b); zeta = lambda x: 2*ive(1, x)/x if x > 1e-9 else 1.
def logthmA(b, th):                                                                             # Theorem A of ENERGY.md: min over nu of e^(-nu s0) zeta(b-nu)/zeta(b)
    s0 = 1-math.cos(th); f = lambda x: -(b-x)*s0+math.log(zeta(x))-math.log(zeta(b)); r = minimize_scalar(f, bounds=(1e-6, b), method='bounded'); return min(0., r.fun)
logG = lambda b, th, var=.156: chi2.logsf(b*th*th/var, 3)                                        # Gaussian estimate for a block plaquette
slope = {}
p = '../evidence/run_a.log'; here = os.path.dirname(os.path.abspath(__file__)); p = os.path.join(here, p)
if os.path.exists(p):
    MC = {}
    for l in open(p):
        m = re.match(r'STEP T=(\d) b=([\d.]+).*dPdb=(-?[\d.]+) err=([\d.]+).*fac=1.000', l)
        if m: MC.setdefault(int(m[1]), []).append((float(m[2]), float(m[3]), float(m[4])))
    for T, (A, n) in {2: (480, 8), 3: (1296, 12)}.items():
        d = np.array(MC[T]); P = lambda b, c: A*u(b)**n*np.exp(c[0]*u(b)**2+c[1]*u(b)**4); D = lambda b, c: (P(b+1e-4, c)-P(b-1e-4, c))/2e-4
        c = least_squares(lambda c: (D(d[:, 0], c)-d[:, 1])/d[:, 2], [0., 0.]).x; bs = brentq(lambda b: P(b, c)-1/46, .3, 2.6); slope[T] = float(D(bs, c)/P(bs, c))
        print(f'  T={T}: b* = {bs:.3f}, d log P/db there {slope[T]:.1f}; P x 46 at b*-0.2, -0.1, -0.05: ' + ' '.join(f'{46*P(bs-x, c):.2f}' for x in (.2, .1, .05)))
slope[4] = .5*(.18/.0111+5.37/.2815)                                                             # model values printed in evidence.log at b = 2.0 and 2.2
print(f'  T=4: d log P/db about {slope[4]:.0f} (model); T >= 10: about 32 (from EVIDENCE, section 4, rows P(2T;b*+0.172) x 46)')
print('  b0    T*(b0)    links 64T^4  slice links | d(coupling) Thm1 eps   Thm3 eps  | P(angle>=1): Thm A, Gauss | angle reached somewhere in the box: Gauss, Thm A | steps from 50, 665, 6400')
for b0 in (1.0, 1.28, 1.9, 2.08, 2.25, 2.44, 2.83, 3, 4, 5, 6, 8, 10, 12, 15, 20):
    lt = lnT(b0); T = math.exp(lt); l10 = lambda x: x/math.log(10)
    sl = slope.get(round(T), 32 if T >= 8 else 24); lnN = math.log(48)+4*lt; need = math.log(.002)-lnN
    f = lambda th: logG(b0, th)-need; thG = brentq(f, 1e-3, 50); g = logthmA(b0, math.pi)-need
    thA = f'{brentq(lambda th: logthmA(b0, th)-need, 1e-3, math.pi):.2f}' if g < 0 else 'all'
    cr = l10(math.log(1/184/16)-4*lt); bo = l10(math.log(.0757/16)-4*lt)
    print(f'  {b0:5.2f} {T:9.3g}   10^{l10(math.log(64)+4*lt):5.1f}     10^{l10(math.log(24)+3*lt):5.1f}  |  {math.log(2)/sl:5.3f}   10^{cr:6.1f}  ' + (f'10^{bo:6.1f}' if T > 3.5 else '    -    ') +
          f' |  {math.exp(logthmA(b0, 1.)):8.1e} {math.exp(logG(b0, 1.)):8.1e} |  {thG:4.2f}  {thA:>4s} |  ' + ' '.join(f'{(bw-b0)/.2575:6.0f}' for bw in (50, 665, 6400)))
print('  wrapping terms: 32 T^4 e^(-mu T) for decay rates 1.25 (hard midpoint) and 2.83 (noise kappa/b = 8), T = 2,3,4,5,6,8,12,16,20')
for mu in (1.25, 2.83): print(f'   mu={mu}: ' + ' '.join(f'{32*T**4*math.exp(-mu*T):8.1e}' for T in (2, 3, 4, 5, 6, 8, 12, 16, 20)))
T = 4; V = 512
for chi in (1, 2, 10):                                                                           # Theorem 3 with a susceptibility bound: 2T sqrt((e^(P/2)-1) V chi) eps + |B2| chi eps^2/2
    A2 = 16*T**4*chi/2; A1 = 2*T*math.sqrt((math.exp(1/92)-1)*V*chi); e = (-A1+math.sqrt(A1*A1+4*A2/92))/(2*A2); print(f'   T=4, susceptibility {chi}: eps = {e:.1e}')
print('  plaquette response at T=4, P=1/46: Delta<s_p> = (d log P/db)/(46 x 96 T^4) =', f'{slope[4]/46/(96*256):.1e}', ' against the bound 0.1046 x sup norm')
print('RESULT', 'OK' if OK else 'FAILED')
