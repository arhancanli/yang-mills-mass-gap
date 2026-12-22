# Referee 1 for TWO_ENDS.md: own program, written without using check.py. Run: python -I ref_check.py  (numpy, scipy). One process.
# Planted wrong statements are marked PLANT; a PLANT line passes when the wrong statement is caught.
import itertools, math, time
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ive
from scipy.stats import chi2
t0 = time.time(); allok = True
def say(tag, cond, text, plant=False):
    global allok
    good = bool(cond) != plant; allok &= good
    print(('ok    ' if good else 'WRONG ') + ('PLANT caught: ' if plant and good else 'PLANT MISSED: ' if plant else '') + f'[{tag}] {text}')
rng = np.random.default_rng(77)

print('== A. tolerances, solved from the inequalities')
def a_short(th, PH):                                            # largest a with a sqrt(e^(th/2)-1) + a^2/2 = th - PH
    g = math.sqrt(math.expm1(th/2)); return -g + math.sqrt(g*g + 2*(th - PH))
for th, PH, doc1, doc3 in ((1/46, 1/92, (2.1e-5, 4.2e-6, 1.3e-6, 2.6e-7), (1.8e-5, 3.6e-6)), (1/46, .1/46, (3.8e-5, 7.5e-6, 2.4e-6, 4.7e-7), (2.9e-5, 5.7e-6)),
                           (.058, 1/46, (7.1e-5, 1.4e-5, 4.4e-6, 8.7e-7), (3.6e-5, 7.1e-6))):
    e1 = [(th-PH)/(32*T**4) for T in (2, 3, 4, 6)]; a = a_short(th, PH); e3 = [a/(16*T**4) for T in (4, 6)]
    good = all(abs(x/y-1) < .04 for x, y in zip(e1+e3, doc1+doc3))
    say('A', good, f'th={th:.4f} P_H={PH:.4f}: Thm 1 ' + ' '.join(f'{x:.2e}' for x in e1) + f' | a_s={a:.4f}, Thm 3 ' + ' '.join(f'{x:.2e}' for x in e3))
say('A', a_short(1/46, 1/92) > .0757*1.02, 'a_s could be 2 per cent larger', plant=True)
g = .01095
say('A', 192*math.exp(512*g) < 72030 and 30*2401 == 72030, f'192 e^(512 gamma) = {192*math.exp(512*g):.0f} < 72030; log2/4.0376 = {math.log(2)/4.0376:.5f}')
for T, need in ((4, (1, 2, 10)), (6, (1, 2, 10))):
    out = []
    for chi in need: out.append(math.sqrt(2/92/(16*T**4*chi)))
    print(f'      second-order term alone (16 T^4 chi eps^2/2 <= 1/92), T={T}, chi=1,2,10: ' + ' '.join(f'{x:.1e}' for x in out) + '   <- cap for device 1, document says about 1e-2')

cap = math.sqrt(2/92)/(16*4**4); print(f'      device 1 with C <= V eps^2 chi only (no bound on tilted variances): even with first-order term 0, T=4: eps <= {cap:.1e}, gain over Theorem 3 at most {cap/(a_short(1/46, 1/92)/4096):.2f}')
def eps_chi(T, chi): V = (2*T)**3; A1 = 2*T*math.sqrt(math.expm1(1/92)*V*chi); A2 = 8*T**4*chi; return (-A1+math.sqrt(A1*A1+4*A2/92))/(2*A2)
say('A', all(abs(eps_chi(4, c)/d-1) < .06 for c, d in ((1, 5.4e-4), (2, 3.8e-4), (10, 1.7e-4))), 'T=4, both chi bounds: eps = ' + ', '.join(f'{eps_chi(4, c):.1e}' for c in (1, 2, 10)))
for T in (4, 6):                                                # chi if correlations fall by the factor 0.011 over the full side 2T (what a box number of 1/46 suggests), sup norm at distance 0
    r = np.minimum(np.arange(2*T), 2*T-np.arange(2*T)); d = np.maximum.reduce(np.meshgrid(r, r, r)); ch = (.011**(d/(2*T))).sum(); print(f'      estimate of the route named in device 1: T={T}: chi about {ch:.0f}, eps {eps_chi(T, ch):.1e}, gain over Theorem 3: {eps_chi(T, ch)*16*T**4/a_short(1/46, 1/92):.1f}')

print('== B. 2D SU(2), exact: torus Z(A) = sum_d beta_d^A; Wilson and K-fold decimated plaquette weights')
D = np.arange(1, 400)
lb = lambda b: np.log(2*ive(D, b)/b + 1e-320)                   # log beta_d
th = (np.arange(20000)+.5)*math.pi/20000; meas = 2/math.pi*np.sin(th)**2*math.pi/20000
def P2(l, n, w):                                                # P for short side n, transverse side w
    f = lambda A: np.log(np.exp(A*(l-l[0])).sum()); return 2*f(n*w)-f(2*n*w)
def probs(l, A): x = np.exp(A*(l-l[0])); return x/x.sum()
def response(l, n, w, dm=60):
    """row of w plaquettes, class function f with |f|<=1 chosen to make the difference largest; returns delta per plaquette, rhs, P, cov"""
    p1, p2 = probs(l, n*w)[:dm], probs(l, 2*n*w)[:dm]; d = D[:dm]
    lw = weight(l); chi_d = np.sin(np.outer(d, th))/np.sin(th)
    use = (p1 > 1e-30); dens = np.zeros((dm, th.size))
    dens[use] = chi_d[use]/d[use, None]*np.exp(l[0]-l[:dm][use])[:, None]*lw    # law of one plaquette if the state is d
    f = np.sign((p2-p1) @ dens); gd = (dens*meas) @ f
    dl = p2@gd-p1@gd; cov = p1@gd**2-(p1@gd)**2; P = P2(l, n, w)
    return dl, cov, P
def weight(l):                                                  # exp of normalised plaquette weight, sum_d d beta_d/beta_1 chi_d
    m = int(min(399, np.sum(l-l[0] > -60)+2)); return (D[:m]*np.exp(l[:m]-l[0])) @ (np.sin(np.outer(D[:m], th))/np.sin(th))
worst = 0; bad4 = 0; cnt = 0
for b in (.3, 1, 2.6, 6, 15, 40):
    for n in (2, 4, 6, 8):
        for w in (2, 4, 8, 16):
            dl, cov, P = response(lb(b), n, w); 
            if P < 1e-6 or cov < 1e-9: continue                    # below this the subtraction is rounding
            cnt += 1; q = abs(dl)*w/math.sqrt(math.expm1(P/2)*cov*w*w); worst = max(worst, q); bad4 += abs(dl) > math.sqrt(math.expm1(P/4)*cov)*(1+1e-9)
say('B', worst <= 1+1e-7, f'Theorem 2, rows of w plaquettes, {cnt} boxes, extremal f: largest ratio 1 + {worst-1:.1e}')
say('B', bad4 == 0, f'e^(P/4) in place of e^(P/2): {bad4} violations', plant=True)
# exact blocking: K thin-line steps of factor 2: beta_d -> beta_d^(4^K); block density is a product of ONE local weight on both boxes
mx1 = mx3 = 0; n1 = 0; gap_ok = True; ident = 0
for b in (30, 60, 120, 400):
    for K in (1, 2, 3, 4):
        l = lb(b)*4**K; W = weight(l); 
        if W.min() <= 1e-12: continue
        L = np.log(W)
        def fit(b0): x = L+b0*(1-np.cos(th)); return (x.max()-x.min())/2
        r = minimize_scalar(fit, bounds=(0, 60), method='bounded')
        for fac, T in itertools.product((1., .97, .9, .8, .6, .3, .1), (1, 2, 4, 6)):          # reference couplings below the best one: P > P_H
            b0 = fac*r.x+1e-6; eps = fit(b0)
            P, PH = P2(l, T, 2*T), P2(lb(b0), T, 2*T); a = 4*T*T*eps; n1 += 1
            say_ = P <= PH+2*a+1e-10; mx1 = max(mx1, (P-PH)/(2*a+1e-300)); allok &= say_
            Pf = P2(lb(b), 2**K*T, 2**(K+1)*T); ident = max(ident, abs(Pf-P))
            if T >= 4: mx3 = max(mx3, (P-PH)/(a*math.sqrt(math.expm1(P/2))+a*a/2))
            if Pf <= 1/46: LL = 2**K*T; gap_ok &= (lb(b)[1]-lb(b)[0])*2*LL <= -.0109/LL
say('B', ident < 1e-9, f'P(block, T) = P(fine, 2^K T): largest difference {ident:.1e}')
say('B', mx1 <= 1 and mx3 <= 1, f'Theorems 1 and 3 with the exact block density, H = Wilson at couplings at and below the best b_0: {n1} cases, largest (P-P_H)/bound {mx1:.3f} and {mx3:.3f}')
# adversarial local term e = eps x (extremal f) on every plaquette of both boxes, exact weight times e^(+e) as the model; n = T, w = 2T, slab T/2 >= 1
mxa = 0; noL = 0
for T in (2, 4, 6):
    l = lb(brentq(lambda b: P2(lb(b), T, 2*T)-1/46, .05, 3000)); W = weight(l); p1, p2 = probs(l, 2*T*T)[:40], probs(l, 4*T*T)[:40]; chi_d = np.sin(np.outer(D[:40], th))/np.sin(th)
    f = np.sign(((p2-p1)/D[:40]*np.exp(np.minimum(l[0]-l[:40], 60))*(p1 > 1e-14)) @ chi_d)
    for eps in 10.**np.arange(-6, -.9, .5):
        lm = np.log(np.maximum((chi_d*meas) @ (W*np.exp(eps*f))/D[:40], 1e-300)); a = 4*T*T*eps; dP = P2(l, T, 2*T)-P2(lm, T, 2*T)
        mxa = max(mxa, dP/(a*math.sqrt(math.expm1(1/92))+a*a/2)); noL += dP > a*a/2+1e-12
say('B', mxa <= 1, f'Theorem 3 inequality with adversarial e at P = 1/46, T = 2, 4, 6: largest ratio {mxa:.3f}')
say('B', noL == 0, f'the first-order term of Theorem 3 can be dropped: {noL} violations', plant=True)
e = 1e-3; l = lb(11.); v1 = P2(l, 4, 8); shifted = 2*(np.log(np.exp(32*l).sum())+32*e)-(np.log(np.exp(64*l).sum())-64*e)
say('B', shifted <= v1+64*e+1e-12, 'Theorem 1 with half the loss (16 T^4 eps in 4D) if the errors on the two boxes may differ', plant=True)
say('B', gap_ok, 'every passing fine box has x_2/x_1 <= e^(-0.0109/L) (sides L x 2L)')
Pf = P2(lb(30.), 4, 8); PH0 = 0.                                 # local kernel: V independent Haar. Block law = Wilson at b_0 = 0 on every box
say('B', abs(Pf-PH0) < 1e-3, f'"block law exactly Wilson at b_0 (=0), local normalised kernel => P = P_H": P_fine = {Pf:.3f}, P_H = 0', plant=True)
c1 = np.log(np.exp(32*lb(30.)).sum()); c2 = np.log(np.exp(64*lb(30.)).sum())
say('B', abs((2*c1-c2)-(Pf-PH0)) < 1e-9, f'identity: with equal laws, 2 c_1 - c_2 = P_fine - P_H ({2*c1-c2:.4f}); so "one v" is then the same as P_fine = P_H')
print('      response per plaquette against P/V (V = w = 2n, |f| <= 1): ratio = |delta| V/P')
for b in (1., 2.6, 6.): print(f'        fixed b = {b}: ' + '  '.join(f'n={n}: {abs(x[0])*2*n/x[2]:.2f}' for n in (2, 3, 4, 6, 8) for x in (response(lb(b), n, 2*n),) if x[2] > 1e-9))
r0 = [abs(x[0])*2*n/x[2] for n in (2, 3) for x in (response(lb(1.), n, 2*n),)]
say('B', r0[1] < 1.2*r0[0], '|delta| <= const P/V with one constant for all boxes at one fixed b', plant=True)
row = []
for T in (2, 4, 8, 16):
    b0 = brentq(lambda b: P2(lb(b), T, 2*T)-1/46, .05, 3000); x = response(lb(b0), T, 2*T, 40); row.append((T, b0, abs(x[0])*2*T/x[2], 2*T*x[1]))
print('        at P = 1/46: ' + '  '.join(f'T={T} b={b0:.1f}: ratio {r:.2f}, C/(V eps^2)={c:.4f}' for T, b0, r, c in row))

print('== C. 3D Z_2 gauge theory, slices 2 x 2 (256 states) and 3 x 1 (64 states), time links kept, short side n = 2, arbitrary F of all links of a slab')
def slice_kernel(Lx, Ly):
    ns, nl = Lx*Ly, 2*Lx*Ly
    S = np.array(list(itertools.product((1, -1), repeat=nl))).reshape(-1, 2, Lx, Ly); plaq = np.zeros(len(S))            # link(dir, x, y)
    for x in range(Lx):
        for y in range(Ly): plaq += 1-S[:, 0, x, y]*S[:, 1, (x+1)%Lx, y]*S[:, 0, x, (y+1)%Ly]*S[:, 1, x, y]
    Gs = np.array(list(itertools.product((1, -1), repeat=ns))).reshape(-1, Lx, Ly)
    gg = np.stack([Gs*np.roll(Gs, -1, 1), Gs*np.roll(Gs, -1, 2)], 1).reshape(len(Gs), nl); X = S.reshape(-1, nl)
    def kern(bs, bt): return np.exp(-bs*plaq/2)[:, None, None]*np.exp(bt*(np.einsum('xl,gl,yl->xgy', X, gg, X)-nl))*np.exp(-bs*plaq/2)[None, None, :]/len(Gs)
    return X, Gs.reshape(len(Gs), -1), gg, kern
wr = 0; bad = 0; badc = 0; badh = 0; neg = None; N = 0; Ps = []
for (Lx, Ly), bs, bt in (((2, 2), .2, .2), ((2, 2), .5, .5), ((2, 2), .8, .8), ((2, 2), 1.2, 1.2), ((2, 2), .3, 1.5), ((3, 1), .5, .5), ((3, 1), .5, -.5), ((3, 1), .2, -1.)):
    X, Gs, gg, kern = slice_kernel(Lx, Ly); k = kern(bs, bt); nx, ngg = k.shape[0], k.shape[1]; K = k.sum(1); ev = np.linalg.eigvalsh(K); K3 = K@K@K; Z1 = np.trace(K@K); Z2 = np.trace(K@K3); P = 2*math.log(Z1)-math.log(Z2); Ps.append(P)
    if bt == -1.: neg = ev[0]/ev[-1]
    M = K/Z1-K3/Z2
    for mode in range(6):
        if mode == 0: F = np.sign(M)[:, None, :]*np.ones((1, ngg, 1))
        elif mode == 1: F = (M/K)[:, None, :]*np.ones((1, ngg, 1))
        elif mode == 2: F = rng.uniform(-1, 1, (nx, ngg, nx))
        elif mode == 3: F = np.einsum('x,g,y->xgy', X[:, 0], gg[:, 0], X[:, 0])        # one temporal plaquette
        elif mode == 4: F = np.einsum('x,g->xg', X[:, 1], Gs[:, 0])[:, :, None]*np.ones((1, 1, nx))   # not gauge invariant
        else: F = (M/K)[:, None, :]*(1+.3*rng.standard_normal((nx, ngg, nx)))
        F = F/abs(F).max(); Fh = (F*k).sum(1); E1 = (Fh*K).sum()/Z1; E2 = (Fh*K3).sum()/Z2; cov = (Fh*Fh).sum()/Z1-E1**2; N += 1
        dl = abs(E1-E2); rhs = math.sqrt(math.expm1(P/2)*max(cov, 0)); 
        if rhs > 1e-9: wr = max(wr, dl/rhs)
        else: bad += dl > 1e-9
        bad4 = dl > math.sqrt(math.expm1(P/4)*max(cov, 0))+1e-12; badc += bad4; badh += dl > .5*rhs+1e-12
        if mode == 1: covi = ((1j*Fh)*(1j*Fh)).sum().real/Z1-((1j*E1)**2).real; allc = covi < 0 and dl > 0
say('C', wr <= 1+1e-7 and bad == 0, f'Theorem 2, {N} cases, P from {min(Ps):.2e} to {max(Ps):.2f}: largest ratio {wr:.6f}')
say('C', badc == 0, f'e^(P/4) in place of e^(P/2): {badc} violations', plant=True)
say('C', neg > -1e-12, f'positivity of the transfer operator is needed for even n: smallest/largest eigenvalue {neg:.2f} at time coupling -1, theorem still holds', plant=True)
say('C', not allc, 'complex F with a reflection that does not conjugate: right side negative, left side positive', plant=True)

print('== D. fine time extent of block links, nested midpoints, any place of the time direction in the order')
okk = True; big = 0
for pos in range(4):
    a, c, h = 0, 1, 1
    for K in range(1, 11):
        for s in range(4):
            if s == pos: a, c, h = max(c, h+a), h+c, 2*h
            else: c = max(c, h+a)
        okk &= a < h and c < 2*h; big = max(big, c/h)
say('D', okk, f'spatial block link < 1 block time, time link < 2 block times, 10 steps, 4 orders (largest {big:.3f})')
say('D', big < 1.5, 'time link < 1.5 block times', plant=True)

print('== E. meeting table, own evaluation (EVIDENCE sizes up to 2.837, then d log T/db = 1/(c1 + c2/b))')
c1 = 11/(3*math.pi**2); c2 = 32*(4*34/3)/(16*math.pi**2)**2
ev = [(1.28, 2), (1.904, 3), (2.084, 4), (2.182, 5), (2.257, 6), (2.371, 8), (2.448, 10), (2.506, 12), (2.597, 16), (2.668, 20), (2.729, 24), (2.837, 32)]
lnT = lambda b: math.log(32)+quad(lambda x: 1/(c1+c2/x), 2.837, b)[0]
def Tst(b):
    if b <= 2.837: return next(T for x, T in ev if x >= b-1e-9)
    return math.exp(lnT(b))
G = lambda b, t: chi2.sf(b*t*t/.156, 3)
z = lambda x: 2*ive(1, x)/x
print('   b0      T*      links   eps1     eps3   ThmA(1)  Gauss(1) | angle with expected number 0.002 and 1 in the 48T^4 plaquettes; expected number above 1.6 | steps 665, 6400')
for b in (1., 1.28, 1.9, 2.08, 2.25, 2.44, 2.83, 4, 6, 10, 12, 20):
    T = Tst(b); N = 48.*T**4; q = [math.sqrt(chi2.isf(m/N, 3)*.156/b) for m in (.002, 1.)]
    A = min(1., minimize_scalar(lambda v: math.exp(-v*(1-math.cos(1)))*z(b-v)/z(b), bounds=(0, b-1e-9), method='bounded').fun)
    print(f'  {b:5.2f} {T:9.3g} {64*T**4:8.1e} {1/92/32/T**4:8.1e} {.0757/16/T**4:8.1e} {A:8.1e} {G(b,1):8.1e} |  {q[0]:.2f}  {q[1]:.2f}  {N*G(b,1.6):8.1e} | {(665-b)/.2575:6.0f} {(6400-b)/.2575:6.0f}')
l2 = lambda x, y: math.log2(x/y)
print(f'  doublings: 12 -> 2.25: {l2(Tst(12), 6):.1f}, 12 -> 1.28: {l2(Tst(12), 2):.1f}, 12 -> 8: {l2(Tst(12), Tst(8)):.1f}; other starts to 2.25: ' + ', '.join(f'{b}: {(lnT(b)-math.log(6))/math.log(2):.0f}' for b in (4, 6, 8, 14, 20, 25, 50, 147, 665)))
print(f'  8 and 10 doublings above T = 4: b = {brentq(lambda b: Tst(b)-1024, 2.9, 9):.2f}, {brentq(lambda b: Tst(b)-4096, 2.9, 9):.2f}; above T = 6: {brentq(lambda b: Tst(b)-1536, 2.9, 9):.2f}, {brentq(lambda b: Tst(b)-6144, 2.9, 9):.2f}')
w = lambda t, B: np.sin(t)**2*np.exp(B*np.cos(t)); Be = brentq(lambda B: ive(2, B)/ive(1, B)-.53, .1, 9)
print(f'  Wilson plaquette with mean 0.53 (b about 2.08), one-plaquette law: share with angle >= 1.6 is {quad(w, 1.6, math.pi, args=(Be,))[0]/quad(w, 0, math.pi, args=(Be,))[0]:.2f}')

print('== F. wrapping terms: linear fixed-point action computed anew (16^4 momenta), hard and with noise kappa/b = 8')
n = 16; p = 2*math.pi*np.fft.fftfreq(n); lt = np.linspace(math.log(1e-9), math.log(400), 700); tt = np.exp(lt); wt = tt*(lt[1]-lt[0]); wt[[0, -1]] /= 2
al = np.arange(-400, 401); Q = p[:, None]+2*math.pi*al; s2 = np.sinc(Q/2/math.pi)**2
E = np.exp(-tt[:, None, None]*Q[None]**2); f2 = (E*s2).sum(2); f4 = (E*s2*s2).sum(2)          # (t, P)
Cc = np.zeros((4, n, n, n, n))
base = np.einsum('t,ta,tb,tc,td->abcd', wt, f4, f2, f2, f2, optimize=True)                      # direction m on the first axis
for m in range(4): Cc[m] = np.moveaxis(base, 0, m)
Dn = sum(R**-3.*((2*R*R+1)/(3*R)+2*np.cos(p)*(R*R-1)/(6*R)) for R in 2.**np.arange(0, 30))
mesh = np.meshgrid(p, p, p, p, indexing='ij'); ph = np.stack([np.exp(1j*x)-1 for x in mesh]); ph2 = (abs(ph)**2).sum(0); ph2[0, 0, 0, 0] = 1
idx = np.minimum(np.arange(n), n-np.arange(n)); rmax = np.maximum.reduce(np.meshgrid(idx, idx, idx, idx, indexing='ij'))
for name, noise in (('hard', 0.), ('kappa/b=8', 1/8)):
    C = Cc.copy()
    for m in range(4): sh = [1]*4; sh[m] = n; C[m] += noise*Dn.reshape(sh)
    C[:, 0, 0, 0, 0] = 1; I = 1/C; Ip = I*ph; den = (np.conj(ph)*Ip).sum(0); den[0, 0, 0, 0] = 1
    M = -np.einsum('m...,n...->mn...', Ip, np.conj(Ip))/den
    for m in range(4): M[m, m] += I[m]
    M[:, :, 0, 0, 0, 0] = 0
    y = np.fft.ifftn(M, axes=(2, 3, 4, 5)); nor = np.sqrt((abs(y)**2).sum((0, 1))); sh = [nor[rmax == r].sum() for r in range(7)]
    rate = math.log(sh[2]/sh[5])/3; pref = sh[4]*math.exp(rate*4)
    ex = []; typ = []; MM = M.reshape(4, 4, -1).transpose(2, 0, 1); Cinv = np.linalg.pinv(MM, rcond=1e-9, hermitian=True)
    for T in (4, 5, 6, 7):                                       # largest relative weight of the terms with |y|_max >= T on a transverse plane wave
        Mw = np.fft.fftn(np.where(rmax >= T, y, 0), axes=(2, 3, 4, 5)).reshape(4, 4, -1).transpose(2, 0, 1); H = (Mw+np.conj(Mw.transpose(0, 2, 1)))/2
        h = ph.reshape(4, -1).T/np.sqrt(ph2.reshape(-1, 1)); Pr = np.eye(4)-np.einsum('xm,xn->xmn', h, np.conj(h))
        ei = np.linalg.eigvalsh(Pr@H@Pr); ex.append((abs(ei).max(1)/ph2.ravel())[1:].max())
        HC = H@Cinv; q1 = np.einsum('xii->x', HC).real[1:].mean(); q2 = np.einsum('xij,xji->x', HC, HC).real[1:].mean(); typ.append((1.5*16*T**4*q1, math.sqrt(1.5*16*T**4*q2)))
    print(f'  {name:10s} shell sums r=0..6: ' + ' '.join(f'{x:.1e}' for x in sh) + f'  rate {rate:.2f}, so shell(r) = {pref:.0f} e^(-{rate:.2f} r)')
    print('      document 32T^4 e^(-mu T), T=4,5,6,7: ' + ' '.join(f'{32*T**4*math.exp(-rate*T):.1e}' for T in (4, 5, 6, 7)) + '  | with the shell sums: ' + ' '.join(f'{32*T**4*(sh[T] if T < 7 else pref*math.exp(-rate*7)):.1e}' for T in (4, 5, 6, 7)) +
          '\n      |W_2| reached by one plane wave with block plaquettes <= 1 at b_0 = 2.2: ' + ' '.join(f'{16*T**4*2.2/4*x:.1e}' for T, x in zip((4, 5, 6, 7), ex)) + '   (total margin 1.1e-2)'
          '\n      typical W_2 under the Gaussian block law (three colours, any b_0), mean +- sd: ' + ', '.join(f'{x:.1e} +- {y:.1e}' for x, y in typ))
print(f'RESULT {"OK" if allok else "FAILED"}   {time.time()-t0:.0f} s')
