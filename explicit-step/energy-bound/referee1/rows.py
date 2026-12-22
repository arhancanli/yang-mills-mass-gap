# Referee program 3 for ENERGY.md: certified rows with the referee's own matrix M and own parameters (ball arithmetic), the count in the
# corollary on stage-2 cells, Theorem U, the 2D law, and the remark on inequality (D).
import itertools, math, sys, os, time; sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from matrix_m import Cell, PLANES, plaqs
from flint import arb, fmpq as Q, ctx
ctx.prec = 100; OK = True; t0 = time.time()
def say(name, cond, info='', planted=False):
    global OK
    good = (not cond) if planted else bool(cond); OK &= good
    print(('PASS ' if good else 'FAIL ')+('[planted, refused] ' if planted else '')+name+'  '+info, flush=True)
A = arb; f = lambda x, n=4: A(x).str(n, radius=False)
def lz(x): x = A(x); return (2*(-x).exp()*x.bessel_i(A(1))/x).log()
def tail(b, s0, n=1):                                               # min over the tilt of e^{-nu s0} [zeta(b-nu)/zeta(b)]^n, tilt from the Gamma law
    nu = Q(round(1000*(b-1.5*n/float(s0))), 1000); assert 0 < nu < b; return (-A(nu)*s0+n*(lz(A(b)-nu)-lz(b))).exp()
print('1. Corollary for the stage-2 cells: how many plaquettes does G_c contain?')
N = 4; pts = list(itertools.product(range(N), repeat=4)); cnt4 = cnt3 = 0; seen = {}
par = lambda x: sum(v % 2 for v in x)                               # number of odd coordinates: 4 = centre of a 4-cell, 3 = centre of a 3-cell
move = lambda x, q, r=1: tuple((v+(r if i == q else 0)) % N for i, v in enumerate(x))
for x in pts:
    for q, r in itertools.combinations(range(4), 2):
        cs = [x, move(x,q), move(x,r), move(move(x,q),r)]; top = max(map(par, cs)); seen.setdefault(top, 0); seen[top] += 1
cells = N**4//16; w = seen[4]/cells+.5*8*(seen[3]/(4*cells))
print('   plaquettes per 4-cell by largest corner: %s; weight of G_c = 24 x 1 + 96 x 1/2 = %g' % ({k: v/cells for k, v in sorted(seen.items())}, w))
say('the exponent of zeta(b-nu)/zeta(b) that Theorem A gives is 48 (as printed)', w == 48, 'it is %g' % w, planted=True)
for h, old in ((Q(22,100),475), (Q(1,2),209), (Q(1),105)):
    print('     h = %s, printed b = %d: b h = %.1f < 1.5 x 72 = 108, so with exponent 72 the bound is 1 (empty)' % (f(A(h),3), old, old*float(h)))
    lo, hi = int(110/float(h)), int(300/float(h))
    while hi-lo > 1: mid = (lo+hi)//2; lo, hi = (lo, mid) if tail(mid, A(h), 72) < Q(4,1000) else (mid, hi)
    say('h = %s with exponent 72, b = %d' % (f(A(h),3), hi), tail(hi, A(h), 72) < Q(4,1000), 'eps = '+f(tail(hi, A(h), 72))); say('   b = %d' % (hi-1), tail(hi-1, A(h), 72) < Q(4,1000), planted=True)
print('2. Step 0')
for th, b in ((Q(6,100),6980),(Q(12,100),1745),(Q(1,100),251000),(Q(3,100),27900),(Q(1,4),404)):
    e = tail(b, 1-A(th).cos()); say('one plaquette, angle >= %s, b = %d: <= 4e-4 (25 of them < 0.01)' % (f(A(th),3), b), e < Q(4,10000), f(e))
say('angle >= 0.06, b = 6700', tail(6700, 1-A(Q(6,100)).cos()) < Q(4,10000), planted=True)
print('3. Theorem C with the referee\'s M')
def groups_row(G, th, b, d, kap, lam):
    bb, ka, la, D = A(b), A(Q(round(1000*kap),1000)), A(Q(round(1000*lam),1000)), A(d); c = lambda x: 1-4*x.bessel_i(A(2))/(x*x.bessel_i(A(1)))
    root = (1-D**2/4).sqrt(); c0 = c(2*ka); rho = c(2*ka*root)/c0; loss = (2*(1-rho)+(1-rho**2))*D        # sum_g w_g = 4, four members, paths of length 0,1,1,2
    nu = {p: 2*la*A(v)*(1+Q(1,10**9)) for p, v in G['mu'].items()}
    for t in G['tree']: nu[t] = nu.get(t, A(0))+ka/(1+root)                                                # -log G <= kappa s/(1 + sqrt(1 - d^2/4))
    S = (1+2/c0**2+1/c0**4)/16; L = -la*(A(th).sin()-loss)
    for g in G['groups'].values():
        ws = list(g.values()); assert len(ws) == 4 and max(ws)-min(ws) < 1e-12
        w_, nm = 4*A(ws[0]), max((nu.get(p,A(0)) for p in g), key=lambda z: float(z.mid())); s = S/(bb-nm); u = float((la*w_).mid()); s_ = float(s.mid())
        B = (-u*u*s_+math.sqrt((u*u*s_)**2+12*s_*u*u))/(6*s_); B = A(Q(round(B*10**6), 10**6)); L += (la*w_)**2/(2*B)-Q(3,2)*(1-B*s).log()
    for v in nu.values(): L += lz(bb-v)-lz(bb)
    return L.exp()
def abs_row(G, th, b, d, lam):
    st = 2*(A(d)/2).asin()/A(d); la = A(Q(round(1000*lam),1000)); L = -la*A(th)
    for a in G['abs'].values():
        u = la*A(a)*(1+Q(1,10**9))*st; u_ = float(u.mid()); s_ = 1/b; B = (-u_*u_*s_+math.sqrt((u_*u_*s_)**2+12*s_*u_*u_))/(6*s_); B = A(Q(round(B*10**6),10**6)); L += u**2/(2*B)+lz(b-B)-lz(b)
    return L.exp()
def row(th, b, dc):
    worst = (A(0),'')
    for pl in PLANES:
        d = Q(round(dc/b**.5*10**6), 10**6); C = Cell(pl, float(d)); G = C.final(); mu = {}
        for (p,q), c in G['M'].items(): mu[p] = mu.get(p,0.)+c
        G['mu'] = mu; assert float(sum(G['abs'].values()))*float(d)*1.01 < 1.5; q2 = 148*tail(b, A(d)**2/2); best = (A(9),'')
        ctx.prec = 53
        cand = []
        for x in (.45,.55,.65,.75,.85): cand.append((float(abs_row(G,th,b,d,x*b*float(th))), 'absolute', (x*b*float(th),)))
        for k in (.02,.035,.05,.08):
            for x in (.45,.6,.75,.9,1.05,1.2,1.4):
                try: cand.append((float(groups_row(G,th,b,d,k*b,x*b*float(th))), 'groups', (k*b,x*b*float(th))))
                except (AssertionError, ValueError): pass
        v, kind, par_ = min(t for t in cand if t[0] == t[0])
        if kind == 'groups':                                        # refine the two parameters
            st = .15
            while st > .01:
                for a_, c_ in ((1+st,1),(1/(1+st),1),(1,1+st/3),(1,1/(1+st/3))):
                    try: v2 = float(groups_row(G,th,b,d,par_[0]*a_,par_[1]*c_))
                    except (AssertionError, ValueError): continue
                    if v2 < v: v, par_ = v2, (par_[0]*a_,par_[1]*c_); break
                else: st /= 2
        ctx.prec = 100; e = (groups_row if kind == 'groups' else abs_row)(G,th,b,d,*par_)+q2
        if not (e < worst[0]): worst = (e, '%s, plane %s' % (kind, pl))
    return worst
for th, b, dc, goal in ((Q(1,100),390000,6.3,None),(Q(3,100),54500,6.3,None),(Q(6,100),17700,6.3,None),(Q(12,100),6400,6.3,None),(Q(1,4),2400,6.3,None),(Q(6,100),80000,16.,1),(Q(12,100),29000,16.,1),(Q(1,4),9500,16.,1)):
    e, s = row(th, b, dc); g = Q(4,10000) if goal is None else Q(1,10**48)
    say('angle >= %s, b = %d: worst q <= %s' % (f(A(th),3), b, '4e-4' if goal is None else '1e-48 = 0.01^24'), e < g, 'q = %s (%s)' % (f(e), s))
e, s = row(Q(6,100), 14000, 6.3); say('angle >= 0.06, b = 14000', e < Q(4,10000), 'q = %s' % f(e), planted=True)
print('4. U(1): weights of the nested midpoints, linear recursion')
def weights(j, stop):                                               # number of direction-steps done = stop <= 4 j, plane (0,1): one-dimensional factors
    one = {0: 1.}; F = [dict(one) for _ in range(4)]; ext = [1]*4
    for t in range(stop):
        D = t % 4; L = ext[D]; o = {}
        for s_, c in (((0,.5),(1,1.),(2,.5)) if D < 2 else ((0,.5),(1,.5))):
            for k, v in F[D].items(): o[k+s_*L] = o.get(k+s_*L,0)+c*v
        F[D] = o; ext[D] *= 2
    return math.prod(sum(v*v for v in g.values()) for g in F), ext
good = True; big = 0
for j in range(1, 7):
    s2, ext = weights(j, 4*j); L = 2**j; good &= abs(s2-((2*L*L+1)/(3*L*L))**2) < 1e-12
    big = max(big, max(weights(j, t)[0] for t in range(4*j+1)))
    n = sum(math.prod((2*L if i < 2 else L)//(2**(t//4+(1 if i < t % 4 else 0))) for i in range(4))*6 for t in range(4*j)); good &= n <= 48*16**j
say('sigma_j^2 = ((2L^2+1)/(3L^2))^2 for j = 1..6, at most 48 x 16^j plaquettes, all sum w^2 <= 4', good and big <= 4, 'largest sum w^2 on the way (plane 01) %.3f' % big)
u1 = lambda b, th, j: 2*(-A(b)*A(th)**2/(2*(A(2*4**j+1)/(3*4**j))**2)).exp()+96*A(16)**j*(-A(b)*arb.pi()**2/72).exp()
say('b = 2300, th = 0.06, j = 2..100: <= 4e-4', all(u1(2300,Q(6,100),j) < Q(4,10000) for j in range(2,101))); say('16^(b/41) e^(-pi^2 b/72) <= e^(-0.069 b)', A(16).log()/41-arb.pi()**2/72 < -Q(69,1000))
say('j = 1 in the same example', u1(2300,Q(6,100),1) < Q(4,10000), 'q = '+f(u1(2300,Q(6,100),1)), planted=True)
print('5. 2D SU(2): 4^j-fold convolution against the Haar value 1 - th/pi + sin(2 th)/(2 pi)')
for b in (40, 400):
    out = []
    for j in range(0, 8):
        th = .25; s = 1-th/math.pi+math.sin(2*th)/(2*math.pi)       # P(angle >= th) = sum_r r c_r^n (2/pi) int_th^pi sin(r t) sin t dt
        for r in range(2, 200):
            cr = float((A(b).bessel_i(A(r))/A(b).bessel_i(A(1)))**(4**j)); I = ((math.sin((r-1)*math.pi)-math.sin((r-1)*th))/(r-1)-(math.sin((r+1)*math.pi)-math.sin((r+1)*th))/(r+1))/2
            s += r*cr*2/math.pi*I
        out.append('%.3f' % s)
    print('   b = %d, th = 0.25, j = 0..7: %s; Haar %.3f; b/4^j = 1 at j = %.1f' % (b, ' '.join(out), 1-th/math.pi+math.sin(2*th)/(2*math.pi), math.log(b,4)))
print('6. Inequality (D): a law concentrated at V = -1 (angle pi) has Vec V = 0, so E exp(h . Vec V) = 1 for every h: (D) holds with C = 1 and P(angle >= th) = 1.')
print('time %.0f s' % (time.time()-t0)); print('RESULT', 'OK' if OK else 'FAIL')
