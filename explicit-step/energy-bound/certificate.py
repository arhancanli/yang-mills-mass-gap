# Certificate for ENERGY.md.  Part 1: numbers of Theorem A.  Part 2: Theorem C, one complete block step (block side 2, nested
# midpoints, 4D SU(2)): the matrix M of the exact inequality is computed by the recursion of section 4, the probability in ball arithmetic.
import sys, itertools, numpy as np
from flint import arb, fmpq as Q, ctx
ctx.prec = 120
OK = True
def need(name, cond, info='', planted=False):
    global OK
    good = (not cond) if planted else bool(cond)
    OK &= good
    print(('PASS ' if good else 'FAIL ') + ('[planted, refused] ' if planted and good else '') + name + '  ' + info, flush=True)
f = lambda x, n=5: arb(x).str(n, radius=False)
A = arb
lz = lambda x: (2*(-A(x)).exp()*A(x).bessel_i(arb(1))/A(x)).log()            # log zeta(x), zeta(x) = int e^{-x(1-Re q)} dq

# ---------- Part 1
def eps_plain(b, s0, lam, n=1):                      # [e^{-lam s0} (zeta(b-lam)/zeta(b))^n]
    return (-A(lam)*A(s0) + n*(lz(A(b)-A(lam))-lz(b))).exp()
def best_lam(b, s0, n):                              # near-optimal tilt, floating point, then used as an exact number
    x = float(b)*float(s0.mid() if isinstance(s0, arb) else s0); return Q(int(1000*float(b)*(1-1.5*n/x)), 1000)
print('1. Theorem A: P(all of Y irregular) <= eps^|Y|, any set Y, any torus')
for r, b, old in ((Q(3,100), 6980, 9100), (Q(6,100), 1745, 2290)):
    s0 = 1-(A(2*r)).cos(); e = eps_plain(b, s0, best_lam(b, s0, 1))
    need('  r = %s, b = %d (KERNEL: %d): 25 eps < 0.01' % (f(r,3), b, old), 25*e < Q(1,100), '25 eps = ' + f(25*e))
for th, b in ((Q(1,100),251000),(Q(3,100),27900),(Q(1,4),404)):
    s0 = 1-A(th).cos(); e = eps_plain(b, s0, best_lam(b, s0, 1)); need('  one plaquette, angle >= %s, b = %d: eps <= 4e-4' % (f(th,3), b), e < Q(4,10000), 'eps = ' + f(e))
s0 = 1-(A(Q(6,100))).cos(); need('  r = 0.03, b = 6000', 25*eps_plain(6000, s0, best_lam(6000, s0, 1)) < Q(1,100), planted=True)
for h, b, old in ((Q(22,100), 475, 889), (Q(1,2), 209, 391), (Q(1), 105, 196)):
    e = eps_plain(b, h, best_lam(b, A(h), 48), 48)
    need('  stage-2 cells, h = %s, b = %d (STAGE2: %d): eps < 0.004' % (f(h,3), b, old), e < Q(4,1000), 'eps = ' + f(e))
need('  stage-2 cells, h = 0.22, b = 420', eps_plain(420, Q(22,100), best_lam(420, A(Q(22,100)), 48), 48) < Q(4,1000), planted=True)

# ---------- Part 2: one complete step (block side 2, nested midpoints).  Exact inequality
#   |Vec V_c| <= sum_g w_g |Psi_g| + c^T M c,   c_p = 2 sin(angle_p/2) = sqrt(2 s_p),  M >= 0 on the plaquettes of the cell,
# valid when every fine plaquette of the cell has c_p <= d.  g = (time step, position along m): 9 groups of 4 parallel plaquettes.
UP = 1+1e-9
def expansion(e, m, n, k, d, comb):
    size = [4 if i in (e,m) else 2 for i in range(4)]
    box = [x for x in itertools.product(*map(range, size))]
    st = lambda x, q, r=1: tuple(x[i]+(r if i==q else 0) for i in range(4))
    inside = lambda x: all(x[i] < size[i] for i in range(4))
    idx = {}
    for x in box:
        for q in range(4):
            for r in range(q+1,4):
                if inside(st(st(x,q),r)): idx[(x,q,r)] = len(idx)
    NP = len(idx); pid = lambda x, q, r: idx[(x,min(q,r),max(q,r))]
    unit = np.eye(NP); O = np.outer
    path = {(x,q): [(x,q)] for x in box for q in range(4) if inside(st(x,q))}   # representative fine path of a link
    dev = {L: np.zeros(NP) for L in path}                                       # angle(link, path) <= dev . angles
    Ang = {(x,q,r): unit[j] for (x,q,r), j in idx.items()}                      # angle of a block plaquette <= Ang . angles
    A = lambda x, q, r: Ang[(x,min(q,r),max(q,r))]
    pl = (min(e,m), max(e,m))
    terms = {x: [(idx[(x,)+pl], 1.0, [], (0,0,0,0))] for (x,q,r) in idx if (q,r) == pl}     # Vec h(x) = sum w Ad(path) X_p + rest
    rest = {x: np.zeros((NP,NP)) for x in terms}
    for D in range(4):
        P2, D2, A2, T2, R2 = {}, {}, {}, {}, {}
        for (x,q) in path:
            if x[D] % 2: continue
            if q == D:
                y = st(x,D)
                if (y,q) in path: P2[(x,q)] = path[(x,q)]+path[(y,q)]; D2[(x,q)] = dev[(x,q)]+dev[(y,q)]
            elif (x,min(q,D),max(q,D)) in Ang: P2[(x,q)] = path[(x,q)]; D2[(x,q)] = dev[(x,q)]+.5*A(x,q,D)
        for (x,q,r) in Ang:
            if x[D] % 2: continue
            y = st(x,D)
            if D in (q,r):                                                     # three plaquettes in a row
                z = st(y,D); f = r if q == D else q
                if (y,q,r) not in Ang or (z,q,r) not in Ang: continue
                A1, A_2, A3 = A(x,q,r), A(y,q,r), A(z,q,r); A2[(x,q,r)] = A_2+.5*A1+.5*A3
                if (q,r) == pl:
                    pb = float(max(A1.sum(),A_2.sum(),A3.sum()))*d*1.01; assert pb < 1
                    w2, w3 = np.zeros(NP), np.zeros(NP)
                    for p,w,g,_ in terms[y]: w2[p] += w
                    for p,w,g,_ in terms[z]: w3[p] += w
                    late = any(j > D for j in (n,k))                           # a later average over copies needs explicit frames
                    dT, dU = (dev[(x,D)], dev[(y,D)]) if late else (0*w2, 0*w2)   # otherwise the frame is common to the whole group
                    R2[x] = rest[y]+.5*rest[x]+.5*rest[z]+(1+pb)*(.5*O(A3,A_2)+.25*O(A1,A3)+.5*O(A_2,A1))+pb/15*(O(A1,A1)+O(A3,A3)) \
                            + 2*O(dT,w2)+O(dT+dU,w3)
                    a1, a2 = (path[(x,D)], path[(y,D)]) if late else ([], [])
                    T2[x] = [(p,w/2,g,r0) for p,w,g,r0 in terms[x]]+[(p,w,a1+g,r0 if late else st(r0,D)) for p,w,g,r0 in terms[y]] \
                            +[(p,w/2,a1+a2+g,r0 if late else st(r0,D,2)) for p,w,g,r0 in terms[z]]
            else:                                                              # two copies, distance one in direction D
                need_ = [(x,q),(st(x,q,2 if q < D else 1),r),(x,r),(st(x,r,2 if r < D else 1),q)]
                if (y,q,r) not in Ang or any((v,min(f,D),max(f,D)) not in Ang for v,f in need_): continue
                Ap, Am = A(x,q,r), A(y,q,r); pq, prq, pr, pqr = [A(v,f,D) for v,f in need_]
                pb = float(max(v.sum() for v in (pq,prq,pr,pqr)))*d*1.01; assert pb < 1
                pv = 1.1*max(pb, float((Ap+Am).sum())/2*d*1.01); assert pv < 1.2
                A2[(x,q,r)] = (1+pv*pv/20)/np.cos(pb/2)**2*(.5*(Ap+Am)+pb/8*(pq+prq+pr+pqr))
                if (q,r) == pl:
                    wm = np.zeros(NP)
                    for p,w,g,_ in terms[y]: wm[p] += w
                    R2[x] = .5*(rest[x]+rest[y])+.25*O(Ap+Am, pr+pqr)+.25*(O(pq,prq)+O(pr,pqr))+pb/8*O(pq+prq, A2[(x,q,r)])+O(dev[(x,D)],wm)
                    T2[x] = [(p,w/2,g,r0) for p,w,g,r0 in terms[x]]+[(p,w/2,path[(x,D)]+g,r0) for p,w,g,r0 in terms[y]]
        path, dev, Ang, terms, rest = P2, D2, A2, T2, R2
    o = (0,0,0,0); M = rest[o].copy(); W = np.zeros(NP); inv = {j:x for x,j in idx.items()}
    ax = list(comb)+[n,k]
    def gauge(L, r0):                                                          # angle of a link in the comb gauge based at r0
        x, q = L; i = ax.index(q); v = np.zeros(NP); c = list(r0)
        for j in range(i+1): c[ax[j]] = x[ax[j]]
        for j in range(i+1,4):
            for s_ in range(r0[ax[j]], x[ax[j]]): c[ax[j]] = s_; v[pid(tuple(c),q,ax[j])] += 1
            c[ax[j]] = x[ax[j]]
        return v
    tree = set()
    seen = {}
    for p,w,g,r0 in terms[o]:
        x = inv[p][0]; assert seen.setdefault((x[e],x[m]), r0) == r0; W[p] += w; v = sum([gauge(L,r0) for L in g], np.zeros(NP)); b0 = st(st(o,e,x[e]),m,x[m])
        way = ([(b0,n)] if x[n] else [])+([(st(b0,n,x[n]),k)] if x[k] else [])
        for (y,q) in way: v = v+.5*unit[pid(y,q,e)]; tree.add(pid(y,q,e))
        M += 2*w*O(v, unit[p])
    M = (M+M.T)/2*(1+d*d/20)**2*UP
    groups = {}
    for p in range(NP):
        if W[p] > 0: x = inv[p][0]; groups.setdefault((x[e],x[m]), []).append((p, int(x[n]+x[k]), W[p]))
    for g in groups.values(): assert len(g) == 4 and len({w for _,_,w in g}) == 1
    return dict(M=M, W=W, Abs=Ang[(o,)+pl], groups=groups, tree=sorted(tree), NP=NP, idx=idx)
def bound(E_, th, b, d, kap, lam, scale=1.0, parts=False):
    """exp(-lam (sin th - cl)) prod_g e^((lam w_g)^2/2B_g) (1 - B_g S/(b-nu))^(-3/2) prod_p zeta(b-nu_p)/zeta(b), and 148 P(c_p > d)."""
    assert d <= .25 and float(E_['Abs'].sum())*d*1.01 < 1.5
    b, kap, lam = A(b), A(kap), A(lam); x = 2*kap; c0 = 1-4*x.bessel_i(arb(2))/(x*x.bessel_i(arb(1)))
    mu = E_['M'].sum(0)*scale; nu = [2*lam*A(float(v)) for v in mu]
    for t in E_['tree']: nu[t] += kap*Q(502,1000)
    cl = A(Q(104,100))*2*A(d)**2*Q(52,100)/(kap*c0)
    S_ = (1+2/c0**2+1/c0**4)/16; ln = -lam*(A(th).sin()-cl)
    for g in E_['groups'].values():
        w = A(4*g[0][2]); nm = max((nu[p] for p,_,_ in g), key=lambda z: float(z.mid()))
        bb = A(bet_opt(float((lam*w).mid()), float((S_/(b-nm)).mid())))         # coefficient of |Psi_g|^2/2
        ln += (lam*w)**2/(2*bb) - Q(3,2)*(1-bb*S_/(b-nm)).log()
    for v in nu: assert v < b/2; ln += lz(b-v)-lz(b)
    sd = A(d)**2/2; ed = E_['NP']*eps_plain(b, sd, Q(int(1000*float((b*(1-Q(3,2)/(b*sd))).mid())),1000))
    return (ln.exp(), ed) if not parts else (ln.exp(), ed, float(mu.sum()), float(mu.max()), f(c0))
def absolute(E_, th, b, d, lam):
    """the same with absolute values: angle V_c <= sum Abs_p angle_p, no cancellation"""
    b, lam = A(b), A(lam); ln = -lam*A(th)/A(1+d*d/20)
    for a in E_['Abs']:
        if a == 0: continue
        u = lam*A(float(a)*UP); B = A(round(bet_opt(float(u.mid()), 1/float(b.mid())), 6)); ln += u**2/(2*B)+lz(b-B)-lz(b)
    sd = A(d)**2/2
    return ln.exp(), E_['NP']*eps_plain(b, sd, Q(int(1000*float((b*(1-Q(3,2)/(b*sd))).mid())),1000))
def bet_opt(u, s):                                       # minimise u^2/(2B) - 1.5 log(1 - B s): u^2/(2B^2) = 1.5 s/(1-Bs)
    disc = (u*u*s)**2+12*s*u*u; B = (-(u*u*s)+disc**.5)/(6*s) if u > 0 else 0.0
    return round(B, 6)
def optimise(E_, th, b, d):
    from scipy.optimize import minimize
    def F(y):
        try: r = bound(E_, th, b, d, min(np.exp(y[0]), .3)*b, np.exp(y[1])*b*np.sin(th)*2); return float(r[0].log())
        except (AssertionError, ValueError): return 50.0
    best = min((F([np.log(a), l]), a, l) for a in (.02,.05,.1) for l in (-1.6,-1.1,-.7,-.3,0.,.3))
    r = minimize(F, [np.log(best[1]), best[2]], method='Nelder-Mead', options=dict(maxiter=60, xatol=.01, fatol=.01))
    return round(float(min(np.exp(r.x[0]),.3)*b),3), round(float(np.exp(r.x[1])*b*np.sin(th)*2),3)
PL = {(0,1):((1,0,3,2),(1,0)), (0,2):((2,0,3,1),(2,0)), (0,3):((3,0,2,1),(3,0)), (1,2):((1,2,3,0),(2,1)), (1,3):((3,1,2,0),(3,1)), (2,3):((2,3,1,0),(2,3))}
def best(pl, th, b, dc):
    d = round(dc/b**.5, 5); (e,m,n,k), comb = PL[pl]; E_ = expansion(e,m,n,k,d,comb); out = []
    for x in (.35,.5,.6,.7,.8,.9):
        try: out.append((float(sum(absolute(E_,th,b,d,x*b*th))), 'absolute'))
        except AssertionError: pass
    try: kap, lam = optimise(E_,th,b,d); out.append((float(sum(bound(E_,th,b,d,kap,lam))), 'groups'))
    except (AssertionError, ValueError): pass
    return min(out) if out else (9.0, 'none')
if __name__ == '__main__':
    print('2. Theorem C: one complete step, order of the sub-steps 0,1,2,3; plaquettes of the cell: 148')
    for pl, (c, comb) in PL.items():
        E_ = expansion(*c, .08, comb)
        print('   plane %s: time direction %d; sum w^2 = %.4f; sum mu = %.1f, max mu = %.2f; sum Abs = %.2f' % (pl, c[0], (E_['W']**2).sum(), E_['M'].sum(), E_['M'].sum(0).max(), E_['Abs'].sum()))
    f3 = lambda r: '%.2e (%s)' % r
    for th, b in ((.01,390000),(.03,54500),(.06,17700),(.12,6400),(.25,2400)):
        r = {pl: best(pl, th, b, 6.3) for pl in PL}; w = max(r.values())
        need('  P(angle of the block plaquette >= %.2f) <= 4e-4 for b = %d, all six planes' % (th, b), w[0] <= 4e-4, 'worst %s; b th^2 = %.0f' % (f3(w), b*th*th))
    for th, b in ((.06,13000),(.12,5000)):
        need('  the same with th = %.2f, b = %d' % (th, b), max(best(pl, th, b, 6.3) for pl in PL)[0] <= 4e-4, planted=True)
    for th, b in ((.06,80000),(.12,29000),(.25,9500)):
        r = {pl: best(pl, th, b, 16.0) for pl in PL}; w = max(r.values())
        need('  all of Y irregular <= 0.01^|Y|, any Y (tilings and orientations, factor 24): th = %.2f, b = %d' % (th, b), w[0] <= 1e-48, 'worst q = %s' % f3(w))
    print('3. Thick flux: sharp Gaussian numbers, and U(1) with the Villain action after j steps')
    G = lambda y, k: (A(y)/k)**(A(k)/2)*(-(A(y)-k)/2).exp()
    need('  3 components: (y/3)^(3/2) e^(-(y-3)/2) < 4e-4 at y = b th^2/sigma^2 = 25.1', G(Q(251,10),3) < Q(4,10000), f(G(Q(251,10),3)))
    need('  9 components (one frame per time step): y = 37.5', G(Q(375,10),9) < Q(4,10000), f(G(Q(375,10),9)))
    need('  3 components, y = 24', G(24,3) < Q(4,10000), planted=True)
    u1 = lambda b, th, j: 2*(-A(b)*A(th)**2/(2*(A(2*4**j+1)/(3*4**j))**2)).exp()+96*A(16)**j*(-A(b)*arb.pi()**2/72).exp()
    need('  U(1), th = 0.06, b = 2300: q <= 4e-4 for all j = 2..100', all(u1(2300, Q(6,100), j) < Q(4,10000) for j in range(2,101)), 'j = 2, 100: %s, %s' % (f(u1(2300,Q(6,100),2)), f(u1(2300,Q(6,100),100))))
    need('  U(1), the same at j = 118', u1(2300, Q(6,100), 118) < Q(4,10000), planted=True)
    print('RESULT', 'OK' if OK else 'FAIL')
