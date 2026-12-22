# Certificate, third version: P(2;b) = 2 log Z(2,4,4,4) - log Z(4,4,4,4) from the sums of slice3.py (files sums_<b>.json, sums_<2b>.json), in ball arithmetic.
# It does not trust the order or meaning of the files beyond the definitions in SEEDS3.md; state counts, symmetry between equivalent twists and the
# old bounds of cert2.py are tested.  usage: cert3.py dir b1 b2 ... ;  cert3.py cover dir b_list threshold
import sys, os, json, itertools
from flint import arb, ctx
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'v2')); _a = sys.argv; sys.argv = ['x']; import cert2; sys.argv = _a
ctx.prec = 128; A = arb; hi, lo, fl, U = cert2.hi, cert2.lo, cert2.fl, cert2.U
COUNT = {4: 54, 6: 368, 8: 6423, 10: 74712}
def pm(x, e): return A(x, abs(e)+1e-9*abs(x)+1e-12)                    # value with error, rounding allowance added
def mx(v): return cert2.mx(*v)
def perm(m, o): pl = {(0, 1): m[0], (0, 2): m[1], (1, 2): m[2]}; f = lambda i, j: pl[tuple(sorted((o[i], o[j])))]; return (f(0, 1), f(0, 2), f(1, 2))
mk = lambda m: '%d%d%d' % tuple(m)
class Data:
    def __init__(s, d, b):
        s.R = json.load(open(os.path.join(d, 'sums_%s.json' % b))); s.R2 = json.load(open(os.path.join(d, 'sums_%s.json' % two(b)))); assert s.R['b'] == b
        for m in itertools.product((0, 1), repeat=3):
            for E in range(4, s.R['EC']+1, 2): assert s.R['col'][mk(m)+'_%d' % E][3] == COUNT[E]
def two(b): return ('%.6f' % (2*float(b))).rstrip('0')
def upper(d, b, detail=False, corr=None):
    D = Data(d, b); R, R2 = D.R, D.R2; bb = A(b); q, c0 = U(bb); u = q[1]; pre = (U(2*bb)[1]/c0**2)**24; du = u*(1/bb-u+q[2]/q[1]); EC = R['EC']; ncut = A(R['ncut'])
    Z2 = R2['Z']['000']; G = hi(pre*pm(Z2[0], Z2[1]+Z2[0]*R2['ncut']))                       # int W^2; for twisted W it is not larger (SEEDS2, section 4)
    def dia(E, flux):                                                                       # sum over the states s of one sector with energy E, no vertical link after a permutation, of int W^2 s^2 (largest over twists)
        best = A(0); fam = {}
        for key, v in R2['diag'].items():
            m, e, f = key.split('_'); e = tuple(map(int, e)); f = tuple(map(int, f))+(0,)
            if sum(e) == E: fam[m, e, f] = sum(pm(w, r) for w, r, _ in v)
        en = [(x, y, E-x-y) for x in range(0, E+1, 2) for y in range(0, E-x+1, 2)]
        for m in itertools.product((0, 1), repeat=3):
            t = A(0)
            for e in en:
                for o in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
                    k = (mk(perm(m, o)), tuple(e[i] for i in o), tuple(flux[i] for i in o))
                    if e[o[2]] == 0 and flux[o[2]] == 0:
                        if k in fam: t += fam[k]
                        break
            best = mx([best, t])
        return hi(pre*best*(1+A(R2['ncut'])))
    sh = lambda cl, E: cert2.shell('shells.json', bb, cl, E, 2)*G; T3 = [cert2.tail(bb, ('t', 3), 12, 2, e)*G for e in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1))]
    blk = lambda m, f, a, c: (lambda v: (A(v[0]).sqrt()+A(v[1]).sqrt())**2*(1+A(1e-9))+A(1e-12))(R['blk']['%s_%s_%d_%d' % (mk(m), mk(f), a, c)])
    s4n, sL, s4c, s4d = dia(4, (0, 0, 0)), dia(2, (1, 0, 0)), dia(4, (1, 0, 0)), dia(4, (1, 1, 0)); hN = sh('N', 6)+sh('N', 8)+sh('N', 10)+T3[0]; hC = (sh('C1', 6)+sh('C1', 8)+sh('C1', 10))/3+T3[1]; hD = (sh('C2', 6)+sh('C2', 8)+sh('C2', 10))/3+T3[2]
    t3 = sh('C3', 6)+sh('C3', 8)+sh('C3', 10)+T3[3]; out = {}
    for m in itertools.product((0, 1), repeat=3):
        z = R['Z'][mk(m)]; a, a1, a2 = pm(z[0], z[1]), pm(z[2], z[3]+100*z[0]*R['ncut']), pm(z[4], z[5]+1e4*z[0]*R['ncut']); S1 = 2*(a1+24*u*a); S2 = 4*(a2+48*u*a1+(24*du+576*u**2)*a)
        col = {E: R['col'][mk(m)+'_%d' % E] for E in range(4, EC+1, 2)}
        cc = hi(sum((A(v[0]).sqrt()+A(v[4]).sqrt())**2 for v in col.values())*(1+A(1e-9))+u**(EC+2)*G+A(1e-9))
        j2 = hi(blk(m, (0, 0, 0), 4, 4)+2*blk(m, (0, 0, 0), 4, 6)+2*u**12*s4n+hN); mu = hi(j2.sqrt())
        def lam(al):
            al = A(al); N0 = 1+24*al**2/u**4; r = (a+2*al*S1+al**2*S2)/N0; t0 = a+al*S1; N2 = t0**2
            for E, v in col.items():
                cut = (ncut*(1+2*al*(40/bb+60))*A('1.1'))**2*COUNT[E]*(2*u)**E
                N2 += ((A(v[0])+2*al*A(v[1])+al**2*A(v[2])+A(1e-12)).sqrt()+A(v[4]).sqrt()+al*A(v[5]).sqrt()+cut.sqrt())**2*(1+A(1e-9))
            tl = u**(EC+2)*((1+48*al)**2*G-t0**2); r = lo(r); N2 = hi((N2+tl)/N0); assert r > mu and N2 > mu**2; return hi((N2-mu*r)/(r-mu)), (tl, N2-r*r)     # Temple: decreasing in r
        al = min((fl(u)**4*2*fl(u)*k/20 for k in range(8, 60)), key=lambda x: float(lam(x)[0].upper())); L, ex = lam(al)
        ch = A(0); one = []
        for f in range(3):
            o = [f]+[i for i in range(3) if i != f]; st = R['str'][mk(perm(m, o))]; assert len(st) == 16; W = [[pm(*st[4*i+j]) for j in range(4)] for i in range(4)]; K = u**2; A2 = [[K*K*sum(W[i][k]*W[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
            hA = hi(sum(A2[i][j]**2 for i in range(4) for j in range(4)).sqrt()); nA = mx([K*sum(abs(W[i][j]) for j in range(4)) for i in range(4)]); fx = tuple(int(i == f) for i in range(3))
            be = hi(blk(m, fx, 2, 4)+blk(m, fx, 2, 6)+blk(m, fx, 2, 8)+u**12*sL); de = hi(blk(m, fx, 4, 4)+2*blk(m, fx, 4, 6)+2*u**12*s4c+hC)
            t = hi((hA+be)**2+(de+be)**2+2*be*(nA+de.sqrt())**2); ch += t; one.append((t, hA, be, de)); g = tuple(1-x for x in fx); t2 = hi(blk(m, g, 4, 4)+2*blk(m, g, 4, 6)+2*u**12*s4d+hD); ch += t2**2
        ch = hi(ch+t3**2); zz = hi((L**4+(j2+cc**2/a**2)**2+ch)*(1+ncut)**4); out[m] = (zz, a, L, j2, ch, cc, al, ex, one, t2, col)
    cl = [mx([out[m][0] for m in out if sum(m) == k]) for k in range(4)]
    y = lambda j: (cl[j]**2+2*cl[j+1]**2+cl[j+2]**2)/4
    c = corr(bb) if corr else ((A(0), A(0)), A(0)); y0, y1 = hi(y(0)-c[0][0]), hi(y(1)-c[0][1]); r = hi(((y0**2+y1**2)/2-c[1]).log())
    if detail:
        F = lambda *v: ' '.join('%.3g' % fl(x) for x in v); o = [out[m] for m in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1))]; x = o[0]
        print(' Z3', ' '.join('%.6f+-%.0e' % (fl(v[1]), float(v[1].rad())) for v in o), ' lambda', ' '.join('%.6f' % fl(v[2]) for v in o)); print(' G', F(G), 'int W2 s2: E4', F(s4n), 'LL', F(sL), 'E4 charged', F(s4c, s4d), ' trial', '%.3g' % x[6], ' tail, residual', F(*x[7]))
        print(' column by E', ' '.join('%s(%.0e)' % (F(A(v[0])), v[4]) for v in x[10].values()), ' j2', F(x[3]), '= 44', F(blk((0, 0, 0), (0, 0, 0), 4, 4)), '46', F(blk((0, 0, 0), (0, 0, 0), 4, 6)), '4,8+', F(2*u**12*s4n), '6+', F(hN), '(E6 %s)' % F(sh('N', 6)))
        print(' charged', F(x[4]), 'one flux (Tr T^4, A^2, beta, delta)', F(*x[8][0]), 'two flux Tr T^2', F(x[9]), 'three', F(t3), ' log z', ' '.join('%.6f' % fl(v.log()) for v in cl), ' log Z(2,4,4,4) <= %.6f' % fl(r))
    return r
if __name__ == '__main__':
    d = sys.argv[1]
    for b in sys.argv[2:]:
        r = upper(d, b, True); l = cert2.cubes(A(b)); print('b = %s  log Z(2,4,4,4) <= %.6f  log Z(4^4) >= %.6f  P <= %s   (old doubling, old lower bound)' % (b, fl(r), fl(l), hi(2*r-l).str(5, radius=False)))
