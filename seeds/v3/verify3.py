# Second program for the final inequality P(2;b) <= 0.0445: mpmath intervals, Bessel functions, tails and lower bound of ../v2/check2.py.  It shares no code with cert3.py.
# It reads the sums of slice3.py (data), tests them, and uses a weaker chain than cert3.py: the lower bound of Z(4^4) without shifted couplings, no R2.
# usage: verify3.py dir threshold node node ...   (all b between the first and the last node)       with "plant" as last argument: corrupted data must be rejected
import sys, os, json, itertools, copy
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'v2')); _a = sys.argv; sys.argv = ['x']; import check2 as K; sys.argv = _a
from mpmath import iv
I, top, bot, small, sq, rt, c1 = K.I, K.top, K.bot, K.small, K.sq, K.rt, K.c1
TW = list(itertools.product((0, 1), repeat=3)); key = lambda t: ''.join(str(int(x)) for x in t)
def ball(x, e): e = abs(e)*(1+1e-9)+1e-9*abs(x)+1e-12; return I([x-e, x+e])
def ax(m, o):                                                          # twists seen after the axes are renamed: o = old names of the new axes x, y, z
    t = {frozenset((0, 1)): m[0], frozenset((0, 2)): m[1], frozenset((1, 2)): m[2]}; return t[frozenset(o[:2])], t[frozenset((o[0], o[2]))], t[frozenset(o[1:])]
def test(R):
    """consistency of the data"""
    for m in TW:
        for E, n in ((4, 54), (6, 368), (8, 6423), (10, 74712)): assert int(R['col'][key(m)+'_%d' % E][3]) == n, 'number of states'
        same = [n for n in TW if sum(n) == sum(m)]
        for n in same: assert abs(R['Z'][key(m)][0]-R['Z'][key(n)][0]) <= R['Z'][key(m)][1]+R['Z'][key(n)][1], 'Z_3 of equivalent twists'
        for E in (4, 6, 8, 10):
            for n in same: a, b = R['col'][key(m)+'_%d' % E], R['col'][key(n)+'_%d' % E]; assert abs(a[0]**.5-b[0]**.5) <= a[4]**.5+b[4]**.5+1e-9, 'column of equivalent twists'
        for f, p, n in (('000', '4_4', 54*54), ('000', '4_6', 54*368), ('100', '2_2', 16), ('100', '2_4', 64), ('100', '2_6', 4*492), ('100', '2_8', 4*5616), ('100', '4_4', 256), ('100', '4_6', 16*492), ('110', '4_4', 32*32), ('110', '4_6', 32*336)): assert int(R['blk']['%s_%s_%s' % (key(m), f, p)][2]) == n, ('number of pairs', f, p, R['blk']['%s_%s_%s' % (key(m), f, p)][2])
def upper(R, R2, x, cor):
    q, c = c1.ser(x); u = q[1]; pre = (c1.ser(2*x)[1]/c**2)**24; w = K.correlators(2*x); test(R); z2 = R2['Z']['000']; G = small(top(pre*ball(z2[0], z2[1]+z2[0]*R2['ncut'])), top(pre*w['Y'][0].bounds(1, 1)[1]))
    h = I(2)**-20; du = (c1.ser(x+h)[0][1]-c1.ser(x-h)[0][1])/(2*h)+I([-1e-9, 1e-9]); g = {k: top(pre*w[k]) for k in ('LL', 'pp', 'aa', 'DD', 'XX', 'cr')}
    sh = lambda cl, n: (sum((K.tabsum(K.TAB.t3, x, E, 2, cl) for E in (6, 8, 10)), I(0))/n)*G+K.rest(x, 3, 12, 2, (1,)*cl+(0,)*(3-cl))*G; H = [sh(0, 1), sh(1, 3), sh(2, 3), sh(3, 1)]; nc = I(R['ncut']); zs = {}
    for m in TW:
        B = lambda f, a, b: sq(rt(I(R['blk']['%s_%s_%d_%d' % (key(m), key(f), a, b)][0]))+rt(I(R['blk']['%s_%s_%d_%d' % (key(m), key(f), a, b)][1])))*(1+I(1e-9))+I(1e-12)
        z = R['Z'][key(m)]; a, a1, a2 = ball(z[0], z[1]), ball(z[2], z[3]+100*z[0]*R['ncut']), ball(z[4], z[5]+1e4*z[0]*R['ncut']); Y1 = 2*a1+48*u*a; Y2 = 4*a2+192*u*a1+(96*du+2304*u**2)*a
        J = top(B((0, 0, 0), 4, 4)+2*B((0, 0, 0), 4, 6)+2*u**12*(24*g['pp']+12*g['aa']+6*g['DD']+12*g['XX'])+H[0]); mu = top(rt(J)); best = None
        for k in (18, 20, 22, 24, 26, 28):                               # trial vector 1 + t Y; Temple: lambda <= (M2 - mu M1)/(M1 - mu)
            t = I(k)/10*u**5; n0 = 1+24*sq(t)/u**4; M1 = bot((a+2*t*Y1+sq(t)*Y2)/n0); s = sq(a+t*Y1); cc = I(0)
            for E in (4, 6, 8, 10):
                v = R['col'][key(m)+'_%d' % E]; cut = 2*nc*(1+2*t*(40/x+60))*rt(I({4: 54, 6: 368, 8: 6423, 10: 74712}[E])*(2*u)**E); s += sq(rt(I(v[0])+2*t*I(v[1])+sq(t)*I(v[2])+I(1e-12))+rt(I(v[4]))+t*rt(I(v[5]))+cut)*(1+I(1e-9)); cc += sq(rt(I(v[0]))+rt(I(v[4]))+cut)
            M2 = top((s+u**12*(sq(1+48*t)*G-sq(a+t*Y1)))/n0); assert (M1-mu).a > 0 and (M2-sq(mu)).a > 0; L = top((M2-mu*M1)/(M1-mu)); best = L if best is None else small(best, L)
        cc = top(cc+u**12*G); tot = sq(sq(best))+sq(J+sq(cc)/sq(a))+sq(H[3])
        for f in range(3):
            o = [f]+[i for i in range(3) if i != f]; e = [int(i == f) for i in range(3)]; S = R['str'][key(ax(m, o))]; W = [[ball(*S[4*i+j])*u**2 for j in range(4)] for i in range(4)]; assert all(abs(S[4*i+j][0]-S[4*j+i][0]) < 1e-9 for i in range(4) for j in range(4))
            sqr = rt(sum((sq(sum((W[i][k]*W[k][j] for k in range(4)), I(0))) for i in range(4) for j in range(4)), I(0))); op = top(rt(sum((sq(W[i][j]) for i in range(4) for j in range(4)), I(0))))
            be = B(e, 2, 4)+B(e, 2, 6)+B(e, 2, 8)+4*u**12*g['LL']; de = B(e, 4, 4)+2*B(e, 4, 6)+2*u**12*64*G+H[1]; tot += sq(sqr+be)+sq(de+be)+2*be*sq(op+rt(de))
            two = B([1-i for i in e], 4, 4)+2*B([1-i for i in e], 4, 6)+2*u**12*8*(g['cr']+g['DD']+4*G)+H[2]; tot += sq(two)
        zs[m] = top(tot*(1+nc)**4)
    y = [sum((sq(zs[a, b, k]) for a in (0, 1) for b in (0, 1)), I(0))/4-(I(cor[k])*(1-I(1e-9)) if cor else 0) for k in (0, 1)]; return top(iv.log((sq(y[0])+sq(y[1]))/2))        # average over the twists that contain the doubled direction
def shifted(x, z=None, k=4):
    """open blocks with shifted trial couplings; formulas of SEEDS3, section 5, own code"""
    ser, R, E = c1.ser, range(K.SZ), K.ERR; d = k*ser(x)[0][1]**5; y2, y3 = x+2*d, x+3*d; (q2, n2), (q3, n3) = ser(y2), ser(y3); u, v = q2[1], q2[2]; U3 = q3[1]; lg = iv.log
    ball_ = lambda a, A: (lambda M: sum((int(M[n, m])*(n+1)*(m+1)*q2[n]**a*q2[m]**(6-a) for n in R for m in R if M[n, m]), I(0))+E)(K.S(*A)); cap = sum((q2[n]**4*sq(sum(((m+1)*q2[m] for m in R if abs(n-m) == 1), I(0))) for n in R), I(0))+E
    i4 = bot(sq(ball_(3, (0, 0)))+6*u**4*sq(ball_(1, (1, 0)))+12*u**6*sq(ball_(2, (1, 0)))+(4*u**6+6*u**8)*sq(ball_(3, (1, 0)))+6*v**4*sq(ball_(1, (0, 1)))+3*u**8*sq(cap)); i3 = sum(((n+1)**2*q3[n]**6 for n in R), I(0))+E
    def ring(w, s, t):                                                 # square with weights w, side plaquettes s, s, t, t: Tr (D W)^4
        N = 12; M = [[sq(s[a]*t[a])*sum((c+1)*w[c] for c in range(abs(a-b), a+b+1, 2)) for b in range(N)] for a in range(N)]; T = [[sum((M[a][c]*M[c][b] for c in range(N)), I(0)) for b in range(N)] for a in range(N)]; return top(sum((T[a][b]*T[b][a] for a in range(N) for b in range(N)), I(0))+E)
    ins = lambda q: [((n*q[n-1] if n else 0)+(n+2)*q[n+1])/(n+1) for n in range(len(q)-1)]
    def lay(w, wq, s, sc):                                             # w = couplings of the planes with the short side, s >= w of the long plane; block bounds at s
        rho = ser(2*sc)[1]/ser(sc)[1]**2; f = ins(s); h = K.ising('ladder')[1]; J = top(rho**4*(s[1]**8*(4*ins(ins(ser(2*sc)[0]))[0]+2)+4*h[6]*s[1]**12+K.graphtail(sc, 'ladder', 8, lambda n: (n+1)**2))); c = ring(w, w, s)-1; j = rt(J)
        q = sq(rt(4*s[1]**10*(4*ins(f)[0]+48*s[1]**2))+rt(j*K.nn(c-16*w[1]**4*s[1]**2))); l = 1+c+q+c*J/(1-j); return top(l**4+sq(J+sq(c)))
    L23, L22 = lay(q2, y2, q3, y3), lay(q2, y2, q2, y2); p = ser(2*y2)[0]; rho = ser(2*y2)[1]/n2**2; tr = lambda h, e, b: sum((b[n]**(16-e)*h(n) for n in R), I(0))+E; f1, f2 = ins(q2), ins(ins(q2)); g2 = ins(ins(p)); a = tr(lambda n: 1, 0, q2); V1 = tr(lambda n: f1[n], 1, q2)
    J = top(rho**16*u**8*(16*tr(lambda n: g2[n], 1, p)+8*tr(lambda n: 2 if n else 1, 0, p))+(4*K.ising('4x4')[1][6]*u**12+K.graphtail(y2, '4x4', 8, lambda n: (n+1)*rt(I(n+1))))*rho**16*tr(lambda n: 1, 0, p))
    if z: J = small(J, top(z(y2)-sq(a)-32*u**4*sq(V1)))
    c = top(L22-sq(a)); j = rt(J); l = a+c/a+sq(rt(u**8*sq(V1)*(16*tr(lambda n: f2[n], 1, q2)+240*tr(lambda n: sq(f1[n]), 2, q2)))+rt(j*K.nn(c-16*u**4*sq(V1))))/sq(a)+c*J/(sq(a)*(a-j)); T = top(l**4+sq(J+sq(c)/sq(a)))
    return bot(256*(lg(i4)+24*lg(n2))-256*(lg(i3)+6*lg(n3))-64*(lg(ring(q2, q3, q3))+4*lg(n2)+16*lg(n3))-16*(lg(L23)+32*lg(n2)+32*lg(n3))-4*(lg(T)+192*lg(n2))-1536*lg(ser(x)[1]))
def main():
    d, thr = sys.argv[1], iv.mpf(sys.argv[2]); plant = sys.argv[-1] == 'plant'; nodes = [a for a in sys.argv[3:] if a != 'plant']; two = lambda b: ('%.6f' % (2*float(b))).rstrip('0').replace('.', '.0' if 2*float(b) == int(2*float(b)) else '.'); F = {}
    zs = sorted((float(j['b']), j['b'], j['val']+j['err']) for j in (json.load(open(os.path.join(d, f))) for f in os.listdir(d) if f.startswith('z442_')))
    def z(y): return next((ball(v, 0) for t, s, v in zs if iv.mpf(s).a >= y.b), I(100))
    for b in nodes:
        R, R2 = (json.load(open(os.path.join(d, 'sums_%s.json' % t))) for t in (b, two(b))); f = os.path.join(d, 'corr_%s.json' % b); cor = json.load(open(f))['R1'] if os.path.exists(f) else None; x = iv.mpf(b)
        if plant:
            Q = copy.deepcopy(R); Q['col']['000_8'][3] -= 1; P = copy.deepcopy(R); P['col']['100_6'][0] *= 1.02; T = copy.deepcopy(R); T['Z']['010'][0] += 1e-4
            for n, r in (('one state missing', Q), ('one column sum changed by 2 per cent', P), ('Z_3 of one twist changed by 1e-4', T)):
                try: test(r); print('NOT rejected:', n)
                except AssertionError as e: print('rejected:', n, '(%s)' % e)
            return
        F[b] = upper(R, R2, x, cor); lw = K.lower(x); ls = shifted(x, z); print('b = %s: log Z(2,4,4,4) <= %s, log Z(4^4) >= %s, P <= %s; with shifted couplings %s, P <= %s' % (b, iv.nstr(F[b].b, 7), iv.nstr(lw.a, 7), iv.nstr((2*F[b]-lw).b, 5), iv.nstr(ls.a, 7), iv.nstr((2*F[b]-ls).b, 6)), flush=True)
    if len(nodes) < 2: return
    lc = lambda x: iv.log(c1.ser(x)[1]); worst = 0; n = 0; H = 10000
    for b1, b2 in zip(nodes, nodes[1:]):
        x1, x2 = iv.mpf(b1), iv.mpf(b2); f1, f2 = F[b1]+768*lc(x1), F[b2]+768*lc(x2)
        for i in range(round(float(b1)*H), round(float(b2)*H)):
            x = I(i)/H; s = (f2-f1)/(x2-x1); p = 2*(f1+s*(x-x1)-768*lc(x)+K.nn(s-768*c1.ser(x)[0][1])/H)-shifted(x, z); n += 1; worst = max(worst, float(p.b))
            if not p.b < thr.a: raise SystemExit('cover fails at b = %d/%d: %s' % (i, H, iv.nstr(p.b, 6)))
    print('RESULT second program: %d cells, every b in [%s, %s]: P(2;b) <= %.6f < %s' % (n, nodes[0], nodes[-1], worst, sys.argv[2]))
main()
