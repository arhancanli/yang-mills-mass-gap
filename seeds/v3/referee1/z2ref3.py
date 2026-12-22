# Referee test of the FORMULAS of SEEDS3 in exact Z_2 gauge theory; own code, nothing imported from the author.
# A  slice 2^3 (4D): layer formula for W_0t without a cut, 8 twists, every neutral t with vertical links in one bond; then the cut E_I + E_I' <= e and the tail bound state by state.
# B  slices 2x2 and 4x2 (3D): Temple step with mu = |J|_HS, column from the derivative formula, recovery by 2 x 2 minors, exact traces.
import itertools, numpy as np
bad = 0
def ok(n, c, info=''):
    global bad; bad += not c; print(('ok    ' if c else 'WRONG ')+n, info, flush=True)
pop = lambda x: bin(int(x)).count('1')
# ---------------------------------------------------------------- A
link = lambda x, y, z, k: 1 << ((x % 2)+2*(y % 2)+8*(z % 2)+4*k) if k < 2 else 1 << (16+(x % 2)+2*(y % 2)+4*(z % 2))     # layer z = bits 8z..8z+7 (x-links 0..3, y-links 4..7); vertical links 16..23
sites = list(itertools.product((0, 1), repeat=3)); P = []
for i, (p, q) in enumerate(((0, 1), (0, 2), (1, 2))):
    for v in sites:
        a = list(v); a[p] += 1; c = list(v); c[q] += 1; P.append((link(*v, p) ^ link(*a, q) ^ link(*c, p) ^ link(*v, q), i, v[p] == 0 and v[q] == (q == 2)))     # third entry: one stack of every plane; for xz and yz it lies in the bond z = 1 -> 0, which carries no vertical link of t
span = {0}
for m, _, _ in P:
    if m not in span: span |= {x ^ m for x in span}
S = np.array(sorted(span), dtype=np.int64); E = np.array([pop(x) for x in S]); perm = [np.searchsorted(S, S ^ m) for m, _, _ in P]; print('neutral states', len(S), 'by E', ' '.join('%d:%d' % x for x in zip(*np.unique(E, return_counts=True))))
bd = lambda m: tuple(sum((m >> l) & 1 for l in ls) % 2 for ls in SL)
SL = []
for y in (0, 1):
    for x in (0, 1): SL.append([x+2*y, (x+1) % 2+2*y, 4+x+2*y, 4+x+2*((y+1) % 2)])                                      # the four legs of a site in a layer
M = np.arange(256); EL = np.array([pop(m) for m in M]); B = [bd(m) for m in M]; closed = [m for m in M if B[m] == (0, 0, 0, 0)]
fx = lambda m: (m & 1)+((m >> 2) & 1); fy = lambda m: ((m >> 4) & 1)+((m >> 5) & 1)                                       # x-links at x = 0, y-links at y = 0
def layer_hat(t, tw):
    f = np.zeros(256); f[0] = 1
    for i in range(4): m = P[i*2][0] & 255; sg = -1. if tw and P[i*2][2] else 1.; f = f+sg*t*f[M ^ m]
    return f
# the plaquettes xy of layer 0 are the entries of P with v = (x, y, 0): indices 0, 2, 4, 6
for t in (.2, .3):
    t2 = 2*t/(1+t*t); worst = 0.; ratio = 0.; viol = [0, 0, 0]; nst = 0; wrong_eps = 0.
    for tw in itertools.product((0, 1), repeat=3):
        f = np.zeros(len(S)); f[0] = 1.
        for (m, i, st), pr in zip(P, perm): f = f+(-1. if tw[i] and st else 1.)*t*f[pr]
        V, V2 = layer_hat(t, tw[0]), (1+t*t)**4*layer_hat(t2, tw[0]); eps = {m: (-1)**(tw[1]*fx(m)+tw[2]*fy(m)) for m in closed}; g = V2[0]; s6 = sum(t**EL[m] for m in closed if EL[m] >= 6)
        for pat in sorted(set(B)):
            if sum(pat) % 2: continue
            I = np.array([m for m in M if B[m] == pat]); C = np.array(closed); vert = sum(1 << (16+i) for i in range(4) if pat[i]); par = int(EL[I].min()) % 2; e = 8-par
            KK = t**(EL[I][:, None]+EL[C][None, :]); ee = np.array([eps[m] for m in closed]); mis = EL[I][:, None]+EL[C][None, :] > e
            X = V[I[:, None, None] ^ I[None, :, None] ^ C[None, None, :]]                                                 # x_II'[a], first index a
            full = np.einsum('aic,ic,bic->ab', X, KK*ee[None, :], X); cut = np.einsum('aic,ic,bic->ab', X, KK*ee[None, :]*~mis, X); wr = np.einsum('aic,ic,bic->ab', X, KK, X)
            # the bound of section 3: exact square norm (here int V^2 for every product), explicit part subtracted
            tau = np.zeros(len(I)); plant = np.zeros(len(I))
            for r in (0, 2, 4): k = EL[C] == r; N = k.sum()*g; ex = (X**2*~mis)[:, :, k].sum((1, 2)); tau += t**(e+2)*np.maximum(N-ex, 0); plant += t**(e+4)*np.maximum(N-ex, 0)
            best = np.full(len(I), np.inf); acc = np.zeros(len(I))
            for r in range(int(EL[I].min()), 7, 2):
                k = EL[I] == r; acc = acc+t**(e+2)*np.maximum(k.sum()*g-(X**2*~mis)[:, k, :].sum((1, 2)), 0); best = np.minimum(best, acc+t**(r+2)*s6*g)
            tau, plant = tau+best, plant+best*t*t
            idx = np.searchsorted(S, I[:, None] ^ (I[None, :] << 8) ^ vert); okk = (idx < len(S)) & (S[np.minimum(idx, len(S)-1)] == (I[:, None] ^ (I[None, :] << 8) ^ vert)); W = f[idx[okk]]; nst += okk.sum()
            err = abs(cut-full)[okk]; bnd = np.sqrt(tau[:, None]*tau[None, :])[okk]; true = (X**2*KK*mis).sum((1, 2))
            worst = max(worst, abs(full[okk]-W).max()); ratio = max(ratio, (err/np.maximum(bnd, 1e-300)).max()); viol[0] += (err > bnd*(1+1e-9)+1e-15).sum(); viol[1] += (true > tau*(1+1e-9)).sum(); viol[2] += (err > np.sqrt(plant[:, None]*plant[None, :])[okk]+1e-15).sum()
            if tw[1] or tw[2]: wrong_eps = max(wrong_eps, abs(wr[okk]-W).max())
    ok('A u = %.1f: layer formula = exact W_0t (%d states x twists)' % (t, nst), worst < 1e-14, 'largest difference %.1e' % worst); ok('A cut and tail bound hold for every t', viol[0] == 0 and viol[1] == 0, 'largest error/bound %.2f' % ratio)
    ok('A planted: exponent e + 4 in place of e + 2 is seen', viol[2] > 0, '%d violations' % viol[2]); ok('A planted: centre signs left out is seen', wrong_eps > 1e-3, 'difference %.2f' % wrong_eps)
# ---------------------------------------------------------------- B
def slice2(LX, LY, t, tw):
    """closed states of an LX x LY torus: mask list, W as matrix, plaquettes"""
    lx = lambda x, y: 1 << (x % LX+LX*(y % LY)); ly = lambda x, y: 1 << (LX*LY+x % LX+LX*(y % LY)); pl = [(lx(x, y) ^ ly(x+1, y) ^ lx(x, y+1) ^ ly(x, y), x == 0 and y == 0) for y in range(LY) for x in range(LX)]
    gen = [m for m, _ in pl]+[sum(lx(x, 0) for x in range(LX)), sum(ly(0, y) for y in range(LY))]; sp = {0}
    for m in gen:
        if m not in sp: sp |= {x ^ m for x in sp}
    s = np.array(sorted(sp, key=lambda m: (pop(m), m)), dtype=np.int64); pos = {int(m): i for i, m in enumerate(s)}; f = np.zeros(len(s)); f[0] = 1
    for m, st in pl: f = f+(-1. if tw and st else 1.)*t*f[[pos[int(x) ^ m] for x in s]]
    W = np.array([[f[pos[int(a ^ b)]] for b in s] for a in s]); K = np.array([t**pop(m) for m in s]); return s, pos, W, K, pl
fail = 0; plm = plr = cases = 0; lines = []
for LX, LY in ((2, 2), (4, 2)):
    for t in (.1, .2, .3, .4):
        for tw in (0, 1):
            s, pos, W, K, pl = slice2(LX, LY, t, tw); T = np.sqrt(K)[:, None]*W*np.sqrt(K)[None, :]; Tn = LX*LY
            f1 = lambda m: sum((int(m) >> (LX*y)) & 1 for y in range(LY)) % 2; f2 = lambda m: sum((int(m) >> (LX*LY+x)) & 1 for x in range(LX)) % 2; sec = np.array([2*f1(m)+f2(m) for m in s]); n0 = sec == 0
            # Y = sum of the plaquette characters with the twist signs; int W Y s for all s from derivatives in b (b = artanh t): dW/db = (Y - Tn t) W
            h = 1e-5; Wp, Wm = (slice2(LX, LY, np.tanh(np.arctanh(t)+d), tw)[2] for d in (h, -h)); dW = (Wp-Wm)/(2*h)
            sg = [-1. if tw and st else 1. for _, st in pl]; WY = sum(g*W[pos[m]] for (m, _), g in zip(pl, sg)); fail += abs(dW[0]+Tn*t*W[0]-WY).max() > 1e-8
            a = W[0, 0]; S1 = WY[0]; S2 = sum(g*WY[pos[m]] for (m, _), g in zip(pl, sg)); lam = np.linalg.eigvalsh(T[np.ix_(n0, n0)])[::-1]; i1 = np.nonzero(n0)[0][1:]; mu = np.sqrt((T[np.ix_(i1, i1)]**2).sum()); up = []
            for al in (0, t**5, 2*t**5, 4*t**5):
                N0 = 1+al*al*Tn/t**4; rho = (a+2*al*S1+al*al*S2)/N0; M2 = (K[n0]*(W[0]+al*WY)[n0]**2).sum()/N0
                if rho > mu and M2 > mu**2: up.append((M2-mu*rho)/(rho-mu))
            if up: fail += min(up) < lam[0]*(1-1e-12)
            plm += M2/rho < lam[0]*(1-1e-9)                                                                 # planted: mu = 0
            for q in range(4):
                Ts = T[np.ix_(sec == q, sec == q)]; ss = s[sec == q]; l2 = np.linalg.eigvalsh(Ts)**2; loss = l2.sum()**2-(l2**2).sum(); fail += abs((np.linalg.matrix_power(Ts, 4)).trace()-(l2**2).sum()) > 1e-10
                n = len(ss); rec = 0.
                k = [i for i in range(n) if pop(ss[i]) <= 4]
                for i, j in itertools.combinations(k, 2): rec += 2*(Ts[i, i]*Ts[j, j]-Ts[i, j]**2)**2
                fail += rec > loss*(1+1e-9)+1e-15; plr += 2*rec > loss*(1+1e-9)+1e-15; cases += 1
                if q == 0 and tw == 0: lines.append('   slice %dx%d u %.1f: lambda_1 %.6f, Temple bound %s, loss of (Tr T^2)^2 %.3e, recovered from pairs %.3e' % (LX, LY, t, lam[0], '%.6f' % min(up) if up else 'none', loss, rec))
print('\n'.join(lines)); ok('B Temple bound, derivative formula, recovery by minors: no violation', fail == 0, '%d failures' % fail)
ok('B planted: mu = 0 is seen; twice the recovered part is seen', plm > 0 and plr > 0, '%d of 16, %d of %d' % (plm, plr, cases))
# ---------------------------------------------------------------- C   open blocks with shifted couplings (3D, box 4 x 4 x 2), all L = log of the unnormalised Z
lch = lambda b: np.log(np.cosh(b)); th = np.tanh; viol = plc = 0; gain = []
for b in (.1, .2, .3, .4):
    s, pos, W, K, pl = slice2(4, 2, th(b), 0); T = np.sqrt(K)[:, None]*W*np.sqrt(K)[None, :]; L442 = np.log(np.trace(np.linalg.matrix_power(T, 4)))+96*lch(b); r = {}
    for d in (0, .001, .003, .01, .03, .1):
        cube = 6*lch(b+d)+np.log(1+th(b+d)**6); f = lambda c: 32*cube-32*lch(c)-16*2*lch(b+2*d)-4*(8*lch(b+2*d)+np.log(1+th(b+2*d)**8)); r[d] = f(b+2*d); viol += r[d] > L442+1e-12; plc += f(b+d) > L442+1e-12
    gain.append('b %.1f: exact %.6f, no shift %.6f, best shift %.6f' % (b, L442, r[0], max(r.values())))
print('   '+'\n   '.join(gain)); ok('C shifted open blocks: no violation', viol == 0, '%d' % viol); ok('C planted: b + d in place of b + 2d in the last denominator is seen', plc > 0, '%d of 24' % plc)
print('RESULT z2ref3:', 'all ok' if not bad else '%d WRONG' % bad)
