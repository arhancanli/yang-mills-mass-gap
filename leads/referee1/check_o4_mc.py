# Referee check of ONE_PLANE.md section 6, flat-layer column: 2D O(4) model exp(eps sum s.s') on 48 x 48, own program (numpy, checkerboard
# heat bath + reflections, many replicas).  Point-to-point correlator (what the document measured), zero-momentum correlator (the mass), and
# the zero-momentum correlator of the bond energy (states even under s -> -s).  Monte Carlo.  Run: python3 -I check_o4_mc.py EPS SECONDS
import sys, time, math, numpy as np
from scipy.special import k0
from scipy.optimize import brentq
eps, secs = float(sys.argv[1]), float(sys.argv[2]); L, R = 48, 48; rng = np.random.default_rng(int(1000*eps)); t0 = time.time()
s = rng.normal(size=(R, L, L, 4)); s /= np.linalg.norm(s, axis=-1, keepdims=True)
par = (np.add.outer(np.arange(L), np.arange(L)) % 2).astype(bool); masks = (par, ~par)
def nb(): return np.roll(s, 1, 1)+np.roll(s, -1, 1)+np.roll(s, 1, 2)+np.roll(s, -1, 2)
def sample(k):                                                 # density sqrt(1-x^2) e^(k x)
    out = np.empty_like(k); todo = np.arange(k.size)
    while todo.size:
        kk = k[todo]; u, v = rng.random(todo.size), rng.random(todo.size); x = 1+np.log(u+(1-u)*np.exp(-2*kk))/kk
        a = v*v <= 1-x*x; out[todo[a]] = x[a]; todo = todo[~a]
    return out
def sweep(hb):
    for m in masks:
        h = nb()[:, m]; n = np.linalg.norm(h, axis=-1, keepdims=True); u = h/n
        if hb:
            x = sample(eps*n.ravel()).reshape(n.shape); g = rng.normal(size=h.shape); g -= (g*u).sum(-1, keepdims=True)*u; g /= np.linalg.norm(g, axis=-1, keepdims=True)
            s[:, m] = x*u+np.sqrt(1-x*x)*g
        else: s[:, m] = 2*(s[:, m]*u).sum(-1, keepdims=True)*u-s[:, m]
G, Z, E, Em = [], [], [], []; it = 0
while time.time()-t0 < secs:
    sweep(True); sweep(False); sweep(False); it += 1
    if it <= 60: continue
    G.append([(0.5*((s*np.roll(s, -r, 1)).sum(-1)+(s*np.roll(s, -r, 2)).sum(-1))).mean((1, 2)) for r in range(1, 11)])
    z = 0; q = 0; em = 0
    for ax in (1, 2):
        S = s.mean(ax); z = z+np.array([(S*np.roll(S, -r, 1)).sum(-1).mean(1) for r in range(13)])/2
        b = (s*np.roll(s, -1, ax)).sum(-1).mean(ax); em = em+b.mean(1)/2; q = q+np.array([(b*np.roll(b, -r, 1)).mean(1) for r in range(7)])/2
    Z.append(z); E.append(q); Em.append(em)
G, Z, E, Em = np.mean(G, 0), np.mean(Z, 0), np.mean(E, 0), np.mean(Em, 0)        # average over sweeps, keep replicas
def jack(f):
    full = f(slice(None)); v = np.array([f(np.delete(np.arange(R), j)) for j in range(R)]); return full, np.sqrt((R-1)/R*((v-v.mean(0))**2).sum(0))
rs = {1.0: 3, 1.4: 5, 1.8: 7}[eps]; doc = {1.0: (1.0908, .0053, 1.1015, .0099, .89), 1.4: (.5927, .0042, .6056, .0047, .49), 1.8: (.2735, .0016, .3111, .0008, .211)}[eps]
me, mee = jack(lambda J: math.log(G[rs-1, J].mean()/G[rs, J].mean()))
tz = {1.0: 3, 1.4: 5, 1.8: 9}[eps]; mz, mze = jack(lambda J: math.log(Z[tz, J].mean()/Z[tz+1, J].mean()))
te = {1.0: 1, 1.4: 1, 1.8: 3}[eps]; ev, eve = jack(lambda J: math.log((E[te, J].mean()-Em[J].mean()**2)/(E[te+1, J].mean()-Em[J].mean()**2)))
mk = brentq(lambda m: math.log(k0(m*rs)/k0(m*(rs+1)))-me, 1e-3, 5)
print("eps=%.1f sweeps=%d replicas=%d | point-to-point rate at r=%d: %.4f(%.4f), document %.4f(%.4f) | zero-momentum mass %.4f(%.4f) | mass from K0 form %.4f | even states %.3f(%.3f) = %.2f masses | box-level mass (O4.md 4.2) %.3f"
      % (eps, it, R, rs, me, mee, doc[0], doc[1], mz, mze, mk, ev, eve, ev/mz, doc[4]))
print("  %s document's flat-layer rate reproduced (4 sd)" % ("PASS" if abs(me-doc[0]) < 4*math.hypot(mee, doc[1]) else "FAIL"))
print("  %s PLANTED 'the point-to-point rate is the mass' rejected (> 5 sd)" % ("PASS" if me-mz > 5*math.hypot(mee, mze) else "FAIL"))
print("  %s PLANTED 'the lowest even state has one mass' rejected (> 5 sd)" % ("PASS" if ev-mz > 5*math.hypot(eve, mze) else "FAIL"))
print("  excess at b=160 over the true mass: %.1f per cent; xi^2/b = %.3f" % (100*(doc[2]-doc[0])/mz, 1/mz**2/160))
