# Numbers of FRAMES.md, section 4: P(angle V_c >= th) after j = 1, 2, 3 nested-midpoint steps, Wilson action, 4D SU(2).
# Elementary functions only: zeta(b-nu)/zeta(b) <= (b/(b-nu))^(3/2) (sqrt(x) e^(-x) I_1(x) increases); directed safety factor 1 + 1e-9 on all sums, 1 + 1e-6 on q.
import numpy as np, time
from cell import *
t0 = time.time(); PLANES = ((1,0),(2,0),(3,0),(2,1),(3,1),(3,2))
def q(j, b, th, planes=PLANES, ys=(5.6,6.2,7.,7.6), **kw):
    w = 0
    for (e,m) in planes:
        r = np.inf
        for y in (ys if j < 3 or ys[0] > 10 else ys[2:]):  
            try: r = min(r, total(j,e,m,b,th,round(y/np.sqrt(b),6),**kw)[0])
            except AssertionError: pass
            CACHE.clear()
        w = max(w, r)
    return w*(1+1e-6)
import json, sys
T = json.load(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'table.json')))
print('one block plaquette, worst of the six planes, q <= 4e-4 wanted')
for j, th, b in T['single']:
    pl = PLANES if j < 3 else ((1,0),(3,0),(3,2)); v = q(j,b,th,pl); print('  j=%d th=%.2f b=%-9d q = %.2e  %s' % (j,th,b,v,'ok' if v <= 4e-4 else 'FAILED'), flush=True); assert v <= 4e-4
print('sets of blocks: q^(1/24) <= 0.01 wanted (four tilings, six planes), P(Y) <= 0.01^|Y|')
for j, th, b in T['sets']:
    pl = PLANES if j < 3 else ((1,0),(3,0)); v = q(j,b,th,pl,(15.8,16.6,17.8)); print('  j=%d th=%.2f b=%-9d q = %.2e  %s' % (j,th,b,v,'ok' if v <= 1e-48 else 'FAILED'), flush=True); assert v <= 1e-48
print('planted, must be refused:')
for j, th, b in ((1,.06,9000),(1,.12,4200),(2,.06,110000),(2,.01,700000)):
    v = q(j,b,th); print('  j=%d th=%.2f b=%d: q = %.1e %s' % (j,th,b,v,'refused' if v > 4e-4 else 'NOT refused')); assert v > 4e-4
C = Cell(2,3,0,.02); L = 4; assert abs((C.W**2).sum()-((2*L*L+1)/(3*L*L))**2) < 1e-12 and abs(C.W.sum()-L*L) < 1e-12
g = np.argwhere(C.R+C.A[C.t] > 0).max(0); print('cell for two steps, plane (3,0): sites up to', g[1:], '(8 x 8 x 4 x 4), plaquettes', nplaq(C))
print('sum of R: ', [[round(float(Cell(j,e,m,.02 if j<3 else .002).R.sum()),1) for (e,m) in PLANES] for j in (1,2,3)]); print('time %.0f s, RESULT OK' % (time.time()-t0))
