# Facts about the random-time bridge used in Theorem 1 (section 2 of FRAMES.md).  Ball arithmetic (python-flint) where marked.
import numpy as np
from flint import arb, ctx
from scipy.special import iv, ive
from scipy.integrate import quad
ctx.prec = 100
print('1. Hartman-Watson mixture: E[tau | phi] = phi/(b sin phi) - (1/b) e^(-b cos phi) int_0^inf e^(-b cosh v)/(cosh v + cos phi) dv')
def dI(r, b, h=1e-4): return (iv(r-2*h,b)-8*iv(r-h,b)+8*iv(r+h,b)-iv(r+2*h,b))/(12*h)
for b in (1.,4.,10.):
    for ph in (.3,1.,2.):
        r = np.arange(1,80); K = (r*iv(r,b)*np.sin(r*ph)/np.sin(ph)).sum(); G = -(dI(r,b)*np.sin(r*ph)/np.sin(ph)).sum()
        f = ph/(b*np.sin(ph))-np.exp(-b*np.cos(ph))/b*quad(lambda v: np.exp(-b*np.cosh(v))/(np.cosh(v)+np.cos(ph)),0,8)[0]
        print('   b=%4.0f phi=%.1f: series %.9f formula %.9f; b/2 e^(b cos phi) = kernel to %.0e' % (b,ph,G/K,f,abs(K/(b/2*np.exp(b*np.cos(ph)))-1))); assert abs(G/K-f) < 2e-7
print('2. Bridge midpoint z = Re(m mid^-1) at fixed time tau on S^3: closed form against direct integration over the group')
def Ez(t, ph):                                               # sums over half-integers and integers
    u = np.arange(0,400)+.5; s = np.arange(1,400); e1, e2 = np.exp(-u*u*t/2), np.exp(-s*s*t/2); c, si = np.cos(ph/2), np.sin(ph/2)
    return np.exp(-t/8)*(e1*(2*u*c*np.sin(u*ph)-si*np.cos(u*ph))).sum()/(2*c*(e2*s*np.sin(s*ph)).sum())
def direct(t, ph, n=160):
    r = np.arange(1,200); p = lambda x: (r*np.exp(-r*r*t/4)*np.sin(np.multiply.outer(x,r))).sum(-1)/np.sin(x)
    th, w = np.polynomial.legendre.leggauss(n); a = (th+1)*np.pi/2; wa = w*np.pi/2   # m = mid (cos a, sin a (cos g along the axis, ...))
    C, S = np.cos(a)[:,None], np.sin(a)[:,None]; cg = th[None,:]
    x1 = np.arccos(np.clip(C*np.cos(ph/2)-S*np.sin(ph/2)*cg,-1,1)); x2 = np.arccos(np.clip(C*np.cos(ph/2)+S*np.sin(ph/2)*cg,-1,1))
    W = p(x1)*p(x2)*S**2*wa[:,None]*w[None,:]; return (W*C).sum()/W.sum()
for t, ph in ((.1,.3),(.5,1.),(2.,.7)): print('   tau=%.1f phi=%.1f: %.9f %.9f' % (t,ph,Ez(t,ph),direct(t,ph))); assert abs(Ez(t,ph)-direct(t,ph)) < 1e-7
print('3. CERTIFIED on [0.25, 2]: 1 - E z <= tau/2 for 0 < phi <= 0.3 (then for all tau > 0, see the two lines after it)')
# with f(phi) = sin(u phi)/phi etc. everything is regular at phi = 0; numerator - (1 - C tau) denominator >= 0
def sinc(x): return x.sinc() if hasattr(x,'sinc') else (x.sin()/x)
def low(tb, pb, N=40, C=arb('0.41')):
    A = B = arb(0); c = (pb/2).cos()
    for k in range(N):
        u = arb(2*k+1)/2; A += (-u*u*tb/2).exp()*(2*u*u*c*sinc(u*pb)-sinc(pb/2)/2*(u*pb).cos()); s = arb(k+1); B += (-s*s*tb/2).exp()*s*s*sinc(s*pb)
    return (-tb/8).exp()*A-2*c*(1-C*tb)*B
def certify(t0, t1, C, pmax=60):
    cnt = 0
    for i in range(pmax):                                    # phi in [i/200, (i+1)/200]
        st = [(arb(t0),arb(t1))]; p = (arb(i)/200).union(arb(i+1)/200)
        while st:
            a, b = st.pop(); cnt += 1
            if low(a.union(b), p, C=arb(C)) > 0: continue
            if float(b-a) < 2e-4: return False, cnt
            m = (a+b)/2; st += [(a,m),(m,b)]
    return True, cnt
r = certify('0.25','2','0.5'); print('   tau in [0.25, 2]: %s (%d boxes)' % r); assert r[0]
p = certify('0.25','0.5','0.36',1); print('   [planted] 0.36 tau on [0.25, 0.5]:', 'NOT refused' if p[0] else 'refused'); assert not p[0]
print('   tau >= 2: E z >= 0 is enough. Numerator terms: u = 1/2 vanishes, 3/2 <= u <= 5 positive, the rest below 1e-9 of the first; min E z on a grid = %.1e' % min(Ez(t,p) for t in np.linspace(2,20,60) for p in np.linspace(.01,.3,8)))
print('   tau <= 0.25: leading image gives 1 - E z <= tau/8 + (tau/(2 phi)) tan(phi/2) <= 0.377 tau, other images below e^(-50); largest (1 - E z)/tau on a grid = %.4f' % max((1-Ez(t,p))/t for t in np.geomspace(.002,.25,30) for p in np.linspace(.01,.3,8)))
