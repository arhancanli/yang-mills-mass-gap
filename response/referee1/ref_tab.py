# Referee: table entries belonging to Theorems C, L and Lemma T; arithmetic of sections 7 and 8. Own code (no import from ../).
import numpy as np, time
from scipy.optimize import brentq
from scipy.linalg import eigh_tridiagonal
t0=time.time(); P0,P1=1/92,1/46
def om(m2,T,g=1.):
    k=np.pi*np.arange(2*T)/T; l=2-2*np.cos(k); d=g*(l[:,None,None]+l[:,None]+l).ravel()+m2; return np.arccosh(1+d/2)     # cosh w = 1 + d/2
lz=lambda n,w:-np.log(-np.expm1(-n*w)).sum(); P=lambda n,w:2*lz(n,w)-lz(2*n,w); c2=lambda n,w:(1/np.tanh(n*w/2)/np.sinh(w)).mean()/2
print("free field: T, m2(P=1/92), delta to 1/46 in 2log(1+t), cos response/bound, d (gradient, m2 from P=1/92; and at fixed m2 -> d on the gradient part only), quartic dlogP/dlam with 3*16T^4 and with 3*16T^4/2")
for T in (2,4,8,16):
    m=np.exp(brentq(lambda x:P(T,om(np.exp(x),T))-P0,-9,8)); f=lambda d:2*lz(T,om(m-d,T))-P1; de=brentq(f,0,m*(1-1e-9)); a,b=c2(T,om(m,T)),c2(2*T,om(m,T))
    g=brentq(lambda d:2*lz(T,om(m*(1-d),T,1-d))-P1,0,.9); f2=lambda d:2*lz(T,om(m,T,1-d))-P1; g2=brentq(f2,0,1) if f2(1)>0 else np.nan
    q=3*16*T**4*(b*b-a*a)/P(T,om(m,T))
    print(f" {T:2d} {m:.4f} {de:.4f} {2*(np.exp(-b/2)-np.exp(-a/2))/(a-b):.3f}  {g:.3f} {g2:.3f}  {q:.3f} {q/2:.3f}   lightest energy {om(m,T).min():.3f}")
# prefactor of the quartic term on an exactly solvable system: ONE site, d=1+0, T=3: kernel matrix on a grid
T=3; m=.7; x=np.linspace(-9,9,721); h=x[1]-x[0]
def P1s(l):
    v=(m*x*x/2+l*x**4)/2; K=np.exp(-v[:,None]-v[None]-(x[:,None]-x)**2/2)*h; e=np.linalg.eigvalsh(K); return 2*np.log((e**T).sum())-np.log((e**(2*T)).sum())
w=np.arccosh(1+m/2); a,b=[1/np.tanh(n*w/2)/np.sinh(w)/2 for n in (T,2*T)]
print("quartic prefactor, one site T=3: numerical dP/dlam %.6f; 3*(2T)(c2^2-c1^2) = %.6f; with the printed extra 1/2: %.6f"%((P1s(1e-4)-P1s(-0e-4)*1)/1e-4*0+(-3*P1s(0)+4*P1s(5e-5)-P1s(1e-4))/1e-4,3*2*T*(b*b-a*a),3*T*(b*b-a*a)))
# double well in one variable: H = p^2/2 + (x^2-mu)^2/2 + 0.02x, v = -0.08x
def well(mu,X=5.5,M=22001):
    x=np.linspace(-X,X,M); h=x[1]-x[0]; U=(x*x-mu)**2/2+.02*x; v=-.08*x
    e,f=eigh_tridiagonal(1/h**2+U,np.full(M-1,-.5/h**2),select='i',select_range=(0,5)); nu=f[:,0]**2; E=e-e[0]; vb=v-(v*nu).sum(); Ep=(vb[:,None]*f**2).sum(0)
    cl=lambda q:np.concatenate([[0],np.cumsum((q[1:]+q[:-1])/2)])*h; cr=lambda q:-cl(q[::-1])[::-1]
    mid=np.argmax(np.minimum(np.cumsum(nu),1-np.cumsum(nu))); fl=lambda q:np.where(np.arange(M)<=mid,cl(q),cr(q))
    ok=nu>1e-280; n=np.where(ok,nu,1); gp=-2*fl(vb*nu)/n; gp[~ok]=0; g=cl(gp); g-=(g*nu).sum(); A=2*fl(g*nu)/n; W1=-np.gradient(np.log(n),h); S=2*g+W1*A
    out=[]
    for cut in (1e-3,1e-6,1e-12): out.append(2*np.abs(S[nu>cut*nu.max()]).max())
    r=f[:,1]/np.sqrt(n); idt=-(S*np.gradient(r,h)**2*nu)[nu>1e-14*nu.max()].sum()
    return np.abs(Ep[1:]/E[1:]).max(),out,Ep[1],idt,E[1]
for mu in (2,3,4): r=well(mu); print("double well mu=%d: max|E'|/E %.3f; 2sup|S| over nu>1e-3, 1e-6, 1e-12 of max: %s; E1' %.4f identity %.4f; E1 %.4f"%(mu,r[0],np.round(r[1],1),r[2],r[3],r[4]))
# Theorem L over a FINITE step, one variable: U = x^2/2 + .3 log cosh(1.5x), v = a cos(x+.4); kappa, tau over the path and over nu>1e-12
def th(a):
    X,M=7.,14001; x=np.linspace(-X,X,M); h=x[1]-x[0]; ka=9;ta=0;En=[]
    for s in np.linspace(0,1,6):
        U=x*x/2+.3*np.logaddexp(1.5*x,-1.5*x)+s*a*np.cos(x+.4); e,f=eigh_tridiagonal(1/h**2+U,np.full(M-1,-.5/h**2),select='i',select_range=(0,6)); En.append(e[1:]-e[0]); p=np.abs(f[:,0])
        # u=W'/2=-(log psi0)' solves u'=u^2-2(U-E0): u'' and u''' algebraically -> no numerical differentiation
        ok=(p>1e-6*p.max()); u=-np.gradient(np.log(np.maximum(p,1e-200)),h); d1=u*u-2*(U-e[0]); Up=x+.45*np.tanh(1.5*x)-s*a*np.sin(x+.4); d2=2*u*d1-2*Up
        ka=min(ka,d1[ok].min()); ta=max(ta,np.abs(d2[ok]).max())
    return np.abs(np.log(En[-1]/En[0])).max(),a/(2*ka**2)+1.5*a*ta/ka**3,ka,ta
for a in (.1,.2,.4): print("Theorem L, finite step a=%.1f: max|log E'/E| %.4f <= eps_rel %.4f (kappa %.3f tau %.3f)"%((a,)+th(a)))
# Ising, ring of 10, T=5: tolerance and C. Transfer matrix split the other way: A^{1/2} e^{v} A^{1/2}, A = time coupling
def sp(w): return 1-2*((np.arange(2**w)[:,None]>>np.arange(w))&1).astype(float)
def spec(w,K,Kt,v,vec=False):
    a=np.array([[np.exp(Kt/1),np.exp(-Kt)],[np.exp(-Kt),np.exp(Kt)]]); l,f=np.linalg.eigh(a); r=(f*np.sqrt(l))@f.T; R=np.ones((1,1))
    for _ in range(w): R=np.kron(R,r)
    M=(R*np.exp(v-v.max()))@R
    if vec: e,f=np.linalg.eigh(M); return e[::-1]/e[-1],f[:,::-1],R
    e=np.linalg.eigvalsh(M)[::-1]; return e/e[0]
def Pi(L,x): t=lambda n:np.log1p((np.clip(x[1:],0,None)**n).sum()); return 2*t(L)-t(2*L)
w=10;L=5; s=sp(w); o={'nn':(s*np.roll(s,-1,1)).sum(1),'nnn':(s*np.roll(s,-2,1)).sum(1),'four':(s*np.roll(s,-1,1)*np.roll(s,-2,1)*np.roll(s,-3,1)).sum(1)}
K=brentq(lambda K:Pi(L,spec(w,K,K,K*o['nn']))-.029,.2,.27,xtol=1e-7); x,f,R=spec(w,K,K,K*o['nn'],True); E=-np.log(np.clip(x,1e-300,None))
print("Ising w=10: K(P=0.029)=%.4f E1=%.3f"%(K,E[1])); ev=np.exp(K*o['nn']-(K*o['nn']).max()); g=R@f
for nm in ('nn','nnn','four'):
    z=(g**2*(ev*o[nm])[:,None]).sum(0)/(g**2*ev[:,None]).sum(0); dE=-(z-z[0]); C=np.abs(dE[1:]/E[1:]); C3=C[E[1:]<3*E[1]].max()
    F=lambda d:Pi(L,spec(w,K,K,K*o['nn']+d*o[nm]))-.058; tl=min(abs(brentq(F,0,sg*b,xtol=1e-5)) for sg,b in ((1,.35),(-1,.9)) if F(sg*b)>0)
    print("  %s: tolerance %.4f; C over E<3E1 %.2f, over all states with E<40: %.2f"%(nm,tl,C3,C[E[1:]<40].max()))
F=lambda d:Pi(L,spec(w,K+d,K+d,(K+d)*o['nn']))-.058; print("  NN both directions: coupling change %.4f = half oscillation per site %.4f"%((lambda z:(z,2*z))(brentq(F,0,.1,xtol=1e-6))))
for K_ in (.2875,.4):
    r=[]
    for w in (4,6,8,10):
        s=sp(w); q=(s*np.roll(s,-1,1)).sum(1); x,f,R=spec(w,K_,K_,K_*q,True); g=R@f; ev=np.exp(K_*q-(K_*q).max()); z=(g[:,:2]**2*(ev*q)[:,None]).sum(0)/(g[:,:2]**2*ev[:,None]).sum(0); r.append(abs(z[1]-z[0])/-np.log(x[1]))
    print("  volume, K=%.4f, nearest neighbours, w=4,6,8,10: "%K_+" ".join("%.2f"%z for z in r))
# sections 7, 8
inv=brentq(lambda t:2*np.log1p(t)-np.log1p(t*t)-P0,0,.9)
for T,sl in ((2,7),(3,14),(4,18)):
    r=[np.log(np.expm1(p/2)/inv) for p in (P1,.058)]; print("T=%d: K eps %s | sup, plaquette %s | one-link rms %s | b shift %s"%(T,np.round([z/T for z in r],3),np.round([6*z/sl for z in r],3),np.round([1.9/2.3*z/sl for z in r],3),np.round([z/sl for z in r],3)))
s0=3*np.pi**2/11; print("one loop 3pi^2/11=%.4f; allowed per step %.4f in b, per sub-step %.4f; factors b*phi/allowed:"%(s0,.2575-np.log(2)/4.0376,(.2575-np.log(2)/4.0376)/4),[round(b*p/((.2575-np.log(2)/4.0376)/4),1) for b,p in ((2.3,.123),(10,.025),(20,.017),(40,.013))])
print("time %.0f s"%(time.time()-t0))
