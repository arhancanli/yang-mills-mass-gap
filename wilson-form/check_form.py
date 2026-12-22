"""Checks for WILSON_FORM.md (floating point, one program). Sections A-H. Each section has a planted wrong statement that must be caught."""
import numpy as np, time
from scipy.special import ive, iv, jn_zeros
from scipy.optimize import milp, LinearConstraint, Bounds, brentq
from scipy.linalg import eigh_tridiagonal
rng=np.random.default_rng(7); t0=time.time(); bad=0
def rep(name,ok,extra=''):
    global bad
    if not ok: bad+=1
    print(('OK   ' if ok else 'FAIL ')+name+('  '+extra if extra else ''))
r=lambda x: ive(2,x)/ive(1,x) if x>1e-7 else x/4
lw=lambda x: np.log(2*ive(1,x)/x)+x if x>1e-6 else x*x/8
def sph(n,D=4):
    v=rng.normal(size=(n,D)); return v/np.linalg.norm(v,axis=1)[:,None]

print('A. one plaquette: law of y=phi_P(s), density y^(3a/2-1)(1-y^a)^(1/2), a=1/P; log-concave iff P <= (7+2 sqrt 10)/9')
def maxsecond(P):
    a=1/P; u=np.linspace(1e-6,1-1e-6,400001)
    return -np.min(1.5*a-1+0.5*a*u*(u-(1-a))/(1-u)**2)      # sign of y^2 (log density)''
Pc=(7+2*np.sqrt(10))/9
rep('threshold %.5f: concave just below, not just above'%Pc, maxsecond(Pc-1e-3)<0<maxsecond(Pc+1e-3))
rep('PLANTED "log-concave up to P=3/2" is caught', maxsecond(1.495)>0)
th=np.linspace(0,np.pi,200001); hw=np.sin(th)**2; hw/=hw.sum(); s=np.cos(th)
def mean_var(P,B,c=1):
    y=((1+s)/2)**P; w=hw*np.exp(c*B*(y-1)); w/=w.sum(); m=(w*y).sum(); return m,(w*(y-m)**2).sum()
print('   sup over B of  B Var/(mean - Haar mean), one plaquette:',end=' ')
rat={}
for P in [1,1.1,1.5,2,3,5,8,16]:
    m0=(hw*((1+s)/2)**P).sum(); rat[P]=max(B*mean_var(P,B)[1]/(mean_var(P,B)[0]-m0) for B in np.concatenate([[.02,.1],np.arange(.5,30,.5)])); print('P=%g:%.4f'%(P,rat[P]),end=' ')
print(); rep('ratio <= 1 for P=1 and > 1 for every P > 1 tested', rat[1]<=1+1e-7 and all(rat[P]>1+1e-5 for P in rat if P>1))

print('B. one link, six staples: number of separate maxima found by ascent from 60 random starts')
def ascend(grad,x,steps=700,h=0.15):
    for _ in range(steps):
        g=grad(x); g=g-(g*x).sum(1)[:,None]*x; x=x+h*g; x/=np.linalg.norm(x,axis=1)[:,None]
    return x
def nmax(V,P):
    g=lambda x:(P/2*((1+np.clip(x@V.T,-1,1))/2)**(P-1))@V
    X=ascend(g,sph(60)); 
    val=(((1+X@V.T)/2)**P).sum(1); c=[]
    for x in X:
        if all(np.linalg.norm(x-y)>1e-2 for y in c): c.append(x)
    return len(c),np.round(sorted(set(np.round(val,4))),4)
e=np.eye(4); V33=np.array([e[0]]*3+[-e[0]]*3)
res=[nmax(sph(6),1)[0] for _ in range(20)]; rep('P=1: one maximum in 20 random environments', max(res)==1)
rep('P=2,3,5: two maxima for staples (1,1,1,-1,-1,-1)', all(nmax(V33,P)[0]==2 for P in (2,3,5)))
fr=[sum(nmax(sph(6),P)[0]>1 for _ in range(40)) for P in (2,5,12)]; print('   random environments (of 40) with more than one maximum, P=2,5,12:',fr)
rep('PLANTED "P=2 has one maximum in every environment" is caught', nmax(V33,2)[0]>1)
# SU(N): F(U)=Re(e^{i pi/N} tr U): 1 and exp(-2 pi i/N) are both global maxima; Hessian in su(N) = -cos(pi/N)|X|^2
rep('SU(N), N=3..8: centre elements 1 and exp(-2 pi i/N) give equal values with negative definite Hessian', all(abs(np.cos(np.pi/N)-np.cos(np.pi/N-2*np.pi/N))<1e-12 and np.cos(np.pi/N)>0 for N in range(3,9)))

print('C. Poincare constant of density exp(k s) on S^3 (theorem: >= 3 for every k)')
def gap(U_of,l,N=4000):
    # -(e^{-W} f')' e^{W} + l(l+1)/sin^2 f on (0,pi), e^{-W}=sin^2 e^{F}; symmetric finite differences at midpoints
    h=np.pi/N; x=(np.arange(N)+.5)*h; xf=np.arange(1,N)*h; F=U_of(x); Ff=U_of(xf)
    w=2*np.log(np.sin(x))+F; wf=2*np.log(np.sin(xf))+Ff
    off=-np.exp(wf-(w[:-1]+w[1:])/2)/h**2; d=np.zeros(N); d[:-1]+=np.exp(wf-w[:-1])/h**2; d[1:]+=np.exp(wf-w[1:])/h**2; d+=l*(l+1)/np.sin(x)**2
    ev=eigh_tridiagonal(d,off,select='i',select_range=(0,1))[0]; return ev[1] if l==0 else ev[0]
G=[(k,gap(lambda x:k*np.cos(x),0),gap(lambda x:k*np.cos(x),1)) for k in (0,.5,1,2,5,13.8,40)]
print('   k: radial, l=1 :','  '.join('%g: %.3f %.3f'%g for g in G))
rep('minimum over k is 3, at k=0', min(min(g[1:]) for g in G)>3-1e-4)
rep('PLANTED "gap >= 3.2 for all k" is caught', min(min(g[1:]) for g in G)<3.2)
D2=[(B,gap(lambda x:3*B*(((1+np.cos(x))/2)**2+((1-np.cos(x))/2)**2),0)) for B in (2,6,10,14)]
print('   P=2, staples 3 x 1 and 3 x (-1): gap at B =','  '.join('%g: %.2e'%g for g in D2)); sl=np.log(D2[2][1]/D2[3][1])/4
rep('P=2: exponentially small gap, rate per B near 3(1-1/2)=1.5', 1.1<sl<1.6,'rate %.3f'%sl)

print("   [t=%.0f]"%(time.time()-t0)); print('D. stars: centre link + m neighbours, each pair in one plaquette; G(x)=h1.x+sum |h_j + M_j x|')
def starmax(h1,A,c):   # psi_j = sqrt(c_j+2 a_j.x)
    g=lambda x: h1+(1/np.sqrt(np.maximum(c+2*x@A.T,1e-12)))@A
    X=ascend(g,sph(60,A.shape[1]),2500,0.08); u=[]
    for x in X:
        if all(np.linalg.norm(x-y)>3e-2 for y in u): u.append(x)
    return u
def rndstar(m,D=4,special=False):
    H=sph(m,D)*rng.uniform(.3,5,(m,1)); c=1+(H**2).sum(1)
    h1=-(H/np.sqrt(c)[:,None]).sum(0) if special else sph(1,D)[0]*rng.uniform(0,6-m)
    return h1,H,c
ok=True
for _ in range(12): ok&=len(starmax(*rndstar(1)))==1 and len(starmax(*rndstar(2)))==1
rep('SU(2): random stars with m=1,2 have one maximum',ok)
# degenerate critical choice for m=2: maxima form one circle -> connected; test by linking
u=np.array(starmax(*rndstar(2,special=True))); 
lk=[0]; rest=list(range(1,len(u)))
while True:
    n=[j for j in rest if min(np.linalg.norm(u[j]-u[i]) for i in lk)<0.9]
    if not n: break
    lk+=n; rest=[j for j in rest if j not in n]
rep('m=2, critical environment: maxima form one connected family (circle)',not rest,'%d points'%len(u))
rep('m=3, critical environment: exactly two maxima', len(starmax(*rndstar(3,special=True)))==2)
rep('U(1), m=1, critical environment: two maxima', len(starmax(*rndstar(1,D=2,special=True)))==2)
rep('PLANTED "stars with m=3 always have one maximum" is caught', len(starmax(*rndstar(3,special=True)))>1)

print("   [t=%.0f]"%(time.time()-t0)); print('E. Bessel inequalities and the bounds r(b) <= u <= r(6b)')
x=np.linspace(.01,60,6000); R=np.array([r(v) for v in x]); rp=1-3*R/x-R**2
rep('r increasing, x r\' <= r, r >= 1-3/(2x)', (rp>0).all() and (x*rp<=R+1e-12).all() and (R>=1-1.5/x).all())
t=np.linspace(0.01,36,3000); 
rep('t -> sqrt(t) r(b sqrt t) concave, b=.5,2.3,8', all((np.diff([np.sqrt(v)*r(b*np.sqrt(v)) for v in t],2)<1e-12).all() for b in (.5,2.3,8)))
rep('I_(n+1)/I_n increasing, n=1..8', all((np.diff(ive(n+1,x)/ive(n,x))>-1e-13).all() for n in range(1,9)))
z=jn_zeros(1,20000); rep('product formula 2 I_1(x)/x = prod(1+x^2/j_k^2) at x=3', abs(np.log1p(9/z**2).sum()-lw(3))<1e-3)
mc={2.1:.5376,2.2:.5700,2.3:.6021,2.4:.6320}
rep('Monte Carlo means lie between the bounds', all(r(b)<v<r(6*b) for b,v in mc.items()))
rep('PLANTED "u <= r(3b/2)" is caught by the same data', any(v>r(1.5*b) for b,v in mc.items()))
ks=np.exp(np.linspace(np.log(1e-3),np.log(400),4000)); rk=ive(2,ks)/ive(1,ks); en=ks*rk-(np.log(2*ive(1,ks)/ks)+ks)
MF=lambda b,d=4:((d-1)*b*rk**2+(d-1)*(d-2)/2*b*rk**4-(d-1)*en)
def J(b,d=4):
    q=d*(d-1)/2; n=2*(d-1); Fl=max(q*lw(b),MF(b,d).max()); hs=np.exp(np.linspace(-3,5,300))
    up=min([(((d-1)*lw(d/2*(b+h)))-Fl)/(q*h) for h in hs]); nb=n*(n-2)
    g=lambda t:np.sqrt(t)*r(b*np.sqrt(t)); up=min(up,brentq(lambda u:n*u-g(n+nb+n*u),0,1)); return up-r(b),up
bs=np.arange(.05,12,.05); Js=np.array([J(b)[0] for b in bs]); i=Js.argmax()
print('   d=4: bound on the jump, max %.4f at b=%.2f;  b=1:%.3f 2.3:%.3f 4:%.3f 10:%.3f;  max of b*J up to 12: %.3f'%(Js[i],bs[i],J(1)[0],J(2.3)[0],J(4)[0],J(10)[0],(bs*Js).max()))
J5=[J(b,5)[0] for b in bs]; print('   d=5: max %.4f; at b=1.63: %.3f'%(max(J5),J(1.63,5)[0]))
g=[rk[MF(b).argmax()] for b in np.arange(1.5,2,.005)]; k=int(np.argmax(np.diff(g))); print('   axial mean field (d=4) jumps at b=%.3f from %.3f to %.3f'%(1.5+.005*(k+1),g[k],g[k+1]))
rep('mean field has a first-order jump for the Wilson action (its maximiser is not unique)', np.diff(g).max()>.3)

print('F. zeros in b')
gl,gw=np.polynomial.legendre.leggauss(400); thq=(gl+1)*np.pi/2; wq=gw*np.pi/2*np.sin(thq)**2*2/np.pi; cq=np.cos(thq)
w1=lambda zz:(wq*np.exp(zz*cq)).sum()
def Z2(b,h=1.0):   # two links in one plaquette, both with field h e: int dn e^{b h c} w(b sqrt(1+h^2+2 h c))
    rho=np.sqrt(1+h*h+2*h*cq); y=b*rho; return (wq*np.exp(b*h*cq)*2*iv(1,y)/y).sum()
def newton(f,z):
    for _ in range(60):
        d=1e-6; fz=f(z); dz=fz*2*d/(f(z+d)-f(z-d)); 
        if abs(dz)>1: dz/=abs(dz)
        z=z-dz
        if abs(dz)<1e-12: break
    return z,abs(f(z))/f(abs(z.real)+.1).real
zs=[newton(w1,complex(a,c)) for a in (-.6,.4) for c in (3.5,7,10)]; rep('one link: all zeros found are imaginary, first at 3.8317 i/rho', all(abs(q[0].real)<1e-7 for q in zs) and min(abs(q[0].imag) for q in zs)>3.83)
zz=[newton(Z2,complex(a,c)) for a in (.2,.8) for c in np.arange(1.5,9,.75)]; zz=sorted({(round(q[0].real,4),round(abs(q[0].imag),4)) for q in zz if q[1]<1e-8}); print('   two links, fields 1: zeros',zz[:4])
rep('two links: zeros off the imaginary axis (PLANTED "imaginary for two links" is caught)', any(abs(q[0])>.01 for q in zz))

print("   [t=%.0f]"%(time.time()-t0)); print('G. exact small systems: 3-cube (6 plaquettes), Z=sum_j d^2 (a_j/d)^6')
dd=np.arange(1,31)[:,None]; CH=np.sin(dd*thq)/np.sin(thq)/dd       # chi_j/d at the Gauss nodes
def cube(P,B): return np.log((dd[:,0]**2*(CH@(wq*np.exp(B*(((1+cq)/2)**P-1))))**6).sum())+6*B
def cubem(P,B,d=1e-3): return (cube(P,B+d)-cube(P,B-d))/(12*d), (cube(P,B+d)-2*cube(P,B)+cube(P,B-d))/(6*d*d)
ok=True; mx=0
for b in (.3,1,2,3,5,8):
    m,v=cubem(1,2*b); u=2*m-1; ok&= r(b)-1e-6<=u<=r(2*b)+1e-6; mx=max(mx,b*4*v/u)
rep('cube, P=1: r(b) <= u <= r(2b)',ok,'max of d log u/d log b = %.3f'%mx)
print('   cube: max over B of B Var/(6(mean-Haar mean)):',end=' ')
for P in (1,2,3,5,8,16):
    m0=(wq*((1+cq)/2)**P).sum(); print('P=%d: %.2f'%(P,max(B*cubem(P,B)[1]/(cubem(P,B)[0]-m0) for B in np.arange(.5,9,.25))),end='  ')
print()

print("   [t=%.0f]"%(time.time()-t0)); print('H. a set M of links that meets every plaquette of Z^4 exactly once')
def cover(L,d):
    V=L**d; X=np.array(np.unravel_index(np.arange(V),(L,)*d)).T; idx=lambda x:np.ravel_multi_index(tuple(np.mod(x,L)),(L,)*d); rows=[]
    for v in range(V):
        for m in range(d):
            for n in range(m+1,d):
                a=np.zeros(d*V); em=np.eye(d,dtype=int)[m]; en_=np.eye(d,dtype=int)[n]
                for (y,k) in ((X[v],m),(X[v]+en_,m),(X[v],n),(X[v]+em,n)): a[d*idx(y)+k]+=1
                rows.append(a)
    A=np.unique(np.array(rows),axis=0); q=milp(np.zeros(d*V),constraints=LinearConstraint(A,1,1),integrality=np.ones(d*V),bounds=Bounds(0,1),options=dict(time_limit=8)); return None if q.x is None else (np.abs(A@np.round(q.x)-1).max(),int(round(q.x.sum())),V,q.x.round().astype(int).reshape(V,d))
for (L,d) in ((2,3),(2,4),(4,3)):
    c=cover(L,d); print('   L=%d d=%d:'%(L,d),'none' if c is None else 'exists, defect %g, links %d, sites %d'%c[:3])
    if (L,d)==(2,4): print('   directions chosen at the 16 sites x1x2x3x4 (binary order):',['+'.join(str(m+1) for m in range(4) if q[m]) or '-' for q in c[3]])
print('RESULT %s  failures=%d  time %.0f s'%('OK' if bad==0 else 'FAILED',bad,time.time()-t0))
