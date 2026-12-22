# Sanity checks for DERIVATIVE.md (floating point / mpmath; not a proof).
# A: Leibniz identity (3.2) for a toy component integral in physical coordinates, its absolute bound, two plants.
# B: Lemma 3.3 with the new g_m and polynomially growing coupling constants; Hoelder and logarithmic moduli; plant.
import numpy as np, mpmath as mp, random
np.random.seed(7); random.seed(7)
# ---------- A
t=0.30; n=161
C=np.array([[1.0,0.35],[0.35,0.8]]); Ci=np.linalg.inv(C); dC=np.linalg.det(C)
def bump(s):  # smooth profile: 1 for |s|<1/2, 0 for |s|>1
    s=np.abs(s); y=np.clip(2*(1-s),1e-12,1-1e-12); f=np.exp(-1/y); g=np.exp(-1/(1-y)); return np.where(s>=1,0,np.where(s<=.5,1,f/(f+g)))
def factors(u,x1,x2,moving):
    th=t if not moving else t*np.sqrt(60.0/u)       # planted: threshold fixed in Z, not in x
    F1=(x1**3+0.9*x1**2*0.1+0.4*x1**4)*bump(x1/th); F2=(x2**3-0.7*x2**2*0.1+0.3*x2**4)*bump(x2/th)
    q=0.02*x1*x2+0.01*x1                              # ratio exponent, coefficient +u
    return F1,F2,q
def integral(u,moving=False,mode='value'):
    a=9/np.sqrt(u); g=np.linspace(-a,a,1201); x1,x2=np.meshgrid(g,g,indexing='ij'); w=(g[1]-g[0])**2
    Q=Ci[0,0]*x1*x1+2*Ci[0,1]*x1*x2+Ci[1,1]*x2*x2
    pi=(u/(2*np.pi))/np.sqrt(dC)*np.exp(-u*Q/2)
    F1,F2,q=factors(u,x1,x2,moving); h1=np.exp(-u*F1)-1; h2=np.exp(-u*F2)-1; h3=np.exp(u*q)-1
    if mode=='value': return (pi*h1*h2*h3).sum()*w
    G=1/u-Q/2; d1=-F1*np.exp(-u*F1); d2=-F2*np.exp(-u*F2); d3=q*np.exp(u*q)
    if mode=='leib': return (pi*(G*h1*h2*h3+d1*h2*h3+h1*d2*h3+h1*h2*d3)).sum()*w
    if mode=='abs':  return (pi*((1+u*Q/2)*abs(h1*h2*h3)+abs(u*d1*h2*h3)+abs(h1*u*d2*h3)+abs(h1*h2*u*d3))).sum()*w/u
print("A   u      value        dI/du(num)   Leibniz      abs bound    |num-Leib|/|Leib|   planted moving threshold")
okA=True; signed_fail=0
for u in (40.,60.,100.,200.):
    e=1e-3*u; num=(integral(u+e)-integral(u-e))/(2*e); L=integral(u,mode='leib'); B=integral(u,mode='abs'); V=integral(u)
    numm=(integral(u+e,True)-integral(u-e,True))/(2*e); Lm=integral(u,True,'leib')
    r=abs(num-L)/abs(L); rm=abs(numm-Lm)/abs(Lm); okA&= r<1e-4 and abs(L)<=B
    signed_fail+= abs(L)>abs(V)/u
    print("  %5.0f %12.4e %12.4e %12.4e %12.4e %10.1e %20.2e"%(u,V,num,L,B,r,rm))
print("A identity+bound:",okA,"| planted 'derivative <= |signed value|/u' violated in",signed_fail,"of 4")
# ---------- B
mp.mp.dps=80
D=4; wts=[2,4]; L=3
def X(m): return mp.mpf(L)**(m-1)
def bh(m): return 20+mp.mpf(m)*mp.log(L)
def theta(m,R): return bh(m)*mp.e**(-R*X(m)/bh(m))
def rnd(): return mp.mpf(random.uniform(-1,1))
def norm(M): return max(sum(abs(M[i,j]) for i in range(M.rows)) for j in range(M.cols))
def run(N,R,sig,seed):
    random.seed(seed); Km=mp.mpf(64)
    U=[sum(i*theta(i,R) for i in range(m+1,N+1)) for m in range(N+1)]
    Y1=mp.zeros(2,2); Y2=mp.zeros(2,2); A=[]; g=[]
    for m in range(N,0,-1):
        eta=mp.mpf('2e-3'); q=mp.mpf('0.05'); lam=bh(m)**2*mp.mpf(L)**D; s=lam*sig(U[m]) if U[m]>0 else mp.mpf(0)
        BD=mp.matrix([[mp.mpf(L)**(D-wts[0]),0],[rnd()*0.3,mp.mpf(L)**(D-wts[1])]])
        b0=mp.matrix(2,2);b1=mp.matrix(2,2);b2=mp.matrix(2,2);c0=mp.matrix(2,2);c1=mp.matrix(2,2);q0=mp.matrix(2,2);q1=mp.matrix(2,2)
        for M in (b0,b1,b2,c0,c1,q0,q1):
            for i in range(2):
                for j in range(2): M[i,j]=rnd()/2
        ss=min(s,mp.mpf(1)); se=min(s,eta); sq=min(s,q)
        D1=BD+eta*b0+eta*b2*Y1; D2=BD+eta*b0+se*b1+(eta*b2+se*b1)*Y2
        N1=(c0+q*q0*Y1)*D1**-1; N2=(c0+ss*c1+(q*q0+sq*q1)*Y2)*D2**-1
        A.append((D1,D2)); g.append(min(s,1)*4*(1+Km)); Y1,Y2=N1,N2
    P1=mp.eye(2);P2=mp.eye(2)
    for D1,D2 in A: P1=D1*P1; P2=D2*P2
    return norm(P1*P2**-1-mp.eye(2))
lip=lambda s:s
hol=lambda s:s**mp.mpf('0.25')
log9=lambda s:(1/mp.log(1/s+3))**9
log1=lambda s:(1/mp.log(1/s+3))
for name,sig in (("Lipschitz, const bh^2 L^D",lip),("Hoelder 1/4",hol),("log modulus, power 9 > D",log9),("PLANTED log modulus, power 1 < D",log1)):
    print("B",name)
    for R in (200,800,3200):
        print("   R=%5d  |A_N-1| for N=4,7,10,13:"%R," ".join(mp.nstr(max(run(N,mp.mpf(R),sig,k) for k in range(4)),3) for N in (4,7,10,13)))
print("RESULT done")
