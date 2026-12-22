# floating point checks for TARGET.md: extrapolation lemma, constants for q>=2, photon levels, tube of Theorem A, Ising / 2D gauge / Z2 flows
import numpy as np, math, random
from scipy.special import iv
from scipy.sparse.linalg import LinearOperator, eigsh
from mpmath import mp, mpf, matrix, lu_solve
mp.dps=60
print("== A. Lemma E: |lambda_s(z)| <= |Lagrange_s(m)|, random bases")
random.seed(1); worst=0
for _ in range(400):
    K=random.randint(1,6); S=sorted(random.sample(range(0,25),K)); m=random.randint(25,50)
    z=sorted(random.uniform(0.02,1) for _ in range(K))
    M=matrix(K,K); r=matrix(K,1)
    for i in range(K):
        r[i]=mpf(z[i])**m
        for j in range(K): M[i,j]=mpf(z[i])**S[j]
    lam=lu_solve(M,r)
    for j in range(K):
        l=mpf(1)
        for t in S:
            if t!=S[j]: l*=mpf(m-t)/abs(S[j]-t)
        worst=max(worst,float(abs(lam[j])/l))
print("max |lambda|/|Lagrange| =",worst)
print("== B. constants, q>=2: threshold for E_{q+1}*(largest listed side)")
def Kq(q):
    n=q+1; c=[1]+[0]*n
    for part in range(1,n+1):
        for _ in range(q):
            for x in range(part,n+1): c[x]+=c[x-part]
    return c[n]
def loglam(q,beta,K):
    a=mpf(q)/beta; nn=K-1
    nodes=[(1+a)/2+(1-a)/2*mp.cos(mp.pi*j/(nn-1)) for j in range(nn)] if nn>1 else [mpf(1)]
    allnodes=nodes+[mpf(0)]; tot=mpf(0)
    for s in nodes:
        l=mpf(1)
        for t in allnodes:
            if t!=s: l*=(2-t)/abs(s-t)
        tot+=l
    return tot
for q in (1,2,3):
    K=Kq(q); best=None
    for beta in [q+1+0.25*j for j in range(0,40)]:
        L=loglam(q,mpf(beta),K); A=mpf(2*q*(q+1))**(q+1)*(2*L+1)
        v=float(6*beta*mp.log(A))
        if best is None or v<best[0]: best=(v,beta,float(mp.log10(L)),float(mp.log10(A)))
    Bold=max(q+K-1,8*q); old=6*Bold*(math.log(3)+Bold*math.log(9)+(q+1)*math.log(2*q*(q+1)))
    print("q=%d K=%d best beta=B/c %.2f log10 Lambda %.2f log10 A %.2f  E*M new %.0f old %.0f"%(q,K,best[1],best[2],best[3],best[0],old))
print("K(8)=",Kq(8))
print("== C. photon levels on the unit cube: E_{q+1} (units 1/M)")
def levels(modes,Emax,step=1e-6):
    d={0:1}
    for e in modes:
        ie=round(e/step); nd=dict(d)
        # bosonic mode
        out={}
        for k,v in d.items():
            x=k
            while x<=Emax/step: out[x]=out.get(x,0)+v; x+=ie
        d=out
    return d
R=range(-3,4); km=sorted(2*math.pi*math.sqrt(a*a+b*b+c*c) for a in R for b in R for c in R if (a,b,c)!=(0,0,0)); 
Em=17.0; modes=[k for k in km if k<=Em for _ in (0,1)]
def flux(g2,Emax):
    d={}
    N=8
    for c in (g2/2,2*math.pi**2/g2):
        pass
    r=range(-N,N+1); e1={}
    for a in r:
        for b in r:
            for c in r:
                x=round((a*a+b*b+c*c)*g2/2/1e-6)
                if x<=Emax/1e-6: e1[x]=e1.get(x,0)+1
    m1={}
    for a in r:
        for b in r:
            for c in r:
                x=round((a*a+b*b+c*c)*2*math.pi**2/g2/1e-6)
                if x<=Emax/1e-6: m1[x]=m1.get(x,0)+1
    for k,v in e1.items():
        for l,w in m1.items():
            if k+l<=Emax/1e-6: d[k+l]=d.get(k+l,0)+v*w
    return d
ph=levels(modes,Em)
def conv(a,b,Emax):
    d={}
    for k,v in a.items():
        for l,w in b.items():
            if k+l<=Emax/1e-6: d[k+l]=d.get(k+l,0)+v*w
    return d
def nth(d,q):
    s=0
    for k in sorted(d):
        s+=d[k]
        if s>=q+1: return k*1e-6
    return float('nan')
for name,d in (("no flux",ph),("flux g2=2pi",conv(ph,flux(2*math.pi,Em),Em)),("flux g2=1",conv(ph,flux(1.0,12.0),12.0))):
    print(name,{q:round(nth(d,q),3) for q in (1,2,8,12,13,24,100,1000,10000)})
print("(log q)^{4/3} law (3/4)^{4/3}(30/2pi^2)^{1/3}:",{q:round((0.75)**(4/3)*(30/(2*math.pi**2))**(1/3)*math.log(q)**(4/3),2) for q in (100,1000,10000)})
print("== D. tube of Theorem A: levels of the row transfer operator")
def tube(b,n,g=20,k=4):
    t=np.pi*(np.arange(1,g+1))/(g+1); wt=2/(g+1)*np.sin(t)**2
    J=np.arange(0,min(g,40)); u=iv(J+1,b)/iv(1,b)
    chi=np.array([np.sin((j+1)*t)/np.sin(t) for j in J]); Kmat=np.maximum((u**4)[:,None]*chi,0*chi).T if False else chi.T@((u**4)[:,None]*chi)
    Kmat=np.maximum(Kmat,1e-300); sh=(g,)*n
    D=np.zeros(sh)
    lk=np.log(Kmat); lw=np.log(wt)
    for x in range(n):
        s=[1]*n; s[x]=g; D=D+lw.reshape(s)
        y=(x+1)%n
        if n==2: s2=(g,g); D=D+(lk if x==0 else lk.T).reshape(s2)
        else:
            s=[1]*n; s[x]=g; s[y]=g; D=D+(lk if x<y else lk.T).reshape(s)
    H=np.exp(D/2)
    def mv(v):
        v=v.reshape(sh)*H
        for x in range(n): v=np.moveaxis(np.tensordot(Kmat,v,axes=(1,x)),0,x)
        return (v*H).ravel()
    w=eigsh(LinearOperator((g**n,)*2,matvec=mv,dtype=float),k=k,which='LA',return_eigenvectors=False,tol=1e-9)
    return np.sort(w)[::-1]
for b in (2,6,12,20):
    out=[]
    for n in (2,3,4):
        g=24 if n<4 else 18
        w=tube(b,n,g); out.append("n=%d E2n=%.4f E3n=%.2f"%(n,n*math.log(w[0]/w[1]),n*math.log(w[0]/w[2])))
    print("b=%g "%b,"; ".join(out))
print("== E. 2D Ising, shape (L;2L): P, t_1, t_2 along L=1,2,4..; scaling variable")
def ising(n,K):
    Ks=0.5*math.asinh(1/math.sinh(2*K)); cc=math.cosh(2*K)*math.cosh(2*Ks)
    e=lambda k: math.acosh(max(1,cc-math.cos(k)))
    NS=np.array([e((2*j+1)*math.pi/n) for j in range(n)]); RR=np.array([e(2*math.pi*j/n) for j in range(1,n)]); m=2*(Ks-K)
    return NS,RR,m
def tq(a,n,K):
    NS,RR,m=ising(n,K); E0=-NS.sum()/2; ER=-(RR.sum()+abs(m))/2
    am=abs(m); 
    zNS=0.5*(np.prod(1+np.exp(-a*NS))+np.prod(1-np.exp(-a*NS)))
    al=np.append(RR,am); sg=1 if m<0 else -1
    if abs(m)<1e-13: sg=0
    zR=0.5*(np.prod(1+np.exp(-a*al))+sg*np.prod(1-np.exp(-a*al)))
    x2=math.exp(-a*(ER-E0))*(1 if m<=1e-13 else math.exp(-a*am))
    zR*=math.exp(-a*(ER-E0)); 
    if sg==0: zR=math.exp(-a*(ER-E0))*0.5*np.prod(1+np.exp(-a*al))
    tot=zNS+zR
    return tot,tot-1,tot-1-x2
Kc=0.5*math.log(1+math.sqrt(2))
for f in (0.8,0.97,0.995,1.0,1.005,1.03,1.3):
    r=[]
    for L in (1,2,4,8,16,32,64,128,256):
        z1,t1,t2=tq(L,2*L,f*Kc); z2,_,_=tq(2*L,2*L,f*Kc); r.append((2*math.log(z1)-math.log(z2),t2))
    print("K/Kc=%.3f P:"%f,"%s"%" ".join("%.4g"%x[0] for x in r)," t_2:"," ".join("%.3g"%x[1] for x in r))
print("product critical x massive(0.97): P"," ".join("%.4f"%(sum(2*math.log(tq(L,2*L,f*Kc)[0])-math.log(tq(2*L,2*L,f*Kc)[0]) for f in (1.0,0.97))) for L in (1,2,4,8,16,32,64,128)))
print("== F. 2D gauge theory, heat kernel, P(A)=2logZ(2A)-logZ(4A)")
for name,lev in (("U(1)",[n*n/2 for n in range(-60,61)]),("U(1) theta=pi",[(n-.5)**2/2 for n in range(-60,61)]),("SU(2)",[j*(j+2)/8 for j in range(0,150)])):
    r=[];r2=[]
    for A in (0.05,0.2,0.8,3.2,12.8,51.2):
        x=np.sort(np.exp(-2*A*(np.array(lev)-min(lev))))[::-1]; r.append(2*math.log(x.sum())-math.log((x**2).sum())); r2.append(x[2:].sum())
    print(name,"P"," ".join("%.4g"%v for v in r)," t_2"," ".join("%.3g"%v for v in r2))
