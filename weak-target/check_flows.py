# R_2 flow in 2D Ising; 3D Z2 gauge theory in both phases (dual: twisted 3D Ising); one-site SU(2) torus weight at weak coupling; integer nodes for q=2
import numpy as np, math, itertools, time
from fractions import Fraction
from scipy.sparse.linalg import LinearOperator, eigsh
import importlib.util
def ising(n,K):
    Ks=0.5*math.asinh(1/math.sinh(2*K)); cc=math.cosh(2*K)*math.cosh(2*Ks)
    e=lambda k: math.acosh(max(1,cc-math.cos(k)))
    return np.array([e((2*j+1)*math.pi/n) for j in range(n)]),np.array([e(2*math.pi*j/n) for j in range(1,n)]),2*(Ks-K)
def zt(a,n,K):
    NS,RR,m=ising(n,K); d=(NS.sum()-RR.sum()-abs(m))/2; al=np.append(RR,abs(m)); sg=0 if abs(m)<1e-13 else (1 if m<0 else -1)
    # -1 expanded stably
    A=np.log1p(np.exp(-a*NS)).sum(); B=np.log1p(-np.exp(-a*NS)).sum()
    u=0.5*(math.expm1(A)+math.expm1(B)); v=math.exp(-a*d)*0.5*(np.prod(1+np.exp(-a*al))+sg*np.prod(1-np.exp(-a*al)))
    return u+v   # sum_{i>=2} x_i
Kc=0.5*math.log(1+math.sqrt(2))
print("== 2D Ising, R_2(L;2L)=e_3/x_1^3, L=2..256 and D(L)=4F(L,L)-F(2L,2L)")
for f in (0.8,0.97,0.995,1.0,1.005,1.03,1.3):
    r=[];D=[]
    for L in (2,4,8,16,32,64,128):
        p=[1+zt(k*L,2*L,f*Kc) for k in (1,2,3)]
        r.append((p[0]**3-3*p[0]*p[1]+2*p[2])/6)
        # D via lam1 difference: 4F(L,L)-F(2L,2L), F=a log lam1+log(1+t); crossing-free
        def F(a,n):
            NS,RR,m=ising(n,f*Kc); return a*(n*0.5*math.log(2*math.sinh(2*f*Kc))+NS.sum()/2)+math.log1p(zt(a,n,f*Kc))
        D.append(4*F(L,L)-F(2*L,2*L))
    print("K/Kc=%.3f R_2:"%f," ".join("%.3g"%x for x in r)," D:"," ".join("%.4f"%x for x in D))
print("== 3D Z2 gauge theory: shape (L;2L,2L), L=1,2; levels = even sectors of 4 twisted dual Ising models")
def z2gauge(beta):
    K=-0.5*math.log(math.tanh(beta)); res=[]
    for L in (1,2):
        n=2*L; N=n*n; S=2**N; idx=np.arange(S); sp=[(1-2*((idx>>j)&1)).astype(np.int8) for j in range(N)]
        M=np.array([[math.exp(K),math.exp(-K)],[math.exp(-K),math.exp(K)]])
        alllev=[]; tr2=0.0
        for tx,ty in itertools.product((1,-1),(1,-1)):
            E=np.zeros(S)
            for x in range(n):
                for y in range(n):
                    E+=K*sp[x*n+y]*sp[((x+1)%n)*n+y]*(tx if x==n-1 else 1)+K*sp[x*n+y]*sp[x*n+(y+1)%n]*(ty if y==n-1 else 1)
            H=np.exp(E/2)
            def ap(v,MM):
                v=v.reshape((2,)*N)
                for j in range(N): v=np.moveaxis(np.tensordot(MM,v,axes=(1,j)),0,j)
                return v.ravel()
            def mv(v):
                v=v.ravel(); v=0.5*(v+v[::-1]); w=H*ap(H*v,M); return 0.5*(w+w[::-1])
            if S<=16:
                T=np.array([mv(e) for e in np.eye(S)]); alllev+=list(np.linalg.eigvalsh(T)); 
            else:
                d=H*H; T2=d@ap(d,M*M); TF=d@ap(d,M*M[::-1]); tr2+=0.5*(T2+TF)
                alllev+=list(eigsh(LinearOperator((S,S),matvec=mv,dtype=float),k=12,which='LA',return_eigenvectors=False,tol=1e-8))
        x=np.sort(np.array(alllev))[::-1]; x=x[x>1e-12*x[0]]; x=x/x[0] if L==1 else x
        if L==1: s1=x.sum();s2=(x**2).sum(); y=x
        else:
            s1=tr2/x[0]**2; y=(x/x[0])**2; rem=s1-y.sum(); s2=(y**2).sum(); # remainder bound
            err=rem*y[-1]
        res.append((2*math.log(s1)-math.log(s2), s1-1, s1-y[:4].sum(), 0 if L==1 else err))
    return res
for b in (0.3,0.5,0.7,0.7614,0.82,0.95,1.2):
    r=z2gauge(b); print("beta=%.4f"%b," ".join("L=%d: P=%.4g t_1=%.3g t_4=%.3g (err %.1g)"%((L,)+q) for L,q in zip((1,2),r)))
print("log 4=",math.log(4))
print("== one-site torus SU(2), beta<S>: Gaussian count without zero modes 4.5, prediction 3 - 1/(log beta + c)")
rng=np.random.default_rng(3)
def mul(a,b): return np.stack([a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
def act(U,V): # 1 - tr(UVU^-1V^-1)/2 = 2|u x v|^2
    c=np.cross(U[1:],V[1:],axis=0); return 2*(c**2).sum(0)
nc=3000; t0=time.time()
for beta in (10.,100.,1000.,1e4):
    # start from the flat torus and from the centre, half each
    n=rng.normal(size=(3,nc)); n/=np.linalg.norm(n,axis=0); U=[]
    for m in range(4):
        th=rng.uniform(0,2*np.pi,nc)*(np.arange(nc)%2); U.append(np.concatenate([np.cos(th)[None],np.sin(th)*n]))
    acc=[]
    for sw in range(2500):
        for m in range(4):
            eps=np.exp(rng.uniform(math.log(0.3*beta**-0.5),math.log(2.0),nc)); d=rng.normal(size=(4,nc))*eps; d[0]=1; d/=np.linalg.norm(d,axis=0)
            W=mul(d,U[m]); dS=sum(act(W,U[k])-act(U[m],U[k]) for k in range(4) if k!=m)
            ok=rng.random(nc)<np.exp(-np.clip(beta*dS,-50,50)); U[m]=np.where(ok,W,U[m])
        if sw>=1000 and sw%5==0: acc.append(beta*sum(act(U[i],U[j]) for i in range(4) for j in range(i)).mean())
    print("beta=%g beta<S>=%.3f (halves %.3f %.3f)"%(beta,np.mean(acc),np.mean(acc[:150]),np.mean(acc[150:])))
print("time",round(time.time()-t0))
print("== q=2: integer nodes, exact Lambda at m=2B")
for c in (12,16,24,40):
    B=3*c; a=2*c; nodes=sorted(set(round((a+B)/2+(B-a)/2*math.cos(math.pi*j/8)) for j in range(9)))
    tot=Fraction(0)
    for s in nodes:
        l=Fraction(2*B,s)
        for t in nodes:
            if t!=s: l*=Fraction(2*B-t,abs(s-t))
        tot+=l
    A=1728*(2*tot+1); print("c=%d B=%d nodes %s Lambda %.3g A %.3g log10 A^6 %.1f  E*M %.0f"%(c,B,nodes,float(tot),float(A),6*math.log10(A),18*math.log(A)))
