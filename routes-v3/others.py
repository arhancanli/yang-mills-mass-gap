# routes-v3, directions 2 (box size complex), 4 (random plaquette times), 5 (entropy of patches), 6 (copies on the diagonal)
import numpy as np, time
from scipy.special import ive
from scipy.optimize import nnls
t0=time.time()
def confs(w):
    i=np.arange(2**w)[:,None]; return (1-2*((i>>np.arange(w))&1)).astype(float)
def ising(w,K,h=0.0):
    s=confs(w); v=np.exp(0.5*K*(s*np.roll(s,-1,1)).sum(1)+0.5*h*s.sum(1))
    T=v[:,None]*np.exp(K*(s@s.T))*v[None,:]; return T/np.linalg.eigvalsh(T)[-1]
print("== B. continuation from boxes R<=R1 to R0=r*R1 of a function bounded by 1 in the sector |arg R|<h: needed log(1/error) at R<=R1 for 0.05 at R0")
om=lambda r,h: 2/np.pi*np.arctan(1/np.sqrt(r**(np.pi/h)-1))
for name,h in (("particles h=pi/2",np.pi/2),("strings h=pi/4",np.pi/4),("phases h=pi/8 (proved)",np.pi/8)):
    print("%-24s"%name," ".join("r=%.2f: %.1f"%(r,np.log(20)/om(r,h)) for r in (1.1,1.5,2,4,10)))
print("available, one-instanton accuracy (R1 Lambda)^(22/3), R0 Lambda=1:"," ".join("r=%.2f: %.1f"%(r,22/3*np.log(r)) for r in (1.1,1.5,2,4,10)))
print("== D. is the plaquette weight a mixture of heat kernels at random times? best sup error of g_n=E exp(-(n^2-1)tau/2), n<=12")
th=(np.arange(20000)+.5)*np.pi/20000; tau=np.concatenate([[0],np.logspace(-4,2.5,1500)]); n=np.arange(1,13)
A=np.exp(-np.outer(n**2-1,tau)/2)
def g(b,phi):
    w=np.exp(b*(phi-phi.max()))*np.sin(th); c=np.array([(w*np.sin(k*th)).sum()/k for k in n]); return c/c[0]
def fit(y):
    W=np.where(n==1,1e3,1.0)/np.maximum(np.abs(y),1e-13)
    x,_=nnls(A*W[:,None],y*W,maxiter=20000); r=(A@x-y)/np.maximum(np.abs(y),1e-13); return np.abs(r[y>1e-9]).max() if (y>1e-9).any() else np.nan,x
s=np.cos(th)
for b in (0.5,2.3,6.0,12.0):
    out=[]
    for P in (1,2,3,4,8):
        y=g(b,(2.0/P)*((1+s)/2)**P); e,x=fit(y); out.append("P=%d: err %.1e min g=%.1e"%(P,e,y.min()))
        if P==1: m=(tau*x).sum(); sd=np.sqrt((tau**2*x).sum()-m*m)
    print("b=%.1f "%b," | ".join(out)," || Wilson: b*mean tau=%.3f, rel. width=%.3f (0.577/sqrt b=%.3f)"%(b*m,sd/m,0.577/b**.5),flush=True)
print("== D2. pattern filter: P for a chain of N SU(2) rotors? one rotor, n steps: Wilson against heat kernel at the mean time")
for b in (1.0,2.3,6.0):
    k=np.arange(1,60); gw=ive(k,b)/ive(1,b); y=gw[:12]; e,x=fit(y); m=(tau*x).sum(); gh=np.exp(-(k**2-1)*m/2)
    P=lambda gg,nn: 2*np.log((k**2*gg**nn).sum())-np.log((k**2*gg**(2*nn)).sum())
    print("b=%.1f"%b," ".join("n=%d: %.4f/%.4f"%(nn,P(gw,nn),P(gh,nn)) for nn in (1,2,4,8)))
print("== E. P=Renyi-2 entropy, S1=entropy, patch bound B(l), ring of 10, time 5")
def ent(rho,keep,w):
    keep=list(keep); rest=[i for i in range(w) if i not in keep]
    R=rho.reshape([2]*(2*w)); ax=lambda i:w-1-i
    p=[ax(i) for i in keep]+[ax(i) for i in rest]; R=R.transpose(p+[w+q for q in p]); a=2**len(keep); c=2**len(rest)
    R=np.einsum('ijkj->ik',R.reshape(a,c,a,c)) if c>1 else R.reshape(a,a)
    e=np.linalg.eigvalsh(R); e=e[e>1e-15]; return float(-(e*np.log(e)).sum())
w=10
for K,h in ((0.2,0),(0.25,0),(0.3,0),(0.4406868,0),(0.8,0),(0.8,0.0523)):
    M=np.linalg.matrix_power(ising(w,K,h),5); rho=M/np.trace(M); P=-np.log((rho*rho.T).sum())
    S={l:ent(rho,range(l),w) for l in range(1,10)}; S1=ent(rho,range(w),w); B=[]
    for l in range(1,5):
        gap=[i for i in range(2*l+1) if i!=l]; B.append(S[l]+(w-l-1)*(S[l+1]-S[l])+ent(rho,range(2*l+1),w)-ent(rho,gap,w) )
    print("K=%.3f h=%.3f P=%.4f S1=%.4f B(l=1..4)="%(K,h,P,S1)," ".join("%.4f"%x for x in B),flush=True)
print("== F. two copies at half coupling restricted to coincidence: P(K) against 2P(K/2)")
for wd,T in ((6,3),(8,4),(10,5)):
    out=[]
    for K in (0.3,0.6,0.8):
        q=[]
        for kk in (K,K/2):
            M=np.linalg.matrix_power(ising(wd,kk),T); q.append(2*np.log(np.trace(M))-np.log((M*M.T).sum()))
        out.append("K=%.1f: %.4f / %.4f"%(K,q[0],2*q[1]))
    print("Ising ring %d, T=%d: "%(wd,T)," | ".join(out))
k=np.arange(1,400)
def Pr(b,nn): gg=ive(k,b)/ive(1,b); return 2*np.log((k**2*gg**nn).sum())-np.log((k**2*gg**(2*nn)).sum())
print("one SU(2) plaquette rotor, n=2:"," | ".join("b=%g: %.3f / %.3f"%(b,Pr(b,2),2*Pr(b/2,2)) for b in (1,4,16,64)))
print("time %.0fs"%(time.time()-t0))
