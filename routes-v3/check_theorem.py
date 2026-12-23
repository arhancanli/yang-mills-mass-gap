# checks of Theorem 1 (equal volumes) and of the exchange identity on random level sets and exact 2D Ising spectra
import numpy as np, itertools
from math import factorial
rng=np.random.default_rng(1)
def e(q,u):
    c=np.zeros(q+1); c[0]=1
    for x in u: c[1:]+=x*c[:-1].copy()
    return c[q]
bad=0; planted=0
for _ in range(20000):
    Q=rng.integers(1,4); q=2*Q+1; m=rng.integers(2,60); y=rng.random(m)**rng.uniform(.2,6); y=np.minimum(y,1)
    if y.sum()>Q: y*=Q/y.sum()
    y=np.sort(np.append(y,1.0))[::-1]; N=rng.integers(2,12); u=y**N/np.sum(y**N)
    bound=Q*2.0**(-(N-1))/factorial(q); bad+= e(q+1,u)>bound*(1+1e-12); planted+= e(q+1,u)>1e-3*bound
print("e_(q+1) <= Q 2^-(N-1)/q!: violations",bad,"of 20000; planted bound 1000 times smaller caught",planted)
# signed sum with cycle products and error eps: q=3
def signed(rho,k):
    s=0
    for p in itertools.permutations(range(k)):
        seen=set(); pr=1; sg=1
        for i in range(k):
            if i not in seen:
                l=0;j=i
                while j not in seen: seen.add(j); j=p[j]; l+=1
                pr*=rho[l]; sg*=(-1)**(l-1)
        s+=sg*pr
    return s/factorial(k)
b2=0
for _ in range(300):
    y=np.append(1,rng.random(8)); eps=10**rng.uniform(-4,-1); Z={j:(y**j).sum() for j in range(1,5)}
    d={j:rng.uniform(-eps,eps) for j in range(1,5)}
    r={j:Z[j]/Z[1]**j for j in Z}; rr={j:Z[j]*np.exp(d[j])/(Z[1]*np.exp(d[1]))**j for j in Z}
    assert abs(signed(r,4)-e(4,y/y.sum()))<1e-12
    b2+= abs(signed(r,4)-signed(rr,4))>np.exp(8*eps)-1
print("signed sum: Newton identity ok, error bound violated",b2,"of 300")
def confs(w):
    i=np.arange(2**w)[:,None]; return (1-2*((i>>np.arange(w))&1)).astype(float)
def lev(w,K,h):
    s=confs(w); E=np.exp(0.5*K*(s*np.roll(s,-1,1)).sum(1)+0.5*h*s.sum(1)); return np.log(np.clip(np.linalg.eigvalsh(E[:,None]*np.exp(K*(s@s.T))*E[None,:]),1e-280,None))
def F(l,n): m=l[-1]; return n*m+np.log(np.exp(n*(l-m)).sum())
for K,h in ((0.4406868,0),(0.8,0),(0.8,0.0662)):
    L2,L4,L8=lev(2,K,h),lev(4,K,h),lev(8,K,h)
    v=F(L4,4)-F(L8,2); p=lambda l,n:2*F(l,n)-F(l,2*n)
    print("exchange identity K=%.3f h=%.4f: log Z(4x4)-log Z(2x8)=%.10f, -(p(2;8)-p(4;4))/2=%.10f, p(2;8)=%.5f p(4;4)=%.5f"%(K,h,v,-(p(L8,2)-p(L4,4))/2,p(L8,2),p(L4,4)))
# number of repetitions N0 and M for Q=1,2,3
for Q,lt in ((1,-343),(2,-7338),(3,-185106)):
    q=2*Q+1; N0=int(np.ceil(1+(-lt+np.log10(2*Q/factorial(q)))/np.log10(2))); print("Q=%d N0=%d M=%d"%(Q,N0,int(np.ceil(N0**.25-1e-9))))
