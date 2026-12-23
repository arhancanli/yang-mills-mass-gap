# routes-v3, direction 1, version used in the theorem: boxes of EQUAL VOLUME. v = |log Z(fat) - log Z(thin)|
import numpy as np, itertools
from math import factorial
from scipy.special import kv
def confs(w):
    i=np.arange(2**w)[:,None]; return (1-2*((i>>np.arange(w))&1)).astype(float)
def logZ(w,ns,K,h):
    s=confs(w); e=0.5*K*(s*np.roll(s,-1,1)).sum(1)+0.5*h*s.sum(1)
    T=np.exp(e)[:,None]*np.exp(K*(s@s.T))*np.exp(e)[None,:]; l=np.clip(np.linalg.eigvalsh(T),1e-280,None); L=np.log(l); m=L[-1]
    return [n*m+np.log(np.exp(n*(L-m)).sum()) for n in ns]
print("== 2D Ising: P of the box 4 x 8; v for 8x8 against 4 (section) x 16 (time); v' for 9x9 against 3 x 27; pattern of one weak field h")
for K in (0.25,0.4406868,0.6,0.8,1.2):
    for h in ((0,) if K<0.5 else (0,0.005,0.02,0.0662,0.2)):
        a4,a8=logZ(8,(4,8),K,h); P=2*a4-a8
        v=a8-logZ(4,(16,),K,h)[0]; v2=logZ(9,(9,),K,h)[0]-logZ(3,(27,),K,h)[0]
        print("K=%.3f h=%.4f  P=%.4f  v=%.2e  v'=%.2e"%(K,h,P,v,v2))
print("== response to h at K=1.2, P tuned near 0.03: d logP/dh against dv/dh (V_T = 32)")
f=lambda h:(lambda a:2*a[0]-a[1])(logZ(8,(4,8),1.2,h)); g=lambda h:logZ(8,(8,),1.2,h)[0]-logZ(4,(16,),1.2,h)[0]
h=0.0655; d=1e-4; print("P=%.4f dlogP/dh=%.1f v=%.2e dv/dh=%.2e"%(f(h),(np.log(f(h+d))-np.log(f(h-d)))/(2*d),g(h),(g(h+d)-g(h-d))/(2*d)))
print("== 4D free scalar, volume 16: cube 2^4 against thin 16 x 1^3 (length unit = short side); v = V*sum over windings m^2 K_2(m l)/(4 pi^2 l^2)")
def W(m,sides,R=9.0):
    r=[np.arange(-int(R/s),int(R/s)+1)*s for s in sides]; g=np.meshgrid(*r,indexing='ij'); l=np.sqrt(sum(x*x for x in g)).ravel(); l=l[(l>0)&(l<=R)]
    return (m*m*kv(2,m*l)/(4*np.pi**2*l*l)).sum()*np.prod(sides)
for m in (1,2,4,8,16,32): print("m=%d v=%.3e"%(m,W(m,(16,1,1,1))-W(m,(2,2,2,2))),end=" | ")
r=np.arange(-14,15); 
def E4(s): # massless winding sum 1/l^4 up to a cutoff, relative statement only
    R=14.0; q=[np.arange(-int(R/x),int(R/x)+1)*x for x in s]; g=np.meshgrid(*q,indexing='ij'); l2=sum(x*x for x in g).ravel(); l2=l2[(l2>0)&(l2<=R*R)]; return np.prod(s)*(1/l2**2).sum()/(2*np.pi**2)
print("\nmassless, windings of length <= 14 only (per field component): %.2f"%(E4((16,1,1,1))-E4((2,2,2,2))))
print("== sizes in the theorem: Q, q=2Q+1, B, log10 tau_q, k, log10 eps")
def Kq(q):
    # number of monomials: over partitions of q+1, product over parts-multiplicities of multisets of labels 1..q
    from math import comb
    def parts(n,m):
        if n==0: yield {}; return
        for p in range(min(n,m),0,-1):
            for rest in parts(n-p,p):
                d=dict(rest); d[p]=d.get(p,0)+1; yield d
    seen={tuple(sorted(d.items())) for d in parts(q+1,q+1)}
    return sum(int(np.prod([comb(q+c-1,c) for _,c in d])) for d in seen)
print("K(1),K(2),K(3) =",Kq(1),Kq(2),Kq(3),"(paper: 2, 10, 51)")
for Q in (1,2,3):
    q=2*Q+1; B=q+Kq(q)-1; lA=np.log10(3)+B*np.log10(9)+(q+1)*np.log10(2*q*(q+1)); lt=-(q+1)*np.log10(2*q)-6*lA
    need=(-lt+1)/np.log10(2)+np.log2(Q)+1; k=int(np.ceil(np.log(need)/np.log(16))); print("Q=%d q=%d B=%d log10tau=%.0f k=%d log10eps=%.0f"%(Q,q,B,lt,k,lt-np.log10(8*(q+1))))
