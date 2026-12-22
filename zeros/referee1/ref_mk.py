# Referee 1 of ZEROS.md: own Migdal-Kadanoff program (character algebra by weight multiplicities + FFT; no theta grid, no Newton-from-grid completeness).
# Zeros are COUNTED by the argument principle on the boundary of the window, for the entire function Z_n itself (poles of the normalised sum removed by tracking c_0).
import numpy as np, time
from scipy.special import ive
J=64; NF=512; d=np.arange(1,J+1)
def start(b): 
    a=np.array([ive(j+1,b) for j in range(J)]).T; return a/a[:,:1]
def chain(b,K,mv=4,tl=4):
    """a_j=c_j/c_0 at level K, list of Q_k = trivial coefficient of (F_{k-1})^mv with a_0=1"""
    b=np.atleast_1d(np.asarray(b,complex)); a=start(b); Q=[]
    for k in range(K):
        u=a*d; f=np.zeros((len(b),NF),complex)          # f_m = sum_{j>=|m|, j=m mod 2} d_j a_j
        s=u.copy()
        for j in range(J-3,-1,-1): s[:,j]+=s[:,j+2]
        f[:,:J]=s; f[:,NF-J+1:]=s[:,1:][:,::-1]
        h=np.fft.ifft(np.fft.fft(f,axis=1)**mv,axis=1)
        g=(h[:,:J]-h[:,2:J+2])/d
        q=g[:,0].copy(); Q.append(q); a=(g/q[:,None])**tl
    return a,Q
sg=(-1.0)**np.arange(J); ev=(np.arange(J)%2==0)*1.0
SUM={"Z":np.ones(J),"twisted":sg,"neutral":ev}
def wind(fun,x0,x1,y0,y1,step=0.0008):
    cs=[x0+1j*y0,x1+1j*y0,x1+1j*y1,x0+1j*y1,x0+1j*y0]; tot=0; mx=0
    for p,q in zip(cs[:-1],cs[1:]):
        t=np.linspace(0,1,int(abs(q-p)/step)+2); v=fun(p+(q-p)*t)
        for it in range(14):
            st=np.abs(np.angle(v[:,1:]/v[:,:-1])).max(0); bad=np.where(st>0.7)[0]
            if len(bad)==0: break
            tn=(t[bad]+t[bad+1])/2; vn=fun(p+(q-p)*tn); t=np.insert(t,bad+1,tn); v=np.insert(v,bad+1,vn,axis=1)
        tot=tot+np.angle(v[:,1:]/v[:,:-1]).sum(1); mx=max(mx,np.abs(np.angle(v[:,1:]/v[:,:-1])).max())
    return tot/(2*np.pi),mx
def count(K,win,mv=4,tl=4,which=("Z","twisted","neutral")):
    def fun(b):
        out=[]
        for c in np.array_split(b,max(1,len(b)//1500)):
            a,Q=chain(c,K,mv,tl); out.append(np.vstack([(a*SUM[w]).sum(1) for w in which]+Q))
        return np.hstack(out)
    w,mx=wind(fun,*win); m=len(which); W=0      # W(C_k) = mv*tl*W(C_{k-1}) + tl*W(Q_k)
    for q in w[m:]: W=mv*tl*W+tl*q
    return {k:round(float(W+w[i]),3) for i,k in enumerate(which)},mx,[int(round(x)) for x in w[m:] if abs(x)>.5]
def newton(K,z,which="Z",mv=4,tl=4):
    for _ in range(80):
        h=1e-6; v=(chain([z,z+h,z-h],K,mv,tl)[0]*SUM[which]).sum(1); s=v[0]*2*h/(v[1]-v[2]); s*=min(1,.005/abs(s)); z-=s
        if abs(s)<1e-11: return z
    return None
def lowest(K,win,which,mv=4,tl=4,depth=22):
    """bisect in height: largest y with no zero below; then list the zeros in the band by subdivision"""
    x0,x1,y0,y1=win; found=[]
    def rec(b,lev):
        n=count(K,b,mv,tl,(which,))[0][which]; n=int(round(n))
        if n<=0: return
        x0,x1,y0,y1=b
        if max(x1-x0,y1-y0)<0.004:
            z=newton(K,(x0+x1)/2+1j*(y0+y1)/2,which,mv,tl)
            if z is not None and all(abs(z-o)>1e-7 for o in found): found.append(z)
            return
        if x1-x0>y1-y0: m=x0+(x1-x0)*0.5037; rec((x0,m,y0,y1),lev+1); rec((m,x1,y0,y1),lev+1)
        else: m=y0+(y1-y0)*0.4963; rec((x0,x1,y0,m),lev+1); rec((x0,x1,m,y1),lev+1)
    rec(win,0); return sorted(found,key=lambda z:z.imag)
if __name__=="__main__":
    t0=time.time(); F=lambda L:" ".join("%.4f%+.4fi"%(z.real,z.imag) for z in L)
    print("n=16 zero:",newton(4,1.071+0.345j)," document 1.07082+0.34497i")
    b=1.6+0.3j; a,_=chain([b],1); print("check a_1 at level 1, b=1.6+.3i:",a[0,1])
    win=(1.90,2.16,0.24,0.34)
    ref={6:0,7:0,8:8,9:39,10:27}
    for K in (6,7,8,9,10):
        r,mx,q=count(K,win); print("n=2^%d window %s zeros counted: %s  document(Z): %s%d ; max phase step %.2f ; nonzero windings of Q_k: %s ; %.0fs"%(K,win,r,"at least " if K==10 else "",ref[K],mx,q,time.time()-t0),flush=True)
    for K,yt in ((8,0.292),(9,0.2853),(10,0.2892)):
        for w in ("Z","twisted","neutral"):
            print("  n=2^%d %-8s zeros with Im b < %.4f: %s ; %.0fs"%(K,w,yt,F(lowest(K,(1.90,2.16,0.24,yt),w)[:6]) or "none",time.time()-t0),flush=True)
    print("PLANTED tile power 3 instead of 4: n=16 zero ->",newton(4,1.071+0.345j,"Z",4,3)," ; n=2^8 count ->",count(8,win,4,3)[0])
    print("PLANTED three plaquettes moved: n=16 zero ->",newton(4,1.071+0.345j,"Z",3,4)," ; n=2^8 count ->",count(8,win,3,4)[0])
    print("total %.0fs"%(time.time()-t0))
