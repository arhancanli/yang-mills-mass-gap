# Migdal-Kadanoff recursion = exact partition function of a hierarchical lattice. SU(2) class functions on a theta grid.
# d=4 gauge: F -> F^4, then coefficients^4.  d=2 spin (chiral model O(4)): F -> F^2, coefficients^2.  Side n = 2^k.
import numpy as np, sys
NT=512; J=140
th=(np.arange(NT)+0.5)*np.pi/NT; w=2/np.pi*np.sin(th)**2*np.pi/NT
CH=np.array([np.sin((j+1)*th)/np.sin(th) for j in range(J)]); d=np.arange(1,J+1)
A=CH*w/d[:,None]            # coefficients c_j = (1/d_j) int F chi_j
B=(CH*d[:,None]).T          # F = sum d_j c_j chi_j
def run(b,K,p,plant=False):
    """returns list over k=0..K of (torus sum S_k = sum_j c_j(F_k)/c_0(F_k), log-free g_k = c_0(F_k^p)/F_k-scale^p, ratio r_k=c_1/c_0)"""
    b=np.atleast_1d(np.asarray(b,complex)); F=np.exp(b[:,None]*(np.cos(th)[None,:]-1)); out=[]
    for k in range(K+1):
        c=F@A.T
        out.append((c.sum(1)/c[:,0] if not plant else c[:,1:].sum(1)/c[:,0], c[:,1]/c[:,0]))
        G=F**p; g=G@A.T; out[-1]+=(g[:,0],)
        F=((g/g[:,:1])**p)@B.T
        s=np.maximum(np.abs(F).max(1),1e-300); F=F/s[:,None]
    return out
def newton(fun,z,it=60):
    h=1e-6
    for _ in range(it):
        a=fun(np.array([z,z+h,z-h])); D=(a[1]-a[2])/(2*h)
        if D==0 or not np.isfinite(D): return None
        s=a[0]/D; s*= min(1,0.02/abs(s)) if s!=0 else 0
        z=z-s
        if abs(s)<1e-11: return z
    return None
def scan(fun,re,im):
    X,Y=np.meshgrid(re,im,indexing='ij'); v=np.concatenate([fun(c) for c in np.array_split((X+1j*Y).ravel(),max(1,X.size//2000))]).reshape(X.shape)
    a=np.angle(v); dp=lambda q:(q+np.pi)%(2*np.pi)-np.pi
    W=(dp(a[1:,:-1]-a[:-1,:-1])+dp(a[1:,1:]-a[1:,:-1])+dp(a[:-1,1:]-a[1:,1:])+dp(a[:-1,:-1]-a[:-1,1:]))/(2*np.pi)
    out=[]
    for i,j in zip(*np.where(W>0.5)):      # zeros only (poles have W<0)
        z=newton(fun,(re[i]+re[i+1])/2+1j*(im[j]+im[j+1])/2)
        if z is not None and abs(z.real-re[i])<0.2 and abs(z.imag-im[j])<0.2 and z.imag>1e-6 and all(abs(z-o)>1e-7 for o in out): out.append(z)
    return sorted(out,key=lambda z:z.imag)
if __name__=="__main__":
    # check: 2D SU(2) character formula c_j = 2 I_{j+1}(b)/b, and p=1 (no bond moving) reproduces it
    from scipy.special import iv
    bb=2.3+0.4j; F=np.exp(bb*np.cos(th)); print("check coefficients |err|",np.abs((F@A.T)[:6]-np.array([2*iv(j+1,bb)/bb for j in range(6)])).max())
    for name,p,C in (("d=4 SU(2) gauge MK",4,3*np.pi**2/11),("d=2 O(4) spin MK",2,np.pi)):
        print("##",name)
        # effective coupling flow at real b: shift per doubling at large b by matching r_1(b')=r_0
        from scipy.optimize import brentq
        sh=[]
        for b in (3,5,8,12,16):
            r1=run(b,1,p)[1][1][0].real; bp=brentq(lambda q: run(q,0,p)[0][1][0].real-r1,0.01,60); sh.append(b-bp)
        CMK=np.log(2)/sh[-1]
        print(" shift per doubling at b=3,5,8,12,16:",np.round(sh,4)," C_MK=log2/shift(b=16)=%.3f (true theory %.3f)"%(CMK,C))
        re=np.arange(0.3,9.0,0.02) if p==4 else np.arange(0.3,5.0,0.02); im=np.arange(0.005,1.0,0.02) if p==4 else np.arange(0.005,1.0,0.02)
        for k in range(0,9):
            zb=scan(lambda b:run(b,k,p)[k][2],re,im)      # bulk zeros: c_0(F_k^p)=0, present in Z_n for all n>2^k with multiplicity ~ volume
            zt=scan(lambda b:run(b,k,p)[k][0],re,im)      # torus zeros at side 2^k
            f=lambda L:" ".join("%.3f%+.3fi"%(z.real,z.imag) for z in L[:3])
            print(" n=2^%d: bulk level-%d zeros %s | torus zeros %s"%(k,k,f(zb),f(zt)),flush=True)
