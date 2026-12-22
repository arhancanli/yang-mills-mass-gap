# zeros by reweighting of the histograms written by mc.c; error = jackknife over blocks; a zero is kept only if the noise of Z there is small against |Z'|*0.03
import numpy as np, sys
from scipy.special import iv, ive
def load(f):
    hd=open(f).readline(); b=float(hd.split('b=')[1].split()[0]); D=np.loadtxt(f); return b,D[:,0],D[:,1:]
def wind(v,re,im):
    a=np.angle(v); dp=lambda q:(q+np.pi)%(2*np.pi)-np.pi
    W=(dp(a[1:,:-1]-a[:-1,:-1])+dp(a[1:,1:]-a[1:,:-1])+dp(a[:-1,1:]-a[1:,1:])+dp(a[:-1,:-1]-a[:-1,1:]))/(2*np.pi)
    return [((re[i]+re[i+1])/2+1j*(im[j]+im[j+1])/2) for i,j in zip(*np.where(W>0.5))]
def mk(E,h,br):
    Em=(E*h).sum()/h.sum()
    def Z(b,k=0):
        x=np.atleast_1d(b)-br; return np.array([np.sum(h*(E-Em)**k*np.exp(q*(E-Em))) for q in x])/h.sum()
    return Z
def newton(Z,z):
    for _ in range(60):
        s=(Z(z)/Z(z,1))[0]; s*=min(1,0.02/abs(s)) if s!=0 else 0; z=z-s
        if abs(s)<1e-10: return z
    return None
def zeros(fs,dre=0.18,ymax=1.3,rho=0.02):
    """a zero is kept only if Z, with its block noise, has winding number 1 on a circle of radius rho around it and |Z| > 3 noise on that circle"""
    L=[load(f) for f in fs.split(',')]; br=L[0][0]; E=np.unique(np.concatenate([l[1] for l in L])); H=[]
    for bb,e,h in L:
        assert bb==br; g=np.zeros((len(E),h.shape[1])); g[np.searchsorted(E,e)]=h; H.append(g)
    H=np.hstack(H); h=H.sum(1); Z=mk(E,h,br); B=H.shape[1]
    re=np.linspace(br-dre,br+dre,31); im=np.linspace(0.02,ymax,90)
    v=np.array([Z(x+1j*im) for x in re]); out=[]; circ=np.exp(2j*np.pi*np.arange(24)/24)
    Em=(E*h).sum()/h.sum()
    def blocks(b): # Z of each block, common normalisation
        x=b-br; M=np.exp(np.outer(x,E-Em)); return (M@H)/(h.sum()/B)
    for z0 in wind(v,re,im):
        z=newton(Z,z0)
        if z is None or abs(z-z0)>0.05: continue
        for r in (rho,1.5*rho,2*rho,3*rho):
            bl=blocks(z+r*circ); m=bl.mean(1); no=np.abs(bl-m[:,None]).std(1)/np.sqrt(B-1)*1.0
            w=np.sum((np.angle(np.roll(m,-1)/m)))/(2*np.pi); sig=(np.abs(m)/no).min()
            if abs(w-1)<0.1 and sig>3: break
        else: continue
        jk=[newton(mk(E,h-H[:,j],br),z) for j in range(B)]
        if any(q is None for q in jk): continue
        jk=np.array(jk); e=np.sqrt((B-1)/B*np.sum((jk.real-jk.real.mean())**2)),np.sqrt((B-1)/B*np.sum((jk.imag-jk.imag.mean())**2))
        if all(abs(z-o[0])>1e-3 for o in out): out.append((z,)+e+(sig,r))
    return br,sorted(out,key=lambda o:o[0].imag)
def exact22(re,im):   # 2x2 torus of the O(4) model: sum_k k^2 (I_k(2b)/b)^4
    k=np.arange(1,40)
    g=lambda b: np.sum(k**2*(iv(k,2*b)/iv(1,2*np.real(b)))**4)
    v=np.array([[g(x+1j*y) for y in im] for x in re]); out=[]
    for z in wind(v,re,im):
        for _ in range(40):
            h=1e-6; s=g(z)*2*h/(g(z+h)-g(z-h)); z-=s*min(1,.05/abs(s))
        out.append(z)
    return sorted(out,key=lambda z:z.imag)
if __name__=="__main__":
    if sys.argv[1]=="exact": print("exact 2x2 O(4) zeros:",[complex(np.round(z,5)) for z in exact22(np.linspace(0.05,3,60),np.linspace(0.02,1.6,60))][:6])
    else:
        for f in sys.argv[1:]:
            br,o=zeros(f); print("%-34s b_run=%.3f :"%(f,br)," | ".join("%.4f(%.0f)%+.4f(%.0f)i [min |Z|/noise %.1f on radius %.2f]"%(z.real,1e4*a,z.imag,1e4*b,s,r) for z,a,b,s,r in o[:4]) or "none resolved")
