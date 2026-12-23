# 2D Ising, isotropic, ring w=2L: exact response of the box number to local terms, against (G) t' <= exp(2 N1 eps) t and the relative constant C = |E_k'|/E_k
import numpy as np
from scipy.optimize import brentq
from functools import lru_cache
def S(w): return 1-2*((np.arange(2**w)[:,None]>>np.arange(w))&1).astype(float)
def ops(w):
    s=S(w); r=lambda j:np.roll(s,-j,1)
    return dict(nn=(s*r(1)).sum(1),nnn=(s*r(2)).sum(1),four=(s*r(1)*r(2)*r(3)).sum(1),h=s.sum(1))
def spec(w,K,Kt,v,vec=False):
    a=np.array([[np.exp(Kt),np.exp(-Kt)],[np.exp(-Kt),np.exp(Kt)]]); W=np.ones((1,1))
    for _ in range(w): W=np.kron(W,a)
    d=np.exp((v-v.max())/2); M=d[:,None]*W*d[None,:]
    if vec:
        l,f=np.linalg.eigh(M); l=l[::-1]; return -np.log(np.clip(l/l[0],1e-300,None)),f[:,::-1],M
    l=np.linalg.eigvalsh(M)[::-1]; return -np.log(np.clip(l/l[0],1e-300,None))
lt=lambda n,E:np.log1p(np.exp(-n*E[1:]).sum()); P=lambda n,E:2*lt(n,E)-lt(2*n,E)
def energies(w,K,h,name,dl):
    o=ops(w); v=K*o['nn']+h*o['h']; Kt=K
    if name=='NN both directions': v=v+dl*o['nn']; Kt=K+dl
    else: v=v+dl*o[name]
    return spec(w,v.size and K,Kt,v)
def tol(w,K,h,name,target):
    L=w//2; r=[]
    for sg in (1,-1):
        f=lambda d:P(L,energies(w,K,h,name,sg*d))-target
        ds=[0.002*1.5**j for j in range(17)]; hit=next((d for d in ds if f(d)>0),None)
        r.append(brentq(f,0,hit,xtol=1e-6) if hit else np.inf)
    return r
t_of=lambda p:brentq(lambda t:2*np.log1p(t)-np.log1p(t*t)-p,0,.9)
def G(P0,P1,N1): return np.log(np.expm1(P1/2)/t_of(P0))/(2*N1)
print("A. disordered phase, K tuned to P0; tolerance per site (smaller sign) for P0 -> P1")
for w in (8,10):
    L=w//2; N1=L*w
    for P0,P1 in ((1/92,1/46),(0.029,0.058)):
        K=brentq(lambda K:P(L,energies(w,K,0,'nn',0))-P0,.02,.44,xtol=1e-9)
        E,f,M=spec(w,K,K,K*ops(w)['nn'],True); p=np.exp(-L*E[1:]); p/=p.sum()
        out=[]
        for nm in ('NN both directions','nn','nnn','four','h'):
            a=min(tol(w,K,0,nm,P1))
            if nm=='NN both directions': d=1e-4; dE=(energies(w,K,0,nm,d)-energies(w,K,0,nm,-d))/(2*d); sup=2
            else: o=ops(w)[nm]; dE=-((f**2*o[:,None]).sum(0)-(f[:,0]**2*o).sum()); sup=1
            ok=E[1:]<3*E[1]+1e-9
            Cm=np.abs(dE[1:][ok]/E[1:][ok]).max(); Cth=abs((p*dE[1:]).sum())/(p*E[1:]).sum()
            lam=np.log(t_of(P1))/np.log(t_of(P0)); pred=(1-lam)/Cm if Cm>0 else np.inf
            out.append(f"{nm}: {a:.4f} [form {pred:.4f}; C {Cm:.2f}, thermal {Cth:.2f}; (G) {G(P0,P1,N1)/sup:.1e}; Thm1 {(P1-P0)/(4*N1)/sup:.1e}]")
        print(f"w={w} L={L} K={K:.4f} E1={E[1]:.3f} P0={P0:.4f}->{P1:.4f}\n   "+"\n   ".join(out))
print("B. volume: K=0.2875 and 0.40 fixed, one-particle constant |E_1'|/E_1 and max over E<3E_1, for w=4,6,8,10")
for K in (.2875,.40):
    for nm in ('nn','nnn','four'):
        r=[]
        for w in (4,6,8,10):
            E,f,M=spec(w,K,K,K*ops(w)['nn'],True); o=ops(w)[nm]; dE=-((f**2*o[:,None]).sum(0)-(f[:,0]**2*o).sum()); ok=E[1:]<3*E[1]
            r.append("%.3f/%.3f"%(abs(dE[1])/E[1],np.abs(dE[1:][ok]/E[1:][ok]).max()))
        print(" K",K,nm,"  ".join(r))
print("C. ordered phase in a small field: tolerance in h against (G)")
for w in (6,8,10):
    L=w//2;N1=L*w
    for K in (.6,.8):
        for P0,P1 in ((1/92,1/46),(0.029,0.058)):
            h=brentq(lambda h:P(L,energies(w,K,h,'nn',0))-P0,1e-5,1.0,xtol=1e-10)
            h1=brentq(lambda h:P(L,energies(w,K,h,'nn',0))-P1,1e-5,1.0,xtol=1e-10)
            E,f,M=spec(w,K,K,K*ops(w)['nn']+h*ops(w)['h'],True); o=ops(w)['h']; dE=-((f**2*o[:,None]).sum(0)-(f[:,0]**2*o).sum())
            P2=[P(n,energies(w,K,h,'nn',0)) for n in (L,2*L,4*L)]; P0f=[P(n,energies(w,K,0,'nn',0)) for n in (L,4*L)]
            print(f"w={w} K={K} P0={P0:.4f}: h={h:.5f}, tolerance {h-h1:.6f}, (G) allows {G(P0,P1,N1):.6f}, ratio true/(G) {(h-h1)/G(P0,P1,N1):.3f}, Thm1 {(P1-P0)/4/N1:.1e}; |E1'|/E1={abs(dE[1])/E[1]:.1f}=1/h {1/h:.1f}; P(L,2L,4L)={P2[0]:.4f},{P2[1]:.1e},{P2[2]:.1e}; at h=0 P={P0f[0]:.3f},{P0f[1]:.3f}")
print("D. term on ONE time slice (one in B1, two at distance L in B2), P0=0.029 -> 0.058")
for w in (8,10):
    L=w//2; K=brentq(lambda K:P(L,energies(w,K,0,'nn',0))-0.029,.02,.44,xtol=1e-9); E,f,M=spec(w,K,K,K*ops(w)['nn'],True)
    TL=(f*np.exp(-L*E))@f.T
    for nm in ('nn','nnn','four'):
        o=ops(w)[nm]
        def PP(d):
            u=np.exp(d*(o-o.max()))
            return 2*np.log((u*np.diag(TL)).sum())-np.log((u[:,None]*TL*u[None,:]*TL).sum())
        r=[]
        for sg in (1,-1):
            hit=next((x for x in [.01*1.5**j for j in range(17)] if PP(sg*x)>.058),None); r.append(brentq(lambda x:PP(sg*x)-.058,0,hit) if hit else np.inf)
        b=tol(w,K,0,nm,.058); print(f" w={w} {nm}: one slice {r[0]:.3f} / {r[1]:.3f}   all {L} slices {b[0]:.4f} / {b[1]:.4f}   ratio {min(r)/min(b):.2f}")
