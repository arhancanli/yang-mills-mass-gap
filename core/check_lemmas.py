# Checks for CORE.md: (1) twisted flat point is isolated mod gauge and det' = (det Lap)^3 per colour, against the real Wilson action;
# (2) entropy selection of the frame orbit in Theorem H; (3) loop-cone identities; (4) theta-filter constant. Floating point.
import numpy as np, itertools
rng=np.random.default_rng(7)
def mul(a,b):
    a0,a1,a2,a3=np.moveaxis(a,-1,0); b0,b1,b2,b3=np.moveaxis(b,-1,0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0],-1)
inv=lambda a:a*np.array([1.,-1,-1,-1])
def ex(v):
    r=np.linalg.norm(v,axis=-1,keepdims=True); return np.concatenate([np.cos(r),np.sinc(r/np.pi)*v],-1)
def rot(q): # 3x3 matrix of v -> q v q^-1
    E=np.concatenate([np.zeros((3,1)),np.eye(3)],1); return np.stack([mul(mul(q,e),inv(q))[1:] for e in E],1)
def complex_(sh):
    sites=list(itertools.product(*map(range,sh))); idx={s:i for i,s in enumerate(sites)}; V=len(sites)
    st=lambda s,m:tuple((c+(k==m))%sh[k] for k,c in enumerate(s))
    I=np.array([0.,1,0,0]); J=np.array([0.,0,1,0]); one=np.array([1.,0,0,0])
    U={(s,m):(I if m==0 and s[0]==sh[0]-1 else J if m==1 and s[1]==sh[1]-1 else one) for s in sites for m in range(4)}
    d0=np.zeros((12*V,3*V)); L=lambda s,m:4*idx[s]+m
    for s in sites:
        for m in range(4):
            r=3*L(s,m); d0[r:r+3,3*idx[s]:3*idx[s]+3]-=np.eye(3); t=idx[st(s,m)]; d0[r:r+3,3*t:3*t+3]+=rot(U[s,m])
    P=[(s,m,n) for s in sites for m in range(4) for n in range(m+1,4)]; d1=np.zeros((3*len(P),12*V)); z=[]
    for p,(s,m,n) in enumerate(P):
        z.append(-1. if (m,n)==(0,1) and s[0]==sh[0]-1 and s[1]==sh[1]-1 else 1.)
        def add(l,sg,g): d1[3*p:3*p+3,3*l:3*l+3]+=sg*rot(g)
        a,b,c,d=(s,m),(st(s,m),n),(st(s,n),m),(s,n)       # U_a U_b U_c^-1 U_d^-1, U_l -> exp(A_l) U_l
        g=one; add(L(*a),1,g); g=mul(g,U[a]); add(L(*b),1,g); g=mul(mul(g,U[b]),inv(U[c])); add(L(*c),-1,g); g=mul(g,inv(U[d])); add(L(*d),-1,g)
    def S(A):
        W={k:mul(ex(A[3*L(*k):3*L(*k)+3]),U[k]) for k in U}; tot=0
        for zz,(s,m,n) in zip(z,P):
            q=mul(mul(W[s,m],W[st(s,m),n]),mul(inv(W[st(s,n),m]),inv(W[s,n]))); tot+=1-zz*q[0]
        return tot
    return V,d0,d1,S
print("1. shape: flat?, |d1 d0|, dim ker d1 - 3V, action second variation vs |d1 A|^2/2, logdet' - 3 logdet Lap, closed form")
for sh in ((1,1,2,2),(1,1,3,3),(2,2,2,2),(2,1,3,2)):
    V,d0,d1,S=complex_(sh); w=np.linalg.eigvalsh(d1.T@d1); w0=np.linalg.eigvalsh(d0.T@d0); nz=w[w>1e-9]
    A=rng.normal(size=12*V); t=1e-3; q=(S(t*A)+S(-t*A))/2/t**2; cf=0
    for (s0,s1) in ((.5,0),(.5,.5),(0,.5)):
        for k in itertools.product(*map(range,sh)):
            cf+=np.log(sum(4*np.sin(np.pi*(k[i]+(s0,s1,0,0)[i])/sh[i])**2 for i in range(4)))
    print("  ",sh,f"{S(0*A):.1e} {np.abs(d1@d0).max():.1e} {np.sum(w<1e-9)-3*V} {q/(.5*np.sum((d1@A)**2)):.6f} {np.log(nz).sum()-3*np.log(w0).sum():+.1e} {np.log(w0).sum()-cf:+.1e} min eig {w0[0]:.4f}")
print("2. single-site law e^{lam(tr h^4+tr k^4+tr(hk)^4)}: probability of the frame orbit h^2=k^2=(hk)^2=-1")
tr4=lambda c:2*np.cos(4*np.arccos(np.clip(c,-1,1)))
acc={l:[0.,0.] for l in (10,40,160,640)}
for rep in range(40):
    h=rng.normal(size=(500000,4)); h/=np.linalg.norm(h,axis=1)[:,None]; k=rng.normal(size=(500000,4)); k/=np.linalg.norm(k,axis=1)[:,None]
    hk=h[:,0]*k[:,0]-np.sum(h[:,1:]*k[:,1:],1); F=tr4(h[:,0])+tr4(k[:,0])+tr4(hk)-6; O=(abs(h[:,0])<.7)&(abs(k[:,0])<.7)&(abs(hk)<.7)
    for l in acc: e=np.exp(l*F); acc[l][0]+=e.sum(); acc[l][1]+=e[O].sum()
for l,(a,b) in acc.items(): print(f"   lambda={l:4d}: P(frame)={b/a:.4f}  (1-P)*sqrt(lambda)={(1-b/a)*np.sqrt(l):.3f}")
w=rng.normal(size=4); w/=np.linalg.norm(w); i=np.array([0.,1,0,0]); j=np.array([0.,0,1,0])
print("   link identity:",2*mul(mul(mul(i,w),inv(i)),inv(w))[0]+2*mul(mul(mul(j,w),inv(j)),inv(w))[0]-4*(w[0]**2-w[3]**2))
print("3. loop cone: int tr(AUBU)dU + tr(AB^-1)/2 (Monte Carlo) ",end="")
A,B=[x/np.linalg.norm(x) for x in rng.normal(size=(2,4))]; U=rng.normal(size=(4000000,4)); U/=np.linalg.norm(U,axis=1)[:,None]
print(f"{np.mean(2*mul(mul(np.broadcast_to(A,U.shape),U),mul(np.broadcast_to(B,U.shape),U))[:,0])+mul(A,inv(B))[0]:+.4f}")
from scipy.special import ive
for b in (.5,2.,8.):  # log of the one-link integral of two plaquettes, as function of t=tr(AB): coefficient of tr((AB)^2)=t^2-2 (class-function expansion in cos k th)
    N=512; th=(np.arange(N)+.5)*np.pi/N; r=b*np.sqrt(2+2*np.cos(th)); f=np.log(2*ive(1,r)/r)+r
    c=[2/N*np.sum(f*np.cos(k*th))/2 for k in (1,2)]; print(f"   beta={b}: coefficient of tr(AB) {c[0]:+.5f}, of tr((AB)^2) {c[1]:+.6f} (leading order {-b**4/384:+.6f})")
x=np.linspace(0,np.log(4/3),200001); y=8*np.log(4*np.exp(-x)-2)+4*x; print(f"4. min of 8P0+4P1 under the theta=pi constraint: {y.min():.5f} = 4log(4/3) = {4*np.log(4/3):.5f}; P(Q odd) >= {(1-np.exp(2**-13-4*np.log(4/3)))/2:.4f}")
