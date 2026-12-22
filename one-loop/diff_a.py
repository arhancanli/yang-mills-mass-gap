# c(l,L) = 4 W(l,l,L,L) - W(l,l,2L,2L) = 4V [w(L) - w(2L)] without cancellation: G_L(z) = sum_n G_2L(z + n L), n in {0,1}^2, so every
# trilinear sum over the L box minus the sum over the 2L box is a sum of cross terms, each exponentially small. Feynman gauge. Same Feynman rules as prog_a.
import numpy as np, sys, time
from prog_a import SH, links, monos, planes, quart_from_C
def G2L(l,L,a):
    """propagator of colour a on (l,l,2L,2L): array [z0+1, z1+1, |z2|, |z3|], z0,z1 = -1..l, |z| = 0..L; good RELATIVE accuracy (closed form along the longer distance)"""
    k0=2*np.pi*(np.arange(l)+SH[a][0])/l; k1=2*np.pi*(np.arange(l)+SH[a][1])/l; M2=(4*np.sin(k0/2)**2)[:,None]+(4*np.sin(k1/2)**2)[None,:]
    n=2*L; k=2*np.pi*np.arange(L+1)/n; wt=np.full(L+1,2.); wt[0]=wt[-1]=1.; z=np.arange(L+1)
    om=2*np.arcsinh(np.sqrt(M2[...,None]+4*np.sin(k/2)**2)/2)                         # [k0,k1,k]
    cs=np.cos(np.outer(k,z))*wt[:,None]/n; out=np.zeros((l,l,L+1,L+1))
    for r in range(L+1):                                                               # r = distance along the closed-form direction
        g=(np.exp(-om*r)+np.exp(-om*(n-r)))/(2*np.sinh(om)*(1-np.exp(-n*om))); h=np.einsum('abk,kz->abz',g,cs[:,:r+1])
        out[:,:,r,:r+1]=h; out[:,:,:r+1,r]=h
    x=np.arange(-1,l+1); E0=np.cos(np.outer(x,k0))/l; F0=np.sin(np.outer(x,k0))/l; E1=np.cos(np.outer(x,k1))/l; F1=np.sin(np.outer(x,k1))/l
    t=np.einsum('xa,abzy->xbzy',E0,out,optimize=True); t=np.einsum('yb,xbzw->xyzw',E1,t,optimize=True)   # sin parts vanish by k -> -k symmetry
    return t
class Tri:
    def __init__(s,l,L):
        s.l,s.L=l,L; s.g=[G2L(l,L,a) for a in range(3)]
        z=np.arange(-(L//2)-1,L-L//2+1); s.im=[]                                         # base box z in [-L/2, L/2), padded by 1
        ab=lambda y: np.where(np.abs(y)%(2*L)>L,2*L-np.abs(y)%(2*L),np.abs(y)%(2*L))
        for n2 in (0,1):
            for n3 in (0,1): s.im.append((ab(z+n2*L),ab(z+n3*L)))
        s.arr=[[g[:,:,i[0]][:,:,:,i[1]] for i in s.im] for g in s.g]; s.sm=[a[1]+a[2]+a[3] for a in s.arr]; s.tot=[a[0]+q for a,q in zip(s.arr,s.sm)]
    def v(s,A,off): return A[tuple(slice(1+o,A.shape[i]-1+o) for i,o in enumerate(off))]
    def cross(s,f1,f2,f3):
        """f_i(which) returns the i-th factor built from image 'which' in 0..3, 'sm' (images 1..3) or 'tot'"""
        e=lambda x,y,z: float(np.einsum('ijkl,ijkl,ijkl->',x,y,z))
        a0,b0=f1(0),f2(0); r=e(f1('sm'),f2('tot'),f3('tot'))+e(a0,f2('sm'),f3('tot'))+e(a0,b0,f3('sm'))
        for n in (1,2,3): r-=e(f1(n),f2(n),f3(n))
        return r
    def get(s,a,which): return s.sm[a] if which=='sm' else s.tot[a] if which=='tot' else s.arr[a][which]
def cdiff(l,L,parts=False):
    T=Tri(l,L); d=4; sun=0.
    for p,w in planes(d,True):
        acc={}
        for c,t in monos(d,*p):
            for c2,t2 in monos(d,*p):
                if any(t[a][0]!=t2[a][0] for a in range(3)): continue
                key=tuple(tuple(t[a][1]-t2[a][1]) for a in range(3)); acc[key]=acc.get(key,0.)+c*c2
        for key,c in acc.items():
            if abs(c)>1e-14: sun+=w*0.5*c*T.cross(*[(lambda W,a=a: T.v(T.get(a,W),key[a])) for a in range(3)])
    o=np.zeros(4,int); e=np.eye(4,dtype=int)
    at=lambda a,off: (T.g[a][1+off[0],1+off[1],abs(off[2]),abs(off[3])], sum(T.g[a][1+off[0],1+off[1],abs(abs(off[2])-n2*L),abs(abs(off[3])-n3*L)] for n2,n3 in ((0,1),(1,0),(1,1))))   # (value on 2L, increment for L)
    qu=0.
    for (m,n),w in planes(d,True):
        Lk=links(d,m,n); C=np.zeros((3,4,4)); D=np.zeros((3,4,4))
        for a in range(3):
            for i in range(4):
                for j in range(4):
                    if Lk[i][0]==Lk[j][0]: x,y=at(a,Lk[i][1]-Lk[j][1]); C[a,i,j]=Lk[i][2]*Lk[j][2]*x; D[a,i,j]=Lk[i][2]*Lk[j][2]*y
        X=2*C+D; lam=np.abs(X).max()/np.abs(D).max(); qu+=w*(quart_from_C(X+lam*D)-quart_from_C(X-lam*D))/(4*lam)
    me=se=lo=0.
    import itertools
    for m,w in ((0,2.),(2,2.)):
        g=[at(b,o) for b in range(3)]; h=[tuple(2*(u-v) for u,v in zip(at(b,o),at(b,e[m]))) for b in range(3)]; me-=w*sum(x[1] for x in g)/12
        for a in range(3):
            A=[sum(g[b][q] for b in range(3) if b!=a) for q in (0,1)]; se-=w/12*(A[1]*(h[a][0]+h[a][1])+A[0]*h[a][1])
        for a,b,c in itertools.permutations(range(3)):
            H=lambda W,q: T.v(T.get(q,W),-e[m])-T.v(T.get(q,W),e[m])
            lo+=w/8*T.cross(lambda W: T.v(T.get(b,W),o),lambda W: H(W,c),lambda W: -H(W,a))
    r=4*l*l*L*L*np.array([sun,qu,me,se,lo]); return (r.sum(),r) if parts else r.sum()
if __name__=="__main__":
    from gam import Gam
    for l in map(int,sys.argv[1].split(',')):
        for K in map(int,sys.argv[2].split(',')):
            t=time.time(); r,p=cdiff(l,K*l,True); G=Gam(l,K*l); print(f"D l={l} L={K*l} c={r:+.12e} Gamma={G:.10e} c/Gamma={r/G:+.6f} t={time.time()-t:.1f}s",flush=True)
