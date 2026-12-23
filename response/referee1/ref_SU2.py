# Lemma T on SU(2) (compact, curved: Ric = 1/2 in this metric). Peter-Weyl basis e^j_{mn}=sqrt(2j+1)D^j_{mn}, left-invariant fields X_a, all exact matrices.
# Hess phi(X_a,X_b) = (X_aX_b+X_bX_a)phi/2.  Identity: <k|v|k>-<0|v|0> = -E_nu[<grad r_k, Hess phi grad r_k>], no curvature term.
import numpy as np, time
from scipy.linalg import expm
t0=time.time(); TJ=10                                             # 2j <= TJ
off=[0]
for q in range(TJ+1): off.append(off[-1]+(q+1)**2)
dim=off[-1]; ix=lambda q,a,b:off[q]+a*(q+1)+b                      # a,b = j+m = 0..2j
Jm=[]
for q in range(TJ+1):
    j=q/2; m=np.arange(q+1)-j; Jz=np.diag(m).astype(complex); Jp=np.zeros((q+1,q+1),complex)
    for i in range(q): Jp[i+1,i]=np.sqrt(j*(j+1)-m[i]*(m[i]+1))
    Jm.append(((Jp+Jp.T)/2,(Jp-Jp.T)/2j,Jz))
Xf=np.zeros((3,dim,dim),complex)
for q in range(TJ+1):
    for a in range(3):
        for r in range(q+1): Xf[a][off[q]+r*(q+1):off[q]+(r+1)*(q+1),off[q]+r*(q+1):off[q]+(r+1)*(q+1)]=(-1j*Jm[q][a]).T.T   # X_a e_{mn}=sum e_{mn'}(-iJ_a)_{n'n}
Cas=np.concatenate([np.full((q+1)**2,q/2*(q/2+1)) for q in range(TJ+1)])
def cg(q,a,s,Q):                                                   # <j m,1/2 s|J M>, a=j+m, s=0(-),1(+)
    if Q==q+1: return np.sqrt((a+1)/(q+1)) if s else np.sqrt((q-a+1)/(q+1))
    return -np.sqrt((q-a)/(q+1)) if s else np.sqrt(a/(q+1))
def mult(s,t):                                                     # multiplication by D^{1/2}_{st}
    M=np.zeros((dim,dim),complex)
    for q in range(TJ+1):
        for Q in (q-1,q+1):
            if Q<0 or Q>TJ: continue
            for a in range(q+1):
                for b in range(q+1):
                    A=a+s+(Q-q-1)//2; B=b+t+(Q-q-1)//2
                    if 0<=A<=Q and 0<=B<=Q: M[ix(Q,A,B),ix(q,a,b)]=np.sqrt((q+1)/(Q+1))*cg(q,a,s,Q)*cg(q,b,t,Q)
    return M
pp,mm,pm,mp=mult(1,1),mult(0,0),mult(1,0),mult(0,1)
x0=(pp+mm)/2; x3=(mm-pp)/(2j); x1=1j*(pm+mp)/2; x2=(mp-pm)/2; one=np.zeros(dim,complex); one[0]=1
lo=off[TJ-3]
print("algebra checks: sum x_i^2=1: %.1e, hermitian %.1e, Leibniz X_a(x0 x1) %.1e, [X1,X2]=X3 %.1e, Casimir %.1e"%(abs(((x0@x0+x1@x1+x2@x2+x3@x3)-np.eye(dim))[:lo,:lo]).max(),max(abs(z-z.conj().T).max() for z in (x0,x1,x2,x3)),
  max(abs(Xf[a]@(x0@(x1@one))-(x0@(Xf[a]@(x1@one))+x1@(Xf[a]@(x0@one)))).max() for a in range(3)),abs(Xf[0]@Xf[1]-Xf[1]@Xf[0]-Xf[2]).max(),abs(-sum(X@X for X in Xf)-np.diag(Cas)).max()))
# quadrature points (Euler angles)
nb,na,ng=20,30,60; zb,wb=np.polynomial.legendre.leggauss(nb); al=2*np.pi*np.arange(na)/na; ga=4*np.pi*np.arange(ng)/ng
def basis(ib):
    out=[]
    for q in range(TJ+1):
        m=np.arange(q+1)-q/2; d=expm(-1j*np.arccos(zb[ib])*Jm[q][1]); ea=np.exp(-1j*np.outer(al,m)); eg=np.exp(-1j*np.outer(ga,m))
        out.append(np.sqrt(q+1)*np.einsum('xm,mn,yn->xymn',ea,d,eg).reshape(na*ng,-1))
    return np.concatenate(out,1)
def test(U,v,nm,K=8,level=None):
    H=np.diag(Cas/2)+U; E,F=np.linalg.eigh((H+H.conj().T)/2); p0=F[:,0]; p0=p0*np.exp(-1j*np.angle(p0[0])); D=E-E[0]
    vb=v-np.vdot(p0,v@p0).real*np.eye(dim); inv=lambda u:F@(np.where(D>1e-9,1/np.maximum(D,1e-9),0)*(F.conj().T@u))
    G=inv(vb@p0); Ph=-inv(G); ks=list(range(1,K+1)); f=F[:,ks]
    lhs=f.conj().T@vb@f; rhs=np.zeros_like(lhs); pl=np.zeros_like(lhs); ck=0; sup=0
    Xp=[X@p0 for X in Xf]; XP=[X@Ph for X in Xf]; XXp=[[Xf[a]@Xp[b] for b in range(3)] for a in range(3)]; XXP=[[Xf[a]@XP[b] for b in range(3)] for a in range(3)]; Xk=[X@f for X in Xf]
    for ib in range(nb):
        B=basis(ib); w=wb[ib]/2/(na*ng); s=(B@p0); phi=(B@Ph)/s; ds=[B@z for z in Xp]; dphi=[(B@XP[a]-phi*ds[a])/s for a in range(3)]
        dd=[[(B@XXP[a][b]-dphi[a]*ds[b]-dphi[b]*ds[a]-phi*(B@XXp[a][b]))/s for b in range(3)] for a in range(3)]
        r=(B@f)/s[:,None]; dr=[(B@Xk[a]-r*ds[a][:,None])/s[:,None] for a in range(3)]; nu=w*abs(s)**2; ck+=nu.sum()
        S=np.stack([np.stack([(dd[a][b]+dd[b][a])/2 for b in range(3)],-1) for a in range(3)],-2); sup=max(sup,np.abs(np.linalg.eigvalsh((S+S.conj().transpose(0,2,1))/2)).max())
        for a in range(3):
            for b in range(3): rhs-=dr[a].conj().T@(nu[:,None]*S[:,a,b][:,None]*dr[b])
            pl-=.5*dr[a].conj().T@((nu*phi*0+nu)[:,None]*dr[a])      # planted "Ricci" term Ric(grad r,grad r) with Ric=1/2, weight 1
    same=np.abs(D[ks][:,None]-D[ks][None])<1e-7
    print(f"{nm}: norm {ck:.8f}; E_k {np.round(D[ks],4)}\n   diag direct   {np.round(np.diag(lhs).real,6)}\n   diag identity {np.round(np.diag(rhs).real,6)}\n   max diff on degenerate blocks incl. off-diagonal {abs((lhs-rhs)*same).max():.1e} (block entries off-diagonal up to {abs((lhs-np.diag(np.diag(lhs)))*same).max():.3f}); planted sign {abs((lhs+rhs)*same).max():.3f}, planted Ricci term {abs((lhs-rhs-pl)*same).max():.3f}; max|E'|/E {max(np.abs(np.linalg.eigvalsh((lhs*same+(lhs*same).conj().T)/2)))/D[1]:.3f} (crude), 2sup|S| {2*sup:.3f}")
test(-1.2*x0+.8*x0@x0,x0@x0+.3*x0,"class potential, class perturbation (all functions, degenerate levels)")
test(-1.2*x0+.8*x0@x0,x1+.6*(x0@x3+x3@x0)/2+x2@x2,"class potential, general perturbation")
test(-1.0*x0+.7*(x1@x3+x3@x1)/2+.5*x2@x2+.4*x2,x1+.6*(x0@x3+x3@x0)/2-.8*x0@x0,"general potential, general perturbation")
test(-1.2*x0+.8*x0@x0,x1,"class potential, v = x_1: the supremum of S is wasteful",K=3)
print("time %.0f s"%(time.time()-t0))
