# referee1: free fields and the proofs of Theorem C. Own code, written from the text of COARSE.md only.
import numpy as np
def grid(N):
    p=2*np.pi*np.arange(N)/N; return np.meshgrid(p,p,p,indexing='ij')
def disp(x):
    w=2*np.arcsinh(np.sqrt(x)/2); return w,np.sinh(w)
def fine(M,r,kind,line=False,mult=1):
    """blocks of M sites, L = r*M, slice side mult*2L. returns P, Dc (zero mode left out)"""
    L=r*M; N=2*L*mult; nb=N//M; p=grid(N); x=sum(4*np.sin(q/2)**2 for q in p); x.flat[0]=1.
    w,s=disp(x); cp=1/(s*np.tanh(w*L/2)); cm=np.tanh(w*L/2)/s; cp.flat[0]=cm.flat[0]=0
    lc=np.log(cp.ravel()[1:]/cm.ravel()[1:]); pol=2 if kind=='photon' else 1
    P=pol*lc.sum()/2
    one=np.array([abs(np.exp(1j*q*np.arange(M)).sum())**2/M**2 for q in 2*np.pi*np.arange(N)/N])
    box=one[:,None,None]*one[None,:,None]*one[None,None,:]
    fold=lambda a:a.reshape(M,nb,M,nb,M,nb).sum((0,2,4))      # p = q + 2 pi j/M : index i = b + nb*j
    qs=2*np.pi*np.arange(nb)/nb; Q=[4*np.sin(g/2)**2 for g in np.meshgrid(qs,qs,qs,indexing='ij')]
    if kind=='scalar':
        a,b=fold(box*cp).ravel()[1:],fold(box*cm).ravel()[1:]; return P,.5*np.log(a/b).sum()
    det=[]
    for c in (cp,cm):
        D=[]
        for i in range(3):
            sh=[1,1,1]; sh[i]=N; W=M**2*one.reshape(sh)
            D.append(fold((W if line else W*box)*c).ravel()[1:])
        q=[g.ravel()[1:] for g in Q]; det.append((q[0]*D[1]*D[2]+q[1]*D[0]*D[2]+q[2]*D[0]*D[1])/sum(q))
    return P,.5*np.log(det[0]/det[1]).sum()
print("== 1 free fields: l/L, M, P, Dc, fine, fine/(l/L)^3")
for kind in ('scalar','photon'):
    for r,Ms in ((2,(4,12)),(4,(4,8,12)),(8,(4,8))):
        for M in Ms:
            P,D=fine(M,r,kind); print(f"{kind} 1/{r} M={M:2d} P={P:.5f} Dc={D:.5f} fine={P-D:.6f} coef={(P-D)*r**3:.4f}")
P,D=fine(4,4,'photon',mult=2); print(f"photon slice 4L, 1/4 M=4: fine per (2L)^3 = {(P-D)/8:.6f}")
for M in (4,12):
    P,D=fine(M,4,'photon',line=True); print(f"photon, straight single lines 1/4 M={M}: fine={P-D:.5f} share={(P-D)/P:.2f}")
print("== 2 proof of C(b): largest eigenvalue of (1-B)^T(1-B) against -Delta on transverse fields, times lambda_M  (<=1 proves kappa=kappa_M)")
for M in (2,3,4):
    N=2*M; n=N**3; idx=np.arange(n).reshape(N,N,N); S=[np.eye(n)[np.roll(idx,-1,i).ravel()] for i in range(3)]   # (S_i f)(x)=f(x+e_i)
    d=np.vstack([S[i]-np.eye(n) for i in range(3)]); lap=d.T@d; blk=[np.kron(np.eye(3),0)]
    coord=np.array(np.unravel_index(np.arange(n),(N,)*3)); lam=4*np.sin(np.pi/2/M)**2
    B=np.zeros((3*n,3*n))
    for i in range(3):
        o=[k for k in range(3) if k!=i]; key=(coord[o[0]]//M)*2+coord[o[1]]//M; a=coord[i]%M; b0=coord[i]//M
        for z in range(n):
            for (pos,wt) in (((b0[z]*M+M-1)%N,(a[z]+1)/M),((b0[z]*M-1)%N,(M-1-a[z])/M)):
                src=np.where((key==key[z])&(coord[i]==pos))[0]; B[i*n+z,i*n+src]+=wt/len(src)
    u,sv,_=np.linalg.svd(d,full_matrices=False); lng=u[:,sv>1e-9]; T=np.eye(3*n)-lng@lng.T
    ev,V=np.linalg.eigh(T); V=V[:,ev>.5]; X=V.T@np.kron(np.eye(3),lap)@V; R=(np.eye(3*n)-B)@V; A=R.T@R
    e,U=np.linalg.eigh(X); z=e<1e-9; assert abs(A@U[:,z]).max()<1e-9
    H=U[:,~z]/np.sqrt(e[~z]); print(f"M={M} lambda_M*max = {lam*np.linalg.eigvalsh(H.T@A@H)[-1]:.6f}   (author's constant M^2 would allow {lam*M*M:.3f}); transverse image of B: {abs(d.T@B@V).max():.1e}")
print("== 3 (FG) in DISCRETE isotropic time, free massless scalar d=3: best kappa, and the bound kappa_M/(1+0.236 kappa_M/M)")
o=np.linspace(1e-3,2.6339157938,200001); c0=(1/o-1/np.sinh(o)).max(); print("sup(1/w-1/sinh w) =",round(c0,4))
for M in (2,3,4,6):
    kM=2*M*np.sin(np.pi/2/M); best=9
    for q in ([0,0,0],[np.pi,0,0],[np.pi]*3,[1,0,0],[2,1,.5],[np.pi,np.pi,0],[.3,.2,.1],[2.5,2.5,2.5]):
        j=np.arange(M); P1=[(qi+2*np.pi*j)/M for qi in q]; g=np.meshgrid(*P1,indexing='ij'); x=sum(4*np.sin(k/2)**2 for k in g).ravel(); x=np.maximum(x,1e-14)
        w,s=disp(x); v=1
        for k in P1: v=np.multiply.outer(v,np.exp(1j*np.outer(k,j)).sum(1)/M)
        v=v.ravel()/np.linalg.norm(v); u,_,_=np.linalg.svd(np.eye(len(v))-np.outer(v,v.conj())); F=u[:,:-1]
        a=F.conj().T@(s[:,None]*F); b=F.conj().T@((s/w)[:,None]*F); lb=np.linalg.cholesky(b); li=np.linalg.inv(lb); best=min(best,M*np.linalg.eigvalsh(li@a@li.conj().T)[0])
    print(f"M={M} kappa_discrete(min over 8 q)={best:.4f} bound={kM/(1+c0*kM/M):.4f} kappa_M={kM:.4f}")
print("== 4 free gluons L*U =",end=' ')
n=np.arange(-12,13); g=np.sqrt(sum(k*k for k in np.meshgrid(n,n,n))).ravel(); g=np.pi*g[g>0]; LU=6*(g/np.expm1(g)).sum(); lt=-6*np.log1p(-np.exp(-g/2)).sum()
print(f"{LU:.3f}; log(1+t(L/2;2L)) = {lt:.2f}; (l/kappa)U at 1/4, kappa=pi: {LU/4/np.pi:.3f}")
for e in (.029,.01):
    q=1-np.exp(-e/2); m1=LU/np.pi/q; m2=2*lt/np.pi/q; print(f"  P-Dc<=e={e}: m>={m1:.0f} with U itself, m>={m2:.0f} with the bound 2/L log(1+t); block links 3(2m)^3 = {24*m1**3:.1e}, {24*m2**3:.1e}")
