#!/usr/bin/env python3
"""Flat fluctuation Hessian H0 of the first midpoint sub-step on Z^4 (blocked direction 0, links m = 1,2,3): certified l1 bounds of its inverse.
G~ = FFT inverse on 24^4, cut to |y|_max <= R and rounded to multiples of 2^-40; H0 G~ - 1 is computed in EXACT integer arithmetic; then
|H0^-1| <= |G~|/(1 - |H0 G~ - 1|) in every weighted l1 norm.  Weighted sums: floating point with a relative safety margin 1e-9."""
import numpy as np, itertools, sys, time
t0=time.time(); L=24; R=11; Q=2**40
th=2*np.pi*np.arange(L)/L; K=np.stack(np.meshgrid(th,th,th,th,indexing='ij'),-1)
H=np.zeros((L,)*4+(3,3),complex); f=np.exp(1j*K)
def add(col,w):                                   # col: dict m -> symbol of the loop
    for a,x in col.items():
        for b,z in col.items(): H[...,a-1,b-1]+=w*np.conj(x)*z
one=np.ones((L,)*4,complex)
for m in (1,2,3): add({m:one},4); add({m:one+f[...,0]},1)
for m,n in ((1,2),(1,3),(2,3)): add({m:one-f[...,n],n:f[...,m]-one},2)
g=np.fft.ifftn(np.linalg.inv(H)[...,0],axes=(0,1,2,3)).real                  # column of the link m0 = 1 at the origin (types 1,2,3 equivalent)
idx=np.arange(-R,R+1)%L; G=g[np.ix_(idx,idx,idx,idx)]; Gi=np.rint(G*Q).astype(np.int64)
P=R+2; S=2*P+1; X=np.zeros((S,)*4+(3,),np.int64); s=slice(2,2+2*R+1); X[s,s,s,s]=Gi
sh=lambda A,m,k: np.roll(A,-k,axis=m)             # value at y + k e_m; zero padding wide enough
E=np.zeros_like(X)
for m in (1,2,3): x=X[...,m-1]; E[...,m-1]+=4*x+2*x+sh(x,0,1)+sh(x,0,-1)
for m,n in ((1,2),(1,3),(2,3)):
    F=X[...,m-1]+sh(X[...,n-1],m,1)-sh(X[...,m-1],n,1)-X[...,n-1]
    E[...,m-1]+=2*(F-sh(F,n,-1)); E[...,n-1]+=2*(sh(F,m,-1)-F)
diag=int(E[P,P,P,P,0])/Q; E[P,P,P,P,0]-=Q
c=np.arange(-P,P+1); Y=np.stack(np.meshgrid(c,c,c,c,indexing='ij'),-1)
def dist(m):                                      # l1 distance of the midpoint of link (m,y) to the midpoint of (1,0)
    D=2*Y.copy(); D[...,m-1+1]+=1; D[...,1]-=1; return abs(D).sum(-1)/2
D=np.stack([dist(m) for m in (1,2,3)],-1)
print('H0(0,0)*G residual at the diagonal %.1e; sum |H0 G~ - 1| = %.2e (exact integers)'%(diag-1,abs(E).sum()/Q))
def norm(m): 
    w=np.exp(m*D); r=(abs(E)*w).sum()/Q; return (abs(X)*w).sum()/Q*(1+1e-9),r*(1+1e-9)
res={}
for m in (0,.1,.2,.3,.4,.5,.6): n,r=norm(m); res[m]=n/(1-r) if r<1 else np.inf; print('rate m = %.2f: sum e^(md)|H0^-1| <= %.4f   (residual %.1e)'%(m,res[m],r))
print('G00 = %.5f, largest eigenvalue of H0 on the grid %.3f, smallest %.3f'%(Gi[R,R,R,R,0]/Q,np.linalg.eigvalsh(H).max(),np.linalg.eigvalsh(H).min()))
# transport errors: frame site of the link (m,y) is y+m; comb path from the frame site of l0 in the order `od`; area swept by a step i at site z
def area_sums(od,wm=0.):
    s0=np.array([0,1,0,0]); pos={d:k for k,d in enumerate(od)}
    def step(z,i): return sum(abs(z[...,j]-s0[j]) for j in range(4) if pos[j]>pos[i])
    un=np.eye(4,dtype=int); tot=0.; off=0.; A=abs(X)/Q
    for m in (1,2,3):                               # source link l' = (m,y), all loops containing it, all partner letters l
        w=lambda lm,off_: np.exp(wm*(abs(2*(Y+off_)+un[lm]-un[1]).sum(-1)/2))
        a=A[...,m-1]
        for k in (0,-1): b=Y+k*un[0]; ar=step(b+un[m],0); W=w(m,un[0] if k==0 else -un[0]); tot+=(a*ar*W).sum(); off+=(a*W).sum()
        for n in (1,2,3):
            if n==m: continue
            for base_off in (0,-1):               # l' is first (y) or third (y = base+n) letter of the loop (m,n) at base
                b=Y+base_off*un[n]; s1=step(b+un[m],n); s2=step(b+un[n],m)
                # letters of the loop in the order (m,b),(n,b+m),(m,b+n),(n,b): areas between them
                Ar={(0,1):s1,(0,2):s1,(1,2):0*s1,(1,3):s2,(2,3):s2,(0,3):s1+s2}; me=0 if base_off==0 else 2; o=-base_off
                offs=[(m,0*un[0]),(n,un[m]),(m,un[n]),(n,0*un[0])]
                for j in range(4):
                    if j==me: continue
                    lm,of=offs[j]; W=w(lm,of+base_off*un[n]); ar=Ar[tuple(sorted((me,j)))]; tot+=2*(a*ar*W).sum(); off+=2*(a*W).sum()
    return off,tot
for wm in (0,.1,.2,.3):
    best=min(((area_sums(od,wm),od) for od in itertools.permutations(range(4))),key=lambda t:t[0][1]) if wm==0 else (area_sums(best[1],wm),best[1])
    print('m = %.1f: entries off the diagonal %.4f, area sum %.4f (comb order %s) -> kappa_V/delta <= %.3f'%(wm,best[0][0],best[0][1],best[1],best[0][0]+2*best[0][1]))
print('planted: unweighted norm below 0.70 ->','REFUSED' if res[0]>.70 else 'accepted (BAD)','; %.0f s'%(time.time()-t0))
