# routes-v3, direction 1: weight of states with non-zero momentum, read from sheared boxes.
import numpy as np, itertools, time
t0=time.time()
def confs(w):
    i=np.arange(2**w)[:,None]
    return 1-2*((i>>np.arange(w))&1)
def ising2d(w,K,h):
    s=confs(w).astype(float)
    v=np.exp(0.5*K*(s*np.roll(s,-1,1)).sum(1)+0.5*h*s.sum(1))
    T=v[:,None]*np.exp(K*(s@s.T))*v[None,:]
    return T/np.linalg.eigvalsh(T)[-1]
def perm(w,a):
    s=confs(w); s=np.roll(s,a,1); return (((1-s)//2)*(1<<np.arange(w))).sum(1)
def data(T,K,h):
    w=2*T; M=ising2d(w,K,h); A=np.linalg.matrix_power(M,T)
    Z1=np.trace(A); A2=A@A; Z2=np.trace(A2); Z3=np.sum(A2*A)
    P=2*np.log(Z1)-np.log(Z2); c=np.log(Z1)-2*np.log(Z2)+np.log(Z3)
    r=np.array([A[np.arange(2**w),perm(w,a)].sum()/Z1 for a in range(w)])
    return P,1-r.mean(),c,-np.log(r[T])
print("== A1. 2D Ising, box T x 2T, zero field: P, Q=weight of p!=0, c (OBSERVABLE Thm 4)")
for K in (0.2,0.3,0.4406868,0.6,0.8):
    print("K=%.4f "%K," ".join("T=%d: P=%.4f Q=%.2e c=%.2e |"%((T,)+data(T,K,0.0)[:3]) for T in (2,3,4)))
print("== A2. ordered Ising in a weak field: field tuned to P0=0.029, then to 0.058. tolerance dh of P; change of Q")
def tune(T,K,P0):
    lo,hi=1e-5,3.0
    for _ in range(40):
        m=(lo*hi)**.5
        if data(T,K,m)[0]>P0: lo=m
        else: hi=m
    return m
for K in (0.6,0.8):
    for T in (2,3,4):
        h0=tune(T,K,0.029);h1=tune(T,K,0.058)
        d0=data(T,K,h0);d1=data(T,K,h1)
        print("K=%.1f T=%d h0=%.4f dh=%.5f  dlogP/dh=%.1f  Q0=%.2e Q1=%.2e dlogQ/dh=%.2f  c0=%.4f c1=%.4f"%(K,T,h0,h0-h1,np.log(2)/(h0-h1),d0[1],d1[1],np.log(d1[1]/d0[1])/(h0-h1),d0[2],d1[2]),flush=True)
    h=tune(5,K,0.029) if K==0.8 else None
print("== A3. 4D free fields, box 1 x 2^3 (time 1): Q")
def Q4(m,pol,nk=6,ng=4):
    r=np.arange(-nk,nk+1); k=np.pi*np.array(list(itertools.product(r,r,r)),float)
    if m==0: k=k[np.abs(k).sum(1)>0]
    x=np.exp(-np.sqrt(m*m+(k*k).sum(1)))
    out=[]
    for a in itertools.product(range(2*ng),repeat=3):
        ph=np.exp(1j*k@(np.array(a)/ng)); out.append(np.exp(-pol*np.log(np.abs(1-x*ph)/(1-x)).sum()))
    P=pol*(-np.log(np.tanh(np.sqrt(m*m+(k*k).sum(1))/2))).sum()
    return 1-np.mean(out),P
print("photon (oscillators only; fluxes can only raise Q): Q>=%.4f  P_osc=%.3f"%Q4(0,2))
for m in (0.5,2,4,6,8,10): print("scalar m=%.1f: Q=%.4e P=%.4e"%((m,)+Q4(m,1)))
print("== A4. first lemma, P_shear<=P_straight, i.e. q(2W)<=2q(W). free scalar 4D, section (n,w2)x w3=(1,2)x2, shift 1")
def Psec(W,m,a,nk=14):
    r=np.arange(-nk,nk+1); m4,m2,m3=np.meshgrid(r,r,r,indexing='ij')
    k2=(2*np.pi*(m4-m2*a/2))**2+(np.pi*m2)**2+(np.pi*m3)**2
    return -np.log(np.tanh(W*np.sqrt(k2+m*m)/2)).sum()
for W in (1,2,4): print("W=%d"%W," ".join("m=%.2f: %.3e/%.3e"%(m,Psec(W,m,1),Psec(W,m,0)) for m in (0.01,1,4,8)))
print("== A5. the same for the 3D Ising model, section n x w2 with shift a, all W=1..6; worst P_a-P_0 and worst q(2W)/2q(W)")
def ising3(n,w2,a,K,h,J2=0.0):
    N=n*w2; s=confs(N).astype(float); idx=lambda t,y:(t%n)*w2+((y+a*(t//n))%w2)
    e=np.zeros(2**N)
    for t in range(n):
        for y in range(w2):
            i=idx(t,y); e+=K*s[:,i]*(s[:,idx(t+1,y)]+s[:,idx(t,y+1)])+h*s[:,i]
            if J2: e+=J2*s[:,i]*(s[:,idx(t+1,y+1)]+s[:,idx(t+1,y-1)])
    v=np.exp(0.5*(e-e.max())); T=v[:,None]*np.exp(K*(s@s.T-N))*v[None,:]
    ev=np.clip(np.linalg.eigvalsh(T),0,None); return np.log(np.maximum(ev,1e-300))+e.max()+K*N
def lz(L,W): 
    y=W*L; m=y.max(); return m+np.log(np.exp(y-m).sum())
viol=0;tot=0
for (n,w2,a) in ((2,4,2),(2,4,1),(3,3,1),(2,5,2)):
    worst=(-9,);wr=(0,)
    for K in (0.05,0.1,0.15,0.2,0.2217,0.25,0.3,0.5):
        for h in (0,0.01,0.1):
            L0=ising3(n,w2,0,K,h);La=ising3(n,w2,a,K,h)
            for W in range(1,7):
                P0=2*lz(L0,W)-lz(L0,2*W);Pa=2*lz(La,W)-lz(La,2*W)
                q=lz(L0,W)-lz(La,W); q2=lz(L0,2*W)-lz(La,2*W); tot+=1; viol+= (Pa-P0>1e-9)
                worst=max(worst,(Pa-P0,K,h,W,P0,q)); 
                if q>1e-9: wr=max(wr,(q2/(2*q),K,h,W,P0,q))
    print("section",(n,w2,a),"max(Pa-P0)=%.3e at K=%.3f h=%.2f W=%d (P0=%.3f q=%.2e)"%worst,"| max q(2W)/2q(W)=%.4f at K=%.3f h=%.2f W=%d (P0=%.3f q=%.2e)"%wr,flush=True)
print("violations of P_a<=P_0:",viol,"of",tot, " time %.0fs"%(time.time()-t0))
