# Locality: ring of N O(2) rotors in a field (massive), H=-Lap/2+sV, V=sum(1-cos x_i)+k sum(1-cos(x_i-x_{i+1})), s=b^2/4. Canonical A=grad phi, L^2 phi = -(V-<V>).
import numpy as np, time
from scipy.sparse.linalg import eigsh, LinearOperator, cg
def run(N,b,k,G):
    s=b*b/4; x=2*np.pi*np.arange(G)/G; n=np.fft.fftfreq(G,1/G); sh=(G,)*N; ax=lambda a,i:a.reshape((1,)*i+(G,)+(1,)*(N-1-i))
    X=[ax(x,i)*np.ones(sh) for i in range(N)]; T=sum(ax(n**2/2,i) for i in range(N)); V=sum(1-np.cos(z) for z in X)
    if N>1: V=V+k*sum(1-np.cos(X[i]-X[(i+1)%N]) for i in range(N if N>2 else 1))
    ap=lambda f:(np.fft.ifftn(T*np.fft.fftn(f.reshape(sh))).real+s*V*f.reshape(sh)).ravel(); M=G**N; OP=LinearOperator((M,M),matvec=ap,dtype=float)
    f0=np.exp(-b*sum(2*(1-np.abs(np.cos(z/2))) for z in X)).ravel(); w,U=eigsh(OP,k=2,which='SA',v0=f0,tol=1e-13); p=U[:,0]*np.sign(U[:,0].sum()); E0=w[0]
    pre=LinearOperator((M,M),matvec=lambda f:np.fft.ifftn(np.fft.fftn(f.reshape(sh))/(T+0.5*s+.3)).real.ravel(),dtype=float); pj=lambda f:f-p*(p@f)
    SH=LinearOperator((M,M),matvec=lambda f:pj(ap(pj(f))-E0*pj(f))+p*(p@f),dtype=float)
    v=V.ravel(); vm=p@(v*p); g,_=cg(SH,pj((v-vm)*p),rtol=1e-13,atol=0,maxiter=600,M=pre); f,_=cg(SH,-pj(g),rtol=1e-13,atol=0,maxiter=600,M=pre)
    der=lambda a,i,m:np.fft.ifft(np.fft.fft(a,axis=i)*ax((1j*n)**m*(np.abs(n)<G/2),i),axis=i).real
    p=p.reshape(sh); f=f.reshape(sh); ph=f/p; l=[der(p,i,1)/p for i in range(N)]; d=[der(f,i,1)/p-ph*l[i] for i in range(N)]; S=np.zeros(sh+(N,N))
    for i in range(N):
        S[...,i,i]=der(f,i,2)/p-2*d[i]*l[i]-ph*der(p,i,2)/p
        for j in range(i): S[...,i,j]=S[...,j,i]=der(der(f,i,1),j,1)/p-d[i]*l[j]-d[j]*l[i]-ph*der(der(p,i,1),j,1)/p
    S=S.reshape(-1,N,N)*b/2; lm=np.linalg.eigvalsh(S)[:,-1]; row=np.abs(S).sum(-1).max(-1); im=lm.argmax(); nu=(p**2).ravel(); typ=nu>np.exp(-4)*nu.max()
    G2=-(g.reshape(sh)/p*b/2*2).ravel()*-1
    r1=U[:,1]; e1=w[1]-E0; true=1/b-b/2*(r1@(v*r1)-vm)/e1
    print(f"b={b} k={k} N={N} G={G}: gap*4/b {4/b*e1:.4f} true C {true:+.4f} | canonical A: sup C {1/b+2*lm.max():.3f} at x/pi {[round(z.ravel()[im]/np.pi,2) for z in X]}, row-sum C {1/b+2*row.max():.3f}, typical (nu>e^-4 max) C {1/b+2*lm[typ].max():+.3f} | sup|S_1j| {[round(float(np.abs(S[:,0,j]).max()),3) for j in range(N)]} | min p/max p {p.min()/p.max():.1e}",flush=True)
t0=time.time()
for b,k in ((1.,.5),(2.,.5),(2.,2.),(3.,.5)):
    for N,G in ((1,24),(2,24),(3,20),(4,14 if b<3 else 16)): run(N,b,k,G)
run(5,1.,.5,10); print("time %.0f"%(time.time()-t0))
