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
    S0=S*b/2; W1=[-2*z for z in l]; pairs=[(i,j) for i in range(N) for j in range(i)]
    nsq=sum(ax(n**2,i) for i in range(N)); kf=1/np.sqrt(1+nsq)**1.5; keep=1.
    for i in range(N): keep=keep*(np.abs(ax(n,i))<G/2)
    sm=lambda a:np.fft.ifftn(np.fft.fftn(a)*kf*keep).real
    def B(et):    # B_i = sum_j (d_j eta_ij - eta_ij d_j W), eta antisymmetric : div_nu B = 0
        Bv=[0]*N
        for q,(i,j) in enumerate(pairs):
            h=et[q]; Bv[i]=Bv[i]+der(h,j,1)-h*W1[j]; Bv[j]=Bv[j]-der(h,i,1)+h*W1[i]
        return Bv
    def fg(z,beta):
        et=z.reshape((len(pairs),)+sh); Bv=B([sm(h) for h in et]); D=np.stack([np.stack([der(Bv[i],j,1) for j in range(N)],-1) for i in range(N)],-2); S=S0+(D+np.swapaxes(D,-1,-2))/2
        w_,Q=np.linalg.eigh(S); top=w_.max(); ex=np.exp(beta*(w_-top)); Zs=ex.sum(); val=top+np.log(Zs)/beta; rho=np.einsum('...ia,...a,...ja->...ij',Q,ex/Zs,Q)
        # adjoint: d val = sum rho_ij d_j B_i = - sum (d_j rho_ij) B_i
        cv=[-sum(der(rho[...,i,j],j,1) for j in range(N)) for i in range(N)]; gr=[]
        for q,(i,j) in enumerate(pairs): gr.append(sm(-der(cv[i],j,1)-cv[i]*W1[j]+der(cv[j],i,1)+cv[j]*W1[i]))
        fg.top=top; return val,np.array(gr).ravel()
    from scipy.optimize import minimize
    z=np.zeros(len(pairs)*G**N); base=S0.reshape(-1,N,N); can=np.linalg.eigvalsh(base)[:,-1].max(); out=[]; best=can
    if CHECK:
        v_=np.random.default_rng(0).normal(size=z.size); print("gradient check",(fg(1e-4*v_,3.)[0]-fg(-1e-4*v_,3.)[0])/2e-4,fg(z,3.)[1]@v_)
    for beta,it in ((3,80),(10,120),(30,160),(100,200),(300,200)):
        r=minimize(fg,z,args=(beta,),jac=True,method='L-BFGS-B',options=dict(maxiter=it,maxfun=2*it,maxcor=12)); z=r.x; fg(z,beta); best=min(best,fg.top); out.append(round(1/b+2*float(fg.top),3))
    Sd=-2*(-1); print(f"b={b} k={k} N={N} G={G}: canonical C {1/b+2*can:.3f}, optimised sup C {1/b+2*best:.3f} (by temperature {out})",flush=True)

CHECK=True; run(2,1.,.5,12); CHECK=False
import sys
t0=time.time()
for a in sys.argv[1:]:
    N,b,k,G=a.split(','); run(int(N),float(b),float(k),int(G))
print("time %.0f"%(time.time()-t0))
