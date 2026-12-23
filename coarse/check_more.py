import numpy as np
src=open(__file__.replace('check_more','check_exact')).read(); ns=dict(np=np); exec(src[src.index('def ising'):src.index("if 'I' in")],ns); fibres=ns['fibres']
rng=np.random.default_rng(11); Kc=.5*np.log(1+2**.5)
def solve(N,Ks,Kt):
    x=((np.arange(2**N)[:,None]>>np.arange(N))&1)*2-1; V=np.exp(.5*Ks*(x*np.roll(x,1,1)).sum(1))
    t=np.array([[np.exp(Kt),np.exp(-Kt)],[np.exp(-Kt),np.exp(Kt)]]); T=np.ones((1,1))
    for _ in range(N): T=np.kron(T,t)
    ev,psi=np.linalg.eigh(T*np.outer(V,V)); ev=np.maximum(ev[::-1]/ev[-1],1e-300); return x,-np.log(ev),psi[:,::-1]
def split(x,E,psi,L,M):
    p=np.exp(-E*L); k=(psi*p)@psi.T; lab=fibres(x,M); s=0; keep=0
    for u in range(lab.max()+1):
        i=np.flatnonzero(lab==u); b=k[np.ix_(i,i)]; s+=np.linalg.norm(b); f=psi[i,0]; keep+=f@b@f/(f@f)
    P=np.log(p.sum()**2/(p**2).sum()); Dc=2*np.log(s/np.sqrt((p**2).sum())); return P,Dc,P-Dc,-2*np.log(keep/p.sum()),(E*p).sum()/p.sum()
print("== F1 cutoff at fixed l/L, critical Ising, N=2L (N=16 in ex_RJ.log): fine part")
for N in (4,8,10,12):
    s=solve(N,Kc,Kc)
    for M in {4:(2,),8:(2,4),10:(5,),12:(3,6)}[N]:
        P,D,f,B,U=split(*s,N//2,M); print(f" N={N} l/L={2*M/N:.2f} M={M}: P={P:.4f} fine={f:.4f} B={B:.4f} U*L={U*N/2:.3f}  bound from (FG) with kappa=2.83: {-2*np.log(max(1e-9,1-M/2.83*U)):.4f}")
print("== F2 MUST FAIL: spatial antiferromagnet (order alternates from site to site, block sums of even blocks cannot see it), N=12, L=6")
for K in (.2,Kc,.8):
    s=solve(12,-K,K); print(f" K={K:.3f} "+" ; ".join("M=%d: P=%.4f Dc=%.4f fine=%.4f"%((M,)+split(*s,6,M)[:3]) for M in (2,3,4,6)))
print("== F3 Theorem D on random kernels k>=0 with entries >=0: (1+t)^.5 <= exp(H*/2)(1+(2S)^.5); planted: without S")
bad=miss=0; worst=0
for it in range(2000):
    n=12; r=rng.integers(2,8); a=rng.random((n,r))**rng.integers(1,9); k=a@np.diag(rng.random(r)**4)@a.T; ev,ps=np.linalg.eigh(k); ev=np.maximum(ev[::-1],0); ps=ps[:,::-1]; ev=ev/ev[0]
    lab=rng.integers(0,rng.integers(1,6),n); us=np.unique(lab); k=(ps*ev)@ps.T
    kap=np.array([[np.linalg.norm(k[np.ix_(lab==u,lab==v)]) for v in us] for u in us])/np.linalg.norm(k)
    Hs=-2*np.log(np.linalg.eigvalsh(kap)[-1]); keep=sum((ps[lab==u,0]@ps[lab==u])**2/(ps[lab==u,0]**2).sum() for u in us); S=(ev**2*(1-keep)).sum(); t=(ev**2).sum()-1
    bad+=np.sqrt(1+t)>np.exp(Hs/2)*(1+np.sqrt(2*max(S,0)))+1e-9; miss+=np.sqrt(1+t)>np.exp(Hs/2)*(1+.1*np.sqrt(2*max(S,0)))+1e-9; worst=max(worst,(np.sqrt(1+t)*np.exp(-Hs/2)-1)/np.sqrt(2*S+1e-15))
print(f" violations {bad} of 2000; planted (S term divided by 10) caught {miss}; largest share of the S term used {worst:.2f}")
print("== F4 free gluons (3 colours x photons of check_gauss, N=96, zero modes left out): fine part and the linear bound of Theorem B/FG")
g=open(__file__.replace('check_more','check_gauss')).read().split('print("=== A1')[0]; n2={}; exec(g,n2)
for nb in (4,8,16,32):
    M=96//nb; P,D,f=n2['photon'](nb,M,48); x=np.arange(96); h=2-2*np.cos(2*np.pi*x/96); X=(h[:,None,None]+h[None,:,None]+h[None,None,:]).ravel()[1:]; w=2*np.arcsinh(np.sqrt(X)/2); U=6*(w/np.expm1(w*48)).sum()
    print(f" l/L={2/nb:.4f}: 3P={3*P:.3f} 3Dc={3*D:.4f} fine={3*f:.5f} ; (l/kappa)U with kappa=pi: {M/np.pi*U:.3f}, kappa=1: {M*U:.3f}")
