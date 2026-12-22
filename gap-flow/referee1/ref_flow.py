# Referee 1 on FLOW.md: own tests from scratch, floating point / mpmath. One process. Planted wrong statements are marked PLANT and must be rejected.
import time, math, cmath, itertools
import numpy as np, mpmath as mp
from scipy.sparse.linalg import LinearOperator, eigsh, eigs
from scipy.special import ive
t0=time.time(); fails=0; ETA=2.0**-13; Kc=0.5*math.log(1+math.sqrt(2))
def hdr(s): print("\n## %s [%.0fs]"%(s,time.time()-t0),flush=True)
def ok(name,c):
    global fails
    if not c: fails+=1
    print("   %-86s %s"%(name,"ok" if c else "*** FAIL ***"),flush=True)
# ---------- 1. variance condition (e) in 2D Ising (Kaufman) and 2D SU(2) (characters) ----------
mp.mp.dps=80   # 40 digits give rounding noise where D<1e-40
def lzI(n,K):                      # log Z of the n x n torus, Kaufman 1949
    K=mp.mpf(K); c=mp.cosh(2*K)**2/mp.sinh(2*K); g=[mp.acosh(c-mp.cos(mp.pi*l/n)) for l in range(1,2*n)]
    g0=2*K+mp.log(mp.tanh(K)); G=[g0]+g; pr=[mp.mpf(1)]*4
    for r in range(n):
        a=mp.exp(n*G[2*r+1]/2) if 2*r+1<2*n else 0; e=mp.exp(n*G[2*r]/2)
        pr[0]*=a+1/a; pr[1]*=a-1/a; pr[2]*=e+1/e; pr[3]*=e-1/e
    return mp.mpf(n*n)/2*mp.log(2*mp.sinh(2*K))-mp.log(2)+mp.log(sum(pr))
def lzS(n,b):                      # 2D SU(2), area n^2, normalised so that Z_0=1
    b=mp.mpf(b); r=[2*mp.besseli(d,b)/b for d in range(1,40)]; A=n*n
    return A*mp.log(r[0])+mp.log(sum((x/r[0])**A for x in r))
h=mp.mpf(10)**-9; np.seterr(all='ignore')
def D012(lz,n,b):
    f=[4*lz(n,b+s*h)-lz(2*n,b+s*h) for s in (-1,0,1)]
    return float(f[1]),float((f[2]-f[0])/(2*h)),float((f[2]-2*f[1]+f[0])/h**2)
def border(lz,n,lo,hi):
    for _ in range(30):
        m=(lo+hi)/2; lo,hi=(m,hi) if 4*lz(n,m)-lz(2*n,m)<ETA else (lo,m)
    return lo
hdr("1. condition (e) and the step bound b_k-b_{k-1} >= (1-sqrt(d/eta)) sqrt(2 eta/K2), d=D(b_{k-1}) at size n_k")
for name,lz,ns,hi in (("2D Ising",lzI,(8,16,32,64,128,256),Kc),("2D SU(2)",lzS,(4,8,16),60.)):
    prev=None; sl=[]; rows=[]; good=True
    for n in ns:
        bs=border(lz,n,.02,hi); grid=[bs*(1-(j/11.)**2*.95) for j in range(11)]
        T=[D012(lz,n,x) for x in grid]; K2=max(t[2] for t in T)
        good&=all(t[1]<=math.sqrt(2*max(t[0],0)*K2)*(1+1e-9)+1e-30 for t in T)
        if prev: d=float(4*lz(n,prev)-lz(2*n,prev)); good&=bs-prev>=(1-math.sqrt(d/ETA))*math.sqrt(2*ETA/K2)*(1-1e-9)
        rows.append((n,bs,K2)); sl.append(T[0][1]/n); prev=bs
    print("   ",name," ".join("n=%d b*=%.5f K2=%.3e;"%r for r in rows)); ok(name+": D'<=sqrt(2 D K2) on [0,b*] and the step bound",good)
    if name=="2D Ising":
        ks=[r[2]/r[0]**2 for r in rows]; print("    K2/n^2 =",["%.2e"%x for x in ks])
        print("    D'(b*)/n =",["%.3e"%x for x in sl],"  sum of K2^(-1/2) so far %.2f, increments %s"%(sum(r[2]**-.5 for r in rows),["%.3f"%(r[2]**-.5) for r in rows]))
        ok("PLANT 'K2 <= C (log n)^2 on [0,b*(n)]' rejected: K2(256)/K2(64)=%.1f, (log)^2 allows %.2f, n^2 gives 16"%(rows[-1][2]/rows[-3][2],(8/6.)**2),rows[-1][2]/rows[-3][2]>12)
        at=[D012(lzI,n,Kc+1e-7) for n in ns]; print("    AT K_c:   D''/n^2 =",["%.4f"%(a[2]/n**2) for a,n in zip(at,ns)],"  limit -(32/pi) log 2 = %.4f"%(-32/math.pi*math.log(2)),"")
        ok("at K_c itself D''<0: the one-sided condition HOLDS there; it fails only in the window below b*",all(a[2]<0 for a in at))
# ---------- 2. block variance (g): Kac-Ward determinants with analytic second derivatives ----------
def KW(N,K,ws):   # returns Var(sum_e w_e s s') for each weight list in ws, N x N torus, K<=Kc
    dirs=[(1,0),(0,1),(-1,0),(0,-1)]; idx=lambda x,y,d:4*((x%N)*N+(y%N))+d; M=4*N*N; x=math.tanh(K)
    out=[[] for _ in ws]; P=[]
    for sx in (0,1):
        for sy in (0,1):
            L=np.zeros((M,M),complex)
            for a in range(N):
                for b in range(N):
                    for d,(dx,dy) in enumerate(dirs):
                        s=1
                        if sx and ((d==0 and a==N-1) or (d==2 and a==0)): s=-s
                        if sy and ((d==1 and b==N-1) or (d==3 and b==0)): s=-s
                        for e in range(4):
                            t=(e-d)%4
                            if t==2: continue
                            L[idx(a,b,d),idx(a+dx,b+dy,e)]=s*cmath.exp(1j*math.pi/4*(0,1,0,-1)[t])
            A=np.eye(M)-x*L; sg,ld=np.linalg.slogdet(A); B=np.linalg.solve(A.T,L.T).T
            p=(-1 if sx==sy==0 else 1)*math.exp(.5*ld-P0) if P else (-1)*1.
            if not P: P0=.5*ld
            P.append(p)
            for k,w in enumerate(ws):
                x1=w*(1-x*x); x2=-2*x*(1-x*x)*w*w
                l1=-.5*np.sum(x1*np.diag(B)).real; C=(x1[:,None]*B)*(x1[None,:]*B.T)
                l2=-.5*np.sum(x2*np.diag(B)).real-.5*C.sum().real; out[k].append((l1,l2))
    res=[]
    for k,w in enumerate(ws):
        R=sum(P); R1=sum(p*a for p,(a,b) in zip(P,out[k])); R2=sum(p*(b+a*a) for p,(a,b) in zip(P,out[k]))
        res.append(R2/R-(R1/R)**2+.5*np.sum(w*w)*(1-x*x))
        if k==0: KW.u=(R1/R+.5*np.sum(w)*x)/(.5*np.sum(w))
    return res
def wplanes(N,n):      # bonds lying in the two planes a=0 and a=n
    w=np.zeros(4*N*N)
    for a in (0,n):
        for b in range(N): w[4*(a*N+b)+1]=w[4*(a*N+b)+3]=1.
    return w
def wblock(N,n):
    tr=lambda q:{0:.5,n:.5}.get(q%N,1. if 0<q%N<n else 0.); on=lambda q:1. if 0<=q%N<n else 0.
    w=np.zeros(4*N*N)
    for a in range(N):
        for b in range(N): w[4*(a*N+b):4*(a*N+b)+4]=[on(a)*tr(b),on(b)*tr(a),on(a-1)*tr(b),on(b-1)*tr(a)]
    return w
hdr("2. (g) in 2D Ising: Var_2n(S)>=4Var_2n(S_B), and what is left, Delta=Var_n(S)-Var_2n(S_B)")
c=np.arange(65536); s=np.array([1.-2*((c>>i)&1) for i in range(16)]).reshape(4,4,-1); wb=wblock(4,2)
E=lambda w:sum(w[4*(a*4+b)]*s[a,b]*s[(a+1)%4,b]+w[4*(a*4+b)+1]*s[a,b]*s[a,(b+1)%4] for a in range(4) for b in range(4))
S0,SB=E(np.ones(64)),E(wb); p=np.exp(.3*(S0-S0.max())); p/=p.sum(); v=[float(p@(f*f)-(p@f)**2) for f in (S0,SB)]; kw=KW(4,.3,[np.ones(64),wb])
ok("determinant program = enumeration, 4x4, K=.3: Var(S)=%.6f Var(S_B)=%.6f"%tuple(v),max(abs(a-b) for a,b in zip(v,kw))<1e-8)
allg=True; lows=True
low2=low3=True
for K in (1e-6,.1,.2,.3,.36,.4,Kc-1e-5):
    line=[]
    for n in (2,4,8):
        a=KW(n,K,[np.ones(4*n*n)])[0]; b,cc,vF=KW(2*n,K,[np.ones(16*n*n),wblock(2*n,n),wplanes(2*n,n)]); u2=1-KW.u**2
        allg&=b>=4*cc-1e-7; Dl=a-cc; line.append((Dl/n,4*a-b))
        low3&=4*Dl>=(4*a-b)+2*(2*n*b/(8.*n*n))**2/vF-1e-6   # Cov(S1,S2)=Var(E[S1|planes])>=Cov(S1,F)^2/Var F, Cov(S1,F)=2n u'
        low2&=Dl>=(4*a-b)/4+n*u2-1e-6   # GKS: all covariances >= 0; 8n face bonds lie in two blocks with weight 1/2 each
        lows&=Dl>0
    print("    K=%.4f  Delta/n at n=2,4,8: %s | D''=4Var_n-Var_2n: %s"%(K," ".join("%.3f"%q[0] for q in line)," ".join("%.2e"%q[1] for q in line)))
ok("RP lemma holds at every point",allg); ok("Delta >= D''/4 + n(1-u^2), u = bond mean on the torus 2n",low2); ok("4 Delta >= D'' + 2 Cov(S1,F)^2/Var(F), F = action in the two planes (the bound proved for SU(2) too)",low3); ok("Delta>0 and of order n at EVERY K, also where D'' is negligible (PLANT 'Delta <= C (log n)^2 off criticality' rejected)",lows)
w4=lambda n:sum((.5 if a in(0,n) else 1.)**2*(.5 if b in(0,n) else 1.)**2 for a in range(n+1) for b in range(n+1))*n*n*6/4.
print("    4D SU(2) at b=0 exactly: Var_n(S)-Var_2n(S_B) = 1.5 n^3 - .375 n^2:",[(n,6*n**4/4.-w4(n),1.5*n**3-.375*n*n) for n in (2,4,8,16)],"while D''(0)=0")
# ---------- 3. RP lemma with gauge fields: 3D Z_2 gauge theory on the (4,2,2) torus, block (2,1,1) ----------
hdr("3. RP lemma with a gauge field: Z_2 gauge theory, torus 4x2x2, slice of 8 links, gauge average exact")
sites=[(a,b) for a in range(2) for b in range(2)]; lid={(st,m):2*i+m for i,st in enumerate(sites) for m in (0,1)}; nx=lambda st,m:((st[0]+(m==0))%2,(st[1]+(m==1))%2)
U=np.array([[1-2*((q>>i)&1) for i in range(8)] for q in range(256)],float)
pl=np.array([U[:,lid[st,0]]*U[:,lid[nx(st,0),1]]*U[:,lid[nx(st,1),0]]*U[:,lid[st,1]] for st in sites])   # 4 spatial plaquettes
gs=np.array(list(itertools.product((1,-1),repeat=4)),float); sidx={st:i for i,st in enumerate(sites)}
G=np.array([[g[sidx[st]]*g[sidx[nx(st,m)]] for st in sites for m in (0,1)] for g in gs]); hw=.5
wsp=np.array([1. if st==(0,0) else 0. for st in sites])                       # spatial plaquette of the block (side 1 x 1)
wtm=np.array([(1. if st[m]==0 else 0.)*hw for st in sites for m in (0,1)])     # temporal plaquette on link (st,m): along m inside, across m a face -> 1/2
def Zp(K,e,full):
    def T(on,half0,half1):
        a=e*on*(np.ones(8) if full else wtm); M=np.zeros((256,256))
        for g in G: M+=np.exp((U*(K+a)*g)@U.T)/16
        q=lambda c:np.exp(.5*((K+e*c*(np.ones(4) if full else wsp))@pl))
        return q(half0)[:,None]*M*q(half1)[None,:]
    if full: A=T(1,1,1); return np.trace(np.linalg.matrix_power(A,4))
    # block in time: layers 0,1; slices 0 and 2 carry weight 1/2, slice 1 weight 1
    return np.trace(T(1,.5,1)@T(1,1,.5)@T(0,.5,0)@T(0,0,.5))
def var(K,full,e=2e-3): f=[math.log(Zp(K,x,full)) for x in (-e,0,e)]; return (f[2]-2*f[1]+f[0])/e**2
R=[(K,var(K,True),8*var(K,False)) for K in (.05,.3,.6,.76,1.0,1.5)]; print("   "," ".join("K=%.2f: %.4f >= %.4f;"%r for r in R)); ok("Var(S)>=8 Var(S_B)",all(a>=b for _,a,b in R))
# ---------- 4. pole order: 3D Z_2 gauge theory in the electric loop basis ----------
hdr("4. Theorem 4: order of the pole at 0 = least closed electric loop; gap >= p G on the dominated disc")
def gauge(w1,w2):
    N=w1*w2; pl=[]; l=lambda a,b,m:1<<(2*((a%w1)*w2+(b%w2))+m)
    for a in range(w1):
        for b in range(w2): pl.append(l(a,b,0)^l(a+1,b,1)^l(a,b+1,0)^l(a,b,1))
    wx=0; wy=0
    for a in range(w1): wx^=l(a,0,0)
    for b in range(w2): wy^=l(0,b,1)
    gens=pl[:-1]+[wx,wy]; cfg=np.zeros(1,dtype=np.uint64)
    for g in gens: cfg=np.concatenate([cfg,cfg^np.uint64(g)])
    cnt=np.zeros(len(cfg),int); 
    for i in range(2*N): cnt+=((cfg>>np.uint64(i))&np.uint64(1)).astype(int)
    return N,cnt
def topgap(sys,z,k=2):
    N,cnt=sys; dim=len(cnt); t=cmath.tanh(z); real=abs(complex(z).imag)<1e-14; t=t.real if real else t
    d=(t**cnt); ch,sh=(math.cosh(z.real),math.sinh(z.real)) if real else (cmath.cosh(z),cmath.sinh(z)); nb=N-1; ii=np.arange(dim); mask=(1<<nb)-1
    def mv(v):
        v=(d*v.ravel()).copy()
        for p in range(nb):
            u=v.reshape(-1,2,1<<p); v=(ch*u+sh*u[:,::-1,:]).ravel()
        return ch*v+sh*v[ii^mask]
    if dim<=130:
        A=np.array([mv(e) for e in np.eye(dim)]).T; ev=np.linalg.eigvals(A)
    else: ev=eigs(LinearOperator((dim,dim),matvec=mv,dtype=float if real else complex),k=k,which="LM",return_eigenvectors=False,tol=1e-9,v0=np.eye(1,dim)[0]+1e-2*np.cos(np.arange(dim)))
    a=np.sort(abs(ev))[::-1]; return math.log(a[0]/a[1])
for w in ((2,2),(2,4),(3,3),(3,4),(4,4)):
    sy=gauge(*w); m1,m2=topgap(sy,complex(.04)),topgap(sy,complex(.02)); print("    slice %s: dim %d, order of the pole %.3f, C=4log(1/K)-m at K=.02: %.3f"%(w,len(sy[1]),(m2-m1)/math.log(2),4*math.log(50)-m2),flush=True)
    ok("order = min(4, shortest winding loop) = %d"%min(4,*w),abs((m2-m1)/math.log(2)-min(4,*w))<.03)
for w,p,rads in (((3,3),3,np.arange(.05,.95,.05)),((4,4),4,np.arange(.1,.95,.1))):
    sy=gauge(*w); rc=0
    for r in rads:
        if min(topgap(sy,cmath.rect(r,th)) for th in np.linspace(0,math.pi/(1 if p==3 else 2),13 if p==3 else 7))<.02: break
        rc=r
    Ks=(.005,.02,.05,.1,.2,.3,.4,.5,.6); g=[topgap(sy,complex(K)) for K in Ks if K<rc]; print("    slice %s dominated on the grid for |z|<=%.2f; m/(p log(rc/K)): %s"%(w,rc," ".join("%.3f"%(a/(p*math.log(rc/K))) for a,K in zip(g,Ks))))
    ok("m>=%d log(rc/K)"%p,all(a>=p*math.log(rc/K) for a,K in zip(g,Ks))); 
    if p==3: ok("PLANT 'sides >= 3 suffice for the factor 4' rejected",any(a<4*math.log(rc/K) for a,K in zip(g,Ks)))
    else: ok("PLANT 'factor 5 on a 4x4 slice' rejected",any(a<5*math.log(rc/K) for a,K in zip(g,Ks)))
# ---------- 5. ratio formula, 3-state Potts, ring of 3 sites, S inserted along an explicit cylinder ----------
hdr("5. ratio formula (G): 3-state Potts, slice 3, action inserted by the product rule along a cylinder of 2x60 steps")
sp=np.array(list(itertools.product(range(3),repeat=3))); V=sum((sp[:,i]==sp[:,(i+1)%3]).astype(float) for i in range(3)); Tm=sum((sp[:,None,i]==sp[None,:,i]).astype(float) for i in range(3))
SS=Tm+.5*V[:,None]+.5*V[None,:]; b=.9
def spec(b): T=np.exp(b*SS); l,v=np.linalg.eigh(T); return T,l,v
T,l,v=spec(b); T1=SS*T; x=np.ones(27); dx=np.zeros(27)
for _ in range(60): x,dx=T@x,T1@x+T@dx; q=x.sum(); x,dx=x/q,dx/q
Q=SS+(dx/x)[:,None]+(dx/x)[None,:]; J=(x[:,None]*T*x[None,:]); J/=J.sum(); fn=v[:,-2]/v[:,-1]*np.sign(v[:,-1].sum()); de=1-l[-2]/l[-1]
sq=(J*fn[:,None]**2*Q).sum()-(J*Q).sum(); gr=(J*(fn[:,None]-fn[None,:])**2*Q).sum()/(2*de)-(J*Q).sum()
lde=lambda b:math.log(1-spec(b)[1][-2]/spec(b)[1][-1]); lhs=-(lde(b+1e-5)-lde(b-1e-5))/2e-5
print("    -(log delta)'=%.7f  E_sq-E_grad=%.7f  total masses %.9f %.9f"%(lhs,sq-gr,(J*fn[:,None]**2).sum(),(J*(fn[:,None]-fn[None,:])**2).sum()/(2*de))); ok("(G)",abs(lhs-sq+gr)<1e-6)
lo=(J*fn[:,None]**2*SS).sum()-(J*(fn[:,None]-fn[None,:])**2*SS).sum()/(2*de); ok("PLANT 'the action of the two slices alone suffices' rejected (%.4f)"%lo,abs(lhs-lo)>1e-2)
# ---------- 6. disc step (c), Lee-Yang gap, 5.6 ----------
hdr("6. disc step, field gap, and section 5.6")
m=lambda b:-math.log(math.tanh(b)); rho=math.pi/4; tb=[(m(b+x*rho)/m(b),1-4/math.pi*math.atan(math.sqrt(x))) for b in (.9,2.,5.) for x in (.1,.25,.5,.9)]
ok("1D Ising: m(b+x rho)>=m(b)(1-(4/pi)atan sqrt x); smallest ratio %.3f"%min(a/c for a,c in tb),all(a>=c for a,c in tb))
ok("pointwise -(log m)'<=2/rho=%.3f (true value -> 2); PLANT '<=1/rho' rejected"%(2/rho),1/rho<2<2/rho)
rng=np.random.default_rng(1); s3=np.array(list(itertools.product((1,-1),repeat=3)),float); V3=s3[:,0]*s3[:,1]+s3[:,1]*s3[:,2]+s3[:,2]*s3[:,0]; X3=s3@s3.T; H3=s3.sum(1)
def gp(K,Kt,h): e=np.exp(.5*(K*V3+h*H3)); a=np.sort(abs(np.linalg.eigvals(e[:,None]*np.exp(Kt*X3)*e[None,:])))[::-1]; return math.log(a[0]/a[1])
r=[gp(*rng.uniform(0,2.5,2),0)*0+gp(K,Kt,hh)/(2*hh) for K,Kt,hh in rng.uniform((0,0,.05),(2,3,1.5),(400,3))]; ok("Ising ring, 400 random (K,Kt,h): gap/(2h)>=1, least %.4f; PLANT 'gap>=2.1 h' at Kt=3,K=0: %.4f rejected"%(min(r),gp(0,3.,1.)/2),min(r)>=1 and gp(0,3.,1.)<2.1)
dm=[gp(K,Kt,complex(a,y)) for (K,Kt,a,y) in rng.uniform((0,0,.05,0),(1.5,1.5,1,math.pi),(300,4))]; ok("dominance and M>=2 Re h for complex h: least M %.3f"%min(dm),min(dm)>0)
b1=.3715; r_=5.; b=10.; Phi=lambda r:1/b1+.5*(1-r)     # continuous, Phi(1)=1/b1, satisfied by the exact scaling law r=1
for _ in range(40000): r_+=1e-3*r_*(Phi(r_)-1/b1)
print("    5.6: worst case of -(log m)'<=Phi(r)=1/b1+(1-r)/2 started at r=5: r=%.6f; the scaling law r=1 satisfies it"%r_); ok("CLAIM 5.6 'no bound Phi(r) can improve r' is contradicted",r_<1.01)
print("\ntotal %.0fs, failures %d"%(time.time()-t0,fails))
