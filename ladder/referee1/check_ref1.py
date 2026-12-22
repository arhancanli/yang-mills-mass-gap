# Referee 1 on LADDER.md: own tests, written from scratch (floating point / Monte Carlo, not proofs).
import numpy as np, math, time, sys
from scipy.special import ive
from scipy.optimize import minimize
t0=time.time(); bad=0
def pr(*a): print(*a,flush=True)
def chk(name,ok):
    global bad; bad+=(not ok); pr("   ",("OK  " if ok else "FAIL"),name)
c1=11/(3*math.pi**2); C0=1/c1; l2=math.log(2); drop=0.172; kap=drop/l2
def gl(a,b,k,n):
    x,w=np.polynomial.legendre.leggauss(n); e=np.linspace(a,b,k+1); h=(e[1:]-e[:-1])/2; m=(e[1:]+e[:-1])/2
    return (m[:,None]+h[:,None]*x).ravel(),(h[:,None]*w).ravel()

pr("1. Four constant su(2) fields. x_4 integrated exactly, 3x3 singular values by quadrature (not the lane's 3x4 formula)")
u1,w1=gl(math.log(1e-5),math.log(6),50,6); u2,w2=gl(math.log(1e-8),0,50,5); u3,w3=gl(0,1,6,6)
s1=np.exp(u1)[:,None,None]; s2=s1*np.exp(u2)[None,:,None]; s3=s2*u3[None,None,:]
W=w1[:,None,None]*w2[None,:,None]*w3[None,None,:]*s1*s2*s2*(s1**2-s2**2)*(s1**2-s3**2)*(s2**2-s3**2)*np.exp(-(s1**2+s2**2+s3**2))
q3=s1**2*s2**2+s1**2*s3**2+s2**2*s3**2; A,B,C=s2**2+s3**2,s1**2+s3**2,s1**2+s2**2
J=lambda h:(W*np.exp(-h*q3)/np.sqrt((1+h*A)*(1+h*B)*(1+h*C))).sum()
C9=math.pi**4.5/W.sum(); N=C9*math.pi**1.5
hs=10.0**np.arange(2,10); v=np.array([N*h**3*J(h) for h in hs]); sl=np.diff(v)/math.log(10); a=sl[-1]; b=v[-1]-a*math.log(hs[-1])
hq=np.array([-(math.log(J(h*1.01))-math.log(J(h/1.01)))/(2*math.log(1.01)) for h in hs])
pr("   slope of h^3 J per unit log h:",sl.round(3)," b/a=%.3f"%(b/a)); pr("   <h q>:",hq.round(4)," 3-1/(log h+b/a):",(3-1/(np.log(hs)+b/a)).round(4))
sl1=16*(2*math.pi**2)**-4*a/8; pr("   one-site slope %.6f, 1/(8 pi^2)=%.6f"%(sl1,1/(8*math.pi**2)))
chk("Lemma 3 and the value 1/(8 pi^2)",abs(hq[-1]-(3-1/(math.log(hs[-1])+b/a)))<1e-3 and abs(sl1*8*math.pi**2-1)<.01)
chk("PLANTED 'no logarithm' (<hq>=3) is rejected at h=1e9",abs(hq[-1]-3)>0.03)

pr("2. Lemma 4, step (4), sentence 'an unflagged field is within M^C t of a flat field'. Constant field x1=s e1, x2=s e2, M=8")
def dist(s,M=8):
    ph=M*s; H=np.array([1.,0,0]),np.array([0,1.,0])
    def f(ang):
        n=np.array([math.sin(ang[0])*math.cos(ang[1]),math.sin(ang[0])*math.sin(ang[1]),math.cos(ang[0])])
        return max(math.sqrt(max(0,2-2*math.sqrt(math.cos(ph)**2+(math.sin(ph)*(e@n))**2))) for e in H)
    return min(minimize(f,[p,q],method="Nelder-Mead",options=dict(xatol=1e-10,fatol=1e-15)).fun for p in (.8,1.57) for q in (.3,.785,1.3))/M
R=[]
for s in (1e-2,1e-3,1e-4):
    y=math.sin(s); r=2*y*y; d=dist(s); R.append(d/r); pr("   s=%.0e: largest plaquette t=%.2e, distance per link to flat fields >= %.2e, distance/t=%.3g, distance/sqrt t=%.3f"%(s,r,d,d/r,d/math.sqrt(r)))
chk("the sentence is false (ratio grows like t^-1/2); the true scale is sqrt t",R[2]/R[0]>90)

pr("3. Zero-mode count of Lemma 4 on the untwisted 2^4 torus, V=16, heat bath: b<S> -> (9V-3)/2 - 1/(log b+c) + O(V/b)")
rng=np.random.default_rng(7)
def mul(p,q): return np.stack([p[0]*q[0]-p[1]*q[1]-p[2]*q[2]-p[3]*q[3],p[0]*q[1]+p[1]*q[0]+p[2]*q[3]-p[3]*q[2],p[0]*q[2]-p[1]*q[3]+p[2]*q[0]+p[3]*q[1],p[0]*q[3]+p[1]*q[2]-p[2]*q[1]+p[3]*q[0]])
cj=np.array([1,-1,-1,-1.])[:,None]
def onesite(B,rep,sw):          # constant links: exact action B sum(1-tr[Um,Uk]/2), Metropolis; start for the zero modes
    U=np.zeros((4,4,rep)); U[:,0]=1; st=.5*B**-.25
    e=lambda U,m:sum(2*((np.cross(U[m,1:],U[k,1:],axis=0))**2).sum(0) for k in range(4) if k!=m)
    for it in range(sw):
        for m in range(4):
            g=st*rng.normal(size=(3,rep)); q=np.concatenate([np.ones((1,rep)),g]); q/=np.sqrt((q**2).sum(0)); o=U[m].copy(); e0=e(U,m); U[m]=mul(q,o)
            rej=rng.random(rep)>np.exp(-B*(e(U,m)-e0)); U[m][:,rej]=o[:,rej]
    return U
def run(b,rep,sw,th):
    n=2; V=16; U=np.repeat(onesite(b*V,rep,1500)[:,None],V,axis=1)
    co=lambda x:[(x>>i)&1 for i in range(4)]; nb=lambda x,m:x^(1<<m)
    acc=[]
    for it in range(sw):
        for m in range(4):
            for x in range(V):
                S=np.zeros((4,rep))
                for k in range(4):
                    if k==m: continue
                    xm,xk=nb(x,m),nb(x,k); xmk=nb(xm,k)
                    S+=mul(mul(U[k,xm],U[m,xk]*cj),U[k,x]*cj)+mul(mul(U[k,xmk]*cj,U[m,xk]*cj),U[k,xk])
                kk=np.sqrt((S**2).sum(0)); al=b*kk; X=np.zeros(rep); todo=np.arange(rep)
                while len(todo):
                    r=rng.random((4,len(todo))); g=-(np.log(1-r[0])+np.log(1-r[1])*np.cos(2*np.pi*r[2])**2)/al[todo]
                    ok=r[3]**2<=1-g/2; ok&=g<2; X[todo[ok]]=1-g[ok]; todo=todo[~ok]
                z=2*rng.random(rep)-1; ph=2*np.pi*rng.random(rep); rr=np.sqrt(1-X*X); q=np.stack([X,rr*np.sqrt(1-z*z)*np.cos(ph),rr*np.sqrt(1-z*z)*np.sin(ph),rr*z])
                U[m,x]=mul(q,S*cj/kk)
        if it>=th:
            s=np.zeros(rep)
            for m in range(4):
                for k in range(m):
                    for x in range(V): s+=1-mul(mul(U[m,x],U[k,nb(x,m)]),mul(U[m,nb(x,k)]*cj,U[k,x]*cj))[0]
            acc.append(b*s)
    A=np.array(acc); z=A.mean(0); h=len(A)//2; return z.mean(),z.std()/math.sqrt(rep),A[:h].mean(),A[h:].mean()
mc={}
for bb in (60.,120.,240.): mc[bb]=run(bb,700,100,25)
pr("   b<S>:",{k:"%.2f(%.2f), halves %.2f %.2f"%x for k,x in mc.items()}," (9V-3)/2=70.5, (9V-9)/2=67.5, 9V/2=72")
ex=2*mc[240.][0]-mc[120.][0]; er=math.hypot(2*mc[240.][1],mc[120.][1]); pr("   1/b removed: %.2f(%.2f); expected 70.5 - about 1/(log b+c), i.e. 70.2 to 70.4"%(ex,er))
chk("count 9V-3",abs(ex-70.35)<3*er+.1); chk("PLANTED counts 9V-9 and 9V are rejected",abs(ex-67.5)>5*er and abs(ex-72)>5*er)

pr("4. Gaussian constants per colour, f=-sum' log Delta + (1/2) log V")
def f(sides,g=None):
    e=[4*np.sin(np.pi*np.arange(n//2+1)/n)**2 for n in sides]; w=[np.array([1.0 if (k==0 or 2*k==n) else 2.0 for k in range(n//2+1)]) for n in sides]
    E=e[0][:,None,None,None]+e[1][None,:,None,None]+e[2][None,None,:,None]+e[3][None,None,None,:]
    WW=w[0][:,None,None,None]*w[1][None,:,None,None]*w[2][None,None,:,None]*w[3][None,None,None,:]
    E.flat[0]=1.0
    if g is None: return -(WW*np.log(E)).sum()+.5*math.log(np.prod([float(n) for n in sides]))
    Q=(e[0]**2)[:,None,None,None]+(e[1]**2)[None,:,None,None]+(e[2]**2)[None,None,:,None]+(e[3]**2)[None,None,None,:]
    G=g(E,Q); G.flat[0]=0; return -.5*(WW*G).sum()
P={T:2*f((T,)+(2*T,)*3)-f((2*T,)*4) for T in (1,2,4,8,16,24)}; D={T:16*f((T,)*4)-f((2*T,)*4) for T in (2,4,8,16,24)}
pr("   P:",{k:round(float(x),4) for k,x in P.items()}); pr("   D:",{k:round(float(x),4) for k,x in D.items()})
chk("P rises from T=1 to 2 (+2.0) and falls afterwards; D(16)=25.7",abs(P[2]-P[1]-2.0)<.01 and P[2]>P[4]>P[8]>P[16]>P[24] and abs(D[16]-25.716)<.01)
good=lambda E,Q:np.log(1+.8*Q/E+.5*E)     # like a metric with H(0)=1: deviation of order p^2, not analytic at 0
wrong=lambda E,Q:.2*np.log(E)             # PLANTED: no fixed value at p=0
gg={T:16*f((T,)*4,good)-f((2*T,)*4,good) for T in (4,8,16,24)}; gw={T:16*f((T,)*4,wrong)-f((2*T,)*4,wrong) for T in (4,8,16,24)}
pr("   metric term in D, H(0)=1:",{k:round(float(x),4) for k,x in gg.items()}," times T^2:",{k:round(float(x*k*k),2) for k,x in gg.items()}); pr("   PLANTED log-singular metric:",{k:round(float(x),3) for k,x in gw.items()})
chk("bounded Gaussian constant (error O(1/M^2)) when H(0)=1",abs(gg[24])<abs(gg[8])/5); chk("PLANTED metric drifts with log M",abs(gw[24]-gw[8])>1)

pr("5. Range of Theorem 1: u=(c1(1+r)-kappa) log L_(N+1), with log L(j) >= j^2 (text, (16.6) and p.197)")
for lb in (1e3,math.exp(22.5)):
    Jm=math.sqrt(lb/(c1-kap)); pr("   log bbar=%.3g: u > log bbar as soon as J_(N+1) > %.4g (r=0)"%(lb,Jm))
pr("   lower bound of the text for the first ratio with J_0=5: L >= e^25 = %.2e; then L^4<=bbar^(1/8) asks bbar >= 10^%.0f (the table uses L=3: 10^15.3)"%(math.exp(25),32*25/math.log(10)))

pr("6. The statement (Tr): arithmetic")
pr("   kappa=0.172/log 2=%.5f, 1/kappa=%.4f, (3/2)C0=%.4f, (2/3)c1=%.5f, loss exponent 4-6 kappa/c1=%.4f"%(kap,1/kap,1.5*C0,2*c1/3,4-6*kap/c1))
Dmin=4*c1/kap-4; rho=1.5*C0*kap-1; x=1/(1.5-c1/kap)
pr("   needs D > %.4f in Theorem A; needs |b_K/(c1 s_K)-1| < %.5f; so s_K >= %.0f bbar and b_K >= %.0f bbar; from |r|<=1/(c1 J^2): J >= %.1f on most levels"%(Dmin,rho,x/kap,1+c1*x/kap,1/math.sqrt(c1*rho)))
n_ok=np.mean([(1/3<=b0<=.3626) for b0 in np.linspace(1/3-drop+1e-9,1/3,100001)]); lo=1/3-drop
pr("   first step starts at b_0 in (%.4f, 0.3333]; (Tr) is stated for b' >= 1/3. With the proved base up to 0.3626 the uncovered b' are (%.4f, 0.3333), %.0f%% of the residues"%(lo,.3626-drop,100*(1/3-(.3626-drop))/drop))
t=.01099; seq=[]
for _ in range(4): t=90*t*t; seq.append(2*math.log1p(t))
pr("   doubling keeps a pass: P <=",[round(s,6) for s in seq],"1/46=%.6f"%(1/46)); chk("pass at T gives pass at 2^k T",max(seq)<1/46)
chk("budget 3.355e-5+0.0217<=1/46",3.355e-5+.0217<=1/46); pr("   sum of errors in Lemma 2 (ii): n/(4500 n)=%.2e, stated 1/2000"%(1/4500))

pr("7. (Tr) against the moving border. Toy families P(T;b)=F(T/l(b)), F(x)=(1/46)exp(-4.5(x-1)) near the border")
F=lambda x:np.exp(-4.5*(x-1))/46
line=lambda j:1/3+drop*j
def tr_ok(l,n=12):
    return all((F(1012*2.0**j/l(np.linspace(line(j-1)+1e-9,line(j),400)))<=1/46*(1+1e-9)).all() for j in range(1,n))
def Kk(l,j):
    bs=np.linspace(0,line(3*j)+2,400001); y=F(1012*2.0**j/l(bs)); i=np.argmax(y>1/46) if (y>1/46).any() else len(bs); return np.max(np.diff(y[:max(i,2)])/np.diff(bs[:max(i,2)]))
steep=lambda b:900*np.exp(10*(b-1/3).clip(0))
def stair(b):   # slope of log l at the j-th step is 40*4^j*log2/4 (exact maximum of the logistic step), so K_j >= that times |x F'(x)| at x=1, 4.5/46
    b=np.asarray(b,float); s=np.zeros_like(b)
    for j in range(1,14): s+=l2/(1+np.exp(-np.clip((b-line(j)-.02)*40*4.0**j,-700,700)))
    return 900*np.exp(s)
ka=[Kk(steep,j) for j in (2,4,6)]; kb=[4.5/46*40*4.0**(j)*l2/4 for j in (2,3,4)]
pr("   A: l=e^(10 b): K_k=",np.round(ka,3),"bounded, so sum 1/K_k=infinity, border moves for ever; (Tr) holds:",tr_ok(steep)); pr("   B: l = steep staircase under the line: slope at the steps gives K_k of order",np.round(kb,1),", grows like 4^k; (Tr) holds:",tr_ok(stair))
chk("border condition does not imply (Tr)",(not tr_ok(steep)) and max(ka)<1.2*min(ka)); chk("(Tr) does not imply the border condition",tr_ok(stair) and kb[2]>3*kb[1])
eta=2.0**-13; need=.703*eta/drop; af=C0*eta*math.log(1/eta)
pr("   Theorem 5 gives 0.172 per doubling only if K_k <= %.2e = %.2f eta; asymptotic freedom gives K about %.1f eta, so it yields only %.3f per doubling"%(need,need/eta,af/eta,.703*eta/af))

pr("8. Section 4, 'no path shortens this'. Decoupled 2D layers (coupling b' in plane 12, zero elsewhere): exactly solvable, passes for every b'")
def F2(A,b): n=np.arange(1,int(12*math.sqrt(b))+40); r=ive(n,b)/ive(1,b); r=r[r>0]; return math.log(np.exp(A*np.log(r)).sum())
def Play(T,b): return 4*T*T*(2*F2(2*T*T,b)-F2(4*T*T,b))
out=[]
for b in (1e2,1e4,1e6):
    T=1
    while Play(T,b)>1/46: T*=2
    lo,hi=T//2,T
    while hi-lo>1: m=(lo+hi)//2; lo,hi=(m,hi) if Play(m,b)>1/46 else (lo,m)
    out.append(hi); pr("   b'=%.0e: smallest passing T=%d, T/sqrt(b')=%.2f"%(b,hi,hi/math.sqrt(b)))
chk("log(passing size) is unbounded at couplings where the test is proved",9<out[1]/out[0]<14 and 9<out[2]/out[1]<14)

pr("9. Spot check of a table entry: 2D SU(2), b=200, T=4")
P2=lambda T,b:2*F2(2*T*T,b)-F2(4*T*T,b)
pr("   P(8;200)=%.4f, P(4;50)=%.4f, PLANTED b/8: %+.4f; exponent (s5): log10 bbar=%.3e"%(P2(8,200),P2(4,50),P2(8,200)-P2(4,25),math.exp(22.5)/math.log(10)))
chk("entry 0.6256 / 0.6215 / +0.372",abs(P2(8,200)-.6256)<1e-3 and abs(P2(4,50)-.6215)<1e-3)
pr("failures:",bad," time %.0f s"%(time.time()-t0))
