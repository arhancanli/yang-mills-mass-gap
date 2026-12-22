# Referee's own checks for ML2_PROOF.md. Floating point: a sanity check, not a proof.
import numpy as np, itertools, math, time
from mpmath import mp, mpf, exp as mexp
t0=time.time(); rng=np.random.default_rng(20261222)
# ---- A. Lemma 3.3 and (4.1) with the repaired constants 16/32, L=3, random linear steps obeying (1.3)
mp.dps=60
def opn(A): return np.linalg.norm(A,2)
def runA(N,R,decay=True,d=3,q=4):
    Cm=2.0; Kc=8.5*Cm*Cm; eta=1/(10*Cm*(1+Kc)); qm=1/(24*Cm)   # (1.3) checked below
    assert Cm*eta*(1+Kc)<=.5 and 2*Cm*(Cm+qm*Kc)<=Kc and 2*Cm*(qm+Kc*eta)<=1/3
    # use exact rationals through mpmath matrices: the expansion 3^(4m) destroys doubles
    M=mp.matrix
    def rnd(a,b,s):
        x=rng.normal(size=(a,b)); return M((x*s/opn(x)).tolist())
    Dm=mp.diag([mpf(3)**4,mpf(3)**2,mpf(1)])
    Y1=mp.zeros(q,d); Y2=mp.zeros(q,d); P1=mp.eye(d); P2=mp.eye(d); D1s=[];D2s=[];gs=[]
    for m in range(N,0,-1):
        X=mpf(3)**(m-1); om=mexp(-R*X/20) if decay else mexp(-mpf(R)/20)
        B=mp.eye(d)+rnd(d,d,.3); b1=rnd(d,d,eta/4); b2=rnd(d,q,eta/4); C=rnd(q,d,Cm/4)*Dm; Q=rnd(q,q,qm/2)
        e=lambda A,s: A+rnd(A.rows,A.cols,s)*om
        s1=B*Dm+b1+b2*Y1; s2=B*Dm+e(b1,eta)+e(b2,eta)*Y2
        n1=(C+Q*Y1)*(s1**-1); C2=C+rnd(q,d,Cm)*Dm*om; n2=(C2+e(Q,qm)*Y2)*(s2**-1)
        Y1,Y2=n1,n2; D1s.append(s1);D2s.append(s2);gs.append((X,om))
    P1=mp.eye(d);P2=mp.eye(d);tele=mp.zeros(d)
    for s1,s2 in zip(reversed(D1s),reversed(D2s)):
        dl=s1*(s2**-1)-mp.eye(d); tele+=P1*dl*(P2**-1); P1=P1*s1;P2=P2*s2
    A=P1*(P2**-1)-mp.eye(d); fro=lambda Z: mp.sqrt(sum(abs(v)**2 for v in Z))
    asc=list(reversed(gs)); bound=mpf(0)
    for m in range(1,N+1): bound+=(2*Cm)**(2*m)*mpf(3)**(4*(m-1))*sum(32*o for _,o in asc[m-1:])
    return float(fro(A)),float(fro(A-tele)/ (fro(A)+mpf(10)**-40)),float(bound)
for R in (100,400,1600):
    out=[max(runA(N,R)[i] for _ in range(4)) for N in (4,10) for i in (0,1,2)]
    print("A R=%d |A-1| N=4: %.1e N=10: %.1e  identity %.0e  bound %.1e"%(R,out[0],out[3],out[4],out[5]))
print("A planted (error does not decay in the level), R=100: |A-1| at N=4,7,10:",["%.1e"%runA(N,100,False)[0] for N in (4,7,10)])
# ---- B. (L4) with a REAL exponent: |Phi(m)| <= 3^ceil(m) max|Phi(0..K-1)| for real m>=K-1
bad=0;bad2=0;worst=0
for _ in range(20000):
    K=rng.integers(2,6); z=rng.random(K)**rng.choice([.05,1,4]); V=np.vander(z,K,increasing=True).T
    if np.linalg.cond(V)>1e9: continue
    c=np.linalg.solve(V,rng.choice([-1.,1.],K)); 
    m=K-1+rng.random()*6; r=abs((c*z**m).sum())/3**math.ceil(m); worst=max(worst,r); bad+=r>1+1e-6
    m=rng.random()*(K-1); bad2+=abs((c*z**m).sum())>3**math.ceil(m)*1.0001
print("B real exponent m>=K-1: violations %d, largest ratio %.3f; planted m<K-1 (non-integer): violations %d"%(bad,worst,bad2))
# ---- C. exact inequalities behind 7.2-7.4: 2D three-state Potts, small field lifting the degeneracy
def T(n,b,h):
    S=np.array(list(itertools.product(range(3),repeat=n))); intra=sum((S[:,i]==S[:,(i+1)%n]) for i in range(n)) if n>1 else 0
    f=np.exp(b*intra/2+h*(S==0).sum(1)/2); M=np.exp(b*(S[:,None,:]==S[None,:,:]).sum(2)); return np.linalg.eigvalsh(f[:,None]*M*f[None,:])[::-1]
def runC(b,h,tag,q=3):
    ev={n:np.clip(T(n,b,h),0,None) for n in (3,4,6,7)}; Z=lambda a,w:(ev[w]**a).sum()
    sym=max(abs(Z(a,w)/Z(w,a)-1) for a in ev for w in ev); lm={n:ev[n][0] for n in ev}
    l=3; k=abs(l*math.log(lm[6])-2*l*math.log(lm[3])); x=(ev[3]/lm[3])**l; dl=(1-x[:q]).sum(); tau=(x[q:]**2).sum()
    y=(ev[6]/lm[6])**(2*l); S2=y.sum(); d2=(1-y[:q]).sum(); ok=(2-dl)*dl<=q-math.exp(-k)*S2+tau+1e-12; plant=(5-dl)*dl<=q-math.exp(-k)*S2+tau+1e-12
    f=lambda a,w: Z(a,w)/lm[3]**(l*a*w/9.); mono=max(math.log(f(a2,w)/f(a,w)) for w in ev for a,a2 in ((3,4),(4,6),(6,7)))
    print("C %-22s sym %.0e kappa %.1e defects %.2e -> %.2e tau %.1e ineq %s planted(5) %s  largest increase of log Zhat %.1e"%(tag,sym,k,dl,d2,tau,ok,plant,mono))
runC(2.2,0,"three equal phases"); runC(2.2,1e-3,"field 1e-3"); runC(2.2,1e-2,"field 1e-2"); runC(1.6,3e-3,"b=1.6 field 3e-3"); runC(math.log(1+3**.5),0,"critical (control)")
print("time %.0f s"%(time.time()-t0))
