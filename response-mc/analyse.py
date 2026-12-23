"""All tables.  analyse.py CODEDIR DATADIR    (DATADIR/out: files of pair.sh, DATADIR/ref_T: output of ref.c at the coupling where P is about 0.03)"""
import sys; sys.path.insert(0,sys.argv[1]); from common import *
from scipy.special import ive; from scipy.optimize import least_squares, brentq
D=sys.argv[2]; LEAD={2:(480,8),3:(1296,12),4:(3072,16)}
def u_(b): return ive(2,b)/ive(1,b)
def P_(T,c,b): A,n=LEAD[T];u=u_(b);return A*u**n*np.exp(sum(ck*u**(2*k+2) for k,ck in enumerate(c)))
def dP(T,c,b,h=1e-4): return (P_(T,c,b+h)-P_(T,c,b-h))/2/h
S=TERMS[0][1]
GRID={T:sorted({re.search(r"T%d_([\d.]+)_\1_0_0_t0"%T,f).group(1) for f in glob.glob(D+"/out/T%d_*_t0_*_1"%T) if re.search(r"T%d_([\d.]+)_\1_0_0_t0"%T,f) and done(f)},key=float) for T in (2,3,4)}
TG=(0.03,0.06,0.3,1.0); LOG=np.log(0.058/0.03)
rng=np.random.default_rng(5)
def fitP(T,ps,nc,W,Rv=None):
    y=np.array([S@p['R'] for p in ps]) if Rv is None else Rv; b=np.array([p['b'] for p in ps])
    r=least_squares(lambda c:W@(dP(T,c,b)-y),np.r_[10.,np.zeros(nc-1)],x_scale=[10,30,100,300][:nc]);return r.x,2*r.cost,len(ps)-nc
for T in (2,3,4):
    if len(GRID[T])<3: continue
    pg=[point(D,T,b) for b in GRID[T]];ps=runs(D,T);bs=np.array([p['b'] for p in pg])
    K1=bigcov(ps,S[None,:]);W1=np.linalg.inv(np.linalg.cholesky(K1));K16=bigcov(ps,np.eye(16)+0*1);A16=np.linalg.cholesky(K16+1e-12*np.trace(K16)/len(K16)*np.eye(len(K16)));y0=np.array([S@p['R'] for p in ps]);A1=np.linalg.cholesky(K1)
    print("\n===== T=%d ====="%T)
    print("b        "+" ".join("%8s"%b for b in GRID[T]));print("samples  "+" ".join("%8.1e"%p['ncy'] for p in pg))
    print("dP/db    "+" ".join("%8.3f"%(S@p['R']) for p in pg));print("error    "+" ".join("%8.3f"%np.sqrt(S@p['C']@S) for p in pg));print("runs     "+", ".join("%s/s%d"%(p['bs'],p['seed']) for p in ps))
    best=None;tab=[]
    for nc in (2,3):
        if nc>=len(ps): continue
        try: c,x2,df=fitP(T,ps,nc,W1);bt=[brentq(lambda b:P_(T,c,b)-t,0.8,2.6) for t in TG]
        except Exception: print(" fit with %d coefficients: no usable solution"%nc); continue
        def tryfit(z):
            try: q=fitP(T,ps,nc,W1,z)[0]; [brentq(lambda b:P_(T,q,b)-t,0.5,3) for t in TG]; return q
            except Exception: return None
        sam=[q for q in (tryfit(y0+A1@rng.normal(size=len(ps))) for _ in range(60)) if q is not None]
        bt=[brentq(lambda b:P_(T,c,b)-t,0.8,2.6) for t in TG];bts=np.array([[brentq(lambda b:P_(T,z,b)-t,0.5,3) for t in TG] for z in sam])
        C=[dP(T,c,b)/t for b,t in zip(bt,TG)];Cs=np.array([[dP(T,z,b)/P_(T,z,b) for b in bt] for z in sam]);P2=[(dP(T,c,b+.01)-dP(T,c,b-.01))/.02/t for b,t in zip(bt,TG)]
        P2s=np.array([[(dP(T,z,b+.01)-dP(T,z,b-.01))/.02/P_(T,z,b) for b in bt] for z in sam])
        f=lambda m,s:" ".join("%7.3f(%.3f)"%(a,d) for a,d in zip(m,s))
        print(" fit with %d coefficients: chi2 %.1f/%d | b at P=0.03,0.06,0.3,1: %s | dlogP/db: %s | P''/P: %s"%(nc,x2,df,f(bt,bts.std(0)),f(C,Cs.std(0)),f(P2,P2s.std(0))))
        tab.append((nc,c,x2,df,bt,np.array(C),Cs.std(0),sam))
        if best is None or (x2<best[2]-6): best=tab[-1]
    nc,c,x2,df,bt,C0,C0e,sam=best;print(" used below: %d coefficients"%nc)
    trap=np.cumsum(np.r_[P_(T,c,bs[0]),[(S@p['R']+S@q['R'])/2*(q['b']-p['b']) for p,q in zip(pg,pg[1:])]]);print(" P at the grid points: fit "+" ".join("%.4f"%P_(T,c,b) for b in bs)+" | trapezoid from the first point "+" ".join("%.4f"%z for z in trap))
    # joint fits: R_i(b) = rho_i(b) dP/db, rho linear (quadratic if needed) in b
    def rho(cv,deg,Rs=None):
        b0=bt[0];par0=np.r_[c,cv@ps[-1]['R']/(S@ps[-1]['R']),np.zeros(deg)];WW=np.linalg.inv(np.linalg.cholesky(bigcov(ps,np.array([S,cv]))))
        Y=[np.array([S@p['R'],cv@p['R']]) for p in ps] if Rs is None else [np.array([S@r,cv@r]) for r in Rs]
        def res(z): o=[];
        def res(z):
            o=[]
            for p,y in zip(ps,Y): m=dP(T,z[:nc],p['b']);o.append(np.array([m,m*np.polyval(z[nc:][::-1],p['b']-b0)])-y)
            return WW@np.concatenate(o)
        r=least_squares(res,par0,x_scale=np.r_[[10,30,100,300][:nc],1,[5]*deg]);return r.x,2*r.cost,2*len(ps)-len(par0)
    refs=glob.glob(D+"/ref_%d"%T)
    if refs:
        L=[l.split() for l in open(refs[0])];SI=np.zeros((16,16));LI=np.zeros((16,16))
        for nm,M in (("SITE",SI),("LINK",LI)):
            for i,z in enumerate([l for l in L if l and l[0]==nm]): M[i,:i+1]=np.array(z[1:],float);M[:i+1,i]=M[i,:i+1]
    y16=np.concatenate([p['R'] for p in ps]);boots=[(y16+A16@rng.normal(size=len(y16))).reshape(len(ps),16) for _ in range(25)]
    print(" response d log P/dk per term (coefficient k of the term in the exponent), at P = 0.03, 0.06, 0.3, 1; then sizes and tolerances 0.659/|C|")
    print(" %-24s %-46s | %6s %6s %5s | %-32s | per-rms C ; per-halfosc C ; per-link C | tolerance rms, sup, one-link"%("term","d log P/dk","rms","1link","1/2osc","ratio to plaquette at 0.03 / 1"))
    for nm,cv,ho in TERMS:
        if nm==TERMS[0][0]: vals=C0;err=C0e;rh=(1,0,1,0);x=(0,0)
        else:
            deg=1;z,xx,dd=rho(cv,1)
            z2,xx2,dd2=rho(cv,2)
            if xx2<xx-6: z,xx,dd,deg=z2,xx2,dd2,2
            f=lambda z:np.array([dP(T,z[:nc],b)/P_(T,z[:nc],b)*np.polyval(z[nc:][::-1],b-bt[0]) for b in bt]);g=lambda z:np.array([np.polyval(z[nc:][::-1],b-bt[0]) for b in bt])
            zs=[rho(cv,deg,Rs)[0] for Rs in boots];vals=f(z);err=np.array([f(q) for q in zs]).std(0);ge=np.array([g(q) for q in zs]).std(0);rh=(g(z)[0],ge[0],g(z)[3],ge[3]);x=(xx,dd)
        s=np.sqrt(cv@SI@cv) if refs else np.nan;l=np.sqrt(cv@LI@cv) if refs else np.nan
        a=abs(vals[0]);ea=err[0]
        print(" %-24s %-46s | %6.3f %6.3f %5.1f | %5.2f(%.2f) %5.2f(%.2f) chi2 %.0f/%d | %5.1f(%.1f) %5.2f(%.2f) %5.1f(%.1f) | %.3f(%.3f) %.3f(%.3f) %.4f(%.4f)"%(nm," ".join("%6.1f(%.1f)"%(p,q) for p,q in zip(vals,err)),s,l,ho,*rh,*x,a/s,ea/s,a/ho,ea/ho,a/l,ea/l,LOG*s/a,LOG*s/a*ea/a,LOG*ho/a,LOG*ho/a*ea/a,LOG*l/a,LOG*l/a*ea/a))
    if refs:
        # worst direction in the span of the 16 terms and the part orthogonal to the two plaquettes, one-link norm; response vector at the grid point of largest P with P<~0.6
        for P0 in (0.3,1.0):
            j=int(np.argmin([abs(np.log(P_(T,c,b)/P0)) for b in bs]));p=pg[j];Pj=P_(T,c,bs[j]);r=p['R']/Pj;Cr=p['C']/Pj**2
            for nmM,M in (("rms per site",SI),("one-link",LI)):
                Mi=np.linalg.inv(M+1e-6*np.diag(np.diag(M)))
                q=r@Mi@r-np.trace(Mi@Cr);K=np.array([S*0+comb("wE"),comb("wM")]);G=K@M@K.T;a=K@M;pr=np.eye(16)-K.T@np.linalg.inv(G)@a # e -> e minus its part along plaquettes
                # maximal response among combinations M-orthogonal to both plaquettes
                rp=r-a.T@np.linalg.inv(G)@(K@r);Bm=np.eye(16)-a.T@np.linalg.inv(G)@K;qo=rp@Mi@rp-np.trace(Mi@(Bm@Cr@Bm.T))
                pq=(K@r)@np.linalg.inv(G)@(K@r)
                print(" b=%.3f P=%.3f, %s norm: largest |C| in the plane of the two plaquettes %.1f, in the span of all 16 terms %.1f, among combinations orthogonal to both plaquettes %.1f ; all-plane plaquette %.1f"%(bs[j],Pj,nmM,np.sqrt(pq),np.sqrt(max(q,0)),np.sqrt(max(qo,0)),S@r/np.sqrt(S@M@S)))
            for nm,cv,ho in TERMS[3:]:
                K=np.array([comb("wE"),comb("wM")]);G=K@LI@K.T;al=np.linalg.solve(G,K@LI@cv);o=cv-al@K;print("   %-24s minus its plaquette part (%.2f E, %.2f M): d log P/dk = %.2f(%.2f), one-link size %.3f, C per one-link size %.2f(%.2f)"%(nm,al[0],al[1],o@r,np.sqrt(o@Cr@o),np.sqrt(o@LI@o),o@r/np.sqrt(o@LI@o),np.sqrt(o@Cr@o)/np.sqrt(o@LI@o)))
    print(" variances: A^2 = (2 Var_1 - Var_2)/P")
    for p in pg:
        if 'var' not in p: continue
        Pj=P_(T,c,p['b']);o="  b=%.3f P=%.4f (dlogP/db)^2=%.0f |"%(p['b'],Pj,(dP(T,c,p['b'])/Pj)**2)
        for k in (0,1,3,6,11):
            nm,cv,ho=TERMS[k];d=ddvar(p,cv);o+=" %s: %.1f(%.1f), Var_1/V=%.2f, A^2/C^2=%.1f(%.1f);"%(nm.replace(", all planes","").replace(", all",""),d[0]/Pj,d[1]/Pj,d[2]/(8*T**4),d[0]*Pj/(cv@p['R'])**2,d[1]*Pj/(cv@p['R'])**2)
        print(o)
