# Referee program 4 (from scratch, floating point): all bounds of section 4, re-derived from the text. 2D integrals by quadrature
# over conjugacy classes, tables from tables.c. Compared with cert.log and (compare.py) with Monte Carlo truth.
import numpy as np, sys, os
from scipy.special import iv
N=24; M=256; th=np.pi*(np.arange(M)+.5)/M; wq=2/M*np.sin(th)**2; ch=np.array([np.sin((n+1)*th)/np.sin(th) for n in range(N+2)]); L1=ch[1]
def u_(b): return iv(np.arange(1,N+3),b)/iv(1,b)
def c0(b): return 2*iv(1,b)/b
TAB={}; HS=(1/64,1/128,1/256)
def load(d):
    for D in (2,3): TAB[D]=[tuple(map(int,l.split())) for l in open(os.path.join(d,'t%d'%D))]
def tab(D,b,Es,p,cl=None):
    q=u_(b); return sum(r[9]*np.prod([q[n]**(p*r[1+n]) for n in range(1,7)]) for r in TAB[D] if r[1] in Es and (cl is None or r[0]==cl))
def dimn(n,k): return round(float((ch[n]**k*wq).sum())) if n<=12 else (n+1)**(k-2)
_cyc={}
def cyc(D):          # weight enumerator of even-degree sets by flux
    if D not in _cyc:
        nv=1<<D; lk=[(v,v^(1<<m),m,v>>m&1) for m in range(D) for v in range(nv)]; nl=len(lk); x=np.arange(1<<(nl if D==2 else 12),dtype=np.int64); out={}
        def syn(ls):
            d=np.zeros(len(x),int); w=np.zeros(len(x),int)
            for i,(a,b,m,s) in enumerate(ls):
                bit=(x>>i&1).astype(int); d^=bit*((1<<a)^(1<<b)^((1<<(nv+m)) if s==0 else 0)); w+=bit
            return d,w
        if D==2: d,w=syn(lk); out={}; ok=(d&((1<<nv)-1))==0; parts=[(d[ok]>>nv,w[ok])]
        else:
            d1,w1=syn(lk[:12]); d2,w2=syn(lk[12:]); parts=[]; o=np.argsort(d2&255,kind='stable'); d2=d2[o]; w2=w2[o]; key=d2&255
            for i in range(4096):
                a,z=np.searchsorted(key,[d1[i]&255,(d1[i]&255)+1]); parts.append(((d1[i]^d2[a:z])>>nv,w1[i]+w2[a:z]))
        for f,w in parts:
            for a,z in zip(f,w): out[(int(a),int(z))]=out.get((int(a),int(z)),0)+1
        _cyc[D]=out
    return _cyc[D]
def tail(D,b,E0,p,flux=None):     # sum over label sets with E >= E0 of prod_l (n+1) u^p dim(n^{2D})^{1/D}
    q=u_(b); nl=D<<D; f=[1.]+[(n+1)*dimn(n,2*D)**(1/D)*q[n]**p if n*2*D%2==0 else 0 for n in range(1,N)]
    ev=np.array([f[n] if n%2==0 else 0 for n in range(N)]); od=np.array([f[n] if n%2 else 0 for n in range(N)]); tot=0
    for (fl,w),c in cyc(D).items():
        if flux is not None and fl!=flux: continue
        P=np.array([1.])
        for _ in range(nl-w): P=np.convolve(P,ev)[:E0]
        for _ in range(w): P=np.convolve(P,od)[:E0]
        tot+=c*(ev.sum()**(nl-w)*od.sum()**w-P.sum())
    return tot
class Layer:         # exact integrals on the 2 x 2 torus, V = weight of the four plaquettes
    def __init__(s,b):
        q=u_(b)[:N]; C=ch[:N]; loop=lambda f: (q**4*((C*C*f*wq).sum(1))).sum()
        G=lambda f: (C*wq*f)@C.T
        s.one=loop(1); s.L=lambda k: loop(L1**k); s.X=lambda k: loop(ch[2]**k)
        s.adj=lambda k: (np.outer(q**2,q**2)*G(L1**k)**2).sum(); s.Lt=lambda k: (np.outer(q**3,q)*G(L1**k)**2).sum()
        w=((np.arange(N)+1)*q)@C; s.p=lambda k: (((q**3/(np.arange(N)+1))@C)*w*L1**k*wq).sum(); s.cross=lambda k: {2:1,4:4}[k]*((np.arange(N)+1)**2*q**4).sum()
class Cube:
    def __init__(s,b,plant=None):
        q=u_(b); s.b=b; u,v=q[1],q[2]; s.u,s.v=u,v; I=s.I=Layer(b); D2=Layer(2*b); r=s.r=(c0(2*b)/c0(b)**2)**4; s.sq=lambda name,k: r*getattr(D2,name)(k); g1=r*D2.one; s.g1=g1
        A=I.one; p,a,X,L2,Lt=I.p(1),I.adj(1),I.X(1),I.L(2),I.Lt(1); s.V=(A,p)
        s6=tab(2,b,(6,8,10,12),2)+tail(2,b,14,2); cr=(4*r*D2.cross(2)+8*g1)/3; s.cr=cr
        neutral4=[(4,u**4,p),(2,u**4,a),(4,v**2,X)]
        known=A*A+sum(2*n*K*m*m for n,K,m in neutral4)+u**4*(4*L2**2+4*a*a)+2*16*u**6*Lt**2
        gL=r*D2.L(2); s.gL=gL
        s.lo=known
        s.hi=known+2*u**6*(g1-A*A-sum(n*m*m for n,K,m in neutral4))+2*4*u**8*(gL-L2**2-a*a-4*Lt**2)+u**8*(4*r*D2.p(2)+12*gL+2*r*D2.adj(2)+4*cr)+4*v**4*r*D2.X(2)+s6*g1
        s.R1=s.hi-A*A; s.s4=u**8*(16*4+2*16+4*16)+4*9*v**4+s6; s.s=4*4*u**4+s.s4
        cross=2*4*4*u**6*gL+s.s4*gL
        if plant=='charged layers without the flux rule': cross=s.s*gL
        s.RL=2*(u**2*(L2**2+a*a)+u**4*(gL-L2**2-a*a))+cross; s.Rt=2*(u**2*2*Lt**2+u**4*(gL-2*Lt**2))+cross
    def one(s,m,g,sub=1): return m*s.I.one+np.sqrt((2*s.u**4*(g-sub*m*m)+s.s*g)*s.R1)
    def two(s,m,g): return m*m+2*s.u**4*(g-m*m)+s.s*g
def upper(b,plant=None):
    """returns (log Z(2,4,4,4) bound, dictionary of all intermediate bounds). plant: name of a deliberately wrong formula"""
    q=u_(b); c=c0(b); u,v=q[1],q[2]; C=Cube(b,plant); E=Cube(2*b,plant); I=C.I; J=E.I; o={}; pre=(c0(2*b)/c**2)**24; G=pre*E.hi; zl,zu=C.lo,C.hi; A,p=C.V
    F=lambda x: Cube(x).hi*(c0(x)/c)**24
    mean=min(np.log(F(b+h)/zl)/(24*h) for h in HS); YY=(F(b+1/8)+F(b-1/8)-2*zl)*64
    n_pl=12 if plant=='one plaquette per double plaquette' else 24
    W0p=2*mean*zu; Wa=C.one(I.adj(1),C.sq('adj',2)); Wd=C.RL; Wa=min(Wa,Wd) if plant=='adjacent pair read across the layers' else Wa; WX=C.one(I.X(1),C.sq('X',2)); XC=np.sqrt(C.RL*C.Rt); Win=C.one(I.Lt(1),C.sq('Lt',2))
    s1=tab(2,b,(6,8,10,12),1)+tail(2,b,14,1)
    rest=u**4*(2*C.g1-2*A*A-p*p/2)+2*u**2*(4*u**2*C.gL+u**4*(4*C.sq('p',2)+12*C.gL+2*C.sq('adj',2)+4*C.cr)+4*v**2*C.sq('X',2)+s1*C.g1)
    if plant=='hexagon without corrections': rest=0
    be=u**2*(2*A*A+p*p/2)+rest; co=(1 if plant=='corner vacuum term halved' else 2)*u**2*A*p+rest
    if plant=='bent vacuum term halved': be-=u**2*A*A
    n=np.arange(1,N); jo=C.one(3**.5*u**2+4/3**.5*(q[1:N]**2).sum()*((n+1)*q[1:N]**2).sum(),16/3*C.g1,0); fu=C.one(2/3**.5*abs(I.Lt(1)-p/2),12*C.g1)
    cP=n_pl*u**4*W0p**2; cR=u**4*(12*Wa**2+6*Wd**2)+12*v**2*WX**2+u**6*(96*be**2+32*co**2+96*XC**2)+u**4*v*(48*jo**2+96*fu**2)+u**8*(G-zl**2-24*(2*u*zl)**2); cc=cP+cR
    ex=lambda nm,k: pre*E.one(getattr(J,nm)(1 if nm in('adj','X') and k==0 else k),0)
    gp,ga,gX,gL=[pre*E.one(getattr(J,nm)(k),E.sq(nm,2*k)) for nm,k in (('p',2),('adj',2),('X',2),('L',2))]; gd=pre*E.two(J.L(2),E.sq('L',4)); gc=pre*E.one(J.cross(2),E.sq('cross',4),0)
    H=lambda cl,fl: (tab(3,b,(6,8,10),2,cl)/(1,3,3,1)[cl]+tail(3,b,12,2,fl))*G
    j2=u**8*(24*gp+12*ga+6*gd)+12*v**4*gX+H(0,0); j=j2**.5; qJ=((4*u**8*W0p**2*YY)**.5+(j*cR)**.5)**2
    lam=min(zu+cc/zu+qJ/zu**2+cc*j2/(zu**2*(zu-j)),zu+cc/(zu-j)); A0=lam**4+(cc+j2)**2
    ns=2 if plant=='two strings per direction' else 4
    t1=u**4*ns*((zu+WX)**2+2*Wa**2+Wd**2)+2*ns*(u**6*(8*Win**2+8*XC**2)+u**8*(gL-zl**2))+16*u**8*gL+H(1,1); t2=u**8*(8*gL+8*(4*gc+8*G)/3+8*gd)+H(2,3); t3=H(3,7)
    Z1=A0+3*t1**2+3*t2**2+t3**2
    k1,k2=(16,16) if plant=='16 strings on (4,2,2)' else (8,32) if plant=='32 strings on (4,4,2)' else (8,16)
    a=k1*u**4*(1+4*u**4+64*u**6)**2; e=4*u**8; Z2=(Z1-2*a-e)**2+2*a*a+e*e; a2=k2*u**4*(1+128*u**6)**2; e=8*u**8; Z3=(Z2-a2-2*e)**2+a2**2+2*e*e
    o.update(zl=zl,zu=zu,half_p=mean,Y2=YY,adj=Wa,diag=Wd,chi2=WX,bent=be,corner=co,pair=XC,joined=jo,fused=fu,Lt=Win,Lt_far=XC,cc=cc,j2=j2,qJ=qJ,lam=lam,A0=A0,t1=t1,t2=t2,t3=t3,G=G,Gp=gp,Gadj=ga,Gdiag=gd,GX=gX,GL=gL,Gcross=gc,rho=(4*gc+8*G)/3,
      T2=zu**2+2*cc+j2+3*t1+3*t2+t3,Z1=np.log(Z1),Z2=np.log(Z2),Z3=np.log(Z3),a422=8*u**4*(1+4*u**4+64*u**6)**2,a442=16*u**4*(1+128*u**6)**2,u=u,low=16*np.log(1+64*u**6)+4*np.log(1+768*u**6))
    return o
if __name__=='__main__':
    load(sys.argv[1]); ref={0.5:(.015516249,.014672205),0.65:(.075549091,.067651422),0.7:(.11931038,.10356215),0.75:(.18510213,.15341973),0.77:(.22052665,.17804918),0.78:(.2410687,.19148785)}
    for b,(x,y) in ref.items(): o=upper(b); print('b=%.2f 2 log Z(2,4,4,4) <= %.9f (cert.log %.9f)  log Z(4^4) >= %.9f (%.9f)  P <= %.7f'%(b,2*o['Z3'],x,o['low'],y,2*o['Z3']-o['low']))
    for n in (None,'charged layers without the flux rule','adjacent pair read across the layers'):
        w=[upper(b,n) for b in (.77,.775,.78)]; print('P(2;b) at b = 0.77, 0.775, 0.78: %.5f %.5f %.5f'%tuple(2*o['Z3']-o['low'] for o in w),n or 'as in the text')
    for f in ('cover.log','cover_075.log'):
        c=[(float(l[1:7]),float(l[9:15]),float(l.split('<=')[1])) for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..',f)) if l[0]=='[']; v=[2*upper(y)['Z3']-(upper(x)['low'] if x else 0) for x,y,_ in c]
        print('%s: %d cells, joined %s, end %.4f, largest value %.6f, largest difference from the log %.1e'%(f,len(c),c[0][0]==0 and all(a[1]==b[0] for a,b in zip(c,c[1:])),c[-1][1],max(v),max(abs(a-b[2])/b[2] for a,b in zip(v,c))))
    o=upper(.77); print('b = 0.77:',{k:float('%.5g'%v) for k,v in o.items()}); print('cc/(zl-j)^2 = %.4f, assertion of 4.5 = %.4f'%(o['cc']/(o['zl']-o['j2']**.5)**2,o['cc']/o['zl']**2+2*o['qJ']/o['zl']**3+3*o['cc']*o['j2']/(o['zl']*(o['zl']-o['j2']**.5))**2))
