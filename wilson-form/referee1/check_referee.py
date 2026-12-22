"""Referee checks for WILSON_FORM.md, written from the statements only (own code, floating point). PLANTED = wrong statement that must be refuted."""
import numpy as np, itertools, time
from scipy.special import ive, iv, jn_zeros
from scipy.linalg import eigh
from scipy.optimize import linprog, brentq
from scipy.ndimage import label
t0=time.time(); rng=np.random.default_rng(20261222); bad=0
def ck(name,ok,x=''):
    global bad; bad+=(not ok); print(('ok    ' if ok else 'WRONG ')+name+('   '+x if x else ''))
r=lambda x: ive(2,x)/ive(1,x)
lw=lambda x: np.log(2*ive(1,x)/x)+x

print('1. Theorem 2 (a): Barta quotients by exact differentiation, and the gap by a polynomial Galerkin method')
def quotient(D,k,g,l,th):          # (-h''+U'h'+W h)/h, h = sin e^(g cos), from h',h'' written out
    kap=D-2; s,c=np.sin(th),np.cos(th); E=np.exp(g*c); h=s*E; h1=(c-g*s*s)*E; h2=(-s-2*g*s*c-g*s*(c-g*s*s))*E
    U1=-kap*c/s+k*s; W=(kap/s**2+k*c) if l==0 else kap/s**2
    return (-h2+U1*h1+W*h)/h
th=np.linspace(1e-3,np.pi-1e-3,2001); err=0
for D in (2,3,4,5,8):
    for k in (0,.3,2,9,30):
        a=k*(D-2)
        err=max(err,np.abs(quotient(D,k,-2*k/(D+1),0,th)-(D-1+2*k*k*(D-1)/(D+1)**2*np.sin(th)**2)).max(),
                    np.abs(quotient(D,k,-k/(D+1),1,th)-(D-1+k*k*D/(D+1)**2*np.sin(th)**2)).max())
ck('both quotients equal the printed closed forms (D=2,3,4,5,8; k up to 30)',err<1e-6,'max error %.1e'%err)
ck('PLANTED g=-k/(kap+3) also works for functions of the angle',not all(quotient(4,k,-k/5,0,th).min()>=3-1e-6 for k in (2,9)))
gx,gw=np.polynomial.legendre.leggauss(400); T=(gx+1)*np.pi/2; TW=gw*np.pi/2; C,S=np.cos(T),np.sin(T)
def galerkin(D,F,l,N=60):           # density sin^(D-2) e^F; radial basis cos(n th); l>=1 basis sin(th)^l * cos(n th)
    w=TW*S**(D-2)*np.exp(F-F.max()); n=np.arange(N)[:,None]
    B,dB=np.cos(n*T),-n*np.sin(n*T)
    if l==0: B,dB=B[1:],dB[1:]; B=B-(B@w)[:,None]/w.sum()
    else: dB=l*S**(l-1)*C*B+S**l*dB; B=S**l*B
    A=(dB*w)@dB.T+(l*(l+D-3)*(B*w/S**2)@B.T if l else 0); M=(B*w)@B.T
    q=1/np.sqrt(np.diag(M)); A=A*q*q[:,None]; M=M*q*q[:,None]; e,V=eigh(M); k=e>1e-11*e[-1]; V=V[:,k]/np.sqrt(e[k])
    return eigh(V.T@A@V,eigvals_only=True)[0]
rows=[]; ok=True
for D in (2,3,4,5):
    for k in (0,.5,1,2,5,13.8,40):
        g=[galerkin(D,k*C,l) for l in (0,1,2)]; ok&=min(g)>=D-1-1e-6 and g[2]>=g[1]-1e-6
        if D==4: rows.append('%g: %.3f %.3f'%(k,g[0],g[1]))
ck('gap >= D-1 for D=2..5, k=0..40, harmonics l=0,1,2, increasing in l>=1',ok); print('      D=4, k: l=0, l=1 : '+'  '.join(rows))
ck('PLANTED gap >= 3.05 for all k on S^3',galerkin(4,0*C,0)<3.05)
gp=[galerkin(4,3*B*(((1+C)/2)**2+((1-C)/2)**2),0,40) for B in (2,6,10,14)]
ck('Theorem 2 (b), P=2: gap falls exponentially',gp[3]<1e-5*gp[0],' '.join('%.2e'%v for v in gp))
xs=np.linspace(.01,80,8000); R=r(xs); Rp=1-3*R/xs-R*R
ck("(L): x r' <= r, r' > 0, r >= 1-3/(2x); x r(x) concave in x^2",(xs*Rp<=R).all() and (Rp>0).all() and (R>=1-1.5/xs).all() and (np.diff(np.sqrt(np.linspace(.01,900,4000))*r(np.sqrt(np.linspace(.01,900,4000))),2)<1e-12).all())
ck("PLANTED x r' <= r/2",not (xs*Rp<=R/2).all())

print('2. Theorem 1, case 2: number of components of {F>=c} in the disc, three double staples at 120 degrees')
gr=np.linspace(-1,1,401); X,Y=np.meshgrid(gr,gr); disc=X*X+Y*Y<=1
v=[(np.cos(a),np.sin(a)) for a in (0,2*np.pi/3,4*np.pi/3)]
def comps(phi):
    F=2*sum(phi(np.clip(X*a+Y*b,-1,1)) for a,b in v); lo,hi=F[disc].min(),F[disc].max(); m=0
    for c in np.linspace(lo,hi,42)[1:-1]:
        L,n=label((F>=c)&disc,np.ones((3,3))); m=max(m,int((np.bincount(L.ravel())[1:]>40).sum()))   # ignore grid specks of up to 40 cells
    return m
odd={'t^3':lambda t:t**3,'t+t^3/20':lambda t:t+t**3/20,'sin 5t':lambda t:np.sin(5*t),'t-t^3/3':lambda t:t-t**3/3,'t^5-t^3':lambda t:t**5-t**3}
cc={n:comps(f) for n,f in odd.items()}; ck('every nonlinear odd phi tested has a disconnected level set',min(cc.values())>=2,str(cc))
ck('PLANTED t+t^3/20 is unimodal for these staples',cc['t+t^3/20']>1)
ck('SU(N) centre: value and Hessian sign, N=3..12; N=2 degenerate',all(np.isclose(np.cos(np.pi/N),np.cos(np.pi/N-2*np.pi/N)) and np.cos(np.pi/N)>.4 for N in range(3,13)) and abs(np.cos(np.pi/2))<1e-15)

print('3. Theorem 3 with actual links: torus 4^4, all links not in the star fixed, zero-temperature sweeps on the star')
def mul(a,b): return np.array([a[0]*b[0]-a[1:]@b[1:],*(a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:]))])
inv=lambda a:a*np.array([1,-1,-1,-1.])
n=4; E=np.eye(4,dtype=int); one=np.eye(4)[0]
def shift(x,m,k=1): y=list(x); y[m]=(y[m]+k)%n; return tuple(y)
def staples(U,x,m):
    out=[]
    for q in range(4):
        if q==m: continue
        a,b,c=U[shift(x,m)][q],U[shift(x,q)][m],U[x][q]; out.append(mul(c,mul(b,inv(a))))          # s(U a b^-1 c^-1)=U.(c b a^-1)
        y=shift(x,q,-1); a,b,c=U[shift(y,m)][q],U[y][m],U[y][q]; out.append(mul(inv(c),mul(b,a)))   # s(b a U^-1 c^-1)=U.(c^-1 b a)
    return out
def star_maxima(mstar,h=1.0,trials=20,crit=True):
    U={x:np.tile(one,(4,1)).copy() for x in itertools.product(range(n),repeat=4)}
    o=(0,0,0,0); arms=[(1,1),(1,-1),(2,1)][:mstar]; cen=[shift(o,q,s) for q,s in arms]; star=[o]+cen
    dirs=[(q,s) for q in (1,2,3) for s in (1,-1)]
    def setst(x,q,s,V):                                      # make the staple of (x,e1) in direction s*e_q equal V through its private transverse link
        if s==1: U[x][q]=V.copy()
        else: U[shift(x,q,-1)][q]=inv(V)
    ax=np.eye(4)[1:]                                          # h_j = h * axis j
    for j,c in enumerate(cen):
        fr=[d for d in dirs if shift(c,*d) !=o]; ang=np.arccos(h/1.0) if h<=1 else 0
        w=np.eye(4)[0]; vs=[ax[j],w,-w,w,-w]
        for d,V in zip(fr,vs): setst(c,*d,V)
    h0=-sum(ax[j] for j in range(mstar))/np.sqrt(2); nh=np.linalg.norm(h0); u=h0/nh; fr=[d for d in dirs if d not in arms]; k=len(fr)
    w=np.eye(4)[0]; pad=k-3; co=(nh-1)/2; vs=[u,co*u+np.sqrt(1-co*co)*w,co*u-np.sqrt(1-co*co)*w]
    if pad%2: a=nh/2; vs=[a*u+np.sqrt(1-a*a)*w,a*u-np.sqrt(1-a*a)*w]; pad=k-2
    vs+= [w,-w]*(pad//2)
    for d,V in zip(fr,vs): setst(o,*d,V)
    if not crit: 
        for d in fr: setst(o,*d,(lambda z:z/np.linalg.norm(z))(rng.normal(size=4)))
    sol=[]
    for _ in range(trials):
        for x in star: z=rng.normal(size=4); U[x][0]=z/np.linalg.norm(z)
        for it in range(160):
            for x in star: z=sum(staples(U,x,0)); U[x][0]=z/np.linalg.norm(z)
        val=sum(U[x][0]@sum(staples(U,x,0)) for x in star)-sum(U[c][0]@U[o][0] for c in cen)
        sol.append((np.concatenate([U[x][0] for x in star]),val))
    uniq=[]
    for z,val in sol:
        if all(np.linalg.norm(z-y)>.02 for y,_ in uniq): uniq.append((z,val))
    return uniq
u3=star_maxima(3); ck('m=3: exactly two maxima, centre link +- one unit vector, equal value',len(u3)==2 and np.allclose(u3[0][0][:4],-u3[1][0][:4],atol=1e-3) and abs(u3[0][1]-u3[1][1])<1e-6,'values %.5f %.5f (theory 3 sqrt 2 = %.5f)'%(u3[0][1],u3[-1][1],3*2**.5))
u2=star_maxima(2,trials=36); W=np.array([z[:4] for z,_ in u2]); vals=[q for _,q in u2]
ang=np.sort(np.arctan2(W[:,3],W[:,0])); gapmax=np.diff(np.r_[ang,ang[0]+2*np.pi]).max()
ck('m=2, critical surrounding: maxima fill one circle orthogonal to a_1, a_2',np.ptp(vals)<1e-6 and np.abs(W[:,1:3]).max()<1e-2 and gapmax<1,'%d points, widest gap %.2f'%(len(W),gapmax))
ck('m=1,2 with random other staples: one maximum',all(len(star_maxima(m,trials=6,crit=False))==1 for m in (1,2,1,2)))
ck('PLANTED m=3 always has one maximum',len(u3)>1)
Gb=lambda h,y:sum(np.sqrt(1+h*h+2*h*q)-h*q/np.sqrt(1+h*h) for q in y); sph=rng.normal(size=(20000,3)); sph/=np.linalg.norm(sph,axis=1)[:,None]
bar=[(3*np.sqrt(1+h*h)-Gb(h,np.vstack([sph,np.eye(3)]).T).max(),h) for h in np.arange(.2,5,.05)]; print('      barrier between the two maxima, best h: %.3f b at h=%.2f (text: about 0.2 b at most)'%max(bar))

print('4. Theorem 4 (a): exact small tori')
def u2d(b,V,N=60): 
    m=np.arange(1,N+1); f=lambda x:np.log(np.exp(V*(np.log(ive(m,x)*2/x)-np.log(2*ive(1,x)/x))).sum())+V*lw(x)
    d=1e-4; return (f(b+d)-f(b-d))/(2*d*V), (f(b+d)-2*f(b)+f(b-d))/(d*d*V)
bs=(.3,.7,1,1.5,2.3,4,6,9); ok=all(r(b)-1e-9<=u2d(b,V)[0]<=r(2*b)+1e-9 for b in bs for V in (16,24,36))
ck('2D SU(2) tori 4x4, 4x6, 6x6: r(b) <= u <= r(2b)',ok); ck('PLANTED u <= r(b) on the 4x4 torus',any(u2d(b,16)[0]>r(b)+1e-6 for b in bs),'u-r at b=6: %.2e'%(u2d(6,16)[0]-r(6)))
print('      2D torus 4x4: max of b c/u over b = %.3f (the value 1 of the text is for infinite volume)'%max(b*u2d(b,16)[1]/u2d(b,16)[0] for b in np.arange(.2,20,.2)))
def z2torus(b,Lx,Ly,Lt,drop=False):          # Z_2 gauge theory in d=3, exact transfer matrix; returns mean plaquette in (t,x) planes, or E_0(U_p) with one factor dropped
    N=2*Lx*Ly; st=1-2*((np.arange(2**N)[:,None]>>np.arange(N))&1); id=lambda x,y,m:2*((x%Lx)*Ly+y%Ly)+m
    pl=sum(st[:,id(x,y,0)]*st[:,id(x+1,y,1)]*st[:,id(x,y+1,0)]*st[:,id(x,y,1)] for x in range(Lx) for y in range(Ly))
                                              # gauge-average the time-like links: sum over gauge functions modulo the global one
    M=np.zeros((2**N,2**N)); H=np.zeros_like(M); K0=st@st.T
    for s in itertools.product((1,-1),repeat=Lx*Ly-1):
        g=np.array((1,)+s).reshape(Lx,Ly); sg=np.array([g[x,y]*g[(x+1)%Lx,y] if m==0 else g[x,y]*g[x,(y+1)%Ly] for x in range(Lx) for y in range(Ly) for m in (0,1)])
        q=st@(st*sg).T; e=np.exp(b*q); M+=e
        l=np.outer(st[:,0],st[:,0]*sg[0]); H+= l*(np.exp(b*(q-l)) if drop else e)
    v=np.exp(b*pl/2); M=M*v*v[:,None]; H=H*v*v[:,None]
    if drop:
        M2=np.zeros_like(M)
        for s in itertools.product((1,-1),repeat=Lx*Ly-1):
            g=np.array((1,)+s).reshape(Lx,Ly); sg=np.array([g[x,y]*g[(x+1)%Lx,y] if m==0 else g[x,y]*g[x,(y+1)%Ly] for x in range(Lx) for y in range(Ly) for m in (0,1)])
            q=st@(st*sg).T; M2+=np.exp(b*(q-np.outer(st[:,0],st[:,0]*sg[0])))
        M2=M2*v*v[:,None]; A=np.linalg.matrix_power(M/M.max(),Lt-1); return (A*H.T).sum()/(A*M2.T).sum()
    A=np.linalg.matrix_power(M/M.max(),Lt-1); return (A*H.T).sum()/(A*M.T).sum()
tz=[(b,z2torus(b,2,2,4),z2torus(b,2,2,4,True)) for b in (.1,.3,.5,.76,1.,1.5)]
ck('Z_2 gauge theory, d=3, torus 4x2x2 (reflected side 4): tanh b <= u <= tanh 4b, and E_0(U_p) >= 0 without the factor of p',all(np.tanh(b)<=u<=np.tanh(4*b) and e>=0 for b,u,e in tz),' '.join('%.3f'%u for _,u,_ in tz))
ck('   mixture formula u=(tanh b + e)/(1 + e tanh b), e=E_0(U_p)',all(abs(u-(np.tanh(b)+e)/(1+e*np.tanh(b)))<1e-9 for b,u,e in tz))
ck('PLANTED u <= tanh(3b/2)',any(u>np.tanh(1.5*b) for b,u,_ in tz))
ck('n I_n/I_1 increasing in b, n=2..12',all((np.diff(ive(m,xs)/ive(1,xs))>-1e-13).all() for m in range(2,13)))

print('5. numbers of section 4: bound on J, with and without the mean-field lower bound for F used by the program of the text')
ks=np.exp(np.linspace(np.log(1e-3),np.log(600),6000)); rk=r(ks); en=ks*rk-lw(ks)
MF=lambda b,d:((d-1)*b*rk**2+(d-1)*(d-2)/2*b*rk**4-(d-1)*en).max()
def Jb(b,d,mf):
    q=d*(d-1)/2; nn=2*(d-1); hs=np.exp(np.linspace(-4,5,400)); Fl=max(q*lw(b),MF(b,d) if mf else -1e9); a=(((d-1)*lw(d/2*(b+hs))-Fl)/(q*hs)).min()
    g=lambda t:np.sqrt(t)*r(b*np.sqrt(t)); c=brentq(lambda u:nn*u-g(nn+nn*(nn-2)+nn*u),1e-9,1) if g(nn+nn*(nn-2))>0 else 0
    return min(a,c,r(nn*b))-r(b),a-r(b),c-r(b)
B=np.arange(.05,14,.01)
for d in (4,5):
    for mf in (True,False):
        J=np.array([Jb(b,d,mf)[0] for b in B]); i=J.argmax(); print('      d=%d %s: max %.4f at b=%.2f; b=1: %.3f, 1.5: %.3f, 2.3: %.3f, 4: %.3f, 10: %.3f'%(d,'with mean field' if mf else 'as printed     ',J[i],B[i],*[Jb(b,d,mf)[0] for b in (1,1.5,2.3,4,10)]))
        if d==4: ck('   J < 0.47 for all b (%s)'%('with mean-field lower bound for F' if mf else 'as printed'),J.max()<.47)

print('6. Theorem 6 constants'); 
ck('2 sqrt 8 <= 5.7, 32 = (2 sqrt 8)^2, 2/sqrt 45 <= 0.3, 96*46 = 4416',2*8**.5<=5.7 and abs((2*8**.5)**2-32)<1e-9 and 2/45**.5<=.3 and 96*46==4416,'%.4f %.4f'%(2*8**.5,2/45**.5))
ck('dropped plaquettes per block 6 n^2(2n-1) <= 12 n^3',all(6*(m**4-m**2*(m-1)**2)<=12*m**3 for m in range(2,100)))

print('7. Theorem 7: the set M')
dirs=[int(c) for c in '1244323113234421']
def hits(D,L,f):
    out=[]
    for x in itertools.product(range(L),repeat=D):
        for m in range(D):
            for q in range(m+1,D):
                y=lambda a:tuple((x[i]+(i==a))%L for i in range(D)); out.append(f(x,m)+f(y(q),m)+f(x,q)+f(y(m),q))
    return np.array(out)
key=lambda x:sum((x[i]%2)<<(3-i) for i in range(4)); f=lambda x,m:int(dirs[key(x)]==m+1)
ck('the printed list meets every plaquette of the tori 2^4, 4^4 exactly once',all((hits(4,L,f)==1).all() for L in (2,4)))
ck('M is a union of straight lines: the next site along the chosen direction has the same direction',all(dirs[key(x)]==dirs[key(tuple(x[i]+(i==dirs[key(x)]-1) for i in range(4)))] for x in itertools.product((0,1),repeat=4)))
d2=dirs.copy(); d2[5]=1; f2=lambda x,m:int(d2[key(x)]==m+1); ck('PLANTED list with one direction changed',not (hits(4,2,f2)==1).all())
def lp(D):                                   # exact cover + "two links of M at a site lie on one axis" (valid because links along two axes at a site share a plaquette)
    X=list(itertools.product((0,1),repeat=D)); ix={(x,m):i for i,(x,m) in enumerate(itertools.product(X,range(D)))}; y=lambda x,a:tuple((x[i]+(i==a))%2 for i in range(D)); Aeq=[];Aub=[]
    for x in X:
        for m in range(D):
            for q in range(m+1,D):
                a=np.zeros(len(ix)); 
                for z in ((x,m),(y(x,q),m),(x,q),(y(x,m),q)): a[ix[z]]+=1
                Aeq.append(a)
        for sg in itertools.product((0,1),repeat=D):
            a=np.zeros(len(ix))
            for m in range(D): a[ix[(x if sg[m] else y(x,m),m)]]+=1
            Aub.append(a)
    return linprog(np.zeros(len(ix)),A_ub=np.array(Aub),b_ub=np.ones(len(Aub)),A_eq=np.array(Aeq),b_eq=np.ones(len(Aeq)),bounds=(0,1),method='highs').status
s4,s5=lp(4),lp(5); ck('such a set can exist for d=4 but NOT for d=5 (linear programme with the site constraints: feasible / infeasible)',s4==0 and s5==2,'status %d %d'%(s4,s5))
ck('PLANTED "all statements proved here hold in d=5" (Theorem 7 needs M)',s5==2)

print('8. other quoted numbers')
cq=C; wq=TW*S*S*2/np.pi
def Z2(b): rho=np.sqrt(2+2*cq); y=b*rho; return (wq*np.exp(b*cq)*2*iv(1,y)/y).sum()
def newt(z):
    for _ in range(50): d=1e-6; z=z-Z2(z)*2*d/(Z2(z+d)-Z2(z-d))
    return z
z=[newt(q) for q in (.7+2.1j,.87+3.6j)]; ck('two links with unit fields: zeros 0.715+2.115i, 0.867+3.639i',abs(z[0]-(.715+2.115j))<2e-3 and abs(z[1]-(.867+3.639j))<2e-3)
mfs=[rk[((3*b*(rk**2+rk**4)-3*en)).argmax()] for b in np.arange(1.6,1.8,.005)]; j=int(np.argmax(np.diff(mfs))); ck('axial mean field jumps near b=1.685 to about 0.71',abs(1.6+.005*(j+1)-1.685)<.006 and abs(mfs[j+1]-.71)<.02)
P=np.array([(7+2*10**.5)/9]); a=1/P; x=np.linspace(1e-5,.9999,200001); q=1.5*a-1+a/2*x*(x-1+a)/(1-x)**2; ck('Proposition 0 (i): threshold (7+2 sqrt 10)/9',abs(q.min())<1e-6)
print('RESULT: unexpected outcomes %d   time %.0f s'%(bad,time.time()-t0))
