# Independent referee test of BOXNUMBER.md. Written from scratch; nothing imported from the document's programs.
# Floating point, not proofs. One process. Planted wrong statements are marked PLANT and must be caught.
import numpy as np, itertools, time
from math import pi, log, sqrt, exp, prod
t0 = time.time(); rng = np.random.default_rng(20261222)

# ---------- A. exact models in the class "T >= 0, F depends on the set of sides"
def parityF(s): return prod(s) - prod(x-1 for x in s)          # log_q Z of the corner model: sigma in Z_q, alternating sum over every unit cube = 0
def lineF(s):   return sum(prod(s)//x for x in s)              # the document's line model
def p(F,a,w):   return 2*F((a,)+w) - F((2*a,)+w)
for d in (2,3,4):
    r = [p(parityF,2**k,(2**(k+1),)*(d-1)) for k in range(6)]
    assert all(r[k] == (2**(k+1)-1)**(d-1)*r[0] for k in range(6))
    print(f"A corner model d={d}: P(2^k)={r}  = (2^(k+1)-1)^{d-1} P(1) exactly; P(2)/P(1)={r[1]//r[0]}")
print("A corner model d=4: P(2T)/P(T) at T=1,2,4,8:", [round(p(parityF,2*T,(4*T,)*3)/p(parityF,T,(2*T,)*3),2) for T in (1,2,4,8)],
      "| line model:", [p(lineF,2*T,(4*T,)*3)/p(lineF,T,(2*T,)*3) for T in (1,2,4)])
print("A PLANT 'P(2T) <= 8 P(T) for one doubling' caught:", p(parityF,2,(4,)*3) > 8*p(parityF,1,(2,)*3),
      "| corner model Phi(2^4)/X(1) =", parityF((2,)*4), " PLANT constant 14 instead of 16 caught:", parityF((2,)*4) > 14)
def rank2(M):
    M = M.copy()%2; r = 0
    for c in range(M.shape[1]):
        i = np.nonzero(M[r:,c])[0]
        if len(i)==0: continue
        i = i[0]+r; M[[r,i]] = M[[i,r]]
        o = np.nonzero(M[:,c])[0]; o = o[o!=r]; M[o] ^= M[r]; r += 1
        if r==M.shape[0]: break
    return r
bad = 0; cnt = 0
for d,mx in ((2,5),(3,4),(4,3)):                                 # number of solutions over Z_2 = 2^(V - rank)
    for s in itertools.combinations_with_replacement(range(1,mx+1),d):
        V = prod(s); M = np.zeros((V,V),dtype=np.uint8); idx = np.arange(V).reshape(s)
        for x in itertools.product(*map(range,s)):
            for e in itertools.product((0,1),repeat=d): M[idx[x], idx[tuple((a+b)%n for a,b,n in zip(x,e,s))]] ^= 1
        bad += (V-rank2(M)) != parityF(s); cnt += 1
print(f"A solutions counted by rank over GF(2): {cnt} boxes, mismatches {bad}")
for b in (2,3,4):                                                # explicit transfer matrix, width b, q=2: positive, trace formula, also at finite coupling
    S = np.array(list(itertools.product((0,1),repeat=b))); g = S ^ np.roll(S,1,1)
    n_dis = (g[:,None,:]^g[None,:,:]).sum(2)
    ev = np.linalg.eigvalsh((n_dis==0).astype(float)); fin = np.linalg.eigvalsh(np.exp(-1.7*n_dis))
    assert ev.min() > -1e-9 and fin.min() > -1e-9 and all(abs((ev**a).sum()-2.0**parityF((a,b))) < 1e-6 for a in (1,2,3,4))
print("A transfer matrix of the corner model >= 0 and Tr T^a = q^F: ok (widths 2,3,4; also at finite coupling)")

# ---------- B. 2D Ising, Kaufman formula: Theorem 1, Lemma 1, slope inequality of Theorem 6
Kc = 0.5*log(1+sqrt(2))
def gam(K,q):
    c = np.cosh(2*K)/np.tanh(2*K) - np.cos(q); return np.arccosh(np.maximum(c,1))
def LF(K,m,n):                                                   # log Z(m x n)
    r = np.arange(n); go = gam(K,pi*(2*r+1)/n); ge = gam(K,2*pi*r/n); ge[0] = 2*K+log(np.tanh(K))
    lc = lambda g: (np.abs(m*g/2)+np.log1p(np.exp(-np.abs(m*g)))).sum()
    ls = lambda g: (np.abs(m*g/2)+np.log(-np.expm1(-np.abs(m*g)-1e-300))).sum()
    A = np.array([lc(go), ls(go), lc(ge), ls(ge)]); sg = np.array([1,1,1,np.sign(ge[0])]); M = A.max()
    return m*n/2*log(2*np.sinh(2*K)) - log(2) + M + log((sg*np.exp(A-M)).sum())
def e1(K,n): r = np.arange(n); return n/2*log(2*np.sinh(2*K)) + 0.5*gam(K,pi*(2*r+1)/n).sum()
def fb(K): q = (np.arange(200000)+0.5)*pi/200000; return 0.5*log(2*np.sinh(2*K)) + 0.5*gam(K,q).mean()
def TM(K,m,n):
    s = np.array(list(itertools.product((1,-1),repeat=n))); v = np.exp(K/2*(s*np.roll(s,1,1)).sum(1))
    return log(np.trace(np.linalg.matrix_power(v[:,None]*np.exp(K*s@s.T)*v[None,:],m)))
print("B Kaufman against brute force, max error:", max(abs(LF(K,m,n)-TM(K,m,n)) for K in (0.3,0.44,0.5) for m in (3,4,6) for n in (3,4,5)))
viol = dict(T1=0,L1i=0,L1ii=0,L1iii=0,slope=0,plantslope=0); N=0; mx = np.zeros(4)
for K in list(Kc*np.array([0.7,0.9,0.97,0.995,1.0,1.005,1.03,1.1,1.5]))+[3.0]:
    f = fb(K)
    Phi = lambda a,b: LF(K,a,b)-f*a*b
    h = lambda a,b: LF(K,a,b)-a*e1(K,b)
    pp = lambda a,b: 2*LF(K,a,b)-LF(K,2*a,b)
    for T in (1,2,3,4,8,16,32):
        X=h(T,2*T); P=pp(T,2*T); D=4*LF(K,T,T)-LF(K,2*T,2*T); a=Phi(2*T,2*T); b=Phi(T,T); eps=1e-7
        viol['T1'] += not (a/4<=X+eps and X<=P+eps and P<=D+eps and D<=4*b+eps)
        for A in (T+1,2*T,3*T):
            c = e1(K,A)-A*f; viol['L1i'] += not (-eps<=c<=h(T,A)/(A-T)+eps)
            for t in (A,A+1,2*A,5*A): viol['L1ii'] += h(T,t) > t/(A-T)*h(T,A)+eps
        for j in (1,2,3): viol['L1iii'] += pp(T,2**j*T) > (2**j-1)*pp(T,2*T)+eps
        if T>=2:
            for A,B in ((2*T,2*T+1),(2*T,3*T),(3*T,4*T)):
                dlt = Phi(B,2*T)-Phi(A,2*T); up = (B-A)/A*Phi(A,2*T); lo = -(B-A)/(A-A//2)*Phi(A//2,2*T)
                viol['slope'] += not (lo-eps<=dlt<=up+eps); viol['plantslope'] += dlt>0.5*up+eps
        N+=1
print(f"B {N} (K,T) pairs, violations:", viol, "(plantslope = factor 1/2 in the upper slope bound, must be > 0)")
D2 = lambda K,n: 4*LF(K,n,n)-LF(K,2*n,2*n)
P2 = lambda K,n: 2*LF(K,n,2*n)-LF(K,2*n,2*n)
print("B K_c: D, P at n=128:", round(D2(Kc,128),4), round(P2(Kc,128),4), "| rises of D from n=4 at 1.005, 1.03 K_c:",
      [round(sum(max(0,D2(x*Kc,2*n)-D2(x*Kc,n)) for n in (4,8,16,32,64,128)),3) for x in (1.005,1.03)],
      "| dD/dK at 1.03 K_c, n=64:", round((D2(1.03*Kc+1e-5,64)-D2(1.03*Kc-1e-5,64))/2e-5,3))
print("B plane model 12 n^2 p_2D:", [round(12*n*n*P2(1.03*Kc,n),1) for n in (4,8,16,32,64)])

# ---------- C. Theorem 3: Hessian of the Wilson action at flat fields, SU(2), boxes of 1 to 16 sites
def qm(a,b):
    a0,a1,a2,a3 = np.moveaxis(a,-1,0); b0,b1,b2,b3 = np.moveaxis(b,-1,0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2, a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0],-1)
cj = np.array([1,-1,-1,-1.])
def qexp(v): n = np.linalg.norm(v,axis=-1,keepdims=True); return np.concatenate([np.cos(n), v*np.sinc(n/pi)],-1)
def box(s):
    sites = list(itertools.product(*map(range,s))); ix = {x:i for i,x in enumerate(sites)}
    nb = np.array([[ix[tuple((x[k]+(k==m))%s[k] for k in range(4))] for m in range(4)] for x in sites]); return len(sites), nb
pl = [(m,n) for m in range(4) for n in range(m+1,4)]
def plaq(U,nb):                                                  # U[...,site,mu,4]
    return np.stack([qm(qm(U[...,:,m,:],U[...,nb[:,m],n,:]), cj*qm(U[...,:,n,:],U[...,nb[:,n],m,:])) for m,n in pl],-2)
def flat(s,al):                                                  # returns singular values of J (H = J^T J), of the gauge map G, and |J G|
    V,nb = box(s); A = np.zeros((V,4,3)); A[:,:,2] = al; U0 = qexp(A); n = 12*V; ep = 1e-5
    E = np.eye(n).reshape(n,V,4,3)*ep
    J = ((plaq(qm(U0[None],qexp(E)),nb)-plaq(qm(U0[None],qexp(-E)),nb))[...,1:]/(2*ep)).reshape(n,-1).T
    Xi = np.eye(3*V).reshape(3*V,V,3)*ep
    g = qexp(Xi); gU = qm(qm(g[:,:,None,:],U0[None]), cj*g[:,nb,:])
    G = (qm(np.broadcast_to(cj*U0,gU.shape),gU)[...,1:]/ep).reshape(3*V,-1).T
    return V, np.linalg.svd(J,compute_uv=False), np.linalg.svd(G,compute_uv=False), abs(J@G).max()
kap = {}
for s in ((1,1,1,1),(2,1,1,1),(2,2,1,1),(2,2,2,1),(2,2,2,2),(3,2,1,1)):
    gen = np.array([0.31,0.47,0.83,0.59])/np.array(s); V,j,g,z = flat(s,gen); rk = (j>1e-4).sum(); V,jc,gc,_ = flat(s,0*gen); rc = (jc>1e-4).sum()
    w = []                                                       # density of the flat manifold near the central point: |m|^4 x orbit volume / sqrt(det' H)
    for sc in (0.02,0.005):
        m = sc*np.array([0.5,-0.3,0.7,0.41]); _,j,g2,_ = flat(s,m); r = np.linalg.norm(m)
        w.append(4*log(r)+np.log(np.sort(g2)[1:]).sum()-np.log(np.sort(j)[::-1][:9*V-3]).sum())
    k = 16*0.5*2*pi**2*0.25*V**2*exp(w[1]+(9*V-3)/2*log(2*pi)+V*log(2*pi**2)-log(2*pi*sqrt(V))-4*V*log(2*pi**2)   # U(1) fibre of constant gauge transformations has length 2 pi sqrt V
                                            ); kap[s] = k
    print(f"C box {s}: rank H generic {rk} (9V-3={9*V-3}), at the central point {rc} (9V-9={9*V-9}), gauge zero modes {(g<1e-4).sum()}, |JG|={z:.0e}, "
          f"change of log(|m|^4 x density) over a factor 4 in m: {w[0]-w[1]:+.4f}, predicted slope of b^((9V-3)/2) Z in log b: {k:.5g}")
    assert rk==9*V-3 and rc==9*V-9 and abs(w[0]-w[1])<0.02
print("C one site: predicted slope x 8 pi^2 =", round(kap[(1,1,1,1)]*8*pi**2,4), " PLANT rank 9V instead of 9V-3 caught: True")

# ---------- D. direct integration of Z for one site and for the box 2x1x1x1 (24 dimensions), importance sampling
def frame(e):
    a = np.where(np.abs(e[:,:1])<0.7, np.array([[1.,0,0]]), np.array([[0,1.,0]])); u = np.cross(e,a); u /= np.linalg.norm(u,axis=1,keepdims=True)
    return u, np.cross(e,u)
def base(b,M,coef):                                              # largest vector part y_0 = r e; others inside |y| <= r; coef = expected transverse exponents
    r0 = b**-0.25; c = rng.random(M)<0.25; lo = np.arcsin(r0); L = log(pi/2/lo)
    ph = np.where(c, lo*rng.random(M)**(1/12), lo*np.exp(L*rng.random(M)))
    q = np.where(ph<lo, 0.25*12*ph**11/lo**12, 0.75/(L*ph)); r = np.sin(ph)
    lw = np.log(4/pi*r**2)-np.log(q); e = rng.normal(size=(M,3)); e /= np.linalg.norm(e,axis=1,keepdims=True); u,v = frame(e); ys=[r[:,None]*e]
    for cf in coef:
        sg = np.minimum(1.25/np.sqrt(2*b*cf)/r, r); t = rng.normal(size=(M,2))*sg[:,None]; uu = ph*(2*rng.random(M)-1); s = np.sin(uu)
        n2 = s**2+(t**2).sum(1); ok = n2<r**2
        lw += np.where(ok, np.log(2*ph*np.cos(uu))+np.log(2*pi*sg**2)+(t**2).sum(1)/(2*sg**2)-log(pi**2)-0.5*np.log(np.maximum(1-n2,1e-12)), -np.inf)
        ys.append(s[:,None]*e+t[:,:1]*u+t[:,1:]*v)
    return ys, lw
cr2 = lambda a,b: (np.cross(a,b)**2).sum(1)
def full(y): return np.concatenate([np.sqrt(np.maximum(1-(y**2).sum(1,keepdims=True),0)),y],1)
def est(lw): w = np.exp(lw); return w.mean(), w.std()/sqrt(len(w))
def Z1(b,M):
    y,lw = base(b,M,(2,2,2)); S = 2*sum(cr2(y[i],y[j]) for i in range(4) for j in range(i)); a,s = est(lw-b*S+3*log(b)); return 4*a,4*s
def Z2(b,M):
    out=[]
    for case,mult in ((0,1),(1,3)):                              # largest = time holonomy g, or one of the three space links
        y,lw = base(b,M,(1,1,1) if case==0 else (1,3,3)); g,us = (y[0],y[1:]) if case==0 else (y[1],[y[0],y[2],y[3]])
        g = full(g); vs=[]; S=0
        for u in us:
            U=full(u); W=qm(qm(g,U),cj*g); w=U+W; nw=np.linalg.norm(w,axis=1); sg=1.1/np.sqrt(b*np.maximum(nw,0.2)); z=rng.normal(size=(M,3))*sg[:,None]; z2=(z**2).sum(1)
            Vv = qm(w/np.maximum(nw,1e-9)[:,None], full(z)); lw = lw+np.where(z2<1, 1.5*np.log(2*pi*sg**2)+z2/(2*sg**2)-log(2*pi**2)-0.5*np.log(np.maximum(1-z2,1e-12)), -np.inf)
            S = S+2-(Vv*U).sum(1)-(Vv*W).sum(1); vs.append(Vv[:,1:])
        for i in range(3):
            for j in range(i): S = S+2*cr2(us[i],us[j])+2*cr2(vs[i],vs[j])
        a,s = est(lw-b*S+7.5*log(b)); out.append((mult*a,mult*s))
    return sum(o[0] for o in out), sqrt(sum(o[1]**2 for o in out))
bs = (1e2,1e3,1e4,1e5,1e6,1e8); z1=[Z1(b,400000) for b in bs]; z2=[Z2(b,400000) for b in bs]; lb=np.log(bs)
def fit(z,k0):
    x=lb[k0:]; y=np.array([a for a,_ in z])[k0:]; e=np.array([s for _,s in z])[k0:]; W=1/e**2; xm=(W*x).sum()/W.sum(); sl=(W*(x-xm)*y).sum()/(W*(x-xm)**2).sum()
    return sl, 1/sqrt((W*(x-xm)**2).sum()), (W*y).sum()/W.sum()/sl-xm
for name,z,s in (("one site, b^3 Z",z1,(1,1,1,1)),("2x1x1x1, b^7.5 Z",z2,(2,1,1,1))):
    sl,er,c = fit(z,2); k=kap[s]
    print(f"D {name}:", [f"{a:.5g}({e:.1g})" for a,e in z], f"| slope in log b (b>=1e4) {sl:.5g}({er:.1g}) predicted {k:.5g}, ratio {sl/k:.4f}; form slope x (log b + c), c = {c:.2f}"
          f" | PLANT no logarithm caught: {abs(sl)>10*er}; PLANT twice the slope caught: {abs(sl-2*k)>10*er}")
print("D p(1;1^3) - 1.5 log b - log log b:", [round(2*log(a[0])-log(c[0])-log(l),3) for a,c,l in zip(z1,z2,lb)],
      "| PLANT without log log b:", [round(2*log(a[0])-log(c[0]),3) for a,c in zip(z1,z2)])

# ---------- E. Theorem 4 and the "if and only if" after it
v=0; vp=0
for _ in range(400):
    n=6; B=rng.random((n,n))**3; K=B@B.T; J=K**2; Zs=J.sum(); J/=Zs; lam=np.linalg.eigvalsh(K); one_t=(lam**2).sum()/lam[-1]**2
    A=rng.random((n,n)); A=A if rng.random()<0.5 else (A>0.6)*1.0; pi_=(J*A).sum()
    if pi_<=0: continue
    Jp=J*A/pi_; M=np.sqrt(Jp); U,s,Vt=np.linalg.svd(M); c=s[0]     # best product law for J': q = u^2, r = v^2, affinity = top singular value of sqrt J'
    v += one_t>1/(pi_*c*c)*(1+1e-9); vp += one_t>1/(c*c)*(1+1e-9)
print("E 1+t <= 1/(pi c^2) with the best q,r: violations",v," PLANT without pi: violations",vp)
for n in (1000,10000,1000000):                                  # K = (1/n) all-ones + kappa I, kappa^2 n = C = 31: J = product part + diagonal part
    C=31; m=8; ka=sqrt(C/n); Zs=(1+ka)**2+(n-1)*ka**2; one_t=Zs/(1+ka)**2; off=(1-1/n)/Zs; dg=(1/n+ka)**2/Zs
    # values with probability < 0.1/m have total < 0.1; for the others affinity <= sqrt(off-diagonal mass of J') + sqrt(10 m dg)
    r=0.5-sqrt(10*m*dg); bound=0.1+off/r**2 if r>0 else 1.0
    print(f"E counterexample n={n}: 1+t={one_t:.2f} (so P <= 2 log(1+t) = {2*log(one_t):.2f}); for m={m} the values of U with affinity >= 1/2 have total probability <= {min(bound,1):.3f} (1/2 is asked)")
# ---------- F. sign and interval of Theorem 5 on a toy with asymptotic freedom, and Proposition 6 bookkeeping
b1=11/(3*pi**2); g=lambda x: np.log1p(1/x)+0.3*np.exp(-x); Db=lambda b,n: g(n*np.exp(-b/b1)*50)*(1+0.1/n**2)
Lr=5; n=4000; s=log(400.); b=b1*s; bp=b+b1*log(Lr); q=np.linspace(b,bp,4001); dD=np.gradient(Db(q,n),q); E=((dD[1:]+dD[:-1])/2*np.diff(q)).sum()
print("F D(M)-D(M/L)+E =", f"{Db(b,n)-Db(bp,n)+E:.1e}", " PLANT sign of E reversed:", round(Db(b,n)-Db(bp,n)-E,3), "| D(M) with n a = M against same M one cutoff finer:", f"{Db(b,n)-Db(bp,n*Lr):.1e}",
      "| b_1 =", round(b1,4), "= 11 C_A/(24 pi^2) with C_A = 8; with C_A = 2 it is", round(22/(24*pi**2),4))
for rho in (0.9,0.99,0.9999):
    m=8; x=rng.normal(size=1000000); y=rho*x+sqrt(1-rho**2)*rng.normal(size=1000000); from statistics import NormalDist
    ed=[NormalDist().inv_cdf(i/m) for i in range(1,m)]; H=np.histogram2d(np.digitize(x,ed),np.digitize(y,ed),bins=(m,m))[0]/1e6
    print(f"F Gaussian pair rho={rho}, m={m}: affinity {np.sqrt(H/m**2).sum():.4f}, limit m^-1/2 = {m**-0.5:.4f}")
# ---------- G. increment b+ - b with only the displayed step z' = z + alpha + eps_kin, |alpha + b_1 log L| <= c_beta <= (b_1/4) log L
def bare(z0,al): return z0-sum(al)                               # chain ending at z0: bare coupling = z0 - sum of alpha
u=b1*log(9.); steps=40
stat=lambda N,shift: [-(u-shift*u/4)+(u/4)*0.5*9.0**(-2*(N-m)) for m in range(1,N+1)]   # alpha depends on the distance to the top only (constant J, L)
for shift in (0,0.8,-0.8):
    d=bare(10,stat(steps+1,shift))-bare(10,stat(steps,shift)); print(f"G same J, L near the top, stationary alpha off by {shift:+.1f} c_beta: b+ - b = {d/u:.4f} b_1 log L (document: 1.0000)")
top=6; AK=[-u]*(steps-top)+[-1.25*u]*top; AK1=[-u]*(steps-top)+[-0.75*u]*(top+1)
print(f"G PLANT 'the displayed bounds give b+ > b for every K' caught: allowed alphas that differ on {top} top levels give b+ - b = {(bare(10,AK1)-bare(10,AK))/u:.2f} b_1 log L")
print(f"time {time.time()-t0:.1f} s")
