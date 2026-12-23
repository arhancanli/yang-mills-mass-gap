"""Reading of box.c output, response vectors, fits.  k convention: weight exp(+ sum k_i E_i), so dP/dk_i = 2<E_i>_T - <E_i>_2T = 2 V_T (density_T - density_2T)."""
import numpy as np, glob, re, os
NM="wE wM w2E w2M rectS rectL rectM copS copL copM chairT chairX chairM perpT perpX perpM".split()
I={n:i for i,n in enumerate(NM)}
def comb(*n): v=np.zeros(16); v[[I[x] for x in n]]=1; return v
# name, coefficient vector, half oscillation per site (S = attained exactly, <= = upper bound), short description
TERMS=[("plaquette, all planes",comb("wE","wM"),6),("plaquette, time planes",comb("wE"),3),("plaquette, space planes",comb("wM"),3),
 ("adjoint, all planes",comb("w2E","w2M"),3),("adjoint, time planes",comb("w2E"),1.5),("adjoint, space planes",comb("w2M"),1.5),
 ("1x2 loop, all",comb("rectS","rectL","rectM"),12),("1x2 loop, 2 in time",comb("rectL"),3),("1x2 loop, space planes",comb("rectM"),6),
 ("bent 6-link loop, all",comb("chairT","chairX","chairM"),36),("bent loop, space only",comb("chairM"),12),
 ("pair coplanar, all",comb("copS","copL","copM"),12),("pair stacked in time",comb("copL"),3),("pair bent, all",comb("perpT","perpX","perpM"),36)]
def read(f):
    a=[];v=[];ce=None
    for l in open(f):
        if l[0]=='#': continue
        z=l.split()
        if l[0]=='c': ce=np.array(z[1:],float)
        elif l[0]=='v':
            if len(z)==153: v.append(np.array(z[1:],float))
        elif len(z)==16: a.append(np.array(z,float))
    return np.array(a),np.array(v),ce
def done(f): return all(os.path.exists(g) and open(g).read()[-120:].count('# acc') for g in (f,f[:-1]+'2'))
iu=np.triu_indices(16)
def cov_of(v,ce):   # list of (mean 16, second moments 136) -> covariance matrix by leave-one-out groups
    m=v[:,:16];q=v[:,16:]
    def f(mm,qq): C=np.zeros((16,16)); C[iu]=qq; C=C+C.T-np.diag(np.diag(C)); return C-np.outer(mm,mm)
    n=len(v);g=np.array_split(np.random.default_rng(1).permutation(n),40);S=m.sum(0);Qs=q.sum(0)
    full=f(S/n,Qs/n);J=np.array([f((S-m[h].sum(0))/(n-len(h)),(Qs-q[h].sum(0))/(n-len(h))) for h in g]);return full,J
def point(D,T,b,ex="",tw=0,cE=0,cM=0,bM=None):
    """combined over seeds: response vector R(16), covariance of it, number of lane-bins, optional variances"""
    bM=b if bM is None else bM
    fs=[f for f in sorted(glob.glob("%s/out/T%d_%s_%s_%s_%s_t%d_s*_1"%(D,T,b,bM,cE,cM,tw))) if done(f)]
    V=8*T**4;W=np.zeros((16,16));x=np.zeros(16);vv=[[],[]];ncy=0
    for f in fs:
        r1,r2=read(f),read(f[:-1]+"2");R=2*V*(r1[0].mean(0)-r2[0].mean(0));C=4*V*V*(np.cov(r1[0].T)/len(r1[0])+np.cov(r2[0].T)/len(r2[0]))
        w=np.linalg.inv(C);W+=w;x+=w@R
        for k,r in ((0,r1),(1,r2)):
            if len(r[1]): 
                n=len(r[1]); vv[k].append((n,)+cov_of(r[1],r[2]))
        ncy+=len(r1[0])*int(re.search(r"cycles/bin (\d+)",open(f).readline()).group(1))
    C=np.linalg.inv(W);out=dict(T=T,b=float(b),R=C@x,C=C,ncy=ncy,files=len(fs))
    if vv[0]:
        def merge(l): n=sum(z[0] for z in l);F=sum(z[0]*z[1] for z in l)/n;E=sum((z[0]/n)**2*((z[2]-z[2].mean(0))**2).sum(0)*(39/40) for z in l) if False else None;return n,F,l
        o=[merge(l) for l in vv];out['var']=o
    return out
def ddvar(p,c):   # 2 Var_1 - Var_2 of sum c_i E_i with error (jackknife), and the two variances
    res=[]
    for n,F,l in p['var']:
        val=c@F@c;e2=0
        for m,f,J in l: q=np.einsum('i,kij,j->k',c,J,c);e2+=(m/n)**2*(39/40)*((q-q.mean())**2).sum()
        res.append((val,np.sqrt(e2)))
    return 2*res[0][0]-res[1][0],np.hypot(2*res[0][1],res[1][1]),res[0][0],res[1][0]

RHO=0.35   # correlation of the noise of two runs with the same seed at different couplings (seedtest.py: 0.27 for bins that overlap by 0.91, T=2, b=1.3 and 1.4), scaled by the overlap
def runs(D,T):
    """every finished unperturbed run of box size T as its own data point"""
    o=[]
    for f in sorted(glob.glob(D+"/out/T%d_*_t0_s*_1"%T)):
        m=re.search(r"T%d_([\d.]+)_\1_0_0_t0_s(\d+)_1$"%T,f)
        if not m or not done(f): continue
        r1,r2=read(f),read(f[:-1]+"2");V=8*T**4
        o.append(dict(T=T,b=float(m.group(1)),bs=m.group(1),seed=int(m.group(2)),R=2*V*(r1[0].mean(0)-r2[0].mean(0)),C=4*V*V*(np.cov(r1[0].T)/len(r1[0])+np.cov(r2[0].T)/len(r2[0])),
            ncy=len(r1[0])*int(re.search(r"cycles/bin (\d+)",open(f).readline()).group(1))))
    return sorted(o,key=lambda p:(p['b'],p['seed']))
def bigcov(ps,M):
    """covariance of the stacked vectors M R over all runs, with the common noise of equal seeds"""
    n=len(M);A=[np.linalg.cholesky(M@p['C']@M.T+1e-14*np.eye(n)) for p in ps];K=np.zeros((n*len(ps),)*2)
    for i,p in enumerate(ps):
        for j,q in enumerate(ps):
            r=1 if i==j else RHO*np.sqrt(min(p['ncy'],q['ncy'])/max(p['ncy'],q['ncy'])) if p['seed']==q['seed'] else 0
            if r: K[n*i:n*i+n,n*j:n*j+n]=r*A[i]@A[j].T
    return K
