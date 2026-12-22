"""Referee: Lemma 1 and Lemma 2 tested on SU(2) itself.
(A) Lemma 1, exact integrals. The 120 elements of the binary icosahedral group integrate every polynomial of degree <= 11 on SU(2) exactly, so for
    r_e = a_e chi_1 (all edges) the integral over three vertices (the fourth fixed) is a finite sum. Every graph A of the lemma is tested, with the
    shifts M_e = 1 and random, and any choice of which edge gets sigma. Planted: c/4 instead of c/3; hub with its L2 norm instead of its sup.
(B) Lemma 1 for the real g = |f_h|, |f_i| at b = 0.515 (Monte Carlo, all types with M = 1 and random M).
(C) Lemma 2 for one cut: the open 2^4 cell (32 links, 24 plaquettes), int prod |f_h| against kappa_h^24, and mixed types (Monte Carlo).
(D) z of a cube surface, exact character sum, against the bound."""
import itertools,math
import numpy as np
from scipy.special import iv
rng=np.random.default_rng(20261222)
def mul(x,y):
    a,b,c,d=np.moveaxis(x,-1,0); e,f,g,h=np.moveaxis(y,-1,0)
    return np.stack([a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e],-1)
conj=lambda x: x*np.array([1,-1,-1,-1])
haar=lambda *n: (lambda z: z/np.linalg.norm(z,axis=-1,keepdims=True))(rng.normal(size=n+(4,)))
ph=(1+5**.5)/2; G=[]
for k in range(4):
    for s in(1,-1): v=[0]*4; v[k]=s; G.append(v)
G+=[list(x) for x in itertools.product((.5,-.5),repeat=4)]
for p in itertools.permutations(range(4)):
    if sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2==0:
        for s in itertools.product((1,-1),repeat=3):
            b=[ph/2*s[0],.5*s[1],1/(2*ph)*s[2],0]; v=[0]*4
            for i in range(4): v[p[i]]=b[i]
            G.append(v)
G=np.unique(np.round(np.array(G),12),axis=0); assert len(G)==120
m=lambda k:(G[:,0]**k).mean(); assert all(abs(m(2*k)-math.comb(2*k,k)/4**k/(k+1))<1e-12 for k in range(1,6))
ED=list(itertools.combinations(range(4),2)); GR=[]
for k in range(1,64):
    a=[e for e in range(6) if k>>e&1]; dg=[sum(v in ED[e] for e in a) for v in range(4)]
    if 1 not in dg: GR.append((a,dg))
chi=lambda q: 4*q[...,0]**2-1
def exact(a,al,M):      # int prod_{e in a} al_e chi_1(U_i M U_j^-1), U_4 = 1
    f=[np.ones((120,120)) for _ in range(3)]; g=[np.ones(120) for _ in range(3)]
    for e in a:
        i,j=ED[e]
        if j<3: f[{(0,1):0,(0,2):1,(1,2):2}[i,j]]=al[e]*chi(mul(mul(G,M[e])[:,None],conj(G)[None]))
        else: g[i]=al[e]*chi(mul(G,M[e]))
    A=(g[0][:,None]*f[0]*g[1][None]); return float((((f[1].T@(A))*f[2].T)*g[2][:,None]).sum()/120**3)
def bounds(a,dg,al,cf=1/3,hubnorm=3.):
    r=[abs(x) for x in al]; s=[abs(x)*cf for x in al]; pr=math.prod
    if len(a)==3: return [pr(s[e] if e==x else r[e] for e in a) for x in a]
    if len(a)==4: return [pr(r[e] if e in x else s[e] for e in a) for x in itertools.combinations(a,2)]
    if len(a)==5:
        hub=[e for e in a if dg[ED[e][0]]==3 and dg[ED[e][1]]==3][0]; return [hubnorm*r[hub]*pr(r[e]*cf**.5 for e in a if e!=hub)]
    return [pr(r[e] for e in a)]
top={3:0,4:0,5:0,6:0}; pl1={3:0,4:0}; pl5=0; tot=0
for trial in range(41):
    M=np.tile([1.,0,0,0],(6,1)) if trial==0 else haar(6); al=[1.]*6 if trial==0 else list(rng.uniform(-1,1,6))
    for a,dg in GR:
        v=abs(exact(a,al,M)); B=min(bounds(a,dg,al)); top[len(a)]=max(top[len(a)],v/B); tot+=1
        if len(a)<5: pl1[len(a)]=max(pl1[len(a)],v/min(bounds(a,dg,al,cf=1/4)))
print("(A) exact integrals: %d cases; largest |integral|/bound: triangle %.6f, 4-cycle %.6f, K4 minus an edge %.6f, K4 %.6f (all must be <= 1)"%(tot,*[top[k] for k in(3,4,5,6)]))
print("    planted c/4: triangle %.4f, 4-cycle %.4f (must exceed 1)"%(pl1[3],pl1[4]))
# hub: a function with a high peak shows why sup and not L2 is needed; r_hub = Dirichlet-type kernel sum_j<=J (2j+1)chi_2j.., others chi_1: exact by characters
for J in (1,2,6):
    # int hub * (chi_1/3)^2 over SU(2), hub = sum_{j=1..J} (2j+1) chi_j ; chi_1^2 = chi_0+chi_1+chi_2
    val=(3*(J>=1)+5*(J>=2))/9; l2=math.sqrt(sum((2*j+1)**2 for j in range(1,J+1))); sup=sum((2*j+1)**2 for j in range(1,J+1)); print("    hub sum_{j<=%d}(2j+1)chi_j, other edges chi_1: value %.4f, sup bound %.4f, with L2 norm of the hub %.4f"%(J,val,sup*(1/3)**2,l2*(1/9)))
b=.515; c=2*iv(1,b)/b; th=(np.arange(200000)+.5)*math.pi/2/200000; w=np.sin(th)**2*2/200000; s=np.cos(th)
gh=lambda s:np.abs(np.sinh(b*s))/c; gi=lambda s:np.abs(np.cosh(b*s)/c-1); K={1:.2325,2:.0290}
N=1000000; U=haar(N,4); worst=0; full=[]
for ty in sorted({min(tuple(t[ED.index(tuple(sorted((p[i],p[j]))))] for i,j in ED) for p in itertools.permutations(range(4))) for t in itertools.product((0,1,2),repeat=6)}):
    if not any(ty): continue
    for shift in (0,1):
        f=np.ones(N)
        for e,(i,j) in enumerate(ED):
            if ty[e]:
                x=U[:,i]; x=mul(x,haar(1)) if shift else x; q=np.clip((x*U[:,j]).sum(1),-1,1); f*=gh(q) if ty[e]==1 else gi(q)
        k=K[1]**ty.count(1)*K[2]**ty.count(2); v=f.mean()/k; er_=f.std()/N**.5/k
        if v>worst: worst,wt,er=v,ty,er_
        if ty==(1,)*6 and not shift: full=(v,er_)
m1=float(gh(s)@w)/.2325
print("(B) real g, all types: largest (integral)/(kappa product) %.4f +- %.4f at %s; six half-integer edges, M=1: %.4f +- %.4f (must be <= 1)"%(worst,er,wt,*full))
print("    planted kappa_h = ||f_h||_1 with M=1: %.3f (must exceed 1)"%(full[0]/m1**6))
# (C) open 2^4 cell
st=list(itertools.product((0,1),repeat=4)); lk={}
for v in st:
    for i in range(4):
        if v[i]==0: lk[v,i]=len(lk)
P=[(v,i,j) for v in st for i,j in itertools.combinations(range(4),2) if v[i]==v[j]==0]; assert len(lk)==32 and len(P)==24
sh=lambda v,i: tuple(v[k]+(k==i) for k in range(4)); acc=np.zeros(3); sq=np.zeros(3); n=0
mix=rng.permutation(24)[:12]
for rep in range(25):
    V=haar(40000,32); f=np.ones((3,40000))
    for k,(v,i,j) in enumerate(P):
        q=mul(mul(V[:,lk[v,i]],V[:,lk[sh(v,i),j]]),conj(mul(V[:,lk[v,j]],V[:,lk[sh(v,j),i]])))[:,0]
        a,bb=gh(q)/.2325,gi(q)/.0290; f[0]*=a; f[1]*=bb; f[2]*=a if k in mix else bb
    acc+=f.sum(1); sq+=(f*f).sum(1); n+=40000
mu=acc/n; er=np.sqrt((sq/n-mu**2)/n)
print("(C) open 2^4 cell, integral/(product of kappas): all h %.4f+-%.4f, all i %.4f+-%.4f, half and half %.4f+-%.4f (must be <= 1); planted kappa_h = 0.205: %.2f+-%.2f (must exceed 1)"%(mu[0],er[0],mu[1],er[1],mu[2],er[2],mu[0]*(.2325/.205)**24,er[0]*(.2325/.205)**24))
u=lambda n: iv(n+1,b)/iv(1,b)
print("(D) cube surface: z(H) = %.4e <= kappa_h^6 = %.4e; z(I) = %.4e <= kappa_i^6 = %.4e; both by sum of d^2 u_d^6"%(sum((n+1)**2*u(n)**6 for n in range(1,20,2)),.2325**6,sum((n+1)**2*u(n)**6 for n in range(2,20,2)),.029**6))
