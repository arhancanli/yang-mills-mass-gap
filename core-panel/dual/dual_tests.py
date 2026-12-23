"""Tests for DUAL.md. Sections: A weights and S-matrix, B K=3 on T^4 cells (exact enumeration), C S2xS2 and Sg x S2,
D signs of the plaquette operator in the spin-network basis (exact), E binary icosahedral filter, F photon number."""
import numpy as np, itertools, math, sys, time
from fractions import Fraction as Fr
t0=time.time()
def hk(K,b,M=60):            # periodised heat kernel coefficients c_n, n=2j+1=1..K-1
    n=np.arange(1,K); m=np.arange(-M,M+1)[:,None]; x=n+2*K*m
    return (x*np.exp(-x**2/(2*b))).sum(0)
def Smat(K):
    n=np.arange(1,K); return np.sqrt(2/K)*np.sin(np.pi*np.outer(n,n)/K)
print("== A: S-transform of c(b) is proportional to c(K^2/(pi^2 b)); self-dual at b=K/pi")
for K in (3,4,5,7,12,33):
    S=Smat(K); e=0
    for b in (0.3*K/np.pi,K/np.pi,2.1*K/np.pi):
        a=S@hk(K,b); d=hk(K,K*K/(np.pi**2*b)); e=max(e,np.abs(a/a[0]-d/d[0]).max())
    c=hk(K,K/np.pi); print(K,"max rel err %.1e"%e," u=c_2/(d_2 c_1) at self-dual %.6f"%(c[1]/c[0]/(2*np.cos(np.pi/K)) if K>2 else 0))
# ---------------------------------------------------------------- B
print("== B: K=3 (labels 0,1/2; closed sheets, phase i^(self-intersection)) on tori, exact")
def torus(L):
    sites=list(itertools.product(*[range(l) for l in L])); mv=lambda x,m:tuple((x[i]+(i==m))%L[i] for i in range(4))
    li={(x,m):i for i,(x,m) in enumerate((x,m) for x in sites for m in range(4))}
    pl=[(x,m,n) for x in sites for m in range(4) for n in range(m+1,4)]
    D=np.zeros((len(li),len(pl)),int)
    for q,(x,m,n) in enumerate(pl):
        for l in ((x,m),(mv(x,m),n),(mv(x,n),m),(x,n)): D[li[l],q]^=1
    return pl,D
def kernel(D):
    D=D.copy()%2; r=0; piv=[]
    for c in range(D.shape[1]):
        p=[i for i in range(r,D.shape[0]) if D[i,c]]
        if not p: continue
        D[[r,p[0]]]=D[[p[0],r]]
        for i in range(D.shape[0]):
            if i!=r and D[i,c]: D[i]^=D[r]
        piv.append(c); r+=1
    free=[c for c in range(D.shape[1]) if c not in piv]; out=[]
    for f in free:
        v=np.zeros(D.shape[1],int); v[f]=1
        for i,c in enumerate(piv): v[c]=D[i,f]
        out.append(v)
    return np.array(out)
planes=[(m,n) for m in range(4) for n in range(m+1,4)]
def Zall(L,ts):
    pl,D=torus(L); ker=kernel(D); d=len(ker)
    # winding numbers: h_(mn) = sum of n_p over plaquettes in plane mn at fixed transverse position 0 crossing... use dual cocycle:
    # twist cocycle for plane (m,n): plaquettes (m,n) with x_m=x_n=0 (all transverse positions)
    T=np.array([[1 if (q[1],q[2])==pq and q[0][pq[0]]==0 and q[0][pq[1]]==0 else 0 for q in pl] for pq in planes])
    bits=((np.arange(2**d)[:,None]>>np.arange(d))&1); n=bits@ker%2
    w=n.sum(1); h=n@T.T%2      # h_mn = winding of the sheet over the torus (m,n)
    pf=(h[:,0]*h[:,5]+h[:,1]*h[:,4]+h[:,2]*h[:,3])%2
    res={}
    for B in itertools.product((0,1),repeat=6):
        s=(-1)**((h@np.array(B)+pf)%2); s0=(-1)**((h@np.array(B))%2)
        res[B]=[((s*t**w).sum(),(s0*t**w).sum()) for t in ts]
    return len(pl),d,res
for L in ((1,1,1,1),(1,1,1,2),(1,1,2,2),(1,1,1,3)):
    t=0.3; th=(1-t)/(1+t); ts=[t,th,math.sqrt(2)-1,1.0]
    P,d,res=Zall(L,ts); bad=0; mx=0; mxs=[]
    for B,v in res.items():
        pf=(B[0]*B[5]+B[1]*B[4]+B[2]*B[3])%2
        # B in the twist (12)(34) basis pairs with the sheet class; duality Z(B;t)= const (-1)^Pf(B) Z(B;th)
        r=v[0][0]/v[1][0]/((1+t)/math.sqrt(2))**P if abs(v[1][0])>1e-12 else None
        if r is not None: bad=max(bad,abs(r-(-1)**pf))
        if pf: mx=max(mx,abs(v[2][0])/res[(0,)*6][2][0])
    Z0=res[(0,)*6]
    print(L,"plaq",P,"dim",d,"duality err %.1e"%bad,"max|Z(B)|/Z, Pf odd, self-dual: %.1e"%mx," Z(t=1)/2^(P/2)=%.4f"%(Z0[3][0]/2**(P/2)),
          " plain Z_2: Z(1)/2^d*... =%g"%(Z0[3][1]/2**(P/2)))
# ---------------------------------------------------------------- C
print("== C: S2xS2 : Z = sum c_a c_b S_ab/S_11 ; Wilson-type heat kernel. ratio to K=infinity against |1+i pi b/K|^-3")
for K in (41,401):
    for x in (0.1,0.5,1.0,2.0):
        b=x*K/np.pi; c=hk(K,b); S=Smat(K); n=np.arange(1,K); 
        q=c@S@c/S[0,0]*1.0; m=np.arange(1,40*int(np.sqrt(b))+50); g=(m**2*np.exp(-m**2/(2*b))).sum()**2
        print("K=%d pi b/K=%.1f ratio %.5f  formula %.5f"%(K,x,q/g*(K/np.pi*np.sin(np.pi/K)),(1+x*x)**-1.5))
print("  twisted (both sheets) at self-dual, relative to untwisted:  S2xS2 , T2xS2 , genus2 x S2")
for K in (4,5,6,7,8,9):
    c=hk(K,K/np.pi); S=Smat(K); n=np.arange(1,K); z=(-1.0)**(n-1); d=S[0]/S[0,0]; o=[]
    for g in (0,1,2):
        f=lambda u,v:(u*(S@v)/(d*S[0])**g).sum()
        o.append(f(z*c,z*c)/f(c,c))
    print("  K=%d k=%d"%(K,K-2)," ".join("%+.2e"%v for v in o))
# ---------------------------------------------------------------- D
print("== D: plaquette operator in the spin-network basis")
from functools import lru_cache
f=math.factorial
@lru_cache(None)
def sixj(a,b,c,d,e,g):       # doubled spins; returns (sign, square as Fraction)
    tri=[(a,b,c),(a,e,g),(d,b,g),(d,e,c)]
    for x,y,z in tri:
        if (x+y+z)%2 or z>x+y or z<abs(x-y): return (0,Fr(0))
    D=Fr(1)
    for x,y,z in tri: D*=Fr(f((x+y-z)//2)*f((x-y+z)//2)*f((-x+y+z)//2),f((x+y+z)//2+1))
    s=Fr(0); lo=max((a+b+c)//2,(a+e+g)//2,(d+b+g)//2,(d+e+c)//2); hi=min((a+b+d+e)//2,(b+c+e+g)//2,(a+c+d+g)//2)
    for t in range(lo,hi+1):
        den=1
        for x in (t-(a+b+c)//2,t-(a+e+g)//2,t-(d+b+g)//2,t-(d+e+c)//2,(a+b+d+e)//2-t,(b+c+e+g)//2-t,(a+c+d+g)//2-t): den*=f(x)
        s+=Fr((-1)**t*f(t+1),den)
    return ((s>0)-(s<0),s*s*D)
def elem(J,Jp,A,r=1):        # <J'|chi_{r/2}|J>, corners i between j_i and j_{i+1} with external leg A_i ; returns sign, square
    sg,sq=1,Fr(1); N=len(J)
    for i in range(N):
        i1=(i+1)%N; s,q=sixj(A[i],J[i],J[i1],r,Jp[i1],Jp[i])
        if s==0: return 0,Fr(0)
        sg*=s*(-1)**((A[i]+J[i]+Jp[i1]+r)//2); sq*=q*(J[i]+1)*(Jp[i]+1)
    return sg,sq
def states(A,jmax):
    N=len(A); out=[]
    for J in itertools.product(range(jmax+1),repeat=N):
        if all((A[i]+J[i]+J[(i+1)%N])%2==0 and abs(J[i]-J[(i+1)%N])<=A[i]<=J[i]+J[(i+1)%N] for i in range(N)): out.append(J)
    return out
def mat(A,jmax,r=1):
    st=states(A,jmax); M=np.zeros((len(st),)*2)
    for i,J in enumerate(st):
        for k,Jp in enumerate(st):
            if all(abs(x-y)<=r and (x-y-r)%2==0 for x,y in zip(J,Jp)):
                s,q=elem(J,Jp,A,r); M[k,i]=s*math.sqrt(q)
    return st,M
# check of the formula: symmetric, norm <=2, and chi_1 = chi_{1/2}^2 - 1 on low states
A=(2,2,2,2); st,M=mat(A,8); st,M1=mat(A,8,2); low=[i for i,J in enumerate(st) if max(J)<=6]
print("formula check A=1,1,1,1: asym %.1e  norm %.4f  |chi_1-(chi^2-1)| on low states %.1e"%(np.abs(M-M.T).max(),np.linalg.norm(M,2),np.abs((M@M-np.eye(len(st))-M1)[np.ix_(low,low)]).max()))
def balance(A,jmax):         # is there a sign choice making all entries >=0 ? BFS two-colouring
    st,M=mat(A,jmax); n=len(st); col={}; 
    par={}
    for r in range(n):
        if r in col: continue
        col[r]=1; q=[r]; par[r]=None
        while q:
            i=q.pop(0)
            for k in np.nonzero(M[:,i])[0]:
                s=int(np.sign(M[k,i]))
                if k not in col: col[k]=col[i]*s; par[k]=i; q.append(k)
                elif col[k]!=col[i]*s:
                    def path(x):
                        o=[x]
                        while par[o[-1]] is not None: o.append(par[o[-1]])
                        return o
                    return False,[st[x] for x in path(i)[::-1]],[st[x] for x in path(k)[::-1]]
    return True,None,None
for N in (2,3,4):
    seen={}
    for A in itertools.product(range(0,4),repeat=N):
        if sum(A)%2 or A!=max(A[i:]+A[:i] for i in range(N)): continue
        if not states(A,3): continue
        seen[A]=balance(A,5)[0]
    bad=[A for A in seen if not seen[A]]
    print("corners",N,"external legs (doubled spins) tested",len(seen),"no sign choice for",len(bad),"smallest",sorted(bad,key=lambda a:(sum(a),a))[:4])
# explicit loop of four moves
def loop(A,Js):
    s=1; p=1.0
    for x,y in zip(Js,Js[1:]+Js[:1]): a,q=elem(x,y,A); s*=a; p*=math.sqrt(q)
    return s,p
best=None
for A in itertools.product((1,2,3),repeat=4):
    if sum(A)%2: continue
    for J in states(A,4):
        ms=[(1,-1,1,-1),(1,1,-1,-1),(-1,1,1,1),(-1,-1,-1,1)]
        Js=[J]; 
        for m in ms[:3]: Js.append(tuple(a+b for a,b in zip(Js[-1],m)))
        if any(min(x)<0 for x in Js): continue
        s,p=loop(A,Js)
        if s<0 and (best is None or sum(A)+sum(J)<best[0]): best=(sum(A)+sum(J),A,Js,p)
print("negative 4-loop:",best)
# ---------------------------------------------------------------- E
print("== E: binary icosahedral group 2I")
phi=(1+5**.5)/2; G=set()
def rd(v): return tuple(round(x,9)+0.0 for x in v)
for i in range(4):
    for s in (1,-1): v=[0]*4; v[i]=s; G.add(rd(v))
for s in itertools.product((.5,-.5),repeat=4): G.add(rd(s))
ev=[p for p in itertools.permutations(range(4)) if sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2==0]
for s in itertools.product((1,-1),repeat=3):
    base=(s[0]*phi/2,s[1]*.5,s[2]/(2*phi),0)
    for p in ev: G.add(rd([base[p[i]] for i in range(4)]))
G=np.array(sorted(G)); 
def mul(a,b):
    a0,a1,a2,a3=[a[...,i] for i in range(4)]; b0,b1,b2,b3=[b[...,i] for i in range(4)]
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0],-1)
th=np.arccos(np.clip(G[:,0],-1,1)); chi=lambda n:np.where(np.sin(th)>1e-9,np.sin(n*th)/np.where(np.sin(th)>1e-9,np.sin(th),1),n*np.sign(np.cos(th))**(n-1))
print("order",len(G)," spins j<=8 with an invariant vector:",[ (n-1)/2 for n in range(2,18) if round(chi(n).mean())>0]," |chi_j|^2 mean=1 for j up to",max((n-1)/2 for n in range(1,14) if all(abs((chi(m)**2).mean()-1)<1e-6 for m in range(1,n+1))))
ab=mul(G[:,None,:],G[None,:,:]); com=np.abs(ab-ab.transpose(1,0,2)).max(-1)<1e-6
tr=sum(int((com[i]&com[k]&com[i][k]).sum()) for i in range(len(G)) for k in range(len(G)) if com[i,k])
# orbits of G on commuting triples = (1/|G|) sum_g #triples in centraliser = #commuting 4-tuples/|G|
q4=sum(int((com[np.ix_(I,I)][k]&com[np.ix_(I,I)][l]).sum()) for i in range(len(G)) for I in [np.nonzero(com[i])[0]] for k in range(len(I)) for l in range(len(I)) if com[I[k],I[l]])
print("vacua on T^3 at b=infinity, group 2I: commuting 4-tuples/|G| =",q4/len(G)," so P ->",round(math.log(q4/len(G)),3))
# ---------------------------------------------------------------- F
R=14; r=np.arange(-R,R+1); n2=(r[:,None,None]**2+r[None,:,None]**2+r[None,None,:]**2).ravel(); a=np.sqrt(n2[n2>0])
print("== F: free photon box number, oscillators only: %.4f"%(-4*np.log1p(-np.exp(-np.pi*a)).sum()+2*np.log1p(-np.exp(-2*np.pi*a)).sum()))
print("time %.0f s"%(time.time()-t0))
# exact product of the loop in Proposition 3
A=(1,2,1,2); Js=[(0,1,1,2),(1,0,2,1),(2,1,1,0),(1,2,2,1)]; sg=1; sq=Fr(1)
for x,y in zip(Js,Js[1:]+Js[:1]): a,q=elem(x,y,A); sg*=a; sq*=q
print("Prop 3 loop: sign",sg,"square of product",sq,"= 1/216^2:",sq==Fr(1,216**2))
print("weights positive: min c_n over K<=40, b grid:",min((hk(K,x*K)/hk(K,x*K)[0]).min()>0 for K in range(3,41) for x in (0.05,0.2,1/np.pi,1,3)))
