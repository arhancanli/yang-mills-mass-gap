# Program A. Order g^2 of log Z for SU(2) Wilson theory, beta = 4/g^2, on a torus with twist -1 in the (0,1) plane.
# Covariant gauge (parameter xi), U = exp(i g A.sigma/2), Haar term, ghosts. Position-space products of lattice momentum sums (FFT).
# log Z = (constants)*V + Gaussian + g^2 W + O(g^4).  Floating point, not a proof.
import numpy as np, itertools, sys, time
SH=np.array([[.5,0.],[.5,.5],[0.,.5]])            # momentum shifts of the three colours in directions 0,1 (units 2 pi / l)
def khat(n,s): k=2*np.pi*(np.arange(n)+s)/n; return k
def pad(g,sh):                                    # extend by one site on each side with the twisted sign
    for ax,n in enumerate(g.shape):
        idx=np.arange(-1,n+1); w=idx//n; g=np.take(g,idx%n,axis=ax)
        if ax<2 and sh[ax]:
            s=np.where(w%2==0,1.,-1.); g*=s.reshape([-1 if a==ax else 1 for a in range(g.ndim)])
    return g
def props(dims,xi=1.0):
    """returns ghost props g0[a] (padded) and gluon props D[a][mu][nu] (padded; None = zero)"""
    d=len(dims); g0=[];D=[]
    for a in range(3):
        sh=[SH[a][i] if i<2 else 0. for i in range(d)]
        ks=[khat(n,s) for n,s in zip(dims,sh)]
        w=0.
        for i in range(d): w=w+(4*np.sin(ks[i]/2)**2).reshape([-1 if j==i else 1 for j in range(d)])
        ph=1.
        for i in range(d): ph=ph*np.exp(1j*np.pi*2*sh[i]*np.arange(dims[i])/dims[i]).reshape([-1 if j==i else 1 for j in range(d)])
        inv=lambda f: pad((np.fft.ifftn(f)*ph).real.copy(),sh)
        G=inv(1/w); g0.append(G); row=[[None]*d for _ in range(d)]
        for m in range(d):
            row[m][m]=G
        if xi!=1.0:
            dm=[(np.exp(1j*ks[i])-1).reshape([-1 if j==i else 1 for j in range(d)]) for i in range(d)]
            for m in range(d):
                for n in range(d):
                    row[m][n]=inv(((m==n)-(1-xi)*dm[m]*np.conj(dm[n])/w)/w)
        D.append(row)
    return g0,D
def view(g,off): return g[tuple(slice(1+o,g.shape[i]-1+o) for i,o in enumerate(off))]
def at(g,off): return g[tuple(1+o for o in off)]          # value at small lattice vector off (|off_i|<=1), base point = origin
def tsum(x,y,z): return float(np.einsum(x,list(range(x.ndim)),y,list(range(x.ndim)),z,list(range(x.ndim)),[]))
def links(d,m,n):
    o=np.zeros(d,int); em=o.copy(); em[m]=1; en=o.copy(); en[n]=1
    return [(m,o,1),(n,em,1),(m,en,-1),(n,o,-1)]          # x1=A_m(x), x2=A_n(x+m), x3=-A_m(x+n), x4=-A_n(x)
def monos(d,m,n):                                          # S3 = (g/2) sum_{i<j<k} det(x_i,x_j,x_k)
    L=links(d,m,n); out=[]
    for tr in itertools.combinations(range(4),3):
        for p in itertools.permutations(range(3)):
            sg=np.linalg.det(np.eye(3)[list(p)]); t=[L[tr[p.index(a)]] for a in range(3)]   # colour a sits on factor p^-1(a)
            out.append((0.5*sg*t[0][2]*t[1][2]*t[2][2],[(x[0],x[1]) for x in t]))
    return out
def planes(d,sym):
    if sym: return [((0,1),1.),((0,2),4.),((2,3),1.)]
    return [(p,1.) for p in itertools.combinations(range(d),2)]
def sunset(D,d,sym=False):                                 # (1/2)<S3 S3> per site
    tot=0.; diag=all(D[a][m][n] is None for a in range(3) for m in range(d) for n in range(d) if m!=n)
    P=planes(d,sym and diag); allp=[p for p,_ in planes(d,False)]
    for p,w in P:
        for q in ([p] if diag else allp):
            acc={}
            for c,t in monos(d,*p):
                for c2,t2 in monos(d,*q):
                    if any(D[a][t[a][0]][t2[a][0]] is None for a in range(3)): continue
                    key=tuple((t[a][0],t2[a][0],tuple(t[a][1]-t2[a][1])) for a in range(3)); acc[key]=acc.get(key,0.)+c*c2
            for key,c in acc.items():
                if c: tot+=w*0.5*c*tsum(*[view(D[a][key[a][0]][key[a][1]],key[a][2]) for a in range(3)])
    return tot
def quart_from_C(C):                                       # 4 * (quartic part of (1/2) tr e^{x1}e^{x2}e^{x3}e^{x4}), Wick; C[a,i,j]
    from math import factorial
    S=C.sum(0); X=2*np.einsum('aij,akl->ijkl',C,C)-np.einsum('ij,kl->ijkl',S,S); tot=0.
    for I in itertools.combinations_with_replacement(range(4),4):
        f=1.
        for i in range(4): f/=factorial(I.count(i))
        i,j,k,l=I; tot+=f*(S[i,j]*S[k,l]+X[i,k,j,l]+S[i,l]*S[j,k])
    return tot/4
def quartic(D,d,sym=False):
    tot=0.
    for (m,n),w in planes(d,sym):
        L=links(d,m,n); C=np.zeros((3,4,4))
        for a in range(3):
            for i in range(4):
                for j in range(4):
                    g=D[a][L[i][0]][L[j][0]]
                    if g is not None: C[a,i,j]=L[i][2]*L[j][2]*at(g,L[i][1]-L[j][1])
        tot+=w*quart_from_C(C)
    return tot
def ghost_measure(g0,D,d,sym=False):
    dirs=[(0,2.),(2,2.)] if sym else [(m,1.) for m in range(d)]
    e=np.eye(d,dtype=int); z=np.zeros(d,int); meas=sea=loop=0.
    for m,w in dirs:
        g=[at(D[b][m][m],z) for b in range(3)]
        meas+=-w*sum(g)/12
        for a in range(3): sea+=-w/12*(sum(g)-g[a])*2*(at(g0[a],z)-at(g0[a],e[m]))
        for n in range(d):
            if all(D[b][m][n] is None for b in range(3)): continue
            for a,b,c in itertools.permutations(range(3)):
                H1=view(g0[c],-e[n])-view(g0[c],z)+view(g0[c],e[m]-e[n])-view(g0[c],e[m])       # H_n(z)+H_n(z+m)
                H2=view(g0[a],e[m])-view(g0[a],z)+view(g0[a],e[m]-e[n])-view(g0[a],-e[n])       # H_m(-z)+H_m(-z+n), G even
                loop+=w/8*tsum(view(D[b][m][n],z),H1,H2)
    return meas,sea,loop
def W(dims,xi=1.0,sym=False,parts=False,plant=None):
    d=len(dims); V=int(np.prod(dims)); g0,D=props(dims,xi)
    s=sunset(D,d,sym); q=quartic(D,d,sym); me,se,lo=ghost_measure(g0,D,d,sym)
    if plant=='nohaar': me=0.
    if plant=='ghostsign': lo=-lo
    if plant=='halfsunset': s=s/2
    r=np.array([s,q,me,se,lo])*V
    return (r.sum(),r) if parts else r.sum()
def c(l,K,**k):
    L=K*l; V=l*l*L*L; return 4*W((l,l,L,L),sym=True,**k)-W((l,l,2*L,2*L),sym=True,**k)
if __name__=="__main__":
    print("2D twisted torus: exact g^2 coefficient V/32")
    for dm in ((1,1),(1,2),(2,3),(3,3),(4,5)):
        V=np.prod(dm); print("  ",dm,[f"xi={xi}: {W(dm,xi):+.13f}" for xi in (1.,.3,2.5)],f"exact {V/32:.13f}")
    for pl in ('nohaar','ghostsign','halfsunset'): print("   planted error",pl,f"(3,3): {W((3,3),plant=pl):+.10f} vs {9/32:.10f} -> caught {abs(W((3,3),plant=pl)-9/32)>1e-6}")
    for dm in ((1,1,1),(1,1,1,1),(2,2,2,2),(1,1,3,2),(2,2,3,4),(3,3,2,2)):
        print("  ",dm,"gauge parameter:",[f"xi={xi}: {W(dm,xi):+.12f}" for xi in (1.,0.,.3,2.5)])
    print("   parts (3,3,4,4)",W((3,3,4,4),parts=True),W((3,3,4,4),sym=True))
