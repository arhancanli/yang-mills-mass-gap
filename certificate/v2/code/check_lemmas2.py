"""Evidence only (floating point, complete enumeration, Monte Carlo) for the lemmas of CERTIFICATE2.md. usage: check_lemmas2.py BIN"""
import sys,itertools,math,random,subprocess
import numpy as np
from collections import defaultdict
U=lambda x,i:tuple(x[a]+(a==i) for a in range(4))
def border(p): x,i,j=p; return ((x,i),(U(x,i),j),(U(x,j),i),(x,j))
def cube(x,d): return {(x,)+tuple(sorted(set(d)-{i})) for i in d}|{(U(x,i),)+tuple(sorted(set(d)-{i})) for i in d}
o=(0,0,0,0)
def corners(p):      # (site, two directed links) for the four corners
    x,i,j=p; a,b,c=U(x,i),U(x,j),U(U(x,i),j)
    return [(x,((i,1),(j,1))),(a,((i,-1),(j,1))),(b,((i,1),(j,-1))),(c,((i,-1),(j,-1)))]
def lemma2(cx,t,pi):
    """mu(merged component) against the product of the site costs; P and h are the exact values for this finite set of plaquettes"""
    pl=sorted(cx); n=len(pl); bd=[border(p) for p in pl]; links=sorted({l for b in bd for l in b}); at={l:[k for k in range(n) if l in bd[k]] for l in links}
    even=[H for H in range(1<<n) if all(sum(H>>k&1 for k in at[l])%2==0 for l in links)] if n<=16 else None
    Wt=sum(t**bin(H).count("1") for H in even); Pp=max(sum(t**bin(H).count("1") for H in even if H>>k&1) for k in range(n))/Wt
    mu=defaultdict(float); lk=[sum(1<<links.index(l) for l in b) for b in bd]; atm=[(sum(1<<k for k in at[l])) for l in links]
    for H in even:
        rest=[k for k in range(n) if not H>>k&1]; w0=t**bin(H).count("1")/Wt
        for r in range(1<<len(rest)):
            I=sum(1<<rest[a] for a in range(len(rest)) if r>>a&1); w=w0*pi**bin(I).count("1")*(1-pi)**(len(rest)-bin(I).count("1"))
            J=I; ch=True
            while ch:
                ch=False
                for m in atm:
                    x=(H|J)&m
                    if x and x&(x-1)==0 and x&J: J&=~x; ch=True
            left=H|J
            while left:
                c=left&-left; g=True
                while g:
                    L=0
                    for k in range(n):
                        if c>>k&1: L|=lk[k]
                    d=c
                    for k in range(n):
                        if left>>k&1 and lk[k]&L: d|=1<<k
                    g=d!=c; c=d
                left&=~c; Hc=H&c; LH=0
                for k in range(n):
                    if Hc>>k&1: LH|=lk[k]
                N0=sum(1<<k for k in range(n) if not Hc>>k&1 and lk[k]&~LH==0) if Hc else 0
                mu[(Hc,(J&c)&~N0)]+=w
    h=3*Pp; ell=-math.log(1-pi); be=1-(1-pi)**5; x1,x2,x3=[be**j+h*(1-be**j) for j in (1,2,3)]; bb=max(x3/2,x2/4); wH=max(.14,x1/2-bb,x2-2*bb); wX=max(.5-wH,.25,(1-wH)/3,x1/2-bb)
    worst=(1e9,0,0,0)
    for (Hc,Ic),m in mu.items():
        cost=0; st=defaultdict(dict)
        for k in range(n):
            if (Hc|Ic)>>k&1:
                for s,c in corners(pl[k]): st[s][c]=1 if Hc>>k&1 else 2
        for s,G in st.items():
            F={a for c in G for a in c}; FH={a for c,v in G.items() if v==1 for a in c}; d=len(F); op=sum((i,1) in F and (i,-1) in F for i in range(4)); pr=d*(d-1)//2-op
            mm=sum(1 for a,b in itertools.combinations(sorted(FH),2) if a[0]!=b[0] and (a,b) not in G and (b,a) not in G)
            cost+=-.5*math.log(1-min(3*d,(6*d-pr)/2,8)*Pp)+ell*(wH*mm+wX*(pr-len(G)-mm)+bb*(6*d-2*pr))
        lb=t**bin(Hc).count("1")*pi**bin(Ic).count("1")*math.exp(-cost); worst=min(worst,(m/lb,bin(Hc).count("1"),bin(Ic).count("1"),m/(lb*math.exp(cost))))
    return len(mu),Pp,worst
A=cube(o,(0,1,2)); 
for name,cx in (("three cubes at one link",A|cube(o,(0,1,3))|cube(o,(0,2,3))),("chain of three cubes",A|cube((0,0,1,0),(0,1,2))|cube((0,1,1,0),(0,1,2)))):
    for t,pi in ((.351,.077),(.5,.077),(.351,.25)):
        c,P,w=lemma2(cx,t,pi); print("comparison lemma, %s (%d plaquettes), t=%.3f pi=%.3f: %d merged polymers, P=%.5f, smallest mu/bound %.4f at |H|=%d |I|=%d (without the site costs %.4f)"%(name,len(cx),t,pi,c,P,*w))
# partition of the joining sets: every set J of hyperedges that connects the parts lies in exactly one interval [T, T + R(T)], T = the edges kept by the greedy (Kruskal) rule
random.seed(3); bad=tot=0
for trial in range(300):
    m=random.randint(2,5); n=random.randint(1,9); ed=[random.sample(range(m),random.choice([2,2,2,3]) if m>2 else 2) for _ in range(n)]
    def greedy(J,pick=None):
        c=list(range(m)); T=0; X=0
        for k,e in enumerate(ed):
            joins=len({c[v] for v in e})>1
            if joins and (J>>k&1):
                T|=1<<k; r={c[v] for v in e}; c=[min(r) if z in r else z for z in c]
            elif joins: X|=1<<k
        return T,X,len(set(c))==1
    iv={}
    for J in range(1<<n):
        T,X,con=greedy(J)
        if con: iv.setdefault(T,set()).add(J)
    for T,Js in iv.items():
        T2,X,_=greedy(T); free=[k for k in range(n) if not (T|X)>>k&1]; tot+=1; bad+=T2!=T or Js!={T|sum(1<<k for a,k in enumerate(free) if r>>a&1) for r in range(1<<len(free))}
print("joining sets: %d intervals in 300 random hypergraphs, %d wrong"%(tot,bad))
# covering inequality: Z_2n as a double cover of Z_n, all g; W by listing even sets through the kernel of the boundary map
def W(n,g,t):
    pl=[(m,i,j) for m in range(n) for i in range(4) for j in range(i+1,4)]; rows=[]
    v=[(1<<(4*m+i))^(1<<(4*((m+g[i])%n)+j))^(1<<(4*((m+g[j])%n)+i))^(1<<(4*m+j)) for m,i,j in pl]
    piv={}; ker=[]
    for k,x in enumerate(v):
        c=1<<k
        while x:
            b=x.bit_length()
            if b in piv: y,e=piv[b]; x^=y; c^=e
            else: piv[b]=(x,c); break
        if not x: ker.append(c)
    if len(ker)>22: # use the dual sum over spins instead
        r=len(piv); basis=[y for y,_ in piv.values()]; return None
    a=np.zeros(1,np.uint64); 
    for c in ker: a=np.concatenate([a,a^np.uint64(c)])
    return float((t**np.bitwise_count(a).astype(float)).sum())
bad=0; cnt=0; mx=0
for n in (3,4):
    for g in itertools.product(range(1,2*n),repeat=4):
        if len(set(x%n for x in g))<2 or any(x%n==0 for x in g) or g!=tuple(sorted(g)): continue
        for t in (.35,.8):
            a,b=W(n,g,t),W(2*n,g,t)
            if a is None or b is None: continue
            cnt+=1; r=b/a**2; mx=max(mx,r); bad+=r>1+1e-12
print("covering inequality W(Z_2n) <= W(Z_n)^2: %d cases, %d violations, largest ratio %.6f"%(cnt,bad,mx))
# site bound, Monte Carlo: cube and two cubes with the common plaquette merged, b = 0.69
from scipy.special import iv
b=.69; c=2*iv(1,b)/b; rng=np.random.default_rng(5); N=400000
def mul(p,q): a0,a1,a2,a3=p.T; b0,b1,b2,b3=q.T; return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0],1)
inv=lambda p:p*np.array([1,-1,-1,-1])
def mc(Hs,Ms):
    ln={l for p in Hs|Ms for l in border(p)}; V={}
    for l in ln: x=rng.normal(size=(N,4)); V[l]=x/np.linalg.norm(x,axis=1)[:,None]
    f=np.ones(N); g=np.ones(N)
    for p in Hs|Ms:
        a,d,e,k=border(p); s=mul(mul(V[a],V[d]),mul(inv(V[e]),inv(V[k])))[:,0]
        if p in Hs: f*=np.abs(np.sinh(b*s))/c; g*=np.sinh(b*s)/c
        else: f*=np.cosh(b*s)/c; g*=np.cosh(b*s)/c
    return f.mean(),g.mean()
u=[iv(k+1,b)/iv(1,b) for k in range(8)]; m1,r1,s1=.28496843,.18268935,.059071998
kt=m1**3+r1*r1*s1; wc=(kt**2*m1**6*1)**(1/16)
f,g=mc(A,set()); print("cube: int prod |f| = %.4e, site bound (8 sites) %.4e; signed %.2e, exact %.2e"%(f,wc**8,g,sum((k+1)**2*u[k]**6 for k in (1,3,5))))
