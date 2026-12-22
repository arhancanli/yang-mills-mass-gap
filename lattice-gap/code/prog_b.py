# Program B. Exact rationals (fractions) only: power series in kappa of cleared-denominator functions; lattice data from local rules on Z^4.
import json, sys
from fractions import Fraction as Fr
from math import factorial as fac
K=100; HALF=Fr(5,2)
def bes(k): 
    a=[Fr(0)]*(K+1)
    for j in range((K-k)//2+1):
        if 2*j+k<=K: a[2*j+k]=Fr(1,2**(2*j+k)*fac(j)*fac(j+k))
    return a
def mul(a,b):
    r=[Fr(0)]*(K+1); B=[(j,v) for j,v in enumerate(b) if v]
    for i,u in enumerate(a):
        if u:
            for j,v in B:
                if i+j>K: break
                r[i+j]+=u*v
    return r
def der(k,I): return [(x+y)/2 for x,y in zip(I[abs(k-1)],I[k+1])]
def series(C):  # C is the claimed bound on Q; F>=0 iff Q<=C
    I=[bes(k) for k in range(K//2+4)]; I1=I[1]; d1=der(1,I); I1s=mul(I1,I1)
    Fx=[Fr(0)]*(K+1)
    for i in range(K-1): Fx[i+2]=12*C*I1s[i]
    Fz=[16*C*C*0+4*C*v for v in mul(I1s,I1s)]
    for n in range(1,K//2+1):
        s=mul(I[n+1],I[n+1]); c=4*(n+2)*(n+1)**2
        Fx=[u-c*v for u,v in zip(Fx,s)]
        w=[u-v for u,v in zip(mul(I1,der(n+1,I)),mul(I[n+1],d1))]; w2=mul(w,w); c=Fr(4*(n+1)**2,n)
        Fz=[u-c*v for u,v in zip(Fz,w2)]
    return Fz,Fx
def majorant():  # bound at kappa=5 of the series with all signs positive: |coef_k| <= G/5^k
    E=Fr(519); U=lambda k: HALF**k/fac(k)*E          # e^{25/4}<519
    d=lambda k:(U(abs(k-1))+U(k+1))/2
    tz=lambda n: Fr(4*(n+1)**2,n)*(U(1)*d(n+1)+U(n+1)*d(1))**2
    tx=lambda n: 4*(n+2)*(n+1)**2*U(n+1)**2
    return U(1)**4+sum(tz(n) for n in range(1,60))+2*tz(60), 3*25*U(1)**2+sum(tx(n) for n in range(1,60))+2*tx(60)
def positive(F,G):
    p=next(i for i,v in enumerate(F) if v); assert all(F[i]==0 for i in range(1,K,2))
    if p%2 or F[p]<=0: return False,{'order':p,'lead':str(F[p])}
    P=[F[i] for i in range(p,K+1,2)]; T=G/Fr(5)**p*Fr(2)**(p-K); neg=sum(v<0 for v in P)
    st=[(Fr(0),HALF**2,0)]; m=None; cells=0
    while st:
        a,b,dp=st.pop(); cells+=1; lo=-T; pa=pb=Fr(1)
        for v in P:
            lo+= v*pa if v>0 else v*pb; pa*=a; pb*=b
            if v and pb.denominator.bit_length()>4000: pass
        if lo<=0:
            if dp>14: return False,{'order':p,'at':str(float(a))}
            st+=[(a,(a+b)/2,dp+1),((a+b)/2,b,dp+1)]
        else: m=lo if m is None else min(m,lo)
    return True,{'order_kappa':p,'lead':str(F[p]),'negative_coefs':neg,'cells':cells,'min_lower_bound':float(m),'tail':float(T)}
def quarter(const):
    C=(2*const)**2; Fz,Fx=series(C); Gz,Gx=majorant(); a=positive(Fz,Gz); b=positive(Fx,Gx); return a[0] and b[0],{'z':a[1],'x':b[1]}
F0=(0,0,2,3,3,1,2,1,1,2,1,3,3,2,0,0)
def forest(F):   # local rule: x mod 2 only
    s=lambda b:F[b]; one=True; part=set(); straight=all(F[b^(1<<F[b])]==F[b] for b in range(16))
    for b in range(16):
        for m in range(4):
            for k in range(m):
                one&=((s(b)==m)+(s(b^(1<<m))==k)+(s(b^(1<<k))==m)+(s(b)==k))==1
    for b in range(16):
        for m in range(4):
            if s(b)==m: continue
            cnt=0
            for k in range(4):
                if k==m: continue
                for up in (0,1):   # plaquette on side +k or -k of link (x,m): three other links
                    o=b if up else b^(1<<k)
                    q=[(b^(1<<k),m),(o,k),(o^(1<<m),k)]; cnt+=sum(s(x)!=d for x,d in q)
            part.add(cnt)
    return one,straight,sorted(part)
def stargraph(): # directions +-1..+-4; plaquette at v spanned by s,t with |s|!=|t|; far corner v+s+t; its two links seen from there: -t (to v+s), -s (to v+t)
    D=[s*(m+1) for m in range(4) for s in (1,-1)]; adj={s:[t for t in D if abs(t)!=abs(s)] for s in D}
    vec=lambda s:tuple((1 if s>0 else -1) if i==abs(s)-1 else 0 for i in range(4)); add=lambda u,v:tuple(a+b for a,b in zip(u,v))
    O=(0,0,0,0); six=True
    for r in D:                    # link i=(0,r) in star 0; for each t adjacent, star v=r+t, two-path uses directions -t,-r of v
        vs=[add(vec(r),vec(t)) for t in adj[r]]; six&=len(set(vs))==6 and all(sum(v)%2==0 and v!=O for v in vs)
        for t in adj[r]:
            v=add(vec(r),vec(t)); six&= add(v,vec(-t))==vec(r) and (-r) in adj[-t]
    return adj,six,sum(len(a) for a in adj.values())//2
def sval(adj,c,a=1,b=2):
    R=[d for d in adj if d!=a]; n=7
    M=[[Fr(int(i==j))-(c if j in adj[i] else 0) for j in R]+[Fr(int(i==b))] for i in R]
    for i in range(n):
        p=next(r for r in range(i,n) if M[r][i]!=0); M[i],M[p]=M[p],M[i]; q=M[i][i]; M[i]=[v/q for v in M[i]]
        for r in range(n):
            if r!=i and M[r][i]!=0: f=M[r][i]; M[r]=[u-f*v for u,v in zip(M[r],M[i])]
    x=[M[i][n] for i in range(n)]; assert min(x)>0; return sum(x)
def star_ok(adj,b): c=b/4; return 6*c<1 and 6*b<=HALF and 6*c*sval(adj,c)<1
if __name__=='__main__':
    res={}; ok,info=quarter(Fr(1,4)); res['quarter']=ok; res['quarter_info']=info
    one,strt,pt=forest(F0); res['forest']={'one_forest_link_per_plaquette':one,'straight_lines':strt,'active_partners':pt}
    adj,six,pairs=stargraph(); res['star']={'pairs':pairs,'each_link_enters_six_stars_once':six}
    lo,hi=3300,3700
    assert star_ok(adj,Fr(lo,10000)) and not star_ok(adj,Fr(hi,10000))
    while hi-lo>1:
        m=(lo+hi)//2
        if star_ok(adj,Fr(m,10000)): lo=m
        else: hi=m
    c=Fr(lo,40000); al=6*c*sval(adj,c); res['star_beta_W_1e-4']=lo; res['star_alpha_at_that']=str(al)+' = %.12f'%float(al)
    res['s(9/100)']=str(sval(adj,Fr(9,100))); res['single_3333']=3*Fr(3333,10000)<1
    bad=list(F0); bad[2]=1
    res['planted_rejected']={'const_0.249':not quarter(Fr(249,1000))[0],'single_0.34':not 3*Fr(34,100)<1,'star_0.362':not star_ok(adj,Fr(362,1000)),'forest_altered':not forest(bad)[0]}
    json.dump(res,open(sys.argv[1],'w'),indent=1); print(json.dumps(res))
