# Program A. Ball arithmetic (python-flint arb) + Taylor cells in y=kappa^2/4. Lattice data read off a 4^4 torus.
import itertools, json, sys
from flint import arb, arb_mat, fmpq, fmpq_series, ctx
ctx.prec = 160
from math import comb, factorial
YMAX = fmpq(25,16)            # kappa <= 5/2
N = 24                        # degrees n<=N kept, rest bounded by tail()
def smul(a,b):
    J=min(len(a),len(b)); return [sum((a[i]*b[j-i] for i in range(j+1)), a[0]*0) for j in range(J)]
def sdiv(a,b):
    J=min(len(a),len(b)); q=[]
    for j in range(J): q.append((a[j]-sum((q[i]*b[j-i] for i in range(j)), a[0]*0))/b[0])
    return q
def itil(k,Y,J):              # Taylor coefficients at Y of sum_j y^j/(j!(j+k)!), |Y|<=2
    out=[]
    for j in range(J):
        s=arb(0); p=arb(1); M=40
        for m in range(M+1):
            s+=p*comb(m+j,j)/arb(factorial(m+j)*factorial(m+j+k)); p*=Y
        t=2*arb(2)**(M+1)*comb(M+1+j,j)/arb(factorial(M+1+j)*factorial(M+1+j+k))
        out.append(s+t*arb(0,1))
    return out
def Qseries(Y,J):  # truncated series (n<=N) of Q_z, Q_x at Y
    I1=itil(1,Y,J+1); Qz=[arb(0)]*J; Qx=[arb(0)]*J; yp=[arb(1)]+[arb(0)]*(J-1); ys=([Y,arb(1)]+[arb(0)]*J)[:J]
    for n in range(1,N+1):
        E=sdiv(itil(n+1,Y,J+1),I1); dE=[E[j+1]*(j+1) for j in range(J)]; E=E[:J]
        br=[E[j]*n/2+t for j,t in enumerate(smul(ys,dE))]
        a=smul(yp,smul(br,br)); b=smul(yp,smul(E,E))
        Qz=[u+v*(n+1)**2/n for u,v in zip(Qz,a)]
        Qx=[u+v*(n+2)*(n+1)**2/12 for u,v in zip(Qx,b)]
        yp=smul(yp,ys)
    return Qz,Qx
def tail(y):                  # n>N, both sums, y<=25/16: terms <= 4 n^3 y^(n-1) e^{4y}/((n+1)!)^2, ratio<1/2
    n=N+1; return 2*4*arb(n)**3*arb(y)**(n-1)*(4*arb(y)).exp()/arb(factorial(n+1))**2
def ball(lo,hi): lo=arb(lo);hi=arb(hi); return (lo+hi)/2+(hi-lo)/2*arb(0,1)
def zero_order():             # exact rational series at y=0: order p of vanishing of 1/4-Q
    ctx.cap=6
    def it(k): return fmpq_series([fmpq(1,factorial(j)*factorial(j+k)) for j in range(6)])
    Y=fmpq_series([0,1]); I1=it(1); qz=fmpq_series([0]); qx=fmpq_series([0]); yp=fmpq_series([1])
    for n in range(1,7):
        E=it(n+1)/I1; c=[E[j] for j in range(6)]; dE=fmpq_series([(j+1)*c[j+1] for j in range(5)])
        br=E*fmpq(n,2)+Y*dE; qz+=yp*br*br*fmpq((n+1)**2,n); qx+=yp*E*E*fmpq((n+2)*(n+1)**2,12); yp*=Y
    r=[]
    for q in (qz,qx):
        c=[fmpq(1,4)-q[0]]+[-q[j] for j in range(1,5)]
        p=next(j for j in range(5) if c[j]!=0); r.append((p,str(c[p])))
    return r
def quarter(const=fmpq(1,4)):  # certify Q_z,Q_x <= (2*const)^2 on 0<=y<=25/16
    C=(2*const)**2; zo=zero_order(); d=fmpq(1,32); minmargin=None
    if C<fmpq(1,4): return False,{'reason':'fails at kappa=0 where Q=1/4 exactly'}
    for w in (0,1):
        p=zo[w][0]; J=p+4; c0=Qseries(arb(0),J)[w]; cb=Qseries(ball(0,d),J+1)[w][J]; yb=ball(0,d)
        co=c0[p]+yb*(c0[p+1]+yb*(c0[p+2]+yb*(c0[p+3]+yb*cb)))   # Taylor at 0, Lagrange remainder over the cell
        if not (-co-tail(d)/arb(d)**p>0): return False,{'reason':'near zero cell %d'%w,'coef':str(co)}
    stack=[(d+(YMAX-d)*i/60,d+(YMAX-d)*(i+1)/60,0) for i in range(60)]; cells=0
    while stack:
        lo,hi,dep=stack.pop(); cells+=1; m=(lo+hi)/2; r=arb((hi-lo)/2)*arb(0,1)
        A=Qseries(arb(m),3); B=Qseries(ball(lo,hi),4); ok=True
        for w in (0,1):
            q=A[w][0]+A[w][1]*r+A[w][2]*(r*r)+B[w][3]*(r*r*r)   # products: arb**3 returns nan on balls containing 0
            q=q+tail(hi); g=arb(C)-q
            if not g>0: ok=False
            else:
                l=float(g.lower()); minmargin=l if minmargin is None else min(minmargin,l)
        if not ok:
            if dep>8: return False,{'reason':'cell','lo':str(lo),'hi':str(hi)}
            stack+=[(lo,m,dep+1),(m,hi,dep+1)]
    return True,{'zero_order_z_x':zo,'cells':cells,'min_margin_y>=1/32':minmargin}
FOREST=[0,0,2,3,3,1,2,1,1,2,1,3,3,2,0,0]
def lattice(Lt,F):
    V=list(itertools.product(range(Lt),repeat=4)); st=lambda x,m,s=1: tuple((x[i]+(s if i==m else 0))%Lt for i in range(4))
    plaq=[[(x,m),(st(x,m),k),(st(x,k),m),(x,k)] for x in V for m in range(4) for k in range(m+1,4)]
    sg=lambda x:F[sum((x[i]%2)<<i for i in range(4))]
    straight=all(sg(st(x,sg(x)))==sg(x) for x in V)
    one=all(sum(l[1]==sg(l[0]) for l in p)==1 for p in plaq)
    part={}
    for p in plaq:
        act=[l for l in p if l[1]!=sg(l[0])]
        for l in act: part.setdefault(l,set()).update(set(act)-{l})
    deg={len(s) for s in part.values()}
    return {'one_forest_link_per_plaquette':one,'straight_lines':straight,'active_partners':sorted(deg)},V,plaq,st
def star(V,plaq,st):
    ev=[x for x in V if sum(x)%2==0]; own={}
    for v in ev:
        for m in range(4): own[(v,m)]=(v,m,1); own[(st(v,m,-1),m)]=(v,m,-1)
    assert len(own)==4*len(V)
    adj={}; enter={}
    for p in plaq:
        o=[own[l] for l in p]; c=sorted({a[0] for a in o}); assert len(c)==2
        g={v:[a for a in o if a[0]==v] for v in c}; assert all(len(t)==2 for t in g.values())
        for v in c:
            a,b=[t[1:] for t in g[v]]; adj.setdefault(v,set()).add(frozenset((a,b)))
            for l,a_ in zip(p,o):
                if a_[0]!=v: enter.setdefault(l,[]).append((v,frozenset((a,b))))
    A0=adj[ev[0]]; same=all(adj[v]==A0 for v in ev)
    six=all(len(e)==6 and len({t[0] for t in e})==6 for e in enter.values())
    return A0,{'same_star_graph':same,'pairs':len(A0),'each_link_enters_six_stars_once':six}
def sval(A0,c):               # s(c)=1^T (I-cA_7)^{-1} e_b, all adjacent (a,b) must agree
    D=[(m,s) for m in range(4) for s in (1,-1)]; vals=[]
    for ab in list(A0)[:6]:
        a,b=tuple(ab); R=[d for d in D if d!=a]
        M=arb_mat([[arb(int(i==j))-(arb(c) if frozenset((i,j)) in A0 else arb(0)) for j in R] for i in R])
        x=M.solve(arb_mat([[arb(int(i==b))] for i in R])); assert all(x[i,0]>0 for i in range(7))
        vals.append(sum((x[i,0] for i in range(7)),arb(0)))
    assert all(v.overlaps(vals[0]) for v in vals); return vals[0]
def single_ok(b): b=fmpq(b); return arb(12*b/4)<1 and 6*b<=fmpq(5,2)
def star_ok(A0,b): c=fmpq(b)/4; return bool(6*arb(c)*sval(A0,c)<1 and 24*c<=fmpq(5,2) and 6*c<1)
if __name__=='__main__':
    res={}; ok,info=quarter(); res['quarter']=ok; res['quarter_info']=info
    f,V,plaq,st=lattice(4,FOREST); res['forest']=f; A0,si=star(V,plaq,st); res['star']=si
    lo=max(k for k in range(3300,3700) if star_ok(A0,fmpq(k,10000))); res['star_beta_W_1e-4']=lo
    res['star_alpha_at_that']=(6*arb(fmpq(lo,40000))*sval(A0,fmpq(lo,40000))).str(15)
    res['s(9/100)']=sval(A0,fmpq(9,100)).str(12)
    res['single_3333']=bool(single_ok(fmpq(3333,10000)))
    bad=list(FOREST); bad[2]=1
    res['planted_rejected']={'const_0.249':not quarter(fmpq(249,1000))[0],'single_0.34':not single_ok(fmpq(34,100)),'star_0.362':not star_ok(A0,fmpq(362,1000)),
        'forest_altered':not lattice(4,bad)[0]['one_forest_link_per_plaquette']}
    json.dump(res,open(sys.argv[1],'w'),indent=1); print(json.dumps(res))
