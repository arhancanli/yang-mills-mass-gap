# Referee program 5 (from scratch): Z_2 gauge theory solved exactly by transfer matrix; every lemma of sections 4.3 to 4.7 in its
# Z_2 form (no label 2, L^2 = 1) against exact numbers. States = elements c of the cycle space of the slice, K = u^|c|, W_st = What(s+t).
import numpy as np, itertools
from numpy import sqrt
bad=[]
def ck(name,ok,msg=''):
    print(('ok   ' if ok else 'FAIL ')+name,msg); bad.append(name) if not ok else None
def wht(a):
    a=a.copy(); n=len(a); h=1
    while h<n:
        a=a.reshape(-1,2,h); a=np.stack([a[:,0]+a[:,1],a[:,0]-a[:,1]],1).reshape(-1); h*=2
    return a
class Slice:
    """periodic slice with the given sides; free coordinates of the cycle space, weights |c|, flux, plaquettes, straight strings"""
    def __init__(s,sides,u):
        s.sides=sides; s.u=u; D=len(sides); V=list(itertools.product(*map(range,sides))); vi={v:i for i,v in enumerate(V)}; sh=lambda v,m:tuple((v[i]+(i==m))%sides[i] for i in range(D))
        s.link={(v,m):i for i,(v,m) in enumerate((v,m) for v in V for m in range(D))}; nl=len(s.link); ends=[(vi[v],vi[sh(v,m)]) for v,m in s.link]
        par=list(range(len(V)))
        def f(x):
            while par[x]!=x: x=par[x]
            return x
        tree=[]; free=[]
        for i,(a,b) in enumerate(ends):
            a,b=f(a),f(b)
            if a!=b: par[a]=b; tree.append(i)
            else: free.append(i)
        adj={}
        for i in tree: a,b=ends[i]; adj.setdefault(a,[]).append((b,i)); adj.setdefault(b,[]).append((a,i))
        P={0:0}; st=[0]
        while st:
            x=st.pop()
            for y,i in adj[x]:
                if y not in P: P[y]=P[x]^(1<<i); st.append(y)
        s.k=k=len(free); s.free=free; basis=[(1<<i)^P[ends[i][0]]^P[ends[i][1]] for i in free]
        full=np.zeros(1,dtype=np.int64)
        for B in basis: full=np.concatenate([full,full^B])
        s.full=full; s.w=np.bitwise_count(full).astype(int)
        s.flux=np.zeros(len(full),int)
        for m in range(D):
            mask=sum(1<<i for (v,mm),i in s.link.items() if mm==m and v[m]==0); s.flux|=(np.bitwise_count(full&mask).astype(int)&1)<<m
        s.co=lambda ls: sum(1<<free.index(i) for i in ls if i in free)
        s.sh=sh; s.pl=[]
        for v in V:
            for n in range(D):
                for m in range(n): s.pl.append(s.co(s.pls(v,m,n)))
        y=np.arange(1<<k); W=np.ones(1<<k)
        for p in s.pl: W*=1+u*(1-2*(np.bitwise_count(y&p).astype(int)&1))
        s.Wd=W; s.Wh=wht(W)/(1<<k); s.W2h=wht(W*W)/(1<<k); s.K=u**s.w.astype(float)
        s.strings=[[s.co([s.link[(tuple(j if i==m else v[i] for i in range(D)),m)] for j in range(sides[m])]) for v in V if v[m]==0] for m in range(D)]
    def pls(s,v,m,n): L=s.link; return [L[(v,m)],L[(s.sh(v,m),n)],L[(s.sh(v,n),m)],L[(v,n)]]
    def tr2(s,e=None):
        K=s.K if e is None else s.K*(s.flux==e); return (K*wht(wht(K)*wht(s.Wh**2))/len(K)).sum()
    def ap(s,x,e): K=sqrt(s.K)*(s.flux==e); return K*wht(wht(K*x)*s.Wd)/len(K)
    def tr4(s,e,k=12):          # bracket for the trace of T^4: block power iteration, remainder from the trace of T^2
        rng=np.random.default_rng(1); Q=rng.normal(size=(k,len(s.K)))*s.K**.5*(s.flux==e)
        for _ in range(12): Q=np.linalg.qr(Q.T)[0].T; Q=np.array([s.ap(x,e) for x in Q])
        Q=np.linalg.qr(Q.T)[0].T; l=np.sort(np.linalg.eigvalsh(Q@np.array([s.ap(x,e) for x in Q]).T))[::-1]; r=max(0,s.tr2(e)-(l**2).sum()); return l[0],(l**4).sum(),(l**4).sum()+r*r
for u in (.12,.2,.3):
    print('--- Z_2, u =',u)
    # 4.4 in three dimensions: exact chain (2,2,2) -> (4,2,2) -> (4,4,2)
    A,B,C=Slice((2,2),u),Slice((4,2),u),Slice((4,4),u); sect=[A.tr2(e) for e in range(4)]; t4=[A.tr4(e,4)[1:] for e in range(4)]
    Z422=B.tr2(); Z442=C.tr2(); M=(sqrt(np.outer(B.K,B.K))*B.Wh[np.arange(512)[:,None]^np.arange(512)]); ck('Z(4,2,2) and Z(4,4,2) by two time directions',sum(x[0] for x in t4)-1e-12<=Z422<=sum(x[1] for x in t4)+1e-12 and abs(np.trace(np.linalg.matrix_power(M,4))-Z442)<1e-9,'%.8f %.8f'%(Z422,Z442))
    ck('sector doubling',all(t4[e][1]<=sect[e]**2+1e-12 for e in range(4)) and Z422<=sum(x*x for x in sect)+1e-12,'bound %.8f'%sum(x*x for x in sect))
    a,a1=4*u**4*B.Wh[0]**2,2*u**8; ex=[B.tr2(e) for e in range(4)]                                                  # flux 1 = direction of length 4, flux 2 = direction of length 2
    ck('straight strings below the exact sectors',a<=ex[2] and a1<=ex[1],'%.3e <= %.3e, %.3e <= %.3e'%(a,ex[2],a1,ex[1]))
    f=lambda a,a1: (Z422-a-a1)**2+a*a+a1*a1; ck('Z(4,4,2) <= (Z - sum a)^2 + sum a^2',Z442<=f(a,a1),'%.8f <= %.8f'%(Z442,f(a,a1)))
    ck('planted: 5 strings instead of 4 is detected',Z442>f(a*5/4,a1),'%.8f'%f(a*5/4,a1)) if u<.15 else None
    # 4.3 lower bound with the plaquettes
    for S in (A,B,C): ck('lambda >= Z(1 + n u^4 (mean)^2), mean plaquette >= u, slice %s'%(S.sides,),S.Wh[S.pl[0]]>=u*S.Wh[0] and sqrt(sum(S.tr4(0,4)[1:2]))**.5>=S.Wh[0]*(1+len(S.pl)*u**4*u*u))
    # four dimensions: slice 2^3
    S=Slice((2,2,2),u); Z=S.Wh[0]; W=S.Wh; K=S.K; n0=(S.flux==0); G=S.W2h[0]; idx=np.arange(len(K))
    cnt={(f,E):int(((S.flux==f)&(S.w==E)).sum()) for f in (0,1,3,7) for E in (2,4,6)}
    ck('counts',cnt[(0,4)]==24+18 and cnt[(0,6)]==96+32+96 and cnt[(1,2)]==4 and cnt[(1,4)]==16 and cnt[(3,4)]==8+8+8,str(cnt))
    p=S.pl[0]; s0=S.strings[0]; ss={}; V=[v for v in itertools.product((0,1),repeat=3) if v[0]==0]; d=lambda i,j: sum(abs(x-y) for x,y in zip(V[i],V[j]))
    adj=s0[0]^s0[[j for j in range(4) if d(0,j)==1][0]]; dia=s0[0]^s0[[j for j in range(4) if d(0,j)==2][0]]; T4=idx[(S.flux==1)&(S.w==4)]
    # t with a link of string 0 (same layer) or not
    in0=[bool(S.full[t]&S.full[s0[0]]) for t in T4]; ck('16 states: 8 in a common layer, 8 not',sum(in0)==8); Win=W[[t^s0[0] for t,i in zip(T4,in0) if i]]; Xc=W[[t^s0[0] for t,i in zip(T4,in0) if not i]]
    ck('all 8 overlaps equal',np.ptp(Win)<1e-12 and np.ptp(Xc)<1e-12); Win=Win[0]; Xc=Xc[0]; Wa,Wd,Wp=W[adj],W[dia],W[p]
    c2=(K*W**2*n0).sum()-Z*Z; e4=u**4*(24*Wp**2+12*Wa**2+6*Wd**2); six=np.unique(np.round(W[n0&(S.w==6)],12),return_counts=True)
    ck('|c|^2: E = 4 exact, E >= 8 <= u^8 (G - Z^2 - 24 (u Z)^2)',abs(e4-(K*W**2*n0*(S.w==4)).sum())<1e-13 and (K*W**2*n0*(S.w>=8)).sum()<=u**8*(G-Z*Z-24*(u*Z)**2),'E = 6 classes: %s'%dict(zip(six[0].round(6).tolist(),six[1].tolist())))
    v=sqrt(K)*W*n0; v[0]=0; Jv=S.ap(v,0); Jv[0]=0; cJc=v@Jv; j2=S.tr2(0)-Z*Z-2*c2; j=sqrt(j2); lam,t40,t41=S.tr4(0)
    x=Z+c2/Z+cJc/Z**2+c2*j2/(Z*Z*(Z-j)); ck('4.5: lambda <= formula',lam<=x,'%.10f <= %.10f (Z %.6f)'%(lam,x,Z)); ck('4.5: trace T^4 neutral <= lambda^4 + (|c|^2+|J|^2)^2',t41<=x**4+(c2+j2)**2,'%.8f <= %.8f'%(t41,x**4+(c2+j2)**2)); ck('lambda^2 >= Z^2 + |c|^2',lam**2>=Z*Z+c2)
    ck('planted: without the term |c|^2/Z detected',lam>Z+cJc/Z**2+c2*j2/(Z*Z*(Z-j)))
    HS=(K**2*n0).sum()*G-G; ck('|J|^2_HS <= sum K_s^2 int W^2 s^2',j2<=HS,'%.3e <= %.3e'%(j2,HS))
    t=[S.tr2(e) for e in (1,3,7)]; N1=(S.flux==1)
    b1=u**4*(4*Z*Z+8*Wa**2+4*Wd**2)+8*u*u*(u**4*(8*Win**2+8*Xc**2)+u**6*(G-Z*Z))+(K**2*N1*(S.w>=4)).sum()*G
    ck('one flux <= formula',4*u**4*Z*Z<=t[0]<=b1,'%.6e <= %.6e <= %.6e'%(4*u**4*Z*Z,t[0],b1)); ck('two and three fluxes',t[1]<=(K**2*(S.flux==3)).sum()*G and t[2]<=(K**2*(S.flux==7)).sum()*G,'%.2e %.2e'%tuple(t[1:]))
    ck('planted: 8 u^6 terms dropped and 2 strings detected',t[0]>u**4*(2*Z*Z+4*Wa**2+2*Wd**2)) 
    ck('exact block and E = 2 x E = 4 part below the trace',u**4*(4*Z*Z+8*Wa**2+4*Wd**2)+8*u**6*(8*Win**2+8*Xc**2)<=t[0])
    # 4.6: two layers of 2 x 2
    F=A; Vh,V2=F.Wh,F.W2h; ix=np.arange(32); Vm=Vh[ix[:,None]^ix]; KK=np.outer(F.K,F.K); g=V2[0]
    ck('Z(2^3) = sum K_i K_j V_ij^2',abs((KK*Vm**2).sum()-Z)<1e-12)
    st=[F.strings[0][0],F.strings[0][1]]; pp=F.pl[0]; tt=[c for c in ix if F.flux[c]==1 and F.w[c]==4]; VA=lambda A: Vh[ix[:,None]^ix^A]; Lt=Vh[st[0]^tt[0]]; a2=Vh[st[0]^st[1]]
    s4=(F.K**2*(F.w>=4)).sum(); s=4*u**4+s4; RA=lambda A: (KK*VA(A)**2).sum()-Vh[A]**2; bR=lambda m: 2*u**4*(g-m*m)+s*g
    ck('R_A for neutral A',all(RA(A)<=bR(Vh[A]) for A in (0,pp,st[0]^st[1],st[0]^tt[0]))); ck('R_L, R_t',RA(st[0])<=2*u*u*(Vh[0]**2+a2**2)+2*u**4*(g-Vh[0]**2-a2**2)+8*u**6*g+s4*g and RA(tt[0])<=4*u*u*Lt**2+2*u**4*(g-2*Lt**2)+8*u**6*g+s4*g,'exact %.4e'%RA(st[0]))
    ck('two-layer products',abs((KK*VA(st[0])*VA(0)).sum())<1e-15 and abs((KK*VA(st[0])*VA(st[1])).sum()-Wd)<1e-12 and abs((KK*VA(st[0])**2).sum()-Wa)<1e-12 and abs((KK*VA(st[0]^st[1])*Vm).sum()-Wa)<1e-12)
    # hexagons: Z_2 form of 4.6 (two-link functions: 8 paths, norm 1)
    Vp=Vh[pp]; path=lambda n: None; hexa=W[n0&(S.w==6)]; hb=u*u*(Vh[0]**2+Vp**2)+u**4*(g-Vh[0]**2-Vp**2)+u*u*((F.K).sum()-1)*g; hc=2*u*u*Vh[0]*Vp+u**4*(g-Vh[0]**2-Vp**2)+u*u*((F.K).sum()-1)*g
    val=dict(zip(six[1].tolist(),six[0].tolist())); ck('bent and corner hexagons',val.get(32,9)<=hc and sum(np.isclose(hexa,max(six[0])))==96 and max(six[0])<=hb,'corner %.5f <= %.5f, bent %.5f <= %.5f'%(val.get(32,9),hc,max(six[0]),hb))
    ck('vacuum term alone below the exact value',val.get(32,9)>=2*u*u*Vh[0]*Vp and max(six[0])>=u*u*(Vh[0]**2+Vp**2))
print('RESULT z2:', 'all ok' if not bad else 'FAILED '+str(bad))
