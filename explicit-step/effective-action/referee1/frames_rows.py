#!/usr/bin/env python3
"""Referee program for FRAMES.md, Lemma 3 and Theorem 3.  Own recursion for R (every path and every swept rectangle is enumerated link by link),
own Chernoff function and own optimiser.  Nothing is imported from the folder under review.  Usage: frames_rows.py 1 | 2 | 3 | sets | six | D"""
import numpy as np, sys, time
from scipy.optimize import minimize
P6=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]; EXPLICIT=False; num=lambda a,b:P6.index((min(a,b),max(a,b)))
class Rec:
    def __init__(s,j,e,m,d,rot=1.):
        N=2**(j+1); s.N=N; s.d=d; s.rho=2*np.arcsin(d/2)/d; s.rot=rot; k1,k2=[a for a in range(4) if a not in (e,m)]
        s.path=(e,k1,k2,m); s.t=num(e,m); z=(0,0,0,0); sh=(N,)*4
        ang=np.zeros((6,6)+sh); dev=np.zeros((4,6)+sh); w=np.zeros(sh); R=np.zeros((6,)+sh); w[z]=1; sp=np.ones(4,int)
        for i in range(6): ang[(i,i)+z]=1
        for _ in range(j):
            for D in range(4): ang,dev,w,R=s.step(D,int(sp[D]),sp,ang,dev,w,R); sp[D]*=2
        big=s.cap(ang[s.t]); R=R+s.prod(ang[s.t],ang[s.t],big/8)
        # frames taken in the middle of the time step: rotation by half the electric angle phi_i, |change of w x_l| <= w phi_i |x_l| <= w rho c_i c_l
        for i in (1,2,3): s.sweep(R,num(e,s.path[i]),i,.5*s.rho*rot*w); R[s.t]+=.5*s.rho*rot*w*np.indices(sh)[s.path[i]]
        s.R,s.w,s.ang=R*(1+1e-9),w,ang[s.t]; g=np.indices(sh); s.len=sum(g[q] for q in s.path[1:])
    def sweep(s,out,plane,i,v,D=None,k=1):
        """add v_l to the plaquettes `plane` at the links number 0..Y_q-1 in direction q = path[i] walked by the path to l (times k places in direction D)"""
        if EXPLICIT:                       # link by link
            for Y in np.argwhere(v>0):
                x=[0]*4
                for r in s.path[:i]: x[r]=Y[r]
                x[s.path[i]]=slice(0,Y[s.path[i]])
                if D is not None: x[D]=slice(0,k)
                out[(plane,)+tuple(x)]+=v[tuple(Y)]
            return
        q=s.path[i]; u=v.sum(axis=tuple(s.path[i+1:]),keepdims=True) if i<3 else v
        for n in range(1,s.N):             # all l with Y_q = n at once
            g=np.take(u,[n],axis=q); x=[slice(None)]*4; x[q]=slice(0,n)
            for r in s.path[i+1:]: x[r]=slice(0,1)
            if D is not None: x[D]=slice(0,k)
            out[(plane,)+tuple(x)]+=g
    def cap(s,a): return a.sum()*s.rho*s.d
    def prod(s,a,b,c): return .5*c*s.rho**2*(a*b.sum()+b*a.sum())
    def mv(s,a,D,k):
        r=np.roll(a,k,axis=a.ndim-4+D); ix=[slice(None)]*a.ndim; ix[a.ndim-4+D]=slice(0,k); assert not r[tuple(ix)].any(); return r
    def back(s,D,k,T,c,w):                 # c w_l x_l is moved by k in direction D: price of returning to the standard path
        out=T*(c*s.rho*w.sum())*s.rot; own=np.zeros_like(w); i0=s.path.index(D)
        v=c*s.rho*w*s.rot; own=v*T.sum()
        for i in range(i0): s.sweep(out,num(s.path[i],D),i,v,D,k); own=own+v*k*np.indices(w.shape)[s.path[i]]
        out[s.t]+=s.mv(own,D,k); return out
    def step(s,D,k,sp,ang,dev,w,R):
        new=np.zeros_like(ang); t=s.t
        for (q,r) in P6:
            i=num(q,r); a=ang[i]
            if D in (q,r):
                b,c=s.mv(a,D,k),s.mv(a,D,2*k); new[i]=(a/2+b+c/2)*(1+1e-9)
                if i==t:
                    M=s.cap(a)             # a^(1/2) b c^(1/2): pair products, triple product <= M x pair products, Vec h^(1/2) - Vec h/2 <= angle^3/16
                    er=s.prod(a,b,(1+M)/2)+s.prod(b,c,(1+M)/2)+s.prod(a,c,(1+M)/4)+s.prod(a,a,M/15)+s.prod(c,c,M/15)
                    T1=dev[D]; T2=dev[D]+s.mv(dev[D],D,k)
                    nR=R/2+s.mv(R,D,k)+s.mv(R,D,2*k)/2+er+s.back(D,k,T1,1.,w)+s.back(D,2*k,T2,.5,w); nw=w/2+s.mv(w,D,k)+s.mv(w,D,2*k)/2
            else:
                b=s.mv(a,D,k); pq,pr=ang[num(D,q)],ang[num(D,r)]; p1,p2,p3,p4=pq,s.mv(pr,q,int(sp[q])),pr,s.mv(pq,r,int(sp[r]))
                M=s.cap(a)+s.cap(pq)+s.cap(pr); T=[(a,p3+p4,.25),(b,p3+p4,.25),(p1,p2,.25),(p3,p4,.25),(p1,p1,M/8),(p2,p2,M/8)]
                ln=(a+b)/2+sum(c*(s.cap(X)*Y+s.cap(Y)*X)/2 for X,Y,c in T); top=s.cap(ln); assert top<.999 and M<1.57; new[i]=ln*np.arcsin(top)/top*(1+1e-9)
                if i==t: nR=(R+s.mv(R,D,k))/2+sum(s.prod(X,Y,c) for X,Y,c in T)+s.back(D,k,dev[D],.5,w); nw=(w+s.mv(w,D,k))/2
        nd=np.array([dev[q]+s.mv(dev[q],D,k) if q==D else dev[q]+ang[num(D,q)]/2 for q in range(4)])*(1+1e-9)
        return new,nd,nw,nR*(1+1e-9)
def logbound(C,b,lam,chi,cl=2.04,lead=None):
    """log E[1(all c_p <= d) S(lam |2 Vec V^(1/2)|)], minus log S(x) if lead = x is given"""
    ww=C.w>0; w=C.w[ww]; ln=C.len[ww]; h=lam*w/((1-chi)*b); F=2*lam*C.R*(1+h.max())
    A=lam*w*cl*ln/((1-chi)*b); kap=np.sqrt(2/b); F=F.copy(); X=F[C.t]; X[ww]+=A/kap; F[C.t]=X     # A c <= A (kap + c^2/kap)/2
    nu=np.minimum(F,chi*b); bl=b-nu[C.t][ww]; sn=lam*w/bl
    if sn.max()>=1 or C.rho*C.d+np.arcsin(sn.max())>.3: return np.inf
    v=(bl*(1-np.sqrt(1-sn**2))).sum()+(A*kap).sum()/2-1.5*np.log1p(-nu/b).sum()+.5*C.d**2*(F-nu).sum()
    if lead: v-=lead+np.log1p(-np.exp(-2*lead))-np.log(2*lead)
    return v
def tail(b,d): x=b*d*d/2; return np.exp(1.5*np.log(x/1.5)+1.5-x)
def q(j,e,m,b,th,ys,R=None,cl=2.04):
    best=(np.inf,)
    for y in ys:
        try: C=R(y) if R else Rec(j,e,m,y/np.sqrt(b))
        except AssertionError: continue
        s2=(C.w**2).sum(); f=lambda p: logbound(C,b,abs(p[0])*b*th/s2,min(max(p[1],.005),.9),cl,2*np.sin(th/2)*abs(p[0])*b*th/s2)
        g=min((f((a,c)),a,c) for a in np.linspace(.1,1.1,21) for c in (.02,.05,.1,.25,.5)); r=minimize(f,g[1:],method='Nelder-Mead',options=dict(maxiter=60)); v=min(g[0],r.fun)
        N=int((C.R+C.ang>0).sum()); t=np.exp(min(v,40))+N*tail(b,C.d)
        if t<best[0]: best=(t,y,N,C.R.sum())
    return best
PL=[(1,0),(2,0),(3,0),(2,1),(3,1),(3,2)]
SINGLE={1:[(.01,185000),(.03,31500),(.06,12000),(.12,5400),(.25,3500)],2:[(.01,900000),(.03,275000),(.06,145000),(.12,88000)],3:[(.06,2700000),(.25,2000000)]}
SETS=[(1,.01,1500000),(1,.03,190000),(1,.06,60000),(1,.12,28000),(2,.01,2400000),(2,.03,570000),(2,.06,470000),(3,.06,9200000)]
if __name__=='__main__':
    t0=time.time(); A=sys.argv[1]; ok=True
    if A in '123':
        j=int(A); d={1:.02,2:.02,3:.002}[j]; pl=PL
        print('j=%d: sum of R, N at d=%g by plane:'%(j,d),'  '.join('%d%d %.1f %d'%(e,m,C.R.sum(),int((C.R+C.ang>0).sum())) for e,m in pl for C in [Rec(j,e,m,d)])); C=Rec(j,1,0,d); L=2**j
        print('  sum w = %.1f, sum w^2 - ((2L^2+1)/(3L^2))^2 = %.1e'%(C.w.sum(),(C.w**2).sum()-((2*L*L+1)/(3*L*L))**2))
        for th,b in SINGLE[j]:
            r=[q(j,e,m,b,th,(5.8,6.3,6.8,7.4) if j<3 else (6.6,7.4)) for e,m in pl]; w=max(x[0] for x in r); ok&=w<=4e-4
            print('  th=%.2f b=%d: q by plane %s  worst %.2e %s'%(th,b,' '.join('%.1e'%x[0] for x in r),w,'ok' if w<=4e-4 else 'FAILED'),' %.0f s'%(time.time()-t0),flush=True)
        if j<3:
            globals()['EXPLICIT']=True; r=[]
            for e,m in pl[::3]:
                C=Rec(j,e,m,d); globals()['EXPLICIT']=False; E=Rec(j,e,m,d); globals()['EXPLICIT']=True; r.append(abs(C.R-E.R).max())
            globals()['EXPLICIT']=False; ok&=max(r)<1e-9; print('  paths walked link by link against the summed form: largest difference in R %.1e'%max(r))
        if j==1:
            for th,b in ((.06,9000),(.12,4200)): w=max(q(1,e,m,b,th,(5.8,6.3,6.8))[0] for e,m in pl); ok&=w>4e-4; print('  [planted] th=%.2f b=%d: %.1e %s'%(th,b,w,'refused' if w>4e-4 else 'NOT refused'))
        if j==2: w=max(q(2,e,m,110000,.06,(6.3,6.8))[0] for e,m in pl); ok&=w>4e-4; print('  [planted] th=0.06 b=110000: %.1e %s'%(w,'refused' if w>4e-4 else 'NOT refused'))
    if A=='sets':
        print('sets: q^(1/24) for a set of block PLAQUETTES; 6 q^(1/24) for a set of BLOCKS with at least one of six bad plaquettes')
        for j,th,b in SETS:
            pl=PL if j<3 else [(1,0),(2,1)]; w=max(q(j,e,m,b,th,(15.6,16.4,17.4) if j<3 else (16.6,))[0] for e,m in pl); ok&=w<=1e-48
            print('  j=%d th=%.2f b=%d: q = %.1e, q^(1/24) = %.4f, 6 q^(1/24) = %.4f'%(j,th,b,w,w**(1/24),6*w**(1/24)),' %.0f s'%(time.time()-t0),flush=True)
    if A=='six':
        print('b at which 6 q^(1/24) <= 0.01 (six planes for j = 1, planes 10 and 21 for j = 2, 3)'); goal=(.01/6)**24
        for j,th,b in SETS:
            pl=PL if j<2 else [(1,0),(2,1)]; f=1.25
            while max(q(j,e,m,f*b,th,(18.6,19.6,20.6) if j<3 else (19.6,))[0] for e,m in pl)>goal: f+=.05
            print('  j=%d th=%.2f: %.3g (factor %.2f)'%(j,th,f*b,f),' %.0f s'%(time.time()-t0),flush=True)
    if A=='D':
        for j,d,bs in ((1,.02,(1e4,1e5,1e7)),(2,.005,(1e5,1e6,1e8)),(3,.001,(1e6,1e7,1e9))):
            for e,m in (PL if j<3 else PL[::3]+[(3,2)]):
                C=Rec(j,e,m,d); S=C.R.sum(); s2=(C.w**2).sum(); o=[]
                for b in bs:
                    v=-9
                    for x in np.linspace(.02,1,50):
                        lam=x*b/S; L=min(logbound(C,b,lam,c) for c in (.05,.1,.2,.4,.6)); v=max(v,L-1.08*lam**2*s2/2/b)
                    o.append(v)
                ok&=max(o)<=np.log(27); print('  (D) j=%d plane %d%d d=%g S=%.0f: largest log E - 1.08 h^2 s^2/(2b) = %s (log 27 = %.2f)'%(j,e,m,d,S,' '.join('%.2f'%x for x in o),np.log(27)),' %.0f s'%(time.time()-t0),flush=True)
    print('RESULT','OK' if ok else 'NOT OK','%.0f s'%(time.time()-t0))
