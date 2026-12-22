#!/usr/bin/env python3
"""Referee program for EFFECTIVE.md, section 6: one-loop shift of the plaquette coefficients by orientation, by a different method.
Own construction of the nested-midpoint variables (words of fine links); a plane-wave background exp(i s3 eps cos(2 pi y_q/Nq)) in V_m; the Hessian of the
Wilson action in that background is built numerically at finite eps on a ring of Nq blocks (Bloch momenta across), and the determinant is taken by Cholesky.
No expansion in the background, no momentum space along q.  shift = [Gamma(eps) - Gamma(0)] - [the same for a constant V_m], divided by the sum of F^2/2."""
import numpy as np, itertools, sys, time
def build(dirs):
    """fine links of one block cell as words.  Letter = (kind, index, power, block offset); kind 'V' index m, kind 'u' index running"""
    n=len(dirs); size=[1]*4; levels=[tuple(size)]
    ulab={}
    # start at the block lattice and refine: link field at the current lattice = function (site) -> word
    def refine(field,size,e,k):
        new=list(size); new[e]*=2; new=tuple(new)
        def f(m,x):
            off=[xi//s for xi,s in zip(x,new)]; r=[xi%s for xi,s in zip(x,new)]; y=list(r); odd=y[e]%2; y[e]//=2; y=tuple(y)
            if m==e: w=[] if not odd else field(m,y)
            else:
                key=(k,m,y); idx=ulab.setdefault(key,len(ulab)); w=field(m,y)+[('u',idx,1-2*odd,(0,0,0,0))]
            return [(a,b,c,tuple(o+q for o,q in zip(d,off))) for a,b,c,d in w]
        return f,new
    field=lambda m,y:[('V',m,1,tuple(y))]; size=(1,)*4
    for k,e in reversed(list(enumerate(dirs))): field,size=refine(field,size,e,k)
    loops=[]
    for x in itertools.product(*[range(s) for s in size]):
        for m in range(4):
            for q in range(m+1,4):
                xm=list(x); xm[m]+=1; xq=list(x); xq[q]+=1; rev=lambda w:[(a,b,-c,d) for a,b,c,d in w[::-1]]
                loops.append((( m,q),field(m,x)+field(q,xm)+rev(field(m,xq))+rev(field(q,x))))
    return loops,len(ulab),size
class Ring:
    def __init__(s,dirs,q,Nq,w=None):
        s.loops,s.n,s.size=build(dirs); s.q,s.Nq=q,Nq; s.w=w
        I=[];s.nl=len(s.loops)
        for l,(p,W) in enumerate(s.loops):
            for a,(k,i,c,o) in enumerate(W): I.append((l,a,0 if k=='V' else 1,i,c)+o)
        s.T=np.array(I); s.wt=np.array([1. if w is None else w[p] for p,_ in s.loops])
    def phases(s,A,x):                          # letter angles; A[m,y], x[i,y]
        T=s.T; y=np.arange(s.Nq)[:,None]; pos=(y+T[:,5+s.q])%s.Nq; val=np.where(T[:,2]==0,A[np.where(T[:,2]==0,T[:,3],0),pos],x[np.where(T[:,2]==1,T[:,3],0),pos]); return pos,val*T[:,4]
    def incidence(s,k):                         # (loop,y) x (u,y') matrix of the linear flux, transverse momentum k
        T=s.T; u=T[:,2]==1; D=np.zeros((s.Nq*s.nl,s.Nq*s.n),complex); ph=np.exp(1j*(T[u][:,5:]@k))
        for y in range(s.Nq): np.add.at(D,(y*s.nl+T[u,0],((y+T[u,5+s.q])%s.Nq)*s.n+T[u,3]),T[u,4]*ph)
        return D
    def setup(s,A):
        D=s.incidence(np.zeros(4)).real; Wt=np.tile(s.wt,s.Nq); pos,v=s.phases(A,np.zeros((s.n,s.Nq))); Th=np.stack([np.bincount(s.T[:,0],v[y],s.nl) for y in range(s.Nq)]).ravel()
        x=-np.linalg.solve(D.T@(Wt[:,None]*D),D.T@(Wt*Th)).reshape(s.Nq,s.n).T; pos,v=s.phases(A,x)          # linear minimiser, error O(eps^3)
        st=np.searchsorted(s.T[:,0],np.arange(s.nl)); cum=np.cumsum(v,1); pre=cum-v; pre=pre-pre[:,st][:,s.T[:,0]]; th=np.add.reduceat(v,st,axis=1); fr=np.where(s.T[:,4]>0,pre,pre+v)
        return x,th,fr,pos                      # fr: angle of the transport from the base point to the letter (velocity = left translation of u)
    def gamma(s,S,k):
        x,th,fr,pos=S; T=s.T; u=np.where(T[:,2]==1)[0]; Hc=np.zeros((s.Nq*s.n,)*2,complex); Hn=np.zeros_like(Hc); st=np.searchsorted(T[u,0],np.arange(s.nl+1))
        if not hasattr(s,'pairs'):
            a=[];b=[]
            for l in range(s.nl): i=u[st[l]:st[l+1]]; a.append(np.repeat(i,len(i))); b.append(np.tile(i,len(i)))
            s.pairs=np.concatenate(a),np.concatenate(b)
        a,b=s.pairs; l=T[a,0]; sg=T[a,4]*T[b,4]*s.wt[l]*np.exp(1j*((T[b,5:]-T[a,5:])@k)); o=np.sign(b-a)
        for y in range(s.Nq):
            c,si=np.cos(th[y,l]),np.sin(th[y,l]); rel=np.exp(2j*(fr[y,b]-fr[y,a])); i,j=pos[y,a]*s.n+T[a,3],pos[y,b]*s.n+T[b,3]
            # S'' = cos th |sum X|^2 + 2 v.sum_{a<b} X_a x X_b; X_a = Ad(prefix) xi_a, charged part turns by twice the angle; for z = X1 + i X2: v.(Xa x Xb) = sin th Im(conj(za) zb)
            np.add.at(Hc,(i,j),sg*rel*(c-1j*o*si)); np.add.at(Hn,(i,j),sg*c)
        ld=lambda M:2*np.log(np.diagonal(np.linalg.cholesky(M)).real).sum()
        return ld(Hc)+.5*ld(Hn)
    def shift(s,ms,Nt,eps=.02,twist=.5):
        full=[2*np.pi*(i+twist)/Nt for i in range(Nt)]; half=[(k,1 if abs(k-np.pi)<1e-9 else 2) for k in full if k<np.pi+1e-9]; tr=[r for r in range(4) if r!=s.q]
        c=np.cos(2*np.pi*np.arange(s.Nq)/s.Nq); G={}; conf={}
        for m in ms:
            for kind,f in (('w',c),('c',np.ones(s.Nq))): A=np.zeros((4,s.Nq)); A[m]=eps*f; conf[m,kind]=s.setup(A)
        conf['0']=s.setup(np.zeros((4,s.Nq))); tot=0; G={k:0. for k in conf}
        # reflection k_r -> -k_r is a symmetry for r not in {q, m}; for r = m it changes the sign of the wave, so both signs of eps are averaged
        for m in ms:
            for kind,f in (('w',c),('c',np.ones(s.Nq))): A=np.zeros((4,s.Nq)); A[m]=-eps*f; conf[m,kind+'-']=s.setup(A)
        G={k:0. for k in conf}
        for ks in itertools.product(half,repeat=3):
            wt=np.prod([a[1] for a in ks]); k=np.zeros(4); k[tr]=[a[0] for a in ks]; tot+=wt
            for z,S in conf.items(): G[z]+=wt*s.gamma(S,k)
        for m in ms:
            for kind in 'wc': G[m,kind]=.5*(G[m,kind]+G[m,kind+'-'])
        out={}
        for m in ms:
            val=lambda kind:(G[m,kind]-G['0'])/tot-2*np.log(np.cos(conf[m,kind][0])).sum(); F=eps*(np.roll(c,-1)-c); cl=(np.tile(s.wt,s.Nq)*conf[m,'w'][1].ravel()**2).sum()/(F**2).sum()
            # a constant V_m has <1> and the wave <cos^2> = 1/2 per site
            out[m]=((val('w')-.5*val('c'))/(F**2).sum()*2,cl,val('c')/s.Nq/eps**2)
        return out
if __name__=='__main__':
    t0=time.time(); a=sys.argv[1]; pairs=((0,[1,2,3]),(1,[2,3]),(2,[3]))
    if a=='sub':                              # after 1..4 sub-steps, Nt=6, Nq=12
        Nt,Nq=6,12
        for n in map(int,sys.argv[2]):
            print('after %d sub-steps, shift/classical (Nt=%d, Nq=%d): '%(n,Nt,Nq)+'  '.join('%d%d %.4f'%(q,m,v[0]/v[1]) for q,ms in pairs for m,v in Ring(range(n),q,Nq).shift(ms,Nt).items()),' %.0f s'%(time.time()-t0),flush=True)
    if a=='first':                            # first sub-step alone, wave momentum to 0
        r={}
        for Nq in (16,24): r[Nq]=[v for q,ms in ((0,[1]),(1,[0,2])) for v in Ring([0],q,Nq).shift(ms,12).values()]
        h=lambda N:2-2*np.cos(2*np.pi/N); print('first sub-step, Nt=12, extrapolated in 2-2cos p from Nq=16, 24, relative shift: '+'  '.join('%s %.4f'%(n,b[0]/b[1]-(a_[0]/a_[1]-b[0]/b[1])*h(24)/(h(16)-h(24))) for n,a_,b in zip(('plane 01 (wave along 0)','plane 01 (wave along 1)','plane 12'),r[16],r[24])),' %.0f s'%(time.time()-t0))
    if a=='forget':                           # each sub-step started from the weighted Wilson form (the replacement of KERNEL.md): sum of the relative shifts
        h=lambda N:2-2*np.cos(2*np.pi/N); tot={}
        for Nq in map(int,sys.argv[3:]):
            for e in range(4):
                a_=[2. if r<e else 1. for r in range(4)]; w={(m,n):np.prod(a_)/(a_[m]*a_[n])**2 for m in range(4) for n in range(m+1,4)}; a2=[2. if r<=e else 1. for r in range(4)]
                for q,ms in pairs:
                    for m,v in Ring([e],q,Nq,w).shift(ms,int(sys.argv[2])).items(): tot[Nq,q,m]=tot.get((Nq,q,m),0)+v[0]/(np.prod(a2)/(a2[m]*a2[q])**2)
            print('replacement after every sub-step, Nt=%s Nq=%d (p = 2 pi/%d): '%(sys.argv[2],Nq,Nq)+'  '.join('%d%d %.4f'%(q,m,tot[Nq,q,m]) for q,ms in pairs for m in ms),' %.0f s'%(time.time()-t0),flush=True)
        A,B=map(int,sys.argv[3:5]); x=[tot[B,q,m]-(tot[A,q,m]-tot[B,q,m])*h(B)/(h(A)-h(B)) for q,ms in pairs for m in ms]; print('   extrapolated to p = 0: '+'  '.join('%.4f'%y for y in x)+'  mean %.4f, spread %.4f'%(np.mean(x),max(x)-min(x)))
    if a=='p':                                # complete step, one grid, chosen (q: polarisations)
        Nt,Nq=int(sys.argv[2]),int(sys.argv[3]); qs=[int(c) for c in sys.argv[4]] if len(sys.argv)>4 else [0,1,2]
        for q in qs:
            v=Ring(range(4),q,Nq).shift([int(c) for c in sys.argv[5]] if len(sys.argv)>5 else {0:[1,2,3],1:[0,2,3],2:[0,1,3],3:[0,1,2]}[q],Nt); print('complete step Nt=%d Nq=%d, wave along %d: '%(Nt,Nq,q)+'  '.join('plane %d%d %.5f'%(min(m,q),max(m,q),x[0]) for m,x in v.items())+'  (constant V: %.1e)'%list(v.values())[0][2],' %.0f s'%(time.time()-t0),flush=True)
