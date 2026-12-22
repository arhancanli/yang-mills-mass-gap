#!/usr/bin/env python3
"""Referee program for EFFECTIVE.md, Theorems 2, 3, 4 (double precision; the counts are read off an own list of loops, not typed in).
Part 1: counts.  Part 2: flat resolvent and transport areas on a 28^4 torus.  Part 3: minimiser, caps, and the boundary term with and without decay."""
import sys,os,time; sys.dont_write_bytecode=True; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from collections import Counter
from oneloop_logdet import build
t0=time.time(); ok=True
def need(c,s,planted=False):
    global ok; g=bool(c)!=planted; ok&=g; print(('  ok   ' if g else '  FAIL ')+('[planted, refused] ' if planted and g else '')+s,flush=True)
# ---- 1. all loops of the first sub-step around the origin, as lists of letters (kind, direction m, position)
L,n,_=build([0]); lab={i:None for i in range(n)}
for p,W in L:
    for a in range(len(W)-1):
        if W[a][0]=='V' and W[a+1][0]=='u' and W[a][2]==1: lab[W[a+1][1]]=W[a][1]
loops=[]
for y in np.ndindex(5,5,5,5):
    y=np.array(y)-2
    for p,W in L: loops.append([(k,(i if k=='V' else lab[i]),tuple(y+o)) for k,i,c,o in W])
us=lambda W:[(m,o) for k,m,o in W if k=='u']; O=(0,0,0,0); kind=lambda W:'copy' if len(us(W))==4 else ('pin' if us(W)[0]==us(W)[1] else 'odd')   # in a pin V u^(-2) V^(-1) the block link drops out
cnt={}
for t,m in (('m',1),('e',0)):
    S=[W for W in loops if ('V',m,O) in W and kind(W)!='pin']; g=Counter(); row=Counter(); g0=Counter()
    for W in S:
        u=us(W)
        for x in u: g[x]+=1; row[x]+=len(u); g0[x]+=kind(W)=='odd'
    cnt[t]=dict(n1=sum(g.values()),n2=sum(len(us(W))**2 for W in S),n3=sum(len(us(W))**3 for W in S),row=np.sqrt(sum(v*v for v in row.values())),g2=np.sqrt(sum(v*v for v in g.values())),odd1=sum(g0.values()),odd2=np.sqrt(sum(v*v for v in g0.values())),even=sum(len(us(W))**2 for W in S if kind(W)=='copy'),plaq=len(S))
l=(1,O); S=[W for W in loops if l in us(W)]; N4=sum(us(W).count(l)*len(us(W))**3 for W in S); N3odd=sum(us(W).count(l)*len(us(W))**2 for W in S if kind(W)=='odd'); part=Counter(x for W in S for x in us(W) if x!=l)
c4=sum(us(W).count(l)*len(us(W))**3 for W in S if kind(W)!='pin')/2; print('1. counts:',{k:{a:round(float(b),2) for a,b in v.items()} for k,v in cnt.items()},'N4',N4,'N3 of the odd part',N3odd,'half fourth order without pins',c4,'partners',sum(part.values()),'l2 %.3f'%np.sqrt(sum(v*v for v in part.values())))
need(cnt['m']['n2']==136 and cnt['e']['n2']==24 and cnt['m']['n3']==528 and cnt['e']['n3']==48 and N4==544 and N3odd==8 and c4==264 and sum(part.values())==26 and abs(cnt['m']['row']-45.52)<.01 and abs(cnt['m']['g2']**2-150)<1e-9,'counts of the document (136, 24, 528, 48, 544, 8, 264, 26, 45.52, sqrt 150)')
# ---- 2. flat resolvent
N=28; k=2*np.pi*np.fft.fftfreq(N); E=[np.exp(1j*k).reshape([-1 if a==i else 1 for i in range(4)]) for a in range(4)]; H=np.zeros((N,)*4+(3,3),complex)
for p,W in L:
    v=np.zeros((N,)*4+(3,),complex)
    for kk,i,c,o in W:
        if kk=='u': v[...,lab[i]-1]+=c*np.prod([E[a]**o[a] for a in range(4) if o[a]] or [np.ones((1,)*4)],axis=0) if sum(map(bool,o))<2 else c*np.ones((N,)*4)*1
    H+=np.einsum('...a,...b->...ab',v.conj(),v)
G=np.fft.ifftn(np.linalg.inv(H)[...,:,0],axes=(0,1,2,3)); G=abs(np.fft.fftshift(G,axes=(0,1,2,3))); x=np.arange(N)-N//2; Y=np.stack(np.meshgrid(x,x,x,x,indexing='ij'),-1); un=np.eye(4,dtype=int)
def dist(m,Z): return abs(2*Z+un[m]-un[1]).sum(-1)/2
R0,Rw=[sum((G[...,m-1]*np.exp(mu*dist(m,Y))*(abs(Y).max(-1)<=11)).sum() for m in (1,2,3)) for mu in (0,.2)]; print('2. flat resolvent: sum of norms %.4f, with weight e^(0.2 d) %.4f'%(R0,Rw)); need(R0<=.7062 and Rw<=1.1194,'0.7062 and 1.1194'); need(R0<.70,'0.70',True)
# transport: letters of a loop sit at the end points y+m; a step in direction i of the comb path (order 0,2,3,1) sweeps the later coordinates
order=(0,2,3,1); src=un[1]
def step(z,i): return sum(abs(z[...,j]-src[j]) for j in order[order.index(i)+1:])
def sums(mu):
    off=tot=0.; cut=(abs(Y).max(-1)<=11)
    for m in (1,2,3):
        a=G[...,m-1]*cut
        for s in (1,-1): z=Y+un[m]; ar=step(z,0); w=np.exp(mu*dist(m,Y+s*un[0])); off+=(a*w).sum(); tot+=(a*w*ar).sum()
        for q in (1,2,3):
            if q==m: continue
            for first in (True,False):             # our link is the letter (m,b) or the letter (m,b+q) of the loop at b; two copies of each loop
                b=Y if first else Y-un[q]; s1=step(b+un[m],q); s2=step(b+un[q],m)
                L4=[(m,b),(q,b+un[m]),(m,b+un[q]),(q,b)]; pos=[0,s1,s1,s1+s2]; me=0 if first else 2
                for j,(mm,yy) in enumerate(L4):
                    if j!=me: w=np.exp(mu*dist(mm,yy)); off+=2*(a*w).sum(); tot+=2*(a*w*abs(pos[j]-pos[me])).sum()
    return off+2*tot
B0,Bw=sums(0.),sums(.2); print('   transport error / delta: %.3f, weighted %.3f'%(B0,Bw)); need(B0<=40.93 and Bw<=83.95,'40.93 and 83.95'); need(B0<=40.,'40.0',True)
# ---- 3. minimiser and caps
def data(d,r):
    X,Xo=d+4*r,d+2*r; Lam=4*np.cos(2*r)-8*(X+X*X/2)-Xo**2-2/3*r*(8*X+2*Xo); K=lambda x,B,R,h:B*d+5*R*d*d+h*R*(np.exp(4*x)*264*x*x+8*x*x+8*np.exp(2*x)*d*x)
    x0=next((x for x in np.arange(1e-4,r,1e-5) if K(x,40.93,.7062,1)<1 and 2*.7062*d<=(1-K(x,40.93,.7062,1))*x),None)
    if x0 is None: return None
    xs=2*.7062*d/(1-K(x0,40.93,.7062,1)); return X,Xo,Lam,xs,.7062/(1-K(xs,40.93,.7062,1)),1.1194/(1-K(xs,84.22,1.1194,np.exp(.2)))
for d,r,A,B in ((.001,.04,1.48,.737),(.002,.04,1.55,.771),(.005,.04,1.82,.908),(.009,.05,2.94,1.47)): D=data(d,r); need(D and D[3]<=A*d and D[4]<=B,'Theorem 2, delta %.3f: Lambda %.3f, |xi*| <= %.3f delta, inverse %.4f'%(d,D[2],D[3]/d,D[4]))
need(data(.012,.05) is not None,'delta = 0.012',True)
def caps(d,r,b,mu,cutr=.8,true_boundary=False):
    X,Xo,L0,xs,rho,rw=data(d,r); e=lambda n:np.exp(n*r); h=np.exp(mu); Lw=L0-26*(np.cosh(mu)-1); N4e=544*e(4); T3=N4e*xs+8*e(2)*d; Gr=4*r+2*Xo+8*X; v=3/(b*L0); inv=rw if mu else rho
    def F(M):
        M2=v+M*M; M4=M2*M2+4*M2/(b*L0); s=cutr*r-xs-np.sqrt(M2)
        if s<=0: return None
        ph=((1/(1-cutr)+2/cutr)/r+b*Gr)*np.exp(-b*L0*s*s/2); return rho*(T3*M2/2+N4e*np.sqrt(M2*M4)/6+(2.7*(xs+np.sqrt(M2))+ph)/b),M2,M4,ph
    M=0.
    for _ in range(400):
        o=F(M)
        if o is None or o[0]>1: return None
        if abs(o[0]-M)<1e-15: break
        M=o[0]
    M*=1+1e-6; _,M2,M4,ph=F(M); o={}
    g1={t:c['odd1']*e(1)+c['even']*e(2)*xs for t,c in cnt.items()}; g2={t:c['odd2']*e(1)+c['even']*e(2)*xs for t,c in cnt.items()}; n2={t:c['n2']*e(2) for t,c in cnt.items()}; n3={t:c['n3']*e(3) for t,c in cnt.items()}
    al={t:(h if mu else 1)*inv*g1[t] for t in g1}; ai={t:(h if mu else 1)*g2[t]/Lw for t in g2}; dr={t:np.sqrt(M2)*(cnt[t]['row']*e(2)+al[t]*T3)+al[t]*N4e*np.sqrt(M4)+2.7*al[t]/b for t in g1}
    B={t:2*r*(h*(10 if t=='m' else 1)+h*h*cnt[t]['g2']*np.sqrt(50)/Lw) for t in g1}; CS=2*r*(14.1+h*h*np.hypot(14.1,np.sqrt(50))*np.sqrt(50)/Lw)
    E1={t:b*g1[t]*M+n2[t]*b*M2/2 for t in g1}; E2={}; hh=h if mu else 1
    for s,t in ('mm','me','ee'):
        main=hh*b*(g1[s]*M+n2[s]*M2/2)+hh*ai[s]*(n2[t]*b*M+n3[t]*b*M2/2)+hh*ai[t]*((n2[s]+T3*al[s])*b*M+(n3[s]+N4e*al[s])*b*M2/2+2.7*al[s])+hh*hh*b*dr[s]*dr[t]/Lw
        bd=b*ph*(al[s]*B[t]+al[t]*(B[s]+al[s]*CS)) if true_boundary else b*ph*(20*al[s]+al[t]*(20+2*al[s]*(Gr+3*r))); E2[s+t]=(main,bd)
    return b*M,b*M2,ph,E1,E2
print('3. caps.  main = everything except the boundary term; bd = boundary term as the document bounds it (no decay in the distance of j and k); bd* = repaired, with decay, cut 0.9 r')
doc={(.005,5e4):(111,69,12600,13700,20000,6.2e4,9.1e4,16.5e4),(.005,1e5):(110,66,10300,9620,13100,4.9e4,6.5e4,11.4e4),(.005,1e6):(107,60,9070,7800,10500,3.9e4,4.7e4,8.0e4),(.002,1e5):(94,35,5200,4800,7100,1.7e4,1.9e4,3.4e4),(.0005,1e8):(88,19,3290,2610,5000,.9e4,.9e4,1.9e4)}
print("cut 0.8 r, repaired term:",{k:tuple(round(float(x)) for x in v) for k,v in caps(.005,.04,5e4,.2,.8,True)[4].items()}); print("cut 0.9 r, no decay:",{k:round(float(sum(v))) for k,v in caps(.005,.04,5e4,0,.9)[4].items()})
for (d,b),v in doc.items():
    a=caps(d,.04,b,0); w=caps(d,.04,b,.2); z=caps(d,.04,b,.2,.9,True); s=[sum(a[4][k]) for k in ('mm','me','ee')]; t=[sum(w[4][k]) for k in ('mm','me','ee')]; u=[sum(z[4][k]) for k in ('mm','me','ee')]
    print('  delta %.4f b %.0e: b M1 %.2f, b M2 %.3f, flux %.1e; E1 %.1f %.1f; E2 %.0f %.0f %.0f; with e^(-0.2 d): %.0f %.0f %.0f, of this boundary %.0f %.0f %.0f; repaired %.0f %.0f %.0f (boundary %.1g)'%(d,b,a[0],a[1],a[2],a[3]['m'],a[3]['e'],*s,*t,*[w[4][k][1] for k in ('mm','me','ee')],*u,z[4]['ee'][1]))
    need(a[3]['m']<=v[0] and a[3]['e']<=v[1] and all(x<=y*1.001 for x,y in zip(s,v[2:5])) and all(x<=y*1.001 for x,y in zip(t,v[5:])),'table row reproduced (upper bounds, boundary term as in the document)'); need(all(x<=y for x,y in zip(u,v[5:])),'the same row holds with the repaired boundary term')
print('   distance at which the undecayed boundary term exceeds the cap e^(-0.2 d) E2 (mm):',{'%.0e'%b:round(float(np.log(sum(caps(d,.04,b,.2)[4]['mm'])/caps(d,.04,b,0)[4]['mm'][1])/.2),1) for d,b in ((.005,5e4),(.005,1e5))})
need(caps(.005,.04,5000,0) is not None,'b = 5000',True)
D=data(.005,.04); Lm=D[2]-26*(np.cosh(.2)-1); g=[c['odd2']*np.exp(.04)+c['even']*np.exp(.08)*D[3] for c in cnt.values()]; print('   local classical part %.2f (11); Theorem 4 constant %.4g (1.7e5)'%(max(g)**2*np.exp(.4)/Lm,np.sqrt(150)*20*27**2*np.exp(.6)/Lm+20*np.exp(.4)))
tl=lambda b,s:np.exp(1.5*np.log(b*s/1.5)+1.5-b*s); print('   6 P(c > delta/2.02) at b = 3.7e6: %.4f; P(t > 0.04) at 4e4, 1e5: %.1e %.1e; P(t > 0.005) at 2e5: %.4f'%(6*tl(3.7e6,(.005/2.02)**2/2),tl(4e4,2*np.sin(.04)**2),tl(1e5,2*np.sin(.04)**2),tl(2e5,2*np.sin(.005)**2)))
print('RESULT','OK' if ok else 'NOT OK','%.0f s'%(time.time()-t0))
