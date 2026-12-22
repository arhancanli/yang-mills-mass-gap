#!/usr/bin/env python3
"""Exact one-loop shifts (see nested.py). Usage: oneloop_exact.py A | B | C q Nt Nq | D kind.  Floating point (CHECKED), one process."""
import sys,time,os; sys.dont_write_bytecode=True; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from nested import *
t0=time.time(); mode=sys.argv[1]; uni=-11*np.log(2)/3/np.pi**2; six=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]; lab=lambda m,q:'%d%d'%(min(m,q),max(m,q))
el=lambda:' %.0f s'%(time.time()-t0)
if mode=='A':
    C=Chain(4,[0,1]); a=C.shift([1],0,4,4,sym=False)[1]; b=C.shift([1],0,4,4)[1]; print('reflection symmetry of the momentum sum: %.10f %.10f'%(a[0],b[0]),'PASS' if abs(a[0]-b[0])<1e-9 else 'FAIL')
    print('A. shift / classical coefficient after n sub-steps in the order 0,1,2,3 (Nt = 6, Nq = 12); plane: value (classical coefficient)')
    for n in (1,2,3,4):
        C=Chain(4,range(n)); r=[(lab(m,q),v) for q,ps in ((0,[1,2,3]),(1,[2,3]),(2,[3])) for m,v in C.shift(ps,q,6,12).items()]
        print(' n=%d, %2d variables:'%(n,C.n),'  '.join('%s: %7.4f (%.3f)'%(l,v[0]/v[1],v[1]) for l,v in r),flush=True)
if mode=='B':
    for od,rest in (([0,1,2,3],1),([2,0,3,1],0)):
        C=Chain(4,od)
        for Nt,Nq in ((6,12),(8,16),(8,24))[:3 if rest else 1]:
            r=[(q,m,v) for q,ps in ((0,[1,2,3]),(1,[0,2,3]),(2,[3]),(3,[2])) for m,v in C.shift(ps,q,Nt,Nq).items()]
            print('B. order',od,'Nt=%d Nq=%d'%(Nt,Nq),'  '.join('A_%d(y_%d): %.5f'%(m,q,v[0]) for q,m,v in r),' value at p=0: %.1e'%r[0][2][2],el(),flush=True)
if mode=='C':
    q,Nt,Nq=map(int,sys.argv[2:5]); ps={0:[1,2,3],1:[2,3],2:[3],3:[2]}[q]
    for n in (1,2): r=Chain(4,[0,1,2,3]*n).shift(ps,q,Nt,Nq); print('C. %d complete steps, Nt=%d Nq=%d:'%(n,Nt,Nq),'  '.join('%s: %.5f'%(lab(m,q),v[0]) for m,v in r.items()),' classical %.5f, value at p=0 %.1e'%(list(r.values())[0][1:]),' universal per step %.5f'%uni,el(),flush=True)
if mode=='D':
    n,q,Nt,Nq=map(int,sys.argv[2:6]); h=.1; ps={0:[1,2,3],1:[2,3],2:[3]}[q]
    for kind,a in (('rescaling',{'01':1,'02':0,'03':0,'12':0,'13':0,'23':-1}),('Weyl type',{'01':1,'23':1,'02':-1,'13':-1,'03':0,'12':0})):
        r=[Chain(4,[0,1,2,3]*n,w={p:1+sg*h*a[lab(*p)] for p in six}).shift(ps,q,Nt,Nq) for sg in (1,-1)]
        print('D. %s, %d steps, Nt=%d Nq=%d: d(shift)/d(eps):'%(kind,n,Nt,Nq),'  '.join('%s (eps %+d): %.4f'%(lab(m,q),a[lab(m,q)],(r[0][m][0]-r[1][m][0])/2/h) for m in ps),el(),flush=True)
if mode=='E':                # finite-size study, plane 23 (polarisation 3, momentum along 2), two complete steps; long sums in parts kept in a scratch file
    import pickle
    Nt,Nq,i,n=map(int,sys.argv[2:6]); fn=sys.argv[6] if len(sys.argv)>6 else None; C=Chain(4,[0,1,2,3]*2)
    if n==1: v=C.shift([3],2,Nt,Nq)[3]
    else:
        L=pickle.load(open(fn,'rb')) if i else []; L.append(C.shift([3],2,Nt,Nq,part=(i,n))); pickle.dump(L,open(fn,'wb'))
        if i<n-1: sys.exit()
        v=C.shift([3],2,Nt,Nq,raw=L)[3]
    u=Chain(4,[0,1,2,3]).shift([3],2,Nt,Nq)[3]; print('E. Nt=%d Nq=%2d: one step %.5f, two steps %.5f, difference %.5f (p=0: %.1e)'%(Nt,Nq,u[0],v[0],v[0]-u[0],v[2]),el())
