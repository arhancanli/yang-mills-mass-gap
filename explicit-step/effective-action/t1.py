import sys,time; from nested import *
t=time.time()
C=Chain(4,[0]); print('n',C.n,C.nl,len(C.A))
r=C.shift([(0,1),(1,0),(1,2)],6,p0=2*np.pi/8)
for c,v in r.items(): print(c,'shift/classical %.4f'%(v[0]/v[1]),v, 'ref 0.0423, 0.0167, -0.4692')
C=Chain(2,[0]); r=C.shift([(1,0),(0,1)],12,p0=.2); print('2D one sub-step',r,'exact -0.375 at class 0.5')
C=Chain(2,[0,1]); r=C.shift([(1,0),(0,1)],12,p0=.2); print('2D full step',r,C.n)
for N in (4,6):
    C=Chain(4,[0,1,2,3]); r=C.shift([(0,1),(1,0),(0,2),(0,3),(1,2),(1,3),(2,3),(3,2)],N,p0=.3); print(N,C.n,C.nl,len(C.A)); 
    for c,v in r.items(): print(c,'%.5f %.5f %.2e'%v)
    print('%.0f s'%(time.time()-t),flush=True)
C=Chain(4,[0,1,2,3]*2); print(C.n,C.nl,len(C.A),'%.0f s'%(time.time()-t)); t=time.time(); G=C.G(np.array([.3,.4,.5,.6])); print('G %.2f'%(time.time()-t)); t=time.time(); bg=C.background(0,np.array([0,.3,0,0])); print('bg %.2f'%(time.time()-t)); t=time.time(); print(C.gam(bg,np.array([0,.3,0,0]),np.array([.3,.4,.5,.6]),G,G),'gam %.2f'%(time.time()-t))
