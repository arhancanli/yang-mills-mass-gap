import sys; sys.argv=[sys.argv[0],sys.argv[1],'5000']
exec(open('mk.py').read().split("if __name__")[0])
import math, time
def iterate(b,k,p=4):
    v=wil(b)
    for _ in range(k): v=step(v,p)
    return v
def logs(v):   # exponent E(theta) = -log f(theta), shifted so that the fit at small angle vanishes at 0
    L=[-x.log() for x in v]
    # value at 0 by even extrapolation from three nodes
    t=[float(x) for x in th[:3]]
    import numpy as np
    A=np.array([[1,s*s,s**4] for s in t]); y=[float(L[i]-L[0]) for i in range(3)]
    c=np.linalg.solve(A,y); return [float(L[i]-L[0])-c[0] for i in range(len(L))], c[1]
T0=time.time()
if mode=='su2':
    print('-- trajectories, b_eff per step')
    for b in (40,20,10,5,3):
        v=wil(b);o=[]
        for k in range(60):
            be=beff(coef(v)[1]);o.append(be)
            if be<0.02: break
            v=step(v,4)
        print(b,'steps',len(o)-1,'maxrad',max(float(x.rad()) for x in v),' '.join('%.3f'%x for x in o[:46]))
    print('time',time.time()-T0,flush=True)
    print('-- theories from b_K after K steps, all with b_eff = beta*; distance of -log f to the K=5 one: sup over all angles; and sup/(beta* theta^4)')
    for bs in (3,6,12,24):
        fs=[]
        for K in range(0,6):
            lo,hi=bs,bs+1.6*K+0.1
            x0,x1=bs+0.95*K,bs+1.0*K+0.05
            g=lambda x: beff(coef(iterate(x,K))[1])-bs
            y0,y1=g(x0),g(x1)
            for _ in range(6):
                if abs(y1-y0)<1e-13: break
                x2=x1-y1*(x1-x0)/(y1-y0); x0,y0,x1,y1=x1,y1,x2,g(x2)
                if abs(y1)<1e-10: break
            v=iterate(x1,K); L,c2=logs(v); fs.append((x1,L,2*c2))
        ref=fs[-1]
        for K in range(0,5):
            d=[abs(a-b) for a,b in zip(fs[K][1],ref[1])]; dd=[x/(bs*float(t)**4) for x,t in zip(d,th) if float(t)>0.3]
            print('beta*=%g K=%d start b=%.4f curvature=%.4f sup|dE|=%.3e sup/(b th^4)=%.3e'%(bs,K,fs[K][0],fs[K][2],max(d),max(dd)))
        L=ref[1]; q=[ (L[i]-ref[2]*float(t)**2/2)/(bs*float(t)**4) for i,t in enumerate(th) if float(t)>0.3]
        W=[ (bs*(1-math.cos(float(t)))-bs*float(t)**2/2)/(bs*float(t)**4) for t in th if float(t)>0.3]
        print('   curve point against pure quadratic: sup|.|/(b th^4)=%.4f ; Wilson: %.4f'%(max(map(abs,q)),max(map(abs,W))),'time %.0f'%(time.time()-T0),flush=True)
elif mode in('u1','d5'):
    p=8 if mode=='d5' else 4
    for b in ((1.5,2,3,4,6,8) if mode=='u1' else (0.5,1,1.5,2,3)):
        v=wil(b);o=[]
        for k in range(9):
            o.append(beff(coef(v)[1])); v=step(v,p)
            if o[-1]<0.02 or o[-1]>300: break
        print(mode,b,' '.join('%.4f'%x for x in o),flush=True)
