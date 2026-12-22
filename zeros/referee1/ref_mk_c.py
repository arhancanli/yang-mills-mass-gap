# robustness of the counts (contour step), and a count that does not use the argument principle globally: distinct Newton-polished zeros
import numpy as np, sys, os, time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import ref_mk as R
t0=time.time()
def cnt(K,box,step):
    x0,x1,y0,y1=box
    def fun(b):
        out=[]
        for c in np.array_split(b,max(1,len(b)//1500)):
            a,Q=R.chain(c,K); out.append(np.vstack([a.sum(1)]+Q))
        return np.hstack(out)
    w,mx=R.wind(fun,*box,step=step); W=0
    for q in w[1:]: W=16*W+4*q
    return int(round(float(W+w[0])))
print("contour step      ",(8e-4,1e-4,3e-5,1e-5))
for K,box in ((8,(1.90,2.16,.24,.34)),(9,(1.90,2.16,.24,.34)),(10,(1.90,2.16,.24,.34)),(9,(1.90,2.16,.02,.27)),(10,(1.90,2.16,.02,.27)),(11,(1.90,2.16,.02,.27)),(11,(1.90,2.16,.02,.2725)),(11,(1.90,2.16,.02,.275)),(13,(2.90,3.16,.02,.27)),(14,(2.90,3.16,.02,.26)),(14,(2.90,3.16,.02,.265)),(14,(2.90,3.16,.02,.2675)),(14,(2.90,3.16,.02,.27)),(14,(2.90,3.16,.02,.275)),(14,(2.90,3.16,.02,.28))):
    print("n=2^%d %s:"%(K,box),[cnt(K,box,s) for s in (8e-4,1e-4,3e-5,1e-5)],"%.0fs"%(time.time()-t0),flush=True)
def enum(K,box,h):   # winding of sum a_j around small cells, positive cells -> Newton -> distinct
    x=np.arange(box[0],box[1]+h,h); y=np.arange(box[2],box[3]+h,h); X,Y=np.meshgrid(x,y,indexing='ij'); f=(X+1j*Y).ravel()
    v=np.concatenate([R.chain(c,K)[0].sum(1) for c in np.array_split(f,max(1,len(f)//1500))]).reshape(X.shape); g=lambda a,b:np.angle(b/a)
    w=np.round((g(v[:-1,:-1],v[1:,:-1])+g(v[1:,:-1],v[1:,1:])+g(v[1:,1:],v[:-1,1:])+g(v[:-1,1:],v[:-1,:-1]))/(2*np.pi)); out=[]
    for i,j in zip(*np.where(w>0)):
        z=R.newton(K,x[i]+h/2+1j*(y[j]+h/2))
        if z is None or not(box[0]<=z.real<=box[1] and box[2]<=z.imag<=box[3]): continue
        if abs(R.chain([z],K)[0].sum())<1e-3 and all(abs(z-o)>1e-8 for o in out): out.append(z)
    return sorted(out,key=lambda z:z.imag)
for K,h in ((8,.0005),(9,.0005),(9,.00025)):
    o=enum(K,(1.90,2.16,.24,.34),h); print("n=2^%d distinct polished zeros, cell %.5f: %d ; lowest %s ; %.0fs"%(K,h,len(o)," ".join("%.4f%+.4fi"%(z.real,z.imag) for z in o[:5]),time.time()-t0),flush=True)
