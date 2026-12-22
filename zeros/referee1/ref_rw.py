# own re-analysis of the lane's 4^4 histograms and of own run at b=2.20
import numpy as np, os, sys
H=os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","h"); T=sys.argv[1]
def an(S,b0,name):   # S: list of (values, counts) per block
    allS=np.concatenate([s for s,_ in S]); allw=np.concatenate([w for _,w in S]); m=(allS*allw).sum()/allw.sum()
    def zb(b): return np.array([(w*np.exp((b-b0)*(s-m))).sum() for s,w in S])
    def Z(b,skip=None): v=zb(b); return v.sum() if skip is None else v.sum()-v[skip]
    out=[]
    for x,y in ((2.20,.05),(2.20,.10),(2.20,.13)):
        N=len(S); f=lambda k:abs(Z(x+1j*y,k))/Z(x,k).real; j=np.array([f(k) for k in range(N)]); out.append("%.4f(%.4f)"%(f(None),np.sqrt((N-1)/N*((j-j.mean())**2).sum())))
    def root(skip,z=2.204+0.137j):
        for _ in range(60):
            h=1e-6; s=Z(z,skip)*2*h/(Z(z+h,skip)-Z(z-h,skip)); s*=min(1,.01/abs(s)); z-=s
            if abs(s)<1e-10: return z
        return complex('nan')
    z=root(None); r=np.array([root(k) for k in range(len(S))]); N=len(S)
    circ=z+0.015*np.exp(2j*np.pi*np.arange(24)/24); B=np.array([zb(c) for c in circ]); M=B.sum(1); no=np.sqrt(N)*np.abs(B-B.mean(1)[:,None]).std(1)
    print("%-14s mean s_p %.5f | |Z|/Z at 2.20+i(.05,.10,.13): %s | zero %.4f(%.4f)%+.4f(%.4f)i, winding %.2f, min |Z|/noise %.1f"%(name,m/1536," ".join(out),z.real,np.sqrt((N-1)/N*((r.real-r.real.mean())**2).sum()),z.imag,np.sqrt((N-1)/N*((r.imag-r.imag.mean())**2).sum()),np.angle(np.roll(M,-1)/M).sum()/2/np.pi,(np.abs(M)/no).min()))
for f,b in (("g4_4a",2.19),("g4_4b",2.19),("g4_4c",2.21)):
    D=np.loadtxt(os.path.join(H,f+".txt")); an([(D[:,0],D[:,1+k]) for k in range(D.shape[1]-1)],b,"lane "+f)
x=np.fromfile(T+"/r220.bin"); an([(q,np.ones(len(q))) for q in np.array_split(x,20)],2.20,"own run")
y=np.fromfile(T+"/r05.bin")/1536; print("own b=0.5 mean s_p %.5f(%.5f), n=%d ; strong coupling I2/I1+4u^5 = %.5f"%(y.mean(),y.std()/np.sqrt(len(y)),len(y),0.123704+4*0.1237**5))
