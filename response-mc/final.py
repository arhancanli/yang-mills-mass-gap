"""Final table: response of every term at fixed P, mean of the fits with 2 and 3 coefficients (T=2: 3 coefficients, the fit with 2 is excluded), error = statistical (+) half the difference
of the two fits; sizes and tolerances.   final.py CODEDIR DATADIR"""
import sys; sys.path.insert(0,sys.argv[1]); from common import *
import io,contextlib
src=open(sys.argv[1]+"/analyse.py").read(); a=src.index("from scipy.special"); b=src.index("for T in (2,3,4):"); 
exec(src[a:b])
LOG=np.log(0.058/0.03);FIN={}
for T in (2,3,4):
    ps=runs(D,T);b=np.array([p['b'] for p in ps]);n=len(ps);y16=np.concatenate([p['R'] for p in ps]);K16=bigcov(ps,np.eye(16));A16=np.linalg.cholesky(K16+1e-12*np.trace(K16)/len(K16)*np.eye(len(K16)))
    W1=np.linalg.inv(np.linalg.cholesky(bigcov(ps,S[None,:])));L=[l.split() for l in open(D+"/ref_%d"%T)];M={}
    for nm in ("SITE","LINK"):
        M[nm]=np.zeros((16,16))
        for i,z in enumerate([l for l in L if l and l[0]==nm]): M[nm][i,:i+1]=np.array(z[1:],float);M[nm][:i+1,i]=M[nm][i,:i+1]
    ns=(3,) if T==2 else (2,3);res={}
    for nc in ns:
        def one(Y,WWs={}):
            c=fitP(T,ps,nc,W1,Y@S)[0];o=[]
            try: bt=[brentq(lambda x:P_(T,c,x)-t,0.8,2.6) for t in TG]
            except Exception: return None
            for nm,cv,ho in TERMS:
                if nm==TERMS[0][0]: o.append([dP(T,c,x)/t for x,t in zip(bt,TG)]);continue
                if nm not in WWs: WWs[nm]=np.linalg.inv(np.linalg.cholesky(bigcov(ps,np.array([S,cv]))))
                m=dP(T,c,b);d=Y@cv;b0=bt[2];deg=2 if T==2 else 1
                # ratio polynomial: linear least squares at fixed P fit, using the noise that is not shared with the plaquette
                X=np.zeros((2*n,deg+1));Z=np.zeros(2*n)
                for j in range(deg+1): X[1::2,j]=m*(b-b0)**j
                Z[0::2]=Y@S-m;Z[1::2]=d;q=np.linalg.lstsq(WWs[nm]@X,WWs[nm]@Z,rcond=None)[0]
                o.append([dP(T,c,x)/t*np.polyval(q[::-1],x-b0) for x,t in zip(bt,TG)])
            return np.array(o),np.array(bt)
        v=one(y16.reshape(n,16));sm=[one((y16+A16@rng.normal(size=16*n)).reshape(n,16)) for _ in range(100)];sm=[s for s in sm if s is not None]
        hw=lambda k:np.ptp(np.percentile([s[k] for s in sm],[16,84],axis=0),0)/2 # half width of the central 68 per cent
        res[nc]=(v[0],hw(0),v[1],hw(1))
    val=np.mean([res[k][0] for k in ns],0);err=np.sqrt(np.max([res[k][1]**2 for k in ns],0)+(np.ptp([res[k][0] for k in ns],0)/2)**2)
    bb=np.mean([res[k][2] for k in ns],0);be=np.sqrt(np.max([res[k][3]**2 for k in ns],0)+(np.ptp([res[k][2] for k in ns],0)/2)**2)
    print("\nT=%d runs %d   b at P=0.03, 0.06, 0.3, 1: "%(T,n)+" ".join("%.3f(%.3f)"%z for z in zip(bb,be)))
    print(" term | d log P/dk at P=0.03, 0.06, 0.3, 1 | site rms, one-link rms, half osc | at P=0.3: C per half osc, relative to plaquette | tolerance at P=0.3 value: rms, sup, one-link"+(" | same with C at P=0.03" if T==2 else ""))
    for i,(nm,cv,ho) in enumerate(TERMS):
        s,l=np.sqrt(cv@M["SITE"]@cv),np.sqrt(cv@M["LINK"]@cv);v,e=val[i],err[i];r=e[2]/abs(v[2]);t=LOG/abs(v[2])
        z=" %-23s| %s | %.2f %.2f %g | %.2f %.1f | %.3f %.3f %.4f (+-%d%%)"%(nm," ".join("%.1f(%.1f)"%q for q in zip(v,e)),s,l,ho,v[2]/ho,v[2]/ho/(val[0][2]/6),t*s,t*ho,t*l,round(100*r))
        if T==2: t=LOG/abs(v[0]);z+=" | %.3f %.3f %.4f (+-%d%%)"%(t*s,t*ho,t*l,round(100*e[0]/abs(v[0])))
        print(z)
    FIN[T]=(val,err)
print("\ngrowth of d log P/dk at fixed P: effective power of T between T=2 and 3, 3 and 4")
for k,t in ((2,0.3),(3,1.0)):
    for i in (0,1,2,3,6,9,11):
        f=lambda x,y,a,b:"%.1f(%.1f)"%(np.log(FIN[y][0][i][k]/FIN[x][0][i][k])/np.log(y/x),np.hypot(FIN[y][1][i][k]/FIN[y][0][i][k],FIN[x][1][i][k]/FIN[x][0][i][k])/np.log(y/x))
        print(" P=%g %-23s %s %s"%(t,TERMS[i][0],f(2,3,0,0),f(3,4,0,0)))
