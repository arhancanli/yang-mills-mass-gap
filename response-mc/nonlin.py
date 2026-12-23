"""P at a changed action, first order against direct.  nonlin.py CODEDIR DATADIR : integrates the response measured AT the changed action (Simpson/trapezoid in the coefficient)"""
import sys; sys.path.insert(0,sys.argv[1]); from common import *
D=sys.argv[2]
S=TERMS[0][1];A=TERMS[3][1];E=comb("wE")
for l in open(D+"/nonlin.txt"):
    z=l.split(); T=int(z[0]);b=z[1];kind=z[2];xs=z[3].split(",");P0=float(z[4])
    ps=[];cv=A if kind=="adj" else E
    for x in xs:
        fx=float(x)
        ps.append(point(D,T,b) if fx==0 else point(D,T,b,cE=x,cM=x) if kind=="adj" else point(D,T,"%g"%(float(b)+fx),bM=b))
    x=np.array([float(q) for q in xs]);R=np.array([cv@p['R'] for p in ps]);e=np.array([np.sqrt(cv@p['C']@cv) for p in ps])
    c=np.polyfit(x,R,min(2,len(x)-1),w=1/e);I=np.polyint(c)
    g=np.random.default_rng(1);sam=[np.polyint(np.polyfit(x,R+e*(np.sqrt(1-RHO)*g.normal(size=len(e))+np.sqrt(RHO)*g.normal()),min(2,len(x)-1),w=1/e)) for i in range(400)] # equal seeds: common part RHO
    print("T=%d b=%s P0=%.4f, term %s: "%(T,b,P0,kind)+" ".join("dP/dk(%g)=%.3f(%.3f)"%(a,r,q) for a,r,q in zip(x,R,e)))
    for a in x:
        if a: d=np.polyval(I,a);ed=np.std([np.polyval(s,a) for s in sam]);print("    k=%g: P direct %.4f(%.4f) | first order in log P %.4f, in P %.4f"%(a,P0+d,ed,P0*np.exp(R[list(x).index(0)]/P0*a),P0+R[list(x).index(0)]*a))
