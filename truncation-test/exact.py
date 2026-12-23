"""P of the exact block theory = P of the Wilson action on the fine boxes, as a function of the fine coupling b.
P(b) = P0 + integral of a cubic spline through the measured slopes dP/db; errors by 2000 Gaussian copies of slopes and P0."""
from an import *; from scipy.interpolate import CubicSpline,PchipInterpolator
START={'C':(2.1,0.03,0.02),'C3':(2.3,0.08,0.05),'I':(1.9,0.0,0.02),'VW2':(1.75,0.67,0.04)}   # P0: C, C3 from EVIDENCE (b*(4) = 2.08(7), b*(6) = 2.257(17), growth 20 to 25 per unit of b)
# further slopes for T = 4: independent runs of another program (evidence/run_a.log; four runs at 2.2 combined); at 2.1 the growth law 20 P0, noise of the direct value would be +- 2.4
EXTRA={'C':((2.1,0.6,0.4),(2.2,4.32,1.07),(2.24,9.83,2.26),(2.28,24.12,2.56))}
class Exact:
    def __init__(s,W,fam,ncopy=2000,seed=1):
        bs=sorted({float(re.search(rf'/{fam}_([\d.]+)_s0',f).group(1)) for f in glob.glob(f'{W}/out/{fam}_*_s0.txt') if os.path.exists(f.replace('_s0','_s1'))})
        b0,p0,e0=START[fam]; bs=[b for b in bs if b>=b0-1e-9]; s.fam=fam; s.sl=[]
        for b in bs: a=slope(W,f'{fam}_{b}'); s.sl.append((b,a[0]/b,a[1]/b,min(float(a[2]['neff']),float(a[3]['neff']))))
        for b,y,e in EXTRA.get(fam,()):
            o=[i for i,z in enumerate(s.sl) if abs(z[0]-b)<1e-9]
            if o: z=s.sl[o[0]]; w1,w2=1/z[2]**2,1/e**2; s.sl[o[0]]=(b,(w1*z[1]+w2*y)/(w1+w2),(w1+w2)**-.5,z[3])
            else: s.sl.append((b,y,e,0))
        s.sl.sort(); bs=[z[0] for z in s.sl]
        rng=np.random.default_rng(seed); m=np.array([x[1] for x in s.sl]); e=np.array([x[2] for x in s.sl]); x=np.array(bs)
        if x[0]>b0+1e-9: x=np.r_[b0,x]; g0=20*p0; m=np.r_[g0,m]; e=np.r_[0.7*g0,e]
        s.g=np.linspace(x[0],x[-1],1501); h=s.g[1]-s.g[0]; s.V=[]; s.S=[]; s.b0=b0
        for kind in (CubicSpline,PchipInterpolator):
            Z=np.r_[m[None],m+e*rng.standard_normal((ncopy,len(m)))]; y=kind(x,Z,axis=1)(s.g); q=np.r_[p0,p0+e0*rng.standard_normal(ncopy)]
            s.S.append(y); s.V.append(q[:,None]+np.c_[np.zeros(len(Z)),np.cumsum((y[:,1:]+y[:,:-1])*h/2,axis=1)])
    def at(s,b,k=0): v=[np.interp(b,s.g,r) for r in s.V[k][::4]]; return np.interp(b,s.g,s.V[k][0]),np.std(v[1:])
    def dat(s,b,k=0): v=[np.interp(b,s.g,r) for r in s.S[k][::4]]; return np.interp(b,s.g,s.S[k][0]),np.std(v[1:])
    def inv(s,p,e,k=0,seed=2):
        rng=np.random.default_rng(seed)
        def one(r,q): i=np.where((r[:-1]<=q)&(r[1:]>q))[0]; return s.g[i[-1]] if len(i) else (s.g[0] if q<=r[0] else np.nan)
        c=one(s.V[k][0],p); z=np.array([one(r,p+e*rng.standard_normal()) for r in s.V[k][1:]]); return c,(np.nanpercentile(z,84)-np.nanpercentile(z,16))/2,np.isnan(z).mean()
