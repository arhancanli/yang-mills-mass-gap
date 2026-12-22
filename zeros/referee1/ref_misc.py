import numpy as np, sys, os, time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from ref_mk import *
from scipy.special import ive, gamma
t0=time.time()
C0=3*np.pi**2/11; print("C0 %.4f  pi/(4C0) %.4f  pi/(2C0) %.4f"%(C0,np.pi/4/C0,np.pi/2/C0))
for D in (1,2,4,6): print(" D=%d: allowed exponent %.3f; exponent forced by w<=pi/(4C0): >= %.3f; w needed %.4f (%.1f deg), flux only %.4f"%(D,(1+D/4)*C0,2*C0,np.pi/2/C0/(1+D/4),90/(1+D/4),np.pi/4/C0/(1+D/4)))
# one-tube formula 1 + c s e^{-s}=0 against its own completion exp(c s e^{-s}) (ideal gas of tubes)
c=6*(gamma(.25)/(2*np.pi**.75))**-4/(2*np.pi); f=lambda s:1+c*s*np.exp(-s); z=set()
for x in np.arange(.3,25,.4):
    for y in np.arange(.3,45,.7):
        s=x+1j*y
        for _ in range(60):
            h=f(s)/(c*np.exp(-s)*(1-s)); s-=h*min(1,.5/abs(h))
            if abs(h)<1e-12: break
        if abs(f(s))<1e-9 and s.imag>0: z.add(complex(np.round(s,6)))
z=sorted(z,key=abs)[:4]; print("one-tube formula, coefficient %.3f: n sqrt(sigma), angle:"%c," ".join("%.2f/%.1f"%(abs(s)**.5,np.degrees(np.angle(s))/2) for s in z)," ; adding K^2/2: 1+K+K^2/2 at these points = 1/2; exp(K) has no zero")
# tube-limit flux bound in 2D SU(2): log(I1/I2)(b) >= log coth(pi b/4h) for a strip on which |I_k|<|I_1|, k>=2
h=2.5; X,Y=np.meshgrid(np.linspace(-20,20,801),np.linspace(0,h,51)); B=(X+1j*Y).ravel(); B=B[np.abs(B)>1e-9]
r=max(np.abs(ive(k,B)/ive(1,B)).max() for k in range(2,8)); print("2D SU(2) strip h=2.5: max_k |I_k/I_1| = %.4f (<1: dominance)"%r," sigma/bound at b=0.1,1,3,6:",[round(float(np.log(ive(1,b)/ive(2,b))/np.log(1/np.tanh(np.pi*b/4/h))),3) for b in (.1,1,3,6)])
# 2D SU(2) torus zeros, full and neutral (odd k) sums, in t: angle of sigma
def zt(ks,z0):
    g=lambda t:sum(np.exp(-t*(k*k-1)) for k in ks)
    for _ in range(60): z0=z0-g(z0)*2e-7/(g(z0+1e-7)-g(z0-1e-7))
    return z0
a=zt(range(1,40),1.12*np.exp(1j*np.radians(82.9))); q=zt(range(1,40,2),.4j+.03); print("2D: full sum first zero |t|=%.3f at %.1f deg; neutral sum zero t=%s, %.1f deg"%(abs(a),np.degrees(np.angle(a)),np.round(q,4),np.degrees(np.angle(q))))
# hierarchical model, larger n: how low do zeros come
for K in (14,15,16,17): print("MK n=2^%d, Re b 2.90..3.16, zeros with .02<Im b<y:"%K," ".join("%.4f:%d"%(y,round(count(K,(2.90,3.16,0.02,y),which=("Z",))[0]["Z"])) for y in (.2600,.2650,.2675,.2700)),"%.0fs"%(time.time()-t0),flush=True)
z=lowest(15,(2.90,3.16,.02,.2705),"Z"); print("n=2^15 lowest:",[complex(np.round(v,5)) for v in z[:3]])
b=np.array([2.9,3.0,3.1,3.2]); 
a1=lambda b,K:-np.log(chain(b,K)[0][:,1].real)
print("slope C of the tension at b=2.9..3.2:",np.round(-(np.log(a1(b+.12675,14))-np.log(a1(b-.12675,14)))/.2535/2,3))
# joint 4^4 zero from the lane's three runs, own combination (average of Z_i(b)/Z_i(2.20) weighted by sweeps)
R=[]
for g,b0,w in (("g4_4a",2.19,.9),("g4_4b",2.19,.64),("g4_4c",2.21,.64)):
    Dt=np.loadtxt(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","h",g+".txt")); R.append((Dt[:,0],Dt[:,1:],b0,w))
def Zj(b,skip=(None,None)):
    t=0
    for i,(E,H,b0,w) in enumerate(R):
        hh=H.sum(1)-(H[:,skip[1]] if skip[0]==i else 0); t+=w*(hh*np.exp((b-b0)*(E-880))).sum()/(hh*np.exp((2.20-b0)*(E-880))).sum()
    return t
def root(sk):
    z=2.204+.135j
    for _ in range(60):
        s=Zj(z,sk)*2e-6/(Zj(z+1e-6,sk)-Zj(z-1e-6,sk)); z-=s*min(1,.01/abs(s))
    return z
z=root((None,None)); v=0
for i in range(3):
    j=np.array([root((i,k)) for k in range(12)]); v+=11/12*np.array([((j.real-j.real.mean())**2).sum(),((j.imag-j.imag.mean())**2).sum()])
print("4^4 joint, own combination: %.4f(%.4f)%+.4f(%.4f)i"%(z.real,v[0]**.5,z.imag,v[1]**.5)," %.0fs"%(time.time()-t0))
