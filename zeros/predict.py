# (A) zeros predicted by "vacuum + one winding object": 4D: 1+6*eta(i)^-4 s/(2 pi) e^-s=0, s=sigma n^2 ; 2D O(4): 1+(8/pi) x K1(x)=0, x=m n
# (B) mapped to b with interpolated lengths; (C) hierarchical model: string tension at complex b, boundary Re sigma=0; (D) second program for one zero, with a planted error
import numpy as np, mpmath as mp, sys, os
from scipy.special import kv
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import mk
def solve(f,re,im):
    v=np.array([[f(x+1j*y) for y in im] for x in re]); import rw
    out=[]
    for z in rw.wind(v,re,im):
        for _ in range(60):
            h=1e-6; s=f(z)*2*h/(f(z+h)-f(z-h)); z-=s*min(1,.05/abs(s))
        if all(abs(z-o)>1e-4 for o in out): out.append(z)
    return sorted(out,key=abs)
eta4=(float(mp.gamma(0.25)/(2*mp.pi**0.75)))**-4; c4=6*eta4/(2*np.pi)
S=solve(lambda s:np.exp(s-3)+c4*s*np.exp(-3),np.linspace(.05,8,60),np.linspace(.5,45,200))
print("A 4D sheet zeros: coefficient %.3f; n sqrt(sigma)=|s|^.5 and angle phi=arg(s)/2 (deg):"%c4,[(round(abs(s)**.5,2),round(np.degrees(np.angle(s))/2,1)) for s in S[:7]])
Xz=solve(lambda x:np.exp(x)*(1+8/np.pi*x*kv(1,x)),np.linspace(.05,6,60),np.linspace(.3,25,150))
print("A 2D O(4) particle zeros: |x|, angle (deg):",[(round(abs(x),2),round(np.degrees(np.angle(x)),1)) for x in Xz[:6]])
# lengths
bs=np.array([2.2,2.3,2.4,2.5,2.6]); sg=np.array([.4690,.3690,.2660,.1870,.1360])   # a sqrt(sigma), SU(2), from memory of the published tables: SECOND-HAND
p4=np.polyfit(bs-2.35,np.log(sg),2)
bx=np.array([.9,1.1,1.3,1.5,1.7]); xi=np.array([.8666,1.2028,1.6445,2.3182,3.7029]); p2=np.polyfit(bx-1.3,-np.log(xi),3)
def inv(p,b0,target,z):
    for _ in range(200):
        s=(np.polyval(p,z-b0)-target)/np.polyval(np.polyder(p),z-b0); z-=s*min(1,.05/abs(s))
    return z
print("B local C=-d log(a sqrt sigma)/db at Re b=2.2, 2.31: %.2f %.2f"%tuple(-np.polyval(np.polyder(p4),q-2.35) for q in (2.2,2.31)))
for n in (4,6,8): print("B 4D n=%d predicted zeros b:"%n,["%.3f%+.3fi"%(q.real,q.imag) for q in [inv(p4,2.35,np.log(np.conj(z))/2-np.log(n),2.25+.1j) for z in S[:3]]])
for n in (3,4,5,6,8): print("B 2D O(4) n=%d predicted zeros b:"%n,[complex(np.round(inv(p2,1.3,np.log(np.conj(x))-np.log(n),1.3+.5j),3)) for x in Xz[:2]])
# C
def sigma(b,p,K):
    r=mk.run(b,K,p)[K][1]; c=p*np.log(p)/(p-1); return (-np.log(r)-c)/float(p)**K   # fixed point of L -> p(L-log p)
for name,p,dim in (("d=4 gauge",4,2),("d=2 spin",2,1)):
    print("C",name,"scale dimension",dim)
    K=20 if p==4 else 32; C=2.735 if p==4 else 4.05
    grid=np.arange(3.2,3.2+np.log(2)/C,0.01); ys=np.arange(0.2,0.6,0.004); first=[]
    for br in grid:
        r=np.abs(mk.run(br+1j*ys,K,p)[K][1]); bad=np.where(~(r<1e-3))[0]; first.append(ys[bad[0]] if len(bad) else np.nan)
    first=np.array(first); i=np.nanargmin(first)
    print("  one period of Re b from 3.2: lowest point outside the basin of confinement: Re b=%.2f, y=%.3f; pi/(2 dim C)=%.4f, angle dim*C*y=%.1f deg"%(grid[i],first[i],np.pi/(2*dim*C),np.degrees(dim*C*first[i])))
    for br in (3.2,3.4):
        k=next(k for k in range(1,K+1) if mk.run(br,k,p)[k][1][0].real<0.01); s0=sigma(br,p,k)[0].real; yy=np.array((.05,.1,.15,.2,.25)); 
        lnr=np.array([sigma(br+1j*y,p,k)[0] for y in yy])/s0
        print("  Re b=%.1f: Re of mass scale(b+iy)/(b) at y=.05...25:"%br,np.round(lnr.real,3)," cos(dim C y):",np.round(np.cos(dim*C*yy),3))
# D independent program: characters multiplied by the Clebsch-Gordan rule, Bessel start, 40 digits, argument principle on a small circle
mp.mp.dps=40
def Zlev(b,k,p=4,J=46):
    a=[(j+1)*2*mp.besseli(j+1,b)/b for j in range(J)]
    def mul(x,y):
        o=[mp.mpc(0)]*J
        for i,u in enumerate(x):
            if abs(u)<1e-45: continue
            for j,v in enumerate(y):
                if abs(v)<1e-45: continue
                for l in range(abs(i-j),min(i+j,J-1)+1,2): o[l]+=u*v
        return o
    for q in range(k+1):
        g=mul(a,a); g=mul(g,g) if p==4 else mul(g,a) if p==3 else g
        if q==k: return g[0]/abs(sum(abs(t) for t in g))
        a=[(j+1)*(g[j]/g[0]/(j+1))**4 for j in range(J)]
z=mk.newton(lambda b:mk.run(b,3,4)[3][2],0.900+0.318j); print("D level-3 zero from mk.py:",z)
for p,lab in ((4,"second program"),(3,"planted error (power 3)")):
    v=[Zlev(mp.mpc(z)+mp.mpf('1e-3')*mp.expjpi(mp.mpf(2*i)/8),3,p,30) for i in range(8)]
    print("  ",lab,": winding number on |b-z|=1e-3:",mp.nstr(sum(mp.arg(v[(i+1)%8]/v[i]) for i in range(8))/(2*mp.pi),6))
