# Referee 1 checks for PAPER.md. Floating point (mpmath/numpy), illustrations, not proofs.
import math, random
import numpy as np
random.seed(1)
def sec(t): print("\n["+t+"]")

sec("A  Lemma 3.1 constants")
def s_of_P(P):
    y=math.expm1(P); return y/(1+math.sqrt(1-y*y))      # 2t/(1+t^2)=y, smaller root
s=s_of_P(1/46); g=0.01095
print("s = %.8f  90 s = %.8f  e^-g = %.8f  sharp rate -log(90 s) = %.8f"%(s,90*s,math.exp(-g),-math.log(90*s)))
def step(u): return 2*u*(1+2*u)
def chain(s0):
    v=[s0]
    for _ in range(3): v.append(step(v[-1]))
    return v
print("sides 2->4, three times, from 1/90:",["%.5f"%x for x in chain(1/90)],"closing factor",round((chain(1/90)[3])**2*90**2,3),"<= 90")
print("k=7: P <= %.5f, 1/108 = %.5f; k=6: %.5f (planted, too large)"%(math.exp(-g*2**7)/45,1/108,math.exp(-g*2**6)/45))
for k in (9,10): print("k=%d: D <= %.3e   2^-13 = %.3e  1/6912 = %.3e"%(k,2431/2025*math.exp(-g*2**k),2**-13,1/6912))
print("planted threshold 1/45: s = %.6f > 1/90 = %.6f ->"%(s_of_P(1/45),1/90), "closes" if s_of_P(1/45)<=1/90 else "does not close")
kk=0
while 2**kk*(-math.log(90*s)-g)<math.log(2401): kk+=1
print("the term log(2401)/L_k is absorbed by the rounding of gamma from k =",kk)

sec("B  a gap in lambda_2/lambda_1 on every box does not bound the trace (T>=0, symmetric sides)")
def F(n,lg,r):   # log Z = sum_i V/n_i log(1+g r^{n_i})
    V=math.prod(n); return sum(V/m*np.logaddexp(0,lg+m*math.log(r)) for m in n)
r=math.exp(-1.0)
for X in (2,4,8):
    b=1.0; lg=b*X**3
    n=int(lg)//2                   # coarse side; fine side n X
    D=16*F([n]*4,lg,r)-F([2*n]*4,lg,r)
    far=int(lg)*4
    print("X=%d: ratio per fine step e^(-1/X) on all boxes; D at fine side %d = %.3e; at fine side %d = %.1e"%(X,n*X,D,far*X,16*F([far]*4,lg,r)-F([2*far]*4,lg,r)))

sec("C  sum aa_i/r_i of condition S34: which r?")
b1=88/(24*math.pi**2); B=1e15
for name,rad in (("disk radius bh^(1-1/50)",lambda x:x**0.98),("localisation radius (log bh)^2",lambda x:math.log(x)**2)):
    out=[]
    for e in (4,8,12,16,20,24):
        M=10.0**e; # integral over m of aa/r, aa = bh^(-0.09), bh = B + b1 log 3 m
        t=np.linspace(0,math.log1p(M),200001); m=np.expm1(t); bh=B+b1*math.log(3)*m
        f=bh**(-0.09)/np.array(rad(bh) if "disk" in name else np.log(bh)**2)*(1+m)
        out.append("%.2e"%np.trapezoid(f,t))
    print(name,": partial sums to 10^4,8,..,24:",out)

sec("D  depth dependence of the metric, d=4, L=3, J=4 (kappa=1): N=K+1 against K")
L=3;J=4
def filt2(p,n,star=True):   # per coordinate: |b|^2 and (b T)(b T)* or, planted, (b T)^2 e^{-ip}, on aliases of M=3^n
    M=L**n; l=np.arange(-(M-1)//2,(M-1)//2+1); k=(p+2*np.pi*l)/M
    def Bx(h): 
        with np.errstate(invalid="ignore",divide="ignore"):
            v=np.sin(h*k/2)/(h*np.sin(k/2))
        return np.where(np.abs(np.sin(k/2))<1e-14,1.0,v)
    b=Bx(M)**J if n else np.ones(1)
    T=M*Bx(M)*np.exp(1j*(M-1)*k/2) if n else np.ones(1)
    bb=b*b; tt=(np.abs(T)**2 if star else T*T*np.exp(-1j*p))
    return k,bb.astype(complex),bb*tt
xt,wt=np.polynomial.legendre.leggauss(240)
def G(p,n,star=True):
    M=L**n; out=[]
    D=[filt2(pi,n,star) for pi in p]
    dmin=sum(4*math.sin(pi/2/M)**2 for pi in p)
    lo,hi=math.log(1e-9),math.log(60/dmin); t=np.exp((hi-lo)/2*xt+(hi+lo)/2); w=wt*(hi-lo)/2*t
    E=[np.exp(-np.outer(t,4*np.sin(d[0]/2)**2)) for d in D]
    a=[e@d[1] for e,d in zip(E,D)]; c=[e@d[2] for e,d in zip(E,D)]
    for i in range(4):
        pr=np.ones(len(t),complex)
        for j in range(4): pr=pr*(c[j] if j==i else a[j])
        g=(w*pr).sum()/M**4
        # head of the t-integral, [0,1e-9], is below 1e-9 relative here
        for rr in range(n):
            q=[filt2(pi,rr,star) for pi in p]; pr2=1
            for j in range(4): pr2=pr2*(q[j][2].sum() if j==i else q[j][1].sum())
            g+=pr2/L**(4*rr)
        out.append(g)
    return np.array(out),M*M*sum(4*math.sin(pi/2/M)**2 for pi in p)
def H(p,n,star=True):
    g,sm=G(p,n,star); gh=sm*g; q2=np.array([4*math.sin(pi/2)**2 for pi in p]); h=(q2/gh).sum()/sm
    return np.array([1/(gh[i]*gh[j]*h) for i in range(4) for j in range(i)])
for star,name in ((True,"line filter times its adjoint"),(False,"planted: adjoint left out, odd phase stays")):
    for p in ([1.1,-0.7,0.4,2.0],[3.0,2.9,2.8,-3.1]):
        v=[H(p,n,star) for n in range(1,7)]; d=[np.abs(v[i+1]-v[i]).max() for i in range(5)]
        print(name,p,"|dH|:"," ".join("%.1e"%x for x in d)," ratios:"," ".join("%.2f"%(d[i]/d[i+1]) for i in range(4)))

sec("E  recursion of Prop. 5.2 with equality, constants at their caps; ratio u_q / (bh_K^(1/4) x^(2-eta))")
def rec(eta,DJexp,depth,L=3.0,B=1e16,nu=0.01):
    b=b1; lx=0.0; bhK=B+b*depth*math.log(L); DJ=L**DJexp; st=B**nu
    u3=u4=st; u2=st; worst=0
    for i in range(depth):
        x=L**(-i); e=st*(1+i)*x*x
        n3=DJ*(e+u3/L**2); n4=DJ*(e+u3/L**2+n3+u4/L**4); n2=DJ*u2/L**2+st*(e*st+u3+u4)
        u3,u4,u2=n3,n4,n2; x/=L
        worst=max(worst,max(u3,u4,u2)/(bhK**0.25*x**(2-eta)))
    return worst
for eta in (0.25,0.1): print("eta=%.2f, D_J = L^(eta/2):"%eta,["%.2e"%rec(eta,eta/2,d) for d in (20,60,150,300)])
print("planted D_J = L^(2 eta), eta=0.25 (s2 violated):",["%.2e"%rec(0.25,0.5,d) for d in (20,60,150,300)])
print("\nRESULT done")
