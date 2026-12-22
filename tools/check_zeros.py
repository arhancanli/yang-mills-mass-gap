# Floating-point checks for TOOLS.md, tool 1 (zeros -> box number). One program, not a proof.
import cmath, math
pi=math.pi
print("A. 1D Ising ring, Z_n=(2cosh b)^n+(2sinh b)^n, box number p_n=2logZ_n-logZ_2n (d=1 test)")
# zeros: tanh^n = -1 -> |tanh|=1 -> Im b = +-pi/4 exactly
for n in (4,16,64):
    ys=[]
    for k in range(n):
        z=cmath.exp(1j*pi*(2*k+1)/n)          # tanh b = z
        if abs(1-z)<1e-9 or abs(1+z)<1e-9: continue
        b=0.5*cmath.log((1+z)/(1-z)); ys.append(abs(b.imag))
    print("  n=%d zeros: |Im b|/(pi/4) in [%.12f,%.12f]"%(n,min(ys)/(pi/4),max(ys)/(pi/4)))
w=pi/4
for b in (2,4,6,8):
    t=math.tanh(b); n=1
    p=lambda n: 2*math.log1p(t**n)-math.log1p(t**(2*n))
    while p(n)>2**-13: n=int(n*1.02)+1
    one_minus_u=1-math.tanh(pi*b/(4*w))
    print("  b=%d least n passing %d ; n*(1-|psi(b)|)=%.3f ; log n / b=%.3f (harmonic exponent pi/2w=%.3f)"%(b,n,n*one_minus_u,math.log(n)/b,pi/(2*w)))
print("B. 2D SU(2) torus, Z_A(b)=sum_k (2 I_k(b)/b)^A, A=n^2: number of zeros in the sector 0<|b|<12, |arg b|<phi")
def ratio(kmax,b,N=400):
    # I_k(b) by trapezoid of exp(b cos t) cos kt (exact to machine precision for these b), scaled by e^{-b}
    M=N; e=[cmath.exp(b*(math.cos(2*pi*j/M)-1)) for j in range(M)]
    return [sum(e[j]*math.cos(2*pi*k*j/M) for j in range(M))/M for k in range(1,kmax+1)]
def F(b,A):
    I=ratio(14,b,120); r=[x/I[0] for x in I]
    return sum(x**A for x in r)               # Z_A divided by the k=1 term
def wind(A,phi,R=12.0,r0=0.05,m=700):
    pts=[r0*cmath.exp(1j*(-phi+2*phi*i/20)) for i in range(20,-1,-1)]
    pts=[(r0+(R-r0)*i/m)*cmath.exp(-1j*phi) for i in range(m+1)]+[R*cmath.exp(1j*(-phi+2*phi*i/m)) for i in range(1,m+1)]+[(R-(R-r0)*i/m)*cmath.exp(1j*phi) for i in range(1,m+1)]+pts[::1]
    s=0;v=[F(z,A) for z in pts];mx=0
    for i in range(len(v)):
        d=cmath.phase(v[(i+1)%len(v)]/v[i]); s+=d; mx=max(mx,abs(d))
    return s/(2*pi),mx
for A in (4,16):
    print("  A=%d:"%A,", ".join("phi=%.2f -> %.3f (max step %.2f)"%((ph,)+wind(A,ph)) for ph in (0.4,0.8,1.2)))
print("C. exponents for 4D SU(2), b=4/g^2")
C0=3*pi**2/11
print("  C0=3pi^2/11=%.4f ; largest possible half-width pi/(2C0)=%.4f"%(C0,pi/2/C0))
for Dd in (1,2,4):
    print("  contraction L^-%d: z<%.2f, need C0*w>%.4f rad=%.1f deg, w>%.4f, length exponent <%.4f"%(Dd,Dd/4,pi/2/(1+Dd/4),90/(1+Dd/4),pi/2/(1+Dd/4)/C0,(1+Dd/4)*C0))
print("D. two-constant step on 1D Ising, logs of |p_n| kept exactly (two earlier versions were wrong: underflow of t^n, then too few sample points near the end of the strip)")
def lp(n,b):
    x=cmath.exp(n*cmath.log(cmath.tanh(b)))
    if abs(x)<1e-5: return n*cmath.log(cmath.tanh(b)).real+math.log(abs(2-2*x))
    return math.log(abs(2*cmath.log(1+x)-cmath.log(1+x*x)))
bad=0;cnt=0;slack=[]
for n in (20,60,200,1000):
  for b in (1.0,1.5,2.0,2.5):
    wd=0.9*pi/8
    u=math.tanh(pi*b/(4*wd)); r=(1+u)/2; rho=0.3
    th=[0.0]+[sg*10**(-9+9.49*j/600) for j in range(601) for sg in (1,-1)]   # log-spaced: the maximum sits at theta~0
    circ=lambda R:[(4*wd/pi)*cmath.atanh(q*R*cmath.exp(1j*t)) for t in th if abs(t)<=pi for q in (1,-1)]
    B=max(lp(n,z) for z in circ(r)); m=max(lp(n,z) for z in circ(rho))
    om=math.log(r/u)/math.log(r/rho); l=lp(n,b); h=(1-om)*B+om*m; cnt+=1; bad+= l>h+1e-9; slack.append(h-l)
    assert om>=(1-u)/(2*math.log(1/rho))
print("  cases %d, violations %d, smallest slack in log %.3g"%(cnt,bad,min(slack)))
print("E. must-fail: theta=pi in 2D U(1), start point b=0: Z=sum_m c_m^A, c_m=sin(pi(m+1/2))/(pi(m+1/2))")
c=[math.sin(pi*(m+.5))/(pi*(m+.5)) for m in range(-2000,2000)]
for n in (2,4,8):
    Z=lambda A: sum((abs(x)/(2/pi))**A for x in c)
    print("  n=%d D(b=0)=%.4f (3 log 2 = %.4f); at theta=0 D(b=0)=0 exactly"%(n,4*math.log(Z(n*n))-math.log(Z(4*n*n)),3*math.log(2)))
