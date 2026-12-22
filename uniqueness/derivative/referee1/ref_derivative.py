"""Referee's own checks for DERIVATIVE.md.  Floating point / mpmath, sanity checks, not proofs.
A  formula (3.2): one component with a Gaussian coordinate, one frozen U(1)-type link, a clipped required product, a classical factor,
   an unscaled factor and a ratio factor; quadrature on a grid fixed in x.  Planted: thresholds fixed in Z; frozen power omitted.
B  direct plaquette in the base reset: size of the clipping discrepancy, against t'^2 (as written in Step 3 (iv)) and t'+t'^2 [p.188].
C  Lemma 3.3': random graph recursions satisfying (1.3), with additive step differences bounded by Lam*Om; planted: K_{m-1}<1.
D  bookkeeping of (4.2): sum_j j X_j^(D+4)(U_j+theta_j) <= const * sum_i i^2 X_i^(D+5) exp(-R X_i/(K bh_i)), constant stable in N, R.
"""
import numpy as np, time
t0=time.time()
rng=np.random.default_rng(20261222)
# ---------- A
xg,wg=np.polynomial.legendre.leggauss(1600)
thg=np.linspace(-np.pi,np.pi,1200,endpoint=False); wth=2*np.pi/1200/(2*np.pi)
def bump(s):               # smooth cut: 1 for s<=1, 0 for s>=4
    s=np.clip((s-1)/3,0,1)
    f=lambda y: np.where(y>0,np.exp(-1/np.maximum(y,1e-300)),0)
    return f(1-s)/(f(1-s)+f(s))
def pieces(u,mode):
    t=0.22; C=0.8; abar=0.03; dG=3   # run 1 had t=0.55: u*t^3 up to 30, outside the small regime of the text, overflow
    X=2.2*t; x=xg*X; w=wg*X
    if mode=='Z': tt=t*np.sqrt(60.)/np.sqrt(u)   # planted: threshold fixed in Z=x*sqrt(u)
    else: tt=t
    a=abar+x
    A,T=np.meshgrid(x,thg,indexing='ij'); aa=abar+A
    r=2*np.abs(np.sin((T+aa)/2))                    # chord of a "plaquette" using the frozen angle
    sd=np.where(r<=t,r**2/2,0.05*t*r)               # clipped row
    aff=0.5*(0.3*aa+0.02)**2; aff0=0.5*(0.3*abar+0.02)**2
    QB=sd-aff+aff0
    chi=bump((aa/tt)**2); large=1-bump((r/(0.2*tt))**2)
    B0=chi*large
    Fc=0.5*aa**3*(1+0.2*T**2); Fu=0.3*aa**2; q=0.01*A+0.02*A**2
    gau=np.sqrt(u/(2*np.pi*C))*np.exp(-u*A**2/(2*C))
    base=w[:,None]*wth*gau*u**(dG/2)*np.exp(-u*QB)*B0
    h3=np.exp(-u*Fc-Fu)-1; h5=np.exp(u*q)-1
    val=np.sum(base*h3*h5)
    br=(1+dG)/(2*u)-A**2/(2*C)
    der=np.sum(base*((br-QB)*h3*h5+(-Fc*np.exp(-u*Fc-Fu))*h5+h3*q*np.exp(u*q)))
    der_nofrozen=np.sum(base*((1/(2*u)-A**2/(2*C)-QB)*h3*h5+(-Fc*np.exp(-u*Fc-Fu))*h5+h3*q*np.exp(u*q)))
    # absolute bound of the insertion: 1/u * E|...| with the majorants of the table
    dom=np.sum(base*(((1+dG)/2+u*A**2/(2*C)+u*np.abs(QB))*np.abs(h3*h5)+np.abs(u*Fc)*np.exp(np.abs(u*Fc)+np.abs(Fu))*np.abs(h5)
         +np.abs(h3)*np.abs(u*q)*np.exp(np.abs(u*q))))/u
    return val,der,der_nofrozen,dom
print('A  u   rel.err(3.2)   rel.err planted(no n_F)   planted(thresholds in Z)   |der|/abs.bound   |der|*u/|val|')
for u in (40.,60.,100.,200.):
    h=u*1e-4
    dq=(pieces(u+h,'x')[0]-pieces(u-h,'x')[0])/(2*h)
    v,d,dn,dom=pieces(u,'x')
    dqZ=(pieces(u+h,'Z')[0]-pieces(u-h,'Z')[0])/(2*h); dZ=pieces(u,'Z')[1]
    print(f'  {u:5.0f}  {abs(dq-d)/abs(dq):.1e}   {abs(dq-dn)/abs(dq):.2f}   {abs(dqZ-dZ)/abs(dqZ):.2f}   {abs(d)/dom:.3f}   {abs(d)*u/abs(v):.2f}')
# ---------- B
print('B  t      sup|disc|/t^2    sup|disc|/(t+t^2)')
for t in (1e-1,1e-2,1e-3,1e-4):
    r=np.linspace(0,2,2000001); cd=1.; bc=1/17
    disc=np.where(r>t, bc*t*r, 0.)     # good set: indicator holds, clipped = unclipped up to k-chord terms; failed: only the clipped branch
    print(f'  {t:.0e}  {disc.max()/t**2:10.1f}   {disc.max()/(t+t*t):.3f}')
# ---------- C
def runC(plant=False,trials=400):
    worst=0; viol=0
    for _ in range(trials):
        M=8; n=3; k=4
        Cc=rng.uniform(1,1.5,M+1)
        # choose K backwards-compatible: K_{m-1} >= 2C(C+qK); q, eta small enough for (1.3)
        K=np.zeros(M+1); K[M]=rng.uniform(1,3); q=np.zeros(M+1); eta=np.zeros(M+1)
        for m in range(M,0,-1):
            q[m]=rng.uniform(0,1)*0.05/K[m]
            K[m-1]=max(1.,2*Cc[m]*(Cc[m]+q[m]*K[m]))*(0.02 if plant else 1.)
            eta[m]=min(0.4/(Cc[m]*(1+K[m])), max(0,(K[m-1]/(6*Cc[m]*K[m])-q[m]))/K[m-1])*rng.uniform(0,1)
        Dm=[None]+[np.diag(rng.choice([1.,3.,27.],n)) for _ in range(M)]
        nr=lambda A: np.linalg.norm(A,2)
        def unit(a,b):
            Z=rng.normal(size=(a,b)); return Z/nr(Z)
        Y1=unit(k,n)*K[M]*rng.uniform(0,1); Y2=Y1.copy(); y=0.; ok=True
        for m in range(M,0,-1):
            B=np.linalg.qr(rng.normal(size=(n,n)))[0]
            Q=unit(k,k)*q[m]*0.5; b1=unit(n,n)*eta[m]*0.5; b2=unit(n,k)*eta[m]*0.5; Cm=unit(k,n)@Dm[m]*Cc[m]*0.9
            LamOm=10**rng.uniform(-9,-4)
            def pert(A): return A+unit(*A.shape)*LamOm*0.5
            Qb,b1b,b2b,Cb=pert(Q),pert(b1),pert(b2),pert(Cm)
            D1=B@Dm[m]+b1+b2@Y1; D2=B@Dm[m]+b1b+b2b@Y2
            Y1n=(Cm+Q@Y1)@np.linalg.inv(D1); Y2n=(Cb+Qb@Y2)@np.linalg.inv(D2)
            g=4*Cc[m]*(1+K[m])*LamOm
            delta=nr(D1@np.linalg.inv(D2)-np.eye(n))
            bound=y/K[m]/3+g; lhs=nr(Y1n-Y2n)/K[m-1]
            if lhs>bound*(1+1e-6)+1e-13 or delta>y/K[m]+g+1e-13: viol+=1
            worst=max(worst,lhs/bound,delta/(y/K[m]+g))
            y=nr(Y1n-Y2n); Y1,Y2=Y1n,Y2n
    return viol,worst
print('C  violations, worst ratio :',runC()); print('C  planted (cone numbers violating (1.3), K_{m-1}<1):',runC(True))
# ---------- D
print('D  ratio of the two sides of (4.2)')
for Dd in (4,8):
    out=[]
    for N in (6,12,24):
        for R in (200.,2000.):
            i=np.arange(1,N+1); X=3.0**(i-1); bh=20+0.5*np.log(X); Kk=2.
            th=bh*np.exp(-R*X/(Kk*bh)); U=np.array([3*np.sum((i*th)[j+1:]) for j in range(N)])
            L=np.sum(i*X**(Dd+4)*(7*U+th)); Rr=np.sum(i**2*X**(Dd+5)*np.exp(-R*X/(Kk*bh)))
            out.append(L/Rr if Rr>0 else np.nan)
    print('  D=',Dd,' '.join(f'{o:.2f}' for o in out))
print(f'time {time.time()-t0:.1f} s')
