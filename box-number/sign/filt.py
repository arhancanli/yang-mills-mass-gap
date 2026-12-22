"""Filters for the sign. (a) one open spatial plaquette, SU(2) Wilson action, n time steps: exact transfer matrix on class functions.
(b) transverse-field Ising ring: thermal minus vacuum mean of A = -dH/db. (c) 3D O(N) at N = infinity, ordered side: rho - p and rho - 2p.
(d) 2D SU(2) Wilson action (exact): sign. Floating point, not a proof."""
import numpy as np
from scipy.special import ive
from scipy.integrate import quad
def T1(b,K=90):
    k=np.arange(K); I=ive(np.arange(2*K+2),b); u=I[1:K+1]/I[1]; c=2*(np.arange(2*K)+1)*I[1:2*K+1]/b
    W=np.array([[sum(c[abs(i-j):i+j+1:2]) if i+j+1<=2*K else c[abs(i-j)::2].sum() for j in k] for i in k])
    return u[:,None]**2*W*u[None,:]**2
def hP(b,n):
    e=np.sort(np.linalg.eigvalsh(T1(b)))[::-1]; e=np.maximum(e/e[0],0); h=lambda m: np.log1p(np.sum(e[1:]**m)); return h(n),2*h(n)-h(2*n),-np.log(e[1])
print("(a) one open plaquette: dP/db (h = 0.01 difference), and the lowest gap")
for b in (.5,1,2,4,8,16,32):
    print("  b=%-4g"%b," ".join("n=%d: %+.2e"%(n,(hP(b*1.005,n)[1]-hP(b*.995,n)[1])/(.01*b)) for n in (1,2,4,8,16)),"  gap=%.5f"%hP(b,2)[2])
def ising(L,b):
    d=2**L; s=1-2*((np.arange(d)[:,None]>>np.arange(L))&1); Z=(s*np.roll(s,1,1)).sum(1).astype(float); X=np.zeros((d,d))
    for i in range(L): X[np.arange(d),np.arange(d)^(1<<i)]+=1
    H=-X/b-b*np.diag(Z); A=-X/b**2+np.diag(Z); w,v=np.linalg.eigh(H); a=np.einsum('ij,ik,kj->j',v,A,v,optimize=True); return w,a
print("(b) Ising ring L = 8, A = -dH/db, thermal minus vacuum mean at beta = L/2, L, 2L (dual point b = 1)")
for b in (.6,.8,.95,1.,1.05,1.2,1.5):
    w,a=ising(8,b); r=[]
    for be in (4,8,16): p=np.exp(-be*(w-w[0])); r.append((p@a)/p.sum()-a[0])
    print("  b=%-5g"%b," ".join("%+.4f"%x for x in r))
def Zff(L,b,be):                                   # free fermions, log Z - be*|E0| scale, and E0
    e=lambda k: 2*np.sqrt(b*b+1/b**2-2*np.cos(k)); m=np.arange(L); a=e((2*m+1)*np.pi/L); r=e(2*m*np.pi/L); r[0]=2*(1/b-b)
    E0=-a.sum()/2; la=np.sum(be*a/2+np.log1p(np.exp(-be*a)))+be*E0; lb=np.sum(be*a/2+np.log(-np.expm1(-be*a)))+be*E0
    x=be*np.abs(r); lc=np.sum(x/2+np.log1p(np.exp(-x)))+be*E0; ld=np.sum(x[1:]/2+np.log(-np.expm1(-x[1:])))+x[0]/2+np.log(max(-np.expm1(-x[0]),1e-300))+be*E0
    return .5*(np.exp(la)+np.exp(lb)+np.exp(lc)-np.sign(r[0])*np.exp(ld))   # = sum exp(-be (E_i - E0)) = 1 + t
w,a=ising(8,1.2); print("  check free fermions against diagonalisation, L=8, b=1.2, beta=4: %.10f %.10f"%(Zff(8,1.2,4.),np.exp(-4*(w-w[0])).sum()))
g=lambda L,b,be: (np.log(Zff(L,b+1e-3,be))-np.log(Zff(L,b-1e-3,be)))/2e-3
print("  speed of the excitations is 2, so beta = L/4 is a box of length twice the inverse temperature; dh/db and dP/db, P = 2h(beta) - h(2 beta)")
for b in (.9,1.,1.05,1.1,1.2,1.3): print("  b=%-5g"%b," ".join("L=%d: %+.2e %+.2e"%(L,g(L,b,L/4),2*g(L,b,L/4)-g(L,b,L/2)) for L in (8,16,32,64)))
print("(c) 3D O(N), N = infinity, x = stiffness/T: p/T^3, (rho-2p)/T^3, (rho-p)/T^3 (units N)")
def p(T,s):
    m=2*T*np.arcsinh(.5*np.exp(-2*np.pi*s/T)); I=quad(lambda k:-k*np.log(-np.expm1(-np.hypot(k,m)/T)),0,60*T,limit=400)[0]
    return m**3/12/np.pi+m*m*s/2+T*I/2/np.pi
for s in (-.5,-.2,0,.05,.1,.2,.4):
    e=1e-4; q=p(1,s); r=(p(1+e,s)-p(1-e,s))/2/e-q; print("  x=%+.2f p=%.5f rho-2p=%+.5f rho-p=%+.5f"%(s,q,r-2*q,r-q))
print("(d) 2D SU(2) Wilson: min over b in [.1,20], n in {1,2,3,5,8} of u_b(n)-u_b(2n):",end=" ")
def u2(b,V):
    k=np.arange(60); I=ive(np.arange(63),b); c=I[1:61]; a=(I[0:60]+I[2:62])/2/c-1/b; w=(c/c[0])**V; return (w@a)/w.sum()
print("%.2e"%min(u2(b,n*n)-u2(b,4*n*n) for b in np.arange(.1,20,.1) for n in (1,2,3,5,8)))
print("RESULT filt done")
