#!/usr/bin/env python3
"""Referee checks (own code, floating point, not proofs).
A. Lemma 4: E = <k(x), Ad(U_{x,mu}) k(x+mu)> - <k(x),k(x)> on 4D SU(2) links u_mu(x) = (1/L) phi_mu((x+mu/2)/L):
   gauge invariant, E(1)=0, zero affine Hessian.  Single label ~ L^-5; label + inversion image ~ L^-6;
   image shifted by a fixed vector still ~ L^-6; PLANTED WRONG: partner = one-axis reflection (label not even in that axis) ~ L^-5.
B. Lemma 3: one-loop-type toy.  Marginal second derivative at V=1 with block noise coupling z versus z':
   the marginal is a DIFFERENT function if the second reading uses its own current coupling.
C. Lemma 5 constants, exponents, and the size of beta-bar asked by (s5)."""
import numpy as np, math
rng=np.random.default_rng(17)
s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
def ex(v):
    n=np.linalg.norm(v); I=np.eye(2,dtype=complex)
    X=1j*sum(v[a]*s[a] for a in range(3))
    return I*math.cos(n)+(math.sin(n)/n if n>1e-300 else 1.0)*X
def kk(U):
    A=(U-U.conj().T)/2
    return np.array([ (np.trace(-1j*A@s[a])/2).real for a in range(3)])
c0=rng.normal(size=(4,3)); c1=rng.normal(size=(4,4,3)); c2=rng.normal(size=(4,4,4,3)); c3=rng.normal(size=(4,3))
def phi(mu,y):   # smooth nonabelian field
    return c0[mu]+c1[mu].T@y+np.einsum('i,j,ija->a',y,y,c2[mu])+c3[mu]*math.sin(y.sum())*y[0]**2
def link(x,mu,L):
    m=x.astype(float); m[mu]+=.5
    return ex(phi(mu,m/L)/L)
E4=np.eye(4,dtype=int)
def tr(x,d,L):   # transport along signed direction d=(mu,sign)
    mu,sg=d
    return link(x,mu,L) if sg>0 else link(x-E4[mu],mu,L).conj().T
def plaq(x,d1,d2,L):
    v=lambda d:E4[d[0]]*d[1]
    m=lambda d:(d[0],-d[1])
    return tr(x,d1,L)@tr(x+v(d1),d2,L)@tr(x+v(d1)+v(d2),m(d1),L)@tr(x+v(d2),m(d2),L)
def lab(x,sg,L): # sg: signs of the four axes (a signed-axis image of one label, rooted at x)
    d=lambda mu:(mu,sg[mu])
    k0=kk(plaq(x,d(0),d(1),L)); y=x+E4[2]*sg[2]
    k1=kk(plaq(y,d(0),d(1),L)); W=tr(x,d(2),L)
    k1t=kk(W@ (1j*sum(k1[a]*s[a] for a in range(3))) @W.conj().T)
    return float(k0@k1t-k0@k0)
o=np.zeros(4,int); p=(1,1,1,1); inv=(-1,-1,-1,-1); refl=(1,1,-1,1); bad=(-1,1,1,1); sh=np.array([1,0,2,-1])
Ls=[16,32,64,128]
rows={"single label":lambda L:lab(o,p,L),"label + inversion image":lambda L:lab(o,p,L)+lab(o,inv,L),
 "same, image shifted by (1,0,2,-1)":lambda L:lab(o,p,L)+lab(sh,inv,L),"PLANTED reflection of axis 0 only":lambda L:lab(o,p,L)+lab(o,bad,L)}
for n,f in rows.items():
    v=[abs(f(L)) for L in Ls]
    print("A  %-36s exponents %s"%(n,["%.2f"%(-math.log2(v[i+1]/v[i])) for i in range(3)]))
# B: SU(2) one plaquette-free toy: fine angle u with weight exp(-z(1-cos u)(1+.3cos u)), coarse V with noise exp(-k z'(1-cos(V-u)))
def d2(z,zp,kap=1.0,n=4001):
    u=np.linspace(-np.pi,np.pi,n); h=1e-3
    def F(V): return -math.log(np.sum(np.exp(-z*(1-np.cos(u))*(1+.3*np.cos(u))-kap*zp*(1-np.cos(V-u)))))
    return (F(h)-2*F(0)+F(-h))/h**2
z=30.
print("B  d2(-log rho): noise z: %.6f  noise 1.01z: %.6f  difference/dz: %.3f (not 0: the two readings are two functions)"%(d2(z,z),d2(z,1.01*z),(d2(z,1.01*z)-d2(z,z))/(.01*z)))
# C
b1=11*8/(24*math.pi**2); C0=1/b1
print("C  C_A=8 (SU(2), b=4/g^2): C_0=%.4f  5/4: %.4f  3/2: %.4f  36pi^2/(11*8)=%.4f"%(C0,1.25*C0,1.5*C0,36*math.pi**2/88))
# (s5): varpi^2 >> d^8 B^4 log h with d ~ log h, B ~ d^9  -> power 8+36+1=45 of log h; varpi^2=exp(2 (loglog h)^2)
print("C  (s5) needs 2*loglog(h) >= 45: log h >= %.2e (constants set to 1)"%math.exp(22.5))
eta=.05
for D in (1.9,.9): 
    S=1/(1-3**-D); B=lambda A:S*(A/15)/(1-S/100); A=.5
    for _ in range(50): A=.5+B(A)/100
    print("C  Lemma 5, D=%.1f: 1/(1-3^-D)=%.3f, A=%.3f B=%.3f A+B=%.3f"%(D,S,A,B(A),A+B(A)))
print("C  Prop. 9 as printed: C_h v delta = 1 gives 1-(e-1) = %.3f < 0, so the lower bound on Z needs C_h v delta <= log 1.5"%(1-(math.e-1)))
