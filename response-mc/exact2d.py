"""Check of the identity dP/dk = 2<E>_T - <E>_2T (weight exp(+k E)) on 2D SU(2), solved exactly by characters, against finite differences of P,
and check of box.c (option planar: 4 independent layers T x L) against the same exact numbers.   exact2d.py DIR b"""
import numpy as np, sys
D=sys.argv[1]; b=float(sys.argv[2]); T,L=2,4
th=(np.arange(4000)+.5)*np.pi/4000; mu=2/np.pi*np.sin(th)**2*np.pi/4000; w=np.cos(th)
def c(b,k,g=lambda w:1.0,J=40): # j-th coefficient of exp(b w + k w^2) g(w)
    return np.array([np.sum(mu*np.sin(n*th)/np.sin(th)/n*np.exp(b*w+k*w*w)*g(w)) for n in range(1,J+1)])
def P(b,k=0): x=c(b,k); return 2*np.log(np.sum(x**(T*L)))-np.log(np.sum(x**(2*T*L)))
def one(A,g): x=c(b,0); return np.sum(x**(A-1)*c(b,0,g))/np.sum(x**A)
def two(A,g): x=c(b,0); return np.sum(x**(A-2)*c(b,0,g)**2)/np.sum(x**A)
A=T*L; f1=lambda w:w; f2=lambda w:w*w; h=1e-3
ex={}
ex['wE']=2*A*(one(A,f1)-one(2*A,f1)); ex['w2E']=2*A*(one(A,f2)-one(2*A,f2)); ex['cop']=2*A*(two(A,f1)-two(2*A,f1))
print("2D exact, T=%d L=%d b=%g: P=%.6f"%(T,L,b,P(b)))
print(" identity: plaquette %.8f, finite difference of P %.8f; wrong sign gives %.8f"%(ex['wE'],(P(b+h)-P(b-h))/2/h,-ex['wE']))
print(" identity: adjoint   %.8f, finite difference of P %.8f"%(ex['w2E'],(P(b,h)-P(b,-h))/2/h))
P2=(P(b+h)-2*P(b)+P(b-h))/h**2
def rd(k):
    a=[];v=[];ce=None
    for l in open("%s/p2d_%d"%(D,k)):
        if l[0]=='#': continue
        z=l.split()
        if l[0]=='c': ce=np.array(z[1:],float)
        elif l[0]=='v': v.append(np.array(z[1:],float))
        else: a.append(np.array(z,float))
    return np.array(a),np.array(v),ce
R=[rd(1),rd(2)];V=[T*L*4,2*T*L*4]
def R_(i):
    m=[r[0][:,i].mean() for r in R]; e=[r[0][:,i].std()/np.sqrt(len(r[0])-1) for r in R]
    return 2*V[0]*(m[0]-m[1]), 2*V[0]*np.hypot(*e)
for nm,i,x in (("plaquette",0,ex['wE']),("adjoint",2,ex['w2E']),("pair side by side",7,ex['cop']),("pair stacked in time",8,ex['cop'])):
    m,e=R_(i); print(" box.c, 4 layers: %-22s %.4f +- %.4f   exact %.4f   pull %.1f   with a planted wrong sign: pull %.0f"%(nm,m,e,4*x,(m-4*x)/e,(-m-4*x)/e))
def var(r):
    v=r[1];n=len(v);f=lambda s:v[s,16].mean()-v[s,0].mean()**2; al=np.arange(n);J=np.array([f(np.delete(al,k)) for k in range(n)]);return f(al),np.sqrt((n-1)/n*((J-J.mean())**2).sum())
a,b1=var(R[0]),var(R[1]); print(" box.c: 2Var1-Var2 plaquette %.3f +- %.3f   exact P'' %.3f"%(2*a[0]-b1[0],np.hypot(2*a[1],b1[1]),4*P2))
