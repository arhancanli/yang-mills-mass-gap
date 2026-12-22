# ESTIMATE (floating point): cut-off E needed for the vacuum column, tail u^(E+2) * int W^2 * multiplicity <= eps,
# with int W^2 = rho(b)^(number of plaquettes in the slice) * (torus factor, left out), rho = c0(2b)/c0(b)^2.
from mpmath import besseli as B, log, mpf, sqrt
import random, math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from threshold import run
from flint import arb
c0=lambda b: 2*B(1,b)/b
u=lambda b: B(2,b)/B(1,b)
S=[('3D 2x2',4,4),('3D 3x3',9,4),('3D 4x4',16,4),('4D 1^3',3,16),('4D 2^3',24,32),('4D 2x2x3',36,32),('4D 3^3',81,48),('4D 4^3',192,64)]
print('smallest even E+2 with mult * u^(E+2) * rho^Np <= 0.005'); bs=(0.65,0.77,0.9,1.0,1.1,1.2,1.3,1.5,1.9,2.0)
print('%-10s'%'slice',*['%6.2f'%b for b in bs])
for n,p,m in S:
    print('%-10s'%n,*['%6d'%(2*math.ceil(float((log(m/mpf('0.005'))+p*log(c0(2*b)/c0(b)**2))/log(1/u(b)))/2)) for b in bs])
print('u         ',*['%6.3f'%float(u(b)) for b in bs]); print('480 u^8   ',*['%6.4f'%float(480*u(b)**8) for b in bs])
print('gap bounds on every slice with sides >= 4 from the certified P(2;b):')
for b,e in (('0.5','0.00085'),('0.65','0.007898'),('0.70','0.01575'),('0.72','0.020767'),('0.75','0.03169'),('(0,0.75]','0.0330'),('0.77','0.042478'),('(0,0.77]','0.044423')):
    ok,g=run(arb(e),2); print(' b =',b,' P <=',e,' gap >',g.lower().str(4,radius=False))
# link-disjoint sets of k plaquettes on the 3^3 torus: a lower count of the spin networks with E = 4k (sampling)
import itertools
P=[]
for x in itertools.product(range(3),repeat=3):
    for m in range(3):
        for n in range(m):
            sh=lambda v,a: tuple((v[i]+(i==a))%3 for i in range(3))
            P.append({(x,m),(x,n),(sh(x,m),n),(sh(x,n),m)})
random.seed(2)
for k in (2,3,4,5,6,7):
    N=100000; h=sum(len(set().union(*[P[i] for i in random.sample(range(81),k)]))==4*k for _ in range(N)); print(' 3^3 slice: disjoint plaquette sets with E = %d: about %.1e'%(4*k,h/N*math.comb(81,k)))
# numerical test of the two lemmas on random spectra
random.seed(1); d=lambda r: 2*math.log(1+r)-math.log(1+r*r); bad=0; tight=0
for _ in range(200000):
    r=random.uniform(.001,.25); k=random.randint(1,6); w=[random.random()**random.choice((1,4,9)) for _ in range(k)]; t=random.random()*r/sum(w); x=[t*y for y in w]
    q=1+random.random()*random.choice((.01,.5,3)); R=sum(x); D=2*math.log(1+R)-math.log(1+sum(y*y for y in x))
    if D>d(r): continue
    Dq=2*math.log(1+sum(y**q for y in x))-math.log(1+sum(y**(2*q) for y in x)); bad+= Dq>d(r**q)+1e-12
    T=2*q*math.log(1+r)-math.log(1+r**(2*q)); bad+= 2*q*math.log(1+R)-math.log(1+sum(y**(2*q) for y in x))>T+1e-12
print('random spectra violating the time step or the transverse step:',bad)
