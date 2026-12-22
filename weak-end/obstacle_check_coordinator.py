# independent check: one closed ring of n coarse links (gauge-invariant toy), weight prod exp(kappa(Re tr(h_x U h_y^-1 U^-1)/1 - 2)),
# each site has q link constraints as on a lattice; compare log-weight per site of h near 1 with generic class theta as kappa grows.
import numpy as np
rng=np.random.default_rng(1)
def su2(n):
    v=rng.normal(size=(n,4)); return v/np.linalg.norm(v,axis=1)[:,None]
def mul(a,b):
    a0,a1,a2,a3=a.T; b0,b1,b2,b3=b.T
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0],1)
def inv(a): return a*np.array([1,-1,-1,-1])
# link factor averaged over Haar U for two sites of the same class theta: f(theta,kappa)=E_U exp(2kappa(cos of rel -1))
def f(theta,k,n=400000):
    U=su2(n); h=np.tile([np.cos(theta),0,0,np.sin(theta)],(n,1))
    m=mul(mul(mul(h,U),inv(h)),inv(U)); return np.mean(np.exp(2*k*(m[:,0]-1)))
print('kappa  4*log f at theta=pi/2, pi/8 ; class weight at |h-1|<kappa^-1/2: log(vol)')
for k in (4,16,64,256):
    vol=(2/np.pi)*(k**-0.5-np.sin(2*k**-0.5)/2)
    print(k, round(4*np.log(f(np.pi/2,k)),2), round(4*np.log(f(np.pi/8,k)),2), round(np.log(vol),2))
