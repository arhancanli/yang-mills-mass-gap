# independent mpmath confirmation of the fixed-b zeros of the 2D SU(2) Wilson partition function
import mpmath as mp
mp.mp.dps=40
def Z(b,A,K=60):  # full character expansion with bulk factor: c_d/d = 2 I_d(b)/b
    return mp.nsum(lambda d:(2*mp.besseli(int(d),b)/b)**A,[1,K]) if False else mp.fsum((2*mp.besseli(d,b)/b)**A for d in range(1,K))
for N,g in ((8,1.207+3.079j),(16,1.263+3.135j),(32,1.268+3.140j)):
    A=N*N; f=lambda b:Z(b,A)/(2*mp.besseli(1,b)/b)**A
    r=mp.findroot(f,(mp.mpc(g),mp.mpc(g)+1e-4),tol=1e-25,maxsteps=100)
    w=0; R=mp.mpf('0.2')/A; prev=None; n=48   # winding of the FULL Z around the root
    vals=[Z(r+R*mp.expjpi(2*mp.mpf(k)/n),A) for k in range(n+1)]
    w=sum(mp.arg(vals[k+1]/vals[k]) for k in range(n))/(2*mp.pi)
    print(N,mp.nstr(r,12),'residual',mp.nstr(abs(f(r)),3),'winding',mp.nstr(w,6),'Re(N^2/b)',mp.nstr((A/r).real,6))
# direct check of the character expansion at N=1 plaquette torus? Z(1x1 torus) = sum_d (c_d/d)^1 * ... use Weyl integral for a disc-free identity: int |chi| expansion
b=mp.mpc(1.2,3.1); lhs=mp.quad(lambda t:2/mp.pi*mp.sin(t)**2*mp.exp(b*mp.cos(t)),[0,mp.pi]); print('c_1 =',mp.nstr(lhs,12),' 2I_1/b =',mp.nstr(2*mp.besseli(1,b)/b,12))
