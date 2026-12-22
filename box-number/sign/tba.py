"""Ground-state energy of the 2D O(4) and O(3) sigma models on a circle, from the (quoted) thermodynamic Bethe ansatz in the form
   log Y_a = - r cosh(t) [a = 0] + sum_b I_ab phi * log(1+Y_b),  phi = 1/(2 pi cosh t),   c(r) = (3/pi^2) r int cosh(t) log(1+Y_0) dt.
   Checks: c(r) falls; trace formula (3/pi^2) r^2 int n0 (e^t X^- + e^-t X^+)/2 = - r c'(r). Floating point, not a proof."""
import numpy as np, sys
N=1024; T=30.; t=(np.arange(N)-N//2)*2*T/N; dt=t[1]-t[0]; ph=np.fft.rfft(np.fft.ifftshift(1/(2*np.pi*np.cosh(t))))*dt
conv=lambda f: np.fft.irfft(np.fft.rfft(f,axis=-1)*ph,n=N,axis=-1)
K=24
def nb(model,L):      # neighbour sums; row 0 massive, rows 1..K magnons, closed with the constant solution at the end
    S=np.zeros_like(L); end=L[K]+2*np.log((K+2)/(K+1))
    S[1:K]+=L[2:K+1]; S[2:K+1]+=L[1:K]; S[K]+=end
    if model==4: S[0]+=2*L[1]; S[1]+=L[0]
    else: S[0]+=L[2]; S[2]+=L[0]
    return S
def solve(model,r,y,sgn=1):
    for i in range(6000):
        L=np.logaddexp(0,y); z=conv(nb(model,L)); z[0]=sgn*z[0]-r*np.cosh(t); e=np.abs(z-y)[:, N//4:3*N//4].max(); y=y+0.9*(z-y)
        if e<1e-9: break
    return y
def c(r,y): return 3/np.pi**2*r*np.sum(np.cosh(t)*np.logaddexp(0,y[0]))*dt
def trace(model,r,y,plant=False):
    n=1/(1+np.exp(np.minimum(-y,700))); out=0
    for s in (1,-1):
        X=np.zeros_like(y)
        for i in range(1 if plant else 6000):
            M=n*X; S=np.zeros_like(X); S[1:K]+=M[2:K+1]; S[2:K+1]+=M[1:K]; S[K]+=M[K]
            if model==4: S[0]+=2*M[1]; S[1]+=M[0]
            else: S[0]+=M[2]; S[2]+=M[0]
            Z=conv(S); Z[0]+=np.exp(s*t); e=np.abs((Z-X)*np.minimum(1,np.exp(-s*t)))[:,N//8:7*N//8].max(); X=Z
            if e<1e-9: break
        out+=0.5*np.sum(n[0]*np.exp(-s*t)*X[0])*dt
    return 3/np.pi**2*r*r*out
for model in (4,3):
    k=np.arange(K+1); y=np.log(np.maximum((k+1.)**2-1,1e-300))[:,None]*np.ones(N); y[0]=-3*np.cosh(t); prev=None
    for r in (8.,4.,2.,1.,.5,.2,.1,.03,.01,.001):
        y=solve(model,r,y); e=1e-3; cp=(c(r*(1+e),solve(model,r*(1+e),y))-c(r*(1-e),solve(model,r*(1-e),y)))/(2*e)
        print("O(%d) r=%.3f c=%.6f  -r c'=%.6f  trace formula=%.6f"%(model,r,c(r,y),-cp,trace(model,r,y)),flush=True)
print("PLANTED at r=2, O(4) (undressed charges): %.6f instead of 0.921138"%trace(4,2.,solve(4,2.,np.log(np.maximum((k+1.)**2-1,1e-300))[:,None]*np.ones(N)-10.*(k[:,None]==0)),True))
print("RESULT tba done")
