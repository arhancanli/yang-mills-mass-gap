# exact T=1 values: P(1;b) from characters; W(1;b) by quadrature
import numpy as np
from scipy.special import ive
def P1(b):
    k=2*b; n=np.arange(1,200)
    a=2*ive(n,k)/k                      # times e^k
    lZ12=2*b+np.log(a[0])+k             # two self links e^{2b}, one double link
    lZ22=np.log(np.sum(n**2*a**4))+4*k  # 4-cycle of double links
    return 2*lZ12-lZ22
def W1(b,m=200):
    x,w=np.polynomial.legendre.leggauss(m); al=np.pi*(x+1)/2; w=w*np.pi/2*np.sin(al)**2*2/np.pi
    A,B=np.meshgrid(al,al); z=2*b*np.sin(A)*np.sin(B)
    k=np.exp(2*b*np.cos(A)*np.cos(B)+z-2*b)*np.where(z>1e-9,(1-np.exp(-2*z))/np.maximum(2*z,1e-12),1)
    W=np.outer(w,w); num=np.sum(W*k*np.exp(-2*b*(np.cos(A)**2+np.cos(B)**2))); return 1-num/np.sum(W*k)
if __name__=="__main__":
    for b in (0.6,1.2,2.4): print("exact T=1 b=%.1f P=%.5f W=%.5f"%(b,P1(b),W1(b)))
