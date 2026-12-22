#!/usr/bin/env python3
"""Referee checks for FRAMES.md, section 2.  (a) law of the middle of the random-time bridge, without any reference to tau: the joint coefficient of the
two half kernels is (2/b) I_nu(b), nu^2 = (r^2+s^2)/2.  (b) centre of the bridge between e^(y/2)U and e^(-y/2)U' against the centre between U and U'."""
import numpy as np
from scipy.special import ive
ok=True
def one_minus_D(b,ph,n=120):
    R=int(6*np.sqrt(b)+30); r=np.arange(1,R); nu=np.sqrt((r[:,None]**2+r[None,:]**2)/2.); C=(2/b)*ive(nu,b)*np.outer(r,r)
    t,w=np.polynomial.legendre.leggauss(n); a=(t+1)*np.pi/2; wa=w*np.pi/2; Cc,S=np.cos(a)[:,None],np.sin(a)[:,None]; g=t[None,:]
    ch=lambda c:(lambda x:np.sin(np.multiply.outer(x,r))/np.sin(x)[...,None])(np.arccos(np.clip(c,-1+1e-15,1-1e-15)))
    A=ch(Cc*np.cos(ph/2)-S*np.sin(ph/2)*g); B=ch(Cc*np.cos(ph/2)+S*np.sin(ph/2)*g); G=np.einsum('ijr,rs,ijs->ij',A,C,B)*S**2*wa[:,None]*w[None,:]
    Z=G.sum(); norm=Z/np.pi*1.  # integral over the group is (1/pi)*sum (Haar: (2/pi) sin^2 a da * (1/2) dcos)
    return 2*(G*S**2*(1-g**2)).sum()/Z, 2*(G*S**2*(1-(1-g**2)/2)).sum()/Z, norm/np.exp(b*(np.cos(ph)-1))
print('(a) 1 - D along the axis, across the axis, times b (claimed at most 2.04); total mass against e^(b cos phi)')
for b in (6.,20.,60.,150.):
    for ph in (.02,.3):
        p,q,z=one_minus_D(b,ph); ok&=max(p,q)*b<=2.04 and min(p,q)>=0 and abs(z-1)<1e-6; print('  b=%4.0f phi=%.2f: %.4f %.4f  mass %.8f'%(b,ph,p*b,q*b,z))
p,q,_=one_minus_D(60.,.3); print('  [planted] 0.9/b instead of 2.04/b:','refused' if max(p,q)*60>.9 else 'NOT refused'); ok&=max(p,q)*60>.9
def mul(a,b): return np.concatenate([a[...,:1]*b[...,:1]-(a[...,1:]*b[...,1:]).sum(-1,keepdims=True),a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:])],-1)
inv=lambda a:a*np.array([1,-1,-1,-1.]); ex=lambda v:(lambda t:np.concatenate([np.cos(t),np.sinc(t/np.pi)*v],-1))(np.sqrt((v**2).sum(-1,keepdims=True))); mid=lambda a,b:(a+b)/np.sqrt(((a+b)**2).sum(-1,keepdims=True))
rng=np.random.default_rng(1); N=400000; u=lambda:(lambda z:z/np.sqrt((z**2).sum(-1,keepdims=True)))(rng.normal(size=(N,3)))
F=u()*rng.uniform(.001,.15,(N,1)); Y=u()*rng.uniform(.001,.15,(N,1)); I=np.tile([1.,0,0,0],(N,1)); m0=mid(I,ex(F)); m1=mid(ex(Y/2),mul(ex(-Y/2),ex(F)))
rot=2*np.sqrt((mul(m1,inv(m0))[:,1:]**2).sum(-1)); base=np.sqrt((F**2).sum(-1)*(Y**2).sum(-1))/2; x=(rot/base).max(); ok&=x<=2
print('(b) rotation of the centre / (|y| phi/2): largest %.4f (claimed about 1, the program of the document allows 2); [planted] 0.5: %s'%(x,'refused' if x>.5 else 'NOT refused'))
print('(c) weight of trivial holonomy of a closed time line against the average, one spatial site on a circle (exact spin sums), n slices: ratio; bound e^(2 pi^2 b/n) of the spreading argument')
for b,n in ((50.,20),(50.,200),(2000.,400)):
    r=np.arange(1,400); lam=(ive(r,b)/ive(1,b))**n; ratio=(r*r*lam).sum()/lam.sum(); ok&=np.log(ratio)<=2*np.pi**2*b/n; print('  b=%.0f n=%d: log ratio %.3f, bound %.3f, one-link bound (2 b here) %.0f'%(b,n,np.log(ratio),2*np.pi**2*b/n,2*b))
print('RESULT','OK' if ok else 'NOT OK')
