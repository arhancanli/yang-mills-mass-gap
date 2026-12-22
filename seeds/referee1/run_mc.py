# Referee: log Z of small boxes, flux sectors and <W,KW> by integration of mean plaquettes (heat bath, lat.c).
# usage: LAT=path-of-binary run_mc.py b scale job... ; jobs: z2222 z4222 z4422 z2444 z4444 z222 slab222 slab444 tw1 tw3 tw7 tw422 tw442
import sys, os, subprocess, numpy as np
from scipy.special import iv
b=float(sys.argv[1]); SC=float(sys.argv[2]); u=lambda s: iv(2,s)/iv(1,s)
def lat(mode,sides,bb,s,n,seed):
    o=subprocess.run([os.environ['LAT'],*mode.split(),str(len(sides)),*map(str,sides),repr(float(bb)),repr(float(s)),str(int(n)),str(seed)],capture_output=True,text=True,check=True).stdout.split()
    return float(o[0]),float(o[1]),int(o[2])
def integ(mode,sides,upd,seed,kind,nodes=6):
    x,w=np.polynomial.legendre.leggauss(nodes); lo=-b if kind=='tw' else 0.; X=lo+(b-lo)*(x+1)/2; W=w*(b-lo)/2; nl=len(sides)*int(np.prod(sides)); tot=0; var=0
    sh=W*(np.abs(X)**(2 if kind=='z' else 1)+.05*b); sh/=sh.sum()
    for i,(s,wt,f) in enumerate(zip(X,W,sh)):
        n=max(5000,SC*upd*f/nl); m,e,np_=lat(mode,sides,s if kind=='z' else b,s,n,seed*100+i)
        tot+=wt*np_*(m-(0 if kind=='tw' else u(s))); var+=(wt*np_*e)**2
    return tot,var**.5
J=dict(z222=('all',(2,2,2),1.2e8,'z'),z2222=('all',(2,2,2,2),3e8,'z'),z4222=('all',(4,2,2,2),4e8,'z'),z4422=('all',(4,4,2,2),6e8,'z'),z2444=('all',(2,4,4,4),1.6e9,'z'),z4444=('all',(4,4,4,4),1.6e9,'z'),
  slab222=('slab',(2,2,2,2),4e8,'slab'),slab444=('slab',(2,4,4,4),6e8,'slab'),tw1=('tw 2',(2,2,2,2),4e8,'tw'),tw3=('tw 6',(2,2,2,2),4e8,'tw'),tw7=('tw 14',(2,2,2,2),4e8,'tw'),tw422=('tw 4',(2,4,2,2),5e8,'tw'),tw442=('tw 8',(2,4,4,2),6e8,'tw'))
for k,j in enumerate(sys.argv[3:]):
    v,e=integ(*J[j][:3],k+1+int(1000*b)+10**4*int(os.environ.get('SEED','0')),J[j][3]); print('b=%.2f %-8s %.6f +- %.6f'%(b,j,v,e),flush=True)
