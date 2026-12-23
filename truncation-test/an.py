"""Shared reading and analysis of pbox output."""
import numpy as np,re,os,glob
from numpy.polynomial.legendre import leggauss
def rd(fn):
    L=open(fn).read().split('\n'); h=dict(re.findall(r'(\w+)=(\S+)',L[0])); h['kind']=L[0].split()[0]; h['Y']=float(h['Y']); h['err']=float(h['err']); h['s']=float(h['s']); h['lam']=float(h['lam'])
    h['O']={a:(float(b),float(c)) for a,b,c in re.findall(r'(\S+)=([-\d.]+)\(([\d.]+)\)',L[1])}
    h['cov']=np.array(L[2].split()[1:],float) if len(L)>2 and L[2].startswith('COV') else None
    return h
def nodes(n): x,w=leggauss(n); return (x+1)/2,w/2
def glue(W,tag,n):
    """P from regluing; files tag_g0 .. tag_g(n-1) with s at Gauss-Legendre nodes"""
    x,w=nodes(n); r=[rd(f'{W}/out/{tag}_g{i}.txt') for i in range(n)]; assert all(abs(a['s']-b)<1e-5 for a,b in zip(r,x))
    return sum(a['Y']*b for a,b in zip(r,w)),np.sqrt(sum((a['err']*b)**2 for a,b in zip(r,w))),[round(a['Y'],3) for a in r],[int(float(a['neff'])) for a in r]
def slope(W,tag):
    a,b=rd(f'{W}/out/{tag}_s0.txt'),rd(f'{W}/out/{tag}_s1.txt'); return a['Y']-b['Y'],np.hypot(a['err'],b['err']),a,b
# Revision: the integrand is steep near s = 0 and s = 1 (scale 1/(6b)).  Nodes in u, s = u^2 (3 - 2u), eight Gauss-Legendre points.
def unodes(n=8):
    u,w=nodes(n); return u*u*(3-2*u),w*6*u*(1-u)
def glueu(W,tag,n=8):
    x,w=unodes(n); r=[rd(f'{W}/out/{tag}_u{i}.txt') for i in range(n)]; assert all(abs(a['s']-b)<1e-5 for a,b in zip(r,x))
    return sum(a['Y']*b for a,b in zip(r,w)),np.sqrt(sum((a['err']*b)**2 for a,b in zip(r,w))),[round(a['Y'],2) for a in r],[int(float(a['neff'])) for a in r]
# Second independent run of a job: same name with r before .txt; combined with weights 1/err^2.
rd1=rd
def rd(fn):
    a=rd1(fn); f2=fn[:-4]+'r.txt'
    if os.path.exists(f2):
        b=rd1(f2); assert a['coef']==b['coef'] and a['s']==b['s'] and a['box']==b['box']; wa,wb=float(a['n'])*float(a['cpu'])/float(a['cpu']),float(b['n']); a['Y']=(wa*a['Y']+wb*b['Y'])/(wa+wb); a['err']=np.hypot(wa*a['err'],wb*b['err'])/(wa+wb); a['neff']=float(a['neff'])+float(b['neff'])
    return a
