# joint reweighting of several 4^4 runs at different b (multi-histogram, noise blocks kept), same circle criterion
import numpy as np, sys, os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import rw
def joint(fs):
    L=[rw.load(f) for f in fs]; E=np.unique(np.concatenate([l[1] for l in L])); H=[];b=[]
    for bb,e,h in L:
        g=np.zeros((len(E),h.shape[1])); g[np.searchsorted(E,e)]=h; H.append(g); b.append(bb)
    n=np.array([h.sum() for h in H]); f=np.zeros(len(b)); tot=sum(h.sum(1) for h in H); Em=(E*tot).sum()/tot.sum(); b0=np.mean(b)
    for _ in range(300):
        den=sum(n[i]*np.exp((b[i]-b0)*(E-Em)-f[i]) for i in range(len(b))); f=np.array([np.log(np.sum(tot/den*np.exp((bi-b0)*(E-Em)))) for bi in b])
    return b0,E,Em,np.hstack(H)/den[:,None]
def run(fs,verbose=True,ys=(0.05,0.1,0.13,0.15,0.17,0.2)):
    b0,E,Em,W=joint(fs); B=W.shape[1]
    def bl(b): return np.exp(np.outer(np.atleast_1d(b)-b0,E-Em))@W*B/W.sum()
    if verbose:
        for x in (2.17,2.20,2.23): 
            v=bl(x+1j*np.array(ys))/bl(x).mean(); m=v.mean(1); no=np.abs(v-m[:,None]).std(1)/np.sqrt(B-1); print("  Re b=%.2f: y,|Z|/Z(Re b),noise:"%x," ".join("%.2f:%.4f(%.4f)"%(y,abs(a),q) for y,a,q in zip(ys,m,no)))
    re=np.linspace(b0-.15,b0+.15,31); im=np.linspace(.03,.3,60); v=np.array([bl(x+1j*im).mean(1) for x in re]); circ=np.exp(2j*np.pi*np.arange(24)/24)
    for z0 in rw.wind(v,re,im):
        Zf=lambda z,k=0:(np.exp((z-b0)*(E-Em))*(E-Em)**k*W.sum(1)).sum()
        z=z0
        for _ in range(50): s=Zf(z)/Zf(z,1); z-=s*min(1,.02/abs(s))
        for r in (.015,.02,.03,.04):
            q=bl(z+r*circ); m=q.mean(1); no=np.abs(q-m[:,None]).std(1)/np.sqrt(B-1); w=np.angle(np.roll(m,-1)/m).sum()/2/np.pi
            if abs(w-1)<.1: print("  zero %.4f%+.4fi, r=%.3f: min|Z|/noise=%.1f, position error ~ %.4f"%(z.real,z.imag,r,(abs(m)/no).min(),np.abs(bl(z)-bl(z).mean()).std()/np.sqrt(B-1)*W.sum()/B/abs(Zf(z,1))*1.0*B if False else np.abs(bl(z)).std()/np.sqrt(B)/abs(Zf(z,1)/W.sum())))
if __name__=="__main__": run(sys.argv[1:])
