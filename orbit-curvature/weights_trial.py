"""Necessary condition for (W): for every horizontal X, E(X) = int [ (1/2+S+Hess F)(X,X) + sum_l |grad |X_l||^2 ] dnu >= mu int |X|^2 dnu.
Minimises E over X = sum_i c_i(x) grad x_i, c_i polynomials; the value on independent fields is an upper bound for mu (up to sampling error).
Usage: weights_trial.py n light g2=.. dt=degree"""
import sys,os; src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'weights_num.py')).read(); exec(compile(src.split("def best(")[0],'weights_num.py','exec'))
arg=dict(a.split('=') for a in sys.argv[2:] if '=' in a); dt=int(arg.get('dt',2)); g2s=[float(z) for z in arg.get('g2','1e6').split(',')]
NS={1:4000,2:6000,3:2500}[n]; sets=[]
ext=[(0,)*m]+exps(dt,range(m),cost); K=len(ext)
if n==3: U3=None
for _ in range(2):
    G=geometry(haar(NS,Lk)); sets.append((G,AL)); 
def prep(G,A_l,c):
    H,gp=hessphi(G,c); f=poly(G[0],exf)[0]@(c[:-1]*sc); w=np.exp(-2*(f-f.min())); w/=w.sum(); R=.5*np.eye(h)+G[5]+2*H
    B,g,_=poly(G[0],ext); dB=np.einsum('nki,nih->nkh',g,G[1]); return G,A_l,w,R,B,dB,gp
def energy(z,D,grad=True):                            # z: (m,K)
    G,A_l,w,R,B,dB,gp=D; J=G[1]; Pl=G[4]; ci=B@z.T; dci=np.einsum('nkh,ik->nih',dB,z); y=np.einsum('ni,nih->nh',ci,J)
    nn=w@(y**2).sum(1); Ry=np.einsum('nab,nb->na',R,y); E=w@(Ry*y).sum(1); gy=2*w[:,None]*Ry; gc=np.zeros((len(w),m)); gd=np.zeros((len(w),m,h))
    for l in range(Lk):
        Py=np.einsum('nab,nb->na',Pl[:,l],y); s=(y*Py).sum(1)+1e-14; a=np.einsum('nih,nh->ni',J,Py)      # <grad_l x_i, X_l>
        Ty=np.einsum('niab,na->nib',A_l[:,l],y); r=np.einsum('ni,nih->nh',a,dci)+np.einsum('ni,nih->nh',ci,Ty); q=(r**2).sum(1); E+=w@(q/s)
        if grad:
            W2=(2*w/s)[:,None]; dr=np.einsum('nih,nh->ni',dci,r); Tr=np.einsum('nab,nb->na',Pl[:,l],np.einsum('nih,ni->nh',J,dr))+np.einsum('ni,niab,nb->na',ci,A_l[:,l],r,optimize=True)
            gy+=W2*Tr-(2*w*q/s**2)[:,None]*Py; gc+=W2*np.einsum('nib,nb->ni',Ty,r); gd+=W2[:,:,None]*a[:,:,None]*r[:,None,:]
    if not grad: return E/nn
    gc+=np.einsum('nh,nih->ni',gy,J); gE=gc.T@B+np.einsum('nih,nkh->ik',gd,dB); gn=(np.einsum('nh,nih->ni',2*w[:,None]*y,J)).T@B
    return E/nn,(gE-E/nn*gn)/nn
c=np.zeros(len(exf)+1); xo=0.; sols=[]
for g2 in g2s:
    xc=4/g2**2
    for zz in np.linspace(xo,xc,1+int(np.ceil((xc-xo)/.5)))[1:]: c,rs=vacuum(zz,c)
    xo=xc; D1,D2=[prep(*S_,c) for S_ in sets]; out=[]; scl=1/np.sqrt((D1[4]**2).mean(0))
    # (1) grad of the plaquette traces, (2) minimised from several starts
    z0=np.zeros((m,K)); z0[0,0]=1; e1=energy(z0,D2,False); starts=[z0+.01*rng.normal(size=(m,K)) for _ in range(1)]+[rng.normal(size=(m,K)) for _ in range(2)]+sols
    if len(starts)==3:                                # numerical check of the analytic gradient
        q=starts[1]; d=rng.normal(size=(m,K)); num=(energy(q+1e-5*d,D1,False)-energy(q-1e-5*d,D1,False))/2e-5; print('   gradient check',abs(num-(energy(q,D1)[1]*d).sum())/abs(num))
    fun=lambda v:(lambda e,g:(e,(g*scl).ravel()))(*energy(v.reshape(m,K)*scl,D1))
    res=[minimize(fun,(s_/scl).ravel(),jac=True,method='L-BFGS-B',options=dict(maxiter=110)) for s_ in starts]; res.sort(key=lambda r:r.fun); zb=res[0].x.reshape(m,K)*scl; sols=[zb]
    G,A_l,w,R,B,dB,gp=D2; y=np.einsum('ni,nih->nh',B@zb.T,G[1]); share=np.einsum('n,na,nlab,nb->l',w,y,G[4],y,optimize=True); share/=share.sum()
    # non-gradient part: distance of X from gradients of polynomials in L2(nu)
    gg=feats(*G[:3],exps({1:6,2:5,3:3}[n],range(m),cost))[1]; sw=np.sqrt(w)[:,None]; Ag=(gg*sw[:,:,None]).transpose(0,2,1).reshape(-1,gg.shape[1]); yb=(y*sw).ravel(); rr=yb-Ag@np.linalg.lstsq(Ag,yb,rcond=1e-10)[0]
    print(f'n={n} dt={dt} g^2={g2:7.4g} gap {gap(c,exps({1:6,2:4,3:3}[n],range(m),cost))[0]:.4f} | E(grad t_1) {e1:.3f} | min E: fit {res[0].fun:.3f} independent {energy(zb,D2,False):.3f} (next starts {res[1].fun:.3f} {res[2].fun:.3f}) | non-gradient share {rr@rr/(yb@yb):.2f} | share per link',np.round(share,2),f'[{time.time()-t00:.0f}s]',flush=True)
