# Two coupled O(2) rotors, H = -Lap/2 + s V on the torus, V = (1-cos x)+(1-cos y)+k(1-cos(x-y)). c* = min over A of sup lambda_max(S), (1/2) div_nu A = g.
# A = A0 + B, B = curl(eta) - eta * curl W form (div_nu B = 0). SOCP on a grid (Clarabel). In b units: s=b^2/4, dV/ds; C = 1/b + 2 (b/2) c*.
import numpy as np, scipy.sparse as sp, cvxpy as cp, time
def fourier(s,k,Kc=9,v=None):
    n=np.arange(-Kc,Kc+1); N=len(n); I=sp.identity(N); c=sp.diags([.5,.5],[1,-1],shape=(N,N)); e=sp.diags([1.],[1],shape=(N,N)); T=sp.diags(n**2/2.)
    V=sp.kron(I-c,I)+sp.kron(I,I-c)+k*(sp.identity(N*N)-(sp.kron(e,e.T)+sp.kron(e.T,e))/2); return N,n,(sp.kron(T,I)+sp.kron(I,T)).toarray(),V.toarray()
def solve(s,k,G=36,Kc=9,out=True):
    N,n,T,V=fourier(s,k,Kc); w,U=np.linalg.eigh(T+s*V); p0=U[:,0]; E=w-w[0]; Vk=U.T@V@U; Ep=np.diag(Vk)-Vk[0,0]
    c1=np.zeros(N*N); c1[1:]=Vk[1:,0]/E[1:]; c2=np.zeros(N*N); c2[1:]=-c1[1:]/E[1:]     # psi0*g, psi0*phi with L phi = -g, A0 = grad phi
    x=2*np.pi*np.arange(G)/G; F=np.exp(1j*np.outer(x,n)); 
    def ev(c,a=0,b=0): C=c.reshape(N,N)*((1j*n)**a)[:,None]*((1j*n)**b)[None,:]; return (F@C@F.T).real
    def evh(c,a=0,b=0): C=c.reshape(N,N)*((1j*n)**a)[:,None]*((1j*n)**b)[None,:]; z=F@C@F.T; return z.real+z.imag   # parity eigenfunctions
    P=[[ev(p0,a,b) for b in range(3)] for a in range(3)]; Q=[[ev(U@c2,a,b) for b in range(3)] for a in range(3)]; g=ev(U@c1)/P[0][0]
    p=P[0][0]; f=Q[0][0]/p; lx,ly=P[1][0]/p,P[0][1]/p; fx=Q[1][0]/p-f*lx; fy=Q[0][1]/p-f*ly
    fxx=Q[2][0]/p-2*fx*lx-f*P[2][0]/p; fyy=Q[0][2]/p-2*fy*ly-f*P[0][2]/p; fxy=Q[1][1]/p-fx*ly-fy*lx-f*P[1][1]/p
    Wx,Wy=-2*lx,-2*ly; nu=p**2/np.sum(p**2)
    h=2*np.pi/G; one=np.arange(G); D=sp.lil_matrix((G,G))
    for i in range(G):
        for j,cf in ((1,.8),(2,-.2),(3,4/105),(4,-1/280)): D[i,(i+j)%G]+=cf/h; D[i,(i-j)%G]-=cf/h
    D=D.tocsr(); I=sp.identity(G); Dx=sp.kron(D,I).tocsr(); Dy=sp.kron(I,D).tocsr(); dg=lambda a:sp.diags(a.ravel())
    B1=Dy-dg(Wy); B2=-(Dx-dg(Wx)); eta=cp.Variable(G*G); t=cp.Variable()
    S11=fxx.ravel()+(Dx@B1)@eta; S22=fyy.ravel()+(Dy@B2)@eta; S12=fxy.ravel()+((Dy@B1+Dx@B2)@eta)/2
    con=cp.SOC(t-(S11+S22)/2,cp.vstack([(S11-S22)/2,S12])); pr=cp.Problem(cp.Minimize(t),[con]); pr.solve(solver=cp.CLARABEL)
    can=(fxx+fyy)/2+np.sqrt((fxx-fyy)**2/4+fxy**2); du=con.dual_value[0]; du=du.reshape(G,G); im=np.unravel_index(np.argmax(du),du.shape)
    b=2*np.sqrt(s); true=-Ep[1:12]/(2*E[1:12]); q=lambda c:1/b+b*c
    lib=lambda a,bb:(g[a,bb]*b/2*2)
    print(f"b={b:4.1f} k={k:4.2f} G={G}: C* = {q(t.value):.4f} (canonical A: {q(can.max()):.4f}), true C: first {q(true[0]):+.4f}, max of 11 levels {q(true.max()):+.4f} | dual mass within 0.5 of its peak {du[np.ix_([(im[0]+i)%G for i in range(-int(.5/h),int(.5/h)+1)],[(im[1]+i)%G for i in range(-int(.5/h),int(.5/h)+1)])].sum()/du.sum():.2f} at ({x[im[0]]/np.pi:.2f},{x[im[1]]/np.pi:.2f})pi | -dlog nu/db at (pi,0) {lib(G//2,0):.3f}, (pi,pi)/2 {lib(G//2,G//2)/2:.3f}, max/2 {(g*b/2).max():.3f} {pr.status}",flush=True)
    return dict(evh=evh,p=p,U=U,E=E,ev=ev,lx=lx,ly=ly,S=(fxx+0,fyy+0,fxy+0),So=(S11.value.reshape(G,G),S22.value.reshape(G,G),S12.value.reshape(G,G)),b=b,h=h,F=F)

import sys
def form(d,m=70):
    b=d['b']; E=d['E'][1:m+1]; Xx=[];Xy=[]
    for j in range(1,m+1):
        f=d['evh'](d['U'][:,j]); r=f/d['p']; Xx.append((d['evh'](d['U'][:,j],1,0)-r*d['p']*d['lx']).ravel()*d['h']/(2*np.pi)/np.sqrt(2*E[j-1])); Xy.append((d['evh'](d['U'][:,j],0,1)-r*d['p']*d['ly']).ravel()*d['h']/(2*np.pi)/np.sqrt(2*E[j-1]))
    Xx=np.array(Xx).T; Xy=np.array(Xy).T
    for nm,S in (('canonical',d['S']),('optimal  ',d['So'])):
        a,c,e=[z.ravel()[:,None] for z in S]; M=Xx.T@(a*Xx+e*Xy)+Xy.T@(e*Xx+c*Xy); M=(M+M.T)/2
        ct=lambda t:1/b+b*(np.linalg.eigvalsh(M-t*np.diag(E))[-1]+t*E[0])
        print("   form, A %s: C(tau) at tau = 0, 1/b^2, 10/b^2, 1/E1:"%nm," ".join("%.3f"%ct(t) for t in (0,1/b**2,10/b**2,1/E[0])),"| exact first level %.4f"%(1/b+b*M[0,0]),flush=True)
for b,k,G,Kc in ((2,.5,30,9),(3,.5,36,9),(4,.5,42,11)): form(solve(b*b/4,k,G=G,Kc=Kc))
