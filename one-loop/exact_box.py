# Non-perturbative check on the boxes 1^3 and 1^4 (twist -1 in the plane 01): direct numerical integration over the group at large beta.
# (1/2) tr of a commutator plaquette = 1 - 2|u x v|^2 with u, v the vector parts. log Z = beta*n_p - (9 V/2 or 3 V) log(beta) + const + 4 W/beta + O(1/beta^2).
import numpy as np
def logZ(d,beta,n):
    x,w=np.polynomial.hermite.hermgauss(n); s=1/np.sqrt(2*beta)
    a,b,t=np.meshgrid(x*s,x*s,x*s,indexing='ij'); W3=(w[:,None,None]*w[None,:,None]*w[None,None,:]).ravel(); a,b,t=a.ravel(),b.ravel(),t.ravel()
    f=np.cos(a)**2*np.cos(b)**2*np.cos(t)*np.exp(2*beta*(np.cos(a)**2*np.cos(b)**2*np.cos(t)**2-1)+2*beta*(a*a+b*b+t*t))
    z=np.zeros_like(a); u0=np.stack([np.cos(a),z,z],1); u1=np.stack([np.cos(b)*np.sin(t),np.cos(b)*np.cos(t),z],1)
    M=(np.cos(a)**2+np.cos(b)**2)[:,None,None]*np.eye(3)-np.einsum('pi,pj->pij',u0,u0)-np.einsum('pi,pj->pij',u1,u1)
    R=np.array([1.,1.,2.]); u=np.stack(np.meshgrid(x,x,x,indexing='ij'),-1).reshape(-1,3)*s/np.sqrt(R); Wu=W3
    ex=-2*beta*(np.einsum('pij,qi,qj->pq',M,u,u)-(u*u*R).sum(1)[None]); u2=(u*u).sum(1)
    g=np.exp(ex)/np.sqrt(1-u2)[None]
    if d==4:
        out=np.zeros_like(g)
        for q in range(len(u)):
            Mi=np.linalg.inv(M+u2[q]*np.eye(3)-np.outer(u[q],u[q])[None]); S=Mi/(4*beta); T1=np.trace(S,axis1=1,axis2=2); S2=S@S; T2=np.trace(S2,axis1=1,axis2=2); T3=np.trace(S2@S,axis1=1,axis2=2)
            v4=T1**2+2*T2; v6=T1**3+6*T1*T2+8*T3                      # Gaussian moments of v^2
            out[:,q]=np.sqrt(np.linalg.det(Mi))*(1+T1/2+3/8*v4+5/16*v6)
        g=g*out
    return np.log(np.einsum('p,p,pq,q->',W3,f,g,Wu))                 # powers of beta and constants dropped
for d,pred in ((3,15/64),(4,5/16)):
    bs=np.array([100.,150.,200.,300.,400.,600.])
    for n in (8,10):
        y=np.array([logZ(d,b,n) for b in bs]); A=np.vander(1/bs,5,increasing=True); co=np.linalg.lstsq(A,y,rcond=None)[0]
        print(f"1^{d}: nodes {n}: integration gives W = {co[1]/4:.7f}; programs A and B: {pred:.7f}")
