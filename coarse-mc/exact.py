"""Exact values for the two solvable cases by quadrature on the class angle; u = tr W/2 in both.
ring: 2D SU(2), circle of n links, k = sum_j c_j^(nL) chi_j chi_j.  plaq: one open spatial plaquette in 2+1 dim, T = e^(bu/2) sum c_j^4 chi chi e^(bu/2)."""
import sys, numpy as np
from scipy.special import ive
def kernel(case, b, L, n=0, m=400, J=60):
    ws, wt = (.3, 2.) if case == 'plaq' else (0., 1.)                                          # weights of the plaquette test in swap.c, mask = 1
    i = np.arange(1, m+1); th = np.pi*i/(m+1); w = 2/(m+1)*np.sin(th)**2; u = np.cos(th)      # Gauss-Chebyshev 2nd kind, prob. measure
    d = np.arange(1, J+1); chi = np.sin(np.outer(th, d))/np.sin(th)[:, None]; c = ive(d, b*wt)/ive(1, b*wt)
    if case == 'ring': return u, w, (chi*c**(n*L))@chi.T
    T = np.exp(b*ws*u/2)[:, None]*((chi*c**4)@chi.T)*np.exp(b*ws*u/2); s = np.sqrt(w); A = s[:, None]*T*s
    return u, w, np.linalg.matrix_power(A, L)/s[:, None]/s
def numbers(case, b, L, n=0, R=None):
    u, w, k = kernel(case, b, L, n); s = np.sqrt(w); A = s[:, None]*k*s; Z1 = np.trace(A); Z2 = (A*A).sum(); P = 2*np.log(Z1)-np.log(Z2)
    q1 = np.diag(A)/Z1; v1 = (q1*u*u).sum()-(q1*u).sum()**2                                       # law of u in the torus of time side L
    p = A*A/Z2; q0 = p.sum(1); m0 = (q0*u).sum(); rho = ((p*np.outer(u, u)).sum()-m0**2)/((q0*u*u).sum()-m0**2)
    out = dict(P=P, var=v1, rho=rho, sumrho=(np.diag(p)/q0).sum()-1)
    if R:
        t = R/v1; z = np.linspace(-1-9/np.sqrt(t), 1+9/np.sqrt(t), 6001); dz = z[1]-z[0]
        W = np.exp(-t/2*(z[:, None]-u)**2)*np.sqrt(t/2/np.pi)
        nz = np.einsum('zi,ij,zj->z', W, p, W, optimize=True); trz = W@q1                          # ||k_z||^2/||k||^2, Tr k_z/Tr k
        D = 2*np.log(np.sqrt(np.maximum(nz, 0)).sum()*dz); Pz = 2*np.log(trz)+2*np.log(Z1)-np.log(nz)-np.log(Z2)
        g = trz > 1e-13; idn = -2*np.log((trz[g]*np.exp(-Pz[g]/2)).sum()*dz)
        # planted: z on one slice only; z drawn from the torus of time side 2L; no square root
        n1 = W@q0
        out.update(D=D, fine=P-D, identity=idn, fine_z_from_2L=-2*np.log((n1[g]*np.exp(-Pz[g]/2)).sum()*dz), no_sqrt=2*np.log(nz.sum()*dz))
        P1 = np.log(trz)+2*np.log(Z1)-np.log(n1)-np.log(Z2); out['fine_one_slice'] = -2*np.log((trz[g]*np.exp(-P1[g]/2)).sum()*dz)
    return out
if __name__ == '__main__':
    for a in (('ring', 4.0, 2, 2), ('ring', 3.0, 2, 4), ('plaq', 4.0, 2, 0)):
        for R in (1, 10): print(a, 'R=%d' % R, {x: round(float(y), 5) for x, y in numbers(*a, R=R).items()})
