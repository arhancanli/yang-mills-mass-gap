"""Exact: free scalar field on the slice (2L)^3, coarse variable = averages over blocks of side s. Joint Gaussian law of the two slices:
D = sum over block momenta of artanh(rho). One mode: D = artanh(1/cosh(L w)) = log coth(L w/2) = P of an oscillator (checked below)."""
import numpy as np
from scipy.optimize import brentq
def shares(L, m2, blocks, zero=True):
    n = 2*L; p = 2*np.pi*np.arange(n)/n; ph = 4*np.sin(p/2)**2; X = np.meshgrid(ph, ph, ph, indexing='ij'); w = 2*np.arcsinh(np.sqrt(m2+X[0]+X[1]+X[2])/2)
    if not zero: w[0, 0, 0] = 1e9 if False else np.inf
    with np.errstate(all='ignore'):
        rho = np.where(np.isinf(w), 0, 1/np.cosh(np.minimum(L*w, 600))); var = np.where(np.isinf(w), 0, 1/(2*np.sinh(np.minimum(w, 600))*np.tanh(np.minimum(L*w, 600))))
    P = np.arctanh(rho).sum(); out = []
    for s in blocks:
        a = np.abs(np.array([np.exp(1j*q*np.arange(s)).mean() for q in p]))**2; W = np.einsum('i,j,k->ijk', a, a, a); nB = n//s
        f = lambda A: A.reshape(s, nB, s, nB, s, nB).sum((0, 2, 4)); S = f(W*var); C = f(W*var*rho); g = S > 1e-14; out.append(np.arctanh(C[g]/S[g]).sum()/P)
    return P, out
if __name__ == '__main__':
    x = 1.3; print('one mode: artanh(1/cosh x) = %.12f, log coth(x/2) = %.12f' % (np.arctanh(1/np.cosh(x)), -np.log(np.tanh(x/2))))
    for g, name in ((1, 'one massive scalar, P = 0.06'), (240, '240 scalars, P = 0.06 in total')):
        print(name)
        for L in (2, 3, 4, 6, 8, 12, 16):
            m2 = brentq(lambda t: g*shares(L, t, [])[0]-.06, 1e-8, 1e3); bl = [s for s in (1, 2, 3, 4, 6, 8, 12, 16) if (2*L) % s == 0 and s <= L]
            print(' L %2d  mass*L %.3f  coarse share by block side: %s' % (L, L*2*np.arcsinh(np.sqrt(m2)/2), '  '.join('%d: %.3f' % (s, q) for s, q in zip(bl, shares(L, m2, bl)[1]))))
    print('massless, zero mode left out (weak coupling, 6 copies)')
    for L in (2, 3, 4, 6, 8, 12, 16):
        bl = [s for s in (1, 2, 3, 4, 6, 8, 12, 16) if (2*L) % s == 0 and s <= L]; P, o = shares(L, 0, bl, False); print(' L %2d  6P %.3f  coarse share by block side: %s' % (L, 6*P, '  '.join('%d: %.3f' % (s, q) for s, q in zip(bl, o))))
