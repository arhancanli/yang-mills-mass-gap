"""Frustration of a covariantly constant colour direction on a rough wall (MODEL input).

n x n open grid, a random SO(3) connection R_xy = exp(phi * gaussian axis-angle) on
each link (the adjoint image of rough SU(2) wall links). E(Y) = sum_links |Y_x - R_xy Y_y|^2
over unit-vector fields Y. A covariantly constant Y (E = 0) exists iff the connection
is flat or all holonomies fix a common axis. Minimised by repeated local updates
Y_x <- normalise(sum_y R_xy Y_y) from 8 starts; prints min E per link divided by phi^2.
Controls: flat connection (pure gauge) and abelian connection (rotations about z).
"""
import numpy as np
rng = np.random.default_rng(3)

def rot(v):
    th = np.linalg.norm(v, axis=-1, keepdims=True) + 1e-300
    k = v / th; th = th[..., 0]
    K = np.zeros(v.shape[:-1] + (3, 3))
    K[..., 0, 1] = -k[..., 2]; K[..., 0, 2] = k[..., 1]; K[..., 1, 2] = -k[..., 0]
    K = K - np.swapaxes(K, -1, -2)
    I = np.eye(3)
    return I + np.sin(th)[..., None, None] * K + (1 - np.cos(th))[..., None, None] * (K @ K)

def energy_min(Rh, Rv, n, starts=8, sweeps=400):
    best = np.inf
    for s in range(starts):
        Y = rng.standard_normal((n, n, 3)); Y /= np.linalg.norm(Y, axis=-1, keepdims=True)
        for it in range(sweeps):
            for par in (0, 1):
                F = np.zeros_like(Y)
                # horizontal links (x,y)-(x+1,y): term |Y_x - Rh Y_{x+1}|^2
                F[:-1] += np.einsum('ijab,ijb->ija', Rh, Y[1:])
                F[1:] += np.einsum('ijba,ijb->ija', Rh, Y[:-1])
                F[:, :-1] += np.einsum('ijab,ijb->ija', Rv, Y[:, 1:])
                F[:, 1:] += np.einsum('ijba,ijb->ija', Rv, Y[:, :-1])
                mask = ((np.add.outer(np.arange(n), np.arange(n)) % 2) == par)[..., None]
                Fn = F / (np.linalg.norm(F, axis=-1, keepdims=True) + 1e-300)
                Y = np.where(mask, Fn, Y)
        E = (np.linalg.norm(Y[:-1] - np.einsum('ijab,ijb->ija', Rh, Y[1:]), axis=-1) ** 2).sum() \
          + (np.linalg.norm(Y[:, :-1] - np.einsum('ijab,ijb->ija', Rv, Y[:, 1:]), axis=-1) ** 2).sum()
        best = min(best, E)
    return best

nlinks = lambda n: 2 * n * (n - 1)
print(f"{'case':>9} {'n':>3} {'phi':>5} {'E/(links phi^2)':>16}")
for phi in (0.1, 0.3):
    for n in (8, 16, 32):
        Rh = rot(phi * rng.standard_normal((n - 1, n, 3)))
        Rv = rot(phi * rng.standard_normal((n, n - 1, 3)))
        print(f"{'random':>9} {n:3d} {phi:5.2f} {energy_min(Rh, Rv, n)/(nlinks(n)*phi**2):16.4f}")
n = 16; phi = 0.3
g = rot(np.pi * rng.standard_normal((n, n, 3)))  # pure gauge: R_xy = g_x g_y^T
Rh = g[:-1] @ np.swapaxes(g[1:], -1, -2); Rv = g[:, :-1] @ np.swapaxes(g[:, 1:], -1, -2)
print(f"{'flat':>9} {n:3d} {'-':>5} {energy_min(Rh, Rv, n)/nlinks(n):16.2e}  (per link, not /phi^2)")
z = np.zeros((n - 1, n, 3)); z[..., 2] = phi * rng.standard_normal((n - 1, n))
z2 = np.zeros((n, n - 1, 3)); z2[..., 2] = phi * rng.standard_normal((n, n - 1))
print(f"{'abelian':>9} {n:3d} {phi:5.2f} {energy_min(rot(z), rot(z2), n)/(nlinks(n)*phi**2):16.2e}")
