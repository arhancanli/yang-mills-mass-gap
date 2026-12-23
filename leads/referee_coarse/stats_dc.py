"""How well can Dc be estimated from samples of the two slices' block variables?

Gaussian case only (the most favourable one): the plug-in estimate
  Dc_hat = 1/2 log det((A+B)(A-B)^-1), A, B = sample covariances, B symmetrised,
for two INDEPENDENT M-dimensional Gaussian slices (true Dc = 0), N samples.
Prints mean and spread over 200 repetitions next to sqrt(M/N).
A non-Gaussian law needs the diagonal sum_u sqrt(q(u,u)) of an M-dimensional
law, which no fixed-size sample resolves; that case is argued in the text,
not computed.
"""
import numpy as np
rng = np.random.default_rng(7)
print(f"{'M':>5} {'N':>7} {'mean Dc_hat':>12} {'std':>9} {'sqrt(M/N)':>10}")
for M in (8, 32, 128):
    for N in (2000, 20000, 200000):
        if M * N > 3e7:
            continue
        est = []
        for rep in range(200 if M * N <= 3e6 else 40):
            u0 = rng.standard_normal((N, M)); uL = rng.standard_normal((N, M))
            A = (u0.T @ u0 + uL.T @ uL) / (2 * N)
            B = (u0.T @ uL + uL.T @ u0) / (2 * N)
            s1, l1 = np.linalg.slogdet(A + B); s2, l2 = np.linalg.slogdet(A - B)
            est.append(0.5 * (l1 - l2))
        est = np.array(est)
        print(f"{M:5d} {N:7d} {est.mean():12.4e} {est.std():9.4f} {np.sqrt(M/N):10.4f}")
