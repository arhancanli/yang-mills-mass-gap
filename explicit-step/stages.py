#!/usr/bin/env python3
# Free-field gaps (floating point) of the block-factor-2 step in 4D, flat background, one colour; and the size of a sparse set of links.
import numpy as np, itertools
from scipy.optimize import milp, LinearConstraint, Bounds
D = 4; S = list(itertools.product((0, 1), repeat=D)); sid = {s: i for i, s in enumerate(S)}
lid = {(s, m): i for i, (s, m) in enumerate((s, m) for s in S for m in range(D))}
odd = [sum(s) for s in S]
cls = np.array([max(sum(s), sum(s)+(1 if s[m] == 0 else -1)) for (s, m) in lid])   # skeleton class of a link: 4 = spoke of a 4-cell, ...
def step(s, m):
    t = list(s); t[m] ^= 1; return tuple(t), (1 if s[m] == 1 else 0)
def ops(k):
    d0 = np.zeros((64, 16), complex); P = []
    for (s, m), l in lid.items():
        t, w = step(s, m); d0[l, sid[t]] += np.exp(1j*k[m]*w); d0[l, sid[s]] -= 1
    for s in S:
        for m in range(D):
            for n in range(m):
                r = np.zeros(64, complex); a, wa = step(s, m); b, wb = step(s, n)
                r[lid[s, m]] += 1; r[lid[a, n]] += np.exp(1j*k[m]*wa); r[lid[b, m]] -= np.exp(1j*k[n]*wb); r[lid[s, n]] -= 1; P.append(r)
    d1 = np.array(P); return d0, d1
def orth(B, tol=1e-9):  # orthonormal basis of the column span
    u, s, _ = np.linalg.svd(B, full_matrices=False); return u[:, s > tol]
def comp(T, B):         # orthonormal basis of span(T) minus span(B), B inside span(T); T orthonormal
    C = T.conj().T@B; u, s, _ = np.linalg.svd(C, full_matrices=True); r = (s > 1e-9).sum(); return T@u[:, r:]
def schur(Q, keep, out):
    return Q[np.ix_(keep, keep)] - Q[np.ix_(keep, out)]@np.linalg.pinv(Q[np.ix_(out, out)], rcond=1e-9)@Q[np.ix_(out, keep)]
def gaps(k):
    d0, d1 = ops(k); Q = d1.conj().T@d1; I = np.eye(64); r = []
    for c in (4, 3, 2):   # stage: links of class c given the lower skeleton, higher classes integrated out
        hi = np.where(cls > c)[0]; me = np.where(cls == c)[0]
        q = Q[np.ix_(me, me)] if len(hi) == 0 else schur(Q, me, hi)
        g = d0[np.ix_(me, [i for i in range(16) if odd[i] == c])]; H = comp(np.eye(len(me)), orth(g)); r.append(np.linalg.eigvalsh(H.conj().T@q@H)[0])
    T = [I[:, i] for i in np.where(cls > 1)[0]]
    for m in range(D):    # coarse edge: two halves with fixed product
        s = tuple([0]*D); t, _ = step(s, m); v = np.zeros(64, complex); v[lid[s, m]] = 1; v[lid[t, m]] = -1; T.append(v/np.sqrt(2))
    T = np.array(T).T; G = orth(d0[:, [i for i in range(16) if odd[i] > 0]]); H = comp(T, G); r.append(np.linalg.eigvalsh(H.conj().T@Q@H)[0]); dims = H.shape[1]
    tree = [l for (s, m), l in lid.items() if cls[l] > 1 and not (s[m] == 0 and all(s[n] == 0 for n in range(m+1, D)))]  # hierarchical tree gauge
    r.append(np.linalg.eigvalsh(Q[np.ix_(tree, tree)])[0]); return r, dims, len(tree)
best = np.full(5, 9.); arg = [None]*5
grid = [0, np.pi/3, 2*np.pi/3, np.pi, 4*np.pi/3, 5*np.pi/3]
for k in itertools.product(grid, repeat=4):
    if k[0] > np.pi: continue
    r, dims, nt = gaps(np.array(k)+1e-7)
    for i, v in enumerate(r):
        if v < best[i]: best[i] = v; arg[i] = np.round(np.array(k)/np.pi, 2)
print("horizontal dimension of the full fibre per cell:", dims, "(45 expected); free links in the tree gauge:", nt)
for n, v, a in zip(("4-cell spokes given walls", "3-cell spokes given 2-skeleton (4-cells integrated)", "2-cell spokes given edges (3-, 4-cells integrated)", "whole fibre given decimated block field", "same, hierarchical tree gauge"), best, arg): print("  gap %-52s %.4f at k/pi = %s" % (n, v, a))
rows = []
for s in S:
    for m in range(D):
        for n in range(m):
            r = np.zeros(64)
            for l in (lid[s, m], lid[step(s, m)[0], n], lid[step(s, n)[0], m], lid[s, n]): r[l] = 1
            rows.append(r)
res = milp(-np.ones(64), constraints=LinearConstraint(np.array(rows), -np.inf, 1), integrality=np.ones(64), bounds=Bounds(0, 1), options=dict(time_limit=60))
print("largest period-2 set of links with no two in one plaquette: %d of 64 (upper bound 16); solver status %d" % (round(-res.fun), res.status))
