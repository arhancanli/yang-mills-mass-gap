"""Exact counting behind the SO(3) (adjoint-action) plateau.
At large b the adjoint weight sees each plaquette only up to its sign sigma_p = +-1; Z_2 monopoles (cubes with odd sign product)
cost action, so the sign field is a closed Z_2 2-cochain. Number of closed 2-cochains = |Z^2| = 2^(dim ker delta_2).
Its contribution to P = 2 log Z(T x (2T)^3) - log Z((2T)^4) is 2 log|Z^2(box 1)| - log|Z^2(box 2)|, which should equal
log(|H^2| |H^0| / |H^1|) = log 8 in 4D (extensive parts cancel, V_2 = 2 V_1).  Also d = 2, 3 for comparison. GF(2) ranks by elimination."""
import numpy as np, itertools
def rank2(M):
    M = M.copy() % 2; r = 0; rows, cols = M.shape
    for c in range(cols):
        p = np.nonzero(M[r:, c])[0]
        if len(p) == 0: continue
        p = r + p[0]; M[[r, p]] = M[[p, r]]
        nz = np.nonzero(M[:, c])[0]; nz = nz[nz != r]
        M[nz] ^= M[r]; r += 1
        if r == rows: break
    return r
def cells(shape):
    d = len(shape); sites = list(itertools.product(*[range(n) for n in shape])); idx = {s: i for i, s in enumerate(sites)}
    C = {k: [(s, dirs) for s in sites for dirs in itertools.combinations(range(d), k)] for k in range(d + 1)}
    I = {k: {c: i for i, c in enumerate(C[k])} for k in C}
    def shift(s, mu): s = list(s); s[mu] = (s[mu] + 1) % shape[mu]; return tuple(s)
    def bd(c):   # boundary of a cube cell, mod 2: faces at s and s + e_mu for each mu in dirs
        s, dirs = c; out = []
        for mu in dirs:
            rest = tuple(x for x in dirs if x != mu); out += [(s, rest), (shift(s, mu), rest)]
        return out
    D = {}
    for k in range(1, d + 1):   # delta_(k-1): C^(k-1) -> C^k is the transpose of the boundary C_k -> C_(k-1)
        M = np.zeros((len(C[k]), len(C[k - 1])), np.uint8)
        for c in C[k]:
            for f in bd(c): M[I[k][c], I[k - 1][f]] ^= 1
        D[k - 1] = M
    return C, D
def logZ2(shape):
    C, D = cells(shape); d = len(shape)
    r = {k: rank2(D[k]) for k in D}; dims = {k: len(C[k]) for k in C}
    H = {k: dims[k] - r.get(k, 0) - r.get(k - 1, 0) for k in C}
    kerd2 = dims[2] - r.get(2, 0)
    return kerd2, H
for d in (2, 3, 4):
    for T in ((1, 2) if d == 4 else (1, 2, 3)):
        b1 = (T,) + (2 * T,) * (d - 1); b2 = (2 * T,) * d
        k1, H1 = logZ2(b1); k2, H2 = logZ2(b2)
        val = (2 * k1 - k2) * np.log(2)
        print("d=%d T=%d: dim H^k(box1) = %s, H^k(box2) = %s | 2 log|Z^2_1| - log|Z^2_2| = %.6f = log %.4g | expected log(|H2||H0|/|H1|) = log %d"
              % (d, T, [H1[k] for k in range(d + 1)], [H2[k] for k in range(d + 1)], val, np.exp(val), 2 ** (H1[2] + H1[0] - H1[1])), flush=True)
print("RESULT done")
