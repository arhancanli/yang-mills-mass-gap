"""Referee check of the shape of SlabPicture.state and SlabPicture.pair (Box.lean) by exact finite sums.

Group S3 (non-abelian, 6 elements), 2-dimensional unitary representation, Wilson action as in step-a.
The lattice has 1 time direction and d = 1 or 2 space directions with ONE site in space, so a time slice
has d space links and 1 time link.  (With d = 2 there is a plaquette inside the slice, so the half weights
of the end slices are tested.)  F and H are random complex functions of the slab, not gauge invariant.
The left sides are sums over all configurations of the periodic lattice, written with the definitions of
Box.lean (moveLinks, flipLinks, osPair).  The right sides are traces of operators on functions of one slice.
"""
import itertools, sys
import numpy as np
rng = np.random.default_rng(1)
perms = list(itertools.permutations(range(3)))
idx = {p: i for i, p in enumerate(perms)}
mul = np.array([[idx[tuple(p[q[i]] for i in range(3))] for q in perms] for p in perms])
inv = np.array([[j for j in range(6) if mul[i, j] == idx[(0, 1, 2)]][0] for i in range(6)])
chi = np.array([sum(p[i] == i for i in range(3)) - 1 for p in perms]) / 2.0      # Re tr / 2
def plaq(a, b, c, d):   # U(x,mu) U(x+mu,nu) U(x+nu,mu)^-1 U(x,nu)^-1
    return 1 - chi[mul[mul[mul[a, b], inv[c]], inv[d]]]

def run(d, M, k, s, beta):
    # link order: slice t has links (t,0)=time, (t,1..d)=space
    L = 1 + d
    n = 6 ** (L * M)
    U = np.empty((M, L, n), dtype=np.int8)
    a = np.arange(n)
    for t in range(M):
        for m in range(L):
            U[t, m] = a % 6; a = a // 6
    act = np.zeros(n)
    for t in range(M):
        for i in range(1, L):
            act += plaq(U[t, 0], U[(t + 1) % M, i], U[t, 0], U[t, i])      # one site in space: next_i x = x
            for j in range(i + 1, L):
                act += plaq(U[t, i], U[t, j], U[t, i], U[t, j])
    w = np.exp(-beta * act) / 6.0 ** (L * M)
    Z = w.sum()
    # a slab function on [0,k]: space links at times 0..k, time links at times 0..k-1
    nl = d * (k + 1) + k
    tF, tH = [rng.normal(size=6 ** nl) + 1j * rng.normal(size=6 ** nl) for _ in range(2)]
    def ev(table, V):
        c = 0
        for t in range(k + 1):
            for i in range(1, L): c = c * 6 + V[t][i]
        for t in range(k): c = c * 6 + V[t][0]
        return table[c]
    I = lambda x: x.astype(np.int64)
    move = lambda s, V: [V[(t + s) % M] for t in range(M)]
    def flip(V):   # time link at t -> inverse of the time link at -(t+1); space link at t -> space link at -t
        return [[inv[V[(-(t + 1)) % M][0]]] + [V[(-t) % M][i] for i in range(1, L)] for t in range(M)]
    V = [[I(U[t, m]) for m in range(L)] for t in range(M)]
    lhs1 = (w * ev(tF, V)).sum()
    lhs2 = (w * np.conj(ev(tF, flip(V))) * ev(tH, move(s, V))).sum()
    # operators: rows = space links at the first time, columns = space links at the last time
    q = 6 ** d
    sl = [np.array([(c // 6 ** m) % 6 for c in range(q)]) for m in range(d)]
    half = np.zeros(q)
    for i in range(d):
        for j in range(i + 1, d): half += plaq(sl[i], sl[j], sl[i], sl[j])
    half = np.exp(-beta * half / 2)
    def step(v):   # kernel of one time step at time link v
        e = np.zeros((q, q))
        for i in range(d):
            e += plaq(v, sl[i][None, :], v, sl[i][:, None])
        return half[:, None] * np.exp(-beta * e) * half[None, :]
    st = [step(v) for v in range(6)]
    T = sum(st) / 6 / q
    def op(table):   # X_F as an operator on L^2 of the slice with normalised counting measure
        X = np.zeros((q, q), dtype=complex)
        for path in itertools.product(range(q), repeat=k + 1):
            for vs in itertools.product(range(6), repeat=k):
                c = 0
                for t in range(k + 1):
                    for i in range(d): c = c * 6 + sl[i][path[t]]
                for t in range(k): c = c * 6 + vs[t]
                x = table[c]
                for t in range(k): x = x * st[vs[t]][path[t], path[t + 1]] / 6 / q
                X[path[0], path[-1]] += x
        return X
    P = np.linalg.matrix_power
    XF, XH = op(tF), op(tH)
    one = op(np.ones(6 ** nl))
    ev_ = np.linalg.eigvalsh((T + T.T) / 2)
    r = [abs(Z - np.trace(P(T, M))) / Z, abs(one - P(T, k)).max(), abs(T - T.T).max(), max(0, -ev_.min()),
         abs(lhs1 - np.trace(XF @ P(T, M - k))) / abs(lhs1),
         abs(lhs2 - np.trace(XF.conj().T @ P(T, s) @ XH @ P(T, M - 2 * k - s))) / abs(lhs2)]
    # planted errors: no inverse in the flip of the time links; one power of T too many
    bad = lambda V: [[V[(-(t + 1)) % M][0]] + [V[(-t) % M][i] for i in range(1, L)] for t in range(M)]
    lhs3 = (w * np.conj(ev(tF, bad(V))) * ev(tH, move(s, V))).sum()
    p = [abs(lhs3 - lhs2) / abs(lhs2),
         abs(lhs2 - np.trace(XF.conj().T @ P(T, s + 1) @ XH @ P(T, M - 2 * k - s))) / abs(lhs2)]
    print(f"d={d} M={M} k={k} s={s} beta={beta}: max error {max(r):.1e}   planted: no inverse {p[0]:.1e}, extra step {p[1]:.1e}")
    return max(r) < 1e-10 and min(p) > 1e-6

ok = all([run(1, 3, 1, 0, 0.7), run(1, 4, 1, 0, 1.3), run(1, 4, 1, 1, 1.3), run(2, 3, 1, 0, 0.9)])
print("RESULT", "OK" if ok else "FAIL"); sys.exit(not ok)
