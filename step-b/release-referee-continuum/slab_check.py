"""Exact finite check of the slab formula, written from the definitions in Box.lean and YMFinal.lean.
Finite groups in place of G, fewer space directions. Brute-force sum over ALL link configurations on
one side, kernels and matrix products on the other. Run: python -I slab_check.py"""
import itertools, numpy as np
rng = np.random.default_rng(7)

def perm_group(gens):
    e = tuple(range(len(gens[0]))); els = [e]; todo = [e]
    while todo:
        a = todo.pop()
        for g in gens:
            b = tuple(a[i] for i in g)
            if b not in els: els.append(b); todo.append(b)
    ix = {a: i for i, a in enumerate(els)}
    mul = np.array([[ix[tuple(a[i] for i in b)] for b in els] for a in els])
    inv = np.array([int(np.where(mul[i] == ix[e])[0][0]) for i in range(len(els))])
    return els, mul, inv
def S3():
    els, mul, inv = perm_group([(1, 0, 2), (0, 2, 1)])
    chi = np.array([sum(p[i] == i for i in range(3)) - 1. for p in els])   # 2-dimensional representation
    return mul, inv, chi / 2
def Zn(n):
    mul = np.add.outer(np.arange(n), np.arange(n)) % n
    return mul, (-np.arange(n)) % n, np.cos(2 * np.pi * np.arange(n) / n)

def run(name, group, M, space, k, s, beta):
    mul, inv, chi = group; q = len(inv); d = len(space)
    sites = list(itertools.product(range(M), *[range(a) for a in space])); sides = (M,) + tuple(space)
    links = [(x, m) for x in sites for m in range(d + 1)]; ix = {l: i for i, l in enumerate(links)}
    n = len(links); C = q ** n
    U = np.empty((n, C), np.uint8); r = np.arange(C)
    for i in range(n): U[i] = r % q; r = r // q
    def nxt(m, x): return tuple((c + 1) % sides[i] if i == m else c for i, c in enumerate(x))
    def later(t, x):
        for _ in range(t): x = nxt(0, x)
        return x
    def flip(x): return ((M - x[0]) % M,) + x[1:]
    def move(t, V): return lambda x, m: V(later(t, x), m)                       # moveLinks
    def flp(V, bad=False):                                                       # flipLinks
        def f(x, m):
            if m == 0:
                g = V(flip(nxt(0, x)), 0); return g if bad else inv[g]
            return V(flip(x), m)
        return f
    base = lambda x, m: U[ix[(x, m)]]
    def plaq(V, x, m, v): return mul[mul[mul[V(x, m), V(nxt(m, x), v)], inv[V(nxt(v, x), m)]], inv[V(x, v)]]
    S = sum(beta * (1 - chi[plaq(base, x, m, v)]) for x in sites for m in range(d + 1) for v in range(m + 1, d + 1))
    w = np.exp(-S); Z = w.mean()
    sp = [x[1:] for x in sites if x[0] == 0]
    slab = [((t,) + y, m) for t in range(k + 1) for y in sp for m in range(1, d + 1)] + \
           [((t,) + y, 0) for t in range(k) for y in sp]
    def table(): return rng.normal(size=q ** len(slab)) + 1j * rng.normal(size=q ** len(slab))
    tF, tH = table(), table()
    def fun(tab):                                # a function of the slab links only, not gauge invariant
        def f(V):
            i = 0
            for l in slab: i = i * q + V(*l).astype(np.int64)
            return tab[i]
        return f
    F, H = fun(tF), fun(tH)
    # brute force: Z * expect
    lhsF = (F(base) * w).mean()
    pair = np.conj(F(flp(base))) * H(move(s, base)); lhsP = (pair * w).mean()
    # kernels by definition: average over all links except the slices 0 and L, weight of the L steps
    def slice_ix(t):
        i = 0
        for y in sp:
            for m in range(1, d + 1): i = i * q + base((t,) + y, m).astype(np.int64)
        return i
    D = q ** (len(sp) * d)
    def Sspace(t): return sum(beta * (1 - chi[plaq(base, (t,) + y, m, v)]) for y in sp
                              for m in range(1, d + 1) for v in range(m + 1, d + 1)) if d > 1 else 0.
    def step(t):                                 # weight of one time step, half of each slice
        St = sum(beta * (1 - chi[plaq(base, (t,) + y, 0, m)]) for y in sp for m in range(1, d + 1))
        return np.exp(-St - Sspace(t) / 2 - Sspace((t + 1) % M) / 2)
    def kernel(L, f):
        W = np.ones(C)
        for t in range(L): W = W * step(t)
        key = slice_ix(0) * D + slice_ix(L); v = f * W; cnt = np.bincount(key, minlength=D * D)
        K = np.bincount(key, v.real, D * D) + 1j * np.bincount(key, v.imag, D * D)
        return (K / cnt).reshape(D, D) / D       # /D: normalised measure on the slice
    one = np.ones(C); T = kernel(1, one)
    XF, XH = kernel(k, F(base)), kernel(k, H(base)); P = np.linalg.matrix_power; Tr = np.trace
    mv = move(k, base); shifted = np.conj(F(flp(mv))) * H(move(s, mv))   # osPair F s H (moveLinks k U)
    XP = kernel(2 * k + s, shifted); rhsP = Tr(XF.conj().T @ P(T, s) @ XH @ P(T, M - 2 * k - s))
    sc = abs(lhsP)
    bad = {'no inverse on time links': (np.conj(F(flp(base, True))) * H(move(s, base)) * w).mean(),
           'no complex conjugate': (F(flp(base)) * H(move(s, base)) * w).mean()}
    badr = {'factors swapped': Tr(XH @ P(T, s) @ XF.conj().T @ P(T, M - 2 * k - s)),
            'one more power of T': Tr(XF.conj().T @ P(T, s) @ XH @ P(T, M - 2 * k - s + 1)),
            'transpose for adjoint': Tr(XF.T @ P(T, s) @ XH @ P(T, M - 2 * k - s))}
    ev = np.linalg.eigvalsh((T + T.conj().T) / 2)
    e = [abs(Tr(P(T, M)) - Z) / Z, abs(Tr(XF @ P(T, M - k)) - lhsF) / abs(lhsF), abs(rhsP - lhsP) / sc,
         np.abs(XP - XF.conj().T @ P(T, s) @ XH).max() / np.abs(XP).max(), np.abs(T - T.conj().T).max()]
    print(f"{name}: M={M} space={space} k={k} s={s} beta={beta} configurations={C}")
    print("  errors  Z=TrT^M %.1e  state %.1e  pair(trace) %.1e  pair(kernel) %.1e  T hermitian %.1e  least eigenvalue %.1e" % (*e, ev[0]))
    b = {a: abs(v - rhsP) / sc for a, v in bad.items()} | {a: abs(v - lhsP) / sc for a, v in badr.items()}
    print("  planted " + "; ".join(f"{a} {v:.2f}" for a, v in b.items()))
    return max(e) < 1e-11 and ev[0] > -1e-12, b

# A planted error can be invisible in one small case (for example Z2 has g = g^-1, and with s = M-2k-s the
# trace does not see the order), so each one must be seen in at least one case.
res = [run("S3 (two-dimensional rep), s=0", S3(), 4, (1,), 1, 0, 1.3),
       run("S3 (two-dimensional rep), s=1", S3(), 4, (1,), 1, 1, 1.3),
       run("Z3, two sites in space", Zn(3), 3, (2,), 1, 0, 0.9),
       run("Z3, five time steps, k=1, s=1", Zn(3), 5, (1,), 1, 1, 0.7),
       run("Z3, five time steps, k=2, s=0", Zn(3), 5, (1,), 2, 0, 0.7),
       run("Z2, two space directions, two sites", Zn(2), 3, (2, 1), 1, 0, 0.8),
       run("S3, two space directions", S3(), 3, (1, 1), 1, 0, 1.1)]
seen = {a: max(b[a] for _, b in res) for a in res[0][1]}
print("largest effect of each planted error:", "; ".join(f"{a} {v:.2f}" for a, v in seen.items()))
print("RESULT", "OK" if all(r[0] for r in res) and min(seen.values()) > 0.1 else "FAIL")
