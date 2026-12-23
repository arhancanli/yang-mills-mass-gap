"""Z2 lattice gauge theory in 2+1 dimensions: the flux obstruction, exactly.

Spatial slice: n x n torus (n = 2, 3). Euclidean Wilson action beta * sum U_p,
temporal gauge, transfer matrix T = V^(1/2) W V^(1/2) on the gauge-invariant
space, W = prod_links (e^beta + e^-beta X_l), V = exp(beta * sum_p U_p).
Physical basis: link configurations with the links of a maximal tree set
to +1 (one representative per gauge orbit). A tree-link flip acts as the flip
of the non-tree links in its fundamental cut.

k = T^Lt. Coarse variable u = the values of ALL plaquettes of the slice (the
finest variable made of contractible loops; block variables are coarser, so
by Lemma 2 their Dc is smaller and their F larger).
Prints P, Dc, F = P - Dc, -log p0 (p0 = weight of zero electric flux), and
checks F >= -log p0 (Theorem 4). H2(flux) = -log sum_e p_e^2 is the
Renyi-2 entropy of the electric-flux distribution (F would equal it if the
flux distribution did not depend on u). Also Dc for u = (plaquettes, holonomies),
which must equal P.
"""
import numpy as np, itertools

def build(n):
    sites = [(x, y) for x in range(n) for y in range(n)]
    sid = {s: i for i, s in enumerate(sites)}
    links = []  # (site, direction)
    for (x, y) in sites:
        links.append(((x, y), 0)); links.append(((x, y), 1))
    lid = {l: i for i, l in enumerate(links)}
    def end(l):
        (x, y), d = l
        return ((x + 1) % n, y) if d == 0 else (x, (y + 1) % n)
    # spanning tree: comb (all direction-1 links at x=0 except the last, all
    # direction-0 links except those leaving x = n-1)
    tree = set()
    for y in range(n - 1):
        tree.add(lid[((0, y), 1)])
    for y in range(n):
        for x in range(n - 1):
            tree.add(lid[((x, y), 0)])
    assert len(tree) == len(sites) - 1
    free = [i for i in range(len(links)) if i not in tree]
    nf = len(free)
    # fundamental cut of each tree link: sites on one side after removing it
    adj = {i: [] for i in range(len(sites))}
    for t in tree:
        a, b = sid[links[t][0]], sid[end(links[t])]
        adj[a].append((b, t)); adj[b].append((a, t))
    def side(t):
        a = sid[links[t][0]]
        seen = {a}; stack = [a]
        while stack:
            v = stack.pop()
            for w, tt in adj[v]:
                if tt != t and w not in seen:
                    seen.add(w); stack.append(w)
        return seen
    flipmask = []  # for each link: bitmask over free links flipped
    for i, l in enumerate(links):
        if i not in tree:
            flipmask.append(1 << free.index(i))
        else:
            S = side(i); m = 0
            for j in free:
                a, b = sid[links[j][0]], sid[end(links[j])]
                if (a in S) != (b in S):
                    m |= 1 << free.index(j)
            flipmask.append(m)
    N = 1 << nf
    states = np.arange(N)
    def linkval(st, i):
        if i in tree:
            return np.ones_like(st)
        return 1 - 2 * ((st >> free.index(i)) & 1)
    vals = np.array([linkval(states, i) for i in range(len(links))])  # (links, N)
    plaq = []
    for (x, y) in sites:
        l1 = lid[((x, y), 0)]; l2 = lid[(((x + 1) % n, y), 1)]
        l3 = lid[((x, (y + 1) % n), 0)]; l4 = lid[((x, y), 1)]
        plaq.append(vals[l1] * vals[l2] * vals[l3] * vals[l4])
    plaq = np.array(plaq)  # (n^2, N)
    hol0 = np.prod([vals[lid[((x, 0), 0)]] for x in range(n)], axis=0)
    hol1 = np.prod([vals[lid[((0, y), 1)]] for y in range(n)], axis=0)
    # centre transformations: flip direction-0 links at x = 0, resp.
    # direction-1 links at y = 0 (all crossing a line)
    om0 = 0; om1 = 0
    for y in range(n):
        om0 ^= flipmask[lid[((0, y), 0)]]
    for x in range(n):
        om1 ^= flipmask[lid[((x, 0), 1)]]
    return N, flipmask, plaq, hol0, hol1, om0, om1

def run(n, beta, Lt, data):
    N, flipmask, plaq, hol0, hol1, om0, om1 = data
    st = np.arange(N)
    W = np.eye(N)
    for m in flipmask:
        W = np.exp(beta) * W + np.exp(-beta) * W[:, st ^ m]
    W /= np.exp(beta) ** len(flipmask)
    v = np.exp(0.5 * beta * (plaq.sum(0) - plaq.shape[0]))
    T = v[:, None] * W * v[None, :]
    with np.errstate(all='ignore'):  # Accelerate BLAS raises spurious flags
        k = np.linalg.matrix_power(T, Lt)
    assert np.isfinite(k).all()
    trk = np.trace(k); hs = np.linalg.norm(k)
    P = 2 * np.log(trk / hs)
    # Tr(k P_G) with P_G = average of the four centre transformations
    tz = {z: k[st, st ^ m].sum() / trk for z, m in
          (((0, 0), 0), ((1, 0), om0), ((0, 1), om1), ((1, 1), om0 ^ om1))}
    pe = [sum((-1) ** (e[0] * z[0] + e[1] * z[1]) * t for z, t in tz.items()) / 4
          for e in ((0, 0), (1, 0), (0, 1), (1, 1))]
    p0 = pe[0]
    H2 = -np.log(sum(p * p for p in pe))
    key = np.zeros(N, dtype=np.int64)
    for i in range(plaq.shape[0]):
        key = 2 * key + (plaq[i] > 0)
    def Dc_of(keys):
        tot = 0.0
        for kv in np.unique(keys):
            c = np.where(keys == kv)[0]
            tot += np.linalg.norm(k[np.ix_(c, c)])
        return 2 * np.log(tot / hs)
    Dc = Dc_of(key)
    key_full = 4 * key + 2 * (hol0 > 0) + (hol1 > 0)
    Dc_full = Dc_of(key_full)
    ksum = plaq.sum(0)
    Dc_energy = Dc_of(ksum)
    return P, Dc, -np.log(p0), Dc_full, Dc_energy, H2

ok = True
print(f"{'n':>2} {'Lt':>2} {'beta':>5} {'P':>8} {'Dc':>8} {'F':>8} {'-log p0':>8} {'F_energy':>8} {'P-Dc_full':>10} {'H2(flux)':>8}")
for n in (2, 3):
    data = build(n)
    for Lt in (1, 2):
        for beta in (0.2, 0.5, 0.7, 0.9, 1.2, 1.6, 2.0, 3.0):
            P, Dc, mlp0, Dcf, Dce, H2 = run(n, beta, Lt, data)
            F = P - Dc
            print(f"{n:2d} {Lt:2d} {beta:5.2f} {P:8.4f} {Dc:8.4f} {F:8.4f} {mlp0:8.4f} {P-Dce:8.4f} {P-Dcf:10.2e} {H2:8.4f}")
            ok &= F >= mlp0 - 1e-10 and abs(P - Dcf) < 1e-8 and P - Dce >= F - 1e-10
print("log 4 =", f"{np.log(4):.4f}")
print("RESULT", "OK" if ok else "FAIL")
