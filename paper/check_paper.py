"""Checks for PAPER.md. Floating point, one program, sanity checks and not proofs.
A  constants of Lemma 3.1 (joining the 1/46 test to the 2^-13 test).
B  the adjoint Casimir C_A = h dim(rho)/T(rho) and the exponents C_0 = 24 pi^2/(11 C_A), for the groups of the table,
   from Cartan data (Weyl dimension formula, Casimir (lam, lam + 2 rho)/2 with long roots of length^2 2).
C  rate of the stationary column A_0 when the depth grows by one level (Lemma 6.1): formula (8.15), L = 3, J = 4.
"""
import itertools, math, sys
import numpy as np
from fractions import Fraction as Fr

def partA():
    g0 = 0.01095                                       # the value of gamma stated in Lemma 3.1, from S <= 0.01099
    ok = (90*0.01099 <= math.exp(-g0), math.exp(-g0*2**7)/45 <= 1/108, 2431/2025*math.exp(-g0*2**10) <= 1.7e-5, 1.7e-5 < min(2**-13, 1/6912), g0 >= 0.0109)
    print("A stated inequalities of Lemma 3.1 with gamma = 0.01095:", ok, " planted gamma = 0.01096:", 90*0.01099 <= math.exp(-0.01096))
    e = math.exp(1/46) - 1
    t = (1 - math.sqrt(1 - e*e))/e                     # smaller root of 2t/(1+t^2) = e
    g = -math.log(90*t)
    print(f"A t = {t:.6f}  90t = {90*t:.5f}  gamma = {g:.5f}")
    ok8 = [k for k in range(1, 30) if (1/45)*math.exp(-g*2**(k-1)) <= 1/108][0]
    D = lambda k: 2431*((1/45)*math.exp(-g*2**k/2))**2
    k13 = [k for k in range(ok8, 30) if D(k) < 2**-13][0]
    print(f"A first k with P(L_(k-1)) <= 1/108: {ok8};  first k with D(L_k) < 2^-13: {k13}, D = {D(k13):.2e}; 2431/2025 = {2431/2025:.4f}, 2000*2431/2025 = {2000*2431/2025:.0f}")
    print(f"A 2431/8192 = {2431/8192:.4f}, -log = {-math.log(2431/8192):.4f} (>= log 2 = {math.log(2):.4f})")

def cartan(typ, n):
    C = [[2 if i == j else 0 for j in range(n)] for i in range(n)]
    def link(i, j, a=-1, b=-1): C[i][j] = a; C[j][i] = b
    if typ in "ABCFG":
        for i in range(n-1): link(i, i+1)
    if typ == "B": C[n-2][n-1] = -2                    # last root short
    if typ == "C": C[n-1][n-2] = -2                    # last root long
    if typ == "F": C[1][2] = -2                        # roots 1,2 long, 3,4 short
    if typ == "G": C[1][0] = -3                        # root 1 short, root 2 long
    if typ == "D":
        for i in range(n-2): link(i, i+1)
        link(n-3, n-1)
    if typ == "E":                                     # Bourbaki: 1-3-4-5-6-7-8, 2-4
        chain = [0] + list(range(2, n))
        for a, b in zip(chain, chain[1:]): link(a, b)
        link(1, 3)
    return C

def data(typ, n, lam):
    """dim g, dual Coxeter number, dim rho, T(rho) from the Cartan matrix C_ij = 2(a_i,a_j)/(a_j,a_j)... C_ij = <a_i, a_j^vee>"""
    C = cartan(typ, n)
    # squared lengths: C_ij/C_ji = |a_i|^2/|a_j|^2
    l2 = [None]*n; l2[0] = Fr(1); todo = [0]
    while todo:
        i = todo.pop()
        for j in range(n):
            if C[i][j] != 0 and l2[j] is None:
                l2[j] = l2[i]*Fr(C[j][i], C[i][j]); todo.append(j)
    m = max(l2); l2 = [x*2/m for x in l2]
    roots = {tuple(1 if i == j else 0 for j in range(n)) for i in range(n)}; new = set(roots)
    refl = lambda r, i: tuple(r[k] - (sum(r[j]*C[j][i] for j in range(n)) if k == i else 0) for k in range(n))
    while new:
        nx = set()
        for r in new:
            for i in range(n):
                s = refl(r, i)
                if min(s) >= 0 and s not in roots: nx.add(s)
        roots |= nx; new = nx
    # (weight in fundamental coords w, root r) = sum w_i r_i |a_i|^2/2
    ip = lambda w, r: sum(Fr(w[i])*r[i]*l2[i]/2 for i in range(n))
    rho = [1]*n
    dim = lambda w: math.prod([ip([a+b for a, b in zip(w, rho)], r)/ip(rho, r) for r in roots])
    # invert Cartan to express a weight in simple roots
    A = [[Fr(C[j][i]) for j in range(n)] + [Fr(0)] for i in range(n)]
    def roots_coords(w):
        M = [row[:n] + [Fr(w[i])] for i, row in enumerate(A)]
        for c in range(n):
            p = next(r for r in range(c, n) if M[r][c] != 0); M[c], M[p] = M[p], M[c]
            M[c] = [x/M[c][c] for x in M[c]]
            for r in range(n):
                if r != c and M[r][c] != 0: M[r] = [x - M[r][c]*y for x, y in zip(M[r], M[c])]
        return [M[i][n] for i in range(n)]
    cas = lambda w: ip([a+2 for a in w], roots_coords(w))/2
    dg = 2*len(roots) + n
    top = max(roots, key=sum); adj = [sum(top[j]*C[j][i] for j in range(n)) for i in range(n)]
    h = cas(adj); d = sum(dim(w) for w in lam); T = sum(dim(w)*cas(w) for w in lam)/dg
    return dg, h, d, T

def partB():
    f = lambda n, *i: [1 if k+1 in i else 0 for k in range(n)]
    L = [("SU(2)", "A", 1, [f(1,1)]), ("SU(3)", "A", 2, [f(2,1)]), ("SU(4)", "A", 3, [f(3,1)]), ("SU(5)", "A", 4, [f(4,1)]),
         ("Sp(2)", "C", 2, [f(2,1)]), ("Sp(3)", "C", 3, [f(3,1)]), ("Spin(7)", "B", 3, [f(3,3)]), ("Spin(9)", "B", 4, [f(4,4)]),
         ("Spin(8)", "D", 4, [f(4,3), f(4,4)]), ("Spin(10)", "D", 5, [f(5,4), f(5,5)]), ("G2", "G", 2, [f(2,1)]), ("F4", "F", 4, [f(4,4)]),
         ("E6", "E", 6, [f(6,1)]), ("E7", "E", 7, [f(7,7)]), ("E8", "E", 8, [f(8,8)])]
    for name, t, n, lam in L:
        dg, h, d, T = data(t, n, lam); CA = h*d/T; c0 = 24*math.pi**2/(11*float(CA))
        print(f"B {name:9s} dim g {dg:3d} h {str(h):3s} dim rho {str(d):4s} T {str(T):4s} C_A {str(CA):4s} C_0 {c0:.4f}  3/2 C_0 {1.5*c0:.4f}")

def G(n, p, L, J, kap, d):
    """potential covariance with n levels above, (17.1), constant J, diagonal entries, real p != 0; p has shape (..., d)"""
    def fsum(M, denom):
        r = np.arange(-(M-1)//2, (M-1)//2 + 1) if M > 1 else np.array([0])
        k = [(p[i] + 2*np.pi*r)/M for i in range(d)]
        def B(u, h): 
            s = np.sin(u/2); return np.where(np.abs(s) < 1e-15, 1.0, np.sin(h*u/2)/(h*np.where(np.abs(s) < 1e-15, 1, s)))
        b2 = [B(x, M)**(2*J) for x in k]; T2 = [(M*B(x, M))**2 for x in k]; D1 = [4*np.sin(x/2)**2 for x in k]
        out = np.zeros(d)
        if not denom:
            s = [x.sum() for x in b2]; st = [(x*y).sum() for x, y in zip(b2, T2)]
            return np.array([st[i]*math.prod(s[j] for j in range(d) if j != i) for i in range(d)])/M**d
        # with 1/Delta: loop over the first d-2 axes, vectorise the last two
        a, c = d-2, d-1
        W = b2[a][:, None]*b2[c][None, :]; DD = D1[a][:, None] + D1[c][None, :]
        for idx in itertools.product(range(len(r)), repeat=d-2):
            w = math.prod(b2[i][idx[i]] for i in range(d-2)) if d > 2 else 1.0
            if w < 1e-30: continue
            X = W*w/(DD + sum(D1[i][idx[i]] for i in range(d-2)))
            S = X.sum()
            for i in range(d-2): out[i] += T2[i][idx[i]]*S
            out[a] += (X*T2[a][:, None]).sum(); out[c] += (X*T2[c][None, :]).sum()
        return out/M**d
    g = fsum(L**n, True)
    for r in range(n): g = g + fsum(L**r, False)/kap
    return g

def A0(n, p, L, J, kap, d):
    """stationary column (8.15) for one step whose input lattice has n levels above it"""
    q1 = np.exp(1j*p) - 1; Gp = G(n+1, p, L, J, kap, d)
    rho = (np.abs(q1)**2/Gp).sum(); Kp = np.diag(1/Gp) - np.outer(q1/Gp, q1.conj()/Gp)/rho
    lam = (q1.conj()/Gp)/rho
    al = list(itertools.product(range(-(L-1)//2, (L-1)//2+1), repeat=d)); rows = []
    for l in al:
        k = (p + 2*np.pi*np.array(l))/L
        e = np.array([np.exp(1j*k[i]*np.arange(L)).sum() for i in range(d)])
        b = np.prod([math.sin(L*x/2)/(L*math.sin(x/2)) for x in k])**J
        rows.append((G(n, k, L, J, kap, d), b, b*e, np.exp(1j*k) - 1))
    den = sum(r[1]**2*r[0].mean() for r in rows)
    out = np.array([L**(-d)*(g*f.conj())[:, None]*Kp + np.outer(q, b*g.mean()/den*lam) for g, b, f, q in rows])
    resp = sum(np.diag(r[2])@a for r, a in zip(rows, out))          # Q_1 A_0 = I - K'/kappa
    return out, np.abs(resp - (np.eye(d) - Kp/kap)).max()

def partC():
    """Dimension four only. A first run also used d = 2 and did NOT decay at p = (3.0, 2.9): outside d = 4 the covariance (17.1)
    scales like M^(4-d), so in d = 2 it grows by 9 per level and the small depths are a transient. The planted line shows this growth."""
    L, J, kap = 3, 4, 1.0
    g = [G(n, np.array([1.1, -0.7]), L, J, kap, 2)[0] for n in range(5)]
    print("C planted d=2 (wrong dimension): covariance by depth " + " ".join(f"{x:.2e}" for x in g) + "  (grows by 9, no limit)")
    for p in ([1.1, -0.7, 0.4, 2.0], [0.02, 0.013, -0.01, 0.017], [3.0, 2.9, 2.8, -3.1], [math.pi - 1e-3]*4, [3.0, 0.1, -0.2, 2.5]):
        As = [A0(n, np.array(p), L, J, kap, 4) for n in range(5)]
        df = [np.abs(As[n+1][0] - As[n][0]).max() for n in range(4)]
        print(f"C d=4 p={[round(x, 3) for x in p]} identity defect {max(a[1] for a in As):.0e}  |A0(n+1)-A0(n)| " + " ".join(f"{x:.2e}" for x in df)
              + "  ratios " + " ".join(f"{a/b:.2f}" for a, b in zip(df, df[1:])))

partA(); partB(); partC()
