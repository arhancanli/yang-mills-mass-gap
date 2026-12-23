"""Checks for the referee report on RESPONSE.md (numpy only, a few seconds).

1. Arithmetic of Theorem K and of the translation to form 2.
2. Lemma D: |Cov| <= x1^a + x1^(2T-a) + 4 t for random positive matrices and random
   contractions F, G (diagonal = functions of a slice, and general Hermitian),
   with t = Tr K1^(2T) for the same section; planted 3t in place of 4t.
3. Theorem V, refinement: if |P''| <= A^2 P on [-r, 1+r] and P >= 0 there, then
   |P'/P| <= A coth(A r) on [0,1] (sharp, attained by sinh); so sqrt(2) A needs
   A r >= arccoth(sqrt 2) = 0.881, and a domain of length 0 allows any slope.
"""
import numpy as np
rng = np.random.default_rng(11)
ok = True

# 1. arithmetic
C0 = 12 * np.pi ** 2 / 44          # (3/2) C0 = 18 pi^2/44 = 4.0376
bar = 1.5 * C0
d0 = np.log(2) / C0                # ideal drop per doubling
eps_max = (bar - C0) * d0          # log-energy excess per ideal step
ell = d0 - np.log(2) / bar         # coupling loss per step with eps = 0
excess_actual = (bar - C0) * (d0 - ell)
print(f"1. C0 = {C0:.5f}, (3/2)C0 = {bar:.4f}, d0 = {d0:.4f}")
print(f"   eps per ideal step  = {eps_max:.4f}  (= log2/2 = {np.log(2)/2:.4f})")
print(f"   coupling loss/step  = {ell:.4f}  (= d0/3 = {d0/3:.4f}); in log energy C0*ell = {C0*ell:.4f}")
print(f"   excess per actual step (lossy chain) = {excess_actual:.4f} (= log2/3 = {np.log(2)/3:.4f})")
print(f"   Lemma W exponent 3 log2 3 = {3*np.log2(3):.4f}")
for Sigma in (1.0, 10.0, 100.0):
    R = 2.0 ** np.ceil(Sigma / np.log(2) + 1e-12)
    # s with 2 R^4.755 e^(-0.01 s/L) <= phi(0.029), so that t <= 0.029 and P <= 2t <= 0.058; units of L
    phi = 2 * np.log(1.029) - np.log(1 + 0.029 ** 2)
    sL = 100 * (np.log(2 / phi) + 3 * np.log2(3) * np.log(R))
    print(f"   phi(0.029) = {phi:.4f}; Sigma = {Sigma:6.1f}: R = 2^{int(np.log2(R))}, s/L = {sL:9.1f}, s/(L(Sigma+1)) = {sL/(Sigma+1):6.1f}")

# 2. Lemma D (covariance computed without cancellation of order-one terms:
#    in the eigenbasis, K = sum_i w_i |i><i|, w_0 = 1; Z = 1 + t;
#    Cov = F00 G00 t/Z^2 + R/Z - (F00 g + G00 f + f g)/Z^2,
#    R = sum over (i,j) != (0,0) of F_ij G_ji w_j^a w_i^b, f = sum_(i>=1) F_ii w_i^(2T).)
worst = 0.0; planted_fail = 0; trials = 0
for trial in range(400):
    n = int(rng.integers(3, 12)); T = int(rng.integers(2, 7))
    w = np.sort(rng.random(n) ** rng.uniform(1, 8))[::-1].copy(); w[0] = 1.0
    t = np.sum(w[1:] ** (2 * T)); Z = 1 + t; x1 = w[1]
    for kind in ('diag', 'herm'):
        if kind == 'diag':  # function of one slice: diagonal in the field basis, random basis change
            U = np.linalg.qr(rng.standard_normal((n, n)))[0]
            F = U.T @ np.diag(rng.uniform(-1, 1, n)) @ U; G = U.T @ np.diag(rng.uniform(-1, 1, n)) @ U
        else:
            F = rng.standard_normal((n, n)); F = F + F.T; F /= np.abs(np.linalg.eigvalsh(F)).max()
            G = rng.standard_normal((n, n)); G = G + G.T; G /= np.abs(np.linalg.eigvalsh(G)).max()
        f = np.sum(np.diag(F)[1:] * w[1:] ** (2 * T)); g = np.sum(np.diag(G)[1:] * w[1:] ** (2 * T))
        for a in range(0, 2 * T + 1):
            b = 2 * T - a
            M = F * G.T * np.outer(w ** b, w ** a)   # M_ij = F_ij G_ji w_i^b w_j^a
            R = M.sum() - M[0, 0]
            cov = abs(F[0, 0] * G[0, 0] * t / Z**2 + R / Z - (F[0, 0] * g + G[0, 0] * f + f * g) / Z**2)
            bound = x1 ** a + x1 ** b + 4 * t
            worst = max(worst, cov / bound); trials += 1
            if 0 < a < 2 * T and cov > x1 ** (2 * a) + x1 ** (2 * b) + 4 * t:
                planted_fail += 1
ok &= worst <= 1 + 1e-12
print(f"2. Lemma D: {trials} cases, largest |Cov|/bound = {worst:.3f}; planted rate doubled (x1^(2a)) violated in {planted_fail}")

# 3. Theorem V refinement
A = 1.0
def max_slope(r, trials=300):
    best = 0.0
    for _ in range(trials):
        s = np.linspace(-r, 1 + r, 4001); h = s[1] - s[0]
        theta = np.clip(rng.standard_normal(len(s)).cumsum() * 0.05, -1, 1)
        if rng.random() < 0.5:
            theta = np.sign(rng.standard_normal()) * np.ones(len(s))
        P = np.empty(len(s)); dP = np.empty(len(s))
        P[0] = 1e-12; dP[0] = rng.uniform(0, 3)  # start near zero at the left end
        for i in range(len(s) - 1):  # P'' = theta A^2 P (semi-implicit Euler)
            dP[i + 1] = dP[i] + h * theta[i] * A * A * P[i]
            P[i + 1] = P[i] + h * dP[i + 1]
        if (P < 0).any():
            continue
        inner = (s >= 0) & (s <= 1)
        best = max(best, np.max(np.abs(dP[inner] / P[inner])))
    return best
print("3. Theorem V refinement, |P''| <= A^2 P, A = 1")
for r in (0.05, 0.3, 0.881, 1.414, 3.0):
    m = max_slope(r)
    sharp = A / np.tanh(A * r)
    ok &= m <= sharp * 1.01
    print(f"   r = {r:5.3f}: largest |P'/P| on [0,1] = {m:8.3f}, A coth(A r) = {sharp:8.3f}, sqrt2 A = {np.sqrt(2):.3f}")
print("RESULT", "OK" if ok else "FAIL")
