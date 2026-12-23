"""The race of (Z_term): width delta of the zero-free neighbourhood against the box size M that Lemma Z' then needs.
t-plane: Omega = {dist(t,[0,1]) < delta} union {|t| < t0}, R = sup|t| = 1 + delta, u = |psi(1)| = exp(-G_Omega(1,0)).
Lemma Z' (constants as in tools/TOOLS.md Lemma Z, with c M^4 for 6 n^4 R):
   |D(1)| <= [128 c M^4/(1-u)]^(1-om) [C M^4 exp(-c1 M)]^om,  om >= om0 = (1-u)/(2 log(R/t0)).
Sufficient for |D(1)| <= theta:   c1 M >= log(128 c M^4/((1-u) theta))/om0 - log(128 c/(C (1-u))).
Lower bound for G_Omega(1,0) (PROVED): inscribed rectangle [-a,1+a] x [-h,h], a^2 + h^2 <= delta^2, first transverse mode only
(all modes are positive):  G >= 4 sinh^2(k a)/sinh(k (1+2a)), k = pi/(2h).  Upper bound: strip, G <= log coth(pi/(4 delta)).
"""
import numpy as np

def G_low(dl):
    al = np.linspace(1e-4, np.pi / 2 - 1e-4, 4000); a = dl * np.sin(al); h = dl * np.cos(al); k = np.pi / (2 * h)
    # log form to avoid overflow
    lg = 2 * np.log(np.abs(np.sinh(np.minimum(k * a, 700)))) + np.log(4) - (k * (1 + 2 * a) + np.log1p(-np.exp(-2 * k * (1 + 2 * a))) - np.log(2))
    return np.exp(lg.max())

def G_up(dl): return np.log(1 / np.tanh(np.pi / (4 * dl)))

def Mstar(dl, c, C, c1, t0, theta):
    G = G_low(dl); one_u = -np.expm1(-G); om0 = one_u / (2 * np.log((1 + dl) / t0))
    M = 1.0
    for _ in range(200):   # fixed point of M = [log(128 c M^4/((1-u) theta))/om0 - log(128 c/(C(1-u)))]/c1
        Mn = (np.log(128 * c * M ** 4 / (one_u * theta)) / om0 - np.log(128 * c / (C * one_u))) / c1
        if abs(Mn - M) < 1e-9 * M: break
        M = max(Mn, 1.0)
    return M, G

if __name__ == "__main__":
    print("Green function bounds in the stadium, t-units: delta, lower bound (rectangles), upper bound (strip), ratio, pi/(2 delta)")
    for dl in (0.4, 0.3, 0.2, 0.13, 0.1, 0.06, 0.03):
        lo, up = G_low(dl), G_up(dl)
        print("  %.3f  %.3e  %.3e  %.3f  %.2f" % (dl, lo, up, lo / up, np.pi / (2 * dl)))
    # check of the rectangle formula against the strip limit (a -> infinity reproduces 2 exp(-pi/(2h)))
    h = 0.2; k = np.pi / (2 * h); a = 5.0
    print("  check: rectangle formula with a = 5, h = 0.2: %.6e, strip 2 exp(-pi/(2h)): %.6e" % (4 * np.sinh(k * a) ** 2 / np.sinh(k * (1 + 2 * a)), 2 * np.exp(-k)))
    print()
    print("Wilson test case (rho = Wilson weight on M^4 at coupling t h): c = 6 h (1+delta), t0 = b0/h with b0 = 1/500, c1 = 1, C = 100 (C and theta enter only as logs)")
    for h in (2.3, 4.55):
        for db in (0.29, 0.25, 0.14, 0.10):
            dl = db / h
            for theta in (1 / 46, 2.0 ** -13):
                M, G = Mstar(dl, 6 * h * (1 + dl), 100.0, 1.0, (1 / 500) / h, theta)
                print("  h = %.2f  delta_b = %.2f (delta_t = %.4f)  theta = %.2e:  1-u >= %.2e   M* = %.3e   log M* = %.2f   pi h/(2 delta_b) = %.2f"
                      % (h, db, dl, theta, -np.expm1(-G), M, np.log(M), np.pi * h / (2 * db)))
    print()
    print("Inverse race: smallest delta_t that Lemma Z' can use at box M (Wilson test case, h = 2.3, theta = 1/46), against (pi/2)/log M and the a-priori bounds")
    h = 2.3
    for M in (1e2, 1e3, 1e4, 1e5, 1e6, 1e8, 1e12):
        lo, hi = 1e-3, 2.0
        for _ in range(60):
            mid = (lo + hi) / 2
            if Mstar(mid, 6 * h * (1 + mid), 100.0, 1.0, (1 / 500) / h, 1 / 46)[0] <= M: hi = mid
            else: lo = mid
        # a priori: variance bound delta_t >= 1/(h sqrt(Var S)); Var S <= 6 M^4 chi with chi = per-plaquette variance <= 1 (|S_p| <= 2, crude: Var S <= (6 M^4)^2)
        print("  M = %.0e: needed delta_t = %.4f (delta_b = %.3f); (pi/2)/log M = %.4f; extensive-variance bound 1/(h sqrt(6 M^4)) = %.1e; no-clustering bound 1/(h 6 M^4) = %.1e"
              % (M, hi, hi * h, np.pi / 2 / np.log(M), 1 / (h * np.sqrt(6 * M ** 4)), 1 / (h * 6 * M ** 4)))
    print("RESULT done")
