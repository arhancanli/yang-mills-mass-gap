"""Lemma W and Theorem G on the 2D Ising torus (exact transfer-matrix spectra, numpy).

The 2D Ising model on an n x w torus at coupling K > 0 is a theory as in OVERLAP
Theorem 1 (Z depends only on the set of sides, symmetric transfer matrix >= 0).
Z(n;w) = sum_i lambda_i(w)^n with lambda the spectrum of the width-w transfer matrix.
In 2D the section has one side, so Lemma W reads
   p(s;2a) <= 2 p(s;a) + p(2s;2s)   for a >= 2s,
with p(n;w) = 2 log Z(n;w) - log Z(2n;w).  We also check the chain p(s;2^i * 2s) <= 3^i p(s;2s)
(here 2^i, since in 2D there is one side to double: the bound is 3^i).
Theorem G: v = h * sum of spins of one row, |v - c| <= a = |h| w; check e^(-2a) <= x_k'/x_k <= e^(2a).
"""
import numpy as np

def spectrum(K, w, h=0.0):
    N = 2 ** w
    s = 1 - 2 * ((np.arange(N)[:, None] >> np.arange(w)) & 1)      # spins, shape (N, w)
    row = K * np.sum(s * np.roll(s, 1, axis=1), axis=1) + h * s.sum(axis=1)
    inter = K * (s @ s.T)                                          # vertical bonds
    D = np.exp(row / 2)
    T = D[:, None] * np.exp(inter) * D[None, :]
    lam = np.linalg.eigvalsh(T)[::-1]
    return np.clip(lam, 0, None)

def logZ(lam, n):
    l0 = lam[0]
    return n * np.log(l0) + np.log1p(np.sum((lam[1:] / l0) ** n))

def p(lam, n):
    return 2 * logZ(lam, n) - logZ(lam, 2 * n)

def main():
  ok = True
  worst = 0.0; cases = 0
  print("Lemma W, 2D Ising: ratio = p(s;2a) / [2 p(s;a) + p(2s;2s)]")
  for K in (0.25, 0.35, 0.40, 0.44, 0.50, 0.60):
      spec = {}
      def S(w):
          if w not in spec:
              spec[w] = spectrum(K, w)
          return spec[w]
      def Zset(u, v):              # log Z on the torus with sides {u, v}: transfer along the longer side
          return logZ(S(min(u, v)), max(u, v))
      def p_sec(time, sec):        # p(time; sec) = 2 log Z({time, sec}) - log Z({2 time, sec})
          return 2 * Zset(time, sec) - Zset(2 * time, sec)
      for s in (1, 2, 3, 4, 5):
          for a in range(2 * s, 2 * s + 9):
              lhs = p_sec(s, 2 * a)
              rhs = 2 * p_sec(s, a) + p_sec(2 * s, 2 * s)
              r = lhs / rhs; worst = max(worst, r); cases += 1
          base = p_sec(s, 2 * s)
          for i in range(1, 6):
              ok &= p_sec(s, 2 * s * 2 ** i) <= 3 ** i * base * (1 + 1e-12)
      print(f"   K = {K:.2f}: running max ratio {worst:.4f}; p(2;4) = {p_sec(2, 4):.3e}, p(4;8) = {p_sec(4, 8):.3e}")
  ok &= worst <= 1 + 1e-12
  print(f"   {cases} cases, largest ratio {worst:.4f}; chain 3^i: {'holds' if ok else 'FAILS'}")

  # p decreases in time (used in Lemma W), real times, every width
  mono = True
  for K in (0.3, 0.44, 0.6):
      for w in (3, 6, 9):
          lam = spectrum(K, w)
          ns = np.linspace(1, 30, 300)
          ps = np.array([p(lam, n) for n in ns])
          mono &= bool(np.all(np.diff(ps) <= 1e-13))
  print(f"   p(n;w) nonincreasing in real n: {mono}")
  ok &= mono

  # Theorem G
  worstG = 0.0
  for K in (0.3, 0.44, 0.6):
      for w in (4, 6, 8):
          lam = spectrum(K, w)
          for h in (0.01, 0.05, 0.2):
              lp = spectrum(K, w, h)
              a = abs(h) * w     # |v - 0| <= a
              k = min(40, len(lam) - 1)
              r = np.log((lp[1:k] / lp[0]) / (lam[1:k] / lam[0])) / (2 * a)
              worstG = max(worstG, np.max(np.abs(r)))
  ok &= worstG <= 1 + 1e-9
  print(f"Theorem G: largest |log(x_k'/x_k)| / (2a) = {worstG:.3f}  (must be <= 1)")
  print("RESULT", "OK" if ok else "FAIL")

if __name__ == "__main__":
    main()
