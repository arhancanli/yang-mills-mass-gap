/* 4D SU(2) Wilson lattice gauge theory with one coupling per plane: beta_12 = B, beta_13 = beta_14 = beta_23 =
   beta_24 = eps, beta_34 = e34.  Heat bath (Kennedy-Pendleton / rejection) plus over-relaxation.
   Measures W(r) = < (1/2) tr of the 1 x r loop >, the short side in direction 3 or 4, the long side in direction 1 or 2
   (averaged over all positions and the four mixed orientations), and the effective mass log W(r)/W(r+1).
   frozen = 1: links in directions 1, 2 are fixed to the identity (the corner B = infinity, trivial holonomy); then
   W(r) is exactly the two-point function of the O(4) model of coupling eps along a line.
   Floating point / Monte Carlo, one program; not a proof.
   cc -O3 -o aniso_mc aniso_mc.c -lm
   ./aniso_mc L1 L2 L3 L4 B eps e34 frozen ntherm nmeas every R seed                                              */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>

typedef struct { double a[4]; } Q;
static int L[4], V; static int *nb_up, *nb_dn; static Q *U; static double beta[4][4];
static uint64_t s[2];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static double ran(void) { uint64_t s0 = s[0], s1 = s[1], r = s0 + s1; s1 ^= s0; s[0] = rotl(s0, 55) ^ s1 ^ (s1 << 14); s[1] = rotl(s1, 36);
  return ((r >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static inline Q mul(Q x, Q y) { Q z;
  z.a[0] = x.a[0]*y.a[0] - x.a[1]*y.a[1] - x.a[2]*y.a[2] - x.a[3]*y.a[3];
  z.a[1] = x.a[0]*y.a[1] + x.a[1]*y.a[0] + x.a[2]*y.a[3] - x.a[3]*y.a[2];
  z.a[2] = x.a[0]*y.a[2] - x.a[1]*y.a[3] + x.a[2]*y.a[0] + x.a[3]*y.a[1];
  z.a[3] = x.a[0]*y.a[3] + x.a[1]*y.a[2] - x.a[2]*y.a[1] + x.a[3]*y.a[0]; return z; }
static inline Q dag(Q x) { x.a[1] = -x.a[1]; x.a[2] = -x.a[2]; x.a[3] = -x.a[3]; return x; }
static inline Q add(Q x, Q y, double c) { for (int i = 0; i < 4; i++) x.a[i] += c * y.a[i]; return x; }
static inline Q one(void) { Q z = {{1, 0, 0, 0}}; return z; }
#define LINK(x, mu) U[4 * (x) + (mu)]

static void geom(void) {
  V = L[0] * L[1] * L[2] * L[3]; nb_up = malloc(sizeof(int) * 4 * V); nb_dn = malloc(sizeof(int) * 4 * V);
  for (int x = 0; x < V; x++) { int c[4], r = x; for (int m = 0; m < 4; m++) { c[m] = r % L[m]; r /= L[m]; }
    for (int m = 0; m < 4; m++) { int cu[4], cd[4]; for (int k = 0; k < 4; k++) cu[k] = cd[k] = c[k];
      cu[m] = (c[m] + 1) % L[m]; cd[m] = (c[m] + L[m] - 1) % L[m];
      int iu = 0, id = 0; for (int k = 3; k >= 0; k--) { iu = iu * L[k] + cu[k]; id = id * L[k] + cd[k]; }
      nb_up[4 * x + m] = iu; nb_dn[4 * x + m] = id; } }
}
/* sum over planes of beta_{mu nu} times staples, so that the local weight is exp((1/2) tr(U S)) */
static Q staple(int x, int mu) {
  Q S = {{0, 0, 0, 0}};
  for (int nu = 0; nu < 4; nu++) { if (nu == mu || beta[mu][nu] == 0) continue;
    int xp = nb_up[4 * x + mu], xn = nb_up[4 * x + nu], xd = nb_dn[4 * x + nu], xpd = nb_dn[4 * xp + nu];
    Q f = mul(mul(LINK(xp, nu), dag(LINK(xn, mu))), dag(LINK(x, nu)));
    Q b = mul(mul(dag(LINK(xpd, nu)), dag(LINK(xd, mu))), LINK(xd, nu));
    S = add(S, f, beta[mu][nu]); S = add(S, b, beta[mu][nu]); }
  return S;
}
static double x0_sample(double k) { /* density sqrt(1-x^2) exp(k x) on [-1,1] */
  if (k < 2.0) { for (;;) { double u = ran(); double x = 1.0 + log(1.0 - u * (1.0 - exp(-2.0 * k))) / k;
      double u2 = ran(); if (u2 * u2 <= 1.0 - x * x) return x; } }   /* accept with prob sqrt(1-x^2) */
  for (;;) { double r1 = ran(), r2 = ran(), r3 = ran(), r4 = ran(); double c = cos(2 * M_PI * r2);
    double l2 = -(log(r1) + c * c * log(r3)) / (2.0 * k); if (r4 * r4 <= 1.0 - l2) return 1.0 - 2.0 * l2; }
}
static void heatbath(int x, int mu) {
  Q S = staple(x, mu); double k = sqrt(S.a[0]*S.a[0] + S.a[1]*S.a[1] + S.a[2]*S.a[2] + S.a[3]*S.a[3]);
  if (k < 1e-12) { double v[4], n = 0; for (int i = 0; i < 4; i++) { v[i] = sqrt(-2 * log(ran())) * cos(2 * M_PI * ran()); n += v[i]*v[i]; }
    n = sqrt(n); for (int i = 0; i < 4; i++) LINK(x, mu).a[i] = v[i] / n; return; }
  Q Vv; for (int i = 0; i < 4; i++) Vv.a[i] = S.a[i] / k;   /* S = k Vv, Vv in SU(2) */
  double x0 = x0_sample(k), z = 2 * ran() - 1, ph = 2 * M_PI * ran(), rr = sqrt(1 - x0 * x0), rz = sqrt(1 - z * z);
  Q X = {{x0, rr * rz * cos(ph), rr * rz * sin(ph), rr * z}};
  LINK(x, mu) = mul(X, dag(Vv));                                /* U Vv = X */
}
static void overrelax(int x, int mu) {
  Q S = staple(x, mu); double k = sqrt(S.a[0]*S.a[0] + S.a[1]*S.a[1] + S.a[2]*S.a[2] + S.a[3]*S.a[3]);
  if (k < 1e-12) return; Q Vv; for (int i = 0; i < 4; i++) Vv.a[i] = S.a[i] / k;
  Q Ud = dag(LINK(x, mu)); LINK(x, mu) = mul(mul(dag(Vv), Ud), dag(Vv));
}
int main(int argc, char **argv) {
  if (argc < 14) { fprintf(stderr, "usage: L1 L2 L3 L4 B eps e34 frozen ntherm nmeas every R seed\n"); return 1; }
  for (int m = 0; m < 4; m++) L[m] = atoi(argv[1 + m]);
  double B = atof(argv[5]), eps = atof(argv[6]), e34 = atof(argv[7]); int frozen = atoi(argv[8]);
  int ntherm = atoi(argv[9]), nmeas = atoi(argv[10]), every = atoi(argv[11]), R = atoi(argv[12]);
  s[0] = 0x9E3779B97F4A7C15ULL ^ (uint64_t)atoll(argv[13]); s[1] = 0xD1B54A32D192ED03ULL; for (int i = 0; i < 20; i++) ran();
  for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) beta[a][b] = 0;
  beta[0][1] = beta[1][0] = frozen ? 0 : B; beta[2][3] = beta[3][2] = e34;
  for (int a = 0; a < 2; a++) for (int b = 2; b < 4; b++) beta[a][b] = beta[b][a] = eps;
  geom(); U = malloc(sizeof(Q) * 4 * V); for (int i = 0; i < 4 * V; i++) U[i] = one();
  int NB = 20; double *W = calloc((size_t)NB * (R + 1), sizeof(double)); int per = nmeas / NB; if (per < 1) per = 1;
  double plaq_mixed = 0; long npm = 0;
  for (int it = 0; it < ntherm + nmeas * every; it++) {
    for (int mu = 0; mu < 4; mu++) { if (frozen && mu < 2) continue; for (int x = 0; x < V; x++) heatbath(x, mu); }
    for (int o = 0; o < 3; o++) for (int mu = 0; mu < 4; mu++) { if (frozen && mu < 2) continue; for (int x = 0; x < V; x++) overrelax(x, mu); }
    if (it < ntherm || (it - ntherm) % every) continue;
    int m = (it - ntherm) / every, blk = m / per; if (blk >= NB) blk = NB - 1;
    for (int mu = 0; mu < 2; mu++) for (int nu = 2; nu < 4; nu++) for (int x = 0; x < V; x++) {
      Q La = one(), Lb = one(); int y = x, yb = nb_up[4 * x + nu];
      for (int r = 1; r <= R; r++) { La = mul(La, LINK(y, mu)); Lb = mul(Lb, LINK(yb, mu)); y = nb_up[4 * y + mu]; yb = nb_up[4 * yb + mu];
        Q w = mul(mul(mul(La, LINK(y, nu)), dag(Lb)), dag(LINK(x, nu)));
        W[blk * (R + 1) + r] += w.a[0]; if (r == 1) { plaq_mixed += w.a[0]; npm++; } } }
  }
  double norm = (double)per * V * 4; double tot[64] = {0};
  for (int b = 0; b < NB; b++) for (int r = 1; r <= R; r++) { W[b * (R + 1) + r] /= norm; tot[r] += W[b * (R + 1) + r] / NB; }
  printf("# L=%dx%dx%dx%d B=%g eps=%g e34=%g frozen=%d ntherm=%d nmeas=%d every=%d  mixed plaquette %.6f\n",
         L[0], L[1], L[2], L[3], B, eps, e34, frozen, ntherm, nmeas, every, plaq_mixed / npm);
  printf("# r   W(r)          err         m_eff(r)=log W(r)/W(r+1)   err (jackknife over %d blocks)\n", NB);
  for (int r = 1; r <= R; r++) {
    double e = 0; for (int b = 0; b < NB; b++) { double d = W[b * (R + 1) + r] - tot[r]; e += d * d; } e = sqrt(e / (NB * (NB - 1.0)));
    double me = NAN, mer = NAN;
    if (r < R && tot[r] > 0 && tot[r + 1] > 0) { me = log(tot[r] / tot[r + 1]); double sj = 0, sq = 0; int ok = 1;
      for (int b = 0; b < NB; b++) { double wr = (tot[r] * NB - W[b * (R + 1) + r]) / (NB - 1), wr1 = (tot[r + 1] * NB - W[b * (R + 1) + r + 1]) / (NB - 1);
        if (wr <= 0 || wr1 <= 0) { ok = 0; break; } double v = log(wr / wr1); sj += v; sq += v * v; }
      if (ok) { double mean = sj / NB; mer = sqrt((NB - 1.0) / NB * (sq - NB * mean * mean)); if (!(mer >= 0)) mer = 0; } }
    printf("%3d  %.6e  %.2e   %.4f   %.4f\n", r, tot[r], e, me, mer);
  }
  return 0;
}
