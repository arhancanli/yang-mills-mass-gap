/* Independent re-check of two-ends/remainder (written from KERNEL.md section 3 only; block.c not read).
   4D SU(2), Wilson weight exp(b sum_p (1/2) tr U_p). Fine lattice 8 x 4^3, one hard-midpoint sub-step in
   direction 0 -> block lattice 4 x 4^3 with block links V and fluctuations u (hemisphere, density 8 a0^2).
   Modes:
     check  : fine action == S(V,u) after the midpoint map; drift test of the conditional sampler (and planted
              sampler without the a0^2 factor).
     force  : per configuration, sums for the force fit (exact force = E[-b grad S | V], four quarters).
     move   : one-link moves, exact change of log rho' by Gauss-Legendre integration of the force.
   Build: cc -O3 -o mid mid.c -lm                                                                           */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef struct { double a[4]; } Q;           /* quaternion a0 + a1 i + a2 j + a3 k, SU(2) = unit ones */
static Q qmul(Q x, Q y) { Q r;
  r.a[0] = x.a[0]*y.a[0] - x.a[1]*y.a[1] - x.a[2]*y.a[2] - x.a[3]*y.a[3];
  r.a[1] = x.a[0]*y.a[1] + x.a[1]*y.a[0] + x.a[2]*y.a[3] - x.a[3]*y.a[2];
  r.a[2] = x.a[0]*y.a[2] - x.a[1]*y.a[3] + x.a[2]*y.a[0] + x.a[3]*y.a[1];
  r.a[3] = x.a[0]*y.a[3] + x.a[1]*y.a[2] - x.a[2]*y.a[1] + x.a[3]*y.a[0]; return r; }
static Q qconj(Q x) { Q r = x; r.a[1] = -x.a[1]; r.a[2] = -x.a[2]; r.a[3] = -x.a[3]; return r; }
static Q qadd(Q x, Q y) { Q r; for (int i = 0; i < 4; i++) r.a[i] = x.a[i] + y.a[i]; return r; }
static Q qscale(Q x, double s) { Q r; for (int i = 0; i < 4; i++) r.a[i] = s*x.a[i]; return r; }
static double qnorm(Q x) { return sqrt(x.a[0]*x.a[0] + x.a[1]*x.a[1] + x.a[2]*x.a[2] + x.a[3]*x.a[3]); }
static Q qunit(int c) { Q r = {{0,0,0,0}}; r.a[c] = 1; return r; }

/* RNG: xorshift128+ */
static unsigned long long s0 = 88172645463325252ULL, s1 = 1234567ULL;
static double ran(void) { unsigned long long x = s0, y = s1; s0 = y; x ^= x << 23; s1 = x ^ y ^ (x >> 17) ^ (y >> 26);
  return ((s1 + y) >> 11) * (1.0/9007199254740992.0); }
static double gauss(void) { double u = ran(), v = ran(); if (u < 1e-300) u = 1e-300; return sqrt(-2*log(u))*cos(2*M_PI*v); }
static Q randsu2(void) { Q r; double n; do { for (int i = 0; i < 4; i++) r.a[i] = gauss(); n = qnorm(r); } while (n < 1e-12); return qscale(r, 1/n); }
static void randvec3(double *v) { double n; do { v[0] = gauss(); v[1] = gauss(); v[2] = gauss(); n = sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]); } while (n < 1e-12); v[0]/=n; v[1]/=n; v[2]/=n; }
/* x0 with density sqrt(1-x0^2) exp(k x0) on [-1,1]; element with that real part and random direction */
static Q heat(double k) {
  double x;
  for (;;) { double r = ran(); if (k > 1e-8) x = 1 + log(r + (1 - r)*exp(-2*k))/k; else x = 2*r - 1;
    if (x < -1) x = -1; if (x > 1) x = 1;
    double w = ran(); if (w*w <= 1 - x*x) break; }
  double v[3]; randvec3(v); double s = sqrt(fmax(0, 1 - x*x)); Q r = {{x, s*v[0], s*v[1], s*v[2]}}; return r; }

/* ---------- fine lattice 8 x 4^3 ---------- */
#define F0 8
#define FL 4
#define NF (F0*FL*FL*FL)
static int fdims[4] = {F0, FL, FL, FL};
static Q U[NF][4];
static int fidx(int *x) { return ((x[0]*FL + x[1])*FL + x[2])*FL + x[3]; }
static int fup[NF][4], fdn[NF][4];
static void fine_geom(void) { int x[4];
  for (x[0]=0;x[0]<F0;x[0]++) for (x[1]=0;x[1]<FL;x[1]++) for (x[2]=0;x[2]<FL;x[2]++) for (x[3]=0;x[3]<FL;x[3]++) {
    int s = fidx(x); for (int m = 0; m < 4; m++) { int y[4]; memcpy(y,x,sizeof y); y[m] = (x[m]+1)%fdims[m]; fup[s][m] = fidx(y);
      memcpy(y,x,sizeof y); y[m] = (x[m]-1+fdims[m])%fdims[m]; fdn[s][m] = fidx(y); } } }
static Q fstaple(int s, int m) { Q A = {{0,0,0,0}};
  for (int n = 0; n < 4; n++) if (n != m) {
    A = qadd(A, qmul(qmul(U[fup[s][m]][n], qconj(U[fup[s][n]][m])), qconj(U[s][n])));
    int t = fdn[s][n];
    A = qadd(A, qmul(qmul(qconj(U[fup[t][m]][n]), qconj(U[t][m])), U[t][n])); }
  return A; }                                   /* local weight exp(b Re(U_m(s) A)) */
static double b;
static void fine_sweep(int nor) {
  for (int s = 0; s < NF; s++) for (int m = 0; m < 4; m++) {
    Q A = fstaple(s, m); double k = qnorm(A); Q W = qscale(qconj(A), 1/k);   /* Re(U A) = k <U, W> */
    U[s][m] = qmul(heat(b*k), W); }
  for (int o = 0; o < nor; o++) for (int s = 0; s < NF; s++) for (int m = 0; m < 4; m++) {
    Q A = fstaple(s, m); double k = qnorm(A); Q W = qscale(qconj(A), 1/k);
    /* reflection U -> W U^dag W: keeps <U,W> */
    U[s][m] = qmul(qmul(W, qconj(U[s][m])), W); } }
static double fine_action(void) { double S = 0;
  for (int s = 0; s < NF; s++) for (int m = 0; m < 4; m++) for (int n = m+1; n < 4; n++) {
    Q p = qmul(qmul(U[s][m], U[fup[s][m]][n]), qmul(qconj(U[fup[s][n]][m]), qconj(U[s][n]))); S += 1 - p.a[0]; }
  return S; }

/* ---------- block lattice 4 x 4^3 ---------- */
#define B0 (F0/2)
#define NB (B0*FL*FL*FL)
static int bdim[4] = {B0, FL, FL, FL};
static int bidx(int *y) { return ((y[0]*FL + y[1])*FL + y[2])*FL + y[3]; }
static int bup[NB][4];
static Q V[NB*4], u[NB*3];
typedef struct { char type, dag; int idx; } Fac;      /* type 0: V, 1: u */
typedef struct { int nf; Fac f[8]; int cls; } Term;
#define MAXT (NB*40)
static Term T[MAXT]; static int nT;          /* action terms S = sum (1 - Re t) */
static Term P[NB*6]; static int nP;          /* block plaquettes, cls 0 = E (contains dir 0), 1 = M */
static int *vT[NB*4], nvT[NB*4], *uT[NB*3], nuT[NB*3], *vP[NB*4], nvP[NB*4];
static Fac Vf(int s, int mu, int d) { Fac f = {0, (char)d, s*4+mu}; return f; }
static Fac uf(int s, int m, int d) { Fac f = {1, (char)d, s*3+m-1}; return f; }
static void addT(Term *L, int *n, int nf, Fac *f, int cls) { L[*n].nf = nf; memcpy(L[*n].f, f, nf*sizeof(Fac)); L[*n].cls = cls; (*n)++; }
static void block_geom(void) { int y[4];
  for (y[0]=0;y[0]<B0;y[0]++) for (y[1]=0;y[1]<FL;y[1]++) for (y[2]=0;y[2]<FL;y[2]++) for (y[3]=0;y[3]<FL;y[3]++) {
    int s = bidx(y); for (int m = 0; m < 4; m++) { int z[4]; memcpy(z,y,sizeof z); z[m] = (y[m]+1)%bdim[m]; bup[s][m] = bidx(z); } }
  nT = 0;
  for (int s = 0; s < NB; s++) {
    for (int m = 1; m <= 3; m++) {
      Fac pin[2] = {uf(s,m,0), uf(s,m,0)}; addT(T,&nT,2,pin,0);
      int s0_ = bup[s][0];
      Fac odd[6] = {Vf(s,0,0), Vf(s0_,m,0), uf(s0_,m,0), Vf(bup[s][m],0,1), uf(s,m,0), Vf(s,m,1)}; addT(T,&nT,6,odd,1); }
    for (int m = 1; m <= 3; m++) for (int n = m+1; n <= 3; n++) {
      int sm = bup[s][m], sn = bup[s][n];
      Fac cp[8] = {Vf(s,m,0), uf(s,m,0), Vf(sm,n,0), uf(sm,n,0), uf(sn,m,1), Vf(sn,m,1), uf(s,n,1), Vf(s,n,1)}; addT(T,&nT,8,cp,2);
      Fac cm[8] = {Vf(s,m,0), uf(s,m,1), Vf(sm,n,0), uf(sm,n,1), uf(sn,m,0), Vf(sn,m,1), uf(s,n,0), Vf(s,n,1)}; addT(T,&nT,8,cm,3); } }
  nP = 0;
  for (int s = 0; s < NB; s++) for (int mu = 0; mu < 4; mu++) for (int nu = mu+1; nu < 4; nu++) {
    Fac p[4] = {Vf(s,mu,0), Vf(bup[s][mu],nu,0), Vf(bup[s][nu],mu,1), Vf(s,nu,1)}; addT(P,&nP,4,p,mu==0?0:1); }
  /* incidence lists */
  for (int pass = 0; pass < 2; pass++) {
    memset(nvT,0,sizeof nvT); memset(nuT,0,sizeof nuT); memset(nvP,0,sizeof nvP);
    for (int t = 0; t < nT; t++) { int seen[8], ns = 0;
      for (int i = 0; i < T[t].nf; i++) { Fac f = T[t].f[i]; int key = f.type*1000000 + f.idx, dup = 0;
        for (int j = 0; j < ns; j++) if (seen[j] == key) dup = 1; if (dup) continue; seen[ns++] = key;
        if (f.type == 0) { if (pass) vT[f.idx][nvT[f.idx]] = t; nvT[f.idx]++; } else { if (pass) uT[f.idx][nuT[f.idx]] = t; nuT[f.idx]++; } } }
    for (int t = 0; t < nP; t++) for (int i = 0; i < 4; i++) { int l = P[t].f[i].idx; if (pass) vP[l][nvP[l]] = t; nvP[l]++; }
    if (!pass) { for (int l = 0; l < NB*4; l++) { vT[l] = malloc(sizeof(int)*nvT[l]); vP[l] = malloc(sizeof(int)*nvP[l]); }
                 for (int j = 0; j < NB*3; j++) uT[j] = malloc(sizeof(int)*nuT[j]); } } }
/* value of term; if sub >= 0, the V factor with index sub is replaced by X V (or (X V)^dag derivative: -V^dag X) */
static Q termq(Term *t, int sub, Q X) { Q r = qunit(0);
  for (int i = 0; i < t->nf; i++) { Fac f = t->f[i]; Q g = f.type ? u[f.idx] : V[f.idx];
    if (f.type == 0 && f.idx == sub) { if (!f.dag) g = qmul(X, g); else g = qscale(qmul(qconj(g), X), -1); r = qmul(r, g); continue; }
    r = qmul(r, f.dag ? qconj(g) : g); }
  return r; }
static double S_total(void) { double S = 0; for (int t = 0; t < nT; t++) S += 1 - termq(&T[t], -1, qunit(0)).a[0]; return S; }
static double S_u(int j) { double S = 0; for (int i = 0; i < nuT[j]; i++) S += 1 - termq(&T[uT[j][i]], -1, qunit(0)).a[0]; return S; }
static double S_v(int l) { double S = 0; for (int i = 0; i < nvT[l]; i++) S += 1 - termq(&T[vT[l][i]], -1, qunit(0)).a[0]; return S; }

/* midpoint map from the fine field (gauge fixed to U_0(x) = 1 at even x_0) */
static void midpoint_map(void) {
  static Q g[NF]; int x[4];
  for (x[0]=0;x[0]<F0;x[0]++) for (x[1]=0;x[1]<FL;x[1]++) for (x[2]=0;x[2]<FL;x[2]++) for (x[3]=0;x[3]<FL;x[3]++) {
    int s = fidx(x); if (x[0] % 2 == 0) g[s] = qunit(0); else g[s] = U[fdn[s][0]][0]; }
  static Q W[NF][4];
  for (int s = 0; s < NF; s++) for (int m = 0; m < 4; m++) W[s][m] = qmul(qmul(g[s], U[s][m]), qconj(g[fup[s][m]]));
  int y[4];
  for (y[0]=0;y[0]<B0;y[0]++) for (y[1]=0;y[1]<FL;y[1]++) for (y[2]=0;y[2]<FL;y[2]++) for (y[3]=0;y[3]<FL;y[3]++) {
    int sb = bidx(y); int xx[4] = {2*y[0], y[1], y[2], y[3]}; int sf = fidx(xx), sf1 = fup[sf][0];
    V[sb*4+0] = W[sf1][0];
    for (int m = 1; m <= 3; m++) { Q Pp = W[sf][m], Pq = W[sf1][m]; Q sum = qadd(Pp, Pq); Q Vm = qscale(sum, 1/qnorm(sum));
      V[sb*4+m] = Vm; u[sb*3+m-1] = qmul(qconj(Vm), Pp); } } }

/* conditional sampler of u at fixed V: Metropolis, target a0^2 exp(-b S) on a0 > 0 */
static int use_a2 = 1; static double delta = 0.6; static long acc = 0, tries = 0;
static void u_sweep(int hits) {
  for (int j = 0; j < NB*3; j++) for (int h = 0; h < hits; h++) {
    Q old = u[j]; double So = S_u(j);
    double v[3] = {delta*(2*ran()-1), delta*(2*ran()-1), delta*(2*ran()-1)};
    Q r = {{1, v[0], v[1], v[2]}}; r = qscale(r, 1/qnorm(r)); Q nw = qmul(r, old);
    tries++; if (nw.a[0] <= 0) continue;
    u[j] = nw; double Sn = S_u(j);
    double lw = -b*(Sn - So) + (use_a2 ? 2*log(nw.a[0]/old.a[0]) : 0);
    if (lw >= 0 || ran() < exp(lw)) acc++; else u[j] = old; } }
/* force -b dS/dt along left multiplication by exp(t e_c), and plaquette gradients */
static void force(int l, double *F) { for (int c = 1; c <= 3; c++) { double s = 0;
    for (int i = 0; i < nvT[l]; i++) s += termq(&T[vT[l][i]], l, qunit(c)).a[0]; F[c-1] = b*s; } }
static void pgrad(int l, double *gE, double *gM, double *gE2, double *gM2) {
  for (int c = 0; c < 3; c++) gE[c] = gM[c] = gE2[c] = gM2[c] = 0;
  for (int i = 0; i < nvP[l]; i++) { Term *t = &P[vP[l][i]]; double w = termq(t, -1, qunit(0)).a[0];
    for (int c = 1; c <= 3; c++) { double d = termq(t, l, qunit(c)).a[0];
      if (t->cls == 0) { gE[c-1] += d; gE2[c-1] += 2*w*d; } else { gM[c-1] += d; gM2[c-1] += 2*w*d; } } } }
static void plocal(int l, double *o) { o[0]=o[1]=o[2]=o[3]=0;
  for (int i = 0; i < nvP[l]; i++) { Term *t = &P[vP[l][i]]; double w = termq(t,-1,qunit(0)).a[0];
    if (t->cls == 0) { o[0] += w; o[2] += w*w; } else { o[1] += w; o[3] += w*w; } } }

static void fine_thermal(int ntherm) { for (int s = 0; s < NF; s++) for (int m = 0; m < 4; m++) U[s][m] = randsu2();
  for (int i = 0; i < ntherm; i++) fine_sweep(3); }

int main(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "usage: mid check|force|move b seed [args]\n"); return 1; }
  b = atof(argv[2]); s0 ^= (unsigned long long)atoll(argv[3])*0x9E3779B97F4A7C15ULL; for (int i = 0; i < 20; i++) ran();
  fine_geom(); block_geom();
  if (!strcmp(argv[1], "check")) {
    fine_thermal(300);
    for (int c = 0; c < 3; c++) { for (int i = 0; i < 20; i++) fine_sweep(3); midpoint_map();
      double Sf = fine_action(), Sb = S_total(); double minre = 1; for (int j = 0; j < NB*3; j++) if (u[j].a[0] < minre) minre = u[j].a[0];
      printf("action fine %.10f block %.10f diff %.2e  min Re u %.3f  plaquette %.5f\n", Sf, Sb, Sf-Sb, minre, 1 - Sf/(NF*6.0)); }
    /* drift test: mean pin Re u^2 at the exact start and along the conditional chain, with and without a0^2 */
    for (int pl = 0; pl < 2; pl++) { use_a2 = !pl; double d0 = 0, d1 = 0, dd = 0; int nc = 12;
      for (int c = 0; c < nc; c++) { for (int i = 0; i < 20; i++) fine_sweep(3); midpoint_map();
        double p0 = 0; for (int j = 0; j < NB*3; j++) p0 += 2*u[j].a[0]*u[j].a[0]-1; p0 /= NB*3;
        double p1 = 0; int nm = 0; for (int sw = 0; sw < 400; sw++) { u_sweep(2); if (sw >= 100) { for (int j = 0; j < NB*3; j++) p1 += 2*u[j].a[0]*u[j].a[0]-1; nm++; } }
        p1 /= nm*NB*3; d0 += p0; d1 += p1; dd += (p1-p0)*(p1-p0); }
      d0 /= nc; d1 /= nc; double err = sqrt((dd/nc - (d1-d0)*(d1-d0))/(nc-1));
      printf("%s: pin at exact start %.5f, along chain %.5f, drift %.5f +- %.5f, acceptance %.2f\n",
             pl ? "PLANTED sampler without a0^2" : "sampler", d0, d1, d1-d0, err, (double)acc/tries); acc = tries = 0; }
    return 0; }
  if (!strcmp(argv[1], "force")) {   /* args: nconf nsweep  -> per config: sums */
    int nconf = atoi(argv[4]), nsw = atoi(argv[5]); fine_thermal(300);
    static double Qs[4][NB*4][3];
    for (int c = 0; c < nconf; c++) { for (int i = 0; i < 30; i++) fine_sweep(3); midpoint_map();
      memset(Qs, 0, sizeof Qs); int per = nsw/4;
      for (int sw = 0; sw < 4*per; sw++) { u_sweep(2); int q = sw/per;
        for (int l = 0; l < NB*4; l++) { double F[3]; force(l, F); for (int k = 0; k < 3; k++) Qs[q][l][k] += F[k]/per; } }
      /* output per link: GA = (Q0+Q1)/2, GB = (Q2+Q3)/2, nA = (Q0-Q1)/2, nB = (Q2-Q3)/2, gradients */
      for (int l = 0; l < NB*4; l++) { double g[4][3]; pgrad(l, g[0], g[1], g[2], g[3]);
        printf("L %d %d", c, l % 4);
        for (int k = 0; k < 3; k++) printf(" %.6e %.6e %.6e %.6e", (Qs[0][l][k]+Qs[1][l][k])/2, (Qs[2][l][k]+Qs[3][l][k])/2, (Qs[0][l][k]-Qs[1][l][k])/2, (Qs[2][l][k]-Qs[3][l][k])/2);
        for (int i = 0; i < 4; i++) for (int k = 0; k < 3; k++) printf(" %.6e", g[i][k]);
        printf("\n"); }
      fflush(stdout); fprintf(stderr, "config %d done, acceptance %.2f\n", c, (double)acc/tries); }
    return 0; }
  if (!strcmp(argv[1], "move")) {   /* args: nmove kE kM ntherm nmeas npts [theta_fixed] */
    int nmove = atoi(argv[4]); double kE = atof(argv[5]), kM = atof(argv[6]); int nth = atoi(argv[7]), nme = atoi(argv[8]), npts = atoi(argv[9]);
    double thfix = argc > 10 ? atof(argv[10]) : -1;
    double x4[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526}, w4[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
    double x2[2] = {-0.5773502691896258, 0.5773502691896258}, w2[2] = {1, 1};
    double *xs = npts == 4 ? x4 : x2, *ws = npts == 4 ? w4 : w2;
    fine_thermal(300);
    static Q u0[NB*3];
    for (int mv = 0; mv < nmove; mv++) { for (int i = 0; i < 30; i++) fine_sweep(3); midpoint_map(); memcpy(u0, u, sizeof u0);
      int l = (int)(ran()*NB*4); Q Vl = V[l];
      /* thermal move: heat bath of V_l under the list action kE O_E + kM O_M */
      Q Wq = {{0,0,0,0}};
      for (int c = 0; c < 4; c++) { double s = 0; for (int i = 0; i < nvP[l]; i++) { Term *t = &P[vP[l][i]];
          V[l] = qunit(c); s += (t->cls == 0 ? kE : kM) * termq(t, -1, qunit(0)).a[0]; } Wq.a[c] = s; }
      V[l] = Vl; double kap = qnorm(Wq); Q Vn = qmul(heat(kap), qscale(Wq, 1/kap));
      Q D = qmul(Vn, qconj(Vl)); if (D.a[0] < -1) D.a[0] = -1; double th = acos(fmin(1, D.a[0])); double n[3];
      double sv = sqrt(D.a[1]*D.a[1]+D.a[2]*D.a[2]+D.a[3]*D.a[3]); for (int k = 0; k < 3; k++) n[k] = D.a[k+1]/sv;
      if (thfix > 0) { th = thfix; randvec3(n); }
      double o0[4], o1[4]; plocal(l, o0);
      double Dl = 0, DA = 0, DB = 0;
      for (int p = 0; p < npts; p++) { double t = 0.5*(1 + xs[p]); Q E = {{cos(t*th), sin(t*th)*n[0], sin(t*th)*n[1], sin(t*th)*n[2]}};
        V[l] = qmul(E, Vl); memcpy(u, u0, sizeof u0);
        for (int sw = 0; sw < nth; sw++) u_sweep(2);
        double fa = 0, fb = 0; for (int sw = 0; sw < nme; sw++) { u_sweep(2); double F[3]; force(l, F);
          double fn = F[0]*n[0]+F[1]*n[1]+F[2]*n[2]; if (sw < nme/2) fa += fn; else fb += fn; }
        fa /= nme/2; fb /= nme/2; Dl += 0.5*ws[p]*th*(fa+fb)/2; DA += 0.5*ws[p]*th*fa; DB += 0.5*ws[p]*th*fb; }
      Q Ve = {{cos(th), sin(th)*n[0], sin(th)*n[1], sin(th)*n[2]}}; V[l] = qmul(Ve, Vl); plocal(l, o1);
      /* reweighting estimate (valid for small moves): log E_V[exp(-b (S(V',u) - S(V,u)))] */
      double rw = 0; if (thfix > 0) { V[l] = Vl; memcpy(u, u0, sizeof u0); double acc_ = 0; int nm = 0;
        for (int sw = 0; sw < nth + 4*nme; sw++) { u_sweep(2); if (sw < nth) continue; double Sa = S_v(l); V[l] = qmul(Ve, Vl); double Sb = S_v(l); V[l] = Vl;
          acc_ += exp(-b*(Sb - Sa)); nm++; } rw = log(acc_/nm); }
      printf("M %d %d %.4f %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e\n", mv, l % 4, th, Dl, DA, DB, o1[0]-o0[0], o1[1]-o0[1], o1[2]-o0[2], o1[3]-o0[3], rw);
      fflush(stdout); fprintf(stderr, "move %d done\n", mv); }
    return 0; }
  return 1; }
