/* Haar sampling on the torus 2^3 with reweighting by W (all 8 twist classes) and W^2: evidence for the 3D bounds of cert2.py, not a certificate.
   usage: mc2 b samples seed ; output: name, then mean and error for the 8 twists (bit 0: xy, 1: xz, 2: yz), then for W^2 without twist */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef struct {double a,b,c,d;} Q;
static uint64_t s[4]; static inline uint64_t rl(uint64_t x,int k){return x<<k|x>>(64-k);}
static inline uint64_t nx(void){uint64_t r=rl(s[0]+s[3],23)+s[0],t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return r;}
static inline double u1(void){return (nx()>>11)*0x1.0p-52-1.0;}
static Q rnd(void){double x,y,z,w,p,q;do{x=u1();y=u1();p=x*x+y*y;}while(p>=1);do{z=u1();w=u1();q=z*z+w*w;}while(q>=1||q==0);double f=sqrt((1-p)/q);Q r={x,y,z*f,w*f};return r;}
static inline Q m(Q x,Q y){Q r={x.a*y.a-x.b*y.b-x.c*y.c-x.d*y.d,x.a*y.b+x.b*y.a+x.c*y.d-x.d*y.c,x.a*y.c-x.b*y.d+x.c*y.a+x.d*y.b,x.a*y.d+x.b*y.c-x.c*y.b+x.d*y.a};return r;}
static inline Q cj(Q x){Q r={x.a,-x.b,-x.c,-x.d};return r;}
static inline double tr(Q x){return 2*x.a;}
#define NQ 26
static const char*nm[NQ]={"Z","plaq_xy","plaq_xz","plaq_yz","pp","p1","p2","LL","adj_xy","adj_xz","dia","X","in_","pr","aa","par","DD","ab","aD","XX","X1","X2","cr","bent","corner","joined"};
static const char*n2[8]={"aX","aY","DX","DY","fused","-","-","-"};
int main(int c,char**v){double b=atof(v[1]);long N=atol(v[2]);uint64_t z=atol(v[3]);for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ULL;uint64_t t=z;t=(t^t>>30)*0xbf58476d1ce4e5b9ULL;t=(t^t>>27)*0x94d049bb133111ebULL;s[i]=t^t>>31;}
  double i1=0,t=b/2;for(int k=0;k<40;k++){i1+=t;t*=b*b/4/((k+1.0)*(k+2.0));}double lc=log(2*i1/b);
  enum{M=NQ+5};static double S[9][M],R[9][M];
  for(long n=0;n<N;n++){Q U[8][3];for(int i=0;i<8;i++)for(int k=0;k<3;k++)U[i][k]=rnd();
    Q P[3][8];double w[3]={0,0,0},f[3]={0,0,0};static const int pm[3][2]={{0,1},{0,2},{1,2}};
    for(int o=0;o<3;o++){int a=pm[o][0],d=pm[o][1];for(int i=0;i<8;i++){P[o][i]=m(m(U[i][a],U[i^1<<a][d]),m(cj(U[i^1<<d][a]),cj(U[i][d])));double r=P[o][i].a;w[o]+=r;if(!(i>>a&1)&&!(i>>d&1))f[o]+=r;}}
#define S_(x,y,z) ((x)+2*(y)+4*(z))
    Q A[2][2];double L[2][2];for(int y=0;y<2;y++)for(int k=0;k<2;k++){A[y][k]=m(U[S_(0,y,k)][0],U[S_(1,y,k)][0]);L[y][k]=tr(A[y][k]);}
    Q By=m(U[0][1],U[2][1]);double Ly=tr(By),xa=tr(m(A[0][0],By));
    /* deformed string at z=0: link (0,0,0)-x-, then up in y at x=1, x-link at y=1, back down at x=0 */
    Q T=m(m(U[S_(0,0,0)][0],U[S_(1,0,0)][1]),m(U[S_(1,1,0)][0],cj(U[S_(0,0,0)][1])));double tt=tr(T);
    double q[NQ+5]; double X0=L[0][0]*L[0][0]-1,X1=L[1][0]*L[1][0]-1,X2=L[0][1]*L[0][1]-1;
    q[0]=1;q[4]=0;for(int o=0;o<3;o++){for(int i=0;i<8;i++)q[4]+=4*P[o][i].a*P[o][i].a/24;}
    double a00=L[0][0]*L[1][0];
    q[5]=4*P[0][1].a*P[0][3].a;q[6]=4*P[0][3].a*P[0][7].a;    /* plaquettes away from the twisted one or both in the same class, see text */
    q[7]=L[0][0]*L[0][0];q[8]=a00;q[9]=L[0][0]*L[0][1];q[10]=L[0][0]*L[1][1];q[11]=X0;q[12]=L[0][0]*tt;q[13]=L[0][1]*tt;q[14]=a00*a00;q[15]=a00*L[0][1]*L[1][1];
    q[16]=L[0][0]*L[0][0]*L[1][1]*L[1][1];q[17]=L[0][0]*L[0][0]*L[1][0]*L[0][1];q[18]=L[0][0]*L[0][0]*L[1][0]*L[1][1];q[19]=X0*X0;q[20]=X0*X1;q[21]=X0*X2;
    {double l=L[0][0];q[22]=(4./3)*(l*l*Ly*Ly-xa*l*Ly+xa*xa);}
    /* bent hexagon: plaquettes xz at (1,1,0)?: common z-link at o=(1,1,0); path x-neighbour (0,1,0) -> o -> y-neighbour (1,0,0) in layer 0 and back in layer 1 */
    {Q p0=m(U[S_(0,1,0)][0],cj(U[S_(1,0,0)][1])),p1=m(U[S_(0,1,1)][0],cj(U[S_(1,0,1)][1]));q[23]=tr(m(m(p0,U[S_(1,0,0)][2]),m(cj(p1),cj(U[S_(0,1,0)][2]))));
     Q r1=m(cj(U[S_(0,0,1)][1]),U[S_(0,0,1)][0]);q[24]=tr(m(m(p0,U[S_(1,0,0)][2]),m(cj(r1),cj(U[S_(0,1,0)][2]))));}
    {Q l=U[0][1];double x=tr(m(A[0][0],m(m(l,A[1][0]),cj(l))));q[25]=(2*x-a00)/sqrt(3);}
    q[NQ]=a00*X0;q[NQ+1]=a00*X2;q[NQ+2]=L[0][0]*X0*L[1][1];q[NQ+3]=L[0][0]*L[1][1]*X2;
    {double p=2*P[0][1].a;q[NQ+4]=2/sqrt(3)*(L[0][0]*tt-p/2);}   /* fused: string and deformed string, plaquette at (1,0,0) between them */
    for(int k=0;k<9;k++){double e=0;for(int o=0;o<3;o++)e+=w[o]-((k<8&&(k>>o&1))?2*f[o]:0);double W=exp((k==8?2:1)*(b*e-24*lc));
      for(int o=0;o<3;o++)q[1+o]=2*(w[o]-((k<8&&(k>>o&1))?2*f[o]:0))/8;
      for(int j=0;j<M;j++){double x=W*q[j];S[k][j]+=x;R[k][j]+=x*x;}}}
  for(int j=0;j<M;j++){printf("%-8s",j<NQ?nm[j]:n2[j-NQ]);for(int k=0;k<9;k++){double a=S[k][j]/N;printf(" %.5f(%.5f)",a,sqrt((R[k][j]/N-a*a)/N));}printf("\n");}
  return 0;}
