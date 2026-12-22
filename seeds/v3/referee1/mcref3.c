/* Referee: Gibbs sampling of W on the slice 2^3 (SU(2), weight exp((b/2) sum tr U_p)), own code.  <t> = W_0t / Z_3 for single states t, W_st / Z_3 for one pair.
   usage: mcref3 b sweeps seed */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef struct{double a,b,c,d;}Q;
static uint64_t s[2];static inline double rn(void){uint64_t x=s[0],y=s[1];s[0]=y;x^=x<<23;s[1]=x^y^(x>>17)^(y>>26);return ((s[1]+y)>>11)*0x1.0p-53;}
static inline Q mul(Q x,Q y){Q r={x.a*y.a-x.b*y.b-x.c*y.c-x.d*y.d,x.a*y.b+x.b*y.a+x.c*y.d-x.d*y.c,x.a*y.c-x.b*y.d+x.c*y.a+x.d*y.b,x.a*y.d+x.b*y.c-x.c*y.b+x.d*y.a};return r;}
static inline Q cj(Q x){Q r={x.a,-x.b,-x.c,-x.d};return r;}
static Q U[8][3];static int nb[8][3];
#define T(q) (2*(q).a)
static double prod(int v,const int*st,int n,Q*out){Q r={1,0,0,0};for(int i=0;i<n;i++){int k=st[i];if(k>=0){r=mul(r,U[v][k]);v=nb[v][k];}else{k=-k-1;v=nb[v][k];r=mul(r,cj(U[v][k]));}}if(out)*out=r;return T(r);}   /* on side 2 one step back = one step forward */
static void upd(int v,int k,double b){Q A={0,0,0,0};for(int j=0;j<3;j++)if(j!=k){int w=nb[v][k];Q p=mul(mul(U[w][j],cj(U[nb[v][j]][k])),cj(U[v][j]));A.a+=p.a;A.b+=p.b;A.c+=p.c;A.d+=p.d;
    int d=nb[v][j],e=nb[w][j];p=mul(mul(cj(U[e][j]),cj(U[d][k])),U[d][j]);A.a+=p.a;A.b+=p.b;A.c+=p.c;A.d+=p.d;}
  double k0=sqrt(A.a*A.a+A.b*A.b+A.c*A.c+A.d*A.d),bk=b*k0,x;Q V={A.a/k0,A.b/k0,A.c/k0,A.d/k0};
  do{double r=rn();x=1+log(exp(-2*bk)+r*(1-exp(-2*bk)))/bk;}while(rn()>sqrt(fmax(0,1-x*x)));                          /* density exp(bk x) sqrt(1-x^2) */
  double z=2*rn()-1,f=2*M_PI*rn(),r=sqrt(1-x*x),h=sqrt(1-z*z);Q X={x,r*h*cos(f),r*h*sin(f),r*z};U[v][k]=mul(X,cj(V));}
#define NO 7
int main(int c,char**a){double b=atof(a[1]);long n=atol(a[2]);s[0]=atol(a[3])*0x9e3779b97f4a7c15ULL+1;s[1]=0x123456789abcdefULL;for(int i=0;i<20;i++)rn();
  for(int v=0;v<8;v++)for(int k=0;k<3;k++){nb[v][k]=v^(1<<k);Q r={1,0,0,0};U[v][k]=r;}
  const char*nm[NO]={"plaquette","bent hexagon","corner hexagon","strings joined by a label 2 link","string x deformed in z (one string of the pair)","straight string squared","adjacent strings"};
  double S[NO]={0},S2[NO]={0},B[NO]={0};long nb_=0;for(long it=-2000;it<n;it++){for(int v=0;v<8;v++)for(int k=0;k<3;k++)upd(v,k,b);if(it<0)continue;
    double m[NO]={0};for(int v=0;v<8;v++)for(int o=0;o<6;o++){static const int P[6][3]={{0,1,2},{1,2,0},{2,0,1},{1,0,2},{0,2,1},{2,1,0}};int x=P[o][0],y=P[o][1],z=P[o][2];Q A,C,H,X;
      int p[4]={x,y,-x-1,-y-1};m[0]+=prod(v,p,4,0);
      int g[6]={y,x,-y-1,z,-x-1,-z-1};m[1]+=prod(v,g,6,0);                                                                /* around the plaquettes xy and xz that share the x-link at v */
      int q[6]={x,y,z,-x-1,-y-1,-z-1};m[2]+=prod(v,q,6,0);
      int l[2]={x,x};prod(v,l,2,&A);int w=nb[v][z];prod(w,l,2,&C);H=U[v][z];X=mul(A,mul(mul(H,C),cj(H)));m[3]+=-(2*T(X)-T(A)*T(C))/sqrt(3.);
      Q L=A;int d[4]={z,x,-z-1,x};m[4]+=T(L)*prod(v,d,4,0);m[5]+=T(L)*T(L);prod(nb[v][y],l,2,&C);m[6]+=T(A)*T(C);}
    for(int i=0;i<NO;i++){m[i]/=48;B[i]+=m[i];}
    if(++nb_==1000){for(int i=0;i<NO;i++){B[i]/=1000;S[i]+=B[i];S2[i]+=B[i]*B[i];B[i]=0;}nb_=0;}}
  double N=n/1000;for(int i=0;i<NO;i++)printf("%-50s %.6f %.6f\n",nm[i],S[i]/N,sqrt((S2[i]/N-S[i]/N*S[i]/N)/(N-1)));return 0;}
