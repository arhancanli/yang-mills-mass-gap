// Referee 2: independent test of the one-cell charge of referee1/REPORT.md 1.3 on the 2^4 torus, SU(2).
// Coarse links (Haar random or special). Each coarse cell is refined N times in every direction.
// Edges: N-th root. Squares: the canonical connection X(x dy - y dx)/2 (exact, then gauge matched to the edges).
// Cubes: Yang-Mills minimiser with fixed boundary (random start), depends on the links of the cube only.
// Hypercubes: any extension (random start, cooled). q_c = 1/(2 pi^2) sum (f01.f23 - f02.f13 + f03.f12), one-cell sums.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef double q4[4];
static int N,L; static long V; static q4 *U; static double zc[4][4]; static int zo[4][4]; // zo: coarse position (first coordinate) of the twisted squares
static unsigned long long rs; static double rnd(){ rs+=0x9E3779B97F4A7C15ULL; unsigned long long z=rs; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; z^=z>>31; return (z>>11)*(1.0/9007199254740992.0);}
static double gs(){ return sqrt(-2*log(rnd()+1e-300))*cos(2*M_PI*rnd()); }
static inline void mul(const double*a,const double*b,double*c){ double r0=a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3];
 double r1=a[0]*b[1]+b[0]*a[1]-(a[2]*b[3]-a[3]*b[2]); double r2=a[0]*b[2]+b[0]*a[2]-(a[3]*b[1]-a[1]*b[3]); double r3=a[0]*b[3]+b[0]*a[3]-(a[1]*b[2]-a[2]*b[1]); c[0]=r0;c[1]=r1;c[2]=r2;c[3]=r3;}
static inline void dag(const double*a,double*c){c[0]=a[0];c[1]=-a[1];c[2]=-a[2];c[3]=-a[3];}
static inline void cpy(const double*a,double*c){memcpy(c,a,32);}
static void haar(double*a){double s=0;for(int i=0;i<4;i++){a[i]=gs();s+=a[i]*a[i];}s=1/sqrt(s);for(int i=0;i<4;i++)a[i]*=s;}
static void lg(const double*p,double*f){double s=sqrt(p[1]*p[1]+p[2]*p[2]+p[3]*p[3]);double t=atan2(s,p[0]);double k=s>1e-14?t/s:1;f[0]=k*p[1];f[1]=k*p[2];f[2]=k*p[3];}
static void ex(const double*f,double c,double*p){double s=sqrt(f[0]*f[0]+f[1]*f[1]+f[2]*f[2]);double k=s>1e-14?sin(c*s)/s:c;p[0]=cos(c*s);p[1]=k*f[0];p[2]=k*f[1];p[3]=k*f[2];}
static inline long ix(const int*x){long r=0;for(int i=0;i<4;i++)r=r*L+((x[i]%L+L)%L);return r;}
static inline double*LK(int m,const int*x){return U[4*ix(x)+m];}
static inline double zf(int m,int n,const int*x){ // fine twist sign: one fine plaquette per twisted coarse square, constant in the other directions
 if(zc[m][n]>0)return 1; if(m>n){int t=m;m=n;n=t;} return (((x[m]%L+L)%L)==N*zo[m][n]&&((x[n]%L+L)%L)==0)?-1:1;}
static int cx(const int*X){return ((X[0]&1)*8+(X[1]&1)*4+(X[2]&1)*2+(X[3]&1));}
typedef struct{q4 u[4][16];} Co;
static int gdim(int m,const int*x,int*D){int k=0;for(int n=0;n<4;n++){D[n]=(n==m)||(((x[n]%N)+N)%N!=0);k+=D[n];}return k;}
static double skeleton(Co*C,double*minP){double err=0;*minP=1;int x[4],X[4];
 for(int c=0;c<16;c++){X[0]=c>>3&1;X[1]=c>>2&1;X[2]=c>>1&1;X[3]=c&1;
  for(int m=0;m<4;m++){double f[3];q4 r;lg(C->u[m][c],f);ex(f,1.0/N,r);for(int i=0;i<4;i++)x[i]=N*X[i];for(int s=0;s<N;s++){cpy(r,LK(m,x));x[m]++;}}}
 q4*g=malloc(sizeof(q4)*(N+1)*(N+1));
 for(int c=0;c<16;c++){X[0]=c>>3&1;X[1]=c>>2&1;X[2]=c>>1&1;X[3]=c&1;
  for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){int A[4],B[4];memcpy(A,X,16);memcpy(B,X,16);A[i]++;B[j]++;q4 p,t;
   mul(C->u[i][c],C->u[j][cx(A)],p);dag(C->u[i][cx(B)],t);mul(p,t,p);dag(C->u[j][c],t);mul(p,t,p);
   double z=(zc[i][j]<0&&X[i]==zo[i][j]&&X[j]==0)?-1:1;for(int k=0;k<4;k++)p[k]*=z;if(p[0]<*minP)*minP=p[0];
   double f[3];lg(p,f);
#define G(a,b) g[(a)*(N+1)+(b)]
   for(int a=0;a<=N;a++)for(int b=0;b<=N;b++){G(a,b)[0]=1;G(a,b)[1]=G(a,b)[2]=G(a,b)[3]=0;}
   // W: centred connection; link i at (a,b): angle -(b/N-1/2)/(2N); link j at (a,b): +(a/N-1/2)/(2N)
#define WI(a,b,w) {ex(f,-((double)(b)/N-0.5)/(2.0*N),w); if(z<0&&(a)==0&&(b)==0)for(int k_=0;k_<4;k_++)w[k_]=-w[k_];}
#define WJ(a,b,w) ex(f,((double)(a)/N-0.5)/(2.0*N),w)
#define PT(a,b) {memcpy(x,X,16);for(int k_=0;k_<4;k_++)x[k_]*=N;x[i]+=a;x[j]+=b;}
   q4 w,e;
   for(int a=0;a<N;a++){PT(a,0);WI(a,0,w);dag(LK(i,x),e);mul(e,G(a,0),e);mul(e,w,G(a+1,0));}
   for(int b=0;b<N;b++){PT(0,b);WJ(0,b,w);dag(LK(j,x),e);mul(e,G(0,b),e);mul(e,w,G(0,b+1));}
   for(int b=0;b<N;b++){PT(N,b);WJ(N,b,w);dag(LK(j,x),e);mul(e,G(N,b),e);mul(e,w,G(N,b+1));}
   for(int a=0;a<N;a++){PT(a,N);WI(a,N,w);dag(LK(i,x),e);mul(e,G(a,N),e);q4 h;mul(e,w,h);if(a+1<N)cpy(h,G(a+1,N));else for(int k=0;k<4;k++)err=fmax(err,fabs(h[k]-G(N,N)[k]));}
   for(int a=0;a<=N;a++)for(int b=0;b<=N;b++){ if(a<N&&b>0&&b<N){PT(a,b);WI(a,b,w);mul(G(a,b),w,e);dag(G(a+1,b),w);mul(e,w,LK(i,x));}
     if(b<N&&a>0&&a<N){PT(a,b);WJ(a,b,w);mul(G(a,b),w,e);dag(G(a,b+1),w);mul(e,w,LK(j,x));}}
  }}
 free(g);return err;}
static double cool(int K,int sweeps,double om){ // links whose cell has dimension K; plaquettes of that cell only
 long cnt=0;int*lst=malloc(sizeof(int)*4*V);int x[4],D[4];
 for(long s=0;s<V;s++){x[0]=s/(L*L*L);x[1]=s/(L*L)%L;x[2]=s/L%L;x[3]=s%L;for(int m=0;m<4;m++)if(gdim(m,x,D)==K){lst[cnt++]=4*s+m;haar(U[4*s+m]);}}
 double mx=0;for(int t=0;t<sweeps;t++){mx=0;double w_=t<20?1.0:(t>sweeps-5?1.0:om);for(long l=0;l<cnt;l++){long s=lst[l]/4;int m=lst[l]%4;x[0]=s/(L*L*L);x[1]=s/(L*L)%L;x[2]=s/L%L;x[3]=s%L;gdim(m,x,D);
   q4 S={0,0,0,0},a,b;int xm[4];memcpy(xm,x,16);xm[m]++;
   for(int n=0;n<4;n++)if(n!=m&&D[n]){int y[4];memcpy(y,x,16);y[n]++;double z=zf(m,n,x);mul(LK(n,x),LK(m,y),a);dag(LK(n,xm),b);mul(a,b,a);for(int k=0;k<4;k++)S[k]+=z*a[k];
     y[n]-=2;z=zf(m,n,y);int ym[4];memcpy(ym,y,16);ym[m]++;dag(LK(n,y),a);mul(a,LK(m,y),a);mul(a,LK(n,ym),a);for(int k=0;k<4;k++)S[k]+=z*a[k];}
   double r=1/sqrt(S[0]*S[0]+S[1]*S[1]+S[2]*S[2]+S[3]*S[3]);double*u=LK(m,x);double nn=0;q4 v;for(int k=0;k<4;k++){v[k]=w_*S[k]*r+(1-w_)*u[k];nn+=v[k]*v[k];}
   nn=1/sqrt(nn);for(int k=0;k<4;k++){v[k]*=nn;mx=fmax(mx,fabs(v[k]-u[k]));u[k]=v[k];}}}
 free(lst);return mx;}
static int cellid(const int*x,const int*D){int c=0,m=0;for(int i=0;i<4;i++){c=c*2+(((x[i]%L+L)%L)/N);m=m*2+D[i];}return m*16+c;}
static double coolK(int K,int sweeps,double om,int R){ // R random starts, keep the lowest action cell by cell
 double E[256],B[256],mx=0;q4*S=malloc(sizeof(q4)*4*V);for(int i=0;i<256;i++)B[i]=1e300;
 for(int r=0;r<R;r++){double e=cool(K,sweeps,om);mx=fmax(mx,e);for(int i=0;i<256;i++)E[i]=0;int x[4],D[4];
  for(long s=0;s<V;s++){x[0]=s/(L*L*L);x[1]=s/(L*L)%L;x[2]=s/L%L;x[3]=s%L;for(int m=0;m<4;m++)for(int n=m+1;n<4;n++){int k=0;for(int i=0;i<4;i++){D[i]=(i==m)||(i==n)||(x[i]%N!=0);k+=D[i];}if(k!=K)continue;
    q4 a,b;int y[4];memcpy(y,x,16);y[m]++;mul(LK(m,x),LK(n,y),a);y[m]--;y[n]++;dag(LK(m,y),b);mul(a,b,a);dag(LK(n,x),b);mul(a,b,a);E[cellid(x,D)]+=1-zf(m,n,x)*a[0];}}
  for(long s=0;s<V;s++){x[0]=s/(L*L*L);x[1]=s/(L*L)%L;x[2]=s/L%L;x[3]=s%L;for(int m=0;m<4;m++)if(gdim(m,x,D)==K){int c=cellid(x,D);if(E[c]<B[c]-1e-9)cpy(U[4*s+m],S[4*s+m]);}}
  for(int i=0;i<256;i++)if(E[i]<B[i]-1e-9)B[i]=E[i];}
 int x[4],D[4];for(long s=0;s<V;s++){x[0]=s/(L*L*L);x[1]=s/(L*L)%L;x[2]=s/L%L;x[3]=s%L;for(int m=0;m<4;m++)if(gdim(m,x,D)==K)cpy(S[4*s+m],U[4*s+m]);}
 free(S);return mx;}
static int R3=1,R4=1;
static void T(const int*x,int m,int sg,double*r,int*y){memcpy(y,x,16);if(sg>0){cpy(LK(m,x),r);y[m]++;}else{y[m]--;dag(LK(m,y),r);}}
static double charge(double*q){double mxa=0;for(int c=0;c<16;c++)q[c]=0;int x[4];
 for(long s=0;s<V;s++){x[0]=s/(L*L*L);x[1]=s/(L*L)%L;x[2]=s/L%L;x[3]=s%L;double F[4][4][2][2][3];
  for(int m=0;m<4;m++)for(int n=m+1;n<4;n++)for(int a=0;a<2;a++)for(int b=0;b<2;b++){int sa=a?1:-1,sb=b?1:-1;int y[4],y2[4],y3[4],y4[4];q4 p,r;
    T(x,m,sa,p,y);T(y,n,sb,r,y2);mul(p,r,p);T(y2,m,-sa,r,y3);mul(p,r,p);T(y3,n,-sb,r,y4);mul(p,r,p);int bs[4];memcpy(bs,x,16);if(!a)bs[m]--;if(!b)bs[n]--;double z=zf(m,n,bs);for(int k=0;k<4;k++)p[k]*=z;
    lg(p,F[m][n][a][b]);double*f=F[m][n][a][b];double an=sqrt(f[0]*f[0]+f[1]*f[1]+f[2]*f[2]);if(an>mxa)mxa=an;for(int k=0;k<3;k++)f[k]*=sa*sb;}
#define DOT(A,B) ((A)[0]*(B)[0]+(A)[1]*(B)[1]+(A)[2]*(B)[2])
  for(int h=0;h<16;h++){int e[4]={h>>3&1,h>>2&1,h>>1&1,h&1};int c=0;for(int i=0;i<4;i++){int y=((x[i]-(e[i]?0:1))%L+L)%L;c=c*2+y/N;}
   q[c]+=(DOT(F[0][1][e[0]][e[1]],F[2][3][e[2]][e[3]])-DOT(F[0][2][e[0]][e[2]],F[1][3][e[1]][e[3]])+DOT(F[0][3][e[0]][e[3]],F[1][2][e[1]][e[2]]))/(2*M_PI*M_PI*16);}}
 return mxa;}
static void run(Co*C,double*q,int sw,int pr,const char*tag){double mp;double e=skeleton(C,&mp);double c3=coolK(3,sw,1.8,R3);double c4=coolK(4,sw/2,1.7,R4);double ma=charge(q);
 if(pr){double S=0;for(int c=0;c<16;c++)S+=q[c];printf("%-28s N=%d skel_err=%.0e cool=%.0e,%.0e max_fine_angle=%.2f min trU_P/2=%+.3f Q=%+.4f\n",tag,N,e,c3,c4,ma,mp,S);fflush(stdout);}}
static void setN(int n){N=n;L=2*N;V=(long)L*L*L*L;free(U);U=malloc(sizeof(q4)*4*V);for(long i=0;i<4*V;i++){U[i][0]=1;U[i][1]=U[i][2]=U[i][3]=0;}}
static void ztwist(int b){int k=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++,k++)zc[i][j]=zc[j][i]=(b>>k&1)?-1:1;} // bits 01,02,03,12,13,23
static void rcoarse(Co*C){for(int m=0;m<4;m++)for(int c=0;c<16;c++)haar(C->u[m][c]);}
static void gauge(Co*C){q4 g[16];for(int c=0;c<16;c++)haar(g[c]);for(int c=0;c<16;c++)for(int m=0;m<4;m++){int X[4]={c>>3&1,c>>2&1,c>>1&1,c&1};X[m]++;q4 t,d;mul(g[c],C->u[m][c],t);dag(g[cx(X)],d);mul(t,d,C->u[m][c]);}}
static void refl(Co*C,int a){Co R;for(int c=0;c<16;c++){int X[4]={c>>3&1,c>>2&1,c>>1&1,c&1};for(int m=0;m<4;m++){int Y[4];memcpy(Y,X,16);if(m==a){dag(C->u[m][c],R.u[m][cx(Y)]);/* x_a -> 1-x_a: link x->x+1 goes to 1-x -> -x, base -x = x mod 2 */}else{Y[a]=1-X[a];cpy(C->u[m][c],R.u[m][cx(Y)]);}}}*C=R;}
static void swp(Co*C,int a,int b){Co R;for(int c=0;c<16;c++){int X[4]={c>>3&1,c>>2&1,c>>1&1,c&1};int t=X[a];X[a]=X[b];X[b]=t;for(int m=0;m<4;m++){int k=m==a?b:m==b?a:m;cpy(C->u[m][c],R.u[k][cx(X)]);}}*C=R;}
static double d1(double x){return fabs(x-floor(x+0.5));}
int main(int ac,char**av){int mode=atoi(av[1]);rs=12345+977*atoi(av[2]);int sw=atoi(av[3]);if(getenv("R3"))R3=atoi(getenv("R3"));if(getenv("R4"))R4=atoi(getenv("R4"));Co C,D;double q[16],p[16];
 if(mode==1){ // sum rule, Haar random links, given twist, N = 4,6,8
  int tw=atoi(av[4]);ztwist(tw);rcoarse(&C);double Q[3];int Ns[3]={5,7,9};for(int k=0;k<3;k++){setN(Ns[k]);run(&C,q,sw,1,"haar");Q[k]=0;for(int c=0;c<16;c++)Q[k]+=q[c];}
  int k0=(tw&1)*(tw>>5&1)+(tw>>1&1)*(tw>>4&1)+(tw>>2&1)*(tw>>3&1);
  {double h[3]={1./(Ns[0]*Ns[0]),1./(Ns[1]*Ns[1]),1./(Ns[2]*Ns[2])};double e=0;for(int a=0;a<3;a++){double w=1;for(int b=0;b<3;b++)if(b!=a)w*=h[b]/(h[b]-h[a]);e+=w*Q[a];}printf("RESULT twist=%d Q extrapolated N->inf (a^2,a^4 fit) = %+.4f, predicted in %s\n",tw,e,(k0&1)?"Z+1/2":"Z");}
  // integer part may differ between N (other extension); compare distance to the predicted coset
  printf("RESULT twist=%d predicted coset %s : dist to it N=5,7,9: %.4f %.4f %.4f ; dist to the other coset %.4f %.4f %.4f\n",tw,(k0&1)?"Z+1/2":"Z",d1(Q[0]-0.5*(k0&1)),d1(Q[1]-0.5*(k0&1)),d1(Q[2]-0.5*(k0&1)),d1(Q[0]-0.5*!(k0&1)),d1(Q[1]-0.5*!(k0&1)),d1(Q[2]-0.5*!(k0&1)));}
 if(mode==2){ // cell by cell: gauge, reflections, axis swap, outside links, planted centre flip at fixed z
  setN(atoi(av[4]));ztwist(atoi(av[5]));rcoarse(&C);run(&C,q,sw,1,"base");
  printf("  w_c = ");for(int c=0;c<16;c++)printf("%+.2f ",q[c]-floor(q[c]+0.5));printf("\n");double m;
#define CMP(name,sgn,map) {m=0;double av_=0;for(int c=0;c<16;c++){int c2=map;double d=d1(p[c2]-(sgn)*q[c]);if(d>m)m=d;av_+=d/16;}printf("RESULT %-44s max|dw|=%.5f mean=%.5f cells off by >0.01:",name,m,av_);int nn_=0;for(int c=0;c<16;c++){int c2=map;double d=p[c2]-(sgn)*q[c];d-=floor(d+0.5);if(fabs(d)>0.01&&nn_++<4)printf(" %d:%+.4f",c,d);}printf("%s\n",nn_>4?" ...":"");fflush(stdout);}
  run(&C,p,sw,0,"");CMP("same links, other random starts",1,c);
  D=C;gauge(&D);run(&D,p,sw,0,"");CMP("gauge transformed: w same",1,c);
  D=C;gauge(&D);refl(&D,0);run(&D,p,sw,0,"");CMP("reflection of axis 0, cell to itself: w odd",-1,c);CMP("  planted: w even under it",1,c);
  D=C;gauge(&D);refl(&D,2);run(&D,p,sw,0,"");CMP("reflection of axis 2: w odd",-1,c);
  if(atoi(av[5])==0){D=C;gauge(&D);swp(&D,1,3);run(&D,p,sw,0,"");CMP("swap of axes 1,3: w odd",-1,(c&8)|((c&1)<<2)|(c&2)|((c>>2)&1));}
  if(zc[1][2]<0){D=C;for(int c=0;c<16;c++)if((c>>2&1)&&!(c>>1&1))for(int k=0;k<4;k++)D.u[2][c][k]*=-1;zo[1][2]=1;gauge(&D);run(&D,p,sw,0,"");CMP("(U,z)->(sU,z ds): w same",1,c);
    zo[1][2]=0;run(&D,p,sw,0,"");CMP("  planted: U->sU, z not moved, w same",1,c);}
  D=C;for(int c=0;c<16;c++){int X[4]={c>>3&1,c>>2&1,c>>1&1,c&1};for(int m=0;m<4;m++){int in=X[m]==0;if(!in)haar(D.u[m][c]);}}run(&D,p,sw,0,"");
  printf("RESULT %-44s dw(cell 0)=%.5f, mean over other cells=","links outside cell 0 redrawn",d1(p[0]-q[0]));{double a=0;for(int c=1;c<16;c++)a+=d1(p[c]-q[c])/15;printf("%.3f\n",a);}
  D=C;for(int k=0;k<4;k++)D.u[1][5][k]*=-1;run(&D,p,sw,0,"");CMP("planted: one link U->-U at fixed z, w same",1,c);}
 if(mode==3){ // hedgehog: U=1 on both slices, V_x = i xhat.sigma. Reflection of axis 0 maps it to a gauge copy.
  setN(atoi(av[4]));ztwist(0);for(int m=0;m<4;m++)for(int c=0;c<16;c++){C.u[m][c][0]=1;C.u[m][c][1]=C.u[m][c][2]=C.u[m][c][3]=0;}
  for(int c=0;c<8;c++){double s=1/sqrt(3.);C.u[0][c][0]=0;C.u[0][c][1]=s*((c>>2&1)?1:-1);C.u[0][c][2]=s*((c>>1&1)?1:-1);C.u[0][c][3]=s*((c&1)?1:-1);}
  double eps=atof(av[5]);if(eps>0)for(int m=0;m<4;m++)for(int c=0;c<16;c++){double f[3]={eps*gs(),eps*gs(),eps*gs()};q4 e;ex(f,1,e);mul(C.u[m][c],e,C.u[m][c]);}
  run(&C,q,sw,1,"hedgehog");printf("RESULT q_c slab 0: ");for(int c=0;c<8;c++)printf("%+.3f ",q[c]);printf("| slab 1: ");for(int c=8;c<16;c++)printf("%+.3f ",q[c]);printf("\n");}
 return 0;}
