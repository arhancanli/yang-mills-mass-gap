// 4D gauge theory, weight exp(b sum s_p): G=4: SU(2), s_p = tr U_p/2;  G=2: U(1), s_p = cos F_p.  Quaternion code.
// prints G T b  P'=2<S>_{T x (2T)^3}-<S>_{(2T)^4}, err, b*P', b*err, u_T, u_2T, z of <S>-<S_link-averaged> (consistency)
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef struct{double a[4];}Q; static uint64_t s4[4];
static inline uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nx(void){uint64_t r=rl(s4[1]*5,7)*9,t=s4[1]<<17;s4[2]^=s4[0];s4[3]^=s4[1];s4[1]^=s4[2];s4[0]^=s4[3];s4[2]^=t;s4[3]=rl(s4[3],45);return r;}
static inline double u01(void){return ((nx()>>11)+0.5)*(1.0/9007199254740992.0);}
static inline Q mul(Q x,Q y){Q r;r.a[0]=x.a[0]*y.a[0]-x.a[1]*y.a[1]-x.a[2]*y.a[2]-x.a[3]*y.a[3];
 r.a[1]=x.a[0]*y.a[1]+x.a[1]*y.a[0]+x.a[2]*y.a[3]-x.a[3]*y.a[2];r.a[2]=x.a[0]*y.a[2]-x.a[1]*y.a[3]+x.a[2]*y.a[0]+x.a[3]*y.a[1];
 r.a[3]=x.a[0]*y.a[3]+x.a[1]*y.a[2]-x.a[2]*y.a[1]+x.a[3]*y.a[0];return r;}
static inline Q dg(Q x){x.a[1]=-x.a[1];x.a[2]=-x.a[2];x.a[3]=-x.a[3];return x;}
static Q U[10368*4]; static int up[10368][4],dn[10368][4]; static int V;
static void geo(int T,int L){V=T*L*L*L;int n[4]={T,L,L,L};for(int i=0;i<V;i++){int c[4],r=i;for(int k=3;k>=0;k--){c[k]=r%n[k];r/=n[k];}
 for(int k=0;k<4;k++)for(int s=0;s<2;s++){int d[4]={c[0],c[1],c[2],c[3]};d[k]=(d[k]+(s?n[k]-1:1))%n[k];int j=((d[0]*L+d[1])*L+d[2])*L+d[3];if(s)dn[i][k]=j;else up[i][k]=j;}}}
static Q staple(int x,int m){Q A={{0,0,0,0}};for(int n=0;n<4;n++)if(n!=m){ // U_m(x) * A ; A = sum of staples (from x+m back to x)
  Q f=mul(mul(U[4*up[x][m]+n],dg(U[4*up[x][n]+m])),dg(U[4*x+n])); int y=dn[x][n];
  Q g=mul(mul(dg(U[4*up[y][m]+n]),dg(U[4*y+m])),U[4*y+n]); for(int k=0;k<4;k++)A.a[k]+=f.a[k]+g.a[k];}return A;}
static void run(int G,int T,int L,double b,long ns,double*mean,double*err,double*z){geo(T,L);
 for(int i=0;i<4*V;i++){U[i]=(Q){{1,0,0,0}};} int NB=20;double bs[20]={0},bd[20]={0};long bn[20]={0};
 for(long t=-ns/10-50;t<ns;t++){ double Sl=0;
  for(int h=0;h<4;h++)for(int x=0;x<V;x++)for(int m=0;m<4;m++){Q A=staple(x,m);double k=0;for(int q=0;q<4;q++)k+=A.a[q]*A.a[q];k=sqrt(k);if(k<1e-12)continue;
   Q W=dg(A);for(int q=0;q<4;q++)W.a[q]/=k; // U = X W, tr part of X is the overlap
   if(h<3){ // overrelaxation U -> W U^+ W
     U[4*x+m]=mul(mul(W,dg(U[4*x+m])),W);
   } else if(G==4){ double al=b*k,d; for(;;){double r1=-log(u01())/al,r2=-log(u01())/al,c=cos(2*M_PI*u01());d=r1*c*c+r2;double u=u01();if(u*u<=1-d/2)break;} // weight sqrt(1-a0^2) exp(al a0), a0=1-d
     Q X;X.a[0]=1-d;double r=sqrt(fmax(0,1-X.a[0]*X.a[0])),ct=2*u01()-1,ph=2*M_PI*u01(),st=sqrt(1-ct*ct);X.a[1]=r*st*cos(ph);X.a[2]=r*st*sin(ph);X.a[3]=r*ct;U[4*x+m]=mul(X,W);
   } else { double al=b*k; Q X=mul(U[4*x+m],dg(W)); double th=atan2(X.a[3],X.a[0]),w=2.4/sqrt(al+.6); for(int hh=0;hh<4;hh++){double t2=th+w*(2*u01()-1);if(u01()<exp(al*(cos(t2)-cos(th))))th=t2;}
     X=(Q){{cos(th),0,0,sin(th)}};U[4*x+m]=mul(X,W);} }
  if(t<0)continue; double S=0; for(int x=0;x<V;x++)for(int m=0;m<4;m++){Q A=staple(x,m),R=mul(U[4*x+m],A);S+=R.a[0]/4;double k=0;for(int q=0;q<4;q++)k+=A.a[q]*A.a[q];k=sqrt(k);
    double y=b*k,r=0;for(int j=40;j>=(G==4?2:1);j--)r=y/(2*j+y*r);Sl+=k*r/4;}
  int B=(int)(t*NB/ns);bs[B]+=.5*(S+Sl);bd[B]+=S-Sl;bn[B]++;}
 double m=0,m2=0,d=0,d2=0;for(int B=0;B<NB;B++){double v=bs[B]/bn[B],w=bd[B]/bn[B];m+=v/NB;m2+=v*v/NB;d+=w/NB;d2+=w*w/NB;}*mean=m;*err=sqrt((m2-m*m)/19);*z=d/sqrt((d2-d*d)/19);}
int main(int a,char**v){int G=atoi(v[1]),T=atoi(v[2]);long ns=atol(v[3]);uint64_t q=777+G*100+T;for(int i=0;i<4;i++){q+=0x9e3779b97f4a7c15ULL;uint64_t y=q;y=(y^(y>>30))*0xbf58476d1ce4e5b9ULL;y=(y^(y>>27))*0x94d049bb133111ebULL;s4[i]=y^(y>>31);}
 for(int i=4;i<a;i++){double b=atof(v[i]),m1,e1,z1,m2,e2,z2;run(G,T,2*T,b,ns,&m1,&e1,&z1);run(G,2*T,2*T,b,ns,&m2,&e2,&z2);double p=2*m1-m2,e=sqrt(4*e1*e1+e2*e2);double np=6.0*T*pow(2*T,3);
  printf("G%d T%d b %.3f P' %.3f(%.3f) bP' %.3f(%.3f) u_T %.5f u_2T %.5f z %.1f %.1f\n",G,T,b,p,e,b*p,b*e,m1/np,m2/(2*np),z1,z2);fflush(stdout);}}
