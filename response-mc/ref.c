/* Second program: double precision, explicit walks along loops, one copy, own random numbers and own update (Metropolis on SU(2) + microcanonical step).
   No code shared with box.c. (a) densities of the 16 terms, to compare with box.c; (b) covariance matrix of e_x at one site; (c) covariance matrix of the change of
   the box sums E_i when ONE link is drawn afresh from its conditional law (here: 40 Metropolis hits, long enough to forget the old value);
   (d) largest and smallest density of each term over special fields.     clang -O2 -o ref ref.c -lm
   ref n0 n1 n2 n3 b nsweep nmove seed */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef struct{double q[4];} M; static int n[4],V;static M*U;
static unsigned long long st=1;static double rnd(void){st+=0x9E3779B97F4A7C15ULL;unsigned long long z=st;z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;z^=z>>31;return ((z>>12)+0.5)/4503599627370496.0;}
static M mul(M a,M b){M r;double*p=a.q,*q=b.q;r.q[0]=p[0]*q[0]-p[1]*q[1]-p[2]*q[2]-p[3]*q[3];r.q[1]=p[0]*q[1]+p[1]*q[0]+p[2]*q[3]-p[3]*q[2];r.q[2]=p[0]*q[2]+p[2]*q[0]+p[3]*q[1]-p[1]*q[3];r.q[3]=p[0]*q[3]+p[3]*q[0]+p[1]*q[2]-p[2]*q[1];return r;}
static int mv(int s,int d){int x[4],r=s;for(int i=0;i<4;i++){x[i]=r%n[i];r/=n[i];}int a=d&3;x[a]=(x[a]+(d<4?1:n[a]-1))%n[a];return x[0]+n[0]*(x[1]+n[1]*(x[2]+n[2]*x[3]));}
static int*nb;static double loop(int s,const int*p,int len){M a={{1,0,0,0}};for(int i=0;i<len;i++){int d=p[i];if(d<4){a=mul(a,U[4*s+d]);s=nb[8*s+d];}else{s=nb[8*s+d];M b=U[4*s+(d&3)];b.q[1]=-b.q[1];b.q[2]=-b.q[2];b.q[3]=-b.q[3];a=mul(a,b);}}return a.q[0];}
/* step d in 0..3 forward, d+4 backward; R(d) reverse */
#define R(d) ((d)^4)
static double pq(int s,int a,int b){int p[4]={a,b,R(a),R(b)};return loop(s,p,4);}
static void site(int s,double*e){memset(e,0,16*8);for(int a=0;a<4;a++)for(int b=a+1;b<4;b++){double w=pq(s,a,b);e[a?1:0]+=w;e[a?3:2]+=w*w;}
  for(int m=0;m<4;m++){/* common link s -> s+m */int s1=nb[8*s+m];(void)s1;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){if((i&3)==m||(j&3)==m)continue;/* i<j as steps leaving the link */
      int cop=(i&3)==(j&3);int p[6]={i,m,R(i),j,R(m),R(j)};double lo=loop(s,p,6),pr=pq(s,m,i)*pq(s,m,j);int c;
      if(cop)c=m==0?4:(i&3)==0?5:6;else c=m==0?10:((i&3)==0||(j&3)==0)?11:12;e[c]+=lo;e[c+3]+=pr;}}}
static void all(double*E){memset(E,0,16*8);double e[16];for(int s=0;s<V;s++){site(s,e);for(int i=0;i<16;i++)E[i]+=e[i];}}
static double B;static M stap(int s,int m){M t={{0,0,0,0}};/* S with sum_p w_p = <U,S> */for(int i=0;i<8;i++)if((i&3)!=m){M a={{1,0,0,0}};int x=s;int p[3]={i,m,R(i)};for(int k=0;k<3;k++){int d=p[k];M b;if(d<4){b=U[4*x+d];x=nb[8*x+d];}else{x=nb[8*x+d];b=U[4*x+(d&3)];for(int c=1;c<4;c++)b.q[c]=-b.q[c];}a=mul(a,b);}for(int c=0;c<4;c++)t.q[c]+=a.q[c];}return t;}
static void hit(int l,int nh,double wd){M S=stap(l/4,l&3);for(int h=0;h<nh;h++){M g;double r2=0;for(int c=1;c<4;c++){g.q[c]=wd*(2*rnd()-1);r2+=g.q[c]*g.q[c];}double z=1/sqrt(1+r2);g.q[0]=z;for(int c=1;c<4;c++)g.q[c]*=z;M u=mul(g,U[l]);double d=0;for(int c=0;c<4;c++)d+=(u.q[c]-U[l].q[c])*S.q[c];if(d>=0||rnd()<exp(B*d))U[l]=u;}}
static void refl(int l){M S=stap(l/4,l&3);double k=0,d=0;for(int c=0;c<4;c++){k+=S.q[c]*S.q[c];d+=S.q[c]*U[l].q[c];}double z=0;for(int c=0;c<4;c++){U[l].q[c]=2*d/k*S.q[c]-U[l].q[c];z+=U[l].q[c]*U[l].q[c];}z=1/sqrt(z);for(int c=0;c<4;c++)U[l].q[c]*=z;}
int main(int c,char**v){V=1;for(int i=0;i<4;i++){n[i]=atoi(v[1+i]);V*=n[i];}B=atof(v[5]);int N=atoi(v[6]),K=atoi(v[7]);st=atoi(v[8])*7777777ULL;U=malloc(4*V*sizeof(M));nb=malloc(32*V);
  for(int s=0;s<V;s++)for(int d=0;d<8;d++)nb[8*s+d]=mv(s,d);for(int l=0;l<4*V;l++)U[l]=(M){{1,0,0,0}};
  double wd=B>0?fmin(2.0,2.4/sqrt(B*4)):3;for(int t=0;t<400;t++){for(int l=0;l<4*V;l++)hit(l,4,wd);for(int l=0;l<4*V;l++)refl(l);}
  double m[16]={0},m2[16]={0},S2[16][16]={{0}},E[16],D2[16][16]={{0}},bs[16];int NB=40;long cnt=0,mc=0;
  for(int q=0;q<NB;q++){memset(bs,0,sizeof bs);for(int t=0;t<N/NB;t++){for(int l=0;l<4*V;l++)hit(l,4,wd);for(int l=0;l<4*V;l++)refl(l);double e[16];
      for(int s=0;s<V;s++){site(s,e);for(int i=0;i<16;i++){bs[i]+=e[i];for(int j=0;j<=i;j++)S2[i][j]+=e[i]*e[j];}cnt++;}}
    for(int i=0;i<16;i++){double x=bs[i]/(N/NB)/V;m[i]+=x/NB;m2[i]+=x*x/NB;}
    for(int k=0;k<K/NB;k++){int l=(int)(rnd()*4*V);double A[16];hit(l,40,1.2*wd);M o=U[l];all(E);hit(l,40,1.2*wd);all(A);(void)o;for(int i=0;i<16;i++)for(int j=0;j<=i;j++)D2[i][j]+=(A[i]-E[i])*(A[j]-E[j]);mc++;}}
  printf("MEAN");for(int i=0;i<16;i++)printf(" %.6f",m[i]);printf("\nERR");for(int i=0;i<16;i++)printf(" %.6f",sqrt((m2[i]-m[i]*m[i])/(NB-1)));printf("\n");
  for(int i=0;i<16;i++){printf("SITE");for(int j=0;j<=i;j++)printf(" %.6g",S2[i][j]/cnt-m[i]*m[j]);printf("\n");}
  for(int i=0;i<16;i++){printf("LINK");for(int j=0;j<=i;j++)printf(" %.6g",D2[i][j]/mc);printf("\n");}
  return 0;}
