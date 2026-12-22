// SU(2) heat bath + over-relaxation. mode s: spins on n^d (chiral model = O(4)); mode g: gauge links on n^d. weight exp(b*sum E), E = half trace.
// usage: mc mode d n b sweeps blocks seed plant outfile ; output: histogram of the total E, one column per block
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
typedef struct{double a,b,c,d;}Q;
static uint64_t s[4];static inline uint64_t rl(uint64_t x,int k){return(x<<k)|(x>>(64-k));}
static inline double U(){uint64_t r=s[0]+s[3],t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return((r>>11)+0.5)*(1.0/9007199254740992.0);}
static inline Q mul(Q x,Q y){Q r={x.a*y.a-x.b*y.b-x.c*y.c-x.d*y.d,x.a*y.b+x.b*y.a+x.c*y.d-x.d*y.c,x.a*y.c+x.c*y.a+x.d*y.b-x.b*y.d,x.a*y.d+x.d*y.a+x.b*y.c-x.c*y.b};return r;}
static inline Q dg(Q x){Q r={x.a,-x.b,-x.c,-x.d};return r;}
static inline Q add(Q x,Q y){Q r={x.a+y.a,x.b+y.b,x.c+y.c,x.d+y.d};return r;}
static inline double dot(Q x,Q y){return x.a*y.a+x.b*y.b+x.c*y.c+x.d*y.d;}
static int plant=0;
static double hb(double al){ // density exp(al x) sqrt(1-x^2)
  if(al<1.7){double e=exp(-2*al);for(;;){double x=al>1e-9?1+log(U()*(1-e)+e)/al:2*U()-1;if(x<-1)x=-1;if(plant==1)return x;double u=U();if(u*u<=1-x*x)return x;}}
  for(;;){double c=cos(2*M_PI*U());double l=-(log(U())+c*c*log(U()))/al;double u=U();if(l<2&&(plant==1||u*u<=1-0.5*l))return 1-l;}}
static Q rnd(double x){double z=2*U()-1,p=2*M_PI*U(),r=sqrt(fmax(0,1-x*x)),t=sqrt(1-z*z);Q q={x,r*t*cos(p),r*t*sin(p),r*z};return q;}
int main(int c,char**v){double X0=0,X1=0;char m=v[1][0];int d=atoi(v[2]),n=atoi(v[3]);double b=atof(v[4]);long sw=atol(v[5]);int B=atoi(v[6]);uint64_t z=atol(v[7]);plant=atoi(v[8]);
 for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ULL;uint64_t q=z;q=(q^(q>>30))*0xbf58476d1ce4e5b9ULL;q=(q^(q>>27))*0x94d049bb133111ebULL;s[i]=q^(q>>31);}
 int V=1;for(int i=0;i<d;i++)V*=n;int*up=malloc(sizeof(int)*V*d),*dn=malloc(sizeof(int)*V*d);
 for(int x=0;x<V;x++){int st=1;for(int k=0;k<d;k++){int co=(x/st)%n;up[x*d+k]=x+(((co+1)%n)-co)*st;dn[x*d+k]=x+(((co+n-1)%n)-co)*st;st*=n;}}
 int NL=m=='s'?V:V*d;Q*u=malloc(sizeof(Q)*NL);for(int i=0;i<NL;i++){u[i]=(Q){1,0,0,0};}
 double Em=m=='s'?V*d:V*d*(d-1)/2.;double bw=0.02;long nb=(long)(2*Em/bw)+2;unsigned*h=calloc(nb*B,sizeof(unsigned));double mean=0;long cnt=0;
 long th=sw/50+500;
 for(long t=-th;t<sw;t++){double E=0;
  for(int ph=0;ph<3;ph++){ // 0: heat bath, 1: over-relaxation, 2: measure
   if(m=='s'){for(int x=0;x<V;x++){Q S={0,0,0,0};if(ph<2){for(int k=0;k<d;k++){S=add(S,u[up[x*d+k]]);S=add(S,u[dn[x*d+k]]);}}else{for(int k=0;k<d;k++)E+=dot(u[x],u[up[x*d+k]]);continue;}
      double K=sqrt(dot(S,S));if(K<1e-12)continue;Q w={S.a/K,S.b/K,S.c/K,S.d/K};if(ph==0)u[x]=mul(rnd(hb(b*K)),w);else{double g=2*dot(u[x],w);u[x]=(Q){g*w.a-u[x].a,g*w.b-u[x].b,g*w.c-u[x].c,g*w.d-u[x].d};}}}
   else for(int x=0;x<V;x++)for(int k=0;k<d;k++){Q S={0,0,0,0};int xk=up[x*d+k];
      for(int l=0;l<d;l++)if(l!=k){ if(ph==2&&l<k)continue; // S = sum of staples W with E = Re tr/2 (U W^dagger)
        S=add(S,mul(mul(u[x*d+l],u[up[x*d+l]*d+k]),dg(u[xk*d+l])));
        if(ph<2){int y=dn[x*d+l];S=add(S,mul(mul(dg(u[y*d+l]),u[y*d+k]),u[up[y*d+k]*d+l]));}}
      Q*p=&u[x*d+k];if(ph==2){E+=dot(*p,S);continue;}
      double K=sqrt(dot(S,S));if(K<1e-12)continue;Q w={S.a/K,S.b/K,S.c/K,S.d/K};if(ph==0)*p=mul(rnd(hb(b*K)),w);else{double g=2*dot(*p,w);*p=(Q){g*w.a-p->a,g*w.b-p->b,g*w.c-p->c,g*w.d-p->d};}}}
  if(t>=0&&m==0x73&&getenv("XI")){for(int k=0;k<2;k++)for(int a=0;a<4;a++){double r0=0,r1=0,r2=0;for(int x=0;x<V;x++){double q=((double*)&u[x])[a];int co=k?(x/n)%n:x%n;r0+=q;r1+=q*cos(2*M_PI*co/n);r2+=q*sin(2*M_PI*co/n);}X0+=r0*r0;X1+=r1*r1+r2*r2;}}
  if(t>=0){long i=(long)((E+Em)/bw);if(i<0)i=0;if(i>=nb)i=nb-1;h[i*B+(int)(t*B/sw)]++;mean+=E;cnt++;}
  if((t&1023)==0)for(int i=0;i<NL;i++){double r=1/sqrt(dot(u[i],u[i]));u[i]=(Q){u[i].a*r,u[i].b*r,u[i].c*r,u[i].d*r};}}
 FILE*f=fopen(v[9],"w");fprintf(f,"# %s d=%d n=%d b=%g sweeps=%ld blocks=%d plant=%d meanE/term=%.6f\n",v[1],d,n,b,sw,B,plant,mean/cnt/Em);
 for(long i=0;i<nb;i++){int any=0;for(int j=0;j<B;j++)any|=h[i*B+j]!=0;if(any){fprintf(f,"%.4f",-Em+(i+0.5)*bw);for(int j=0;j<B;j++)fprintf(f," %u",h[i*B+j]);fprintf(f,"\n");}}
 if(getenv("XI")){double sh=2*sin(M_PI/n);printf("xi_2nd=%.4f  ",sqrt(X0/X1-1)/sh);}
 fclose(f);printf("%s d=%d n=%d b=%g plant=%d mean E per term %.6f\n",v[1],d,n,b,plant,mean/cnt/Em);}
