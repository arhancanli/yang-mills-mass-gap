/* Referee 1: own 4^4 SU(2) heat bath (Creutz) + one over-relaxation; prints S=sum s_p each sweep (binary doubles) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
#define L 4
#define V 256
typedef struct{double a,b,c,d;}Q; static Q U[V][4]; static int up[V][4],dn[V][4];
static uint64_t s[2]={0x9E3779B97F4A7C15ULL,0xD1B54A32D192ED03ULL};
static inline double R(){uint64_t x=s[0],y=s[1];s[0]=y;x^=x<<23;s[1]=x^y^(x>>17)^(y>>26);return ((s[1]+y)>>11)*(1.0/9007199254740992.0)+1e-17;}
static inline Q M(Q x,Q y){Q r={x.a*y.a-x.b*y.b-x.c*y.c-x.d*y.d,x.a*y.b+x.b*y.a+x.c*y.d-x.d*y.c,x.a*y.c-x.b*y.d+x.c*y.a+x.d*y.b,x.a*y.d+x.b*y.c-x.c*y.b+x.d*y.a};return r;}
static inline Q C(Q x){Q r={x.a,-x.b,-x.c,-x.d};return r;}
static Q staple(int x,int m){Q k={0,0,0,0};for(int n=0;n<4;n++)if(n!=m){Q t=M(M(U[up[x][m]][n],C(U[up[x][n]][m])),C(U[x][n]));int y=dn[x][n];Q w=M(M(C(U[up[y][m]][n]),C(U[y][m])),U[y][n]);k.a+=t.a+w.a;k.b+=t.b+w.b;k.c+=t.c+w.c;k.d+=t.d+w.d;}return k;}
int main(int c,char**v){double b=atof(v[1]),T=atof(v[2]);FILE*f=fopen(v[3],"wb");
 for(int x=0;x<V;x++){int q[4]={x&3,(x>>2)&3,(x>>4)&3,(x>>6)&3};for(int m=0;m<4;m++){int p[4]={q[0],q[1],q[2],q[3]};p[m]=(q[m]+1)&3;up[x][m]=p[0]|p[1]<<2|p[2]<<4|p[3]<<6;p[m]=(q[m]+3)&3;dn[x][m]=p[0]|p[1]<<2|p[2]<<4|p[3]<<6;U[x][m]=(Q){1,0,0,0};}}
 clock_t t0=clock();long sw=0;for(;;){
  for(int m=0;m<4;m++)for(int x=0;x<V;x++){Q k=staple(x,m);double r=sqrt(k.a*k.a+k.b*k.b+k.c*k.c+k.d*k.d);Q kh={k.a/r,k.b/r,k.c/r,k.d/r};double z=b*r,a0,e=exp(-2*z);
    do{a0=1+log(e+(1-e)*R())/z;}while(({double u=R();u*u>1-a0*a0;}));
    double ct=2*R()-1,ph=2*M_PI*R(),st=sqrt(1-ct*ct),n=sqrt(fmax(0,1-a0*a0));Q g={a0,n*st*cos(ph),n*st*sin(ph),n*ct};U[x][m]=M(g,C(kh));}
  for(int m=0;m<4;m++)for(int x=0;x<V;x++){Q k=staple(x,m);double r=sqrt(k.a*k.a+k.b*k.b+k.c*k.c+k.d*k.d);Q kh={k.a/r,k.b/r,k.c/r,k.d/r};U[x][m]=M(M(C(kh),C(U[x][m])),C(kh));}
  sw++; if(sw>500){double S=0;for(int x=0;x<V;x++)for(int m=0;m<4;m++)for(int n=m+1;n<4;n++)S+=M(M(U[x][m],U[up[x][m]][n]),C(M(U[x][n],U[up[x][n]][m]))).a;fwrite(&S,8,1,f);}
  if(sw%200==0){for(int x=0;x<V;x++)for(int m=0;m<4;m++){Q*q=&U[x][m];double r=1/sqrt(q->a*q->a+q->b*q->b+q->c*q->c+q->d*q->d);q->a*=r;q->b*=r;q->c*=r;q->d*=r;} if((double)(clock()-t0)/CLOCKS_PER_SEC>T)break;}}
 fclose(f);printf("sweeps %ld\n",sw);}
