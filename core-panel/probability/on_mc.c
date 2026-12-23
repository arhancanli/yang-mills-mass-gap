// 2D O(N) model, weight exp(b sum s.s'), Wolff cluster MC.  P_T(b)=2 log Z(T x 2T)-log Z(2T x 2T);  P' = 2<S>_T - <S>_{2T}.
// output: N T b Pprime err
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
static uint64_t s4[4];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nx(void){uint64_t r=rotl(s4[1]*5,7)*9,t=s4[1]<<17;s4[2]^=s4[0];s4[3]^=s4[1];s4[1]^=s4[2];s4[0]^=s4[3];s4[2]^=t;s4[3]=rotl(s4[3],45);return r;}
static inline double u01(void){return (nx()>>11)*(1.0/9007199254740992.0);}
static double gs(void){double u=u01()+1e-300,v=u01();return sqrt(-2*log(u))*cos(2*M_PI*v);}
static double sp[4096][4]; static int nb[4096][4]; static int stk[4096]; static char in[4096];
static double A(int N,double x){ if(N==3){ if(x<1e-3)return x/3; return 1/tanh(x)-1/x; }
  if(N==2){ // I1/I0 by backward continued fraction
    double r=0; for(int k=60;k>=1;k--) r=x/(2*k+x*r); return r; }
  double r=0; for(int k=60;k>=2;k--) r=x/(2*k+x*r); return r; } // N=4: I2/I1
static void run(int N,int L1,int L2,double b,double work,double*mean,double*err){
  int V=L1*L2; for(int x=0;x<L1;x++)for(int y=0;y<L2;y++){int i=x*L2+y;nb[i][0]=((x+1)%L1)*L2+y;nb[i][1]=x*L2+(y+1)%L2;nb[i][2]=((x+L1-1)%L1)*L2+y;nb[i][3]=x*L2+(y+L2-1)%L2;}
  for(int i=0;i<V;i++){double n=0;for(int k=0;k<N;k++){sp[i][k]=gs();n+=sp[i][k]*sp[i][k];}n=1/sqrt(n);for(int k=0;k<N;k++)sp[i][k]*=n;}
  int NB=20; double bs[20][3]={{0}}; long bn[20]={0}; double c11=0,c12=0,c22=0,y1=0,y2=0,ym=0,m1=0,m2c=0; long cn=0; double therm=work*0.1,done=0,tot=work*1.1;
  long nc=0,ncl=0;  
  while(done<tot){ double fl=0;
    if(!nc&&done>=therm){nc=(long)ceil(V/(done/ncl));if(nc<1)nc=1;}
    long lim=nc?nc:1; for(long cc=0;cc<lim;cc++){ double r[4],n=0;for(int k=0;k<N;k++){r[k]=gs();n+=r[k]*r[k];}n=1/sqrt(n);for(int k=0;k<N;k++)r[k]*=n;
      int i=(int)(u01()*V),top=0; memset(in,0,V); stk[top++]=i; in[i]=1; int sz=0;
      while(top){int j=stk[--top];sz++;double pj=0;for(int k=0;k<N;k++)pj+=r[k]*sp[j][k];
        for(int q=0;q<4;q++){int l=nb[j][q];if(in[l])continue;double pl=0;for(int k=0;k<N;k++)pl+=r[k]*sp[l][k];double e=2*b*pj*pl;if(e>0&&u01()<1-exp(-e)){in[l]=1;stk[top++]=l;}}
        for(int k=0;k<N;k++)sp[j][k]-=2*pj*r[k];}
      fl+=sz; }
    done+=fl; if(!nc){ncl++;continue;} double S=0,R=0,G=0;
    for(int j=0;j<V;j++){double h[4]={0},hh=0,sh=0;for(int q=0;q<4;q++)for(int k=0;k<N;k++)h[k]+=sp[nb[j][q]][k];
      for(int k=0;k<N;k++){hh+=h[k]*h[k];sh+=h[k]*sp[j][k];}
      S+=.5*sh; double a=sqrt(hh); R+=.5*a*A(N,b*a); G+=b*(hh-sh*sh);}
    double d1=S-R,d2=2*(N-1)*S-G; c11+=d1*d1;c12+=d1*d2;c22+=d2*d2;y1+=R*d1;y2+=R*d2;ym+=R;m1+=d1;m2c+=d2;cn++;
    int B=(int)((done-therm)/(tot-therm)*NB);if(B>=NB)B=NB-1;bs[B][0]+=R;bs[B][1]+=d1;bs[B][2]+=d2;bn[B]++; }
  y1-=ym*m1/cn;y2-=ym*m2c/cn; double det=c11*c22-c12*c12,k1=(y1*c22-y2*c12)/det,k2=(y2*c11-y1*c12)/det;
  double m=0,m2=0;int c=0;for(int B=0;B<NB;B++)if(bn[B]){double v=(bs[B][0]-k1*bs[B][1]-k2*bs[B][2])/bn[B];m+=v;m2+=v*v;c++;}m/=c;*mean=m; if(getenv("CHK")){double q[2]={0},qq[2]={0};for(int B=0;B<NB;B++)for(int t=0;t<2;t++){double v=bs[B][t+1]/bn[B];q[t]+=v/NB;qq[t]+=v*v/NB;}fprintf(stderr,"  check z: %.2f %.2f\n",q[0]/sqrt((qq[0]-q[0]*q[0])/19),q[1]/sqrt((qq[1]-q[1]*q[1])/19));}*err=sqrt((m2/c-m*m)/(c-1));}
int main(int a,char**v){int N=atoi(v[1]),T=atoi(v[2]);double b0=atof(v[3]),b1=atof(v[4]),db=atof(v[5]),work=atof(v[6]);
  uint64_t z=12345+1000*N+T;for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ULL;uint64_t y=z;y=(y^(y>>30))*0xbf58476d1ce4e5b9ULL;y=(y^(y>>27))*0x94d049bb133111ebULL;s4[i]=y^(y>>31);}
  for(double b=b0;b<b1+1e-9;b+=db){double m1,e1,m2,e2;run(N,T,2*T,b,work,&m1,&e1);run(N,2*T,2*T,b,2*work,&m2,&e2);
    printf("%d %d %.4f %.5f %.5f\n",N,T,b,2*m1-m2,sqrt(4*e1*e1+e2*e2));fflush(stdout);}}
