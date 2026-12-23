/* 4D SU(2), Wilson weight exp(b sum a0(U_p)), fine torus N^4 (N=2L), times block kernel prod exp(kap a0(U1 U2 V^-1)) on straight
   double links, V fixed: central signs eta (all block plaquettes -1) or V=1. Order parameter of the global rotation U->gUg^-1:
   w_mu(X) = vector part of eta*U1U2; S(k)=sum_{mu,a}|L^-4 sum_X e^{ikX} w|^2 at the 16 corner momenta. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef struct {double a[4];} Q;
static unsigned long long s[2];
static double rnd(){unsigned long long a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return ((s[1]+b)>>11)*(1.0/9007199254740992.0);}
static Q mul(Q x,Q y){Q r;double*a=x.a,*b=y.a;
 r.a[0]=a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3];
 r.a[1]=a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2];
 r.a[2]=a[0]*b[2]+a[2]*b[0]+a[3]*b[1]-a[1]*b[3];
 r.a[3]=a[0]*b[3]+a[3]*b[0]+a[1]*b[2]-a[2]*b[1];return r;}
static Q dag(Q x){x.a[1]=-x.a[1];x.a[2]=-x.a[2];x.a[3]=-x.a[3];return x;}
static int N,L,V4;static Q*U;static int*up,*dn;static int*co;
#define UU(x,m) U[4*(x)+(m)]
static int eta(int*c,int m,int fr){if(!fr)return 1;int t=0;for(int i=0;i<m;i++)t+=c[i]/2;return t&1?-1:1;}
static Q heat(Q A,int hot){ /* weight exp(<U,A^dag..>) : U A has a0 maximal */
 double k=0;for(int i=0;i<4;i++)k+=A.a[i]*A.a[i];k=sqrt(k);Q r;double x;
 if(k<1e-12)k=1e-12;
 /* Kennedy-Pendleton for density sqrt(1-x^2)e^{kx} */
 if(k>1.0){double d;do{double c=cos(2*M_PI*rnd());d=-(log(1-rnd())+c*c*log(1-rnd()))/k;}while(({double u=rnd();u*u>1-0.5*d;}));x=1-d;}
 else{do{x=2*rnd()-1;}while(rnd()>sqrt(1-x*x)*exp(k*(x-1)));}
 double z=2*rnd()-1,p=2*M_PI*rnd(),q=sqrt(fmax(0,1-x*x)),t=sqrt(1-z*z);
 r.a[0]=x;r.a[1]=q*z;r.a[2]=q*t*cos(p);r.a[3]=q*t*sin(p);
 Q B=A;for(int i=0;i<4;i++)B.a[i]/=k;return mul(r,dag(B));}
int main(int c,char**v){N=atoi(v[1]);double b=atof(v[2]),kap=atof(v[3]);int fr=atoi(v[4]),nt=atoi(v[5]),nm=atoi(v[6]);int hot=atoi(v[7]);s[0]=atoi(v[8])*7919ULL+12345;s[1]=88172645463325252ULL;for(int i=0;i<50;i++)rnd();
 L=N/2;V4=N*N*N*N;U=malloc(sizeof(Q)*4*V4);up=malloc(sizeof(int)*4*V4);dn=malloc(sizeof(int)*4*V4);co=malloc(sizeof(int)*4*V4);
 int st[4]={1,N,N*N,N*N*N};
 for(int x=0;x<V4;x++){int t=x;for(int m=0;m<4;m++){co[4*x+m]=t%N;t/=N;}for(int m=0;m<4;m++){int cc=co[4*x+m];up[4*x+m]=x+(cc==N-1?-(N-1):1)*st[m];dn[4*x+m]=x-(cc==0?-(N-1):1)*st[m];}}
 for(int i=0;i<4*V4;i++){Q q={{1,0,0,0}};if(hot){Q z={{0,0,0,0}};z.a[0]=1e-9;q=heat(z,1);}U[i]=q;}
 if(hot==2){int M=atoi(v[11]);FILE*f=fopen(v[10],"rb");Q*u=malloc(sizeof(Q)*4*M*M*M*M);if(!f||fread(u,sizeof(Q),4*M*M*M*M,f)!=(size_t)(4*M*M*M*M))return 1;fclose(f);
  for(int x=0;x<V4;x++){int*cx=&co[4*x];int y=cx[0]%M+M*(cx[1]%M+M*(cx[2]%M+M*(cx[3]%M)));for(int m=0;m<4;m++)UU(x,m)=u[4*y+m];}}
 double sk[16]={0},pl=0,w2=0,s2max=0;double bin[10][16];memset(bin,0,sizeof bin);
 for(int it=0;it<nt+nm;it++){
  for(int m=0;m<4;m++)for(int x=0;x<V4;x++){
   Q A={{0,0,0,0}};int xm=up[4*x+m];
   for(int n=0;n<4;n++)if(n!=m){
     Q a=mul(mul(UU(xm,n),dag(UU(up[4*x+n],m))),dag(UU(x,n)));
     int d=dn[4*x+n],dm=dn[4*xm+n];
     Q e=mul(mul(dag(UU(dm,n)),dag(UU(d,m))),UU(d,n));
     for(int i=0;i<4;i++)A.a[i]+=b*(a.a[i]+e.a[i]);}
   int*cx=&co[4*x];int ok=1;for(int n=0;n<4;n++)if(n!=m&&(cx[n]&1))ok=0;
   if(ok&&kap>0){int et=eta(cx,m,fr);Q p=(cx[m]&1)?UU(dn[4*x+m],m):UU(xm,m); /* tr(U1U2 V^-1): cyclic, V central */
     for(int i=0;i<4;i++)A.a[i]+=kap*et*p.a[i];}
   UU(x,m)=heat(A,0);}
  if(it>=nt){double f[16][4][3];memset(f,0,sizeof f);int L4=L*L*L*L;double ww=0;
   for(int x=0;x<V4;x++){int*cx=&co[4*x];if((cx[0]|cx[1]|cx[2]|cx[3])&1)continue;
    for(int m=0;m<4;m++){Q p=mul(UU(x,m),UU(up[4*x+m],m));int e=eta(cx,m,fr);
     for(int a=0;a<3;a++){double z=e*p.a[a+1];ww+=z*z;for(int k=0;k<16;k++){int g=0;for(int n=0;n<4;n++)if(k>>n&1)g+=cx[n]/2;f[k][m][a]+=(g&1)?-z:z;}}}}
   double pp=0;for(int x=0;x<V4;x++)for(int m=0;m<4;m++)for(int n=0;n<m;n++)pp+=mul(mul(UU(x,m),UU(up[4*x+m],n)),mul(dag(UU(up[4*x+n],m)),dag(UU(x,n)))).a[0];
   pl+=pp/(6.0*V4);w2+=ww/L4;int bi=(it-nt)*10/nm;
   for(int k=0;k<16;k++){double t=0;for(int m=0;m<4;m++)for(int a=0;a<3;a++)t+=f[k][m][a]*f[k][m][a];t/=(double)L4*L4;sk[k]+=t;bin[bi][k]+=t*10/nm;}}}
 if(c>9&&v[9][0]!='-'){FILE*f=fopen(v[9],"wb");fwrite(U,sizeof(Q),4*V4,f);fclose(f);}
 int kb=0;for(int k=0;k<16;k++){sk[k]/=nm;if(sk[k]>sk[kb])kb=k;}
 double tot=0;for(int k=0;k<16;k++)tot+=sk[k];double tb=0,te=0;for(int j=0;j<10;j++){double t=0;for(int k=0;k<16;k++)t+=bin[j][k];tb+=t/10;te+=t*t/10;}
 te=sqrt(fmax(0,te-tb*tb)/9);
 printf("N=%d b=%g kap=%g fr=%d hot=%d plaq=%.4f w2=%.4f Smax(k=%d)=%.5f Stot=%.5f(%.5f) ratio=Stot/w2=%.4f white=%.5f\n",N,b,kap,fr,hot,pl/nm,w2/nm,kb,sk[kb],tb,te,tot/(w2/nm),16.0/(L*L*L*L));
}
