/* EVIDENCE only. SU(2) lattice gauge theory in D = 4 or 5 dimensions, weight exp(B sum_p phi(s_p)), phi(s) = ((1+s)/2)^P, s = (1/2) tr U_p.
   P = 1 is the Wilson action with b = B/2. Local Metropolis with 3 hits, step tuned during the start-up phase.
   Usage: mc_form D L open P B sweeps start(0 cold, 1 hot) seed [hist]
   Output: D L open P B start  <phi> err  <s>  c = Var(sum phi)/#plaquettes  tau_int(sum phi) in sweeps  sd  check
   check = E|grad S|^2 / (12 E[S]/b) for P = 1, S = sum s (must be 1).                                                              */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef struct{double a,x,y,z;} Q;
static uint64_t s[4];
static inline uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline double U01(void){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return ((r>>11)+0.5)/9007199254740992.0;}
static inline Q mul(Q p,Q q){Q r={p.a*q.a-p.x*q.x-p.y*q.y-p.z*q.z,p.a*q.x+p.x*q.a+p.y*q.z-p.z*q.y,p.a*q.y+p.y*q.a+p.z*q.x-p.x*q.z,p.a*q.z+p.z*q.a+p.x*q.y-p.y*q.x};return r;}
static inline Q dg(Q p){Q r={p.a,-p.x,-p.y,-p.z};return r;}
static int D,L,V,P,op,*up,*dn;static char*on;static Q*U;static double st=0.6;
static inline double phi(double t){double y=0.5*(1+t),r=1;for(int i=0;i<P;i++)r*=y;return r;}
static int coord(int v,int m){for(int i=0;i<m;i++)v/=L;return v%L;}
static inline int pl(int v,int m,int n){return on[v*D*D+m*D+n];}
static int stap(int v,int m,Q*S){int k=0;for(int n=0;n<D;n++)if(n!=m){int vm=up[D*v+m],vn=up[D*v+n],w=dn[D*v+n],wm=up[D*w+m];
 if(pl(v,m,n))S[k++]=mul(U[D*v+n],mul(U[D*vn+m],dg(U[D*vm+n])));if(pl(w,m,n))S[k++]=mul(dg(U[D*w+n]),mul(U[D*w+m],U[D*wm+n]));}return k;}
static inline double dot(Q p,Q q){return p.a*q.a+p.x*q.x+p.y*q.y+p.z*q.z;}
static Q rq(void){double a,b,c,d,n;do{a=2*U01()-1;b=2*U01()-1;c=2*U01()-1;d=2*U01()-1;n=a*a+b*b+c*c+d*d;}while(n>1||n<1e-4);n=1/sqrt(n);Q r={a*n,b*n,c*n,d*n};return r;}
static long acc=0,tot=0;
static void sweep(double B){Q S[8];for(int i=0;i<D*V;i++){int v=i/D,m=i%D;int k=stap(v,m,S);if(!k)continue;Q u=U[i];double e=0;for(int j=0;j<k;j++)e+=phi(dot(u,S[j]));
 for(int h=0;h<3;h++){Q n;double q=1;if(h==2){n=rq();}else{Q g=rq();n.a=u.a+st*g.a;n.x=u.x+st*g.x;n.y=u.y+st*g.y;n.z=u.z+st*g.z;double r=1/sqrt(dot(n,n));n.a*=r;n.x*=r;n.y*=r;n.z*=r;}
  double f=0;for(int j=0;j<k;j++)f+=phi(dot(n,S[j]));if(h<2)tot++;if(U01()<q*exp(B*(f-e))){u=n;e=f;if(h<2)acc++;}}
 U[i]=u;}}
int main(int c,char**a){D=atoi(a[1]);L=atoi(a[2]);op=atoi(a[3]);P=atoi(a[4]);double B=atof(a[5]);int N=atoi(a[6]),hot=atoi(a[7]),seed=atoi(a[8]);int hist=c>9?atoi(a[9]):0;
 s[0]=seed*7919+L;s[1]=(uint64_t)(B*1e6)+17+P;s[2]=0x9E3779B97F4A7C15ULL+D;s[3]=12345+hot;for(int i=0;i<20;i++)U01();
 V=1;for(int i=0;i<D;i++)V*=L;up=malloc(4*D*V);dn=malloc(4*D*V);U=malloc(D*V*sizeof(Q));on=calloc(V*D*D,1);int pw=1,np=0;
 for(int m=0;m<D;m++){for(int v=0;v<V;v++){int x=(v/pw)%L;up[D*v+m]=v+(((x+1)%L)-x)*pw;dn[D*v+m]=v+(((x+L-1)%L)-x)*pw;}pw*=L;}
 for(int v=0;v<V;v++)for(int m=0;m<D;m++)for(int n=0;n<D;n++)if(m!=n){int ok=!op||(coord(v,m)<L-1&&coord(v,n)<L-1);on[v*D*D+m*D+n]=ok;if(m<n)np+=ok;}
 for(int i=0;i<D*V;i++){Q o={1,0,0,0};U[i]=hot?rq():o;}
 int th=200+N/5;for(int t=0;t<th;t++){sweep(B);if(t%10==9&&t<th*3/4){double r=(double)acc/tot;st*=r>0.5?1.1:0.9;if(st>3)st=3;acc=tot=0;}}
 double*e=malloc(8*N),me=0,ms=0,g2=0;Q S[8];
 for(int t=0;t<N;t++){sweep(B);double x=0,y=0;for(int v=0;v<V;v++)for(int m=0;m<D;m++)for(int n=m+1;n<D;n++)if(pl(v,m,n)){Q A=mul(U[D*v+n],mul(U[D*up[D*v+n]+m],dg(U[D*up[D*v+m]+n])));double q=dot(U[D*v+m],A);x+=phi(q);y+=q;}
  if(P==1&&t%10==0){double g=0;for(int i=0;i<D*V;i++){int k=stap(i/D,i%D,S);Q W={0,0,0,0};for(int j=0;j<k;j++){W.a+=S[j].a;W.x+=S[j].x;W.y+=S[j].y;W.z+=S[j].z;}double h=dot(U[i],W);g+=dot(W,W)-h*h;}g2+=g;}
  e[t]=x;me+=x/N;ms+=y/N;}
 double v=0;for(int t=0;t<N;t++)v+=(e[t]-me)*(e[t]-me)/N;double tau=0.5;for(int k=1;k<N/4;k++){double r=0;for(int t=0;t+k<N;t++)r+=(e[t]-me)*(e[t+k]-me);r/=(N-k)*v;tau+=r;if(k>6*tau)break;}
 double b=B/2;printf("%d %d %d %d %.4f %d  %.5f %.5f  %.5f  %.4f  %.1f",D,L,op,P,B,hot,me/np,sqrt(2*tau*v/N)/np,ms/np,v/np,tau);
 if(P==1)printf("  check %.4f",(g2/((N+9)/10))/(12*ms/b));printf("\n");
 if(hist){int H=hist;double*h=calloc(H,8);for(int t=0;t<N;t++){int k=(int)(e[t]/np*H);if(k<0)k=0;if(k>=H)k=H-1;h[k]+=1.0/N;}printf("H");for(int k=0;k<H;k++)printf(" %.4f",h[k]);printf("\n");}
 return 0;}
