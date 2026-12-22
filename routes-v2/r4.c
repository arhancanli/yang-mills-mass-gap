/* 4D SU(2) Wilson theory, weight exp(b sum_p s_p), s_p = tr U_p/2.  Heat bath + over-relaxation as in ../evidence/mc_step.c.  Evidence only.
   cc -O3 -o r4 r4.c -lm
   r4 d n b sec seed        : dD/db = 96 n^4 [u(n^4) - u((2n)^4)]
   r4 t w nt b sec seed     : box nt x w^3 with coupling bt >= b on the time plaquettes; mean s of a time plaquette on a grid of bt (input of tail.py)
   r4 e w nt b sec seed     : electric labels on the slice w^3 inside the box nt x w^3.
     In T = K^(1/2) W K^(1/2) the operator K is diagonal in spin networks. The law of the labels n_l (doubled spins, one per link of the slice)
     in the exact state T^nt/Z is measured by replacing the weight of a time plaquette by its part in representation n:
     q_n(U) = (n+1) v_n chi_n(U) exp(-b s(U)), v_n = 2 I_(n+1)(b)/b, sum_n q_n = 1.  a = sum n q_n, c = sum n^2 q_n.
     E = sum_l n_l:  <E> = <sum a_l>,  <E^2> = <(sum a_l)^2 - sum a_l^2 + sum c_l>.  Also p_n = <q_n> per link. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
typedef struct{double w,x,y,z;} Q;
static uint64_t S0,S1;
static inline double R(void){uint64_t a=S0,b=S1;S0=b;a^=a<<23;S1=a^b^(a>>17)^(b>>26);return (((S1+b)>>11)+0.5)*0x1.0p-53;}
static inline Q mm(Q a,Q b){return (Q){a.w*b.w-a.x*b.x-a.y*b.y-a.z*b.z, a.w*b.x+a.x*b.w+a.y*b.z-a.z*b.y, a.w*b.y-a.x*b.z+a.y*b.w+a.z*b.x, a.w*b.z+a.x*b.y-a.y*b.x+a.z*b.w};}
static inline Q cj(Q a){return (Q){a.w,-a.x,-a.y,-a.z};}
typedef struct{int V,l[4];int *f,*g;Q *U;} Lat;
static Lat mk(int T,int L){Lat A;A.l[0]=T;A.l[1]=A.l[2]=A.l[3]=L;A.V=T*L*L*L;A.f=malloc(4*A.V*sizeof(int));A.g=malloc(4*A.V*sizeof(int));A.U=malloc(4*A.V*sizeof(Q));
  for(int s=0;s<A.V;s++){int r=s,st=1;for(int d=0;d<4;d++){int c=r%A.l[d];r/=A.l[d];A.f[4*s+d]=s+st*(((c+1)%A.l[d])-c);A.g[4*s+d]=s+st*(((c+A.l[d]-1)%A.l[d])-c);st*=A.l[d];A.U[4*s+d]=(Q){1,0,0,0};}}return A;}
static inline Q staple(Lat*A,int s,int d,int skip0){Q t={0,0,0,0};Q*U=A->U;int sd=A->f[4*s+d];
  for(int n=skip0;n<4;n++)if(n!=d){Q a=mm(mm(U[4*sd+n],cj(U[4*A->f[4*s+n]+d])),cj(U[4*s+n]));int m=A->g[4*s+n];
    Q b=mm(mm(cj(U[4*A->f[4*m+d]+n]),cj(U[4*m+d])),U[4*m+n]);t.w+=a.w+b.w;t.x+=a.x+b.x;t.y+=a.y+b.y;t.z+=a.z+b.z;}return t;}
/* On T=1 a spatial link enters its time plaquette twice, so the action is not linear in it. There the heat bath uses the
   spatial staples only and the time plaquette is put in by accept/reject; no over-relaxation of spatial links. */
static int NOFIX=0; /* 1 = PLANTED: ignore this and treat the double occurrence as linear */
static inline double tp(Lat*A,int s,int d,Q u){Q g=mm(mm(A->U[4*s],u),cj(mm(u,A->U[4*A->f[4*s+d]])));return g.w;}
static void hb(Lat*A,double b){for(int s=0;s<A->V;s++)for(int d=0;d<4;d++){int one=(A->l[0]==1&&d>0&&!NOFIX);Q old=A->U[4*s+d];Q t=staple(A,s,d,one);double k=sqrt(t.w*t.w+t.x*t.x+t.y*t.y+t.z*t.z);if(k<1e-14){k=1e-14;t.w=k;}double B=b*k,a;
  if(B>1.6){for(;;){double c=cos(2*M_PI*R());double e=-(log(R())*c*c+log(R()))/B;double r=R();a=1-e;if(r*r<=1-0.5*e&&a>=-1)break;}}
  else for(;;){a=2*R()-1;double r=R();if(r*r<(1-a*a)*exp(2*B*(a-1)))break;}
  double q=sqrt(fmax(0.,1-a*a)),c=2*R()-1,p=2*M_PI*R(),h=sqrt(1-c*c)*q;Q g={a,h*cos(p),h*sin(p),c*q};Q v={t.w/k,-t.x/k,-t.y/k,-t.z/k};Q nu=mm(g,v);if(one&&R()>=exp(b*(tp(A,s,d,nu)-tp(A,s,d,old))))continue;A->U[4*s+d]=nu;}}
static void ovr(Lat*A){for(int s=0;s<A->V;s++)for(int d=0;d<4;d++){if(A->l[0]==1&&d>0)continue;Q t=staple(A,s,d,0);double k2=t.w*t.w+t.x*t.x+t.y*t.y+t.z*t.z;if(k2<1e-20)continue;Q v=cj(t);Q r=mm(mm(v,cj(A->U[4*s+d])),v);r.w/=k2;r.x/=k2;r.y/=k2;r.z/=k2;
  double n=1/sqrt(r.w*r.w+r.x*r.x+r.y*r.y+r.z*r.z);r.w*=n;r.x*=n;r.y*=n;r.z*=n;A->U[4*s+d]=r;}}
static double pl(Lat*A){double t=0;Q*U=A->U;for(int s=0;s<A->V;s++)for(int m=0;m<4;m++)for(int n=m+1;n<4;n++){Q a=mm(U[4*s+m],U[4*A->f[4*s+m]+n]),b=mm(U[4*s+n],U[4*A->f[4*s+n]+m]);t+=a.w*b.w+a.x*b.x+a.y*b.y+a.z*b.z;}return t/(6.*A->V);}

/* two couplings: bt on plaquettes that contain direction 0, bs on the others */
static inline Q staple2(Lat*A,int s,int d,double bt,double bs){Q t={0,0,0,0};Q*U=A->U;int sd=A->f[4*s+d];
  for(int n=0;n<4;n++)if(n!=d){double k=(n==0||d==0)?bt:bs;Q a=mm(mm(U[4*sd+n],cj(U[4*A->f[4*s+n]+d])),cj(U[4*s+n]));int m=A->g[4*s+n];
    Q b=mm(mm(cj(U[4*A->f[4*m+d]+n]),cj(U[4*m+d])),U[4*m+n]);t.w+=k*(a.w+b.w);t.x+=k*(a.x+b.x);t.y+=k*(a.y+b.y);t.z+=k*(a.z+b.z);}return t;}
static void hb2(Lat*A,double bt,double bs){for(int s=0;s<A->V;s++)for(int d=0;d<4;d++){Q t=staple2(A,s,d,bt,bs);double B=sqrt(t.w*t.w+t.x*t.x+t.y*t.y+t.z*t.z),a;if(B<1e-14){B=1e-14;t.w=B;}
  if(B>1.6){for(;;){double c=cos(2*M_PI*R());double e=-(log(R())*c*c+log(R()))/B;double r=R();a=1-e;if(r*r<=1-0.5*e&&a>=-1)break;}}
  else for(;;){a=2*R()-1;double r=R();if(r*r<(1-a*a)*exp(2*B*(a-1)))break;}
  double q=sqrt(fmax(0.,1-a*a)),c=2*R()-1,p=2*M_PI*R(),h=sqrt(1-c*c)*q;Q g={a,h*cos(p),h*sin(p),c*q};Q v={t.w/B,-t.x/B,-t.y/B,-t.z/B};A->U[4*s+d]=mm(g,v);}}
static double plt(Lat*A){double t=0;Q*U=A->U;for(int s=0;s<A->V;s++)for(int n=1;n<4;n++){Q a=mm(U[4*s],U[4*A->f[4*s]+n]),b=mm(U[4*s+n],U[4*A->f[4*s+n]]);t+=a.w*b.w+a.x*b.x+a.y*b.y+a.z*b.z;}return t/(3.*A->V);}
static const double GR[]={1,1.1,1.25,1.45,1.7,2,2.4,3,3.8,5};
static int tailrun(char**v){int w=atoi(v[2]),nt=atoi(v[3]);double b=atof(v[4]),sec=atof(v[5])/10;Lat A=mk(nt,w);printf("TAIL w=%d nt=%d b=%.3f",w,nt,b);
  for(int g=0;g<10;g++){double bt=b*GR[g];for(int i=0;i<150;i++)hb2(&A,bt,b);double B[20]={0};long n[20]={0};clock_t c0=clock();for(int k=0;k<20;k++){double end=sec*(k+1)/20;do{hb2(&A,bt,b);B[k]+=plt(&A);n[k]++;}while((double)(clock()-c0)/CLOCKS_PER_SEC<end);}
    double M=0,E=0;for(int k=0;k<20;k++)M+=B[k]/n[k]/20;for(int k=0;k<20;k++){double x=B[k]/n[k]-M;E+=x*x;}printf(" %.4f:%.6f:%.6f",bt,M,sqrt(E/20/19));}printf("\n");return 0;}
#define NB 40
static void therm(Lat*A,double b,int k){for(int i=0;i<k;i++){hb(A,b);ovr(A);}}
static void cube(int L,double b,double sec,double*m,double*e,long*cnt){Lat A=mk(L,L);therm(&A,b,150);clock_t c0=clock();double bs[NB]={0};long n[NB]={0};
  for(int k=0;k<NB;k++){double end=sec*(k+1)/NB;do{hb(&A,b);ovr(&A);bs[k]+=pl(&A);n[k]++;}while((double)(clock()-c0)/CLOCKS_PER_SEC<end);}
  double M=0,W=0,E=0;for(int k=0;k<NB;k++){M+=bs[k];W+=n[k];}M/=W;for(int k=0;k<NB;k++){double x=bs[k]/n[k]-M;E+=x*x;}*m=M;*e=sqrt(E/NB/(NB-1));*cnt=(long)W;}
#define G 4000
static double ta[G+2],tc[G+2],tq[8][G+2];
static double bes(int n,double x){double t=1;for(int k=1;k<=n;k++)t*=x/2/k;double s=t;for(int k=1;k<200;k++){t*=x*x/4/k/(k+n);s+=t;if(t<1e-18*s)break;}return s;}
int main(int c,char**v){int e=v[1][0]!='d';int o=e?1:0;double b=atof(v[3+o]),sec=atof(v[4+o]);int seed=atoi(v[5+o]);
  S0=88172645463325252ULL^((uint64_t)seed*0x9E3779B97F4A7C15ULL);S1=0x2545F4914F6CDD1DULL+seed;for(int i=0;i<50;i++)R();
  if(v[1][0]=='t')return tailrun(v);
  if(!e){int n=atoi(v[2]);double m1,e1,m2,e2;long n1,n2;cube(n,b,sec*0.3,&m1,&e1,&n1);cube(2*n,b,sec*0.7,&m2,&e2,&n2);double w=96.*n*n*n*n;
    printf("CUBE n=%d b=%.3f u_n=%.6f u_2n=%.6f dD/db=%.3f err=%.3f ratio=%.1f  pred_large_b=%.2f  sweeps=%ld,%ld\n",n,b,m1,m2,w*(m1-m2),w*hypot(e1,e2),(m1-m2)/hypot(e1,e2),22.5/b+15/(b*log(b)),n1,n2);return 0;}
  int w=atoi(v[2]),nt=atoi(v[3]);
  for(int i=0;i<=G+1;i++){double s=-1+2.0*i/G,x0=1,x1=2*s,A=0,C=0,ex=exp(-b*s);for(int n=0;n<40;n++){double q=(n+1)*2*bes(n+1,b)/b*x0*ex;A+=n*q;C+=n*n*q;if(n<8)tq[n][i]=q;double x2=2*s*x1-x0;x0=x1;x1=x2;}ta[i]=A;tc[i]=C;}
  Lat A=mk(nt,w);therm(&A,b,300);clock_t c0=clock();int nl=3*w*w*w;double B1[NB]={0},B2[NB]={0},BP[8][NB];long n[NB]={0};for(int j=0;j<8;j++)for(int k=0;k<NB;k++)BP[j][k]=0;
  for(int k=0;k<NB;k++){double end=sec*(k+1)/NB;do{hb(&A,b);ovr(&A);double*sa=calloc(nt,8),*sd=calloc(nt,8);
      for(int s=0;s<A.V;s++){int t=s%nt;for(int d=1;d<4;d++){Q p=mm(mm(A.U[4*s],A.U[4*A.f[4*s]+d]),cj(mm(A.U[4*s+d],A.U[4*A.f[4*s+d]])));double y=(p.w+1)*G/2;int i=(int)y;if(i<0)i=0;if(i>G-1)i=G-1;double r=y-i;
        double a=ta[i]*(1-r)+ta[i+1]*r,cc=tc[i]*(1-r)+tc[i+1]*r;sa[t]+=a;sd[t]+=cc-a*a;for(int j=0;j<8;j++)BP[j][k]+=(tq[j][i]*(1-r)+tq[j][i+1]*r)/(nt*(double)nl);}}
      for(int t=0;t<nt;t++){B1[k]+=sa[t]/nt;B2[k]+=(sa[t]*sa[t]+sd[t])/nt;}free(sa);free(sd);n[k]++;}while((double)(clock()-c0)/CLOCKS_PER_SEC<end);}
  double W=0,M1=0,M2=0,E1=0,E2=0,P[8]={0};for(int k=0;k<NB;k++){W+=n[k];M1+=B1[k];M2+=B2[k];for(int j=0;j<8;j++)P[j]+=BP[j][k];}M1/=W;M2/=W;for(int j=0;j<8;j++)P[j]/=W;
  for(int k=0;k<NB;k++){double x=B1[k]/n[k]-M1,y=B2[k]/n[k]-2*M1*B1[k]/n[k]-(M2-2*M1*M1);E1+=x*x;E2+=y*y;}
  printf("ELEC w=%d nt=%d b=%.2f links=%d <E>=%.3f(%.3f) var=%.2f(%.2f) p_n=",w,nt,b,nl,M1,sqrt(E1/NB/(NB-1)),M2-M1*M1,sqrt(E2/NB/(NB-1)));for(int j=0;j<6;j++)printf("%.4f ",P[j]);printf(" sweeps=%.0f\n",W);return 0;}
