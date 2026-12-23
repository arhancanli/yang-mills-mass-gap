/* Box number P = 2 log Z(T) - log Z(2T) of a 4D SU(2) lattice action given by a list of local terms, weight exp(lam sum k_i O_i).
   Floating point, statistical errors: a measurement, NOT proof.   clang -O2 -o pbox pbox.c -lm
   pbox terms.tab coef.txt l0 l1 l2 l3 td s lam ntherm sec nbin seed [cov]
     l = big box B2 (l[td] = 2T); B1 = the same box cut in two halves of T slices in direction td.  The field lives on the links of B2.
     Neighbour table A: two separate boxes B1.  Table B: one box B2.  Action  lam [ (1-s) S_A + s S_B ],  S = sum k_i O_i.
     s = 0: 2 log Z(T);  s = 1: log Z(2T).  So
        (i)  P = int_0^1 ds <lam (S_A - S_B)>_s                      (regluing, works at the target coupling)
        (ii) dP/dlam = <S_A>_{s=0} - <S_B>_{s=1}                      (scaling all coefficients)
   terms.tab = table written by two-ends/remainder/terms.py; coef.txt = lines "name value".
   Update: one link at a time.  All loops through the link are collected; the log weight is t.U + U^T Q U + higher powers.
   Proposal: exact heat bath for the linearisation at the direction of t (depends on the surroundings only), then accept or reject; and a reflection.
   sec = CPU seconds of measurement.  Prints means and errors from nbin bins. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
typedef struct{double w,x,y,z;} Q;
static uint64_t S0,S1;
static inline double R(void){uint64_t a=S0,b=S1;S0=b;a^=a<<23;S1=a^b^(a>>17)^(b>>26);return (((S1+b)>>11)+0.5)*0x1.0p-53;}
static inline Q mm(Q a,Q b){return (Q){a.w*b.w-a.x*b.x-a.y*b.y-a.z*b.z,a.w*b.x+a.x*b.w+a.y*b.z-a.z*b.y,a.w*b.y-a.x*b.z+a.y*b.w+a.z*b.x,a.w*b.z+a.x*b.y-a.y*b.x+a.z*b.w};}
static inline Q cj(Q a){return (Q){a.w,-a.x,-a.y,-a.z};}
static inline double dt(Q a,Q b){return a.w*b.w+a.x*b.x+a.y*b.y+a.z*b.z;}
static inline Q ax(Q a,double c,Q b){return (Q){a.w+c*b.w,a.x+c*b.x,a.y+c*b.y,a.z+c*b.z};}
static inline Q sc(double c,Q a){return (Q){c*a.w,c*a.x,c*a.y,c*a.z};}
#define MT 90
#define MP 400
static int NT,NW,ND;static char nm[MT][24];static double kap[MT];
static struct{int n,s[8],np,t[5];} Wp[MP];static struct{int t,a,oa[4],b,ob[4],p,q;} Dp[MP];
static void rd(const char*fn){FILE*f=fopen(fn,"r");char c[8];if(!f||fscanf(f," N %d",&NT)!=1)exit(1);for(int i=0;i<NT;i++)fscanf(f,"%23s",nm[i]);
  while(fscanf(f,"%7s",c)==1&&c[0]!='E'){if(c[0]=='W'){fscanf(f,"%d",&Wp[NW].n);for(int i=0;i<Wp[NW].n;i++)fscanf(f,"%d",&Wp[NW].s[i]);fscanf(f,"%d",&Wp[NW].np);for(int i=0;i<Wp[NW].np;i++)fscanf(f,"%d",&Wp[NW].t[i]);NW++;}
    else{fscanf(f,"%d %d",&Dp[ND].t,&Dp[ND].a);for(int i=0;i<4;i++)fscanf(f,"%d",&Dp[ND].oa[i]);fscanf(f,"%d",&Dp[ND].b);for(int i=0;i<4;i++)fscanf(f,"%d",&Dp[ND].ob[i]);fscanf(f,"%d %d",&Dp[ND].p,&Dp[ND].q);ND++;}}fclose(f);}
static int N,L[4],td,*nf[2],*ng[2];static Q*U;
static int stp(int side,int s,int d,int sg){return sg>0?nf[side][4*s+d]:ng[side][4*s+d];}
static void nbr(void){for(int side=0;side<2;side++){nf[side]=malloc(16*N);ng[side]=malloc(16*N);for(int s=0;s<N;s++){int x[4],r=s,st=1;for(int d=0;d<4;d++){x[d]=r%L[d];r/=L[d];}
      for(int d=0;d<4;d++){int c=x[d],m=L[d],b0=0;if(d==td&&side==0){m/=2;b0=(c/m)*m;c-=b0;}int cf=(c+1)%m+b0,cb=(c+m-1)%m+b0;nf[side][4*s+d]=s+st*(cf-x[d]);ng[side][4*s+d]=s+st*(cb-x[d]);st*=L[d];}}}}
/* loops as instances: q[j] = 2*link + dagger */
typedef struct{int n,q[8],np,t[5],side;double c[5];} Inst;static Inst*I;static int nI;
typedef struct{int a,b,t,side;double c;} DI;static DI*Di;static int nD;
typedef struct{int m,q[7];double c;} E1;                /* linear */
typedef struct{int m,q[7],pid,hi;double c[5];} E2;       /* powers, or plaquette needed for products */
typedef struct{int n,q[8],p1,p2;double c,c2;} E3;        /* link occurs twice (wrapping loops); c2 = coefficient of the square */
typedef struct{int i,pid;double c;} L1;typedef struct{int i,j;double c;} L2;
static E1*e1;static E2*e2;static E3*e3;static L1*l1;static L2*l2;static int*o1,*o2,*o3,*ol,*oq;static double*wP;
static int seq(int side,int s,const int*st,int n,int*q){int c=s;for(int k=0;k<n;k++){int d=st[k]&3;if(st[k]<4){q[k]=2*(4*c+d);c=stp(side,c,d,1);}else{c=stp(side,c,d,-1);q[k]=2*(4*c+d)+1;}}if(c!=s){fprintf(stderr,"open loop\n");exit(2);}return 0;}
static inline Q el(int q){Q a=U[q>>1];return q&1?cj(a):a;}
static Q prodq(const int*q,int m){Q h=el(q[0]);for(int i=1;i<m;i++)h=mm(h,el(q[i]));return h;}
static double wI(const Inst*a){return prodq(a->q,a->n).w;}
static void build(double s,double lam){int two=s>0&&s<1,only=s>=1;int useD=0;for(int k=0;k<ND;k++)useD|=kap[Dp[k].t]!=0;
  I=malloc((size_t)N*NW*2*sizeof(Inst));int*pid[2]={calloc(6*N,4),calloc(6*N,4)};
  for(int v=0;v<NW;v++){int any=useD&&v<6;for(int j=0;j<Wp[v].np;j++)any|=kap[Wp[v].t[j]]!=0;if(!any)continue;
    for(int x=0;x<N;x++){int qa[2][8];for(int e=0;e<2;e++)seq(e,x,Wp[v].s,Wp[v].n,qa[e]);int same=!memcmp(qa[0],qa[1],4*Wp[v].n);
      for(int e=0;e<2;e++){if(!two&&e!=only)continue;if(two&&same&&e==1){if(v<6)pid[1][6*x+v]=pid[0][6*x+v];continue;}
        Inst*a=I+nI;a->n=Wp[v].n;memcpy(a->q,qa[e],32);a->np=Wp[v].np;a->side=(two&&same)?2:e;double wt=lam*(two&&!same?(e?s:1-s):1);for(int j=0;j<5;j++){a->c[j]=0;if(j<a->np){a->t[j]=Wp[v].t[j];a->c[j]=wt*kap[a->t[j]];}}
        if(v<6)pid[e][6*x+v]=nI;nI++;}}}
  I=realloc(I,(size_t)nI*sizeof(Inst));wP=calloc(nI,8);Di=malloc(((size_t)N*ND*2+1)*sizeof(DI));
  if(useD)for(int k=0;k<ND;k++){if(kap[Dp[k].t]==0)continue;if(Dp[k].p!=1||Dp[k].q!=1)exit(3);for(int x=0;x<N;x++){int p[2][2];for(int e=0;e<2;e++){int a=x,b=x;
        for(int d=0;d<4;d++){int m=Dp[k].oa[d];for(;m>0;m--)a=stp(e,a,d,1);for(;m<0;m++)a=stp(e,a,d,-1);m=Dp[k].ob[d];for(;m>0;m--)b=stp(e,b,d,1);for(;m<0;m++)b=stp(e,b,d,-1);}
        p[e][0]=pid[e][6*a+Dp[k].a];p[e][1]=pid[e][6*b+Dp[k].b];}int same=two&&p[0][0]==p[1][0]&&p[0][1]==p[1][1];
      for(int e=0;e<2;e++){if(!two&&e!=only)continue;if(same&&e==1)continue;Di[nD++]=(DI){p[e][0],p[e][1],Dp[k].t,same?2:e,lam*kap[Dp[k].t]*(two&&!same?(e?s:1-s):1)};}}}
  int nl=4*N;o1=calloc(nl+1,4);o2=calloc(nl+1,4);o3=calloc(nl+1,4);ol=calloc(nl+1,4);oq=calloc(nl+1,4);
  for(int pass=0;pass<2;pass++){static int*c1,*c2,*c3;if(pass){for(int l=0;l<nl;l++){o1[l+1]+=o1[l];o2[l+1]+=o2[l];o3[l+1]+=o3[l];}e1=malloc((o1[nl]+1)*sizeof(E1));e2=malloc((o2[nl]+1)*sizeof(E2));e3=malloc((o3[nl]+1)*sizeof(E3));c1=calloc(nl,4);c2=calloc(nl,4);c3=calloc(nl,4);}
    for(int i=0;i<nI;i++){Inst*a=I+i;int n=a->n,isp=useD&&n==4;int nz=0,hi=0;for(int j=0;j<5;j++){nz|=a->c[j]!=0;hi|=j>=2&&a->c[j]!=0;}if(!nz&&!isp)continue;int nonl=isp||hi||a->c[1]!=0;
      for(int p=0;p<n;p++){int l=a->q[p]>>1,mult=0,first=1,p2=-1;for(int j=0;j<n;j++)if(a->q[j]>>1==l){mult++;if(j<p)first=0;if(j>p)p2=j;}
        if(mult==2){if(!first)continue;if(hi||isp)exit(4);if(!pass)o3[l+1]++;else{E3*e=e3+o3[l]+c3[l]++;e->n=n;memcpy(e->q,a->q,32);e->p1=p;e->p2=p2;e->c=a->c[0];e->c2=a->c[1];}continue;}if(mult>2)exit(5);
        int v[7];for(int j=0;j<n-1;j++)v[j]=a->q[(p+1+j)%n];if(!(a->q[p]&1)){int z[7];for(int j=0;j<n-1;j++)z[j]=v[n-2-j]^1;memcpy(v,z,28);}
        if(!nonl){if(!pass)o1[l+1]++;else{E1*e=e1+o1[l]+c1[l]++;e->m=n-1;memcpy(e->q,v,28);e->c=a->c[0];}}
        else{if(!pass)o2[l+1]++;else{E2*e=e2+o2[l]+c2[l]++;e->m=n-1;memcpy(e->q,v,28);memcpy(e->c,a->c,40);e->hi=hi;e->pid=isp?i:-1;}}}}}
  for(int pass=0;pass<2;pass++){static int*c1,*c2;if(pass){for(int l=0;l<nl;l++){ol[l+1]+=ol[l];oq[l+1]+=oq[l];}l1=malloc((ol[nl]+1)*sizeof(L1));l2=malloc((oq[nl]+1)*sizeof(L2));c1=calloc(nl,4);c2=calloc(nl,4);}
    for(int k=0;k<nD;k++){DI*d=Di+k;for(int w=0;w<2;w++){int pa=w?d->b:d->a,pb=w?d->a:d->b;for(int j=0;j<4;j++){int l=I[pa].q[j]>>1,in=0;for(int h=0;h<4;h++)in|=I[pb].q[h]>>1==l;if(in&&w)continue;
          int ia=-1,ib=-1;if(pass)for(int h=o2[l];h<o2[l+1];h++){if(e2[h].pid==pa)ia=h-o2[l];if(e2[h].pid==pb)ib=h-o2[l];}
          if(in){if(!pass)oq[l+1]++;else l2[oq[l]+c2[l]++]=(L2){ia,ib,d->c};}else{if(!pass)ol[l+1]++;else l1[ol[l]+c1[l]++]=(L1){ia,pb,d->c};}}}}}
  if(useD)for(int i=0;i<nI;i++)if(I[i].n==4)wP[i]=1;}
/* U' = n (a, r) with weight exp(B a) */
static Q draw(Q g){double B=sqrt(dt(g,g)),a;if(B<1e-13){Q u;double r;do{u=(Q){2*R()-1,2*R()-1,2*R()-1,2*R()-1};r=dt(u,u);}while(r>1||r<1e-6);return sc(1/sqrt(r),u);}
  if(B>1.6){for(;;){double c=cos(2*M_PI*R());double e=-(log(R())*c*c+log(R()))/B;double r=R();a=1-e;if(r*r<=1-0.5*e&&a>=-1)break;}}
  else for(;;){a=2*R()-1;double r=R();if(r*r<(1-a*a)*exp(2*B*(a-1)))break;}
  double q=sqrt(fmax(0.,1-a*a)),c=2*R()-1,p=2*M_PI*R(),h=sqrt(1-c*c)*q;return mm(sc(1/B,g),(Q){a,h*cos(p),h*sin(p),c*q});}
static long nac,ntr;static int tst;static double tE;
typedef struct{Q t;double q[4][4];int nh,anyq,n4;double M4[96][4][4],c4[96];Q v[512];const double*c[512];} Env;
static inline Q qv(Env*e,Q u){double*a=(double*)&u,r[4];for(int i=0;i<4;i++)r[i]=e->q[i][0]*a[0]+e->q[i][1]*a[1]+e->q[i][2]*a[2]+e->q[i][3]*a[3];return (Q){r[0],r[1],r[2],r[3]};}
static inline Q mv(double M[4][4],Q u){double*a=(double*)&u,r[4];for(int i=0;i<4;i++)r[i]=M[i][0]*a[0]+M[i][1]*a[1]+M[i][2]*a[2]+M[i][3]*a[3];return (Q){r[0],r[1],r[2],r[3]};}
static inline double En(Env*e,Q u){double s=dt(e->t,u);if(e->anyq)s+=dt(u,qv(e,u));for(int i=0;i<e->nh;i++){double w=dt(e->v[i],u);const double*c=e->c[i];s+=w*w*w*(c[2]+w*(c[3]+w*c[4]));}for(int i=0;i<e->n4;i++){double w=dt(u,mv(e->M4[i],u));s+=e->c4[i]*w*w;}return s;}
static inline void addq(Env*e,double c,Q a,Q b){double*x=(double*)&a,*y=(double*)&b;for(int i=0;i<4;i++)for(int j=0;j<4;j++)e->q[i][j]+=0.5*c*(x[i]*y[j]+x[j]*y[i]);}
static void link1(int l,int refl){Env e;e.t=(Q){0,0,0,0};e.nh=0;e.anyq=0;e.n4=0;for(int i=o1[l];i<o1[l+1];i++)e.t=ax(e.t,e1[i].c,prodq(e1[i].q,e1[i].m));
  int n2=o2[l+1]-o2[l];Q v[512];if(n2>512)exit(7);if(n2||o3[l+1]>o3[l]){memset(e.q,0,sizeof e.q);e.anyq=1;double cl[512];E2*b=e2+o2[l];
    for(int i=0;i<n2;i++){v[i]=prodq(b[i].q,b[i].m);cl[i]=b[i].c[0];if(b[i].c[1]!=0)addq(&e,b[i].c[1],v[i],v[i]);if(b[i].hi){e.v[e.nh]=v[i];e.c[e.nh++]=b[i].c;}}
    for(int i=ol[l];i<ol[l+1];i++)cl[l1[i].i]+=l1[i].c*wP[l1[i].pid];for(int i=oq[l];i<oq[l+1];i++)addq(&e,l2[i].c,v[l2[i].i],v[l2[i].j]);
    for(int i=0;i<n2;i++)e.t=ax(e.t,cl[i],v[i]);
    for(int i=o3[l];i<o3[l+1];i++){E3*z=e3+i;Q X={1,0,0,0},Y=X;for(int j=z->p1+1;j<z->p2;j++)X=mm(X,el(z->q[j]));for(int j=z->p2+1;j<z->n+z->p1;j++)Y=mm(Y,el(z->q[j%z->n]));int d1=z->q[z->p1]&1,d2=z->q[z->p2]&1;
      static const Q B4[4]={{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}};double M[4][4];for(int a=0;a<4;a++){Q A=mm(mm(d1?cj(B4[a]):B4[a],X),(Q){1,0,0,0});for(int c=0;c<4;c++){Q C=mm(d2?cj(B4[c]):B4[c],Y);M[a][c]=mm(A,C).w;}}
      for(int a=0;a<4;a++)for(int c=0;c<4;c++)e.q[a][c]+=0.5*z->c*(M[a][c]+M[c][a]);
      if(z->c2!=0){if(e.n4>=96)exit(6);for(int a=0;a<4;a++)for(int c=0;c<4;c++)e.M4[e.n4][a][c]=0.5*(M[a][c]+M[c][a]);e.c4[e.n4++]=z->c2;}}}
  Q u=U[l],g=e.t,r;double tt=sqrt(dt(e.t,e.t));if(e.anyq){Q uh=tt>1e-12?sc(1/tt,e.t):(Q){1,0,0,0};g=ax(g,2,qv(&e,uh));for(int i=0;i<e.nh;i++){double w=dt(e.v[i],uh);const double*c=e.c[i];g=ax(g,w*w*(3*c[2]+w*(4*c[3]+w*5*c[4])),e.v[i]);}for(int i=0;i<e.n4;i++){Q m=mv(e.M4[i],uh);g=ax(g,4*e.c4[i]*dt(uh,m),m);}}
  if(refl){double g2=dt(g,g);if(g2<1e-20)return;r=ax(sc(-1,u),2*dt(u,g)/g2,g);}else r=draw(g);
  if(tst){tE=(e.anyq?En(&e,r)-En(&e,u):dt(e.t,r)-dt(e.t,u));}
  if(e.anyq&&!tst){double d=En(&e,r)-En(&e,u);if(!refl)d-=dt(g,r)-dt(g,u);ntr++;if(d<0&&R()>=exp(d))return;nac++;}
  U[l]=r=sc(1/sqrt(dt(r,r)),r);E2*b=e2+o2[l];for(int i=0;i<n2;i++)if(b[i].pid>=0)wP[b[i].pid]=dt(r,v[i]);}
static double O[2][MT];
static void meas(void){memset(O,0,sizeof O);for(int i=0;i<nI;i++){Inst*a=I+i;double w=wI(a),p=1,o[5];for(int j=0;j<a->np;j++)o[j]=p*=w;for(int e=0;e<2;e++)if(a->side==2||a->side==e)for(int j=0;j<a->np;j++)O[e][a->t[j]]+=o[j];}
  for(int k=0;k<nD;k++){double x=wP[Di[k].a]*wP[Di[k].b];for(int e=0;e<2;e++)if(Di[k].side==2||Di[k].side==e)O[e][Di[k].t]+=x;}}
/* mean square of the Polyakov loop in direction d on table e, averaged over lines (tr/2)^2 */
static double poly(int e,int d){double a=0;int n=0,len=(d==td&&e==0)?L[d]/2:L[d];for(int s=0;s<N;s++){int r=s;for(int k=0;k<d;k++)r/=L[k];if((r%L[d])%len)continue;Q H={1,0,0,0};int c=s;for(int k=0;k<len;k++){H=mm(H,U[4*c+d]);c=nf[e][4*c+d];}a+=H.w*H.w;n++;}return a/n;}
#define NB 100
int main(int c,char**v){if(c<14)return 1;rd(v[1]);FILE*f=fopen(v[2],"r");char s0[24];double x;int nk=0;while(fscanf(f,"%23s %lf",s0,&x)==2){int ok=0;for(int i=0;i<NT;i++)if(!strcmp(s0,nm[i])){kap[i]=x;ok=1;nk++;}if(!ok)return 2;}fclose(f);
  N=1;for(int d=0;d<4;d++){L[d]=atoi(v[3+d]);N*=L[d];}td=atoi(v[7]);double s=atof(v[8]),lam=atof(v[9]);int nth=atoi(v[10]);double sec=atof(v[11]);int nb=atoi(v[12]),seed=atoi(v[13]),cov=c>14;if(nb>NB)return 3;
  S0=88172645463325252ULL^((uint64_t)seed*0x9E3779B97F4A7C15ULL);S1=0x2545F4914F6CDD1DULL+seed;for(int i=0;i<50;i++)R();U=malloc(4*N*sizeof(Q));for(int l=0;l<4*N;l++)U[l]=(Q){1,0,0,0};nbr();build(s,lam);
  int two=s>0&&s<1,own=s>=1;clock_t c0=clock();
  if(nth==-1){ /* self test: log weight of link1 against the total action computed from scratch by independent products */
    double mx=0,md=0;for(int l=0;l<4*N;l++)U[l]=draw((Q){0,0,0,0});for(int i=0;i<nI;i++)wP[i]=I[i].n==4?wI(I+i):0;for(int k=0;k<4;k++)for(int l=0;l<4*N;l++)link1(l,k&1);
    for(int k=0;k<400;k++){int l=(int)(R()*4*N);double A[2];for(int h=0;h<2;h++){double t=0;for(int i=0;i<nI;i++){double w=wI(I+i),p=1;for(int j=0;j<I[i].np;j++){p*=w;t+=I[i].c[j]*p;}}for(int i=0;i<nD;i++)t+=Di[i].c*wI(I+Di[i].a)*wI(I+Di[i].b);A[h]=t;if(!h){tst=1;link1(l,0);}}
      double d=fabs(A[1]-A[0]-tE);if(d>mx)mx=d;if(fabs(tE)>md)md=fabs(tE);}printf("SELFTEST %s s=%.2f largest error %.2e, largest change %.2f\n",v[2],s,mx,md);return 0;}for(int i=0;i<nth;i++){for(int l=0;l<4*N;l++)link1(l,0);for(int l=0;l<4*N;l++)link1(l,1);}nac=ntr=0;
  static double bS[NB][4],bO[NB][MT],bPl[NB][2];static long n[NB];double s2=0,s1=0;double*C=calloc(MT*MT,8),*mO=calloc(MT,8);long nt=0;clock_t c1=clock();
  for(int b=0;b<nb;b++){double end=sec*(b+1)/nb;do{for(int l=0;l<4*N;l++)link1(l,0);for(int l=0;l<4*N;l++)link1(l,1);meas();double SA=0,SB=0;for(int i=0;i<NT;i++){SA+=kap[i]*O[0][i];SB+=kap[i]*O[1][i];}
      double y=two?lam*(SA-SB):(own?SB:SA);bS[b][0]+=SA;bS[b][1]+=SB;bS[b][2]+=y;s1+=y;s2+=y*y;double*o=O[two?1:own];for(int i=0;i<NT;i++)bO[b][i]+=o[i];if(!two){bPl[b][0]+=poly(own,td);bPl[b][1]+=poly(own,(td+1)&3);}
      if(cov)for(int i=0;i<NT;i++)if(kap[i]!=0){mO[i]+=o[i];for(int j=0;j<=i;j++)C[i*MT+j]+=o[i]*o[j];}n[b]++;nt++;}while((double)(clock()-c1)/CLOCKS_PER_SEC<end);}
  double M=0,E=0;for(int b=0;b<nb;b++)M+=bS[b][2];M/=nt;for(int b=0;b<nb;b++){double z=bS[b][2]/n[b]-M;E+=z*z*n[b]*n[b];}E=sqrt(E)/nt*sqrt(nb/(nb-1.));double var=s2/nt-M*M;
  printf("%s coef=%s box=%d,%d,%d,%d td=%d s=%.6f lam=%.5f Y=%.6f err=%.6f n=%ld neff=%.0f sd=%.3f acc=%.3f cpu=%.1f therm=%.1f seed=%d\n",two?"GLUE":"SIDE",v[2],L[0],L[1],L[2],L[3],td,s,lam,M,E,nt,var/(E*E),sqrt(var),ntr?(double)nac/ntr:1.,(double)(clock()-c1)/CLOCKS_PER_SEC,(double)(c1-c0)/CLOCKS_PER_SEC,seed);
  printf("O");for(int i=0;i<NT;i++)if(kap[i]!=0){double m=0,e=0;for(int b=0;b<nb;b++)m+=bO[b][i];m/=nt;for(int b=0;b<nb;b++){double z=(bO[b][i]/n[b]-m)*n[b];e+=z*z;}printf(" %s=%.8f(%.8f)",nm[i],m/N,sqrt(e)/nt/N);}
  if(!two)for(int d=0;d<2;d++){double m=0,e=0;for(int b=0;b<nb;b++)m+=bPl[b][d];m/=nt;for(int b=0;b<nb;b++){double z=(bPl[b][d]/n[b]-m)*n[b];e+=z*z;}printf(" %s=%.6f(%.6f)",d?"L2sp":"L2t",m,sqrt(e)/nt);}printf("\n");
  if(cov){printf("COV");for(int i=0;i<NT;i++)if(kap[i]!=0)for(int j=0;j<=i;j++)if(kap[j]!=0)printf(" %.8g",(C[i*MT+j]/nt-mO[i]*mO[j]/nt/nt)/N);printf("\n");}
  return 0;}
