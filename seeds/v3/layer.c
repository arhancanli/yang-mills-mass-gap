/* Layer tables for SU(2) (or, with -DZ2, for Z_2) lattice gauge theory on a periodic LX x LY layer (both sides even).
   States: spin networks with doubled spins k on the links and a given doubled spin J_x of one outer leg at each site; at each site the
   coupling tree ((k0 k1)j,(k2 k3)j')J.  Legs are numbered so that the even faces of the chessboard sit on (k0,k1) and (k2,k3), the odd faces
   on (k2,k1) and (k0,k3).  V = product of w over the faces of the layer = (even faces)(odd faces); each half is a tensor product over sites.
   Matrix elements <c|V|a> = sum over d of <c|even|d><d|odd|a>: exact finite sums, only the face label is cut at NMAX.
   usage: layer V  LX LY J... EC EA NMAX b out     (tables <c|V|a>, E_c <= EC, E_a <= EA; the pieces listed below)
          layer F  LX LY J... J2... J3... ES EB ED out   (products <d|A B>: outer legs J of A, J2 of B, coupled to J3; E_A+E_B <= ES, E_B <= EB, E_d <= ED)
          layer S  LX LY J... EA                   (only the numbers of states by E)
   Pieces of V: 0,1: V(b) without / with a twist (one even face carries (-1)^n); 2,3: d/db; 4,5: d^2/db^2; 6,7: V(2b).
   All weights are normalised: w = sum (n+1) u_n(b) chi_n, u_n = I_{n+1}(b)/I_1(b). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
typedef unsigned __int128 U; typedef uint64_t u64; typedef long double LD;
#define MS 16
#define ML 32
static int LX,LY,NS,NL,NF,J[MS],leg[MS][4],ef[ML],of[ML],pe[MS][2],po[MS][2],end1[ML],end2[ML];
static LD fac[200];
/* all memory goes through xm/xr/xf: live bytes are counted and the program stops above LAYER_GB (default 1.4) */
static size_t live,peak,capb;
static void chk(void){if(!capb){const char*e=getenv("LAYER_GB");capb=(size_t)((e?atof(e):1.4)*1e9);}if(live>peak)peak=live;if(live>capb){fprintf(stderr,"memory cap reached: %.2f GB wanted\n",live/1e9);exit(4);}}
static void *xm(size_t n){live+=n;chk();size_t*p=malloc(n+16);if(!p){fprintf(stderr,"memory\n");exit(2);}p[0]=n;return p+2;}
static void xf(void*q){if(q){size_t*p=(size_t*)q-2;live-=p[0];free(p);}}
static void *xr(void*q,size_t n){if(!q)return xm(n);size_t*p=(size_t*)q-2;live+=n;chk();live-=p[0];p=realloc(p,n+16);if(!p){fprintf(stderr,"memory\n");exit(2);}p[0]=n;return p+2;}
static inline int tri(int a,int b,int c){return !((a+b+c)&1)&&c<=a+b&&c>=abs(a-b);}
#ifndef Z2
static LD del(int a,int b,int c){return fac[(a+b-c)/2]*fac[(a-b+c)/2]*fac[(-a+b+c)/2]/fac[(a+b+c)/2+1];}
static LD sixj(int a,int b,int c,int d,int e,int f){
  if(!tri(a,b,c)||!tri(a,e,f)||!tri(d,b,f)||!tri(d,e,c))return 0;
  LD p=sqrtl(del(a,b,c)*del(a,e,f)*del(d,b,f)*del(d,e,c)),s=0;
  int t1=(a+b+c)/2,t2=(a+e+f)/2,t3=(d+b+f)/2,t4=(d+e+c)/2,q1=(a+b+d+e)/2,q2=(b+c+e+f)/2,q3=(a+c+d+f)/2;
  int lo=t1;if(t2>lo)lo=t2;if(t3>lo)lo=t3;if(t4>lo)lo=t4;int hi=q1;if(q2<hi)hi=q2;if(q3<hi)hi=q3;
  for(int t=lo;t<=hi;t++){LD x=fac[t+1]/(fac[t-t1]*fac[t-t2]*fac[t-t3]*fac[t-t4]*fac[q1-t]*fac[q2-t]*fac[q3-t]);s+=(t&1)?-x:x;}
  return p*s;}
static LD ninej(int a,int b,int c,int d,int e,int f,int g,int h,int i){
  if(!tri(a,b,c)||!tri(d,e,f)||!tri(g,h,i)||!tri(a,d,g)||!tri(b,e,h)||!tri(c,f,i))return 0;
  int lo=abs(a-i),hi=a+i;if(abs(d-h)>lo)lo=abs(d-h);if(d+h<hi)hi=d+h;if(abs(b-f)>lo)lo=abs(b-f);if(b+f<hi)hi=b+f;LD s=0;
  for(int x=lo;x<=hi;x+=2){LD y=(x+1)*sixj(a,d,g,h,i,x)*sixj(b,e,h,d,x,f)*sixj(c,f,i,x,a,b);s+=(x&1)?-y:y;}
  return s;}
#define DIM(k) ((k)+1)
#else
#define DIM(k) 1
#endif
/* possible (j,j') at a site */
typedef struct{int n;unsigned char a[64],b[64];}TR;
static void trees(int k0,int k1,int k2,int k3,int Jx,TR*t){t->n=0;
#ifdef Z2
  if(((k0+k1+k2+k3+Jx)&1)==0){t->n=1;t->a[0]=(k0+k1)&1;t->b[0]=(k2+k3)&1;}
#else
  for(int j=abs(k0-k1);j<=k0+k1;j+=2)for(int i=abs(k2-k3);i<=k2+k3;i+=2)if(tri(j,i,Jx)){if(t->n>=64){fprintf(stderr,"trees\n");exit(3);}t->a[t->n]=j;t->b[t->n++]=i;}
#endif
}
/* trees of a middle state d that the even half can reach: it keeps (j,j') of the state c, so j,j' <= JC = largest coupling of any c */
static int JC=99;static void dtrees(int k0,int k1,int k2,int k3,int Jx,TR*t,int*full){TR f;trees(k0,k1,k2,k3,Jx,&f);t->n=0;for(int i=0;i<f.n;i++)if(f.a[i]<=JC&&f.b[i]<=JC){t->a[t->n]=f.a[i];t->b[t->n]=f.b[i];if(full)full[t->n]=i;t->n++;}}
#ifdef Z2
static inline double corner(int ka,int kb,int j,int n,int kc,int kd){return kc==((ka+n)&1)&&kd==((kb+n)&1);}
#else
static double *ctab;static inline double corner(int ka,int kb,int j,int n,int kc,int kd){  /* fusion of the pair (ka kb)j with (n n)0 into (kc kd)j */
  if(!tri(ka,n,kc)||!tri(kb,n,kd)||!tri(kc,kd,j)||!tri(ka,kb,j))return 0;
  if(ka>15||kb>15||n>11)return (double)(sqrtl((LD)(j+1)*(kc+1)*(kd+1))*ninej(ka,kb,j,n,n,0,kc,kd,j));
  size_t ix=((((size_t)ka*16+kb)*12+n)*12+(kc-ka+n)/2)*12+(kd-kb+n)/2;ix=ix*16+(j-abs(ka-kb))/2;
  if(isnan(ctab[ix]))ctab[ix]=(double)(sqrtl((LD)(j+1)*(kc+1)*(kd+1))*ninej(ka,kb,j,n,n,0,kc,kd,j));return ctab[ix];}
#endif
/* small hash: 64-bit key -> pointer */
typedef struct{u64*k;void**v;size_t cap,n;}H;
static inline u64 mixh(u64 x){x^=x>>31;x*=0x9e3779b97f4a7c15ULL;x^=x>>29;x*=0xbf58476d1ce4e5b9ULL;return x^x>>32;}
static void hinit(H*h,size_t c){h->cap=c;h->n=0;h->k=xm(8*c);h->v=xm(8*c);memset(h->k,0xff,8*c);}
static void**hget(H*h,u64 key){if(2*h->n>h->cap){H g;hinit(&g,2*h->cap);for(size_t i=0;i<h->cap;i++)if(h->k[i]!=~0ULL){void**p=hget(&g,h->k[i]);*p=h->v[i];}xf(h->k);xf(h->v);*h=g;}
  size_t i=mixh(key)&(h->cap-1);while(h->k[i]!=~0ULL&&h->k[i]!=key)i=(i+1)&(h->cap-1);if(h->k[i]==~0ULL){h->k[i]=key;h->v[i]=0;h->n++;}return&h->v[i];}
static H hR,hS,hF;
typedef struct{int n;double m[];}MAT;
static MAT*Rm(int k0,int k1,int k2,int k3,int Jx){                             /* <tree A|tree B> */
  void**p=hget(&hR,(u64)k0|(u64)k1<<8|(u64)k2<<16|(u64)k3<<24|(u64)Jx<<32);if(*p)return*p;
  TR a,b;trees(k0,k1,k2,k3,Jx,&a);trees(k2,k1,k0,k3,Jx,&b);if(a.n!=b.n){fprintf(stderr,"R\n");exit(3);}
  MAT*r=xm(sizeof(MAT)+8*(size_t)a.n*a.n);r->n=a.n;
  for(int x=0;x<a.n;x++)for(int y=0;y<b.n;y++){
#ifdef Z2
    r->m[x*a.n+y]=1;
#else
    int j=a.a[x],jj=a.b[x],i=b.a[y],ii=b.b[y];LD v=sqrtl((LD)(j+1)*(jj+1)*(i+1)*(ii+1))*ninej(k0,k1,j,k3,k2,jj,ii,i,Jx);
    if(((k2+k3-jj+k1+k2-i+i+ii-Jx)/2)&1)v=-v;
#ifdef PLANT
    if(k0==1&&k1==1&&k2==1&&k3==1&&Jx==0&&j==2&&i==2)v=-v;   /* planted error for the tests: wrong sign of the 6j symbol {1/2 1/2 1; 1/2 1/2 1} */
#endif
    r->m[x*a.n+y]=(double)v;
#endif
  }*p=r;return r;}
static MAT*Sm(const int*k,const int*q,int n21,int n03,int Jx){                 /* odd faces at a site: [out][in] in trees A, row length = number of trees of k */
  u64 key=0;for(int i=0;i<4;i++)key=key<<10|(u64)k[i]<<5|(u64)q[i];key=(key<<4|(u64)n21)<<4|(u64)n03;key=key<<3|(u64)Jx;void**p=hget(&hS,key);if(*p)return*p;
  TR ka,kb,qa,qb;int fu[64],qn;trees(k[0],k[1],k[2],k[3],Jx,&ka);trees(k[2],k[1],k[0],k[3],Jx,&kb);dtrees(q[0],q[1],q[2],q[3],Jx,&qa,fu);trees(q[2],q[1],q[0],q[3],Jx,&qb);qn=qb.n;
  MAT*s=xm(sizeof(MAT)+8*(size_t)(ka.n*qa.n+1));s->n=ka.n;memset(s->m,0,8*(size_t)(ka.n*qa.n+1));
  if(ka.n&&qa.n){MAT*r=Rm(k[0],k[1],k[2],k[3],Jx),*t=Rm(q[0],q[1],q[2],q[3],Jx);
  for(int y=0;y<kb.n;y++)for(int z=0;z<qb.n;z++)
#ifndef Z2
   if(kb.a[y]==qb.a[z]&&kb.b[y]==qb.b[z])
#endif
   {double c=corner(k[2],k[1],kb.a[y],n21,q[2],q[1])*corner(k[0],k[3],kb.b[y],n03,q[0],q[3]);if(c!=0)
     for(int o=0;o<qa.n;o++)for(int i=0;i<ka.n;i++)s->m[o*ka.n+i]+=t->m[fu[o]*qn+z]*c*r->m[i*ka.n+y];}}
  p=hget(&hS,key);*p=s;return s;}
static MAT*Fm(const int*a,const int*b,const int*d,int J1,int J2,int J3){         /* product of trees A (outer leg J1) times B (J2), outer legs coupled to J3: [A][B][d] */
  u64 key=0;for(int i=0;i<4;i++)key=key<<12|(u64)a[i]<<8|(u64)b[i]<<4|(u64)d[i];key=((key<<3|(u64)J1)<<3|(u64)J2)<<3|(u64)J3;void**p=hget(&hF,key);if(*p)return*p;
  TR A,B,D;trees(a[0],a[1],a[2],a[3],J1,&A);trees(b[0],b[1],b[2],b[3],J2,&B);trees(d[0],d[1],d[2],d[3],J3,&D);
  MAT*s=xm(sizeof(MAT)+8*(size_t)(A.n*B.n*D.n+1));s->n=D.n;
  for(int x=0;x<A.n;x++)for(int y=0;y<B.n;y++)for(int z=0;z<D.n;z++){
#ifdef Z2
    s->m[(x*B.n+y)*D.n+z]=1;
#else
    int j1=A.a[x],i1=A.b[x],j2=B.a[y],i2=B.b[y],j=D.a[z],i=D.b[z];LD v=0;
    if(tri(j1,j2,j)&&tri(i1,i2,i)){v=sqrtl((LD)(j1+1)*(j2+1)*(d[0]+1)*(d[1]+1))*ninej(a[0],a[1],j1,b[0],b[1],j2,d[0],d[1],j);
      v*=sqrtl((LD)(i1+1)*(i2+1)*(d[2]+1)*(d[3]+1))*ninej(a[2],a[3],i1,b[2],b[3],i2,d[2],d[3],i);v*=sqrtl((LD)(J1+1)*(J2+1)*(j+1)*(i+1))*ninej(j1,i1,J1,j2,i2,J2,j,i,J3)*sqrtl((LD)(J3+1)/((LD)(J1+1)*(J2+1)));}
    s->m[(x*B.n+y)*D.n+z]=(double)v;
#endif
  }p=hget(&hF,key);*p=s;return s;}
static void geometry(void){NS=LX*LY;NL=2*NS;NF=NS/2;int fid[MS],ne=0,no=0;
  for(int s=0;s<NS;s++){int x=s%LX,y=s/LX;fid[s]=(x+y)&1?no++:ne++;}
#define ST(x,y) (((x)+LX)%LX+LX*(((y)+LY)%LY))
  for(int s=0;s<NS;s++){int x=s%LX,y=s/LX,f=ST(x,y),l[4]={f,NS+ST(x+1,y),ST(x,y+1),NS+f};for(int i=0;i<4;i++){if((x+y)&1)of[l[i]]=fid[f];else ef[l[i]]=fid[f];}}
  for(int s=0;s<NS;s++){int x=s%LX,y=s/LX,od=(x+y)&1,px=ST(x,y),mx=ST(x-1,y),py=NS+ST(x,y),my=NS+ST(x,y-1);leg[s][0]=od?mx:px;leg[s][1]=py;leg[s][2]=od?px:mx;leg[s][3]=my;}
  for(int s=0;s<NS;s++){int*g=leg[s];if(ef[g[0]]!=ef[g[1]]||ef[g[2]]!=ef[g[3]]||of[g[2]]!=of[g[1]]||of[g[0]]!=of[g[3]]){fprintf(stderr,"geometry\n");exit(3);}
    pe[s][0]=ef[g[0]];pe[s][1]=ef[g[2]];po[s][0]=of[g[2]];po[s][1]=of[g[0]];}
  for(int l=0;l<NL;l++){end1[l]=end2[l]=-1;for(int s=0;s<NS;s++)for(int i=0;i<4;i++)if(leg[s][i]==l){if(end1[l]<0)end1[l]=s;else end2[l]=s;}}}
/* label sets with total E <= Emax that allow invariants at all sites */
typedef struct{unsigned char k[ML];int E,first,num;}BL;
static BL*bl;static int nbl,cbl;static int KMAX;
static int okset(const unsigned char*k,const int*Jv){for(int s=0;s<NS;s++){TR t;trees(k[leg[s][0]],k[leg[s][1]],k[leg[s][2]],k[leg[s][3]],Jv[s],&t);if(!t.n)return 0;}return 1;}
static void rec(int l,int E,int Emax,unsigned char*k,const int*Jv){
  if(l==NL){if(!okset(k,Jv))return;if(nbl==cbl){cbl=cbl?2*cbl:1024;bl=xr(bl,cbl*sizeof(BL));}memcpy(bl[nbl].k,k,ML);bl[nbl++].E=E;return;}
  for(int v=0;v<=Emax-E&&v<=KMAX;v++){k[l]=v;int bad=0;for(int e=0;e<2&&!bad;e++){int s=e?end2[l]:end1[l],last=1,sum=Jv[s];for(int i=0;i<4;i++){if(leg[s][i]>l)last=0;else sum+=k[leg[s][i]];}if(last&&(sum&1))bad=1;}
    if(!bad)rec(l+1,E+v,Emax,k,Jv);}k[l]=0;}
static int cmpb(const void*a,const void*b){const BL*x=a,*y=b;if(x->E!=y->E)return x->E-y->E;return memcmp(y->k,x->k,ML);}
static int blocks(int Emax,const int*Jv,BL**out,int*nst){bl=0;nbl=cbl=0;unsigned char k[ML]={0};rec(0,0,Emax,k,Jv);qsort(bl,nbl,sizeof(BL),cmpb);int n=0;
  for(int i=0;i<nbl;i++){bl[i].first=n;int m=1;for(int s=0;s<NS;s++){TR t;const unsigned char*q=bl[i].k;trees(q[leg[s][0]],q[leg[s][1]],q[leg[s][2]],q[leg[s][3]],Jv[s],&t);m*=t.n;}bl[i].num=m;n+=m;}
  *out=bl;*nst=n;return nbl;}
static void sitetrees(const unsigned char*q,const int*Jv,TR*t){for(int s=0;s<NS;s++)trees(q[leg[s][0]],q[leg[s][1]],q[leg[s][2]],q[leg[s][3]],Jv[s],&t[s]);}
/* weights */
static int NM;static double wt[4][16];           /* 0,1,2: value, first, second derivative at b; 3: value at 2b; all times (n+1) */
static LD bes(int n,LD x){LD t=1;for(int k=1;k<=n;k++)t*=x/2/k;LD s=0;for(int k=0;k<60;k++){s+=t;t*=x*x/4/((k+1.0L)*(k+1+n));}return s;}
static void weights(LD b){
#ifdef Z2
  /* u = tanh(b): the test group; derivative with respect to b */
  for(int n=0;n<=NM;n++){LD u=tanhl(b),v=tanhl(2*b);wt[0][n]=n?u:1;wt[1][n]=n?1-u*u:0;wt[2][n]=n?-2*u*(1-u*u):0;wt[3][n]=n?v:1;}
#else
  LD I1=bes(1,b),L=1/b+bes(2,b)/I1,M1=1+3/(b*b)-L/b;      /* I_1'/I_1 ; I_1''/I_1 = 1+1/b^2 - L/b */
  M1=1+1/(b*b)-L/b;
  for(int n=0;n<=NM;n++){int v=n+1;LD I=bes(v,b),D=v/b*I+bes(v+1,b),D2=(1+(LD)v*v/(b*b))*I-D/b;LD f=I/I1,f1=D/I1-f*L,f2=D2/I1-2*D/I1*L-f*M1+2*f*L*L;
    wt[0][n]=(double)(v*f);wt[1][n]=(double)(v*f1);wt[2][n]=(double)(v*f2);wt[3][n]=(double)(v*bes(v,2*b)/bes(1,2*b));}
#endif
}
/* states d: key = labels (5 bits) and trees; stored through a hash of 128-bit keys */
typedef struct{U*k;int*v;size_t cap,n;}HU;
static void uinit(HU*h,size_t c){h->cap=c;h->n=0;h->k=xm(16*c);h->v=xm(4*c);memset(h->v,0xff,4*c);}
static inline size_t uh(U k,size_t cap){return mixh((u64)k^mixh((u64)(k>>64)+0x1234567ULL))&(cap-1);}
static int*uget(HU*h,U key,int add){if(add&&2*h->n>h->cap){HU g;uinit(&g,2*h->cap);for(size_t i=0;i<h->cap;i++)if(h->v[i]>=0){*uget(&g,h->k[i],1)=h->v[i];g.n++;}g.n=h->n;xf(h->k);xf(h->v);*h=g;}
  size_t i=uh(key,h->cap);while(h->v[i]!=-1&&h->k[i]!=key)i=(i+1)&(h->cap-1);if(h->v[i]==-1){if(!add)return 0;h->k[i]=key;}return&h->v[i];}
static U labkey(const int*d){U k=0;for(int l=0;l<NL;l++)k=k<<4|(unsigned)d[l];return k;}
static HU hl;                                   /* label sets of d; states: id = first[label id] + mixed index of the trees */
typedef struct{int first,num;int dim[MS];}DL;static DL*dl;static int ndl,cdl;static long nd;
static int dlabel(const int*d,int add){U k=labkey(d);int*p=uget(&hl,k,add);if(!p)return-1;if(*p>=0)return*p;
  if(ndl==cdl){cdl=cdl?2*cdl:4096;dl=xr(dl,cdl*sizeof(DL));}DL*x=&dl[ndl];x->first=nd;x->num=1;for(int s=0;s<NS;s++){TR t;dtrees(d[leg[s][0]],d[leg[s][1]],d[leg[s][2]],d[leg[s][3]],J[s],&t,0);x->dim[s]=t.n;x->num*=t.n;}
  nd+=x->num;*p=ndl;hl.n++;return ndl++;}
typedef struct{int d,c;double w[6];}EN;static EN*en;static long nen,cen;       /* even half: d, c, then value/first/second x (even,odd number on the twisted face); 2b kept in a second array */
static double*en2;
static int EC,EA;
static int fl_e[8][4],fl_o[8][4];
static int cost(const int*d,int(*fl)[4],int f){int m=1000;for(int n=0;n<=NM;n++){int c=0;for(int i=0;i<4;i++)c+=abs(d[fl[f][i]]-n);if(c<m)m=c;}return m;}
typedef struct{int d;double w[4][2];}LOC;static LOC*loc;static int nloc,cloc;
static void addloc(int d,int par,const double*w,double v){
  if(nloc==cloc){cloc=cloc?2*cloc:1024;loc=xr(loc,cloc*sizeof(LOC));}memset(&loc[nloc],0,sizeof(LOC));loc[nloc].d=d;for(int q=0;q<4;q++)loc[nloc].w[q][par]=w[q]*v;nloc++;}
static void fw(const int*n,double*w){double a=1,a1=0,a2=0,c=1;for(int f=0;f<NF;f++){double x=wt[0][n[f]],y=wt[1][n[f]],z=wt[2][n[f]];a2=a2*x+2*a1*y+a*z;a1=a1*x+a*y;a*=x;c*=wt[3][n[f]];}w[0]=a;w[1]=a1;w[2]=a2;w[3]=c;}
/* even half applied to all states c of one label set */
static void evenblock(const BL*B){int k[ML];for(int l=0;l<NL;l++)k[l]=B->k[l];TR t[MS];sitetrees(B->k,J,t);int tw=ef[0];int NC=B->num;
  static LOC**L;static int*nL,*cL;static int alloc;if(NC>alloc){L=xr(L,NC*sizeof(*L));nL=xr(nL,NC*4);cL=xr(cL,NC*4);for(int i=alloc;i<NC;i++){L[i]=0;cL[i]=0;}alloc=NC;}for(int i=0;i<NC;i++)nL[i]=0;
  int n[8]={0};for(;;){double w[4];fw(n,w);int d[ML],l=0;for(int i=0;i<NL;i++)d[i]=-1;
    /* odometer over the link options */
    int lo[ML],hi[ML];for(int i=0;i<NL;i++){int m=n[ef[i]];
#ifdef Z2
      lo[i]=hi[i]=(k[i]+m)&1;
#else
      lo[i]=abs(k[i]-m);hi[i]=k[i]+m;
#endif
      d[i]=lo[i];}
    for(;;){int c=0;for(int f=0;f<NF&&c<=EA;f++)c+=cost(d,fl_o,f);int mx=0;for(int i=0;i<NL;i++)if(d[i]>mx)mx=d[i];if(mx>15){fprintf(stderr,"label > 15\n");exit(3);}
      if(c<=EA){int good=1;TR q[MS];for(int s=0;s<NS&&good;s++){dtrees(d[leg[s][0]],d[leg[s][1]],d[leg[s][2]],d[leg[s][3]],J[s],&q[s],0);if(!q[s].n)good=0;}
        if(good){double nr=1;for(int i=0;i<NL;i++)nr*=(double)DIM(k[i])*DIM(n[ef[i]])/DIM(d[i]);nr=sqrt(nr);int id=-1;
          for(int x=0;x<NC;x++){int r=x,ix=0;double v=nr;int idx[MS];for(int s=NS-1;s>=0;s--){idx[s]=r%t[s].n;r/=t[s].n;}
            for(int s=0;s<NS&&v!=0;s++){int j=t[s].a[idx[s]],i=t[s].b[idx[s]],z=-1;int*g=leg[s];
#ifdef Z2
              z=0;
#else
              for(int y=0;y<q[s].n;y++)if(q[s].a[y]==j&&q[s].b[y]==i)z=y;
#endif
              if(z<0){v=0;break;}v*=corner(k[g[0]],k[g[1]],j,n[pe[s][0]],d[g[0]],d[g[1]])*corner(k[g[2]],k[g[3]],i,n[pe[s][1]],d[g[2]],d[g[3]]);ix=ix*q[s].n+z;}
            if(v==0)continue;if(id<0)id=dlabel(d,1);loc=L[x];nloc=nL[x];cloc=cL[x];addloc(dl[id].first+ix,n[tw]&1,w,v);L[x]=loc;nL[x]=nloc;cL[x]=cloc;}}}
      for(l=0;l<NL;l++){if(d[l]+2<=hi[l]){d[l]+=2;break;}d[l]=lo[l];}if(l==NL)break;}
    int f=0;for(;f<NF;f++){if(++n[f]<=NM)break;n[f]=0;}if(f==NF)break;}
  for(int x=0;x<NC;x++){if(nen+nL[x]>cen){cen=(nen+nL[x])+(nen>>2)+4096;en=xr(en,cen*sizeof(EN));en2=xr(en2,cen*16);}
    for(int i=0;i<nL[x];i++){EN*e=&en[nen];e->d=L[x][i].d;e->c=B->first+x;for(int q=0;q<3;q++)for(int p=0;p<2;p++)e->w[2*q+p]=L[x][i].w[q][p];en2[2*nen]=L[x][i].w[3][0];en2[2*nen+1]=L[x][i].w[3][1];nen++;}}}
static long*cs;static int*cc;static double*cw;     /* even half sorted by d */
static double*out;static int nc,na;
/* odd half applied to one label set a, contracted with the even half */
static void oddblock(const BL*B){int k[ML];for(int l=0;l<NL;l++)k[l]=B->k[l];int NA=B->num;
  static int*mark;static double*acc;static int*list;static long cap;static long amark;if(!mark||amark<ndl){mark=xr(mark,4*(size_t)(ndl+1));amark=ndl;memset(mark,0xff,4*(size_t)(ndl+1));}
  int nlist=0;long used=0;static int*labs;static int clabs;int nlabs=0;(void)list;int n[8]={0};
  for(;;){double w[4];fw(n,w);int d[ML],lo[ML],hi[ML],l;for(int i=0;i<NL;i++){int m=n[of[i]];
#ifdef Z2
      lo[i]=hi[i]=(k[i]+m)&1;
#else
      lo[i]=abs(k[i]-m);hi[i]=k[i]+m;
#endif
      d[i]=lo[i];}
    for(;;){int c=0;for(int f=0;f<NF&&c<=EC;f++)c+=cost(d,fl_e,f);int id=-1;if(c<=EC){int mx=0;for(int i=0;i<NL;i++)if(d[i]>mx)mx=d[i];if(mx<=15)id=dlabel(d,0);}
      if(id>=0){DL*D=&dl[id];MAT*S[MS];double nr=1;for(int i=0;i<NL;i++)nr*=(double)DIM(k[i])*DIM(n[of[i]])/DIM(d[i]);nr=sqrt(nr);
        for(int s=0;s<NS;s++){int a[4],q[4];for(int i=0;i<4;i++){a[i]=k[leg[s][i]];q[i]=d[leg[s][i]];}S[s]=Sm(a,q,n[po[s][0]],n[po[s][1]],J[s]);}
        if(mark[id]<0){if((used+(long)D->num*NA)*4>cap){cap=2*(used+(long)D->num*NA)*4+65536;acc=xr(acc,8*cap);}memset(acc+4*used,0,32*(size_t)D->num*NA);
          if(nlabs==clabs){clabs=clabs?2*clabs:4096;labs=xr(labs,4*(size_t)clabs);}labs[nlabs++]=id;mark[id]=(int)(used/NA);used+=(long)D->num*NA;}
        double*A=acc+4*(size_t)mark[id]*NA;
        /* tensor product over sites, built up site by site */
        static double*T1,*T2;static size_t ct;size_t ro=1,ri=1;size_t need=(size_t)D->num*NA+16;if(need>ct){ct=2*need;T1=xr(T1,8*ct);T2=xr(T2,8*ct);}T1[0]=nr;
        for(int s=0;s<NS;s++){int o=D->dim[s],i=S[s]->n;for(size_t x=0;x<ro;x++)for(int y=0;y<o;y++)for(size_t z=0;z<ri;z++){double v=T1[x*ri+z];for(int u=0;u<i;u++)T2[(x*o+y)*(ri*i)+z*i+u]=v*S[s]->m[y*i+u];}ro*=o;ri*=i;double*t=T1;T1=T2;T2=t;}
        for(size_t x=0;x<ro*ri;x++){double v=T1[x];if(v!=0){A[4*x]+=w[0]*v;A[4*x+1]+=w[1]*v;A[4*x+2]+=w[2]*v;A[4*x+3]+=w[3]*v;}}}
      for(l=0;l<NL;l++){if(d[l]+2<=hi[l]){d[l]+=2;break;}d[l]=lo[l];}if(l==NL)break;}
    int f=0;for(;f<NF;f++){if(++n[f]<=NM)break;n[f]=0;}if(f==NF)break;}
  size_t N=(size_t)nc*na;
  for(int q=0;q<nlabs;q++){DL*D=&dl[labs[q]];double*A=acc+4*(size_t)mark[labs[q]]*NA;mark[labs[q]]=-1;
    for(int x=0;x<D->num;x++)for(long e=cs[D->first+x];e<cs[D->first+x+1];e++){double*W=cw+8*e;double*O=out+(size_t)cc[e]*na+B->first;
      double p[4],m[4];for(int i=0;i<4;i++){p[i]=W[2*i]+W[2*i+1];m[i]=W[2*i]-W[2*i+1];}
      for(int y=0;y<NA;y++){double*a=A+4*((size_t)x*NA+y);O[y]+=p[0]*a[0];O[N+y]+=m[0]*a[0];O[2*N+y]+=p[1]*a[0]+p[0]*a[1];O[3*N+y]+=m[1]*a[0]+m[0]*a[1];
        O[4*N+y]+=p[2]*a[0]+2*p[1]*a[1]+p[0]*a[2];O[5*N+y]+=m[2]*a[0]+2*m[1]*a[1]+m[0]*a[2];O[6*N+y]+=p[3]*a[3];O[7*N+y]+=m[3]*a[3];}}}
  (void)nlist;}
static void putstates(FILE*f,const BL*B,int nb,int nst){int h[4]={nst,NL,NS,0};fwrite(h,4,4,f);for(int i=0;i<nb;i++)for(int x=0;x<B[i].num;x++)fwrite(B[i].k,1,NL,f);}
int main(int ac,char**av){if(ac<5)return 1;clock_t t0=clock();fac[0]=1;for(int i=1;i<200;i++)fac[i]=fac[i-1]*i;char mode=av[1][0];LX=atoi(av[2]);LY=atoi(av[3]);geometry();
#ifdef Z2
  KMAX=1;
#else
  KMAX=99;ctab=xm(8*(size_t)16*16*12*12*12*16);for(size_t i=0;i<(size_t)16*16*12*12*12*16;i++)ctab[i]=NAN;
#endif
  hinit(&hR,1<<14);hinit(&hS,1<<18);hinit(&hF,1<<16);
  for(int f=0;f<NF;f++){int a=0,b=0;for(int l=0;l<NL;l++){if(ef[l]==f)fl_e[f][a++]=l;if(of[l]==f)fl_o[f][b++]=l;}}
  int p=4;for(int s=0;s<NS;s++)J[s]=atoi(av[p++]);
  if(mode=='S'){int E=atoi(av[p]);BL*B;int n,nb=blocks(E,J,&B,&n);for(int e=0;e<=E;e++){long m=0,q=0;for(int i=0;i<nb;i++)if(B[i].E==e){m+=B[i].num;q++;}if(q)printf("%d:%ld(%ld) ",e,m,q);}printf("\n");return 0;}
  if(mode=='V'){EC=atoi(av[p]);EA=atoi(av[p+1]);NM=atoi(av[p+2]);LD b=strtold(av[p+3],0);
#ifdef Z2
    NM=1;
#endif
    weights(b);BL*Bc,*Ba;int nbc=blocks(EC,J,&Bc,&nc),nba=blocks(EA,J,&Ba,&na);uinit(&hl,1<<16);
    JC=0;for(int i=0;i<nbc;i++){TR t[MS];sitetrees(Bc[i].k,J,t);for(int s=0;s<NS;s++)for(int x=0;x<t[s].n;x++){if(t[s].a[x]>JC)JC=t[s].a[x];if(t[s].b[x]>JC)JC=t[s].b[x];}}
   
    int pk=0,pn=1;{const char*e=getenv("LAYER_PART");if(e&&sscanf(e,"%d/%d",&pk,&pn)!=2)return 1;}      /* LAYER_PART=k/n: only the rows c of every n-th label set; the sum of the n files is the whole table */
    for(int i=0;i<nbc;i++)if(i%pn==pk)evenblock(&Bc[i]);
    cs=xm(8*(size_t)(nd+2));memset(cs,0,8*(size_t)(nd+2));for(long e=0;e<nen;e++)cs[en[e].d+1]++;for(long i=0;i<nd;i++)cs[i+1]+=cs[i];cc=xm(4*(size_t)nen);cw=xm(64*(size_t)nen);long*ps=xm(8*(size_t)(nd+1));memcpy(ps,cs,8*(size_t)(nd+1));
    for(long e=0;e<nen;e++){long q=ps[en[e].d]++;cc[q]=en[e].c;memcpy(cw+8*q,en[e].w,48);cw[8*q+6]=en2[2*e];cw[8*q+7]=en2[2*e+1];}xf(en);xf(en2);xf(ps);
    double t1=(double)(clock()-t0)/CLOCKS_PER_SEC;out=xm((size_t)64*nc*na);memset(out,0,(size_t)64*nc*na);for(int i=0;i<nba;i++)oddblock(&Ba[i]);
    FILE*f=fopen(av[p+4],"wb");putstates(f,Bc,nbc,nc);putstates(f,Ba,nba,na);fwrite(out,8,(size_t)8*nc*na,f);fclose(f);
    printf("V %dx%d J",LX,LY);for(int s=0;s<NS;s++)printf(" %d",J[s]);printf(" EC %d EA %d NM %d b %s: c %d a %d middle %ld entries %ld  %.2f s (even %.2f) %.2f GB\n",EC,EA,NM,av[p+3],nc,na,nd,nen,(double)(clock()-t0)/CLOCKS_PER_SEC,t1,peak/1e9);return 0;}
  if(mode=='F'){int J2[MS],J3[MS];for(int x=0;x<NS;x++)J2[x]=atoi(av[p++]);for(int x=0;x<NS;x++)J3[x]=atoi(av[p++]);int ES=atoi(av[p]),EB=atoi(av[p+1]),ED=atoi(av[p+2]);BL*A,*B,*Dd;int nA,nB,nD,na1=blocks(ES,J,&A,&nA),nb1=blocks(EB<ES?EB:ES,J2,&B,&nB),nd1=blocks(ED,J3,&Dd,&nD);HU h;uinit(&h,1<<14);
    for(int i=0;i<nd1;i++){int d[ML];for(int l=0;l<NL;l++)d[l]=Dd[i].k[l];*uget(&h,labkey(d),1)=i;h.n++;}
    FILE*f=fopen(av[p+3],"wb");putstates(f,A,na1,nA);putstates(f,B,nb1,nB);putstates(f,Dd,nd1,nD);long cnt=0;long pos=ftell(f);fwrite(&cnt,8,1,f);
    for(int ia=0;ia<na1;ia++)for(int ib=0;ib<nb1;ib++){if(A[ia].E+B[ib].E>ES)break;TR ta[MS],tb[MS];sitetrees(A[ia].k,J,ta);sitetrees(B[ib].k,J2,tb);int lo[ML],hi[ML],d[ML],l;
      for(l=0;l<NL;l++){int x=A[ia].k[l],y=B[ib].k[l];
#ifdef Z2
        lo[l]=hi[l]=(x+y)&1;
#else
        lo[l]=abs(x-y);hi[l]=x+y;
#endif
        d[l]=lo[l];}
      for(;;){int*q=uget(&h,labkey(d),0);if(q){BL*D=&Dd[*q];TR td[MS];sitetrees(D->k,J3,td);MAT*M[MS];double nr=1;for(l=0;l<NL;l++)nr*=(double)DIM(A[ia].k[l])*DIM(B[ib].k[l])/DIM(d[l]);nr=sqrt(nr);
          for(int s=0;s<NS;s++){int a[4],b[4],c[4];for(int i=0;i<4;i++){int g=leg[s][i];a[i]=A[ia].k[g];b[i]=B[ib].k[g];c[i]=d[g];}M[s]=Fm(a,b,c,J[s],J2[s],J3[s]);}
          for(int x=0;x<A[ia].num;x++)for(int y=0;y<B[ib].num;y++)for(int z=0;z<D->num;z++){int rx=x,ry=y,rz=z;double v=nr;for(int s=NS-1;s>=0&&v!=0;s--){int a=rx%ta[s].n,b=ry%tb[s].n,c=rz%td[s].n;rx/=ta[s].n;ry/=tb[s].n;rz/=td[s].n;v*=M[s]->m[(a*tb[s].n+b)*td[s].n+c];}
            if(fabs(v)>1e-15){int o[4]={A[ia].first+x,B[ib].first+y,D->first+z,0};fwrite(o,4,4,f);fwrite(&v,8,1,f);cnt++;}}}
        for(l=0;l<NL;l++){if(d[l]+2<=hi[l]){d[l]+=2;break;}d[l]=lo[l];}if(l==NL)break;}}
    fseek(f,pos,SEEK_SET);fwrite(&cnt,8,1,f);fclose(f);printf("F J");for(int s=0;s<NS;s++)printf(" %d",J[s]);printf(" ES %d EB %d ED %d: A %d B %d D %d entries %ld  %.2f s\n",ES,EB,ED,nA,nB,nD,cnt,(double)(clock()-t0)/CLOCKS_PER_SEC);return 0;}
  return 1;}
