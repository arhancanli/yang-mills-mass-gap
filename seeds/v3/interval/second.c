/* Second program for the layer tables of SU(2), written from the text of ../SEEDS3.md and INTERVAL.md, section 3; nothing is taken from layer.c.
   Other algorithm: no 6j or 9j symbol and no chessboard.  (1) Clebsch-Gordan numbers by lowering operators; recoupling numbers as explicit sums over magnetic numbers.
   (2) The weight V of a layer is expanded once in closed spin networks, X_d = int V d, all faces together.  (3) Every table is a fusion: int V c* a = sum_d (c a -> d) X_d.
   Basis: legs of a site in the order E, N, W, S, tree ((E N)j (W S)j')J at EVERY site (layer.c uses another tree at the odd sites). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef uint64_t u64;
#define L16 16
static int LX,LY,NS,NL,lg[8][4],pl=0;
static void die(const char*m){fprintf(stderr,"second: %s\n",m);exit(3);}
static int ok3(int a,int b,int c){return !((a+b+c)&1)&&c<=a+b&&a<=b+c&&b<=a+c;}
/* ---- hash u64 -> index of a double array */
typedef struct{u64*k;double**v;size_t cap,n;}HT;
static u64 mx(u64 x){x+=0x9e3779b97f4a7c15ULL;x=(x^x>>30)*0xbf58476d1ce4e5b9ULL;x=(x^x>>27)*0x94d049bb133111ebULL;return x^x>>31;}
static double**slot(HT*h,u64 key){if(!h->cap||3*h->n>2*h->cap){HT g={0};g.cap=h->cap?2*h->cap:4096;g.k=malloc(8*g.cap);g.v=calloc(g.cap,8);memset(g.k,0xff,8*g.cap);
    for(size_t i=0;i<h->cap;i++)if(~h->k[i]){size_t j=mx(h->k[i])&(g.cap-1);while(~g.k[j])j=(j+1)&(g.cap-1);g.k[j]=h->k[i];g.v[j]=h->v[i];}g.n=h->n;free(h->k);free(h->v);*h=g;}
  size_t j=mx(key)&(h->cap-1);while(~h->k[j]&&h->k[j]!=key)j=(j+1)&(h->cap-1);if(!~h->k[j]){h->k[j]=key;h->n++;}return &h->v[j];}
/* ---- Clebsch-Gordan: |c M> = sum C[ia][ib] |a ma>|b mb>, ma = a - 2 ia, mb = b - 2 ib; highest vector from J+ = 0 with C[0][.] > 0, then J- */
static double*cgt[48][48][48];
static double low(int j,int m){return sqrt((double)(j+m)*(j-m+2))/2;}           /* <m-2|J-|m>, doubled spins */
static double*cg(int a,int b,int c){if(a>47||b>47||c>47)die("spin");if(cgt[a][b][c])return cgt[a][b][c];double*C=calloc((size_t)(a+1)*(b+1),8),*v=calloc(a+1,8),*w=calloc(a+1,8);
  /* M = c: components ia with mb = c - ma */
  double s=0;int first=-1;for(int ia=0;ia<=a;ia++){int mb=c-(a-2*ia);if(mb>b||mb<-b)continue;if(first<0){v[ia]=1;first=ia;}else v[ia]=-v[ia-1]*low(b,mb)/low(a,a-2*(ia-1));s+=v[ia]*v[ia];}
  s=1/sqrt(s);for(int ia=0;ia<=a;ia++)v[ia]*=s;
  for(int M=c;;M-=2){for(int ia=0;ia<=a;ia++){int mb=M-(a-2*ia);if(mb<=b&&mb>=-b)C[ia*(b+1)+(b-mb)/2]=v[ia];}if(M==-c)break;double n=1/low(c,M);
    for(int ia=0;ia<=a;ia++){int ma=a-2*ia,mb=M-2-ma;w[ia]=0;if(mb>b||mb<-b)continue;if(ia>0&&M-(ma+2)<=b&&M-(ma+2)>=-b)w[ia]+=low(a,ma+2)*v[ia-1];if(mb+2<=b)w[ia]+=low(b,mb+2)*v[ia];w[ia]*=n;}
    memcpy(v,w,8*(a+1));}
  free(v);free(w);return cgt[a][b][c]=C;}
/* <((a b)c (d e)f)J | ((a d)g (b e)h)J>, sum over magnetic numbers at M = J */
static HT hu;static long nu9;
static double U9(int a,int b,int c,int d,int e,int f,int g,int h,int J){
  if(!ok3(a,b,c)||!ok3(d,e,f)||!ok3(c,f,J)||!ok3(a,d,g)||!ok3(b,e,h)||!ok3(g,h,J))return 0;if((a|b|d|e)>31||(c|f|g|h)>63||J>15)die("U9");
  u64 k=(((((((((u64)a<<5|b)<<5|d)<<5|e)<<6|c)<<6|f)<<6|g)<<6|h)<<4|J);double**p=slot(&hu,k);if(*p)return**p;double*A=cg(a,b,c),*B=cg(d,e,f),*C=cg(c,f,J),*D=cg(a,d,g),*E=cg(b,e,h),*F=cg(g,h,J),s=0;
  for(int i=0;i<=a;i++)for(int j=0;j<=b;j++){int ma=a-2*i,mb=b-2*j,mc=ma+mb;if(abs(mc)>c)continue;double x=A[i*(b+1)+j]*C[(c-mc)/2*(f+1)+(abs(J-mc)<=f?(f-(J-mc))/2:0)];if(abs(J-mc)>f||x==0)continue;
    for(int q=0;q<=d;q++){int md=d-2*q,me=J-mc-md;if(abs(me)>e||abs(ma+md)>g||abs(mb+me)>h)continue;int r=(e-me)/2;s+=x*B[q*(e+1)+r]*D[i*(d+1)+q]*E[j*(e+1)+r]*F[(g-ma-md)/2*(h+1)+(h-mb-me)/2];}}
  if(pl==1&&a==1&&b==1&&d==1&&e==1&&c==2&&f==2&&g==2&&h==2&&J==0)s=-s;              /* planted error: sign of the recoupling number that is 3 {1/2 1/2 1; 1/2 1/2 1} */
  nu9++;p=slot(&hu,k);*p=malloc(8);**p=s;return s;}
/* ---- trees of a site and label sets */
typedef struct{int n,a[24],b[24];}TR;
static void trees(int k0,int k1,int k2,int k3,int J,TR*t){t->n=0;for(int j=abs(k0-k1);j<=k0+k1;j+=2)for(int i=abs(k2-k3);i<=k2+k3;i+=2)if(ok3(j,i,J)){if(t->n>=24)die("trees");t->a[t->n]=j;t->b[t->n++]=i;}}
typedef struct{int n,nst;int J[8];unsigned char*k;int*E,*first;unsigned char*nt;long*tab;size_t cap;}SET;       /* n label sets, nst states */
void setup(int lx,int ly,int plant){LX=lx;LY=ly;NS=lx*ly;NL=2*NS;pl=plant;if(NS>8)die("size");for(int y=0;y<ly;y++)for(int x=0;x<lx;x++){int s=x+lx*y;lg[s][0]=s;lg[s][1]=NS+s;lg[s][2]=(x+lx-1)%lx+lx*y;lg[s][3]=NS+x+lx*((y+ly-1)%ly);}}
static int cap_;static void rec(SET*S,unsigned char*k,int l,int E,int EM){
  if(l==NL){for(int s=0;s<NS;s++){TR t;trees(k[lg[s][0]],k[lg[s][1]],k[lg[s][2]],k[lg[s][3]],S->J[s],&t);if(!t.n)return;}
    if(S->n==cap_){cap_=cap_?2*cap_:1024;S->k=realloc(S->k,(size_t)cap_*NL);S->E=realloc(S->E,4*(size_t)cap_);}memcpy(S->k+(size_t)S->n*NL,k,NL);S->E[S->n++]=E;return;}
  for(int v=0;v<=EM-E;v++){k[l]=v;int bad=0;for(int s=0;s<NS&&!bad;s++){int m=-1,q=S->J[s];for(int i=0;i<4;i++){if(lg[s][i]>m)m=lg[s][i];if(lg[s][i]<=l)q+=k[lg[s][i]];}if(m==l&&(q&1))bad=1;}if(!bad)rec(S,k,l+1,E+v,EM);}k[l]=0;}
static u64 lkey(const unsigned char*k){u64 r=0;for(int l=0;l<NL;l++){if(k[l]>15)die("label");r=r<<4|k[l];}return r;}
static long find(const SET*S,const unsigned char*k){size_t j=mx(lkey(k))&(S->cap-1);while(S->tab[j]>=0){if(!memcmp(S->k+(size_t)S->tab[j]*NL,k,NL))return S->tab[j];j=(j+1)&(S->cap-1);}return -1;}
SET*mkset(const int*J,int EM){SET*S=calloc(1,sizeof(SET));memcpy(S->J,J,4*NS);unsigned char k[L16]={0};cap_=0;rec(S,k,0,0,EM);
  /* stable order by E */ int n=S->n;unsigned char*kk=malloc((size_t)n*NL);int*EE=malloc(4*(size_t)n),m=0;for(int e=0;e<=EM;e++)for(int i=0;i<n;i++)if(S->E[i]==e){memcpy(kk+(size_t)m*NL,S->k+(size_t)i*NL,NL);EE[m++]=e;}free(S->k);free(S->E);S->k=kk;S->E=EE;
  S->first=malloc(4*(size_t)(n+1));S->nt=malloc((size_t)n*NS);int c=0;for(int i=0;i<n;i++){S->first[i]=c;int q=1;for(int s=0;s<NS;s++){TR t;unsigned char*a=kk+(size_t)i*NL;trees(a[lg[s][0]],a[lg[s][1]],a[lg[s][2]],a[lg[s][3]],J[s],&t);S->nt[(size_t)i*NS+s]=t.n;q*=t.n;}c+=q;}S->first[n]=S->nst=c;
  S->cap=1024;while(S->cap<3*(size_t)n)S->cap*=2;S->tab=malloc(8*S->cap);memset(S->tab,0xff,8*S->cap);for(int i=0;i<n;i++){size_t j=mx(lkey(kk+(size_t)i*NL))&(S->cap-1);while(S->tab[j]>=0)j=(j+1)&(S->cap-1);S->tab[j]=i;}return S;}
int nsets(SET*S){return S->n;}int nstates(SET*S){return S->nst;}
void labels(SET*S,unsigned char*out,int*set){for(int i=0;i<S->n;i++)for(int x=S->first[i];x<S->first[i+1];x++){memcpy(out+(size_t)x*NL,S->k+(size_t)i*NL,NL);set[x]=i;}}
/* ---- fusion at one site: trees A (outer J1) x trees B (J2) -> trees D (J3): array [a][b][d] */
static HT hs[8];static int hJ[8][3],nhs;
static double*site(const unsigned char*a,const unsigned char*b,const unsigned char*d,int s,int J1,int J2,int J3){int t=0;while(t<nhs&&(hJ[t][0]!=J1||hJ[t][1]!=J2||hJ[t][2]!=J3))t++;if(t==nhs){if(nhs==8)die("types");hJ[t][0]=J1;hJ[t][1]=J2;hJ[t][2]=J3;nhs++;}
  const int*g=lg[s];u64 k=0;for(int i=0;i<4;i++)k=((k<<4|a[g[i]])<<4|b[g[i]])<<4|d[g[i]];double**p=slot(&hs[t],k);if(*p)return*p;
  TR A,B,D;trees(a[g[0]],a[g[1]],a[g[2]],a[g[3]],J1,&A);trees(b[g[0]],b[g[1]],b[g[2]],b[g[3]],J2,&B);trees(d[g[0]],d[g[1]],d[g[2]],d[g[3]],J3,&D);double*F=malloc(8*(size_t)(A.n*B.n*D.n+1));int q=0;
  for(int x=0;x<A.n;x++)for(int y=0;y<B.n;y++)for(int z=0;z<D.n;z++){double v=U9(A.a[x],A.b[x],J1,B.a[y],B.b[y],J2,D.a[z],D.b[z],J3);
    if(v!=0)v*=U9(a[g[0]],a[g[1]],A.a[x],b[g[0]],b[g[1]],B.a[y],d[g[0]],d[g[1]],D.a[z])*U9(a[g[2]],a[g[3]],A.b[x],b[g[2]],b[g[3]],B.b[y],d[g[2]],d[g[3]],D.b[z]);F[q++]=v;}
  *p=F;return F;}
static double rt[64];static void rinit(void){for(int i=0;i<64;i++)rt[i]=sqrt(i+1.);}
/* ---- X_d = int V d for closed d: labels n_f of all faces; at a site the faces NE, NW, SW, SE with corners (E N), (N W), (W S), (E S) */
static HT hx;
static double*corner4(int n1,int n2,int n3,int n4,const int*d){u64 k=((((u64)n1<<4|n2)<<4|n3)<<4|n4);for(int i=0;i<4;i++)k=k<<4|d[i];double**p=slot(&hx,k);if(*p)return*p;TR D;trees(d[0],d[1],d[2],d[3],0,&D);double*v=calloc(D.n+1,8);
  for(int z=0;z<D.n;z++){int l=D.a[z];if(!ok3(n4,n2,l))continue;double c=U9(n2,n2,0,n4,n4,0,l,l,0)*U9(0,n2,n2,n4,0,n4,n4,n2,l)*U9(n2,0,n2,0,n4,n4,n2,n4,l);v[z]=c*U9(0,0,0,l,l,0,l,l,0)*U9(n1,n1,0,n4,n2,l,d[0],d[1],l)*U9(n3,n3,0,n2,n4,l,d[2],d[3],l);}
  *p=v;return v;}
/* W: nb x 4 x (NM+1): (n+1)u_n(b), first, second derivative, (n+1)u_n(2b).  X: nst x (8 nb): value, d/db, d2/db2, at 2b, each plain and with face 0 twisted */
void xvec(SET*D,int NM,int nb,const double*W,double*X){rinit();int np=8*nb,M=NM+1;memset(X,0,8*(size_t)D->nst*np);double*co=malloc(8*np),T[4096];
  for(int i=0;i<D->n;i++){const unsigned char*k=D->k+(size_t)i*NL;int n[8],f=0;n[0]=-1;double nr0=1;for(int l=0;l<NL;l++)nr0/=rt[k[l]];int num=D->first[i+1]-D->first[i];double*Y=X+(size_t)D->first[i]*np;if(num>4096)die("num");
    while(f>=0){if(++n[f]>NM){f--;continue;}int bad=0,x=f%LX,y=f/LX;                       /* faces that share a link with face f and have a smaller number */
      int nb4[4]={x+LX*((y+LY-1)%LY),x+LX*((y+1)%LY),(x+LX-1)%LX+LX*y,(x+1)%LX+LX*y},lk[4]={x+LX*y,x+LX*((y+1)%LY),NS+x+LX*y,NS+(x+1)%LX+LX*y};
      for(int i4=0;i4<4;i4++)if(nb4[i4]<=f&&!ok3(n[f],n[nb4[i4]],k[lk[i4]]))bad=1;if(bad)continue;if(f<NS-1){n[++f]=-1;continue;}
      double nr=nr0;for(int q=0;q<NS;q++)nr*=(n[q]+1)*(n[q]+1);                            /* each face label sits on 4 links: (n+1)^(4/2) */
      /* the two faces of a link are fused in opposite order at its two ends (corner4: NE SW first, then NW SE): sign (-1)^((n+n'-d)/2) for every link */
      int ph=0;for(int yy=0;yy<LY;yy++)for(int xx=0;xx<LX;xx++){int f0=xx+LX*yy,fd=xx+LX*((yy+LY-1)%LY),fl=(xx+LX-1)%LX+LX*yy;ph+=(n[f0]+n[fd]-k[f0])/2+(n[f0]+n[fl]-k[NS+f0])/2;}if(ph&1)nr=-nr;int sz=1;T[0]=nr;for(int s=0;s<NS;s++){int xx=s%LX,yy=s/LX,w=(xx+LX-1)%LX,u=(yy+LY-1)%LY,d[4]={k[lg[s][0]],k[lg[s][1]],k[lg[s][2]],k[lg[s][3]]};double*v=corner4(n[s],n[w+LX*yy],n[w+LX*u],n[xx+LX*u],d);int m=D->nt[(size_t)i*NS+s];
        for(int a=sz-1;a>=0;a--){double t=T[a];for(int z=0;z<m;z++)T[a*m+z]=t*v[z];}sz*=m;}
      double sg=n[0]&1?-1:1;for(int b=0;b<nb;b++){const double*w=W+4*M*b;double a=1,a1=0,a2=0,c=1;for(int q=0;q<NS;q++){double p=w[n[q]],p1=w[M+n[q]],p2=w[2*M+n[q]];a2=a2*p+2*a1*p1+a*p2;a1=a1*p+a*p1;a*=p;c*=w[3*M+n[q]];}
        double*o=co+8*b;o[0]=a;o[1]=sg*a;o[2]=a1;o[3]=sg*a1;o[4]=a2;o[5]=sg*a2;o[6]=c;o[7]=sg*c;}
      for(int a=0;a<num;a++){double t=T[a];if(t!=0)for(int p=0;p<np;p++)Y[(size_t)a*np+p]+=t*co[p];}}}
  free(co);}
/* ---- fusion of all label sets of A and B (E_A + E_B <= ES) with a vector X over closed states: out[a][b][p] = (d_J)^(-1/2) sum_d F(a b -> d) X_d[p].  diag: only a = b, out[a][p] */
void fuse(SET*A,SET*B,SET*D,const double*X,int np,int ES,int diag,int low_only,double*out){rinit();double dj=1;for(int s=0;s<NS;s++)dj*=A->J[s]+1;dj=1/sqrt(dj);size_t ct=0;double*T=0,*S=0;
  for(int i=0;i<A->n;i++)for(int j=diag?i:0;j<(diag?i+1:low_only&&i+1<B->n?i+1:B->n);j++){if(A->E[i]+B->E[j]>ES)continue;const unsigned char*a=A->k+(size_t)i*NL,*b=B->k+(size_t)j*NL;unsigned char d[L16];int na=A->first[i+1]-A->first[i],nb=B->first[j+1]-B->first[j];
    size_t need=(size_t)na*nb*np*64+64;if(need>ct){ct=2*need;T=realloc(T,8*ct);S=realloc(S,8*ct);}double*R=calloc((size_t)na*nb*np,8);
    for(int l=0;l<NL;l++)d[l]=abs(a[l]-b[l]);
    for(;;){long q=find(D,d);if(q>=0){int nd=D->first[q+1]-D->first[q];double nr=dj;for(int l=0;l<NL;l++)nr*=rt[a[l]]*rt[b[l]]/rt[d[l]];size_t len=(size_t)nd*np;if(len+16>ct){ct=2*len+64;T=realloc(T,8*ct);S=realloc(S,8*ct);}
        const double*x=X+(size_t)D->first[q]*np;for(size_t z=0;z<len;z++)T[z]=nr*x[z];
        for(int s=0;s<NS;s++){double*F=site(a,b,d,s,A->J[s],B->J[s],0);int nz=D->nt[(size_t)q*NS+s],m=A->nt[(size_t)i*NS+s]*B->nt[(size_t)j*NS+s];size_t r=len/nz;
          if(nz==1){if(m==1){for(size_t y=0;y<r;y++)T[y]*=F[0];continue;}}
          size_t nl=r*m;if(nl+16>ct){ct=2*nl+64;T=realloc(T,8*ct);S=realloc(S,8*ct);}memset(S,0,8*nl);for(int z=0;z<nz;z++)for(size_t y=0;y<r;y++){double t=T[z*r+y];for(int u=0;u<m;u++)S[y*m+u]+=t*F[u*nz+z];}double*e=T;T=S;S=e;len=nl;}
        for(size_t z=0;z<len;z++)R[z]+=T[z];}
      int l=0;for(;l<NL;l++){if(d[l]+2<=a[l]+b[l]){d[l]+=2;break;}d[l]=abs(a[l]-b[l]);}if(l==NL)break;}
    /* order of R: p, then (xa,xb) site by site */
    size_t tot=(size_t)na*nb;for(size_t c=0;c<tot;c++){size_t r=c;int xa=0,xb=0,wa=1,wb=1;for(int s=NS-1;s>=0;s--){int ma=A->nt[(size_t)i*NS+s],mb=B->nt[(size_t)j*NS+s];int u=r%(ma*mb);r/=ma*mb;xa+=u/mb*wa;xb+=u%mb*wb;wa*=ma;wb*=mb;}
      if(diag){if(xa==xb)for(int p=0;p<np;p++)out[(size_t)(A->first[i]+xa)*np+p]=R[(size_t)p*tot+c];}else for(int p=0;p<np;p++)out[((size_t)(A->first[i]+xa)*B->nst+B->first[j]+xb)*np+p]=R[(size_t)p*tot+c];}
    free(R);}
  free(T);free(S);}
/* ---- sparse products a b = sum_d F d, E_a + E_b <= ES, E_b <= EB; call with ia = 0 for the number of entries */
long products(SET*A,SET*B,SET*D,int ES,int EB,int*ia,int*ib,int*id,double*v){rinit();long n=0;
  for(int i=0;i<A->n;i++)for(int j=0;j<B->n;j++){if(A->E[i]+B->E[j]>ES||B->E[j]>EB)continue;const unsigned char*a=A->k+(size_t)i*NL,*b=B->k+(size_t)j*NL;unsigned char d[L16];for(int l=0;l<NL;l++)d[l]=abs(a[l]-b[l]);int na=A->first[i+1]-A->first[i],nb=B->first[j+1]-B->first[j];
    for(;;){long q=find(D,d);if(q>=0){int nd=D->first[q+1]-D->first[q];double nr=1;double*F[8];if(ia)for(int l=0;l<NL;l++)nr*=rt[a[l]]*rt[b[l]]/rt[d[l]];if(ia)for(int s=0;s<NS;s++)F[s]=site(a,b,d,s,A->J[s],B->J[s],D->J[s]);
        for(int x=0;x<na;x++)for(int y=0;y<nb;y++)for(int z=0;z<nd;z++){if(ia){int rx=x,ry=y,rz=z;double t=nr;for(int s=NS-1;s>=0;s--){int ma=A->nt[(size_t)i*NS+s],mb=B->nt[(size_t)j*NS+s],md=D->nt[(size_t)q*NS+s];t*=F[s][(rx%ma*mb+ry%mb)*md+rz%md];rx/=ma;ry/=mb;rz/=md;}
            ia[n]=A->first[i]+x;ib[n]=B->first[j]+y;id[n]=D->first[q]+z;v[n]=t;}n++;}}
      int l=0;for(;l<NL;l++){if(d[l]+2<=a[l]+b[l]){d[l]+=2;break;}d[l]=abs(a[l]-b[l]);}if(l==NL)break;}}
  return n;}
double recoupling(int a,int b,int c,int d,int e,int f,int g,int h,int J){return U9(a,b,c,d,e,f,g,h,J);}
long count9(void){return nu9;}
