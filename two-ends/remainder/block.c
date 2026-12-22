/* 4D SU(2), weight exp(b sum Re U_p).  Exact block density of the nested midpoint step, compared with lists of local terms.
   Floating point, statistical errors: evidence, NOT proof.      cc -O3 -march=native -ffast-math -o block block.c -lm
   block F terms.tab l0 l1 l2 l3 b kr ntherm ncfg nsep nsw gap nbin seed : one sub-step in direction 0 (fine shape l), noise exp(kr b Re h), kr = 0 hard.
        Prints per bin: M = <grad O_i . grad O_j>, Lap = <Lap O_i>, dA, dB = <G . grad O_i>, q = <G_A . G_B>, O; G = exact grad log(block density), by a
        chain at FIXED block field, two halves A and B separated by gap sweeps.
   block C terms.tab L . . . b kr ntherm ncfg nsep nstep noiseeach nbin seed : nstep sub-steps, directions 0,1,2,3 in turn (no G; Schwinger-Dyson only)
   block H terms.tab l0 l1 l2 l3 coeffile ntherm ntraj nlf eps nbin seed : hybrid Monte Carlo for the list exp(sum k_i O_i) on a block lattice;
        T lines: squared Polyakov loop and the O_i of the list, table order, one line per trajectory
   block L terms.tab l0 l1 l2 l3 b kE kM nsample nsw seed : hard sub-step; one block link moved to a fresh draw (plaquette action kE, kM): exact change
        of log(block density), by integrating the exact gradient along the geodesic, and the changes of all O_i
   block S terms.tab l0 l1 l2 l3 kr nsw fieldfile seed : A(V;b) = -log(block density) at given fields, by integrating <S> over b */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
typedef struct{double w,x,y,z;} Q; typedef struct{double x,y,z;} V3;
static uint64_t S0,S1;
static inline double R(void){uint64_t a=S0,b=S1;S0=b;a^=a<<23;S1=a^b^(a>>17)^(b>>26);return (((S1+b)>>11)+0.5)*0x1.0p-53;}
static double gau(void){return sqrt(-2*log(R()))*cos(2*M_PI*R());}
static inline Q mm(Q a,Q b){return (Q){a.w*b.w-a.x*b.x-a.y*b.y-a.z*b.z, a.w*b.x+a.x*b.w+a.y*b.z-a.z*b.y, a.w*b.y-a.x*b.z+a.y*b.w+a.z*b.x, a.w*b.z+a.x*b.y-a.y*b.x+a.z*b.w};}
static inline Q cj(Q a){return (Q){a.w,-a.x,-a.y,-a.z};}
static inline Q add(Q a,Q b){return (Q){a.w+b.w,a.x+b.x,a.y+b.y,a.z+b.z};}
static inline Q sc(double c,Q a){return (Q){c*a.w,c*a.x,c*a.y,c*a.z};}
static inline double n2(Q a){return a.w*a.w+a.x*a.x+a.y*a.y+a.z*a.z;}
static inline Q nrm(Q a){return sc(1/sqrt(n2(a)),a);}
static inline V3 rot(Q u,V3 h){Q r=mm(mm(u,(Q){0,h.x,h.y,h.z}),cj(u));return (V3){r.x,r.y,r.z};}      /* u h u^-1 */
static Q ex(V3 X){double t=sqrt(X.x*X.x+X.y*X.y+X.z*X.z),s=t>1e-12?sin(t)/t:1;return (Q){cos(t),s*X.x,s*X.y,s*X.z};}
typedef struct{int V,l[4];int *f,*g;Q *U;} Lat;
static Lat mk(const int*l){Lat A;A.V=1;for(int d=0;d<4;d++){A.l[d]=l[d];A.V*=l[d];}A.f=malloc(4*A.V*sizeof(int));A.g=malloc(4*A.V*sizeof(int));A.U=malloc(4*A.V*sizeof(Q));
  for(int s=0;s<A.V;s++){int r=s,st=1;for(int d=0;d<4;d++){int c=r%A.l[d];r/=A.l[d];A.f[4*s+d]=s+st*(((c+1)%A.l[d])-c);A.g[4*s+d]=s+st*(((c+A.l[d]-1)%A.l[d])-c);st*=A.l[d];A.U[4*s+d]=(Q){1,0,0,0};}}return A;}
/* staple sum t: action part of link (s,d) is Re(U t).  skf/skb: plane n whose forward/backward plaquette is left out (-1: none) */
static inline Q staple(Lat*A,int s,int d,int skf,int skb){Q t={0,0,0,0};Q*U=A->U;int sd=A->f[4*s+d];
  for(int n=0;n<4;n++)if(n!=d){if(n!=skf)t=add(t,mm(mm(U[4*sd+n],cj(U[4*A->f[4*s+n]+d])),cj(U[4*s+n])));
    if(n!=skb){int m=A->g[4*s+n];t=add(t,mm(mm(cj(U[4*A->f[4*m+d]+n]),cj(U[4*m+d])),U[4*m+n]));}}return t;}
/* exact draw of U with weight exp(Re(U t)) */
static Q hbq(Q t){double B=sqrt(n2(t)),a;if(B<1e-12){return nrm((Q){gau(),gau(),gau(),gau()});}
  if(B>1.6){for(;;){double c=cos(2*M_PI*R());double e=-(log(R())*c*c+log(R()))/B;double r=R();a=1-e;if(r*r<=1-0.5*e&&a>=-1)break;}}
  else for(;;){a=2*R()-1;double r=R();if(r*r<(1-a*a)*exp(2*B*(a-1)))break;}
  double q=sqrt(fmax(0.,1-a*a)),c=2*R()-1,p=2*M_PI*R(),h=sqrt(1-c*c)*q;return mm((Q){a,h*cos(p),h*sin(p),c*q},sc(1/B,cj(t)));}
static void hb(Lat*A,double b){for(int s=0;s<A->V;s++)for(int d=0;d<4;d++)A->U[4*s+d]=hbq(sc(b,staple(A,s,d,-1,-1)));}
static void ovr(Lat*A){for(int s=0;s<A->V;s++)for(int d=0;d<4;d++){Q t=staple(A,s,d,-1,-1);if(n2(t)<1e-20)continue;Q v=cj(t);A->U[4*s+d]=nrm(mm(mm(v,cj(A->U[4*s+d])),v));}}
static double i21(double k){ /* I2/I1 = mean of Re g under exp(k Re g) */
  if(k<30){double r=0;for(int n=60;n>=2;n--)r=1/(2.*n/k+r);return r;}
  double i=1/(8*k),a=1-3*i-7.5*i*i-52.5*i*i*i,b=1-15*i+52.5*i*i+157.5*i*i*i;return b/a;}
/* ---------------- local terms ---------------- */
#define MT 80
#define ML 900
static int NT,NW,ND;static char nm[MT][24];static struct{int n,s[8],np,t[5];} W[ML];static struct{int t,a,oa[4],b,ob[4],p,q;} D[ML];
static void rd(const char*fn){FILE*f=fopen(fn,"r");char c[8];if(!f||fscanf(f," N %d",&NT)!=1)exit(1);for(int i=0;i<NT;i++)fscanf(f,"%23s",nm[i]);
  while(fscanf(f,"%7s",c)==1&&c[0]!='E'){if(c[0]=='W'){fscanf(f,"%d",&W[NW].n);for(int i=0;i<W[NW].n;i++)fscanf(f,"%d",&W[NW].s[i]);fscanf(f,"%d",&W[NW].np);for(int i=0;i<W[NW].np;i++)fscanf(f,"%d",&W[NW].t[i]);NW++;}
    else{fscanf(f,"%d %d",&D[ND].t,&D[ND].a);for(int i=0;i<4;i++)fscanf(f,"%d",&D[ND].oa[i]);fscanf(f,"%d",&D[ND].b);for(int i=0;i<4;i++)fscanf(f,"%d",&D[ND].ob[i]);fscanf(f,"%d %d",&D[ND].p,&D[ND].q);ND++;}}fclose(f);}
static int shf(Lat*A,int s,int*o){for(int d=0;d<4;d++){for(int k=0;k<o[d];k++)s=A->f[4*s+d];for(int k=0;k>o[d];k--)s=A->g[4*s+d];}return s;}
static double *pw;static V3*pg;static int*pk;static int*oA,*oB;static int act[MT];
static void prep(Lat*B){pw=malloc(6*B->V*sizeof(double));pg=malloc(24*B->V*sizeof(V3));pk=malloc(24*B->V*sizeof(int));oA=malloc(ND*B->V*sizeof(int));oB=malloc(ND*B->V*sizeof(int));
  for(int k=0;k<ND;k++)for(int s=0;s<B->V;s++){oA[k*B->V+s]=shf(B,s,D[k].oa);oB[k*B->V+s]=shf(B,s,D[k].ob);}for(int i=0;i<NT;i++)act[i]=1;}
static inline double walk(Lat*B,int s,int n,const int*st,V3*g,int*lk){Q H={1,0,0,0};int c=s;Q u[8];
  for(int k=0;k<n;k++){int d=st[k]&3;if(st[k]<4){lk[k]=4*c+d;u[k]=B->U[lk[k]];c=B->f[4*c+d];}else{c=B->g[4*c+d];lk[k]=4*c+d;u[k]=cj(B->U[lk[k]]);}H=mm(H,u[k]);}
  V3 h={H.x,H.y,H.z};for(int k=0;k<n;k++){if(st[k]<4){h=rot(cj(u[k]),h);g[k]=(V3){-h.x,-h.y,-h.z};}else{g[k]=h;h=rot(cj(u[k]),h);}}return H.w;}
static inline void ad(V3*G,double c,V3 g){G->x+=c*g.x;G->y+=c*g.y;G->z+=c*g.z;}
/* O[i], Lap[i] (sum over links of the Laplacian), grad[i][link] in the frame U -> U exp(X) */
static void compute(Lat*B,double*O,double*Lap,V3*G){int nl=4*B->V;memset(G,0,NT*nl*sizeof(V3));memset(O,0,NT*sizeof(double));memset(Lap,0,NT*sizeof(double));
  for(int v=0;v<NW;v++){int any=v<6;for(int j=0;j<W[v].np;j++)any|=act[W[v].t[j]];if(!any)continue;int n=W[v].n;
    for(int s=0;s<B->V;s++){V3 g0[8];int l0[8];V3*g=g0;int*lk=l0;if(v<6){g=pg+24*s+4*v;lk=pk+24*s+4*v;}double w=walk(B,s,n,W[v].s,g,lk);if(v<6)pw[6*s+v]=w;
      double p=1,pm=0;for(int j=0;j<W[v].np;j++){int k=j+1;double pw1=p;/* w^(k-1) */p*=w;int t=W[v].t[j];if(act[t]){O[t]+=p;Lap[t]+=n*(k*(k-1)*pm*(1-w*w)-3.*k*p);V3*T=G+(size_t)t*nl;for(int i=0;i<n;i++)ad(T+lk[i],k*pw1,g[i]);}pm=pw1;}}}
  for(int k=0;k<ND;k++){int t=D[k].t;if(!act[t])continue;V3*T=G+(size_t)t*nl;for(int s=0;s<B->V;s++){int a=6*oA[k*B->V+s]+D[k].a,b=6*oB[k*B->V+s]+D[k].b;double wa=pw[a],wb=pw[b];V3*ga=pg+4*a,*gb=pg+4*b;int*la=pk+4*a,*lb=pk+4*b;int p=D[k].p,q=D[k].q; /* powers 1 or 2 */
      double fa=p==1?wa:wa*wa,fb=q==1?wb:wb*wb,da=p==1?1:2*wa,db=q==1?1:2*wb,La=p==1?-12*wa:8*(1-wa*wa)-24*wa*wa,Lb=q==1?-12*wb:8*(1-wb*wb)-24*wb*wb;
      O[t]+=fa*fb;Lap[t]+=La*fb+Lb*fa;for(int i=0;i<4;i++){ad(T+la[i],da*fb,ga[i]);ad(T+lb[i],db*fa,gb[i]);for(int j=0;j<4;j++)if(la[i]==lb[j])Lap[t]+=2*da*db*(ga[i].x*gb[j].x+ga[i].y*gb[j].y+ga[i].z*gb[j].z);}}}}
static double dot(const V3*a,const V3*b,int n){double s=0;const double*x=(const double*)a,*y=(const double*)b;for(int i=0;i<3*n;i++)s+=x[i]*y[i];return s;}
/* ---------------- midpoint sub-step in direction e ---------------- */
static void sub(Lat*A,int e,Lat*B,Q*uu){for(int y=0;y<B->V;y++){int r=y,x=0,st=1;for(int d=0;d<4;d++){int c=r%B->l[d];r/=B->l[d];x+=st*(d==e?2*c:c);st*=A->l[d];}
    int xe=A->f[4*x+e];Q ue=A->U[4*x+e];for(int m=0;m<4;m++){if(m==e){B->U[4*y+m]=mm(ue,A->U[4*xe+e]);if(uu)uu[4*y+m]=(Q){1,0,0,0};continue;}
      Q p=A->U[4*x+m],pp=mm(mm(ue,A->U[4*xe+m]),cj(A->U[4*A->f[4*x+m]+e]));Q v=nrm(add(p,pp));B->U[4*y+m]=v;if(uu)uu[4*y+m]=mm(cj(v),p);}}}
static void noise(Lat*B,double k){if(k<=0)return;for(int l=0;l<4*B->V;l++)B->U[l]=nrm(mm(B->U[l],cj(hbq((Q){k,0,0,0}))));}   /* W = V h^-1, h ~ exp(k Re h) */
/* fine field in the gauge U_0(even) = 1 from (V,u) */
static void put(Lat*F,Lat*B,Q*u,int y,int m){if(m==0){F->U[4*(2*y)]=(Q){1,0,0,0};F->U[4*(2*y+1)]=B->U[4*y];}else{F->U[4*(2*y)+m]=mm(B->U[4*y+m],u[4*y+m]);F->U[4*(2*y+1)+m]=mm(B->U[4*y+m],cj(u[4*y+m]));}}
static double STEP=0.5;static long nac,ntr;
/* one sweep of the fluctuations at fixed block field.  hard: V fixed.  noise k>0: W fixed, V moves too.  G (if not 0) accumulates grad log density */
static void flu(Lat*F,Lat*B,Lat*Wb,Q*u,double b,double k,V3*G){for(int y=0;y<B->V;y++)for(int m=0;m<4;m++){int l=4*y+m;Q t;
    if(m==0){Q a=staple(F,2*y+1,0,-1,-1);t=sc(b,a);}
    else{Q a=staple(F,2*y,m,0,-1),c=staple(F,2*y+1,m,-1,0),v=B->U[l],q=u[l];Q K=cj(add(mm(a,v),cj(mm(c,v))));Q g={0,0,0,0};
      double e0=b*(q.w*K.w+q.x*K.x+q.y*K.y+q.z*K.z+2*q.w*q.w)+2*log(q.w);
      for(int h=0;h<4;h++){V3 X={STEP*(2*R()-1),STEP*(2*R()-1),STEP*(2*R()-1)};Q r=mm(q,ex(X));ntr++;if(r.w>0){double e1=b*(r.w*K.w+r.x*K.x+r.y*K.y+r.z*K.z+2*r.w*r.w)+2*log(r.w);if(e1>=e0||R()<exp(e1-e0)){q=r;e0=e1;nac++;}}
        if(k<=0&&G)g=add(g,add(mm(mm(q,a),v),mm(mm(cj(q),c),v)));}
      u[l]=nrm(q);if(k<=0&&G)ad(G+l,-b/4,(V3){g.x,g.y,g.z});t=sc(b,add(mm(u[l],a),mm(cj(u[l]),c)));}
    if(k>0){t=add(t,sc(k,cj(Wb->U[l])));if(G){double z=sqrt(n2(t));Q h=mm(cj(Wb->U[l]),cj(t));double c=k*i21(z)/z;ad(G+l,c,(V3){h.x,h.y,h.z});}B->U[l]=hbq(t);}
    else if(m==0&&G){Q h=mm(t,B->U[l]);ad(G+l,-1,(V3){h.x,h.y,h.z});}
    put(F,B,u,y,m);}}
static double act_S(Lat*A){double t=0;Q*U=A->U;for(int s=0;s<A->V;s++)for(int m=0;m<4;m++)for(int n=m+1;n<4;n++){Q a=mm(U[4*s+m],U[4*A->f[4*s+m]+n]),b=mm(U[4*s+n],U[4*A->f[4*s+n]+m]);t+=1-(a.w*b.w+a.x*b.x+a.y*b.y+a.z*b.z);}return t;}
/* squared Polyakov loops (tr/2)^2 averaged over lines, per direction, and correlation of neighbouring loops along direction 1..3 not used */
static void poly(Lat*B,double*P){for(int d=0;d<4;d++){double a=0;int n=0;for(int s=0;s<B->V;s++){int r=s;for(int k=0;k<d;k++)r/=B->l[k];if(r%B->l[d])continue;Q H={1,0,0,0};int c=s;for(int k=0;k<B->l[d];k++){H=mm(H,B->U[4*c+d]);c=B->f[4*c+d];}a+=H.w*H.w;n++;}P[d]=a/n;}}
typedef struct{double M[MT][MT],L[MT],a[MT],b[MT],q,O[MT],P[4],OP[MT],PP;long n;} Acc;
static void out(Acc*A,int nl,int V){double c=1./(A->n*(double)nl);printf("BIN %ld\nM",A->n);for(int i=0;i<NT;i++)for(int j=0;j<=i;j++)printf(" %.9g",A->M[i][j]*c);printf("\nL");for(int i=0;i<NT;i++)printf(" %.9g",A->L[i]*c);
  printf("\nA");for(int i=0;i<NT;i++)printf(" %.9g",A->a[i]*c);printf("\nB");for(int i=0;i<NT;i++)printf(" %.9g",A->b[i]*c);printf("\nq %.9g\nO",A->q*c);for(int i=0;i<NT;i++)printf(" %.9g",A->O[i]/A->n/V);
  printf("\nP");for(int i=0;i<4;i++)printf(" %.9g",A->P[i]/A->n);printf("\nX %.9g",A->PP/A->n);for(int i=0;i<NT;i++)printf(" %.9g",A->OP[i]/A->n);printf("\n");fflush(stdout);}
static void accum(Acc*A,Lat*B,double*O,double*Lp,V3*G,V3*GA,V3*GB){int nl=4*B->V;for(int i=0;i<NT;i++){if(act[i])for(int j=0;j<=i;j++)if(act[j])A->M[i][j]+=dot(G+(size_t)i*nl,G+(size_t)j*nl,nl);A->L[i]+=Lp[i];if(GA)A->a[i]+=dot(G+(size_t)i*nl,GA,nl);if(GB)A->b[i]+=dot(G+(size_t)i*nl,GB,nl);A->O[i]+=O[i];}
  if(GA&&GB)A->q+=dot(GA,GB,nl);double P[4];poly(B,P);for(int d=0;d<4;d++)A->P[d]+=P[d];double pp=(P[1]+P[2]+P[3])/3;A->PP+=pp;for(int i=0;i<NT;i++)A->OP[i]+=O[i]*pp;A->n++;}
static void hdr(char**v,int c){printf("RUN");for(int i=1;i<c;i++)if(i!=2)printf(" %s",v[i]);printf("\nNT %d\n",NT);for(int i=0;i<NT;i++)printf("%s ",nm[i]);printf("\n");}
int main(int c,char**v){rd(v[2]);int l[4];for(int d=0;d<4;d++)l[d]=atoi(v[3+d]);int seed=atoi(v[c-1]);S0=88172645463325252ULL^((uint64_t)seed*0x9E3779B97F4A7C15ULL);S1=0x2545F4914F6CDD1DULL+seed;for(int i=0;i<50;i++)R();hdr(v,c);
  double O[MT],Lp[MT];Acc*A=calloc(1,sizeof(Acc));
  if(v[1][0]=='F'){double b=atof(v[7]),kr=atof(v[8]);int nth=atoi(v[9]),nc=atoi(v[10]),sep=atoi(v[11]),nsw=atoi(v[12]),gap=atoi(v[13]),nb=atoi(v[14]);
    Lat T=mk(l),F=mk(l);int bl[4]={l[0]/2,l[1],l[2],l[3]};Lat B=mk(bl),Wb=mk(bl);int nl=4*B.V;Q*u=malloc(nl*sizeof(Q));prep(&Wb);V3*G=malloc((size_t)NT*nl*sizeof(V3)),*GA=malloc(nl*sizeof(V3)),*GB=malloc(nl*sizeof(V3));STEP=1.5/sqrt(1+10*b);
    for(int i=0;i<nth;i++){hb(&T,b);ovr(&T);}
    for(int ib=0;ib<nb;ib++){memset(A,0,sizeof(Acc));for(int ic=0;ic<nc/nb;ic++){for(int i=0;i<sep;i++){hb(&T,b);ovr(&T);}
        sub(&T,0,&B,u);memcpy(Wb.U,B.U,nl*sizeof(Q));noise(&Wb,kr*b);compute(&Wb,O,Lp,G);
        if(nsw){for(int y=0;y<B.V;y++)for(int m=0;m<4;m++)put(&F,&B,u,y,m);memset(GA,0,nl*sizeof(V3));memset(GB,0,nl*sizeof(V3));
          for(int i=0;i<nsw;i++)flu(&F,&B,&Wb,u,b,kr*b,GA);for(int i=0;i<gap;i++)flu(&F,&B,&Wb,u,b,kr*b,0);for(int i=0;i<nsw;i++)flu(&F,&B,&Wb,u,b,kr*b,GB);
          for(int i=0;i<nl;i++){GA[i].x/=nsw;GA[i].y/=nsw;GA[i].z/=nsw;GB[i].x/=nsw;GB[i].y/=nsw;GB[i].z/=nsw;}}
        accum(A,&Wb,O,Lp,G,nsw?GA:0,nsw?GB:0);}out(A,nl,Wb.V);}
    printf("RESULT acc %.3f\n",ntr?(double)nac/ntr:0.);}
  if(v[1][0]=='C'){double b=atof(v[7]),kr=atof(v[8]);int nth=atoi(v[9]),nc=atoi(v[10]),sep=atoi(v[11]),ns=atoi(v[12]),each=atoi(v[13]),nb=atoi(v[14]);Lat T=mk(l),X[5];X[0]=T;int q[4];memcpy(q,l,sizeof q);for(int i=0;i<ns;i++){q[i]/=2;X[i+1]=mk(q);}
    Lat*B=X+ns;int nl=4*B->V;prep(B);V3*G=malloc((size_t)NT*nl*sizeof(V3));for(int i=0;i<nth;i++){hb(&T,b);ovr(&T);}
    for(int ib=0;ib<nb;ib++){memset(A,0,sizeof(Acc));for(int ic=0;ic<nc/nb;ic++){for(int i=0;i<sep;i++){hb(&T,b);ovr(&T);}for(int i=0;i<ns;i++){sub(X+i,i,X+i+1,0);if(each||i==ns-1)noise(X+i+1,kr*b);}compute(B,O,Lp,G);accum(A,B,O,Lp,G,0,0);}out(A,nl,B->V);}
    printf("RESULT\n");}
  if(v[1][0]=='H'){double kap[MT]={0};FILE*f=fopen(v[7],"r");char s[24];double x;while(fscanf(f,"%23s %lf",s,&x)==2)for(int i=0;i<NT;i++)if(!strcmp(s,nm[i]))kap[i]=x;fclose(f);
    int nth=atoi(v[8]),nc=atoi(v[9]),nlf=atoi(v[10]);double eps=atof(v[11]);int nb=atoi(v[12]);Lat B=mk(l);int nl=4*B.V;prep(&B);V3*G=malloc((size_t)NT*nl*sizeof(V3)),*p=malloc(nl*sizeof(V3)),*FO=malloc(nl*sizeof(V3));Q*old=malloc(nl*sizeof(Q));long acc=0,tot=0;double edh=0;
    for(int i=0;i<nl;i++)B.U[i]=ex((V3){0.2*gau(),0.2*gau(),0.2*gau()});
#define FRC(E) {for(int i=0;i<NT;i++)act[i]=kap[i]!=0;compute(&B,O,Lp,G);memset(FO,0,nl*sizeof(V3));E=0;for(int i=0;i<NT;i++)if(kap[i]!=0){E-=kap[i]*O[i];V3*T=G+(size_t)i*nl;for(int j=0;j<nl;j++)ad(FO+j,kap[i],T[j]);}}
    for(int it=0;it<nth+nc;it++){if(it>=nth&&(it-nth)%(nc/nb)==0)memset(A,0,sizeof(Acc));memcpy(old,B.U,nl*sizeof(Q));double E,E1,K=0;for(int j=0;j<nl;j++){p[j]=(V3){gau(),gau(),gau()};}K=dot(p,p,nl)/2;FRC(E);double e=eps*(0.8+0.4*R());
      for(int s=0;s<nlf;s++){for(int j=0;j<nl;j++){ad(p+j,e/2,FO[j]);B.U[j]=nrm(mm(B.U[j],ex((V3){e*p[j].x,e*p[j].y,e*p[j].z})));}FRC(E1);for(int j=0;j<nl;j++)ad(p+j,e/2,FO[j]);}
      double dH=E1+dot(p,p,nl)/2-E-K;if(it>=nth){edh+=exp(-dH);tot++;}if(it<nth/2||R()<exp(-dH)){if(it>=nth)acc++;}else memcpy(B.U,old,nl*sizeof(Q));
      if(it>=nth){for(int i=0;i<NT;i++)act[i]=1;compute(&B,O,Lp,G);memset(FO,0,nl*sizeof(V3));for(int i=0;i<NT;i++)if(kap[i]!=0)for(int j=0;j<nl;j++)ad(FO+j,kap[i],G[(size_t)i*nl+j]);accum(A,&B,O,Lp,G,FO,FO);{double P[4];poly(&B,P);printf("T %.6g",(P[1]+P[2]+P[3])/3);for(int i=0;i<NT;i++)if(kap[i]!=0)printf(" %.7g",O[i]/B.V);printf("\n");}if((it-nth)%(nc/nb)==nc/nb-1)out(A,nl,B.V);}}
    printf("RESULT acc %.3f <exp(-dH)> %.4f\n",(double)acc/tot,edh/tot);}
  if(v[1][0]=='S'){double kr=atof(v[7]);int nsw=atoi(v[8]);int fl[4]={2*l[0],l[1],l[2],l[3]};Lat F=mk(fl),T=mk(fl),B=mk(l),Wb=mk(l);int nl=4*B.V;prep(&B);V3*G=malloc((size_t)NT*nl*sizeof(V3));Q*u=malloc(nl*sizeof(Q));
    static const double ed[6]={0,2.3,3,4,6,10};static const int ng[5]={7,2,2,2,3};static const double gx[4][7]={{-0.5773502691896257,0.5773502691896257},{-0.7745966692414834,0,0.7745966692414834},{0},{-0.9491079123427585,-0.7415311855993945,-0.4058451513773972,0,0.4058451513773972,0.7415311855993945,0.9491079123427585}};
    static const double gw[4][7]={{1,1},{0.5555555555555556,0.8888888888888888,0.5555555555555556},{0},{0.1294849661688697,0.2797053914892766,0.3818300505051189,0.4179591836734694,0.3818300505051189,0.2797053914892766,0.1294849661688697}};
    FILE*f=fopen(v[9],"r");char kind[16];double p1,p2;int mask;while(fscanf(f,"%15s %lf %lf %d",kind,&p1,&p2,&mask)==4){ /* fields */
      static const double nn[4][3]={{0.5773502691896257,0.5773502691896257,0.5773502691896257},{0.5773502691896257,-0.5773502691896257,-0.5773502691896257},{-0.5773502691896257,0.5773502691896257,-0.5773502691896257},{-0.5773502691896257,-0.5773502691896257,0.5773502691896257}};
      if(kind[0]=='t'){for(int i=0;i<4*T.V;i++)T.U[i]=ex((V3){0.1*gau(),0.1*gau(),0.1*gau()});for(int i=0;i<300;i++){hb(&T,p1);ovr(&T);}sub(&T,0,&Wb,0);noise(&Wb,kr*p1);}   /* thermal block field at coupling p1 */
      else for(int s=0;s<B.V;s++)for(int m=0;m<4;m++){double th=m==0?p2:p1;Wb.U[4*s+m]=kind[0]=='r'?nrm((Q){gau(),gau(),gau(),gau()}):ex((V3){th*nn[m][0],th*nn[m][1],th*nn[m][2]});} /* random; constant links */
      if(mask)for(int s=0;s<B.V;s++){int r=s,x[4];for(int d=0;d<4;d++){x[d]=r%l[d];r/=l[d];}int pl=0;int bit[4][4]={{0}};for(int m=0;m<4;m++)for(int n=m+1;n<4;n++)bit[m][n]=(mask>>pl++)&1;for(int n=0;n<4;n++){int sg=0;for(int m=0;m<n;m++)sg+=bit[m][n]*x[m];if(sg&1)Wb.U[4*s+n]=sc(-1,Wb.U[4*s+n]);}}
      memcpy(B.U,Wb.U,nl*sizeof(Q));compute(&B,O,Lp,G);printf("FIELD %s %g %g %d\nO",kind,p1,p2,mask);for(int i=0;i<NT;i++)printf(" %.9g",O[i]/B.V);printf("\nS");
      for(int i=0;i<nl;i++)u[i]=(Q){1,0,0,0};for(int y=0;y<B.V;y++)for(int m=0;m<4;m++)put(&F,&B,u,y,m);double I[5],E[5];
      for(int k=4;k>=0;k--){double sm=0,er=0,h=(ed[k+1]-ed[k])/2,m0=(ed[k+1]+ed[k])/2;int n=ng[k];const double*X=gx[n==7?3:n-2],*Y=gw[n==7?3:n-2];
        for(int j=n-1;j>=0;j--){double b=m0+h*X[j];STEP=1.5/sqrt(1+10*b);for(int i=0;i<(k==4&&j==n-1?100:25);i++)flu(&F,&B,&Wb,u,b,kr*b,0);double bs[10]={0},ms=0,vs=0;
          for(int i=0;i<nsw;i++){flu(&F,&B,&Wb,u,b,kr*b,0);double s=act_S(&F);if(kr>0)for(int q=0;q<nl;q++)s+=kr*(1-mm(cj(Wb.U[q]),B.U[q]).w);bs[i*10/nsw]+=s/B.V/(nsw/10);}
          for(int q=0;q<10;q++)ms+=bs[q]/10;for(int q=0;q<10;q++)vs+=(bs[q]-ms)*(bs[q]-ms)/90;sm+=h*Y[j]*ms;er+=h*h*Y[j]*Y[j]*vs;}I[k]=sm;E[k]=er;}
      double a=0,e=0;for(int k=0;k<5;k++){a+=I[k];e+=E[k];printf(" %.6f %.6f",a,sqrt(e));}printf("\n");fflush(stdout);}
    printf("RESULT\n");}
  if(v[1][0]=='L'){double b=atof(v[7]),kE=atof(v[8]),kM=atof(v[9]);int ns=atoi(v[10]),nsw=atoi(v[11]);Lat T=mk(l),F=mk(l);int bl[4]={l[0]/2,l[1],l[2],l[3]};Lat B=mk(bl);int nl=4*B.V;Q*u=malloc(nl*sizeof(Q));prep(&B);V3*G=malloc((size_t)NT*nl*sizeof(V3)),*GA=malloc(nl*sizeof(V3));double O2[MT];
    static const double x5[5]={0.046910077030668,0.230765344947158,0.5,0.769234655052842,0.953089922969332},w5[5]={0.118463442528095,0.239314335249683,0.284444444444444,0.239314335249683,0.118463442528095};
    STEP=1.5/sqrt(1+10*b);for(int i=0;i<200;i++){hb(&T,b);ovr(&T);}
    for(int is=0;is<ns;is++){for(int i=0;i<10;i++){hb(&T,b);ovr(&T);}sub(&T,0,&B,u);for(int y=0;y<B.V;y++)for(int m=0;m<4;m++)put(&F,&B,u,y,m);compute(&B,O,Lp,G);
      int y=(int)(R()*B.V),m=is%4,li=4*y+m;Q t={0,0,0,0},t0=B.U[li];for(int n=0;n<4;n++)if(n!=m){double k=(m==0||n==0)?kE:kM;int yd=B.f[4*y+m],q=B.g[4*y+n];
        t=add(t,sc(k,mm(mm(B.U[4*yd+n],cj(B.U[4*B.f[4*y+n]+m])),cj(B.U[4*y+n]))));t=add(t,sc(k,mm(mm(cj(B.U[4*B.f[4*q+m]+n]),cj(B.U[4*q+m])),B.U[4*q+n])));}
      Q t1=hbq(t),dq=mm(cj(t0),t1);double s=sqrt(dq.x*dq.x+dq.y*dq.y+dq.z*dq.z),a=atan2(s,dq.w);V3 X={a*dq.x/s,a*dq.y/s,a*dq.z/s};double I=0,E=0; /* geodesic t0 exp(tau X) */
      for(int j=0;j<5;j++){B.U[li]=mm(t0,ex((V3){x5[j]*X.x,x5[j]*X.y,x5[j]*X.z}));put(&F,&B,u,y,m);for(int i=0;i<40;i++)flu(&F,&B,&B,u,b,0,0);double bs[10]={0},ms=0,vs=0;
        for(int k=0;k<10;k++){memset(GA,0,nl*sizeof(V3));for(int i=0;i<nsw/10;i++)flu(&F,&B,&B,u,b,0,GA);bs[k]=(GA[li].x*X.x+GA[li].y*X.y+GA[li].z*X.z)/(nsw/10);ms+=bs[k]/10;}
        for(int k=0;k<10;k++)vs+=(bs[k]-ms)*(bs[k]-ms)/90;I+=w5[j]*ms;E+=w5[j]*w5[j]*vs;}
      B.U[li]=t1;compute(&B,O2,Lp,G);printf("L %d %.4f %.6f %.6f",m,a,I,sqrt(E));for(int i=0;i<NT;i++)printf(" %.9g",O2[i]-O[i]);printf("\n");fflush(stdout);}
    printf("RESULT\n");}
  return 0;}
