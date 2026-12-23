// Estimator E2 (small P). Torus of time side 2L. Slices h and h+L (h = ceil(L/2)) are frozen; then slice 0 and slice L are conditionally independent,
// so E[f(x)g(y)] = E[ mean_in f(x) * mean_in g(y) ] with noise ~ 1/(n_in sqrt(n_out)). Operators of ONE slice: at level 0 (links) and level 1 (m APE steps):
// 1x1 loops (planes), 2x2 loops (planes), straight closed loops. Written: inner means (float) of slices 0 and L per outer configuration; Sigma(p) and mean (double).
// Optional (ds=3): extra operators at level e: winding loops with one detour (4 sides, lengths 1..n-1, 3 directions) and 12 bent 6-link loops.
// usage: twolevel ds n L b nout nskip nin nlev apesteps seed outfile [e]
#include "lat.h"
static int no,nt,nl,ms,ex=-1;static inline Q ln(Q*W,int*w,int i,int sg){Q r;if(sg>0){r=W[*w*ds+i];*w=up[*w][i];}else{*w=dn[*w][i];r=dg(W[*w*ds+i]);}return r;}static Q*W,*W2;static double*F;
static void ops(int s){memcpy(W,U+s*V*ds,sizeof(Q)*V*ds);
 for(int lv=0;lv<nl;lv++){double*f=F+lv*(2*no+ds)*V;
  if(lv)for(int r=0;r<ms;r++){for(int v=0;v<V;v++)for(int i=0;i<ds;i++){Q S={0,0,0,0};for(int j=0;j<ds;j++)if(j!=i){int m=dn[v][j];add(&S,mul(W[v*ds+j],mul(W[up[v][j]*ds+i],dg(W[up[v][i]*ds+j]))),1);add(&S,mul(dg(W[m*ds+j]),mul(W[m*ds+i],W[up[m][i]*ds+j])),1);}
     Q t={0,0,0,0};add(&t,W[v*ds+i],.5);add(&t,S,.5/(2*(ds-1)));W2[v*ds+i]=nrm(t);}Q*x=W;W=W2;W2=x;}
  for(int i=0;i<ds;i++)for(int j=i+1;j<ds;j++){int o=orn(i,j);for(int v=0;v<V;v++){int vi=up[v][i],vj=up[v][j];
     f[o*V+v]=mul(mul(W[v*ds+i],W[vi*ds+j]),dg(mul(W[v*ds+j],W[vj*ds+i]))).a;
     int vii=up[vi][i],vjj=up[vj][j];Q A=mul(mul(W[v*ds+i],W[vi*ds+i]),mul(W[vii*ds+j],W[up[vii][j]*ds+j])),B=mul(mul(W[v*ds+j],W[vj*ds+j]),mul(W[vjj*ds+i],W[up[vjj][i]*ds+i]));f[(no+o)*V+v]=mul(A,dg(B)).a;}}
  int p[3]={1,n,n*n};for(int i=0;i<ds;i++)for(int v=0;v<V;v++)if((v/p[i])%n==0){Q q=W[v*ds+i];int w=v;for(int r=1;r<n;r++){w=up[w][i];q=mul(q,W[w*ds+i]);}w=v;for(int r=0;r<n;r++){f[(2*no+i)*V+w]=q.a;w=up[w][i];}}
  if(lv==ex){double*g=F+nl*9*V;for(int v=0;v<V;v++)for(int i=0;i<3;i++){Q suf[17];int pos[17];pos[0]=v;for(int r=0;r<n;r++)pos[r+1]=up[pos[r]][i];suf[n]=(Q){1,0,0,0};for(int r=n-1;r>=0;r--)suf[r]=mul(W[pos[r]*3+i],suf[r+1]);
    for(int d=0;d<4;d++){int j=(i+1+d/2)%3,sg=d%2?-1:1,w=v;Q q=ln(W,&w,j,sg);for(int l=1;l<n;l++){q=mul(q,ln(W,&w,i,1));int w2=w;Q e=mul(mul(q,ln(W,&w2,j,-sg)),suf[l]);g[((i*4+d)*(n-1)+l-1)*V+v]=e.a;}}
    for(int d=0;d<4;d++){int j=(i+1)%3,k=(i+2)%3,sj=d%2?-1:1,sk=d/2?-1:1,w=v;Q q=ln(W,&w,j,sj);q=mul(q,ln(W,&w,i,1));q=mul(q,ln(W,&w,j,-sj));q=mul(q,ln(W,&w,k,sk));q=mul(q,ln(W,&w,i,-1));q=mul(q,ln(W,&w,k,-sk));g[(12*(n-1)+i*4+d)*V+v]=q.a;}}}
 }}
static double*re,*im,*SR,*SI,*mn,cc[16],sn[16];static long ns;
static void dft(double*f,double*a,double*c){double x[16],y[16];for(int v=0;v<V;v++){a[v]=f[v]/sqrt(V);c[v]=0;}int st=1;for(int d=0;d<ds;d++){for(int v=0;v<V;v++)if((v/st)%n==0){for(int k=0;k<n;k++){x[k]=y[k]=0;for(int r=0;r<n;r++){int q=(k*r)%n;double A=a[v+r*st],B=c[v+r*st];x[k]+=A*cc[q]+B*sn[q];y[k]+=B*cc[q]-A*sn[q];}}for(int k=0;k<n;k++){a[v+k*st]=x[k];c[v+k*st]=y[k];}}st*=n;}}
static void sig(void){for(int t=0;t<nt;t++)dft(F+t*V,re+t*V,im+t*V);ns++;for(int t=0;t<nt;t++){mn[t]+=re[t*V];for(int u=0;u<nt;u++)for(int p=0;p<V;p++){double a=re[t*V+p],c=im[t*V+p],d=re[u*V+p],e=im[u*V+p];SR[(t*nt+u)*V+p]+=a*d+c*e;SI[(t*nt+u)*V+p]+=c*d-a*e;}}}
static void cyc(int f){int h=(L+1)/2;for(int or=0;or<2;or++){for(int s=0;s<NS;s++){if(f&&(s==h||s==h+L))continue;for(int l=0;l<V*ds;l++)UU(s,l/ds,l%ds)=prop(stU(s,l/ds,l%ds),or,UU(s,l/ds,l%ds));}for(int l=0;l<NS;l++)for(int v=0;v<V;v++)GG(l,v)=prop(stG(l,v),or,GG(l,v));}}
int main(int c,char**a){if(c<12)return 1;ds=atoi(a[1]);n=atoi(a[2]);L=atoi(a[3]);b=atof(a[4]);int nout=atoi(a[5]),nskip=atoi(a[6]),nin=atoi(a[7]);nl=atoi(a[8]);ms=atoi(a[9]);geom();lam=0;seed(5000011ULL*atoi(a[10])+(uint64_t)(b*1e5)+n);
 no=ds*(ds-1)/2;if(c>12)ex=atoi(a[12]);nt=nl*(2*no+ds)+(ex>=0?12*(n-1)+12:0);W=malloc(sizeof(Q)*V*ds);W2=malloc(sizeof(Q)*V*ds);F=calloc(nt*V,8);re=calloc(nt*V,8);im=calloc(nt*V,8);SR=calloc((size_t)nt*nt*V,8);SI=calloc((size_t)nt*nt*V,8);mn=calloc(nt,8);
 for(int k=0;k<n;k++){cc[k]=cos(2*M_PI*k/n);sn[k]=sin(2*M_PI*k/n);}
 FILE*o=fopen(a[11],"wb");int hd[8]={ds,n,L,nout,nin,nl,nt,V};fwrite(hd,4,8,o);float*fl=malloc(4*nt*V);
 for(int t=0;t<300;t++)cyc(0);
 for(int q=0;q<nout;q++){for(int t=0;t<nskip;t++)cyc(0);double*M[2];M[0]=calloc(nt*V,8);M[1]=calloc(nt*V,8);for(int t=0;t<10;t++)cyc(1);
  for(int t=0;t<nin;t++){cyc(1);for(int e=0;e<2;e++){ops(e*L);if(t%(ex>=0?40:20)==0)sig();for(int k=0;k<nt*V;k++)M[e][k]+=F[k]/nin;}}
  for(int e=0;e<2;e++){for(int k=0;k<nt*V;k++)fl[k]=M[e][k];fwrite(fl,4,nt*V,o);free(M[e]);}}
 for(size_t k=0;k<(size_t)nt*nt*V;k++){SR[k]/=ns;SI[k]/=ns;}for(int t=0;t<nt;t++)mn[t]/=ns;fwrite(SR,8,(size_t)nt*nt*V,o);fwrite(SI,8,(size_t)nt*nt*V,o);fwrite(mn,8,nt,o);fclose(o);printf("done n %d L %d b %.3f nout %d nin %d\n",n,L,b,nout,nin);return 0;}
