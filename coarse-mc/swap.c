// Estimator E1. For a reading z = u(x)+noise of coarse variables u (precision t), k_z(x,y)=sqrt(w(z|x))k(x,y)sqrt(w(z|y)):
//   P - D_t = -2 log E_z exp(-P_z/2),  z drawn from a slice of the torus of time side L,  P_z = 2 log Tr k_z - log ||k_z||_2^2.
// P_z = int_0^1 b<S'-S>_{lam,z} dlam, both slices 0 and L carrying the SAME z. types=0: P itself.
// usage: swap ds n L b types R RV nz ntherm nmeas nodes seed mask plant blk
#include "lat.h"
#define MP 4096
typedef struct{int len,l[8],sg[8],acc,nc;double w;} Path;
static Path pa[MP];static int np_=0,na=0;static double tt[1024];static int at[1024];static double uu[2][1024],zz[1024];
static int *lp[2048],nlp[2048];
static void addlink(Path*p,int*v,int i,int s){if(s>0){p->l[p->len]=*v*ds+i;p->sg[p->len++]=1;*v=up[*v][i];}else{*v=dn[*v][i];p->l[p->len]=*v*ds+i;p->sg[p->len++]=-1;}}
static int co(int v,int i){int p[3]={1,n,n*n};return (v/p[i])%n;}
static void build(int types,int B){int nb=n/B;
 if((types&1)&&ds>1){int no=ds*(ds-1)/2;int nB=1;for(int i=0;i<ds;i++)nB*=nb;for(int v=0;v<V;v++)for(int i=0;i<ds;i++)for(int j=i+1;j<ds;j++){int o=orn(i,j);if(!ws[v][o])continue;int X=0,m=1;for(int k=0;k<ds;k++){X+=m*(co(v,k)/B);m*=nb;}
   Path*p=&pa[np_++];memset(p,0,sizeof*p);int w=v;addlink(p,&w,i,1);addlink(p,&w,j,1);addlink(p,&w,i,-1);addlink(p,&w,j,-1);p->acc=na+X*no+o;p->nc=1;p->w=1;at[p->acc]=0;}na+=nB*no;}
 if(types&2){int nB=1;for(int i=1;i<ds;i++)nB*=nb;for(int i=0;i<ds;i++)for(int v=0;v<V;v++)if(co(v,i)==0){int X=0,m=1;for(int k=0;k<ds;k++)if(k!=i){X+=m*(co(v,k)/B);m*=nb;}
   Path*p=&pa[np_++];memset(p,0,sizeof*p);int w=v;for(int q=0;q<n;q++)addlink(p,&w,i,1);p->acc=na+i*nB+X;p->nc=1;p->w=1;at[p->acc]=1;}na+=ds*nB;}
 if(types&4){ // covariant block links of side 2: average over the 4 parallel 2-link paths, transported to the block corner
  for(int v=0;v<V;v++){int ok=1;for(int k=0;k<ds;k++)if(co(v,k)%2)ok=0;if(!ok)continue;for(int i=0;i<ds;i++){int j=(i+1)%3,k=(i+2)%3;int T[5][2]={{-1,-1},{j,-1},{k,-1},{j,k},{k,j}};double wg[5]={.25,.25,.25,.125,.125};
   for(int q=0;q<5;q++){Path*p=&pa[np_++];memset(p,0,sizeof*p);int w=v;for(int r=0;r<2;r++)if(T[q][r]>=0)addlink(p,&w,T[q][r],1);addlink(p,&w,i,1);addlink(p,&w,i,1);for(int r=1;r>=0;r--)if(T[q][r]>=0)addlink(p,&w,T[q][r],-1);p->acc=na;p->nc=4;p->w=wg[q];}
   for(int c=0;c<4;c++)at[na+c]=2;na+=4;}}}
 for(int l=0;l<V*ds;l++){lp[l]=malloc(4*64);nlp[l]=0;}for(int q=0;q<np_;q++)for(int r=0;r<pa[q].len;r++){int l=pa[q].l[r];lp[l][nlp[l]++]=q;}}
static Q pv(Path*p,int s){Q*S=U+s*V*ds;Q r=p->sg[0]>0?S[p->l[0]]:dg(S[p->l[0]]);for(int q=1;q<p->len;q++)r=mul(r,p->sg[q]>0?S[p->l[q]]:dg(S[p->l[q]]));return r;}
static void acc(double*u,Path*p,Q q,double s){double w=p->w*s;u[p->acc]+=w*q.a;if(p->nc==4){u[p->acc+1]+=w*q.x;u[p->acc+2]+=w*q.y;u[p->acc+3]+=w*q.z;}}
static void full(int s,double*u){memset(u,0,8*na);for(int q=0;q<np_;q++)acc(u,&pa[q],pv(&pa[q],s),1);}
static int rd=0,plant=0;static long tr,ac;
static void sweep(int or){for(int s=0;s<NS;s++){int r=rd&&((s==0)||(s==L&&plant!=1)),c=s?1:0;for(int l=0;l<V*ds;l++){int v=l/ds,i=l%ds;Q old=UU(s,v,i),nw=prop(stU(s,v,i),or,old);
   if(!r||!nlp[l]){UU(s,v,i)=nw;continue;}
   double u0[128];int ix[128],m=0;for(int q=0;q<nlp[l];q++){Path*p=&pa[lp[l][q]];for(int e=0;e<p->nc;e++){int x=p->acc+e,f=0;for(int y=0;y<m;y++)if(ix[y]==x)f=1;if(!f){ix[m]=x;u0[m++]=uu[c][x];}}}
   for(int q=0;q<nlp[l];q++)acc(uu[c],&pa[lp[l][q]],pv(&pa[lp[l][q]],s),-1);UU(s,v,i)=nw;for(int q=0;q<nlp[l];q++)acc(uu[c],&pa[lp[l][q]],pv(&pa[lp[l][q]],s),1);
   double d=0;for(int y=0;y<m;y++){double a=uu[c][ix[y]]-zz[ix[y]],e=u0[y]-zz[ix[y]];d+=-0.5*tt[ix[y]]*(a*a-e*e);}tr++;
   if(d<0&&U01()>exp(d)){UU(s,v,i)=old;for(int y=0;y<m;y++)uu[c][ix[y]]=u0[y];}else ac++;}}
 for(int l=0;l<NS;l++)for(int v=0;v<V;v++)GG(l,v)=prop(stG(l,v),or,GG(l,v));}
static void flip(void){if(rd)return;for(int i=0;i<ds;i++){if(U01()<.5)for(int s=0;s<NS;s++)for(int v=0;v<V;v++)if(co(v,i)==0){Q*q=&UU(s,v,i);q->a*=-1;q->x*=-1;q->y*=-1;q->z*=-1;}}}
int main(int c,char**a){if(c<16)return 1;ds=atoi(a[1]);n=atoi(a[2]);L=atoi(a[3]);b=atof(a[4]);int ty=atoi(a[5]);double R=atof(a[6]),RV=atof(a[7]);int nz=atoi(a[8]),nt=atoi(a[9]),nm=atoi(a[10]),nd=atoi(a[11]);int sd=atoi(a[12]),mask=atoi(a[13]);plant=atoi(a[14]);int B=atoi(a[15]);
 geom();if(mask){memset(ws,0,sizeof ws);memset(wt,0,sizeof wt);ws[0][0]=.3;wt[0][0]=wt[0][1]=wt[1][1]=wt[n][0]=2;}
 build(ty,B);seed(777);lam=1;
 if(ty){double m[3]={0},q[3]={0};long k=0;static double sa[1024],sq[1024];for(int t=0;t<2200;t++){sweep(0);sweep(1);if(t>=200)for(int s=0;s<2;s++){double u[1024];full(s*L,u);k++;for(int x=0;x<na;x++){sa[x]+=u[x];sq[x]+=u[x]*u[x];}}}
  for(int x=0;x<na;x++){int e=at[x];double va=sq[x]/k-(e==2?0:sa[x]/k*sa[x]/k);m[e]+=va;q[e]++;}for(int x=0;x<na;x++)tt[x]=(at[x]==2?RV:R)*q[at[x]]/m[at[x]];
  printf("# na=%d variances plaq %.5g poly %.5g V %.5g\n",na,q[0]?m[0]/q[0]:0,q[1]?m[1]/q[1]:0,q[2]?m[2]/q[2]:0);}
 seed(1000003ULL*sd+(uint64_t)(b*1e5)+ty);double xg[64],wg[64];for(int i=0;i<nd;i++){double x=cos(M_PI*(i+.75)/(nd+.5)),pp=1;for(int it=0;it<50;it++){double p0=1,p1=x;for(int k=2;k<=nd;k++){double p2=((2*k-1)*x*p1-(k-1)*p0)/k;p0=p1;p1=p2;}pp=nd*(x*p1-p0)/(x*x-1);x-=p1/pp;}xg[i]=(1+x)/2;wg[i]=1/((1-x*x)*pp*pp);}
 double SP=0,SE=0,SV=0,SS=0;double*fb=calloc(nd,8);
 for(int z=0;z<nz;z++){rd=0;lam=plant==2?0:1;for(int t=0;t<(z&&ty?60:300);t++){sweep(0);sweep(1);flip();}
  if(ty){full(0,uu[0]);for(int x=0;x<na;x++)zz[x]=uu[0][x]+gauss()/sqrt(tt[x]);if(plant!=2){memcpy(U+L*V*ds,U,sizeof(Q)*L*V*ds);memcpy(G+L*V,G,sizeof(Q)*L*V);}full(L,uu[1]);rd=1;}
  double P=0,E=0;for(int j=0;j<nd;j++){lam=xg[j];for(int t=0;t<nt;t++){sweep(0);sweep(1);}double bm[8]={0};int k=nm/8;for(int t=0;t<8*k;t++){sweep(0);sweep(1);if(t%5==0)flip();bm[t/k]+=integrand()/k;}
    double m=0,v=0;for(int q=0;q<8;q++)m+=bm[q]/8;for(int q=0;q<8;q++)v+=(bm[q]-m)*(bm[q]-m)/56;P+=wg[j]*m;E+=wg[j]*wg[j]*v;fb[j]+=m/nz;}
  double e=exp(-P/2-E/8);SP+=P;SS+=P*P;SV+=E;SE+=e;printf("z %d P_z %.5f err %.5f\n",z,P,sqrt(E));fflush(stdout);}
 printf("# nodes:");for(int j=0;j<nd;j++)printf(" %.3f:%.4f",xg[j],fb[j]);printf("\n");
 double mP=SP/nz,vP=nz>1?(SS/nz-mP*mP)*nz/(nz-1.):SV/nz;printf("RESULT ds %d n %d L %d b %.4f types %d R %g RV %g plant %d blk %d nz %d nmeas %d : meanP_z %.5f +- %.5f  -2logE %.5f  acc %.3f  sdz %.4f noise %.4f\n",ds,n,L,b,ty,R,RV,plant,B,nz,nm,mP,sqrt(vP/nz),-2*log(SE/nz),tr?(double)ac/tr:1,sqrt(fmax(0,vP-SV/nz)),sqrt(SV/nz));return 0;}
