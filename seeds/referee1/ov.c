/* Referee program 2 (from scratch): expectation values on the three-torus 2^3 at coupling b (weight prod exp((b/2) chi_1)).
   Loops are built from steps, random translation and permutation of the axes. usage: ov b sweeps seed ; prints name mean error */
#define main lat_main
#include "lat.c"
#undef main
static Q st(int*x,int m,int s,int f){ /* one step in direction m, sign s; f = 1 adds nothing, returns the link matrix */
  (void)f;Q g;if(s>0){g=U[x[0]][m];x[0]=nb[x[0]][m];}else{x[0]=pv[x[0]][m];g=inv(U[x[0]][m]);}return g;}
static Q path(int x,const int*m,const int*s,int n,const int*P){Q g={1,0,0,0};for(int i=0;i<n;i++)g=mul(g,st(&x,P[m[i]],s[i],1));return g;}
#define PATH(x,n,...) path(x,((int[][n]){__VA_ARGS__})[0],((int[][n]){__VA_ARGS__})[1],n,P)
#define tr(q) (2*(q).a)
enum{K_=26};static const char*nm[K_]={"half_p","Y2","chi2","adj","diag","bent","corner","pair","joined","fused","Lt","L2","p2","adj2","diag2","cross2","cross2far","chi2sq","t2","rho_cross","LLy","n_bent","n_joined","n_fused","Lt_far","L2t2"};
int main(int c,char**w){double b=atof(w[1]);long N=atol(w[2]);(void)c;D=3;V=8;S[0]=atol(w[3])*0x9E3779B97F4A7C15ULL+5;S[1]=S[0]*0xBF58476D1CE4E5B9ULL+1;S[2]=S[1]*0x94D049BB133111EBULL+3;S[3]=S[2]^S[0]>>7;for(int i=0;i<50;i++)rnd();
  for(int i=0;i<=20000;i++)RT[i]=ratio(i/1000.);for(int v=0;v<8;v++)for(int i=0;i<3;i++)nb[v][i]=pv[v][i]=v^(1<<i);
  for(int v=0;v<8;v++)for(int m=0;m<3;m++){Q o={1,0,0,0};U[v][m]=o;}
  static const int PM[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};double B1[K_]={0},T1[K_]={0},T2[K_]={0};long BL=N/50;int nn=0;const double q3=1/sqrt(3.);
  for(long it=-1000;it<N;it++){
    for(int v=0;v<8;v++)for(int m=0;m<3;m++){Q A={0,0,0,0};
      for(int n=0;n<3;n++)if(n!=m){Q t=mul(mul(U[nb[v][m]][n],inv(U[nb[v][n]][m])),inv(U[v][n]));int d=pv[v][n],g=nb[d][m];Q r=mul(mul(inv(U[g][n]),inv(U[d][m])),U[d][n]);A.a+=t.a+r.a;A.b+=t.b+r.b;A.c+=t.c+r.c;A.d+=t.d+r.d;}
      double k=sqrt(A.a*A.a+A.b*A.b+A.c*A.c+A.d*A.d),x0;Q W={A.a/k,A.b/k,A.c/k,A.d/k};k*=b;double lo=exp(-2*k);
      do{x0=1+log(lo+(1-lo)*rnd())/k;}while(rnd()>sqrt(fmax(0,1-x0*x0)));
      double r=sqrt(fmax(0,1-x0*x0)),ct=2*rnd()-1,s=sqrt(1-ct*ct),f=6.283185307179586*rnd();Q g={x0,r*s*cos(f),r*s*sin(f),r*ct};U[v][m]=mul(g,inv(W));
      if((it&1023)==0){Q*u=&U[v][m];double z=1/sqrt(u->a*u->a+u->b*u->b+u->c*u->c+u->d*u->d);u->a*=z;u->b*=z;u->c*=z;u->d*=z;}}
    if(it<0)continue;
    double Y=0;for(int v=0;v<8;v++)for(int n=1;n<3;n++)for(int m=0;m<n;m++)Y+=mul(mul(U[v][m],U[nb[v][m]][n]),inv(mul(U[v][n],U[nb[v][n]][m]))).a;
    double o[K_]={0};o[0]=Y/24;o[1]=Y*Y;const int C=3;
    for(int cc=0;cc<C;cc++){const int*P=PM[(int)(6*rnd())];int x=(int)(8*rnd()),y1=nb[x][P[1]],z1=nb[x][P[2]],yz=nb[y1][P[2]];
      Q a=PATH(x,2,{0,0},{1,1}),bb=PATH(y1,2,{0,0},{1,1});double La=tr(a),Lb=tr(bb),Lz=tr(PATH(z1,2,{0,0},{1,1})),Ld=tr(PATH(yz,2,{0,0},{1,1})),Ly=tr(PATH(x,2,{1,1},{1,1})),Lyf=tr(PATH(z1,2,{1,1},{1,1}));
      double p=tr(PATH(x,4,{0,1,0,1},{1,1,-1,-1})),t=tr(PATH(x,4,{0,1,0,1},{1,1,1,-1}));      /* t: flux in direction P0, contains the link (x,P0) and passes y1 */
      double be=tr(PATH(x,6,{0,1,0,2,1,2},{1,1,-1,1,-1,-1}));                                     /* plaquettes (0,1) and (1,2) glued along the link (x,P1) */
      double co=tr(PATH(x,6,{0,1,2,0,1,2},{1,1,1,-1,-1,-1}));
      double tz=tr(PATH(z1,4,{0,1,0,1},{1,1,1,-1}));
      Q h=U[x][P[1]],h2=mul(mul(h,bb),inv(h));double jo=4*q3*(a.b*h2.b+a.c*h2.c+a.d*h2.d);
      int xp=nb[x][P[0]];double pp=tr(PATH(xp,4,{0,1,0,1},{1,1,-1,-1}));                            /* the plaquette made of the links of La and t that are not common */
      double fu=2*q3*(La*t-0.5*pp),Lt2=Lz*t;
      double rc=La*La*Ly*Ly+0; Q ay=PATH(x,2,{1,1},{1,1});double dt=4*(a.b*ay.b+a.c*ay.c+a.d*ay.d);rc+=dt*dt/3;
      double v[K_]={0,0,La*La-1,La*Lb,La*Ld,be,co,La*tz,jo,fu,La*t,La*La,p*p,La*La*Lb*Lb,La*La*Ld*Ld,La*La*Ly*Ly,La*La*Lyf*Lyf,(La*La-1)*(La*La-1),t*t,rc,La*Ly,be*be,jo*jo,fu*fu,Lt2,La*La*t*t};
      for(int i=2;i<K_;i++)o[i]+=v[i]/C;}
    for(int i=0;i<K_;i++)B1[i]+=o[i];
    if((it+1)%BL==0){for(int i=0;i<K_;i++){double m=B1[i]/BL;T1[i]+=m;T2[i]+=m*m;B1[i]=0;}nn++;}}
  for(int i=0;i<K_;i++){double m=T1[i]/nn;printf("%-10s %.7f %.2e\n",nm[i],m,sqrt((T2[i]/nn-m*m)/(nn-1)));}return 0;}
