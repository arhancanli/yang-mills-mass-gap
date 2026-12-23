/* 2D O(4), weight exp(beta sum s.s'), P(T)=int_0^beta (2<E>_{T x 2T}-<E>_{2T x 2T}) dbeta', E=sum s.s'. Heat bath, Simpson-free: Gauss-Legendre 12 nodes. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static unsigned long long s0=88172645463325252ULL,s1=1234567;
static double rnd(){unsigned long long a=s0,b=s1;s0=b;a^=a<<23;s1=a^b^(a>>17)^(b>>26);return ((s1+b)>>11)*(1.0/9007199254740992.0);}
static double S[4096][4];
static double run(int A,int B,double beta,int nt,int nm,double*err){int V=A*B;for(int i=0;i<V;i++){S[i][0]=1;S[i][1]=S[i][2]=S[i][3]=0;}double bn[20]={0};
 for(int it=0;it<nt+nm;it++){for(int i=0;i<V;i++){int x=i%A,y=i/A;int n[4]={(x+1)%A+A*y,(x+A-1)%A+A*y,x+A*((y+1)%B),x+A*((y+B-1)%B)};double h[4]={0,0,0,0};for(int j=0;j<4;j++)for(int a=0;a<4;a++)h[a]+=beta*S[n[j]][a];
   double k=sqrt(h[0]*h[0]+h[1]*h[1]+h[2]*h[2]+h[3]*h[3])+1e-300,X;
   if(k>1){double d,u;do{double c=cos(2*M_PI*rnd());d=-(log(1-rnd())+c*c*log(1-rnd()))/k;u=rnd();}while(u*u>1-0.5*d);X=1-d;}else do X=2*rnd()-1;while(rnd()>sqrt(1-X*X)*exp(k*(X-1)));
   double g[4],p=0;double r2;do{r2=0;for(int a=0;a<4;a++){g[a]=2*rnd()-1;r2+=g[a]*g[a];}}while(r2>1||r2<1e-4);for(int a=0;a<4;a++)p+=g[a]*h[a]/k;double q=0;for(int a=0;a<4;a++){g[a]-=p*h[a]/k;q+=g[a]*g[a];}q=sqrt(fmax(0,1-X*X)/q);for(int a=0;a<4;a++)S[i][a]=X*h[a]/k+q*g[a];}
  if(it>=nt){double E=0;for(int i=0;i<V;i++){int x=i%A,y=i/A;int u=(x+1)%A+A*y,w=x+A*((y+1)%B);for(int a=0;a<4;a++)E+=S[i][a]*(S[u][a]+S[w][a]);}bn[(it-nt)*20/nm]+=E*20/nm;}}
 double m=0,v=0;for(int j=0;j<20;j++){m+=bn[j]/20;v+=bn[j]*bn[j]/20;}*err=sqrt(fmax(0,v-m*m)/19);return m;}
int main(int c,char**v){double xg[6]={0.1252334085114689,0.3678314989981802,0.5873179542866175,0.7699026741943047,0.9041172563704749,0.9815606342467192},wg[6]={0.2491470458134028,0.2334925365383548,0.2031674267230659,0.1600783285433462,0.1069393259953184,0.0471753363865118};
 for(int q=1;q<c;q+=2){double b=atof(v[q]);int T=atoi(v[q+1]);double P=0,e2=0;int nm=24000000/(T*T);if(nm>1500000)nm=1500000; if(T>=4)nm=250000;
  for(int i=0;i<12;i++){int j=i<6?i:i-6;double x=(1+(i<6?-xg[j]:xg[j]))/2*b,w=wg[j]/2*b,e1,e3;double a=run(T,2*T,x,nm/20,nm,&e1),d=run(2*T,2*T,x,nm/20,nm/2,&e3);P+=w*(2*a-d);e2+=w*w*(4*e1*e1+e3*e3);}
  printf("MC beta=%g T=%d P=%.4f(%.4f)\n",b,T,P,sqrt(e2));fflush(stdout);}}
