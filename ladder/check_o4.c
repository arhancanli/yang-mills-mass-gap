/* 2D O(4) model, weight exp(b sum s.s'), heat bath + overrelaxation. P(T;b)=2logZ(T x 2T)-logZ(2T x 2T) by integration in b.
   Rung: P(2T;b) - P(T;b-d). One program, statistical errors, not proof.  cc -O3 check_o4.c -lm ; ./a.out */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[4]; static inline uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline double U(void){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return ((r>>11)+0.5)*0x1.0p-53;}
static double x[256][4];
static void hb(double *v,const double*h,double b){ /* density exp(b h.v) on S^3 */
  double k=b*sqrt(h[0]*h[0]+h[1]*h[1]+h[2]*h[2]+h[3]*h[3]),c;
  if(k<1e-9){c=0; double u; do{u=2*U()-1;}while(U()>sqrt(1-u*u)); c=u;}
  else if(k<1.5){ do{ c=1+log(U()*(1-exp(-2*k))+exp(-2*k))/k; }while(U()>sqrt(fmax(0,1-c*c))); }
  else { double d; do{ double r1=-log(U())/k,r2=-log(U())/k,co=cos(2*M_PI*U()); d=r1+r2*co*co; double r=U(); if(r*r<=1-d/2) break;}while(1); c=1-d; }
  double n[4],nn=sqrt(h[0]*h[0]+h[1]*h[1]+h[2]*h[2]+h[3]*h[3]); if(nn<1e-12){n[0]=1;n[1]=n[2]=n[3]=0;} else for(int i=0;i<4;i++) n[i]=h[i]/nn;
  double g[4],dp,m; do{ do{ m=0; for(int i=0;i<4;i++){g[i]=2*U()-1;m+=g[i]*g[i];} }while(m>1||m<1e-6);
    dp=0; for(int i=0;i<4;i++)dp+=g[i]*n[i]; m=0; for(int i=0;i<4;i++){g[i]-=dp*n[i];m+=g[i]*g[i];} }while(m<1e-8);
  double r=sqrt(fmax(0,1-c*c)/m); for(int i=0;i<4;i++) v[i]=c*n[i]+r*g[i]; }
static double E(int a,int l,double b,int sw,double*err){ /* mean of sum over links s.s' */
  int V=a*l; for(int i=0;i<V;i++){double z[4]={0,0,0,0}; hb(x[i],z,1);} 
  double B=0,B2=0; int nb=20,th=sw/10+200;
  for(int q=-1;q<nb;q++){ int m=q<0?th:sw/nb; double acc=0;
    for(int t=0;t<m;t++){ for(int pass=0;pass<3;pass++) for(int i=0;i<a;i++)for(int j=0;j<l;j++){
        double h[4]={0,0,0,0}; int o=i*l+j; int nbs[4]={((i+1)%a)*l+j,((i+a-1)%a)*l+j,i*l+(j+1)%l,i*l+(j+l-1)%l};
        for(int k=0;k<4;k++) if(nbs[k]!=o) for(int c=0;c<4;c++)h[c]+=x[nbs[k]][c];
        if(pass==0) hb(x[o],h,b); else { double n2=0,d=0; for(int c=0;c<4;c++){n2+=h[c]*h[c];d+=h[c]*x[o][c];} if(n2>1e-12) for(int c=0;c<4;c++) x[o][c]=2*d/n2*h[c]-x[o][c]; } }
      double e=0; for(int i=0;i<a;i++)for(int j=0;j<l;j++){int o=i*l+j,p=((i+1)%a)*l+j,r=i*l+(j+1)%l; for(int c=0;c<4;c++)e+=x[o][c]*(x[p][c]+x[r][c]);} acc+=e; }
    if(q>=0){acc/=m;B+=acc;B2+=acc*acc;} }
  B/=nb; *err=sqrt(fmax(0,B2/nb-B*B)/(nb-1)); return B; }
int main(void){ s[0]=11;s[1]=22;s[2]=33;s[3]=44; for(int i=0;i<99;i++)U();
  /* check: two sites 1x2 : links: self (2x1), double bond; E exact at b via Bessel I2/I1 of 2b */
  double er,e=E(1,2,0.8,4000000,&er); double k=1.6,i1=0,i2=0,t1=k/2,t2=k*k/8; for(int m=0;m<30;m++){i1+=t1;i2+=t2;t1*=k*k/4/((m+1)*(m+2.));t2*=k*k/4/((m+1)*(m+3.));}
  printf("check 1x2: E=%.5f(%.5f) exact %.5f\n",e,er,2+2*i2/i1);
  double step=0.15; int nK=21; double dP[3][22],eP[3][22],P[3][22],vP[3][22]; int sw[3]={240000,120000,60000};
  for(int q=0;q<3;q++){int T=1<<q; P[q][0]=0;vP[q][0]=0; for(int k=0;k<nK;k++){double b=k*step,e1,e2,a=E(T,2*T,b,sw[q],&e1),c=E(2*T,2*T,b,sw[q],&e2);
      dP[q][k]=2*a-c; eP[q][k]=sqrt(4*e1*e1+e2*e2);} 
    if(1){ dP[q][0]=(T==1)?dP[q][0]:0; }
    for(int k=1;k<nK;k++){ P[q][k]=P[q][k-1]+step*(dP[q][k]+dP[q][k-1])/2; vP[q][k]=vP[q][k-1]+step*step*eP[q][k]*eP[q][k]; } 
    printf("T=%d dP/db:",T); for(int k=0;k<nK;k+=2)printf(" %.3f(%.3f)",dP[q][k],eP[q][k]); printf("\n   P:"); for(int k=0;k<nK;k+=2)printf(" %.3f",P[q][k]); printf("\n   b dP/db at b=3: %.3f (limit 3/2)\n",3.0*dP[q][20]); }
  double c1=1/M_PI,ds[4]={0.668*c1*M_LN2,c1*M_LN2,1.6*c1*M_LN2,4.0*c1*M_LN2}; const char*nm[4]={"kappa=0.668 c1","kappa=c1","kappa=1.6 c1 (false at large T; NOT visible here)","PLANTED kappa=4 c1"};
  for(int z=0;z<4;z++) for(int q=0;q<2;q++){ printf("%s d=%.4f rung T=%d->%d, P(2T;b)-P(T;b-d) at b=0.6(1.2 if planted) in steps 0.6:",nm[z],ds[z],1<<q,2<<q);
     for(int k=(z==3?8:4);k<nK;k+=4){ double b=k*step-ds[z]; int j=(int)(b/step); double f=b/step-j; double p=P[q][j]+f*step*(dP[q][j]*(1-f/2)+dP[q][j+1]*f/2); printf(" %+.3f(%.3f)",P[q+1][k]-p,sqrt(vP[q+1][k]+vP[q][k])); } printf("\n"); }
  return 0; }
