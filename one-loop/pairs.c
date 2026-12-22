/* sum over ordered pairs of cubic monomials c_m c_m' C1[i,i'] C2[j,j'] C3[k,k'], used by prog_b.py. Compensated summation in 8 lanes; compile WITHOUT -ffast-math. */
#include <math.h>
#define ADD(s,e,x) { double t_=(s)+(x), z_=t_-(s); (e)+=((s)-(t_-z_))+((x)-z_); (s)=t_; }
double pairs(int n,int N,const int*i,const int*j,const int*k,const double*c,const double*A,const double*B,const double*C){
  double T=0,TE=0;
  for(int m=0;m<n;m++){ const double*a=A+(long)i[m]*N,*b=B+(long)j[m]*N,*d=C+(long)k[m]*N; double s[8]={0},e[8]={0}; int q=m+1;
    for(;q+8<=n;q+=8){ double x[8]; for(int r=0;r<8;r++) x[r]=c[q+r]*a[i[q+r]]*b[j[q+r]]*d[k[q+r]]; for(int r=0;r<8;r++) ADD(s[r],e[r],x[r]) }
    double S=0,E=0; for(;q<n;q++){ double x=c[q]*a[i[q]]*b[j[q]]*d[k[q]]; ADD(S,E,x) }
    for(int r=0;r<8;r++){ ADD(S,E,s[r]) E+=e[r]; }
    double y=2*c[m]*S; ADD(T,TE,y) TE+=2*c[m]*E; y=c[m]*c[m]*a[i[m]]*b[j[m]]*d[k[m]]; ADD(T,TE,y) }
  return T+TE; }
