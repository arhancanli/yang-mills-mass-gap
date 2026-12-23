/* Referee's own recursion for the growth argument (not taken from the Lean files' numbers).
   State: z = -log r, r = ratio of the two-level system with the same purity, at time s, valid for all
   transverse boxes with sides in [2L,2s].
   One longer side (2s -> at most 2s+2, v = 1+1/s), derived by hand:
     Z(s; m, w') = Z'(m; s, w')  and power sums:  log Z(s;m,w') <= (m/2s) log Z(s;2s,w')
     Z(2s; m, w') = Z(m; 2s, w')  (exchange of time and the long side)
     => pur(s;m,w') <= v pur(s;w) + v log(1+t(2s;w)) - log(1+t(m;w))
   variant A (as in Growth.lean):  phi(r') = (1+1/s) phi(r) + r^2 (1/s + 1 - r^(2/s))
   variant B (sharper, OVERLAP.md step 3): phi(r') = 2v log(1+r) - log(1+r^(2v))
   then one more unit of time: z -> z (s+1)/s.
   Usage: recursion P L sigmaMax variant  */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static double phi(double r){return 2*log1p(r)-log1p(r*r);}
static double dphi(double r){return 2*(1-r)/((1+r)*(1+r*r));}
static double inv(double p,double r){ for(int i=0;i<60;i++){double d=(phi(r)-p)/dphi(r); r-=d; if(fabs(d)<4e-16*r)break;} return r;}
int main(int c,char**a){
  double P=atof(a[1]); long L=atol(a[2]); double sm=atof(a[3]); int var=a[4][0]=='B';
  double r=inv(P,P/2), z=-log(r); double marks[]={1,2,3,5,8,14,25,50,100,200}; int k=0;
  printf("P=%g L=%ld variant %s r_L=%.7f z_L=%.6f\n",P,L,var?"B":"A",r,z);
  long smax=(long)(sm*L); double zmin=z; int bad=0;
  for(long s=L;s<=smax;s++){
    while(k<10 && s==(long)(marks[k]*L)){ if(L>=1000||marks[k]>=25) printf("  s=%gL z=%.6f r=%.6g\n",marks[k],z,exp(-z)); k++; }
    if(z>25){ /* r tiny: phi(r')=phi(r)(1+1/s) to relative 1e-10; c=3 exactly in the limit */
      double sg=(double)s/L; printf("  s=%.1fL z=%.5f  limit rate*L = %.6f (lost afterwards: 3/sigma)\n",sg,z,(z-3*(1+1.0/s))/sg); return 0; }
    for(int j=0;j<3;j++){
      double t2=exp(-2*z/s); if(2*t2>s*(1-t2)*(1+1e-12)) bad++;
      double tgt= var? 2*(1+1.0/s)*log1p(r)-log1p(pow(r,2*(1+1.0/s))) : (1+1.0/s)*phi(r)+r*r*(1.0/s-expm1(-2*z/s));
      double r2=inv(tgt,r); if(!(r2<1)||!(r2>0)){printf("  breaks at s=%ld\n",s);return 0;}
      r=r2; z=-log(r);
    }
    z*= (s+1.0)/s; r=exp(-z); if(z<zmin)zmin=z;
    if(z<0.3){printf("  FAILS: z falls to %.3f at s=%ld (side condition broken %d times)\n",z,s,bad);return 0;}
  }
  printf("  end s=%gL z=%.6f, smallest z %.6f, side condition broken %d times; z*L/s=%.6f\n",sm,z,zmin,bad,z*L/(double)smax);
  return 0;}
