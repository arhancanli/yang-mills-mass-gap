/* Program A. Maximum over closed site types G in {0,h,i}^24 (h-part even) of 4 A(G)/|G|. Every open corner whose two links both carry h gets the merged label m.
   A(G) = (eta/16) sum over 16 orthants of log K - (n_h log t + n_i log pi)/4 (log pi_d for an i-corner whose two links carry h) + tau/2 + d log(r+)/2
          + aH (open h-h corners, links joined by h-corners at this site) + aD (open h-h corners, not joined) + aX (open corners with a link without h) + beta (half corners)
   input: log t, log pi, log pi_d, aH, aD, aX, beta, P, log r+, eta, then 4096 numbers log K (corner order 01 02 03 12 13 23, base 4; labels 0, 1=h, 2=i, 3=m) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
double lK[4096],td[9][5];int p3[13];
int main(int ac,char**av){double lt,lpi,lpd,aH,aD,aX,be,P,lr,eta;if(scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",&lt,&lpi,&lpd,&aH,&aD,&aX,&be,&P,&lr,&eta)!=10)return 1;for(int i=0;i<4096;i++)if(scanf("%lf",lK+i)!=1)return 1;for(int i=0;i<4096;i++)lK[i]*=eta/16;
 p3[0]=1;for(int i=1;i<13;i++)p3[i]=3*p3[i-1];
 for(int d=0;d<9;d++)for(int o=0;o<5;o++){double pr=d*(d-1)/2-o,nF=6*d-pr,m=fmin(fmin(3*d,nF/2),8);td[d][o]=-.5*log(1-m*P)+be*(6*d-2*pr)+.5*d*lr;}
 int ci[12][2],n=0,cx[6][6];for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)if(a/2!=b/2){ci[n][0]=a;ci[n][1]=b;cx[a][b]=cx[b][a]=n++;}
 int sg[48][12],ns=0,pp[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
 for(int q=0;q<6;q++)for(int s=0;s<8;s++,ns++)for(int k=0;k<12;k++){int a=ci[k][0],b=ci[k][1];sg[ns][k]=cx[2*pp[q][a/2]+((a&1)^(s>>(a/2)&1))][2*pp[q][b/2]+((b&1)^(s>>(b/2)&1))];}
 static int xd[729][6],xh[729],xi[729],xn[729];static int gr[64][64],gn[64];
 for(int x=0;x<729;x++){xh[x]=xi[x]=0;for(int l=0;l<6;l++){xd[x][l]=x/p3[l]%3;if(xd[x][l]==1)xh[x]|=1<<l;if(xd[x][l]==2)xi[x]|=1<<l;}xn[x]=__builtin_popcount(xh[x]|xi[x]);
  if(__builtin_popcount(xh[x])%2==0&&xn[x]!=1)gr[xh[x]][gn[xh[x]]++]=x;}
 static int opn[64][2];/*pairs(F) helper: popcounts*/
 double best[25];char bs[25][120];for(int i=0;i<25;i++)best[i]=-1e9;long cnt=0;
 for(int I=0;I<531441;I++){int d[12];for(int k=0;k<12;k++)d[k]=I/p3[k]%3;int can=1;for(int s=0;s<48&&can;s++){int J=0;for(int k=0;k<12;k++)J+=d[sg[s][k]]*p3[k];if(J<I)can=0;}if(!can)continue;
  int h2[6]={0},i2[6]={0},nh=0,ni=0;for(int k=0;k<12;k++){if(d[k]==1){h2[ci[k][0]]++;h2[ci[k][1]]++;nh++;}if(d[k]==2){i2[ci[k][0]]++;i2[ci[k][1]]++;ni++;}}
  int hp=0,ih=0,ia=0;for(int l=0;l<6;l++){hp|=(h2[l]&1)<<l;ih|=(h2[l]>0)<<l;ia|=(h2[l]+i2[l]>0)<<l;}
  for(int hx=0;hx<64;hx++){if(__builtin_popcount(hx)%2)continue;int hy=hx^hp;if(__builtin_popcount(hy)%2||hy<hx)continue;int FH=ih|hx|hy;
   int e[12],mH=0,mD=0,iH=0;
   /* components of the graph of h-corners on the eight links; 6 = +0, 7 = -0 */
   int cp[8];for(int l=0;l<8;l++)cp[l]=l;
   #define JOIN(a,b) {int u_=cp[a],v_=cp[b];if(u_!=v_)for(int z_=0;z_<8;z_++)if(cp[z_]==v_)cp[z_]=u_;}
   for(int k=0;k<12;k++)if(d[k]==1)JOIN(ci[k][0],ci[k][1]);for(int l=0;l<6;l++){if(hx>>l&1)JOIN(6,l);if(hy>>l&1)JOIN(7,l);}
   for(int k=0;k<12;k++){e[k]=d[k];if((FH>>ci[k][0]&1)&&(FH>>ci[k][1]&1)){if(!d[k]){e[k]=3;mH++;mD+=cp[ci[k][0]]!=cp[ci[k][1]];}else iH+=d[k]==2;}}
   int difx=0,dify=0;for(int l=0;l<6;l++){difx|=(cp[6]!=cp[l])<<l;dify|=(cp[7]!=cp[l])<<l;}
   double ab[2][64];for(int side=0;side<2;side++){int hh=side?hy:hx;for(int q=0;q<gn[hh];q++){int x=gr[hh][q];double T=0;for(int s=0;s<8;s++){int l1=s&1,l2=2+(s>>1&1),l3=4+(s>>2&1);
      #define L(l) (xd[x][l]?xd[x][l]:(hh&&(FH>>l&1))?3:0)
      T+=lK[L(l1)+4*L(l2)+16*L(l3)+64*e[cx[l1][l2]]+256*e[cx[l1][l3]]+1024*e[cx[l2][l3]]];}ab[side][q]=T;}}
   for(int q=0;q<gn[hx];q++)for(int r=(hx==hy?q:0);r<gn[hy];r++){int x=gr[hx][q],y=gr[hy][r];int ax=xh[x]|xi[x],ay=xh[y]|xi[y],F=ia|ax|ay,N=nh+ni+xn[x]+xn[y];if(!N)continue;
    int ok=1;for(int l=0;l<6&&ok;l++)if(F>>l&1&&h2[l]+i2[l]+(ax>>l&1)+(ay>>l&1)<2)ok=0;if(!ok)continue;
    int dd=__builtin_popcount(F)+(ax>0)+(ay>0),op=((F&3)==3)+((F&12)==12)+((F&48)==48)+(ax&&ay);
    int ox=hx?FH&~ax:0,oy=hy?FH&~ay:0,mm=mH+__builtin_popcount(ox)+__builtin_popcount(oy),dm=mD+__builtin_popcount(ox&difx)+__builtin_popcount(oy&dify),ih=iH+(hx?__builtin_popcount(FH&xi[x]):0)+(hy?__builtin_popcount(FH&xi[y]):0);int open=dd*(dd-1)/2-op-N;
    int NH=nh+__builtin_popcount(hx)+__builtin_popcount(hy),NI=N-NH;
    double A=ab[0][q]+ab[1][r]-(NH*lt+(NI-ih)*lpi+ih*lpd)/4+td[dd][op]+aH*(mm-dm)+aD*dm+aX*(open-mm);double R=4*A/N;cnt++;
    if(R>best[N]){best[N]=R;sprintf(bs[N],"nh=%d ni=%d d=%d m=%d,%d open=%d I=%d x=%d y=%d",NH,NI,dd,mm,dm,open,I,x,y);}}}}
 double m=-1e9;for(int i=0;i<25;i++)if(best[i]>m)m=best[i];printf("LOGRHO %.12f types %ld\n",m,cnt);if(ac>1)for(int i=0;i<25;i++)if(best[i]>-1e8)printf("%d %.5f %s\n",i,exp(best[i]),bs[i]);}
