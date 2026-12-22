/* Referee: complete enumeration for Lemma 3 (a) and (b) on pieces of Z^4: ALL pairs (w_H even, w_I) are listed, core and components computed.
   piece 0: 2-skeleton of the 4-cube (24 plaquettes, 128 even sets). piece 1: four 3-cubes around one link, that link in all six plaquettes (22).
   piece 2: 2x2x1 block of 3-cubes (20).  Prints the constant C that the claim (a) really needs, against the C of the lemma,
   and sum over polymers through a link <= touching probability <= S.  usage: lemma3_full piece X Y */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
typedef uint32_t u32; typedef uint64_t u64;
typedef struct{int v[4],i,j;} Pl; Pl P[64]; int n; int lk[256][5],nl; u32 im[256],lm_dummy; u64 lm[64];
int link(int*v,int d){for(int k=0;k<nl;k++)if(!memcmp(lk[k],v,16)&&lk[k][4]==d)return k;memcpy(lk[nl],v,16);lk[nl][4]=d;return nl++;}
void addp(int*v,int i,int j){if(i>j){int t=i;i=j;j=t;}for(int k=0;k<n;k++)if(!memcmp(P[k].v,v,16)&&P[k].i==i&&P[k].j==j)return;
  memcpy(P[n].v,v,16);P[n].i=i;P[n].j=j;int a[4],b[4];memcpy(a,v,16);memcpy(b,v,16);a[i]++;b[j]++;
  int l[4]={link(v,i),link(a,j),link(b,i),link(v,j)};for(int k=0;k<4;k++){im[l[k]]|=1u<<n;lm[n]|=1ULL<<l[k];}n++;}
void cube(int a,int b,int c,int d,int i,int j,int k){int v[4]={a,b,c,d},dr[3]={i,j,k};for(int m=0;m<3;m++){int p=dr[m],q=dr[(m+1)%3],r=dr[(m+2)%3];
  addp(v,p,q);v[r]++;addp(v,p,q);v[r]--;}}
#define HS (1u<<22)
u64 *key;double*val;
void add(u64 k,double w){u64 h=(k*0x9E3779B97F4A7C15ULL)>>42;while(key[h]!=~0ULL&&key[h]!=k)h=(h+1)&(HS-1);key[h]=k;val[h]+=w;}
int main(int c,char**a){int piece=atoi(a[1]);double X=atof(a[2]),Y=atof(a[3]);
  if(piece==0)for(int m=0;m<4;m++)for(int s=0;s<2;s++){int v[4]={0};v[m]=s;int d[3],k=0;for(int i=0;i<4;i++)if(i!=m)d[k++]=i;cube(v[0],v[1],v[2],v[3],d[0],d[1],d[2]);}
  if(piece==1){cube(0,0,0,0,0,1,2);cube(0,-1,0,0,0,1,3);cube(0,0,-1,-1,0,2,3);cube(0,0,0,0,0,1,3);}
  if(piece==2)for(int x=0;x<2;x++)for(int y=0;y<2;y++)cube(x,y,0,0,0,1,2);
  key=malloc(8ULL*HS);val=calloc(HS,8);memset(key,255,8ULL*HS);
  int mx=0;for(int l=0;l<nl;l++)if(__builtin_popcount(im[l])>mx)mx=__builtin_popcount(im[l]);
  for(int p=0;p<n;p++)for(int q=0;q<p;q++)if(__builtin_popcountll(lm[p]&lm[q])>1){puts("two plaquettes share two links");return 1;}
  static u32 ev[1<<20];int ne=0;for(u32 H=0;H<(1u<<n);H++){int ok=1;for(int l=0;l<nl&&ok;l++)ok=!(__builtin_popcount(H&im[l])&1);if(ok)ev[ne++]=H;}
  double t=X/(1+Y),W=0,h=0,touch[256]={0},th[256]={0},Z=0;double px[33],py[33];px[0]=py[0]=1;for(int i=1;i<33;i++){px[i]=px[i-1]*X;py[i]=py[i-1]*Y;}
  for(int k=0;k<ne;k++){double w=pow(t,__builtin_popcount(ev[k]));W+=w;for(int l=0;l<nl;l++)if(ev[k]&im[l])th[l]+=w;}
  for(int l=0;l<nl;l++)if(th[l]/W>h)h=th[l]/W;
  u32 full=(1u<<n)-1;u64 cfg=0;
  for(int k=0;k<ne;k++){u32 H=ev[k],R=full&~H,I=R;for(;;){double w=px[__builtin_popcount(H)]*py[__builtin_popcount(I)];Z+=w;cfg++;
      u32 o=H|I;for(int ch=1;ch;){ch=0;for(int l=0;l<nl;l++){u32 x=o&im[l];if(x&&!(x&(x-1))){o&=~x;ch=1;}}}
      while(o){u32 q=o&-o;for(int g=1;g;){g=0;for(int l=0;l<nl;l++)if((q&im[l])&&(o&im[l]&~q)){q|=o&im[l];g=1;}}
        add((u64)(q&H)<<32|(q&I),w);for(int l=0;l<nl;l++)if(q&im[l])touch[l]+=w;o&=~q;}
      if(!I)break;I=(I-1)&R;}}
  double pi=Y/(1+Y),C=(1+Y)*fmax((1+Y)*(1+Y),pow(1-pi,-8*(h+5*pi)))/((1-h)*(1-h)),S=h+15*pi*pi*(3*h+125*pi*pi*pi);
  double need=0,wr=1e300,sum[256]={0},wl=1e300;int np=0,bad=0,badcount=0;u64 kb=0;
  for(u32 z=0;z<HS;z++)if(key[z]!=~0ULL){np++;u32 H=key[z]>>32,I=(u32)key[z],g=H|I;int a_=__builtin_popcount(H),b_=__builtin_popcount(I),s=a_+b_;double mu=val[z]/Z;
      double e=pow(px[a_]*py[b_]/mu,1.0/s);if(e>need){need=e;kb=key[z];}double b0=pow(X/C,a_)*pow(Y/C,b_);if(mu/b0<wr)wr=mu/b0;if(mu<b0*(1-1e-12))bad++;
      u64 E=0;for(int p=0;p<n;p++)if(g>>p&1)E|=lm[p];int N0=0,N1=0;for(int p=0;p<n;p++)if(!(g>>p&1)&&(lm[p]&E)){if(lm[p]&~E)N1++;else N0++;}
      int nE=__builtin_popcountll(E);if(4*N0+N1>8*s||nE>2*s)badcount++;
      double loc=px[a_]*py[b_]*pow(1+Y,-s-N0)*pow(1-pi,(h+5*pi)*N1)*pow(1-h,nE);if(mu/loc<wl)wl=mu/loc;
      for(int l=0;l<nl;l++)if(g&im[l])sum[l]+=b0;}
  double ms=0,mt=0;int o2=1;for(int l=0;l<nl;l++){if(sum[l]>ms)ms=sum[l];if(touch[l]/Z>mt)mt=touch[l]/Z;if(sum[l]>touch[l]/Z)o2=0;}
  printf("piece %d: %d plaquettes, max %d at a link, %d even sets, %llu configurations, %d polymers (H,I) | X=%.4f Y=%.4f h=%.5f\n",piece,n,mx,ne,(unsigned long long)cfg,np,X,Y,h);
  printf("  (a) violations %d; count 4N0+N1<=8|g| violations %d; C needed %.5f, C of the lemma %.5f; mu/(product before maximising) >= %.5f; needed at |H|=%d |I|=%d\n",bad,badcount,need,C,wl,__builtin_popcountll(kb>>32),__builtin_popcountll(kb&0xffffffffu));
  printf("  (b) sum over polymers at a link %.6f <= touching prob %.6f <= S %.6f : %s\n",ms,mt,S,o2&&mt<=S?"ok":"FAIL");
  printf("  planted C=1+Y (no price for neighbours): %s\n",need>1+Y?"violated, as it must be":"NOT detected");return 0;}
