/* Second, independent enumeration of the label sets on the torus 2^D: depth-first search over the links, dimension of the
   invariants from weight counts (c_0 - c_2), bound on Sum_I |s_I|^2 by elimination of two-valent vertices.
   usage: enum D EMAX ; prints: class E a1..a6 states bound   (a_n = number of links with label n) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int D,EM,NV,NL,ea[24],eb[24],em[24],es[24],n[24],last[8],col[8]; 
typedef struct {int c,E,a[7];long long mu,su;} R; R tab[4000]; int nt=0;
static long inv(int*l,int k){ long c[64]={0},d[64]; int s=0,i,j,t; for(i=0;i<k;i++)s+=l[i]; if(s&1)return 0; c[0]=1; /* c[j]: number of up-spin choices with j downs */
  for(i=0;i<k;i++){memset(d,0,sizeof d);for(j=0;j<=s;j++)if(c[j])for(t=0;t<=l[i];t++)d[j+t]+=c[j];memcpy(c,d,sizeof c);} 
  return c[s/2]-(s>=2?c[s/2-1]:0);}
static void leaf(int E){ int v,l,k,a[24],b[24],p[24],m[24],ne=0; long mu=1; double dummy; (void)dummy;
  for(v=0;v<NV;v++){int q[6];k=0;for(l=0;l<NL;l++)if(n[l]&&(ea[l]==v||eb[l]==v))q[k++]=n[l]; if(k){long x=inv(q,k);if(!x)return;mu*=x;}}
  for(l=0;l<NL;l++)if(n[l]){a[ne]=ea[l];b[ne]=eb[l];p[ne]=1;m[ne]=n[l];ne++;}
  long long su=mu; int again=1;
  while(again){again=0; for(v=0;v<NV&&!again;v++){int h[12],cnt=0;for(k=0;k<ne;k++){if(a[k]==v)h[cnt++]=k;if(b[k]==v)h[cnt++]=k;if(cnt>4)break;}
      if(cnt!=2)continue; again=1; int x=h[0],y=h[1];
      if(x==y){su*=(long long)(m[x]+1)*(m[x]+1);ne--;a[x]=a[ne];b[x]=b[ne];p[x]=p[ne];m[x]=m[ne];}
      else{int u=a[x]==v?b[x]:a[x],w=a[y]==v?b[y]:a[y]; a[x]=u;b[x]=w;p[x]=(p[x]+p[y])&1; if(m[x]!=m[y]){fprintf(stderr,"label mismatch\n");exit(2);} ne--;a[y]=a[ne];b[y]=b[ne];p[y]=p[ne];m[y]=m[ne];}}}
  for(k=0;k<ne;k++){su*=m[k]+1; if(p[k]==0)su*=m[k]+1;}
  int fl[3]={0,0,0},c=0,A[7]={0}; for(l=0;l<NL;l++)if(n[l]){A[n[l]]++; if(es[l]==0)fl[em[l]]^=n[l]&1;} for(k=0;k<D;k++)c+=fl[k];
  for(k=0;k<nt;k++)if(tab[k].c==c&&tab[k].E==E&&!memcmp(tab[k].a,A,sizeof A))break;
  if(k==nt){tab[k].c=c;tab[k].E=E;memcpy(tab[k].a,A,sizeof A);tab[k].mu=tab[k].su=0;nt++;}
  tab[k].mu+=mu;tab[k].su+=su;}
static void go(int l,int E,int par){ int v; if(l==NL){leaf(E);return;}
  for(int x=0;E+x<=EM&&x<=6;x++){n[l]=x;int q=par;if(x&1)q^=(1<<ea[l])^(1<<eb[l]);int ok=1;for(v=0;v<NV;v++)if(last[v]==l&&(q>>v&1))ok=0;if(ok)go(l+1,E+x,q);} n[l]=0;}
int main(int c,char**w){D=atoi(w[1]);EM=atoi(w[2]);NV=1<<D;NL=0;for(int v=0;v<NV;v++)for(int m=0;m<D;m++){ea[NL]=v;eb[NL]=v^(1<<m);em[NL]=m;es[NL]=v>>m&1;last[v]=NL;NL++;}
  for(int l=0;l<NL;l++){if(last[ea[l]]<l)last[ea[l]]=l;if(last[eb[l]]<l)last[eb[l]]=l;}
  go(0,0,0);for(int k=0;k<nt;k++){printf("%d %d",tab[k].c,tab[k].E);for(int i=1;i<7;i++)printf(" %d",tab[k].a[i]);printf(" %lld %lld\n",tab[k].mu,tab[k].su);}return 0;}
