/* Integer polynomials for the lower bound of psi. Cubes with base >= 0 (lexicographic, x4 most significant) that are, or share a plaquette with, one of the four cubes of base 0.
   Output: number of even sets (= boundaries of sets of cubes) by size, with all cubes (A) and without the four roots (B). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 U;
int pc[256][6],np=0,M=0;U m[64];
int plq(int*b,int i,int j){int k[6]={b[0],b[1],b[2],b[3],i,j};for(int q=0;q<np;q++){int e=1;for(int a=0;a<6;a++)e&=pc[q][a]==k[a];if(e)return q;}for(int a=0;a<6;a++)pc[np][a]=k[a];return np++;}
U faces(int*b,int o){int d[3],n=0;for(int i=0;i<4;i++)if(i!=o)d[n++]=i;U r=0;for(int a=0;a<3;a++){int i=d[(a+1)%3],j=d[(a+2)%3];if(i>j){int t=i;i=j;j=t;}int c[4]={b[0],b[1],b[2],b[3]};r|=(U)1<<plq(c,i,j);c[d[a]]++;r|=(U)1<<plq(c,i,j);}return r;}
int ge(int*b){for(int i=3;i>=0;i--){if(b[i]>0)return 1;if(b[i]<0)return 0;}return 1;}
static long c[2][129];
int main(){int z[4]={0,0,0,0};for(int o=0;o<4;o++)m[M++]=faces(z,o);int nr=np;int b[4];
 for(b[0]=-2;b[0]<3;b[0]++)for(b[1]=-2;b[1]<3;b[1]++)for(b[2]=-2;b[2]<3;b[2]++)for(b[3]=-2;b[3]<3;b[3]++)if(ge(b)&&(b[0]||b[1]||b[2]||b[3]))for(int o=0;o<4;o++){int s=np;U f=faces(b,o);int sh=0;for(int q=0;q<nr;q++)sh+=(int)((f>>q)&1);if(sh)m[M++]=f;else np=s;}
 for(int pass=0;pass<2;pass++){int lo=pass?4:0,n=M-lo;U r[64];int rk=0;for(int i=lo;i<M;i++){U x=m[i];for(int k=0;k<rk;k++){U y=x^r[k];if(y<x)x=y;}if(x)r[rk++]=x;}
  U cur=0;c[pass][0]++;for(uint64_t g=1;g<(1ULL<<n);g++){cur^=m[lo+__builtin_ctzll(g)];c[pass][__builtin_popcountll((uint64_t)cur)+__builtin_popcountll((uint64_t)(cur>>64))]++;}
  printf("%s cubes %d plaquettes %d null %d :",pass?"B":"A",n,np,n-rk);for(int k=0;k<129;k++)if(c[pass][k])printf(" %d:%ld",k,c[pass][k]>>(n-rk));printf("\n");}}
