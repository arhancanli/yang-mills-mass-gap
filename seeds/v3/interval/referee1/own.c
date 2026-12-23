/* Referee's own kernel: V[v][c][a] = sum over middle states D of E[v][D,c] * O[v][D,a], fixed point 2^-57 in 64 bit, products summed exactly in 128 bit integers.
   E and O are lists sorted by D (pE, pO = first entry of every D).  v = 0 base, 1 twist, 2 plaquette squared, 3 all signs +. */
#include <string.h>
void mul(long nD,const long*pE,const int*cE,const long long*vE,const long*pO,const int*aO,const long long*vO,long nc,long na,__int128*V){
  memset(V,0,sizeof(__int128)*4*nc*na);
  for(long D=0;D<nD;D++)for(long e=pE[D];e<pE[D+1];e++)for(long o=pO[D];o<pO[D+1];o++){size_t at=(size_t)cE[e]*na+aO[o];
    for(int v=0;v<4;v++)V[v*nc*na+at]+=(__int128)vE[4*e+v]*vO[2*o+(v==3)];}}
