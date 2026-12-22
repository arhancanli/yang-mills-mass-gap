# Writes ilayer.c from ../layer.c.  The changes, and nothing else:
#  1. 6j symbols: the alternating sum is an exact integer (128 bit, overflow is an error), then sqrt of a product of factorials; relative error < 40 units u = 2^-53.
#  2. majorant run (environment MAJ=1): every 6j symbol and weight is replaced by its absolute value and every sign by +.  Same loops, no cancellation.
#  3. face weights are read from the file WFILE (from ball arithmetic, rounded to nearest), not computed here.
#  4. F writes every admissible product entry with its majorant (no entry is dropped); V prints the largest number of terms of one row.
import os, sys
H = os.path.dirname(os.path.abspath(__file__)); s = open(os.path.join(H, '..', 'layer.c')).read()
def rep(a, b, n=1):
    global s
    assert s.count(a) == n, (s.count(a), a); s = s.replace(a, b)
i, j = s.index('static LD del('), s.index('#define DIM(k) ((k)+1)')
s = s[:i]+r'''static int AB; static double fd[35]; static long long bin[40][40];
static void die(const char*m){fprintf(stderr,"%s\n",m);exit(3);}
static void finit(void){U f=1;fd[0]=1;for(int i=1;i<=34;i++){f*=i;fd[i]=(double)f;}for(int n=0;n<40;n++){bin[n][0]=1;for(int k=1;k<40;k++)bin[n][k]=k>n?0:bin[n-1][k-1]+(k<=n-1?bin[n-1][k]:0);}}
static double del(int a,int b,int c){if((a+b+c)/2+1>34)die("factorial");return fd[(a+b-c)/2]*fd[(a-b+c)/2]*fd[(-a+b+c)/2]/fd[(a+b+c)/2+1];}
static double sixj(int a,int b,int c,int d,int e,int f){
  if(!tri(a,b,c)||!tri(a,e,f)||!tri(d,b,f)||!tri(d,e,c))return 0;
  int t1=(a+b+c)/2,t2=(a+e+f)/2,t3=(d+b+f)/2,t4=(d+e+c)/2,q1=(a+b+d+e)/2,q2=(b+c+e+f)/2,q3=(a+c+d+f)/2;
  int lo=t1;if(t2>lo)lo=t2;if(t3>lo)lo=t3;if(t4>lo)lo=t4;int hi=q1;if(q2<hi)hi=q2;if(q3<hi)hi=q3;if(hi+1>39||t1+1>34)die("6j range");
  __int128 s=0;for(int t=lo;t<=hi;t++){__int128 x=bin[t+1][t1+1];if(__builtin_mul_overflow(x,(__int128)bin[q1-t2][t-t2],&x)||__builtin_mul_overflow(x,(__int128)bin[q2-t3][t-t3],&x)||__builtin_mul_overflow(x,(__int128)bin[q3-t4][t-t4],&x)||__builtin_add_overflow(s,(t&1)?-x:x,&s))die("6j overflow");}
  double v=(double)s*fd[t1+1]/(fd[q1-t2]*fd[q2-t3]*fd[q3-t4])*sqrt(del(a,b,c)*del(a,e,f)*del(d,b,f)*del(d,e,c));return v;}
static double ninej2(int a,int b,int c,int d,int e,int f,int g,int h,int i,double*mj){*mj=0;
  if(!tri(a,b,c)||!tri(d,e,f)||!tri(g,h,i)||!tri(a,d,g)||!tri(b,e,h)||!tri(c,f,i))return 0;
  int lo=abs(a-i),hi=a+i;if(abs(d-h)>lo)lo=abs(d-h);if(d+h<hi)hi=d+h;if(abs(b-f)>lo)lo=abs(b-f);if(b+f<hi)hi=b+f;double s=0,m=0;if(hi-lo>62)die("9j range");
  for(int x=lo;x<=hi;x+=2){double y=(x+1)*sixj(a,d,g,h,i,x)*sixj(b,e,h,d,x,f)*sixj(c,f,i,x,a,b);s+=(x&1)?-y:y;m+=fabs(y);}
  *mj=m;return s;}
static double ninej(int a,int b,int c,int d,int e,int f,int g,int h,int i){double m,s=ninej2(a,b,c,d,e,f,g,h,i,&m);return AB?m:s;}
'''+s[j:]
rep('if(((k2+k3-jj+k1+k2-i+i+ii-Jx)/2)&1)v=-v;', 'if(!AB&&(((k2+k3-jj+k1+k2-i+i+ii-Jx)/2)&1))v=-v;')
rep('if(k0==1&&k1==1', 'if(!AB&&k0==1&&k1==1')
i, j = s.index('  LD I1=bes(1,b)'), s.index('#endif\n}\n/* states d'); s = s[:i]+r'''  (void)b;const char*e=getenv("WFILE");FILE*f=e?fopen(e,"rb"):0;if(!f)die("WFILE");for(int q=0;q<4;q++)for(int n=0;n<=NM;n++){double x;if(fread(&x,8,1,f)!=1)die("WFILE short");wt[q][n]=AB?fabs(x):x;}fclose(f);
'''+s[j:]
i, j = s.index('static LD bes('), s.index('static void weights('); s = s[:i]+s[j:]
# products: value and majorant
rep('MAT*s=xm(sizeof(MAT)+8*(size_t)(A.n*B.n*D.n+1));s->n=D.n;', 'size_t N=(size_t)A.n*B.n*D.n;MAT*s=xm(sizeof(MAT)+16*(N+1));s->n=D.n;')
i, j = s.index('    int j1=A.a[x],i1=A.b[x]'), s.index('#endif\n  }p=hget(&hF,key)'); s = s[:i]+r'''    int j1=A.a[x],i1=A.b[x],j2=B.a[y],i2=B.b[y],j=D.a[z],i=D.b[z];double v=0,m=0;
    if(tri(j1,j2,j)&&tri(i1,i2,i)){double p,q,r,v1=ninej2(a[0],a[1],j1,b[0],b[1],j2,d[0],d[1],j,&p),v2=ninej2(a[2],a[3],i1,b[2],b[3],i2,d[2],d[3],i,&q),v3=ninej2(j1,i1,J1,j2,i2,J2,j,i,J3,&r);
      double f=sqrt((double)(j1+1)*(j2+1)*(d[0]+1)*(d[1]+1))*sqrt((double)(i1+1)*(i2+1)*(d[2]+1)*(d[3]+1))*sqrt((double)(J1+1)*(J2+1)*(j+1)*(i+1))*sqrt((double)(J3+1)/((double)(J1+1)*(J2+1)));v=f*v1*v2*v3;m=f*p*q*r;}
    size_t at=(size_t)(x*B.n+y)*D.n+z;s->m[at]=v;s->m[N+at]=m;
'''+s[j:]
rep('double v=nr;for(int s=NS-1;s>=0&&v!=0;s--){', 'double v=nr,vm=nr;for(int s=NS-1;s>=0;s--){')
rep('v*=M[s]->m[(a*tb[s].n+b)*td[s].n+c];}', 'size_t at=(size_t)(a*tb[s].n+b)*td[s].n+c;v*=M[s]->m[at];vm*=M[s]->m[(size_t)ta[s].n*tb[s].n*td[s].n+at];}')
rep('if(fabs(v)>1e-15){', 'if(vm>0){'); rep('fwrite(&v,8,1,f);cnt++;', 'fwrite(&v,8,1,f);fwrite(&vm,8,1,f);cnt++;')
# tables
rep('fwrite(out,8,(size_t)8*nc*na,f);fclose(f);', 'size_t NN=(size_t)nc*na;if(AB){for(int q=0;q<8;q+=2)fwrite(out+q*NN,8,NN,f);}else fwrite(out,8,8*NN,f);fclose(f);long rm=0;{long*r=xm(8*(size_t)(nc+1));memset(r,0,8*(size_t)(nc+1));for(long e=0;e<nen;e++)if(++r[cc[e]]>rm)rm=r[cc[e]];}')
rep('%.2f s (even %.2f) %.2f GB\\n",EC', '%.2f s (even %.2f) %.2f GB maj %d rowmax %ld\\n",EC'); rep('t1,peak/1e9);', 't1,peak/1e9,AB,rm);')
rep('fac[0]=1;for(int i=1;i<200;i++)fac[i]=fac[i-1]*i;', 'finit();AB=getenv("MAJ")&&atoi(getenv("MAJ"));'); rep('static LD fac[200];\n', '')
s = s.replace('/* Layer tables for SU(2)', '/* GENERATED by mk_ilayer.py from ../layer.c: exact integer sums in the 6j symbols, majorant run (MAJ=1), weights from a file.\n   Layer tables for SU(2)', 1)
open(os.path.join(H, 'ilayer.c'), 'w').write(s); print('ilayer.c written, %d bytes' % len(s))
