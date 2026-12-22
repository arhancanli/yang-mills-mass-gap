# Compares the output of mc2.c (files given on the command line, b = 0.85) with the bounds of cert2.py. Evidence only.
import sys,math,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import cert2 as c; from flint import arb as A
f=c.fl; b=A('0.85'); D={}
for F in sys.argv[1:]:
    for L in open(F):
        n=L.split()[0]; v=[tuple(map(float,x.strip(')').split('('))) for x in L.split()[1:]]; D.setdefault(n,[]).append(v)
R={n:[(sum(r[k][0] for r in v)/len(v), math.sqrt(sum(r[k][1]**2 for r in v))/len(v)) for k in range(9)] for n,v in D.items()}
W=c.Corr(b); T=c.Corr(2*b); pre=f((c.U(2*b)[1]/c.U(b)[1]**2)**24); S=W.S
print('Z by twist (MC, class k: lower, upper):')
cls={0:0,1:1,2:1,4:1,3:2,5:2,6:2,7:3}
for k in range(8):
    kk=cls[k]; m=[1]*kk+[0]*(3-kk); ori=[(m[i],*[m[l] for l in range(3) if l!=i]) for i in range(3)]
    up=min(f(S[o[0]].Z(o[1],o[2])[1]) for o in ori); lo=max(f(S[o[0]].Z(o[1],o[2])[0]) for o in ori); pl=[S[o[0]].plaq(o[1],o[2]) for o in ori]
    print(k,'%.5f(%.5f)'%R['Z'][k],'[%.5f, %.5f]'%(lo,up),'plaq',' '.join('%.4f(%.4f)'%R[p][k] for p in('plaq_xy','plaq_xz','plaq_yz')),'bounds',' '.join('[%.4f,%.4f]'%(f(x),f(y)) for x,y in pl))
print('G: MC %.1f(%.1f) bound %.1f'%(*R['Z'][8],pre*f(T.zu)))
mp={'pp':'pp','p1':'p1','p2':'p2','LL':'LL','adj_xz':'ad','dia':'dg','X':'X','in_':'in_','pr':'pr','aa':'aa','par':'par','DD':'DD','ab':'ab','aD':'aD','XX':'XX','X1':'X1','X2':'X2','cr':'cr','aX':'aX','aY':'aY','DX':'DX','DY':'DY'}
bad=0
for n,k in mp.items():
    mx=max(range(8),key=lambda j:abs(R[n][j][0])); v,e=R[n][mx]; bd=f(getattr(W,k)); g=R[n][8]; flag='' if abs(v)<=bd+3*e else ' VIOLATION'; bad+=bool(flag); s='%-7s MC max|.| %.4f(%.4f) bound %.4f%s'%(n,abs(v),e,bd,flag)
    if k in('LL','pp','aa','DD','XX','cr'): s+='   with W^2: MC %.1f(%.1f) bound %.1f'%(*g,pre*f(getattr(T,k)))
    print(s)
print('adj strings, plane twisted: adj_xz at m=2: %.4f(%.4f), adj_xy at m=1: %.4f(%.4f), bound %.4f'%(*R['adj_xz'][2],*R['adj_xy'][1],f(W.at)))
for n in('bent','corner','joined','fused'): print(n,' '.join('%.4f(%.4f)'%R[n][k] for k in range(8)))
print('violations',bad)
