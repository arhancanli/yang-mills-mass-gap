"""Final job list (replaces mk_exact, mk4, mk5 after the change of the quadrature).  python -I mk6.py <workdir> <dir>   writes <workdir>/j6.txt"""
import sys,zlib; sys.dont_write_bytecode=True; sys.path.insert(0,sys.argv[2])
from an import unodes
W=sys.argv[1]; x,w=unodes(); J=[]
def seed(t): return zlib.crc32(t.encode())%1000003
def g(tag,coef,box,td,total):
    for i,s in enumerate(x): J.append(f'{tag}_u{i} pbox2 terms.tab {coef} {box} {td} {s:.10f} 1 300 {total*w[i]:.1f} 50 {seed(tag+"u"+str(i))}')
def side(tag,box,td,b,sec):
    open(f'{W}/w{b}.txt','w').write(f'plaq^1:- {b}\nplaq^1:a {b}\n')
    for s in (0,1): J.append(f'{tag}_{b}_s{s} pbox2 terms.tab w{b}.txt {box} {td} {s} 1 400 {sec} 50 {seed(tag+str(b)+str(s))}')
B='4 4 4 4'; B3='6 6 6 6'; F4='8 8 8 8'; P='plaq^1:-+plaq^1:a'; RE='rect^1:-+rect^1:L+rect^1:S'
g('VW2_1.9','w1.9.txt',B,0,100)
g('RC_2.3_m1','k_C2.3_m1.txt',B,0,40); g('RC_2.3_4','k_C2.3_4.txt',B,0,50)
side('C',F4,0,2.3,25)
g('RC_2.3_16','k_C2.3_16.txt',B,0,90); g('RC_2.3_43','k_C2.3_43.txt',B,0,180)
for b in (2.2,2.25,2.35): side('C',F4,0,b,25)
J.append(f'M4_2.3 matchw C 2.3 m4 {P} {RE} twist^1:-+twist^1:a cop:-+cop:a+cop:h')
for n,t in ((1,20),(2,20),('m2',30),(8,60)): g(f'RC_2.3_{n}',f'k_C2.3_{n}.txt',B,0,t)
for b in (2.4,2.5,2.15,2.1): side('C',F4,0,b,25)
g('RC_2.3_m4','k_C2.3_m4.txt',B,0,50)
for n,t in ((16,90),(43,180),('m1',30),(4,40)): g(f'RC_2.5_{n}',f'k_C2.5_{n}.txt',B,0,t)
for n,t in ((16,150),(43,200),('m1',30),(4,50)): g(f'RC_2.1_{n}',f'k_C2.1_{n}.txt',B,0,t)
for n,t in ((4,60),(16,120),(43,200),(2,40)): g(f'RI_2.3_{n}',f'k_F2.3_{n}.txt',B,0,t)
for b in (2.5,2.4,2.45,2.35): side('C3','12 12 12 12',0,b,40)
for n,t in (('m1',25),(4,40),(16,150),(43,250)): g(f'RC3_2.5_{n}',f'k_C2.5_{n}.txt',B3,0,t)
if __name__=='__main__': open(W+'/j6.txt','w').write('\n'.join(J)+'\n')
