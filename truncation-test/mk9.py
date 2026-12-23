"""Last part of the runs, in order of importance.  python -I mk9.py <workdir> <dir>   writes <workdir>/j7.txt"""
import sys; sys.dont_write_bytecode=True; sys.path.insert(0,sys.argv[2])
import mk6; from mk6 import *
J.clear()
for n,t in ((4,50),(16,100)): g(f'RI_2.3_{n}',f'k_F2.3_{n}.txt',B,0,t)
for b in (2.5,2.4): side('C3','12 12 12 12',0,b,30)
g('RI_2.3_43','k_F2.3_43.txt',B,0,160)
for b in ('2.3','2.5'):
    for s in (0,1): J.append(f'RC_{b}_43_s{s} pbox2 terms.tab k_C{b}_43.txt 4 4 4 4 0 {s} 1 300 30 50 {seed(f"sl{b}43{s}")}')
for b in (2.45,2.35): side('C3','12 12 12 12',0,b,30)
g('RC3_2.5_16','k_C2.5_16.txt',B3,0,120)
g('RC_2.1_m1','k_C2.1_m1.txt',B,0,30)
g('RC3_2.5_43','k_C2.5_43.txt',B3,0,200)
J.append('H_F2.3_16 block H terms.tab 4 4 4 4 k_F2.3_16.txt 120 800 9 0.07 20 516'); J.append('HS_F2.3_16_s1 pbox2 terms.tab k_F2.3_16.txt 4 4 4 4 0 1 1 300 15 50 717')
for b in (2.3,2.25,2.4):
    for s in (0,1): J.append(f'C_{b}_s{s}r pbox2 terms.tab w{b}.txt {F4} 0 {s} 1 400 40 50 {seed(f"rep{b}{s}")}')
open(W+'/j7.txt','w').write('\n'.join(J)+'\n')
