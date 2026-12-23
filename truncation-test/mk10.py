import sys; sys.dont_write_bytecode=True; sys.path.insert(0,sys.argv[2])
import mk6; from mk6 import *
J.clear(); g('RC_2.1_16','k_C2.1_16.txt',B,0,90)
J.append('H_F2.3_16 block H terms.tab 4 4 4 4 k_F2.3_16.txt 80 450 9 0.07 15 516'); J.append('HS_F2.3_16_s1 pbox2 terms.tab k_F2.3_16.txt 4 4 4 4 0 1 1 300 8 50 717')
g('RC_2.1_4','k_C2.1_4.txt',B,0,30); g('RC_2.1_8','k_C2.1_8.txt',B,0,40)
open(W+'/j10.txt','w').write('\n'.join(J)+'\n')
