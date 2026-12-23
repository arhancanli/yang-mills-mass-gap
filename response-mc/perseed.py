"""dP/db of every single run.  perseed.py CODEDIR DATADIR"""
import sys; sys.path.insert(0,sys.argv[1]); from common import *
S=TERMS[0][1]
for T in (2,3,4): print("T=%d: "%T+"  ".join("%s/s%d %.3f(%.3f)"%(p['bs'],p['seed'],S@p['R'],np.sqrt(S@p['C']@S)) for p in runs(sys.argv[2],T)))
