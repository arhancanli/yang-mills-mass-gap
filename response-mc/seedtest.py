"""Noise of two runs with the SAME seed at couplings 1.30 and 1.40 (T-box, T=2): correlation of bins of 400 cycles against the lag.  seedtest.py CODEDIR DATADIR"""
import sys; sys.path.insert(0,sys.argv[1]); from common import *
D=sys.argv[2];S=TERMS[0][1]
h=lambda k:int(re.search(r"therm (\d+)",open("%s/sc_%s"%(D,k)).readline()).group(1))
g=lambda k:(read("%s/sc_%s"%(D,k))[0]@S).reshape(-1,8)
def c(x,y,L): x,y=(x[L:],y) if L>=0 else (x,y[-L:]);n=min(len(x),len(y));return np.corrcoef(x[:n].ravel(),y[:n].ravel())[0,1]
for a,b in (("a700","b700"),("a701","b701")):
    x,y=g(a),g(b);print(a,b,"thermalisation cycles",h(a),h(b),"| correlation at lag -6..6:"," ".join("%.2f"%c(x,y,L) for L in range(-6,7)))
