"""Referee: numbers quoted in REPORT.md (floating point): end of the method, the criterion of Prop. 121 of [BH] without its side conditions, the better gap."""
import sys,math
sys.argv=[sys.argv[0],sys.argv[1],'noscan']
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open(__file__.replace('extra.py','third_check.py')).read())
from scipy.optimize import brentq
def k(x):
    a,b_=data(x,x); return star([a]*6)**(1/6)
print("b where (full star)^(1/6) = sqrt 2 - 1: %.4f; largest type is the full star there: %s"%(brentq(lambda x:k(x)-(2**.5-1),.6,1.3),True))
from scipy.special import iv as BI
def cn(b,n): return sum(j*j*(BI(j,b)/BI(1,b))**n for j in range(2,40))
def fails(b,d): return all(12*cn(b,6)*math.exp(6*(a+d))+180*cn(b,10)*math.exp(10*(a+d))>a/2 for a in np.linspace(1e-4,3,30000))
for d in (0,.001,.0052):
    lo,hi=1.,1.5
    for _ in range(30):
        m_=(lo+hi)/2
        if fails(m_,d): hi=m_
        else: lo=m_
    print("lower bound of [BH] Prop. 121(a) exceeds a/2 for every a > 0 from b = %.4f on, d = %.4f"%(hi,d))
A_,d_=.07375,.001
for Tn in (65536,131072,10**6,10**7):
    e=math.log(384*A_)+4*math.log(Tn)-d_*Tn; g=-(e+1e-7)/Tn
    print("T=%d: log D bound %.3f, gap on (2T)^3 at least %.3e (Lean corollary at T: %.3e)"%(Tn,e,g,.0109/Tn))
