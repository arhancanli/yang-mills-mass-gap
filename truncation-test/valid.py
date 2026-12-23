"""Validation: 2D exact values, Wilson T = 2 against evidence/run_a.log."""
import sys; sys.path.insert(0,sys.argv[2]); sys.dont_write_bytecode=True
from an import *; W=sys.argv[1]
th=(np.arange(20000)+.5)*np.pi/20000
def P2d(f,T,L):
    w=np.exp(f(np.cos(th))); a=np.array([(w*np.sin((n+1)*th)*np.sin(th)).mean()/(n+1) for n in range(40)]); a/=a[0]; return 2*np.log((a**(T*L)).sum())-np.log((a**(2*T*L)).sum())
for t,f in (('d1',lambda c:3*c),('d2',lambda c:2*c+.8*c**2-.3*c**3)): print('2D 2x4',t,'exact %.5f'%P2d(f,2,4),'measured %.5f(%.5f)'%glue(W,'V2d'+t,5)[:2],glue(W,'V2d'+t,5)[2:])
P={b:glue(W,f'VW2_{b}',5) for b in (1.75,1.9)}
for b in P: s=slope(W,f'VW2_{b}'); print('Wilson 4D T=2 b=%s P=%.4f(%.4f)'%(b,*P[b][:2]),P[b][2:],'dP/db=%.3f(%.3f) neff %s %s'%(s[0]/b*1,s[1]/b,s[2]['neff'],s[3]['neff']))
# evidence: dP/db table, log-interpolated
b=np.array([1.5,1.6,1.75,1.9]); y=np.array([.7749,1.6442,5.5466,21.3943]); g=np.linspace(1.5,1.9,401); c=np.polyfit(b,np.log(y),3); v=np.exp(np.polyval(c,g)); I=lambda a,z:np.trapezoid(v[(g>=a-1e-9)&(g<=z+1e-9)],dx=g[1]-g[0])
print('evidence dP/db 5.547(121), 21.394(173); integral 1.75..1.9 = %.4f; 1.5..1.9 %.4f'%(I(1.75,1.9),I(1.5,1.9)),'ours difference %.4f(%.4f)'%(P[1.9][0]-P[1.75][0],np.hypot(P[1.9][1],P[1.75][1])))
