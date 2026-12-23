"""P of the lists against P of the exact block theory; difference in P, in log P and as a shift of the fine coupling b.
shift = b_eq - b with P_exact(b_eq) = P_list.  Negative: the list looks more strongly coupled than the truth, P too small.
python -I compare.py <workdir> <dir>"""
import sys,os,warnings; sys.dont_write_bytecode=True; sys.path.insert(0,sys.argv[2]); warnings.filterwarnings('ignore')
from an import *; from exact import Exact; W=sys.argv[1]
E=Exact(W,'VW2'); print('check: Wilson T=2, P(1.9) from slopes %.3f(%.3f), from regluing %.3f(%.3f)'%(*E.at(1.9),*glueu(W,'VW2_1.9')[:2]))
SET=[('complete step, T = 2 (fine 4x8^3, 8^4)','C','RC','C',(2.1,2.3,2.5)),('complete step, T = 3 (fine 6x12^3, 12^4)','C3','RC3','C',(2.5,)),('one sub-step, time = blocked direction, T = 2 (fine 4x4^3, 8x4^3)','I','RI','F',(2.3,))]
for name,fam,ref,kind,bs in SET:
    try: X=Exact(W,fam)
    except Exception as e: print('==',name,': not ready',type(e).__name__,e); continue
    print(f'== {name}\n   dP/db '+' '.join(f'{b}:{p:.2f}({e:.2f})[{n:.0f}]' for b,p,e,n in X.sl))
    for b in bs:
        if b>X.g[-1]+1e-9: continue
        pe=X.at(b); sl=X.dat(b); print(f' b={b}  P_exact {pe[0]:.3f}({pe[1]:.3f}) [pchip {X.at(b,1)[0]:.3f}]  slope {sl[0]:.2f}({sl[1]:.2f})')
        for n in ('1','m1','m2','m4','2','4','8','16','43'):
            try: g=glueu(W,f'{ref}_{b}_{n}')
            except FileNotFoundError: continue
            i=X.inv(*g[:2]); i2=X.inv(*g[:2],k=1); print(f'   list {n:>3s}: P={g[0]:.3f}({g[1]:.3f})  diff {g[0]-pe[0]:+.3f}({np.hypot(g[1],pe[1]):.3f})  ln ratio {np.log(max(g[0],1e-3)/pe[0]):+.2f}  shift {i[0]-b:+.4f}({i[1]:.4f}) [pchip {i2[0]-b:+.4f}; outside {i[2]:.2f}]  samples {sum(g[3])}')
for t in ('C2.3','C2.5'):
    for n in (4,16,43):
        try: s=slope(W,f'R{t[0]}_{t[1:]}_{n}')
        except FileNotFoundError: continue
        nm=[l.split()[0] for l in open(f'{W}/k_{t}_{n}.txt')]; r=np.array([256*(s[2]['O'][a][0]-s[3]['O'][a][0]) for a in nm]); J=np.load(f'{W}/jk_{t}_{n}.npy'); d=(J-J.mean(0))@r
        print(f'coefficients {t} n={n}: error of P from the errors of the coefficients {np.sqrt((len(d)-1)*d.var()):.3f}; dP/dlam={s[0]:.2f}({s[1]:.2f})')
