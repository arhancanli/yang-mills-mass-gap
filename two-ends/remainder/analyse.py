"""All tables of REMAINDER.md from the output of run.sh.   python -I analyse.py <directory with the runs>"""
import sys,os,glob
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.dont_write_bytecode=True
from fit import *
from scipy.optimize import linprog
W=sys.argv[1].rstrip('/')+'/'
GF=['G_2.3_0.out','G_10_0.out','G_2.3_8.out','G_2.3_32.out','G_4_32.out','G_20_0.out','G_40_0.out']
print('\n=== 1. one sub-step, list of 43: rms force remainder against the number of terms'); 
print('phi_n = rms force remainder / rms force; n = 2 (plaquettes E, M) then greedy')
for kr in ('0','4','8','16'):
  for b in ('2.3','3','4','6','10'):
    try: r=read(W+f'F_{b}_{kr}.out')
    except Exception as e: continue
    m=means(r); N=r.names; idx,path=greedy(m,[0,5],range(r.n),r.n)
    ns=[2,3,4,6,8,10,15,20,30,43]
    v,e=jack(r,lambda m:np.array([reg(m,idx[:n])[1] for n in ns]+[m['q'][0]])); q=v[-1]
    f=np.sqrt(np.maximum(v[:-1],0)/q); fe=e[:-1]/q/2/np.maximum(f,1e-3)
    print(f'kr={kr} b={b} q={q:.2f} '+' '.join(f'{n}:{x:.4f}({y*1e4:.0f})' for n,x,y in zip(ns,f,fe)))
    print('   order',' '.join(N[i] for i in idx[2:12]),' plaq SD-REG diff/err', np.round((sd(m,[0,5])-reg(m,[0,5])[0])/jack(r,lambda m:sd(m,[0,5]))[1],1))

print('\n=== 2. planted lists; second list of 74 terms, second seeds, larger gap between the two halves')
small=open(W+'terms.tab').read().split('\n')[1:44]
r=read(W+'H_pl.out'); m=means(r); N=r.names; K={a:float(b) for a,b in (l.split() for l in open(W+'pl.txt'))}; idx=[N.index(x) for x in K]
v,e=jack(r,lambda m:sd(m,idx)); print('PLANTED',r.tail); print(' true',list(K.values())); print(' SD  ',np.round(v,3),'\n err ',np.round(e,3),' chi2/9 %.2f'%np.mean(((v-np.array(list(K.values())))/e)**2))
al=[N.index(x) for x in small]; v,e=jack(r,lambda m:sd(m,al)); tr=np.array([K.get(x,0) for x in small]); print(' wrong/over list of 43 (3 planted terms not in it): phi',*jack(r,lambda m:np.sqrt(reg(m,al)[1]/m['q'][0])))
for w in (['plaq^1:-','plaq^1:a'],['plaq^2:-','plaq^2:a','rect^1:-'],['twist^1:-','orth','sq22^1:-','par:-']):
    i=[N.index(x) for x in w]; print(' list',w,'phi',*np.round(jack(r,lambda m:np.sqrt(reg(m,i)[1]/m['q'][0])),4))
for f in GF:
    r=read(W+f); m=means(r); N=r.names; a=[N.index(x) for x in small]; al=list(range(r.n)); q=m['q'][0]
    p=[N.index('plaq^1:-'),N.index('plaq^1:a')]; idx,_=greedy(m,p,range(r.n),r.n)
    ns=[2,3,4,6,8,10,15,20,30,50]
    g=lambda m:np.sqrt(np.maximum(np.array([reg(m,s)[1] for s in [p,a,al]+[idx[:n] for n in ns]])/m['q'][0],1e-9))
    v,e=jack(r,g); print(f,len(r.bins),'bins q=%.2f'%q,'phi: plaq %.4f(%.0f) list43 %.4f(%.0f) list%d %.4f(%.0f)'%(v[0],e[0]*1e4,v[1],e[1]*1e4,r.n,v[2],e[2]*1e4)); print('   greedy',' '.join('%d:%.4f'%z for z in zip(ns,v[3:]))); print('   ',' '.join(N[i] for i in idx[2:14]))

print('\n=== 3. coefficients of the 43-term fit')
rows={}
fs=[('0','2.3'),('0','4'),('0','10'),('16','2.3'),('16','4'),('8','2.3'),('8','10')]
for kr,b in fs:
    r=read(W+f'F_{b}_{kr}.out'); al=list(range(r.n)); v,e=jack(r,lambda m:reg(m,al)[0]); m=means(r); s=np.abs(v)*np.sqrt(np.diag(m['M'])/m['q'][0]); rows[kr,b]=(v,e,s); N=r.names
print('coefficient (weight = |k| rms grad / rms force) ; columns kr,b =',fs)
for i in range(len(N)): print('%-10s'%N[i],' '.join('%7.3f(%.3f)'%(rows[f][0][i],rows[f][2][i]) for f in fs))

print('\n=== 4. one block link moved: exact change of the log density against the lists')
for b in ('2.3','10'):
    X=np.array([l.split()[1:] for l in open(W+f'L_{b}.out') if l.startswith('L ')],float); r=read(W+f'F_{b}_0.out'); m=means(r); idx,_=greedy(m,[0,5],range(r.n),17)
    d,e,dO=X[:,2],X[:,3],X[:,4:]
    print('b',b,'moves',len(X),'rms angle %.3f'%np.sqrt(np.mean(X[:,1]**2)),'rms change of log density %.3f'%np.sqrt(np.mean(d**2)),'error %.3f'%np.sqrt(np.mean(e**2)))
    for s in (idx[:2],idx[:4],idx[:8],idx[:16],list(range(r.n))):
        k,q=reg(m,s); R=d-dO[:,s]@k; v=np.mean(R**2)-np.mean(e**2); print('  n=%2d rms change of R %.3f +- %.3f, max %.2f, estimate sqrt3 phi = %.3f'%(len(s),np.sqrt(max(v,0)),np.std(R**2)/np.sqrt(len(R))/2/np.sqrt(max(v,1e-4)),abs(R).max(),np.sqrt(3*q/m['q'][0])))

print('\n=== 5. complete step, Schwinger-Dyson only (lower bounds for the remainder)')
def merge(r):    # one coefficient per shape (all orientations together)
    sh=[x.split(':')[0] for x in r.names]; u=list(dict.fromkeys(sh)); S=np.array([[float(a==b) for b in u] for a in sh]); 
    for b in r.bins: b['M']=S.T@b['M']@S
    for k in 'LABO':
        for b in r.bins: b[k]=b[k]@S
    r.names=u; r.n=len(u); return r
def p(m,i): k=sd(m,i); return -k@m['L'][i]
def full(r,tag):
    N=r.names; m=means(r); al=list(range(r.n)); st=[i for i in al if N[i].startswith('plaq^1')]; idx=list(st)
    while len(idx)<min(r.n,20): idx.append(max((p(m,idx+[c]),c) for c in al if c not in idx)[1])
    ns=[len(st)]+[n for n in (2,3,4,6,8,12,16) if n>len(st) and n<r.n]
    f=lambda m:np.array([1-p(m,idx[:n])/p(m,al) for n in ns]+[p(m,al)]); v,e=jack(r,f)
    print(tag,'force^2 seen by %d terms %.2f(%.2f)'%(r.n,v[-1],e[-1]),' sqrt(1-p_n/p_all):',' '.join('%d:%.3f(%.0f)'%(n,np.sqrt(max(x,0)),1e3*y/2/np.sqrt(max(x,1e-4))) for n,x,y in zip(ns,v,e)))
    s=idx[:8]; k,ke=jack(r,lambda m:sd(m,s)); print('     ',' '.join('%s=%.3f(%.0f)'%(N[i],a,1e3*c) for i,a,c in zip(s,k,ke)))
for kr in ('0','8'):
    for b in ('2.3','4','10'):
        try: full(read(W+f'C_{b}_{kr}.out'),f'complete b={b} kr={kr} 43t'); full(merge(read(W+f'C_{b}_{kr}.out')),'      merged')
        except Exception as ex: print(b,kr,ex)

print('\n=== 6. effect on long-distance observables, block box 4^4, b = 2.3; lists of matched.py (expectations of the listed terms matched)')
def ob(r):
    N=r.names; f=lambda m:np.array([m['P'][1:].mean(),m['P'][0],m['O'][N.index('plaq^1:-')]/3,m['O'][N.index('plaq^1:a')]/3,m['O'][N.index('sq22^1:-')]/3,m['O'][N.index('sq22^1:a')]/3]); return jack(r,f)
for k,t in ((0,'h23'),(8,'n23')):
    a,b,c=[ob(read(W+f'X_{x}_{k}.out')) for x in ('2.2','2.3','2.4')]; d=(c[0]-a[0])/0.2; de=np.hypot(c[1],a[1])/0.2
    print('kernel',k,'columns: L^2 spatial, L^2 dir 0, plaq M, plaq E, 2x2 M, 2x2 E'); print(' exact',b[0].round(4),b[1].round(4)); print(' d/db ',d.round(3),de.round(3))
    for n in (2,4,8):
        try: r=read(W+f'm_{t}_{n}_3.out'); v,e=ob(r)
        except Exception: continue
        if not r.bins: continue
        print(' list %2d'%n,v.round(4),e.round(4),' shift of b:',((v-b[0])/d).round(3),'+-',(np.hypot(e,b[1])/d).round(3))

print('\n   the same with least-squares coefficients')
def ob(r):
    N=r.names; f=lambda m:np.array([m['P'][1:].mean(),m['P'][0],m['O'][N.index('plaq^1:-')]/3,m['O'][N.index('plaq^1:a')]/3,m['O'][N.index('sq22^1:-')]/3,m['O'][N.index('sq22^1:a')]/3]); return jack(r,f)
for k,t in ((0,'h23'),(8,'n23')):
    a,b,c=[ob(read(W+f'X_{x}_{k}.out')) for x in ('2.2','2.3','2.4')]; d=(c[0]-a[0])/0.2; de=np.hypot(c[1],a[1])/0.2
    print('kernel',k,'columns: L^2 spatial, L^2 dir 0, plaq M, plaq E, 2x2 M, 2x2 E'); print(' exact',b[0].round(4),b[1].round(4)); print(' d/db ',d.round(3),de.round(3))
    for n in (2,4,8,16):
        try: r=read(W+f'H_{t}_{n}.out'); v,e=ob(r)
        except Exception: continue
        if not r.bins: continue
        print(' list %2d'%n,v.round(4),e.round(4),' shift of b:',((v-b[0])/d).round(3),'+-',(np.hypot(e,b[1])/d).round(3))

print('\n=== 7. all-fields test: min over all coefficients of the largest remainder per site')
from scipy.optimize import linprog
names=open(W+'big.tab').read().split('\n')[1:75]
def load(kr):
    F=[];O=[];S=[];E=[]
    for f in sorted(glob.glob(W+f'S{kr}_*.out')):
        for ln in open(f):
            if ln.startswith('FIELD'): F.append(ln[6:].strip())
            elif ln.startswith('O '): O.append(np.array(ln.split()[1:],float))
            elif ln.startswith('S '): v=np.array(ln.split()[1:],float); S.append(v[::2]); E.append(v[1::2])
    n=len(S); return F[:n],np.array(O[:n]),np.array(S),np.array(E)
def cheb(X,a,w=None):   # min over v,k of max |a - v - X k|
    n,p=X.shape; s=np.abs(X).max(0)+1e-9; A=np.c_[np.ones(n),X/s]; e=np.ones((n,1)) if w is None else w[:,None]
    r=linprog(np.r_[np.zeros(p+1),1],A_ub=np.block([[A,-e],[-A,-e]]),b_ub=np.r_[a,-a],bounds=[(None,None)]*(p+1)+[(0,None)],method='highs')
    return r.x[-1],r.x[:-1],a-A@r.x[:-1]
L={2:['plaq^1:-','plaq^1:a']}
L[4]=L[2]+['rect^1:L','cop:a']; L[8]=L[4]+['plaq^2:-','plaq^2:a','perp:a','twist^1:a']
L[12]=L[8]+['chair^1:-','chair^1:a','rect^1:-','r31^1:L']; L[16]=L[12]+['cop:-','perp:-','twist^1:-','chair^1:h']; L[20]=L[16]+['plaq^3:-','plaq^3:a','rect^1:S','perp:h']
rng=np.random.default_rng(1)
for kr in (0,8):
  F,O,S,E=load(kr); print('kernel',kr,'fields',len(F),'mean error',E.mean(0).round(4))
  for ib,b in enumerate((2.3,3,4,6,10)):
      out=[]
      for n,l in L.items():
          X=O[:,[names.index(x) for x in l]]; e,k,_=cheb(X,S[:,ib]); 
          fl=np.mean([cheb(X,rng.normal(size=len(F))*E[:,ib])[0] for _ in range(20)]); th=[i for i,f in enumerate(F) if not ('c' in f)]; out.append('%d: %.3f [noise %.3f]'%(n,e,fl))
      print('  b=%g'%b,'  '.join(out))

print('\n=== 8. the same on mild fields, and the force fits evaluated there')
def load2(pat):
    F=[];O=[];S=[];E=[]
    for f in sorted(glob.glob(W+pat)):
        for ln in open(f):
            if ln.startswith('FIELD'): F.append(ln[6:].strip())
            elif ln.startswith('O '): O.append(np.array(ln.split()[1:],float))
            elif ln.startswith('S '): v=np.array(ln.split()[1:],float); S.append(v[::2]); E.append(v[1::2])
    return F,np.array(O),np.array(S),np.array(E)
F0,O0,S0,E0=load(0); F1,O1,S1,E1=load2('Sm0_*.out'); print(len(F1),'mild fields, mean error',E1.mean(0).round(4))
O=np.r_[O0,O1];S=np.r_[S0,S1];E=np.r_[E0,E1];F=F0+F1; sm=open(W+'terms.tab').read().split('\n')[1:44]; J=[names.index(x) for x in sm]
u=[i for i,f in enumerate(F) if f.endswith(' 0') and (O[i][[names.index('plaq^1:a'),names.index('plaq^1:-')]]/3).min()>0.3 and not f.startswith('r')]; print('mild set',len(u))
rng=np.random.default_rng(2)
for ib,b in ((0,'2.3'),(2,'4'),(4,'10')):
    print('b',b,'minmax per site, mild set:',' '.join('%d: %.3f[%.3f]'%(n,cheb(O[u][:,[names.index(x) for x in L[n]]],S[u][:,ib])[0],np.mean([cheb(O[u][:,[names.index(x) for x in L[n]]],rng.normal(size=len(u))*E[u][:,ib])[0] for _ in range(20)])) for n in (2,4,8,12)))
    r=read(W+f'F_{b}_0.out'); m=means(r); idx,_=greedy(m,[0,5],range(r.n),17); ref=F.index('t %s 0 0'%b)
    for s in (idx[:4],idx[:16],list(range(43))):
        k=reg(m,s)[0]; R=-S[:,ib]-O[:,J][:,s]@k; R-=R[ref]; print('  force fit n=%d, R/site minus its value at a thermal field of b:'%len(s),' '.join('%s:%.3f'%(F[i].replace(' 0 0',''),R[i]) for i in u if F[i][0]=='t' or F[i][0]=='u'),'| all fields max %.2f'%abs(R).max())
print('\n=== 9. all 64 fields (hard kernel), full list of 43; and the two independent routes to the block density compared')
for ib,b in ((0,'2.3'),(2,'4'),(4,'10')):
    for nm_,q_ in (('all fields',list(range(len(F)))),('mild',u)):
        if len(q_)<50: continue
        fl=np.mean([cheb(O[q_][:,J],rng.normal(size=len(q_))*E[q_][:,ib])[0] for _ in range(20)]); print('  b='+b,nm_,len(q_),'min over 43 coefficients and a constant of the largest remainder per site: %.3f [noise %.3f]'%(cheb(O[q_][:,J],S[q_][:,ib])[0],fl))
    r=read(W+f'F_{b}_0.out'); k=reg(means(r),list(range(43)))[0]; i=F.index('t %s 0 0'%b); j=F.index('u 0 0 0')
    print('  b='+b,'A(thermal)-A(flat) per site: integration over b %.4f +- %.3f, force fit %.4f'%(S[i,ib]-S[j,ib],np.hypot(E[i,ib],E[j,ib]),-(O[i,J]-O[j,J])@k))
