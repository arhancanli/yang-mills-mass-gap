# Referee program 6: every bound of section 4 against Monte Carlo truth (ov.log, mc_boxes.log) and against series coefficients;
# planted wrong formulas must violate a truth value. usage: compare.py folder-with-tables
import sys, os, numpy as np; sys.dont_write_bytecode=True; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import bounds_ref as R
R.load(sys.argv[1]); ov={}; cur=None; bad=[]
for l in open('ov.log'):
    w=l.split()
    if w[0]=='coupling': cur=float(w[1]); ov[cur]={}
    else: ov[cur][w[0]]=(float(w[1]),float(w[2]))
mc={}
for l in open('mc_boxes.log'):
    if l.startswith('b='): w=l.replace('b=','').split(); mc.setdefault((float(w[0]),w[1]),[]).append((float(w[2]),float(w[4])))
mc={k:(sum(x/e**2 for x,e in v)/sum(1/e**2 for x,e in v),sum(1/e**2 for x,e in v)**-.5) for k,v in mc.items()}
def line(n,t,e,bd,up=True):
    ok=(t-3.5*e<=bd) if up else (t+3.5*e>=bd); print('  %-34s truth %.6f(%.0e)  %s %.6f  %s'%(n,t,e,'<=' if up else '>=',bd,'ok' if ok else 'VIOLATED')); bad.append(n) if not ok else None
for b in (.4,.77):
    o=R.upper(b); z=(o['zl']+o['zu'])/2; print('overlaps with W at b =',b)
    for k in ('adj','diag','chi2','bent','corner','pair','joined','fused','Lt','Lt_far'): line('W '+k,z*ov[b][k][0],z*ov[b][k][1],o[k])
    for k in ('half_p','Y2'): line(k,ov[b][k][0]*(z if k=='Y2' else 1),ov[b][k][1],o[k])
    line('mean plaquette >= u',*ov[b]['half_p'],o['u'],False); line('W L^2 >= Z',z*ov[b]['L2'][0],z*ov[b]['L2'][1],o['zl'],False)
b=.77; o=R.upper(b); E=R.Cube(1.54); pre=(R.c0(1.54)/R.c0(.77)**2)**24*E.hi; print('integrals of W^2 at b = 0.77 (measured at 2b)')
for k,n in (('L2','GL'),('t2','GL'),('p2','Gp'),('adj2','Gadj'),('diag2','Gdiag'),('chi2sq','GX'),('cross2','Gcross'),('cross2far','Gdiag'),('rho_cross','rho')): line('W^2 '+k,pre*ov[1.54][k][0],pre*ov[1.54][k][1],o[n])
print('partition functions'); g=lambda j: mc[(b,j)]
line('log Z(2,2,2) upper',*g('z222'),np.log(o['zu'])); line('log Z(2,2,2) lower',*g('z222'),np.log(o['zl']),False)
s,e=g('slab222'); z=o['zu']; line('|c|^2 (all neutral states)',z*z*(np.exp(s)-1),z*z*e,o['cc'])
T,e=g('z2222'); T=np.exp(T); line('Tr T^2 on 2^3',T,e*T,o['T2'])
X=[(1-np.exp(-g(j)[0]))*T/2 for j in ('tw1','tw3','tw7')]; er=[g(j)[1]*T/2 for j in ('tw1','tw3','tw7')]        # t1+2t2+t3, 2t1+2t2, 3t1+t3
x,y,w=X; t1=(w-(x-y))/4; t3=w-3*t1; t2=y/2-t1; s1=np.sqrt(er[0]**2+er[1]**2+er[2]**2)/4; print('  sector traces: t1 %.5f t2 %.5f t3 %.5f (errors about %.0e)'%(t1,t2,t3,2*s1))
line('one flux upper',t1,s1,o['t1']); line('one flux lower 4 u^4 Z^2',t1,s1,4*o['u']**4*o['zl']**2,False); line('two fluxes',t2,2*s1,o['t2']); line('three fluxes',t3,3*s1,o['t3'])
line('log Z(4,2,2,2)',*g('z4222'),o['Z1']); line('log Z(4,4,2,2)',*g('z4422'),o['Z2']); line('log Z(2,4,4,4)',*g('z2444'),o['Z3']); line('log Z(4,4,4,4)',*g('z4444'),o['low'],False)
f=lambda j,k: ((1-np.exp(-g(j)[0]))*np.exp(g(k)[0])/2,g(j)[1]*np.exp(g(k)[0])/2)
line('flux weight on (4,2,2)',*f('tw422','z4222'),o['a422'],False); line('flux weight on (4,4,2)',*f('tw442','z4422'),o['a442'],False)
line('<W,KW>/W00^2 on 4^3, log',*g('slab444'),np.log(1+768*o['u']**6),False)
p,q=g('z2444'),g('z4444'); print('  P(2;0.77) measured %.4f +- %.4f, bound %.4f'%(2*p[0]-q[0],np.hypot(2*p[1],q[1]),2*o['Z3']-o['low']))
for bb in (.6,):
    v=R.upper(bb)
    for j,k,up in (('z2444','Z3',True),('z4444','low',False)):
        if (bb,j) in mc: line('log Z(%s), b = 0.6'%','.join(j[1:]),*mc[(bb,j)],v[k],up)
print('planted wrong formulas (each must violate a truth value)'); det=[]
def pl(n,cond,msg): det.append(cond); print('  %-52s %s  %s'%(n,'detected' if cond else 'NOT DETECTED',msg))
c=.4; oo=lambda n,b=.77: R.upper(b,n); z4=(R.upper(c)['zl'])
m=lambda k: (z4*ov[c][k][0],z4*ov[c][k][1])
for n,k in (('bent vacuum term halved','bent'),('corner vacuum term halved','corner'),('hexagon without corrections','bent')):
    c=.77 if 'without' in n else .4; z4=R.upper(c)['zl']; v=oo(n,c)[k]; pl(n+' (b = %.2f)'%c,m(k)[0]-3.5*m(k)[1]>v,'truth %.5f(%.0e), formula %.5f'%(*m(k),v))
v=oo('one plaquette per double plaquette')['cc']; t=o['zl']**2*(np.exp(s)-1); e=g('slab222')[1]; pl('one plaquette per double plaquette (12, not 24)',t-3.5*e>v,'|c|^2 %.5f(%.0e), formula %.5f'%(t,e,v))
v=8*o['u']**4*o['zl']**2; pl('8 straight strings per direction on 2^3 (not 4)',t1+3.5*s1<v,'t1 %.5f(%.0e), formula %.5f'%(t1,s1,v))
for n,j,k,a in (('16 strings on (4,2,2)','tw422','z4222','a422'),('32 strings on (4,4,2)','tw442','z4422','a442')):
    t,e=f(j,k); pl(n,t+3.5*e<2*o[a],'exact %.5f(%.0e), formula %.5f'%(t,e,2*o[a]))
v=oo('32 strings on (4,4,2)'); print('  with this error the certificate would give P <= %.4f'%(2*v['Z3']-v['low']))
print('series: (upper bound of log Z(2,4,4,4))/u^6 and (lower bound of log Z(4^4))/u^6 for b -> 0, exact 2048 and 4096 (h = 1/8192 here)')
R.HS=(1/8192,)
for x in (.4,.3,.25,.2): v=R.upper(x); print('  b = %.2f: %.2f  %.2f   P bound/u^8 = %.0f (exact limit 480)'%(x,v['Z3']/v['u']**6,v['low']/v['u']**6,(2*v['Z3']-v['low'])/v['u']**8))
print('RESULT compare:','all ok, all planted errors detected' if not bad and all(det) else 'FAILED %s %s'%(bad,det))
