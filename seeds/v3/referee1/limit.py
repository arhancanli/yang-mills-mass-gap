# what stops the bound: P(2;b) when single error sources are switched off (diagnosis, not certificates)
import sys, os, json
V=sys.argv[1]; bs=sys.argv[2:]; sys.path[:0]=[V, os.path.join(V,'..','v2')]; sys.argv=['x']
import cert2, cert3, boxes3
from flint import arb
d=os.path.join(V,'data'); zt=boxes3.z442_table(d); D0=cert3.Data; sh0,tl0=cert2.shell,cert2.tail
MODE={'e2b':0,'E6':0,'all6':0,'exactG':0}
class D(D0):
    def __init__(s,*a):
        D0.__init__(s,*a)
        if MODE['e2b']: s.R2['Z']['000'][1]=0.; s.R2['diag']={k:[[w,r*MODE['f'],q] for w,r,q in v] for k,v in s.R2['diag'].items()}
def shell(n,b,cl,E,p,*a):
    r=sh0(n,b,cl,E,p,*a); return r*0 if (MODE['E6'] and n=='shells.json' and E==6) else r
cert2.shell=shell; cert3.Data=D
def run(b,ms):
    MODE.update({'e2b':0,'E6':0,'all6':0,'f':0.}); MODE.update(ms); cert3.SUP=0 if MODE['all6'] else 1
    try: return '%.4f'%float((2*cert3.upper(d,b,False,cert3.corr_file(d,b))-boxes3.low(arb(b),4,zt)).upper())
    except (AssertionError,ValueError) as e: return 'none'
for name,ms in (('as in the document',{}),('truncation error at 2b set to 0',{'e2b':1}),('E = 6 removed from the supremum bound',{'E6':1}),('the same and no error at 2b',{'E6':1,'e2b':1}),('all of E >= 6 against E >= 6 removed',{'all6':1}),('the same and no error at 2b',{'all6':1,'e2b':1})):
    print('%-42s'%name,'  '.join('%s: %s'%(b,run(b,ms)) for b in bs),flush=True)
