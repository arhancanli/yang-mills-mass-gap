import numpy as np,itertools
# MODEL: labels on the 6 cut links of one lattice site independent; P(label>=1)=0.38 (ROUTES2 4.1, b=2.3); states n+1 per label on one side
for name,pl in (('b=2.3',[.62,.30,.07,.01]),('b=1.9',[.87,.115,.014,.001])):
    ev=np.concatenate([[p/(n+1)]*(n+1) for n,p in enumerate(pl)]); d={1.0:1}
    from collections import Counter
    c=Counter({0.0:1})
    for _ in range(6):
        c2=Counter()
        for a,m in c.items():
            for x in ev: c2[round(a+np.log(x),9)]+=m
        c=c2
    ks=sorted(c,reverse=True);w=np.cumsum([np.exp(k)*c[k] for k in ks]);n=np.cumsum([c[k] for k in ks])
    print(name,'one site, 6 cut links: total',n[-1],' N(eps):',' '.join('%.0e:%d'%(e,n[np.searchsorted(w,1-e)]) for e in (1e-1,1e-2,1e-3)),'entropy %.1f'%(-6*sum(ev*np.log(ev))))
