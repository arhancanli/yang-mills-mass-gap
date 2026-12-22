# Spin-network label configurations on the torus 2^D (D = 2 or 3), total doubled spin E <= EMAX.
# usage: shells.py D EMAX output.json
# Output: for neutral / charged, number of states and Sum over labels of  sup_U sum_I |s_I(U)|^2  by label content.
import itertools, json, collections, sys
D,EM=int(sys.argv[1]),int(sys.argv[2])
V=list(itertools.product((0,1),repeat=D)); vi={v:i for i,v in enumerate(V)}
L=[]
for v in V:
    for m in range(D):
        w=list(v); w[m]^=1; L.append((vi[v],vi[tuple(w)],m,v[m]))
NL,NV=len(L),len(V)
par=[sum(v)%2 for v in V]; inc=[[l for l in range(NL) if L[l][0]==v or L[l][1]==v] for v in range(NV)]
memo={}
def inv(ns):
    ns=tuple(sorted(n for n in ns if n))
    if ns not in memo:
        c={0:1}
        for n in ns:
            e=collections.Counter()
            for j,k in c.items():
                for t in range(abs(j-n),j+n+1,2): e[t]+=k
            c=e
        memo[ns]=c.get(0,0)
    return memo[ns]
def sup(n):
    # product over components; 2-valent vertices are removed, chains of even length cost an extra factor (n+1)
    un={l for l in range(NL) if n[l]}; tot=1; mult=1
    val=[[l for l in inc[v] if n[l]] for v in range(NV)]
    for v in range(NV): mult*=inv([n[l] for l in val[v]])
    if mult==0: return 0,0
    big=[v for v in range(NV) if len(val[v])>2]
    def walk(v,l):
        k=1; un.discard(l); w=L[l][0]+L[l][1]-v
        while len(val[w])==2 and w!=v:
            l2=val[w][0] if val[w][1]==l else val[w][1]
            l=l2; un.discard(l); k+=1; w=L[l][0]+L[l][1]-w
        return w,k
    for v in big:
        for l in val[v]:
            if l in un:
                w,k=walk(v,l); f=n[l]+1; tot*=f
                if par[v]==par[w]: tot*=f
    while un:
        l=min(un); f=n[l]+1; walk(L[l][0],l); tot*=f*f
    return mult, tot*mult
def closed():
    # all label vectors with even vertex sums: cycle space (2^17) times pairs
    piv=[]
    cyc=[]
    # basis of the cycle space by elimination
    rows=[sum(1<<l for l in inc[v]) for v in range(NV)]
    red=[]
    for r in rows:
        for p,q in red:
            if r>>p&1: r^=q
        if r:
            p=r.bit_length()-1; red=[(a,b^r if b>>p&1 else b) for a,b in red]+[(p,r)]
    pv={p for p,_ in red}; free=[l for l in range(NL) if l not in pv]
    basis=[]
    for f in free:
        x=1<<f
        for p,r in red:
            if r>>f&1: x|=1<<p
        basis.append(x)
    x=0; out=[0]
    for i in range(1,1<<len(basis)):
        x^=basis[(i&-i).bit_length()-1]; out.append(x)
    return out
C=[c for c in closed() if bin(c).count("1")<=EM]
tab=collections.defaultdict(lambda:[0,0]); cnt=collections.Counter()
for c in C:
    base=[c>>l&1 for l in range(NL)]; k0=sum(base)
    for ex in range(0,(EM-k0)//2+1):
        for pl in itertools.combinations_with_replacement(range(NL),ex):
            n=base[:]
            for l in pl: n[l]+=2
            mu,su=sup(n)
            if mu:
                ch=tuple(sum(n[l] for l in range(NL) if L[l][2]==m and L[l][3]==0)%2 for m in range(D))
                E=sum(n); key=("N" if ch==(0,)*D else "C%d"%sum(ch),E,tuple(sorted((x,n.count(x)) for x in set(n) if x)))
                tab[key][0]+=mu; tab[key][1]+=su; cnt[(key[0],E)]+=mu
print("states per (sector class, E):", dict(sorted(cnt.items())))
json.dump([[k[0],k[1],k[2],v[0],v[1]] for k,v in sorted(tab.items())], open(sys.argv[3],"w"))
for k,v in sorted(tab.items()):
    if k[1]<=6: print(k,v)
