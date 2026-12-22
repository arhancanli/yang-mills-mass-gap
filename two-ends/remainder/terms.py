"""Writes the table of local terms (terms.tab) read by block.c.
A term = sum over all sites and over one orbit of a loop shape (or pair of plaquettes) under the signed permutations of the
axes that fix axis 0 (the blocked direction).  Loops count for Re tr/2 =: w, also powers of w; pairs count w_p w_q (list 2 also w_p^2 w_q + w_p w_q^2 and w_p^2 w_q^2).
Names: shape^power:x, x = axis of the pattern that lies along the blocked direction ("-" = none)."""
import itertools,sys
full=[(p,s) for p in itertools.permutations(range(4)) for s in itertools.product((0,1),repeat=4)]
def act(g,st): p,s=g; return tuple(p[a%4]+4*((a//4)^s[a%4]) for a in st)
def canon(st):
    n=len(st); inv=tuple((a+4)%8 for a in reversed(st)); return min(min(t[i:]+t[:i] for i in range(n)) for t in (st,inv))
# base shapes: steps 0..3 forward, 4..7 backward; names of pattern axes
BIG=len(sys.argv)>2   # second list: 74 terms
SH=[("plaq",(0,1,4,5),"abcd",5),("rect",(0,0,1,4,4,5),"LScd",2+BIG),("chair",(1,0,5,2,4,6),"habd",2+BIG),("twist",(0,1,2,4,5,6),"abcd",2),
    ("sq22",(0,0,1,1,4,4,5,5),"abcd",1),("r31",(0,0,0,1,4,4,4,5),"LScd",1),("ell",(0,0,1,4,1,4,5,5),"abcd",1)]
if BIG: SH+=[("chh",(1,0,0,5,2,4,4,6),"habd",1),("chl",(1,1,0,5,5,2,4,6),"habd",1)]
names=[];out=[]
def add(n): names.append(n); return len(names)-1
for nm,b,ax,npw in SH:
    orb={}
    for g in full:
        c=canon(act(g,b)); lab=ax[g[0].index(0)]; used={ax[a%4] for a in b}
        lab=lab if lab in used else "-"
        orb.setdefault(c,set()).add(lab)
    cls={}
    for c,l in orb.items(): cls.setdefault(min(l),[]).append(c)
    ids={k:[add(f"{nm}^{j+1}:{k}") for j in range(npw)] for k in sorted(cls)}
    L=[(c,k) for k in cls for c in cls[k]]
    if nm=="plaq":           # fixed order of the six planes
        order=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
        L=[((m,n,m+4,n+4),"a" if m==0 else "-") for m,n in order]
    for c,k in L: out.append("W %d %s %d %s"%(len(c)," ".join(map(str,c)),npw," ".join(map(str,ids[k]))))
pl={(0,1):0,(0,2):1,(0,3):2,(1,2):3,(1,3):4,(2,3):5}
def P(a,b): return pl[(min(a,b),max(a,b))]
z=(0,0,0,0)
def e(*a): return tuple(sum((1 if x>=0 else -1) for x in a if (x if x>=0 else ~x)==i) for i in range(4))   # ~i = minus axis i
pairs={}
def addp(n,A,oA,B,oB): pairs.setdefault(n,[]).append((A,oA,B,oB))
for h in range(4):
    for a in range(4):
        if a==h: continue
        addp("cop:"+("h" if h==0 else "a" if a==0 else "-"),P(h,a),z,P(h,a),e(~a))
        for b in range(a+1,4):
            if b==h: continue
            for sa in (0,1):
                for sb in (0,1): addp("perp:"+("h" if h==0 else "a" if 0 in (a,b) else "-"),P(h,a),e(~a) if sa else z,P(h,b),e(~b) if sb else z)
for (m,n),i in pl.items():
    for k in range(4):
        if k not in (m,n): addp("par:"+("f" if m==0 else "n" if k==0 else "-"),i,z,i,e(k))
for (m,n),(r,s) in (((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))):
    for q in itertools.product((0,1),repeat=4):
        oA=tuple(-(q[0] if i==m else q[1] if i==n else 0) for i in range(4)); oB=tuple(-(q[2] if i==r else q[3] if i==s else 0) for i in range(4))
        addp("orth",pl[(m,n)],oA,pl[(r,s)],oB)
for pa,pb in ((1,1),(2,1),(2,2))[:3 if BIG else 1]:
    for n in sorted(pairs):
        if n=="orth" and pa>1: continue
        t=add(n if pa==1 else n.replace(":","%d%d:"%(pa,pb)))
        for A,oA,B,oB in pairs[n]:
            for x,y in ((pa,pb),(pb,pa))[:1+(pa!=pb)]: out.append("D %d %d %s %d %s %d %d"%(t,A," ".join(map(str,oA)),B," ".join(map(str,oB)),x,y))
open(sys.argv[1],"w").write("N %d\n"%len(names)+"\n".join(names)+"\n"+"\n".join(out)+"\nE\n")
print(len(names),"terms",len(out),"patterns per site");print(" ".join(names))
