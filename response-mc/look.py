import sys,glob,re; sys.path.insert(0,sys.argv[1]); from common import *
D=sys.argv[2]
ks=sorted({(int(m.group(1)),m.group(2),m.group(3),m.group(4),m.group(5),int(m.group(6))) for f in glob.glob(D+"/out/*_1") for m in [re.search(r"T(\d)_([\d.]+)_([\d.]+)_([-\d.]+)_([-\d.]+)_t(\d)_",f)] if m})
for T,b,bM,cE,cM,tw in ks:
    if len(sys.argv)>3 and int(sys.argv[3])!=T: continue
    p=point(D,T,b,tw=tw,cE=cE,cM=cM,bM=bM);s="T%d b %s %s c %s %s tw%d n=%.1e "%(T,b,bM,cE,cM,tw,p['ncy'])
    for c in (TERMS[0][1],TERMS[3][1],TERMS[6][1],TERMS[11][1]): s+=" %.3f(%.3f)"%(c@p['R'],np.sqrt(c@p['C']@c))
    if 'var' in p: d=ddvar(p,TERMS[0][1]); s+=" | P''=%.2f(%.2f) Var1/V=%.3f"%(d[0],d[1],d[2]/(8*T**4))
    print(s)
