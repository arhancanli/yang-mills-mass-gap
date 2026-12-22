# table of su2mc.log. EVIDENCE only.
r={}
for l in open('su2mc.log'):
    b,L,N,m,e,v,ev=map(float,l.split()); r[(b,int(L))]=(m,e,v,ev)
print("b    D'=16<S>_n-<S>_2n (error) and D''=16Var_n-Var_2n (error), n=2,3,4; plaquette on 8^4")
for b in sorted({k[0] for k in r}):
    if (b,8) not in r: continue
    o="%.1f"%b
    for n in(2,3,4):
        a,c=r[(b,n)],r[(b,2*n)]; o+=" | n=%d D' %6.1f(%.1f) D'' %6.0f(%.0f)"%(n,16*a[0]-c[0],((16*a[1])**2+c[1]**2)**.5,16*a[2]-c[2],((16*a[3])**2+c[3]**2)**.5)
    print(o,"| %.5f"%(r[(b,8)][0]/24576))
