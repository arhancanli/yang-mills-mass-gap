# Referee's check of the seven stages of LargeBox.lean with 40-digit arithmetic (own derivation).
# One-step inequality wanted for the closed form z -> z - C/s (three times), z_s = m s + 3C(1+1/s).
from mpmath import mp, mpf, exp, log, findroot
mp.dps = 40
phi = lambda r: 2*log(1+r)-log(1+r*r)
P = mpf('0.058')
rL = findroot(lambda r: phi(r)-P, mpf('0.03')); zL = -log(rL)
print("phi^-1(0.058) =", mp.nstr(rL,10), " z_L =", mp.nstr(zL,10), " lean uses r1=0.0298867: phi(r1)-0.058 =", mp.nstr(phi(mpf('0.0298867'))-P,4))
def Cneed(zeta,b): return (2-b+mpf(3)/2*b*b+2*b*zeta)/(2/(1+b)-2*b)
# (name, zeta, b, C, k, delta, y in, k', y' out) copied from LargeBox.lean:83-137
S=[("E1","3.51023","0.0298901","1.158922",1,"0.03356","3.51033",2,"3.543886"),
("E2","3.54378","0.0289039","1.1544",2,"0.040341","3.543886",3,"3.584223"),
("E3","3.58412","0.0277611","1.149138",3,"0.045601","3.584223",5,"3.675419"),
("E5","3.67531","0.0253416","1.13791",5,"0.052337","3.675419",8,"3.832426"),
("E8","3.83232","0.0216594","1.120555",8,"0.058844","3.832426",14,"4.185481"),
("E14","4.18538","0.0152165","1.08915",14,"0.065573","4.185481",25,"4.906775"),
("E25","4.894","0.0074914","1.048613",25,"0.07","4.906775",None,None)]
ok=True
for n,ze,b,C,k,d,y,k2,y2 in S:
    ze,b,C,d,y=map(mpf,(ze,b,C,d,y))
    c=[b-exp(-ze), C-Cneed(ze,b), d*k+3*C-ze, y-(d*k+3*C*(1+mpf(10)**-6)), mpf(1)/3-b, ze-mpf(3)/2]
    if k2: c.append(d*k2+3*C-mpf(y2))
    ok&=all(v>=-mpf(10)**-30 for v in c)  # some conditions are equalities
    best=(y-3*C*(1+mpf(10)**-6))/k
    print(n,"min margin",mp.nstr(min(c),3)," best delta of this stage",mp.nstr(best,7)," used",mp.nstr(d,7))
print("seven stages all conditions hold:",ok)
# one use, very large L, optimal constant: delta = z_L - 3 C(b), b slightly above r_L
print("closed form used ONCE at s=L, L->oo: rate*L =", mp.nstr(zL-3*Cneed(zL,rL),8))
for L in (20,64,256,10**6): print("  used once at finite L =",L,": rate*L =", mp.nstr(zL-3*Cneed(zL,rL)*(1+mpf(1)/L),8))
# many stages of the same closed form (stage ratio q), limit of refinement
for q in (mpf(2),mpf('1.5'),mpf('1.1'),mpf('1.01'),mpf('1.001')):
    k=mpf(1); z=zL; d=0
    while k<2000:
        C=Cneed(z,exp(-z)); d=(z-3*C)/k; k*=q; z=d*k+3*C
    print("  stages with ratio",q,": final rate*L =",mp.nstr(d,8))
# fixed point: threshold of the method with Lean's loss bound
f=lambda z: z-3*(phi(exp(-z))+exp(-2*z)*(1+2*z))/(exp(-z)*2*(1-exp(-z))/((1+exp(-z))*(1+exp(-2*z))))
z=findroot(f,mpf('3.48')); print("fixed point of the recursion as L->oo: z* =",mp.nstr(z,8)," threshold P* =",mp.nstr(phi(exp(-z)),8))
