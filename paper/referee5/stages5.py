import math
exec(open('recursion5.py').read().split("for P,L0,mL in")[0])
z=-math.log(phinv(0.058)); t=[1,2,3,5,8,14,25]
for i,a in enumerate(t):
    c=3*C(math.exp(-z)*(1+4e-5)); print("size %2dL  z=%.6f  r=%.6f  c=%.6f  rate*L=(z-c)/size=%.5f"%(a,z,math.exp(-z),c,(z-c*(1+1/(a*1e6)))/a))
    if i<6: z=(z-c*(1+1/(a*1e6)))/a*t[i+1]+c
