exec(open('recursion5.py').read().split("for P,L0,mL in")[0])
for P,a,m in ((0.058,17,0.01),(0.030,1,0.01),(0.030,1,0.03),(1/46,1,0.03)):
    print("P",round(P,5),"rate",m,"/L: sizes",a,"to 256, not closed:",[L for L in range(a,257) if not run(P,L,m)])
print("P 0.058 at L=16:",run(0.058,16,1e-4))
