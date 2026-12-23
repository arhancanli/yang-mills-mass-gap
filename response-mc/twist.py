"""Share of the electric flux sectors in P.  Z_k = partition function of the T-box with centre twists k in the time planes; the weight of zero flux is (1/8) sum_k Z_k/Z.
d log(Z_k/Z)/dk_i = V (density_k - density_0) for every term i.   twist.py CODEDIR DATADIR T"""
import sys; sys.path.insert(0,sys.argv[1]); from common import *
from scipy.optimize import least_squares
D=sys.argv[2];T=int(sys.argv[3]);V=8*T**4;S=TERMS[0][1]
BS=sorted({re.search(r"tw_%d_([\d.]+)_1$"%T,f).group(1) for f in glob.glob(D+"/out/tw_%d_*_1"%T)},key=float);bs=[float(b) for b in BS];ST=dict(zip(bs,BS));N={1:3,3:3,7:1}
def m0(b):
    a=np.concatenate([read(f)[0] for f in glob.glob("%s/out/T%d_%s_%s_0_0_t0_s*_1"%(D,T,ST[b],ST[b]))]);return a.mean(0),np.cov(a.T)/len(a)
B0={b:m0(b) for b in bs};Bk={(b,k):(lambda a:(a.mean(0),np.cov(a.T)/len(a)))(read("%s/out/tw_%d_%s_%d"%(D,T,ST[b],k))[0]) for b in bs for k in N}
from scipy.special import ive
lu=lambda b:np.log(ive(2,b)/ive(1,b)); l0=lu(bs[-1])
def q(z,b): x=lu(b)-l0; return np.exp(z[0]+z[1]*x+z[2]*x*x)
def dq(z,b): return (q(z,b+1e-4)-q(z,b-1e-4))/2e-4
rng=np.random.default_rng(3);nb=40
def solve(k,noise):
    y=np.array([V*S@(Bk[b,k][0]-B0[b][0]) for b in bs])+(noise if noise is not None else 0);e=np.array([V*np.sqrt(S@(Bk[b,k][1]+B0[b][1])@S) for b in bs])
    r=least_squares(lambda z:[(-dq(z,b)/(1-q(z,b))-yy)/ee for b,yy,ee in zip(bs,y,e)],[-1.5,8,0.]);return r.x,2*r.cost,y,e
out={k:solve(k,None) for k in N};bo={k:[solve(k,rng.normal(0,out[k][3]))[0] for _ in range(nb)] for k in N}
print("T=%d  1 - Z_k/Z, fits with 3 coefficients, chi2 (dof %d): "%(T,len(bs)-3)+" ".join("%.1f"%out[k][1] for k in N))
for b in bs:
    w=lambda zz:sum(N[k]*q(zz[k],b) for k in N)/8
    p=w({k:out[k][0] for k in N});ep=np.std([w({k:bo[k][i] for k in N}) for i in range(nb)])
    # response of the flux weight p: dp/dk_i = -(1/8) sum_k N_k r_k V (e_k - e_0)
    r=-sum(N[k]*(1-q(out[k][0],b))*V*(Bk[b,k][0]-B0[b][0]) for k in N)/8
    C=sum((N[k]*(1-q(out[k][0],b))*V/8)**2*(Bk[b,k][1]) for k in N)+(sum(N[k]*(1-q(out[k][0],b))*V/8 for k in N))**2*B0[b][1]
    f=lambda c:"%.1f(%.1f)"%(c@r/p,np.sqrt(c@C@c)/p)
    print(" b=%.3f  weight of nonzero flux p=%.4f(%.4f)  part of P: -2 log(1-p)=%.4f | d log p/dk: "%(b,p,ep,-2*np.log(1-p))+", ".join("%s %s"%(TERMS[i][0],f(TERMS[i][1])) for i in (0,1,2,3,6,9,11)))
