# Threshold for D(s;2s,2s,2s) = 2 log Z(s,(2s)^3) - log Z((2s)^4) in d = 4, ball arithmetic.
# Iteration of Francescato's two lemmas (transverse step, time step) with THREE transverse sides.
# d(r) = 2log(1+r)-log(1+r^2); T_q(r) = 2q log(1+r)-log(1+r^(2q)); step n -> n+1 with q = 1+1/n:
# rho_{n+1} = [ (d^-1 T_q)^3 (rho_n) ]^q.   Closing for n >= N by the majorant b(r).
from flint import arb, ctx
ctx.prec = 1200
one = arb(1); Q = arb(1)/4
def up(x): return arb(x.upper())
def d(r): return 2*(1+r).log()-(1+r*r).log()
def dinv(y):
    w = y.exp()-1; return w/(1+(1-w*w).sqrt())
def Tq(q,r): return 2*q*(1+r).log()-(1+r**(2*q)).log()
def bb(r): return (1+r)/(1-r)*((1+r*r)*(1+r).log()/r - r*r.log())
dq = d(Q)
def run(e, s, N=400):
    """returns (ok, lower bound for the gap on all slices with sides >= 2s)"""
    r = up(dinv(arb(e))); m = None
    if not r < Q: return False, None
    for n in range(s, N):
        g = -r.log()/n
        m = g if m is None or g < m else m
        q = one+one/n; x = r
        for _ in range(3):
            y = Tq(q,x)
            if not y < dq: return False, None
            x = up(dinv(y))
        r = up(x**q)
        if not r < Q: return False, None
    # tail: a = rho_N; U1 = a e^{b(a)/N}, U2 = U1 e^{b(U1)/N}; c = b(a)+b(U1)+b(U2)
    a = r; U1 = a*(bb(a)/N).exp(); U2 = U1*(bb(U1)/N).exp()
    if not (U1 < Q and U2 < Q): return False, None
    c = bb(a)+bb(U1)+bb(U2)
    if not a*(c/N).exp() < Q: return False, None
    G = -a.log() - c*N/(N-1)
    if not G > 0: return False, None
    g = G/N
    return True, (g if g < m else m)
if __name__ == "__main__":
    for s in (1,2,3,4,6,64,256):
        lo, hi = 0, 1000          # units 1e-4
        while hi-lo > 1:
            mid = (lo+hi)//2
            if run(arb(mid)/10000, s, max(400,2*s))[0]: lo = mid
            else: hi = mid
        ok, g = run(arb(lo)/10000, s, max(400,2*s))
        print("s =", s, " certified threshold", lo/10000, " gap at the threshold >", g.lower().str(4,radius=False))
    for e in ("0.02","0.03","0.035","0.04"):
        ok,g = run(arb(e),2); print("s = 2, D <=",e,":",ok, "gap >", g.lower().str(6,radius=False) if ok else None)
