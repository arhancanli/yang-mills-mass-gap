# Analysis of the anisotropic Monte Carlo runs (runs/*.txt from run_all.sh). Monte Carlo, one program; not a proof.
# Run: python3 analyze.py
import math, os
here = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(here, "runs")
def pr(*a): print(*a, flush=True)
OK = []
def chk(name, c): OK.append(bool(c)); pr(("PASS " if c else "FAIL ") + name)
def load(f):
    rows = {}
    for line in open(os.path.join(R, f)):
        if line.startswith("#"): continue
        r, W, e, m, me = line.split(); rows[int(r)] = (float(W), float(e), float(m), float(me))
    return rows
def I(nu, x): return sum((x/2)**(2*k+nu)/(math.factorial(k)*math.gamma(k+nu+1)) for k in range(60))
rstar = {"1.0": 3, "1.4": 5, "1.8": 7}       # fixed separation for comparing runs (same r in every run)
pr("effective mass m_eff(r*) = log W(r*)/W(r*+1) of 1 x r loops in the four mixed planes, lattice 48x48x2x2")
pr("eps   r*   corner (B=inf, flat layers)   B=10            B=40            B=160          1D formula  (B=160 - corner)*160/(B=10 - corner)*10")
table = {}
for e in ("1.0", "1.4", "1.8"):
    c = load("corner_e%s.txt" % e)[rstar[e]]; row = [c]
    for B in (10, 40, 160):
        f = "full_B%d_e%s.txt" % (B, e)
        row.append(load(f)[rstar[e]] if os.path.exists(os.path.join(R, f)) else None)
    table[e] = row
    m1d = -math.log(I(2, float(e))/I(1, float(e)))
    cells = ["%.4f(%.4f)" % (x[2], x[3]) if x else "   n/a      " for x in row]
    ratio = ((row[3][2]-c[2])*160/((row[1][2]-c[2])*10)) if (row[1] and row[3] and row[1][2] != c[2]) else float('nan')
    pr("%s   %d    %s               %s  %s  %s   %.4f      %.2f" % (e, rstar[e], cells[0], cells[1], cells[2], cells[3], m1d, ratio))
    table[e].append(m1d)
pr("")
for e, row in table.items():
    c, b10, b40, b160, m1d = row
    if b10 and b160:
        chk("eps=%s: the full theory approaches the corner as B grows (|B=160 - corner| < |B=10 - corner|)" % e,
            abs(b160[2]-c[2]) < abs(b10[2]-c[2]))
        chk("eps=%s: at B=160 the decay rate agrees with the corner within 4 sd or 5%%" % e,
            abs(b160[2]-c[2]) < max(4*math.hypot(b160[3], c[3]), 0.05*c[2]))
    chk("eps=%s: PLANTED 'transverse links are 1D chains' (m = -log I2/I1) rejected (> 5 sd and > 10%%)" % e,
        abs(m1d-c[2]) > 5*c[3] and abs(m1d-c[2]) > 0.1*c[2])
# PLANTED 2: corner mass equals the 1D formula at coupling 2 eps; rejected
for e, row in table.items():
    c = row[0]; m2 = -math.log(I(2, 2*float(e))/I(1, 2*float(e)))
    chk("eps=%s: PLANTED 'coupling doubled' (m = -log I2/I1 at 2 eps = %.3f) rejected" % (e, m2), abs(m2-c[2]) > 5*c[3])
pr("\nSUMMARY: %d of %d checks passed" % (sum(OK), len(OK)))
