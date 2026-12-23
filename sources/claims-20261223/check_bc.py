"""Arithmetic behind the remarks on Zenodo 25476370 (B) and 25511464 (C)."""
from fractions import Fraction as F
import math
H = [4, 32, 794, 21944]
while len(H) < 9: H.append(32*H[-1]-115*H[-2]+72*H[-3]-4*H[-4])
def det(M):
    M = [[F(x) for x in r] for r in M]; d = F(1)
    for i in range(len(M)):
        j = next((j for j in range(i, len(M)) if M[j][i] != 0), None)
        if j is None: return F(0)
        if j != i: M[i], M[j] = M[j], M[i]; d = -d
        d *= M[i][i]
        for k in range(i+1, len(M)):
            q = M[k][i]/M[i][i]; M[k] = [a-q*b for a, b in zip(M[k], M[i])]
    return d
print('B: det H4 =', det([[H[i+j] for j in range(4)] for i in range(4)]), ' det H5 =', det([[H[i+j] for j in range(5)] for i in range(5)]))
hil = [det([[F(1, i+j+1) for j in range(n)] for i in range(n)]) for n in range(1, 8)]
print('B: moments 1/(n+1): Hankel determinants up to size 7 all positive:', all(x > 0 for x in hil))
b0, b1 = F(23, 12), F(29, 12)
print('B: beta1/beta0^2 =', b1/b0**2, '= %.4f ; pure gauge theory, every group: 34/3/(11/3)^2 =' % float(b1/b0**2), F(34, 3)/F(11, 3)**2, '= %.4f' % (102/121))
nf = 5; print('B: SU(3) with 5 quark flavours, (11-2nf/3)/4 and (102-38nf/3)/16 =', (11-F(2*nf, 3))/4, (102-F(38*nf, 3))/16)
beta = 250.0; n = 200000; h = math.pi/n; z = tail = 0.0
for i in range(n):
    th = (i+.5)*h; f = 1-math.cos(th); q = 2/math.pi*math.sin(th)**2*math.exp(-beta*f)*h
    z += q; tail += q if f >= .024 else 0
print('C: SU(2) one plaquette, beta=250: whole Haar integral %.3e, bound e^-6 = %.3e, ratio %.1f; true share of F>=0.024: %.4f' % (z, math.exp(-6), math.exp(-6)/z, tail/z))
print('C: 6(5-ln24) = %.6f ; -ln(24 e^-5) = %.4f, ln5 = %.4f' % (6*(5-math.log(24)), 5-math.log(24), math.log(5)))
D = 6.291456
for x in (5.81, 6.0, 6.82, 50.0):
    R = (x+D*D/x)/2; print('C: R(%.2f) = %.4f' % (x, R), end=' ')
print()
phi = lambda w: 6*(w+w*w)*4/25
print('C: Phi(1/25) = %.6f <= 0.04 ; iterates from 1/25 after 5 steps %.3e' % (phi(.04), __import__('functools').reduce(lambda a, _: phi(a), range(5), .04)))
