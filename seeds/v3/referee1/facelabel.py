# Referee: factor for the cut of the face labels.  W' >= W (1 - eps) gives W <= W'/(1 - eps), not W'(1 + eps).  Size of the difference at the doubled coupling.  usage: facelabel.py v3-folder layer-program tmp 2b NM
import sys, os
V, exe, tmp, b, NM = sys.argv[1:6]; sys.path[:0] = [V, os.path.join(V, '..', 'v2')]; src = open(os.path.join(V, 'slice3.py')).read(); sys.argv = ['x']; so = sys.stdout; r = []
assert src.count('(1+s.ncut2)') == 2
for s1 in (src, src.replace('*(1+s.ncut2)', '/(1-s.ncut2)')):
    S = {'__name__': 'slice3', '__file__': os.path.join(V, 'slice3.py')}; exec(compile(s1, 'slice3', 'exec'), S); sys.stdout = open(os.devnull, 'w'); s = S['Slice'](b, exe, tmp, int(NM), [('c', (0, 0, 0, 0), 1, 8, 8)]); sys.stdout = so; r.append(s.Z((0, 0, 0))[:2]); print('coupling %s: Z_3 %.8f, stated error %.8f, eps for V^2 %.2e' % (b, *r[-1], s.ncut2))
print('upper end of Z_3 grows by the factor 1 + %.1e' % ((r[1][0]+r[1][1])/(r[0][0]+r[0][1])-1))
