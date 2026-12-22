# Compares, for one coupling, the sums of islice.py (rigorous), second.py (second program) and, if given, the double precision sums of ../slice3.py.
# usage: compare.py b dir [dir of the old sums] [nodp]      nodp: planted error, the factor d_p removed from the squared tail bound of the first program; must be rejected
import json, sys
A = [x for x in sys.argv[1:] if x != 'nodp']; plant = 'nodp' in sys.argv; b, d = A[:2]; a = json.load(open('%s/sums_%s.json' % (d, b))); s = json.load(open('%s/second_%s.json' % (d, b))); bad = 0; rel = 2.1e-9
def test(name, pairs):
    """(value 1, radius 1, value 2): the second value must lie in the enclosure widened by the 1e-9 of both programs"""
    global bad
    pairs = list(pairs); w = max(abs(x-y) for x, r, y in pairs); out = sum(not abs(x-y) <= r+rel*abs(x)+1e-12 for x, r, y in pairs); bad += out; print('  %-60s %4d numbers, largest difference %.1e, outside %d' % (name, len(pairs), w, out))
def roots(name, pairs):
    """sums of squares of the same class of states with another vertical axis: the roots must agree within the roots of the two stated squared errors; prints the largest difference / allowed"""
    global bad
    r = [abs(x[0]**.5-y[0]**.5)/(x[1]**.5+y[1]**.5+1e-9) for x, y in pairs]; bad += sum(q > 1 for q in r); print('  %-60s %4d numbers, largest difference/stated error %.3f' % (name, len(r), max(r)))
print('b = %s: first program against second program' % b)
for k, n in ((0, 'Z_3, 8 twists'), (2, 'first derivative'), (4, 'second derivative')): test(n, ((a['Z'][m][k], a['zrnd']*(1, 40, 1600)[k//2], s['Z'][m][k]) for m in a['Z']))
if a['col']:
    for E in range(4, a['EC']+1, 2):
        K = [k for k in a['col'] if k.endswith('_%d' % E)]; test('column E = %d, three sums, 8 twists' % E, ((a['col'][k][i], (0, 1.1e-9*(a['col'][k][0]*a['col'][k][2])**.5, 0)[i], s['col'][k][i]) for k in K for i in range(3)))
        if any(a['col'][k][3] != s['col'][k][3] for k in K): bad += 1; print('  number of states differs: %d, %d' % (a['col'][K[0]][3], s['col'][K[0]][3]))
    roots('column, other vertical axis (tests the truncation)', [((a['col'][k][0], a['col'][k][4]), (s['col2'][k][0], s['col2'][k][4])) for k in a['col']])
    dp = {'c': 1, 'px': 4, 'py': 4, 'pd': 4, 'p2': 3}; nm = {'c': '0000', 'px': '1100', 'py': '1010', 'pd': '1001', 'p2': '2000'}
    for i, t in ((0, 'value'), (1, 'derivative')):
        q = {k: s['perr'][nm[k]][i]/(a['perr'][k][i]/(dp[k] if plant else 1)) for k in dp}; o = sum(not .7 < x < 1.05 for x in q.values()); bad += o; print('  stated squared tail bounds (%s), second/first by pattern: %s%s' % (t, ' '.join('%s %.3f' % x for x in q.items()), '' if not o else '  OUTSIDE [0.7, 1.05]'))
if a.get('blk'):
    test('blocks, 7 sectors, 8 twists', ((a['blk'][k][0], 0, s['blk'][k][0]) for k in a['blk'])); n = sum(a['blk'][k][2] != s['blk'][k][2] for k in a['blk']); bad += n; e = [s['blk'][k][1]/a['blk'][k][1] for k in a['blk']]; print('    numbers of pairs differ in %d blocks; stated errors second/first %.3f to %.3f' % (n, min(e), max(e))); roots('blocks, other vertical axis', [(a['blk'][k], s['blk2'][k]) for k in a['blk']])
    ab = lambda v: sorted(abs(x[0]) for x in v); test('single strings, 4 x 4 matrices (sorted sizes)', ((x, 0, y) for k in a['str'] for x, y in zip(ab(a['str'][k]), ab(s['str'][k]))))
S = {k: sum(x[0] for x in v) for k, v in a['diag'].items()}; assert set(S) == set(s['diagsum']); test('diagonal elements, sums over classes', ((S[k], 0, s['diagsum'][k]) for k in S))
if len(A) > 2:
    o = json.load(open('%s/sums_%s.json' % (A[2], b))); f = lambda x: '%.1e' % x; t = '  old double precision sums against first program: Z_3 %s; diagonal %s' % (f(max(abs(a['Z'][m][0]-o['Z'][m][0]) for m in a['Z'])), f(max(abs(x[0]-y[0]) for k in a['diag'] for x, y in zip(a['diag'][k], o['diag'][k]))))
    if a['col']: t += '; column %s, blocks %s (relative, 1e-9 is the rounding up)' % (f(max(abs(a['col'][k][i]/o['col'][k][i]-1) for k in a['col'] for i in (0, 2))), f(max(abs(a['blk'][k][0]/o['blk'][k][0]-1) for k in a['blk'])))
    print(t)
print('RESULT compare b = %s%s: %s' % (b, ' with planted error' if plant else '', 'the second program confirms every enclosure' if not bad else 'REJECTED, %d disagree' % bad)); sys.exit(bad > 0)
