# Compares, for one coupling, the sums of islice.py (rigorous), second.py (second program) and, if given, the double precision sums of ../slice3.py.   usage: compare.py b dir [dir of the old sums]
import json, sys, itertools
b, d = sys.argv[1:3]; a = json.load(open('%s/sums_%s.json' % (d, b))); s = json.load(open('%s/second_%s.json' % (d, b))); f = lambda *v: ' '.join('%.1e' % x for x in v); bad = 0; rel = 2.1e-9
def test(name, pairs):
    """pairs: (value 1, radius 1, value 2): the second value must lie in the enclosure widened by the 1e-9 of both programs"""
    global bad
    pairs = list(pairs); w = max(abs(x-y) for x, r, y in pairs); out = sum(not abs(x-y) <= r+rel*abs(x)+1e-12 for x, r, y in pairs); bad += out; print('  %-46s %5d numbers, largest difference %.1e, outside %d' % (name, len(pairs), w, out))
print('b = %s: first program against second program' % b)
for k, n in ((0, 'Z_3, 8 twists'), (2, 'first derivative'), (4, 'second derivative')): test(n, ((a['Z'][m][k], a.get('zrnd', 0)*(1, 40, 1600)[k//2], s['Z'][m][k]) for m in a['Z']))
if a['col']:
    for E in range(4, a['EC']+1, 2):
        K = [k for k in a['col'] if k.endswith('_%d' % E)]; test('column E = %d, three sums, 8 twists' % E, ((a['col'][k][i], (0, 1.1e-9*(a['col'][k][0]*a['col'][k][2])**.5, 0)[i], s['col'][k][i]) for k in K for i in range(3)))
        if any(a['col'][k][3] != s['col'][k][3] for k in K): bad += 1; print('  number of states differs: %d, %d' % (a['col'][K[0]][3], s['col'][K[0]][3]))
        print('    squared truncation error, second/first: %.3f to %.3f; of the derivative %.3f to %.3f' % tuple(g(s['col'][k][i]/a['col'][k][i] for k in K) for i in (4, 5) for g in (min, max)))
if a.get('blk'):
    test('blocks, 7 sectors, 8 twists', ((a['blk'][k][0], 0, s['blk'][k][0]) for k in a['blk'])); n = sum(a['blk'][k][2] != s['blk'][k][2] for k in a['blk']); bad += n; print('    numbers of pairs differ in %d blocks; errors second/first %.3f to %.3f' % (n, *(g(s['blk'][k][1]/a['blk'][k][1] for k in a['blk']) for g in (min, max))))
    ab = lambda v: sorted(abs(x[0]) for x in v); test('single strings, 4 x 4 matrices (sorted sizes)', ((x, 0, y) for k in a['str'] for x, y in zip(ab(a['str'][k]), ab(s['str'][k]))))
S = {k: sum(x[0] for x in v) for k, v in a['diag'].items()}; assert set(S) == set(s['diagsum']); test('diagonal elements, sums over classes', ((S[k], 0, s['diagsum'][k]) for k in S))
if len(sys.argv) > 3:
    o = json.load(open('%s/sums_%s.json' % (sys.argv[3], b))); print('  old double precision sums against first program: Z_3 %s;' % f(max(abs(a['Z'][m][0]-o['Z'][m][0]) for m in a['Z'])), 'diagonal %s;' % f(max(abs(x[0]-y[0]) for k in a['diag'] for x, y in zip(a['diag'][k], o['diag'][k]))), 'column %s, blocks %s' % (f(max(abs(a['col'][k][i]-o['col'][k][i]) for k in a['col'] for i in range(3))), f(max(abs(a['blk'][k][0]-o['blk'][k][0]) for k in a['blk']))) if a['col'] else '')
print('RESULT compare b = %s: %s' % (b, 'all numbers of the second program lie in the enclosures' if not bad else '%d DISAGREE' % bad)); sys.exit(bad > 0)
