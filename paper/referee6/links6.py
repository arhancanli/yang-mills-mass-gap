"""referee6: every file name or folder in the public texts must resolve, in the HQ folder and in the public copy."""
import re, os, sys
HQ = os.path.expanduser('./'); PUB = os.path.expanduser('~/yang-mills-mass-gap-public')
docs = ['README.md', 'EXPERT_SUMMARY.md', 'REDUCTION.md', 'paper/SUMMARY.md', 'paper/PAPER.md', 'paper/APPENDIX.md', 'paper/CHANGES.md', 'step-b/release/README.md', 'step-b/release/ContinuumGap/Frequent.lean', 'step-b/release/ContinuumGap/Gap58.lean', 'step-b/release/ContinuumGap/Join.lean', 'step-b/README.md', 'step-a/ladder/README.md']
ext = r'(?:md|py|lean|log|sh|json|toml|c)'
pat = re.compile(r'(?<![\w/.:@])((?:[\w.+-]+/)+[\w.+*-]*|[\w+-]+\.' + ext + r')(?![\w])')
skip = re.compile(r'^(and|or|https?:|github|arXiv|Phys|n/a|\d)', re.I)
for root in (HQ, PUB):
    every = {}
    for d, ds, fs in os.walk(root):
        ds[:] = [x for x in ds if x not in ('.git', '.lake')]
        for x in ds + fs: every.setdefault(x, []).append(os.path.relpath(os.path.join(d, x), root))
    print('==', 'HQ' if root == HQ else 'PUBLIC'); total = 0
    for doc in docs:
        p = os.path.join(root, doc)
        if not os.path.exists(p): print('MISSING DOC', doc); continue
        for i, line in enumerate(open(p, encoding='utf-8'), 1):
            for m in pat.finditer(line):
                t = m.group(1).rstrip('.'); 
                if skip.match(t) or '://' in line[max(0, m.start()-9):m.start()] or 'github.com' in line[max(0, m.start()-60):m.start()]: continue
                total += 1; base = os.path.dirname(doc)
                cand = [t, os.path.join(base, t)]
                if '*' in t: 
                    import glob
                    if any(glob.glob(os.path.join(root, c)) or glob.glob(os.path.join(root, 'step-b/release/*', t)) for c in cand): continue
                if any(os.path.exists(os.path.join(root, c)) for c in cand): continue
                hits = [h for h in every.get(os.path.basename(t.rstrip('/')), []) if h.endswith(t.rstrip('/'))]
                print('  %s:%d  %-45s %s' % (doc, i, t, 'elsewhere: ' + hits[0] if hits else 'NOT FOUND'))
    print('  tokens looked at:', total)
