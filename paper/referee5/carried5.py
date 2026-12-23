# Referee 5: are the replacement texts of referee4/REPORT.md really in the present files? sentence by sentence
import re,difflib
R=open('../referee4/REPORT.md').read()
docs={n:open('../'+n).read() for n in ('PAPER.md','APPENDIX.md','SUMMARY.md')}
norm=lambda s:re.sub(r'\s+',' ',s.replace('*','')).strip()
allt=norm(' '.join(docs.values()))
cur=None; out={}
for line in R.split('\n'):
    m=re.match(r'\*\*(R\d+)\.\*\*',line)
    if m: cur=m.group(1)
    if line.startswith('## 4'): cur='R14'
    if line.startswith('## 5'): cur='sec5'
    if line.startswith('>') and cur:
        for s in re.split(r'(?<=[.;:])\s+',norm(line.lstrip('> '))):
            if len(s)>45: out.setdefault(cur,[]).append(s)
sents=[t for t in re.split(r'(?<=[.;:|])\s+',allt) if len(t)>25]
for k in out:
    miss=[s for s in out[k] if s not in allt]
    print(k,'sentences',len(out[k]),'verbatim',len(out[k])-len(miss))
    for s in miss:
        b=max(sents,key=lambda t:difflib.SequenceMatcher(None,s,t).quick_ratio() if abs(len(t)-len(s))<len(s) else 0)
        print('   MISSING %.2f'%difflib.SequenceMatcher(None,s,b).ratio(),'|',s[:170])
