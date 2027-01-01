"""python columns.py path/to/proto_elamite.atf
Standalone. Tables, value and simple terminal rules from release115/partial.py.
"""
from fractions import Fraction
import sys, re, hashlib
from pathlib import Path
from collections import Counter

def digest(x):
    return hashlib.sha256(x).hexdigest()
EXPECTED = '43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'

def table(keys, values):
    return dict(zip(('N' + k for k in keys.split()), values))
S = table('08A 01 14 34 48 45', [60, 120, 1200, 7200, 72000, 432000])
D = table('01 14 23 51 51G 54G', [120, 1200, 12000, 120000, 120000, 600000])
B = table('01 14 34 51 54', [120, 1200, 7200, 14400, 144000])
C = table('39C 30D 30C 24 39B 01 14 45 34 48 46', [1, 2, 4, 12, 24, 120, 720, 7200, 21600, 216000, 1296000])
tables = [S, D, B, C, {k + 'B': v for k, v in B.items()}, {k + '@b': v for k, v in C.items() if k not in ('N39C', 'N48', 'N46')}]

def value(q, t):
    total = 0
    for token in q.split():
        m = re.fullmatch('\\[?(\\d+)\\((N[\\w@]+)\\)[#?!\\]]*', token)
        if not m or m[2] not in t:
            return 0
        total += int(m[1]) * t[m[2]]
    return total

def tokens(label):
    return re.sub(r'[#!?\[\]]', '', label).split()

def terminal(label, compounds):
    x = (tokens(label) or ['-'])[-1]
    if re.fullmatch(r'M\d+\S*', x) or (compounds and re.fullmatch(r'\|M\d+.*\|', x)):
        return x
    return '-'

names = 'S D B C B# C#'.split()
for t in tables:
    if 'N01' in t:
        t['N02'] = t['N01']

def parse(block):
    cols = [[]]
    side = None
    gaps = []
    for line in block.splitlines():
        l = line.strip()
        if l.startswith('@column'):
            if side == '@reverse':
                cols.append([])
        elif l.startswith('@'):
            side = l.split()[0]
        elif side in ('@obverse','@reverse'):
            if l.startswith('$') and re.search('broken|missing',l):
                gaps.append(l)
            if not re.match(r'^\d',l):
                continue
            body = l.partition(' ')[2]
            a,c,q = body.partition(',')
            if not c:
                m = re.search(r'(?<!\S)\[?(?:\d+|n)\([Nn]',body)
                if not m:
                    continue
                a,q = body[:m.start()],body[m.start():]
            if q.strip():
                assert side == '@obverse' or len(cols)>1 or block.count('@column')<2
                cols[0 if side=='@obverse' else -1].append((a.strip(),q.strip()))
    return cols,gaps

def readable(row):
    return all(re.fullmatch(r'\[?\d+\(N[\w@]+\)[#?!\]]*',x) for x in row[1].split())

def fmt(x):
    return str(Fraction(x,120))

def groups(src,dst,pool,unique):
    def norm(x):
        return 'M054' if pool and x=='M003~b' else x
    def end(a):
        return norm(terminal(a,False))
    targets = [set(map(norm,tokens(a))) if unique else {end(a)} for a,v in dst]
    source = Counter()
    target = Counter()
    matched = [0]*len(dst)
    for a,v in src:
        x = end(a)
        source[x] += v
        js = [j for j,r in enumerate(targets) if x!='-' and x in r]
        if len(js)==1:
            matched[js[0]] += v
    for a,v in dst:
        target[end(a)] += v
    exact = '-' not in source and '-' not in target and source==target
    print('   ', 'pooled' if pool else 'literal', 'unique-token' if unique else 'terminal',
          'pred/actual', ' '.join(f'{end(a)}:{fmt(p)}=>{fmt(v)}' for p,(a,v) in zip(matched,dst)),
          'hits',sum(p==v for p,(a,v) in zip(matched,dst)), 'unassigned',fmt(sum(source.values())-sum(matched)))
    if not unique:
        print('     grouped source/target', ' '.join(f'{x}:{fmt(source[x])}=>{fmt(target[x])}' for x in sorted(source.keys()|target.keys())), 'equal',exact)

def run(raw):
    if digest(raw)!=EXPECTED:
        raise ValueError('Expected release115 ATF bytes')
    blocks = re.split('(?m)^&',raw.decode())[1:]
    assert len(set(b.split()[0] for b in blocks))==len(blocks)==1597
    print('1597 records',digest(raw),'units N01; N02=N01; no split. Counts O then R columns.')
    print('Gaps or unreadable fields: sums describe readable rows ONLY. No imputation.')
    tally = Counter()
    for b in blocks:
        k = b.split()[0]
        cols,gaps = parse(b)
        if len(cols)<3:
            continue
        tally['multiR']+=1
        clean = [list(filter(readable,c)) for c in cols]
        bad = [(i,q) for i,c in enumerate(cols) for a,q in c if not readable((a,q))]
        print('\n',k,'fields',list(map(len,cols)),'readable',list(map(len,clean)), 'gaps',len(gaps))
        if len(cols[-1])<2:
            print(' EXCLUDE <2 final fields')
            continue
        tally['twoFields']+=1
        if bad:
            print(' omissions (column,amount)',bad)
        if len(clean[-1])<2:
            print(' EXCLUDE <2 readable final amounts')
            continue
        tally['twoReadable']+=1
        for i,col in enumerate(clean):
            print(' column',i,'terminal and readable notation',
                  ' | '.join(terminal(a,False)+' '+q for a,q in col))
        rows = sum(clean,[])
        options = {}
        for name,t in zip(names,tables):
            v = tuple(value(q,t) for a,q in rows)
            if min(v)>0:
                options.setdefault(v,[]).append(name)
        if not options:
            # Formal sums only. Never convert between incompatible systems.
            for label,cut in [('last',len(rows)-len(clean[-1])),('whole',len(clean[0]))]:
                for pool in (False,True):
                    for side,part in [('source',rows[:cut]),('target',rows[cut:])]:
                        signs = {}
                        for a,q in part:
                            x = terminal(a,False)
                            if pool and x=='M003~b':
                                x = 'M054'
                            for count,sign in re.findall(r'(\d+)\((N[\w@]+)\)',q):
                                signs.setdefault(x,Counter())['N01' if sign=='N02' else sign]+=int(count)
                        print(' formal',label,'pool',pool,side,'total',dict(sum(signs.values(),Counter())),
                              'groups',{x:dict(c) for x,c in signs.items()})
            print(' EXCLUDE no common table',sorted(set(x for a,q in rows for x in q.split())))
            continue
        strict = not bad and not gaps and all(clean)
        print(' STRICT' if strict else ' EXCLUDE from strict; readable subtotal only',
              'N02 fields',sum('(N02)' in q for a,q in rows))
        tally['common']+=1
        tally['noOmissions']+=int(not bad)
        tally['strict']+=int(strict)
        for v,ts in options.items():
            data = [(a,x) for (a,q),x in zip(rows,v)]
            n,m = len(clean[0]),len(clean[-1])
            print(' tables',','.join(ts),'O earlyR finalR',*[fmt(sum(z)) for z in (v[:n],v[n:-m],v[-m:])])
            for label,cut in [('last',len(rows)-m),('whole',n)]:
                left,right = sum(v[:cut]),sum(v[cut:])
                print(' ',label,'mass',fmt(left),fmt(right),'delta',fmt(left-right),'equal',left==right)
                for pool in (False,True):
                    for unique in (False,True):
                        groups(data[:cut],data[cut:],pool,unique)
    print('\nCounts',dict(tally))

if __name__=='__main__':
    run(Path(sys.argv[1]).read_bytes())
