"""Run python check.py ZL3b-n.txt from this directory. No third-party dependencies."""
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean

import sys
source = Path(sys.argv[1])
blocks = {'HA1': 'ABCDEFG', 'BB2': 'M', 'SB3': 'T'}
lookup = {q: b for b, qs in blocks.items() for q in qs}


def parse(raw):
    tags = {}
    words = defaultdict(list)
    for line in raw.decode().splitlines():
        label, end, body = line.partition('>')
        if not end:
            continue
        page = re.fullmatch(r'<f([0-9]+)([rv])(?:[.]([0-9]+),.P.*)?', label)
        if not page:
            continue
        key = int(page[1]), page[2]
        if page[3] is None:
            tags[key] = dict(re.findall(r'[$]([A-Z])=([^>\s]+)', body))
        elif body and body[0].isspace():
            s = re.sub(r'<![^>]*>', '', body.lstrip())
            s = re.sub(r'\[([^\]]*)\]', lambda x: x[1].partition(':')[0], s)
            s = re.sub(r'<[^>]+>', ' ', s)
            for part in s.replace(',', ' ').replace('.', ' ').split(' '):
                w = ''.join(c for c in part if 'a' <= c <= 'z')
                if w:
                    words[key].append(w)
    return tags, words


def bigrams(tokens):
    counts = Counter()
    for w in tokens:
        s = '^' + w + '$'
        counts.update(s[i:i+2] for i in range(len(s)-1))
    return counts


def cosine(a, b):
    dot = sum(x*b[k] for k, x in a.items())
    return dot / math.sqrt(sum(x*x for x in a.values()) * sum(y*y for y in b.values()))


def scores(pages):
    a, b, c, d = map(bigrams, pages)
    rr, rv, vr, vv = (cosine(x, y) for x in (a, b) for y in (c, d))
    base = (rr+vv)/2
    return dict(rr=rr, rv=rv, vr=vr, vv=vv, rv_excess=rv-base,
                vr_excess=vr-base, rv_minus_vr=rv-vr, delta=(rv+vr-rr-vv)/2)


def describe(rows):
    if not rows:
        return dict(n=0)
    out = dict(n=len(rows), positive=sum(r['delta'] > 0 for r in rows))
    for k in ('rr','rv','vr','vv','rv_excess','vr_excess','rv_minus_vr',
              'delta','prefix_delta','suffix_delta','length_delta'):
        out[k] = mean(r[k] for r in rows)
    if len(rows)>1:
        for k in ("delta","rv_minus_vr"):
            vals = [mean(t[k] for t in rows if t is not r) for r in rows]
            out["omit_sheet_range_"+k] = [min(vals),max(vals)]
    matched = [r for r in rows if r['controls']]
    out['matched_n'] = len(matched)
    if matched:
        for k in ('delta','rv_excess','vr_excess'):
            out['matched_'+k] = mean(r[k] for r in matched)
            out['control_'+k] = mean(r['controls'][k] for r in matched)
    return out


def main():
    data = source.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    assert digest == 'bf5b6d4ac1e3a51b1847a9c388318d609020441ccd56984c901c32b09beccafc'
    tags, words = parse(data)
    orders = defaultdict(list)
    groups = defaultdict(list)
    for (i, side), t in tags.items():
        q = t['Q']
        if side != 'r' or q not in lookup:
            continue
        orders[q].append(i)
        assert all(tags[i,'v'][k] == t[k] for k in 'QB')
        groups[q,t['B']].append(i)

    rows = []
    for q, order in orders.items():
        eligible = [i for i in order if all(
            ''.join(tags[i,s].get(k,'') for k in 'ILH') == lookup[q]
            and len(words[i,s]) >= 20 for s in 'rv')]
        def pages(i,j):
            return [words[x,s] for x in (i,j) for s in 'rv']
        for (quire, sheet), leaves in groups.items():
            if q != quire or len(leaves) != 2 or not set(leaves) <= set(eligible):
                continue
            i,j = leaves
            gap = order.index(j)-order.index(i)
            seq = pages(i,j)
            sizes = list(map(len, seq))
            n = min(sizes)
            def ratio(x,y):
                return min(x,y)/max(x,y)
            a,b,c,d = sizes
            length = (ratio(a,d)+ratio(b,c)-ratio(a,c)-ratio(b,d))/2
            others = [scores(pages(x,y)) for x,y in zip(order,order[gap:])
                      if x in eligible and y in eligible and tags[x,'r']['B'] != tags[y,'r']['B']]
            controls = {k:mean(o[k] for o in others) for k in others[0]} if others else {}
            rows.append(dict(block=lookup[q], quire=q, sheet=sheet, leaves=leaves,
                             gap=gap, tokens=sizes, **scores(seq),
                             prefix_delta=scores([s[:n] for s in seq])['delta'],
                             suffix_delta=scores([s[-n:] for s in seq])['delta'],
                             length_delta=length, control_n=len(others), controls=controls))
    result = dict(sha256=digest, surviving_order=orders, sheets=rows)
    for name, subset in [('all',rows), ('nonadjacent',[r for r in rows if r['gap']>1]),
                         ('adjacent',[r for r in rows if r['gap']==1])]:
        by_q = {q:describe([r for r in subset if r['quire']==q]) for q in lookup}
        result[name] = dict(pooled=describe(subset), by_quire=by_q,
            by_block={b:describe([r for r in subset if r['block']==b]) for b in blocks},
            omit_quire={q:describe([r for r in subset if r['quire']!=q])['delta']
                        for q in lookup if by_q[q]['n'] and by_q[q]['n']<len(subset)})
    Path('result.json').write_text(json.dumps(result,indent=2)+'\n', encoding='utf8')


if __name__ == '__main__':
    main()

