"""Run python -B parts.py from this directory. Standard library only."""
import csv
from math import isclose
from statistics import mean

sources = ('YY', 'DY', 'YD', 'DD')
groups = {s: {} for s in sources}
with open('block_blocks.csv', newline='', encoding='utf-8') as stream:
    for row in csv.DictReader(stream):
        if (row['mode'], row['disjoint']) != ('horizontal', '1'):
            continue
        group = groups[row['sources']]
        key = tuple(int(row[k]) for k in ('quire','r1','r2','v1','v2'))
        q,a,b,c,d = key
        assert key not in group and b == a+1 and c == a-1 and d == a
        x,y,own,far = (float(row[k]) for k in ('s11','s22','s12','s21'))
        facing = (x+y)/2
        delta = float(row['delta'])
        for actual, expected in [(x+y,float(row['true'])), (own+far,float(row['cross'])),
                                 ((facing-own)+(facing-far),delta)]:
            assert isclose(actual, expected, rel_tol=0, abs_tol=1e-14)
        group[key] = dict(facing=facing, own=own, far=far,
                          facing_minus_own=facing-own, facing_minus_far=facing-far, swap=delta)

keys = sorted(groups['YY'])
assert len(keys) == 8 and len({i for k in keys for i in k[1:]}) == 24
assert all(sorted(g) == keys for g in groups.values())

def summarize(label, rows):
    result = dict(sources=label, n=len(rows))
    for field in rows[0]:
        values = [r[field] for r in rows]
        result[field] = mean(values)
        if field in ('facing_minus_own','facing_minus_far','swap'):
            result[field+'_positive'] = sum(v>0 for v in values)
            result[field+'_ties'] = values.count(0)
    assert abs(result['swap']-result['facing_minus_own']-result['facing_minus_far']) < 1e-14
    return result

summary = [summarize(s, list(groups[s].values())) for s in sources]
for old,new in [('YY','YD'),('DY','DD')]:
    paired = []
    for key in keys:
        before, after = groups[old][key], groups[new][key]
        paired.append({k:after[k]-before[k] for k in before})
    summary.append(summarize(new+'-'+old, paired))

with open('parts.csv','w',newline='',encoding='utf-8') as stream:
    writer = csv.DictWriter(stream, fieldnames=summary[0])
    writer.writeheader()
    writer.writerows(summary)
with open('parts.csv',newline='',encoding='utf-8') as stream:
    assert list(csv.DictReader(stream)) == [{k:str(v) for k,v in r.items()} for r in summary]
print('Checked 32 blocks, 2 paired comparisons and CSV round trip.')
