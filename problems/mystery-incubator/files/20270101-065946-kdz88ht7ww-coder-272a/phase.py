"""Run from this directory with python -B phase.py."""
import csv
from math import isfinite
from statistics import mean

def read(name):
    with open(name, newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))

def save(name, rows):
    with open(name, 'w', newline='', encoding='utf8') as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)

def check(x, y):
    if not abs(x-y) <= 1e-12:
        raise ValueError((x,y))

anchors = sorted(set(range(2,32)) - {11,12,13})
channels = ('YY','DY','YD','DD')
scores = {}
for r in read('split_pairs.csv'):
    i = int(r['recto'])
    if r['threshold'] != '180' or i not in anchors:
        continue
    k = i, r['green']+r['brightness'], r['mode'], r['direction']
    assert k not in scores
    a,b,d = map(float,(r['previous'],r['following'],r['delta']))
    check(a-b,d)
    scores[k] = a,b,d
assert len(scores) == 648

vertical = {}
for r in read('detail_per_leaf.csv'):
    if r['source']=='YY' and r['mode']=='vertical':
        i = int(r['recto'])
        assert i not in vertical
        vertical[i] = float(r['delta'])
        check(vertical[i],float(r['facing'])-float(r['following']))
assert sorted(vertical)==anchors

rows, summary = [], []
for phase in range(3):
    group = [i for i in anchors if i%3==phase]
    assert len(group)==9 and len({i+j for i in group for j in (-1,0,1)})==27
    block = []
    for i in group:
        row = dict(phase=phase,anchor=i)
        for c in channels:
            for label,mode in [('mirrored','horizontal'),('direct','identity')]:
                both,rv,vr = [scores[i,c,mode,d] for d in ('both','rv','vr')]
                for x,y,z in zip(both,rv,vr):
                    check(x,(y+z)/2)
                row[c+'_'+label] = both[0]-both[1]
            row[c+'_gain'] = row[c+'_mirrored']-row[c+'_direct']
        row['YY_minus_DD_gain'] = row['YY_gain']-row['DD_gain']
        row['YY_vertical'] = vertical[i]
        block.append(row)
    rows.extend(block)
    for metric in list(block[0])[2:]:
        vals = [r[metric] for r in block]
        assert all(map(isfinite, vals))
        summary.append(dict(phase=phase,metric=metric,n=len(vals),
                            wins=sum(x>0 for x in vals),mean=mean(vals)))

index = {r['anchor']:r for r in rows}
assert sorted(index)==anchors
audit = read('audit.csv')
assert [int(r['anchor']) for r in audit]==[i for i in anchors if i%3==2]
for r in audit:
    for k in list(r)[2:]:
        check(index[int(r['anchor'])][k],float(r[k]))
for r in read('color_pairs.csv'):
    if r['predictor']=='green':
        check(index[int(r['recto'])][r['source']+'_'+r['mode']],float(r['delta']))
v = next(r for r in read('detail_summary.csv') if r['source']=='YY' and r['mode']=='vertical')
assert sum(x>0 for x in vertical.values())==int(v['wins'])
check(mean(vertical.values()),float(v['mean_delta']))
save('phase_anchors.csv',rows)
save('phase_summary.csv',summary)
print('Verified 216 combined contrasts, phase 2 audit, green and vertical controls.')
