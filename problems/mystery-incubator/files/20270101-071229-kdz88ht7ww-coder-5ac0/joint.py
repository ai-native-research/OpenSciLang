"""Round 526 physical imaging | CC BY 4.0 | python joint.py [--verify]
Local inputs from audit526 (stack), faces526 and stack526 (details).
Sources ordered green then light. Signs use unrounded r/v averages.
"""
import csv
import io
import sys
from itertools import product
from statistics import mean

controls = ('raw', 'detail')
pairs = ('YY', 'DY', 'YD', 'DD')
leaves = sorted(set(range(2, 32)) - {11, 12, 13})
boundary = {8, 9, 16, 17, 24, 25}
metrics = ('stack', 'facing', 'stack_minus_facing')
verify = sys.argv[1:] == ['--verify']

def read(path):
    data = {}
    with open(path, newline='', encoding='utf-8') as f:
        for r in csv.DictReader(f):
            i = int(r['i'] if 'i' in r else r['target'][:-1])
            k = r.get('control', 'raw'), r['sources'], i, r['side']
            assert k not in data, k
            data[k] = r
    return data

def emit(path, rows):
    buf = io.StringIO(newline='')
    w = csv.DictWriter(buf, fieldnames=rows[0], lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    if verify:
        with open(path, encoding='utf-8') as f:
            assert f.read() == buf.getvalue(), path
    else:
        with open(path, 'w', newline='', encoding='utf-8') as f:
            f.write(buf.getvalue())

a, f, ref = map(read, ('stack.csv', 'faces_details.csv', 'stack_details.csv'))
assert a.keys() == f.keys() == set(product(controls, pairs, leaves, 'rv'))
assert ref.keys() == set(product(['raw'], pairs, leaves, ('r','v','paired')))
errors = []
for (c,p,i,s), r in ref.items():
    assert int(r['boundary']) == int(i in boundary)
    rows = [a[c,p,i,t] for t in ('rv' if s == 'paired' else s)]
    if s != 'paired':
        for name in ('under','opposite'):
            assert rows[0][name] == r[name+'_i']
    for field in ('direct_under','direct_opposite','direct','horizontal_under',
                  'horizontal_opposite','horizontal','direct_minus_horizontal'):
        col = field + '_delta' if field in ('direct','horizontal') else field
        err = abs(mean(float(x[col]) for x in rows) - float(r[field]))
        assert err <= 1e-12, (p,i,s,field,err)
        errors.append(err)
print('Raw stack:', len(ref), 'rows, max abs error', max(errors))

values = {}
for k,x in a.items():
    c,p,i,s = k
    y = f[k]
    assert y['target'] == str(i)+s and x['cells'] == y['cells']
    other = 'v' if s == 'r' else 'r'
    assert y['facing'] == x['opposite']+other and y['nonfacing'] == x['under']+other
    values[k] = float(x['direct_minus_horizontal']), float(y['gain'])

def excess(yy,dy,yd,dd):
    return (yy+dd-yd-dy)/2

for c,i,s in product(controls, leaves, 'rv'):
    values[c,'excess',i,s] = tuple(excess(*v) for v in zip(*(values[c,p,i,s] for p in pairs)))

details, paired, summary = [], [], []
groups = {'all': leaves, **{f'mod3_{j}':[i for i in leaves if i%3 == j] for j in range(3)},
          'boundary':sorted(boundary), 'other':[i for i in leaves if i not in boundary]}
for c,p in product(controls, ('excess',)+pairs):
    key = dict(control=c, sources=p)
    by_leaf = {}
    for i in leaves:
        base = dict(**key, i=i, mod3=i%3, boundary=int(i in boundary))
        sides = []
        for s in 'rv':
            x,y = values[c,p,i,s]
            sides.append((x,y,x-y))
            details.append(dict(**base, side=s, **dict(zip(metrics,sides[-1]))))
        row = by_leaf[i] = dict(zip(metrics,map(mean,zip(*sides))))
        signs = {m+'_sign': '+' if v>0 else '-' if v<0 else '0' for m,v in row.items()}
        paired.append(dict(**base, **row, **signs))
    for group, ids in groups.items():
        rec = dict(**key, group=group, n=len(ids))
        for m in metrics:
            v = [by_leaf[i][m] for i in ids]
            rec[m+'_mean'] = mean(v)
            rec[m+'_positive'] = sum(x>0 for x in v)
            rec[m+'_negative'] = sum(x<0 for x in v)
            rec[m+'_zero'] = v.count(0)
        summary.append(rec)
        if p == 'excess':
            print(c,group,len(ids),*(f"{rec[m+'_mean']:+.5f} ({rec[m+'_positive']}+)" for m in metrics))
for name, rows in [('joint_details',details),('joint_leaves',paired),('joint_summary',summary)]:
    emit(name+'.csv',rows)
    print('Verified' if verify else 'Wrote',name,len(rows))
