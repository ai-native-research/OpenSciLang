"""Compare attachment outputs with sibling originals and recompute phase summaries."""
from pathlib import Path
from csv import DictReader
from math import isclose

for name in ('mask.py','test.py','split_pairs.csv'):
    assert Path(name).read_bytes()==(Path('../bundle523')/name).read_bytes()
for s,n in [('block','blocks'),('color','pairs'),('detail','per_leaf')]:
    for stem in (n,'summary'):
        assert Path(f'{s}_{stem}.csv').read_bytes()==Path(f'../{s}524/{stem}.csv').read_bytes()
assert Path('audit.csv').read_bytes()==Path('../audit524/audit.csv').read_bytes()
def report(name):
    return Path(name).read_text(encoding='utf-8-sig')
assert report('audit_result.md')==report('../audit524/result.md').replace('../bundle523/','')
print('Copied inputs, seven CSV outputs and path-adjusted audit report match.')

def read(name):
    return list(DictReader(report(name+'.csv').splitlines()))
data = {}
for r in read('split_pairs'):
    if r['threshold']=='180' and r['direction']!='both':
        k = r['green']+r['brightness']+('_direct' if r['mode']=='identity' else '_mirrored')
        a = data.setdefault(int(r['recto']),{})
        a[k] = a.get(k,0)+float(r['delta'])/2
for a in data.values():
    for c in ('YY','DY','YD','DD'):
        a[c+'_gain'] = a[c+'_mirrored']-a[c+'_direct']
    a['YY_minus_DD_gain'] = a['YY_gain']-a['DD_gain']
for r in read('detail_per_leaf'):
    if (r['source'],r['mode'])==('YY','vertical'):
        data[int(r['recto'])]['YY_vertical'] = float(r['facing'])-float(r['following'])
def close(x,y):
    assert isclose(float(x),y,rel_tol=0,abs_tol=1e-12)
rows = read('phase_anchors')
assert len(rows)==len(data)==27 and {int(r['anchor']) for r in rows}==set(data)
for r in rows:
    i = int(r['anchor'])
    assert int(r['phase'])==i%3
    for k,x in data[i].items():
        close(r[k],x)
stats = read('phase_summary')
assert len(stats)==len({(r['phase'],r['metric']) for r in stats})==42
for r in stats:
    xs = [data[i][r['metric']] for i in range(3 if r['phase']=='0' else 4 if r['phase']=='1' else 2,32,3) if i in data]
    assert len(xs)==int(r['n'])==9 and int(r['wins'])==sum(x>0 for x in xs)
    close(r['mean'],sum(xs)/9)
print('Independent direction check passed for 27 anchors and 42 summaries.')
