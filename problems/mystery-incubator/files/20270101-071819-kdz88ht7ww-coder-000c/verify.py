import csv
def data(name):
    with open(name,newline='') as stream:
        return list(csv.DictReader(stream))
def key(r):
    return tuple(r[k] for k in ('sources','i','side','d'))
a=data('audit528/audit.csv')
b={key(r):r for r in data('test528/sides.csv') if r['mask']=='green' and r['control']=='detail'}
assert len(a)==len(b)==len(set(map(key,a)))==320
assert all(r['cells']==b[key(r)]['cells'] for r in a)
err=max(abs(float(r[m])-float(b[key(r)][m])) for r in a for m in 'SF')
assert err<1e-12
print('640 comparisons, max error',err)
