import csv
import numpy as np
from run import medians, LEVELS
def read(path):
    with open(path,newline='') as file:
        return list(csv.DictReader(file))
def scores(rows):
    return {tuple(r[k] for k in ('group','leaf','side','pair','d')):np.array([float(r[k]) for k in ('F','S','rho','E')]) for r in rows}
rows=read('scores.csv')
assert len(rows)==2752
ref=scores(read('../check530/scores.csv'))
for alpha in LEVELS:
    s=scores([r for r in rows if float(r['alpha'])==alpha])
    assert s.keys()==ref.keys() and len(s)==688
    if alpha==0:
        err=np.max([abs(s[k]-ref[k]) for k in s],axis=0)
        print('max errors',err)
        assert err.max()<1e-12
    print(alpha, [round(np.mean([v[3] for k,v in s.items() if k[0]==group and k[4]=='1' and k[3]==pair]),6) for group in 'AB' for pair in ('YY','DY','YD','DD')])
rng=np.random.default_rng(531)
hist=np.zeros((16,16,511),dtype=np.int64)
samples=[rng.integers(-20,21,size=i%13) for i in range(256)]
for h,x in zip(hist.reshape(-1,511),samples):
    np.add.at(h,x+255,1)
c=rng.integers(0,11,size=(16,16))
m=medians(hist,(c,np.full_like(c,10)))
for k,a in enumerate((0,1,5,10)):
    for i,x in enumerate(samples):
        shift=a*c[:,::-1].flat[i]
        expected=np.median(np.r_[np.repeat(x,100-shift),np.repeat(x-8,shift)]) if x.size else np.nan
        np.testing.assert_equal(m[k].flat[i],expected)
print('1024 median checks passed')
