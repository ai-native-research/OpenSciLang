"""Run python dominance.py in this directory. Standard library only."""
import csv
from decimal import Decimal as D, getcontext
from itertools import permutations, product
from statistics import pstdev

getcontext().prec = 50
grids = ('1','4','8')
cells, genuine = {}, {}
with open('cells.csv', newline='', encoding='utf-8-sig') as f:
    for r in csv.DictReader(f):
        q,a,b,g = (r[k] for k in ('quire','early','late','grid'))
        pair = cells.setdefault((q,a,b), {})
        assert g not in pair
        pair[g] = D(r['visual'])
        assert pair.setdefault('text', D(r['text'])) == D(r['text'])
        if r['genuine']=='1':
            assert genuine.setdefault(q,{}).setdefault(a,b)==b

groups = {}
for q, pairs in genuine.items():
    groups[q] = [tuple((q,a,b) for a,b in zip(pairs,p)) for p in permutations(pairs.values())]
groups['all'] = [sum(parts,()) for parts in product(*groups.values())]
assert len(groups['all']) == 288
keys = ('text',)+grids
with open('dominance.csv','w',newline='',encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['scope','id','genuine','mapping','text','V1','V4','V8','delta_text','delta_V1','delta_V4','delta_V8','visual_win','text_loss','counterexample','min_gain_sd'])
    for scope, assignments in groups.items():
        totals = [tuple(sum(cells[p][k] for p in assignment) for k in keys) for assignment in assignments]
        sd = [pstdev(col) for col in list(zip(*totals))[1:]]
        winners = []
        visual_count = 0
        for i,(assignment,t) in enumerate(zip(assignments, totals)):
            mapping = ' '.join(f'{q}:{a}->{b}' for q,a,b in assignment)
            delta = [x-y for x,y in zip(t,totals[0])]
            win, loss = min(delta[1:])>0, delta[0]<0
            visual_count += win
            score = min(x/s for x,s in zip(delta[1:],sd))
            w.writerow([scope,i,int(i==0),mapping,*t,*delta,int(win),int(loss),int(win and loss),score])
            if win and loss:
                winners.append((score,i))
        print(scope,len(totals),visual_count,len(winners),max(winners,default=None))
        if scope=='all':
            print([float(s) for s in sd])

