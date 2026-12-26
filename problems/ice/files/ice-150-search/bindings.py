"""Join each saved bound to the exact frame, energy row and identity.
A manifest checks correspondence, not the mathematical proof. See prove.py.
dainuofei, CC BY 4.0.
"""
from decimal import Decimal
from hashlib import sha256
import json
from sources import HERE, POTS, require, rows, frames, stored

DATA = HERE/'data'
FOLDERS = {'m': DATA, 's': DATA/'extra', 'l': DATA/'late', 'w': DATA/'audit'}
BOUNDS = 'gradient_upper shift_upper row_sum_upper relaxation_upper table_error_upper'.split()
DIGITS = (19,12,9,17,12)


def population(tag):
    return {'m': 86, 's': 18, 'l': 14}.get(tag) or len(rows('data/audit/selection.csv'))


def joined(tag):
    folder = FOLDERS[tag]
    count = population(tag)
    sequence = list(frames(stored(folder/'frames.xyz')))
    values = rows(folder/'energies.csv')
    bounds = rows(DATA/'extra'/'duplicate-bounds.csv' if tag=='l' else folder/'local.csv')
    pairs = rows('data/extra/duplicates.csv') if tag=='l' else [None]*len(values)
    require(len(values)==len(bounds)==len(sequence)==len(pairs)==count*3,tag+' count')
    names = [r['source'] for r in values[:count]]
    require(len(set(names))==count,tag+' sources')
    for j,(block,v,b,match) in enumerate(zip(sequence,values,bounds,pairs)):
        ref = tag+str(j+1)
        lines = block.splitlines()
        meta = dict(x.split('=',1) for x in lines[1].split() if '=' in x)
        require(len(lines)==452 and lines[0]=='450' and str(j+1)==v['row']==b['row'] and
                list(POTS)[j//count]==v['model']==b['model'] and
                POTS[v['model']]==meta['model'] and names[j%count]==meta['source']==v['source']
                and meta['core']==v['core'] and abs(Decimal(meta['E'])-Decimal(v['E']))<Decimal('2e-6'),ref)
        if match:
            require(b['ref']==match['ref'] and all(match[k]==v[k] for k in ('row','model','core','all4')),ref)
        else:
            require(v['source']==b['source'] and v['core']==b['core'],ref)
        for key,cap in zip(BOUNDS,('6.25e-12','1e-6','.0625','1e-8','6e-8')):
            require(0<Decimal(b[key])<Decimal(cap),(ref,key))
        encoded = json.dumps([ref,v,b,match],sort_keys=True,separators=(',',':')).encode()
        ids = [ref,sha256(block.encode()).hexdigest(),sha256(encoded).hexdigest()]
        yield ids,block,v,b


def bound(tag):
    """Return checked records. No optimization or proof is run here."""
    table = [list(r.values()) for r in rows('data/bindings.csv') if r['ref'].startswith(tag)]
    items = list(joined(tag))
    require(table==[x[0] for x in items],tag+' SHA-256 binding')
    return [(x[0][0],*x[1:]) for x in items]


def confirm(items,record,ref):
    """Compare each newly computed outward bound to the archived decimal."""
    from local import B, upper
    require(len(items)==len(BOUNDS),ref)
    result = []
    for name,t,k in zip(BOUNDS,items,DIGITS):
        require(B(record[name])>t.abs_upper(),(ref,name,record[name],str(t)))
        result.append(upper(t,k))
    return result
