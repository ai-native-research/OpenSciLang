#!/usr/bin/env python3
"""A posteriori check of changing the strict 3.5 A neighbour cutoff, TIP4P.
No coordinates or potential parameters are changed. dainuofei, CC BY 4.0.
"""
from decimal import Decimal
from bindings import bound
from sources import stored, OUT, rows, require
from strict import SAVED, UNIT, B, frames, integer, write_csv, verify_frame, decide, neighbours
from cores import precise


def contact(pos,delta,ref):
    # At 3.5 A, measure the two observed S-bond changes. Then toggle
    # only 25--149, a symmetric change of neighbour lists at fixed O.
    g, = neighbours(pos,delta)
    x,y = 25,149
    dist = sum((u-v)**2 for u,v in zip(pos[x],pos[y]))
    dist = B(dist).sqrt()/UNIT
    for mode in ('actual','toggle'):
        if mode=='toggle':
            g[x]^={y}
            g[y]^={x}
        kind,core = decide(pos,g,delta)
        yield [ref,mode,dist.str(11),int(y in g[x]),len(g[x]),
               precise(pos,g,111,58).str(11),precise(pos,g,115,25).str(11),
               kind[111],kind[115],len(core),' '.join(map(str,core))]


def compare():
    data = []
    toggled = []
    curves = []
    for tag in 'ms':
        for ref,block,v,r in bound(tag):
            if v['model']!='T':
                continue
            (_,atoms), = frames(block)
            # The published shift is strictly below this enlarged box half-width.
            half_width = str(Decimal(r['shift_upper'])+Decimal('1e-12'))
            delta = B(half_width)
            require(delta>B(r['shift_upper']) and delta<B('1e-6'),ref)
            counts = []
            for milli in (3499,3500,3501):
                _,_,core,_ = verify_frame(atoms,delta,milli*UNIT//1000)
                counts.append(len(core))
            require(counts[1]==int(v['all4']),ref)
            if ref in ('m79','m81'):
                pos = [tuple(map(integer,t)) for t in atoms[::3]]
                toggled.extend(contact(pos,delta,ref))
            e,err = Decimal(v['E']), Decimal(r['table_error_upper'])
            require(0<err<Decimal('6e-8'),ref+' error')
            data.append((ref,half_width,*counts,e-err,e+err))
    require(len(data)==104 and len(toggled)==4,'selection')
    for index,cut in enumerate(('3.499','3.500','3.501')):
        for n in (10,15):
            sides = []
            for yes in (False,True):
                s = [r for r in data if (r[index+2]>=n)==yes]
                require(s,'one empty side at '+cut)
                sides.append((min(s,key=lambda r:r[-2])[0], min(r[-2] for r in s),
                              min(r[-1] for r in s)))
            (u,a,b),(i,c,d) = sides
            curves.append([cut,n,u,i,c-b,d-a])
    return data,toggled,curves


def window(data,curves):
    """Prove the strict-15 T step within [3.499,3.501] for this finite set.

    Discard a minimum only if its certified lower bound exceeds the highest
    upper bound of three particular competitors. Verify the competitors
    continue to cover both classes over this whole radius range.
    """
    high = max(r[-1] for r in data if r[0] in ('m77','m79','m81'))
    selected = {r[0]:r for r in data if r[-2]<=high}
    require(set(selected)=={'m77','m79','m81','m83','m85'},'energy screen')
    rest = min(r[-2] for r in data if r[0] not in selected)
    require(rest>high,'missing energy separation')
    blocks = list(frames((stored('data/frames.xyz')).read_text(encoding='utf8')))
    results = []
    for name,r in selected.items():
        _,atoms = blocks[int(name[1:])-1]
        pos = [tuple(map(integer,t)) for t in atoms[::3]]
        delta = B(r[1])
        # The test intentionally allows ANY subset of edges whose possible
        # length intersects the *whole* range, including infeasible graphs.
        graphs = list(neighbours(pos,delta,half=UNIT//1000))
        sizes = {}
        for g in graphs:
            label,group = decide(pos,g,delta)
            link = 149 in g[25]
            sizes.setdefault(link,set()).add(len(group))
            if name=='m79':
                require((label[115]=='Ih')==(not link),'tag of molecule 115')
        if name=='m79':
            require(sizes=={False:{15},True:{14}}, 'cutoff-changing pair')
            d = B(sum((u-v)**2 for u,v in zip(pos[25],pos[149]))).sqrt()/UNIT
            movement = 2*B(3).sqrt()*delta
            low,high_r = '3.49951661','3.49951728'
            require(B(low)<d-movement and d+movement<B(high_r),'cutoff bracket')
            require(B('3.499')<B(low) and B(high_r)<B('3.501'),'window')
        else:
            require(set.union(*sizes.values())==({16} if name=='m81' else {14}),
                    (name,sizes))
            low,high_r = '',''
        sizes_by_link = [' '.join(map(str,sorted(sizes.get(k,())))) for k in (False,True)]
        results.append([name,len(graphs),*sizes_by_link,low,high_r,high,rest])
    # lower half: m79 joins m81 on the ice side, m77 is available otherwise.
    # upper half: m79 is ice-free, while m81 is ice. All five candidates
    # have certified upper bound <= high. Recompute bounds without rounded ties.
    for k,endpoint in [(2,'3.499'),(3,'3.500')]:
        g, = [v for v in curves if v[0]==endpoint and v[1]==15]
        for ice,ref in [(False,'m77'),(True,'m81')]:
            require((selected[ref][k]>=15)==ice and selected[ref][-1]<=high,ref)
        def lohi(ice):
            group = [v for v in selected.values() if (v[k]>=15)==ice]
            return min(v[-2] for v in group),min(v[-1] for v in group)
        a,b = lohi(False)
        c,d = lohi(True)
        require([c-b,d-a]==g[-2:] and (d<a if k==2 else c>b),'gap over radius interval')
    return results


def main():
    data,toggled,curves = compare()
    dest = OUT/'nearby'
    dest.mkdir(exist_ok=True,parents=True)
    for name,fields,table in [
        ('window.csv','ref graphs unlinked_sizes linked_sizes r_lo r_hi screen_high excluded_low',
         window(data,curves)),
        ('nearby.csv','ref half_width c3499 c3500 c3501 E_lo E_hi',data),
        ('contacts.csv','ref mode d25_149 linked degree25 corr111_58 corr115_25 '
                        'type111 type115 size core',toggled),
        ('cutoffs.csv','cutoff threshold example_u example_i G_lo G_hi',curves)]:
        write_csv(dest/name,fields,table)
        require(rows(dest/name)==rows(SAVED/name),name)
    print((dest/'contacts.csv').read_text(encoding='utf8'),end='')
    print((dest/'cutoffs.csv').read_text(encoding='utf8'),end='')


if __name__=='__main__':
    main()
