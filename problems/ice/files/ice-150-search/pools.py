#!/usr/bin/env python3
"""Finite-sample interval comparisons, no floating-point tie-breaking.
Use prove.py first to independently revalidate every bound. dainuofei, CC BY 4.0.
"""
from decimal import Decimal
from bindings import bound
from sources import POTS, rows, require, OUT
from trials import SAVED, FIELDS, save

DEST = OUT/'audit-pools'
COLS = ('model pool field threshold n n_u refs_u u_lo u_hi n_i refs_i i_lo i_hi G_lo G_hi')


def inputs():
    data = {k:[] for k in POTS}
    for tag in 'mslw':
        for ref,_,r,b in bound(tag):
            e,err = Decimal(r['E']),Decimal(b['table_error_upper'])
            data[r['model']].append(dict(r,ref=ref,lo=e-err,hi=e+err))
    return data


def ancestry():
    roots = {}
    for run in rows('runs.csv'):
        start = run['start']
        root = run['id'] if run['method']=='erode' else roots.get(start,start)
        for name in run['products'].split():
            roots[name] = root
    require(sum(s=='E1i' for s in roots.values())==20 and
            sum(s=='E2u' for s in roots.values())==11,'lineages')
    return roots


def pair(data,field,n):
    def limits(high):
        group = [t for t in data if (int(t[field])>=n)==high]
        if not group:
            return [0,'','','']
        low = min(t['lo'] for t in group)
        upper = min(t['hi'] for t in group)
        compatible = ' '.join(t['ref'] for t in group if t['lo']<=upper)
        return [len(group),compatible,low,upper]
    u,i = limits(False),limits(True)
    delta = [i[2]-u[3],i[3]-u[2]] if u[0] and i[0] else ['','']
    return [*u,*i,*delta]


def tables(dest):
    data = inputs()
    roots = ancestry()
    selected = {r['source']:r['model'] for r in rows(SAVED/'selection.csv')}
    combined,one,window = [],[],[]
    for k,all_rows in data.items():
        old = [r for r in all_rows if r['ref'][0] in 'ms']
        late = [r for r in all_rows if r['ref'][0]=='l']
        extra = [r for r in all_rows if r['ref'][0]=='w']
        require((len(old),len(late),[r['source'] for r in extra])==(104,14,list(selected)),k)
        base = old+late
        public = [r for r in base if r['stage'] in ('old','recent','round1','round2','late')]
        require(len(public)==55,k)
        def omit(*ids):
            return [r for r in base if roots.get(r['source']) not in ids]
        native = [r for r in extra if selected[r['source']]==k]
        groups = [('public',public),('original',old),('base',base),
                  ('native',base+native),('transfer',base+extra)]
        for field,n in FIELDS:
            for name,g in groups:
                result = pair(g,field,n)
                combined.append([k,name,field,n,len(g),*result])
                if name=='original':
                    r, = [r for r in rows('data/extra/limits.csv') if r['model']==k and
                          r['pool']=='all' and r['field']==field and int(r['threshold'])==n]
                    cols = ('u_lo','u_hi','i_lo','i_hi','G_lo','G_hi')
                    require([str(t) for t in result[2:4]+result[6:]]==[r[c] for c in cols],r)
                if field=='core' and n==10 and name in ('native','transfer'):
                    require(result[1:4]==pair(base,field,n)[1:4] and
                            result[5:]==pair(base,field,n)[5:],(k,name))
                if name in ('base','native','transfer'):
                    print(k,name,field,n,len(g),result[1],result[5],*result[-2:])
            for r in extra:
                result = pair(base+[r],field,n)
                one.append([k,r['source'],field,n,len(base)+1,*result])
        for ids in [('E1i',),('E2u',),('E1i','E2u'),('E1i','E1u','E2i','E2u')]:
            g = omit(*ids)
            result = pair(g,'core',10)
            combined.append([k,'omit-'+'-'.join(ids),'core',10,len(g),*result])
            print(k,'omit',*ids,len(g),*result[-2:])
        if k=='T':
            # At strict threshold 15, m77 and m81 are available on opposite
            # sides throughout the window proved in nearby.py, at most high.
            high = {Decimal(t['screen_high']) for t in rows('data/extra/window.csv')}
            require(len(high)==1,'old window')
            for name,g in [('late',late),('audit',extra)]:
                lowest = min(g,key=lambda r:r['lo'])
                require(lowest['lo']>min(high),'new frame enters strict 15 window')
                window.append([name,len(g),lowest['ref'],lowest['lo'],min(high),lowest['lo']-min(high)])
    save(dest/'pools.csv',COLS,combined)
    save(dest/'single.csv',COLS,one)
    save(dest/'window.csv','set n first lower screen_high margin',window)


if __name__=='__main__':
    DEST.mkdir(exist_ok=True,parents=True)
    tables(DEST)
    for name in ('pools.csv','single.csv','window.csv'):
        require(rows(DEST/name)==rows(SAVED/name),name)
