#!/usr/bin/env python3
"""Screen every deterministic native trial against the 118-input archive.

The default reads the per-run native order and decision bits. --replay
regenerates both with extra stock-gradient checks. --extract rebuilds only
the missing competitors and sampling controls. dainuofei, CC BY 4.0.
"""
import argparse
import csv
from decimal import Decimal
from functools import lru_cache
import gzip
from hashlib import sha256
import io
import subprocess
from bindings import bound, FOLDERS
import combo
from sources import HERE, ROOT, OUT, POTS, raw_path, stored, compile_program, rows, require

SAVED = FOLDERS['w']
DEST = OUT/'audit-trials'
EXTRACT = OUT/'audit-extract'
FIELDS = [(field,n) for field in ('core','all4') for n in (10,15,20,22)]
SWEEPS = {t['id']:t for t in rows('runs.csv') if t['method']=='sweep'}
PAIRS = {t['tag']:t for t in rows('data/combo/runs.csv')}
WORK = {t['id']:t for t in rows('data/work.csv')}
TAGS = list(SWEEPS)+list(PAIRS)
EPS = Decimal('1e-5')


def save(path,fields,data):
    with path.open('w',newline='',encoding='utf8') as stream:
        writer = csv.writer(stream,lineterminator='\n')
        writer.writerow(fields.split())
        writer.writerows(data)


def model(tag):
    return SWEEPS[tag]['model'] if tag in SWEEPS else tag[0]


def origin(tag):
    return raw_path(SWEEPS[tag]['start']) if tag in SWEEPS else combo.source(tag)


def kept(tag):
    result = {}
    for name in SWEEPS.get(tag,{}).get('products','').split():
        line = raw_path(name).read_text().splitlines()[1]
        code, = [s[5:] for s in line.split() if s.startswith('move=')]
        require(code not in result,name)
        result[code] = name
    return result


@lru_cache(maxsize=None)
def operations(tag):
    if tag in SWEEPS:
        return rows('data/'+tag+'.csv')
    return [dict(zip(['move',*combo.FIELDS],t)) for t in combo.read_table(tag)]


@lru_cache(maxsize=1)
def baseline():
    result = {k:[] for k in POTS}
    for tag in 'msl':
        for ref,_,e,_ in bound(tag):
            result[e['model']].append(dict(e,ref=ref))
    require(all(len(v)==118 for v in result.values()),'baseline')
    return result


def benchmarks(k):
    # One comparator per definition and side, computed afresh on the saved table.
    out = {}
    for j,(field,n) in enumerate(FIELDS):
        for side in (0,1):
            pool = [Decimal(r['E']) for r in baseline()[k] if (int(r[field])>=n)==side]
            out[j,side] = min(pool) if pool else None
    return out


def execute(tag,program,folder,codes=()):
    prefix = folder/tag
    k = model(tag)
    if tag in SWEEPS:
        args = SWEEPS[tag]['steps_or_bound'].split('+')
    else:
        r = combo.winners()[k]
        args = [r['E_u'],r['E_i']]
    cmd = [program,POTS[k],origin(tag),prefix,*args,'--audit']
    print('running',tag,len(codes) or 'all',flush=True)
    with prefix.with_suffix('.log').open('w') as stream:
        subprocess.run(cmd,cwd=ROOT,input='\n'.join(codes),stdout=stream,text=True,check=True)


def binaries():
    return {name:compile_program('trace-'+name,HERE/(name+'.cpp')) for name in ('sweep','combo')}


def check_replay(tag,folder):
    """Verify the old discrete table and derive the complete ranking for one run."""
    d = tag in SWEEPS
    k = model(tag)
    target = WORK[tag] if d else PAIRS[tag]
    reference = operations(tag)
    end = (folder/(tag+'.log')).read_text().splitlines()[-1].split()
    require(end[0]=='end' and end[1]==target['n'] and end[-2]==target['exact_calls']
            and int(end[3 if d else 2])==0,tag+' work or failure')
    if d:
        with gzip.open(HERE/'data'/(tag+'.csv.gz'),'rb') as stream:
            require(stream.read()==(folder/(tag+'.csv')).read_bytes(),tag+' outcomes')
    else:
        require(combo.read_table(tag,folder)==combo.read_table(tag),tag+' outcomes')
    for name in kept(tag).values():
        require(raw_path(name).read_bytes()==(folder/(name+'.xyz')).read_bytes(),name)
    trace = rows(folder/(tag+'-trace.csv'))
    indices = {r['move']:j for j,r in enumerate(reference,1)}
    require(len(trace)==len(indices)==len(reference)==int(end[1]) and
            set(indices)=={r['move'] for r in trace},tag+' trace')
    limits = benchmarks(k)
    if d:
        base, = [Decimal(r['E']) for r in baseline()[k] if r['source']==SWEEPS[tag]['start']]
    else:
        base = Decimal(combo.winners()[k]['E_'+tag[-1]])
    errors = []
    output = []
    margin = Decimal('Infinity')
    for t in trace:
        idx = indices[t['move']]
        r = reference[idx-1]
        e,stock,g,dg = [Decimal(t[x]) for x in ('E','stock','grad','grad_diff')]
        require(e.is_finite() and stock.is_finite() and 0<=g<=Decimal('5e-5') and
                0<=dg<=Decimal('1e-8') and abs(e-stock)<=Decimal('1e-7'),(tag,idx))
        require(t['core']==r['core'] and int(r['core'])>=0 and
                (e<base-EPS)==(stock<base-EPS)==bool(int(r['lower'])),(tag,idx,'base'))
        errors.append((abs(e-stock),g,dg))
        bits = 0
        for j,(field,n) in enumerate(FIELDS):
            limit = limits[j,int(t[field])>=n]
            if limit is not None:
                margin = min(margin,abs(e-(limit-EPS)))
                require((e<limit-EPS)==(stock<limit-EPS),(tag,idx,'stock'))
            if limit is None or e<limit-EPS:
                bits |= 1<<j
        output.append((e,idx,int(t['all4']),bits))
    stats = [tag,k,len(output),len(kept(tag)),0,end[-2],end[-1],
             *(max(col) for col in zip(*errors)),margin]
    print('checked',*stats,flush=True)
    return [[tag,idx,c,bits] for _,idx,c,bits in sorted(output)],stats


def summarize(folder,dest):
    ranked,stats = [],[]
    for tag in TAGS:
        data,info = check_replay(tag,folder)
        ranked.extend(data)
        stats.append(info)
    save(dest/'replay.csv','run model n kept failed exact_calls cpu_s max_dE max_grad max_dgrad min_margin',stats)
    buf = io.StringIO()
    writer = csv.writer(buf,lineterminator='\n')
    writer.writerow(['run','id','all4','bits'])
    writer.writerows(ranked)
    (dest/'ranked.csv.gz').write_bytes(gzip.compress(buf.getvalue().encode(),mtime=0))


def classify(folder,dest):
    """Recover all counts, representatives and controls from ordinal data alone."""
    buckets = {tag:[] for tag in TAGS}
    stats = rows(folder/'replay.csv')
    require([r['run'] for r in stats]==TAGS,'run order')
    with gzip.open(folder/'ranked.csv.gz','rt',newline='') as stream:
        for r in csv.DictReader(stream):
            buckets[r['run']].append(r)
    result,flow = [],[]
    chosen = {}
    for tag,t in zip(TAGS,stats):
        k = model(tag)
        old = operations(tag)
        selected = kept(tag)
        order = buckets[tag]
        target = WORK[tag] if tag in SWEEPS else PAIRS[tag]
        require(sorted(int(r['id']) for r in order)==list(range(1,len(old)+1)) and
                set(selected)<={r['move'] for r in old} and t['model']==k and t['failed']=='0'
                and len(old)==int(t['n'])==int(target['n']) and int(t['kept'])==len(selected)
                and t['exact_calls']==target['exact_calls'],tag)
        for field,high in [('max_dE','1e-7'),('max_grad','5e-5'),('max_dgrad','1e-8')]:
            require(0<=Decimal(t[field])<=Decimal(high),tag+' '+field)
        for rank,r in enumerate(order,1):
            r.update(old[int(r['id'])-1],rank=rank)
            require(0<=int(r['core'])<=150 and 0<=int(r['all4'])<=150
                    and 0<=int(r['bits'])<256,tag+' labels')
        dropped = [r for r in order if r['move'] not in selected]
        require(len(dropped)+len(selected)==len(old),tag+' retention')
        labels = ('lower','changed','graph_match')
        digest = sha256(''.join(r['move']+'\n' for r in old).encode('ascii')).hexdigest()
        flow.append([tag,k,origin(tag).name,len(order),t['failed'],len(selected),len(dropped),
                     *(sum(int(r[x]) for r in old) for x in labels),
                     *(sum(int(r[x]) for r in dropped) for x in labels),digest])
        limits = benchmarks(k)
        for j,(field,n) in enumerate(FIELDS):
            for side in (0,1):
                group = [r for r in dropped if (int(r[field])>=n)==side]
                empty = limits[j,side] is None
                hits = [r for r in group if int(r['bits']) & (1<<j)]
                require(group[:len(hits)]==hits and (not empty or hits==group),tag+' order')
                result.append([tag,k,field,n,'ui'[side],len(group),int(empty),
                               0 if empty else len(hits),len(hits) if empty else 0,
                               group[0]['id'] if group else ''])
                if hits:
                    chosen[tag,hits[0]['move']] = (hits[0],'fill' if empty else 'beat')
                if tag in PAIRS and tag!='Iu':
                    # Additional control from a partial audit: first and every
                    # twentieth code thereafter, in lexicographic code order.
                    sample = [r for r in hits if (int(r['id'])-1)%20==0]
                    if sample:
                        chosen.setdefault((tag,sample[0]['move']),(sample[0],'sample'))
    require(sum(len(x) for x in buckets.values())==77250 and
            sum(len(kept(tag)) for tag in TAGS)==19,'scope')
    save(dest/'screen.csv','run model field threshold side unretained empty beat fill first_id',result)
    save(dest/'flow.csv','run model start n failed kept dropped lower changed graph_match '
         'dropped_lower dropped_changed dropped_graph_match codes_sha256',flow)
    # Stable names, starting with the two D5i cases. Naming has no effect on selection.
    priority = ['D5i','D4i','D6i','D7i','D8i','Ti','Vi','Ii']
    priority += [tag for tag in TAGS if tag not in priority]
    def sort_key(key):
        tag,move = key
        return (chosen[key][1]=='sample',priority.index(tag),move)
    table = []
    for j,(tag,move) in enumerate(sorted(chosen,key=sort_key),1):
        r,reason = chosen[tag,move]
        table.append(['W'+str(j),tag,model(tag),origin(tag).name,r['id'],r['rank'],
                      move,reason,r['core'],r['all4'],r['graph_match']])
    save(dest/'selection.csv','source run model start id rank move reason core all4 graph_match',table)
    print('77250 operations, 19 retained, 77231 unretained, selected',len(table))


def extract(dest,selection):
    programs = binaries()
    table = []
    for tag in TAGS:
        group = [r for r in selection if r['run']==tag]
        if not group:
            continue
        execute(tag,programs['sweep' if tag in SWEEPS else 'combo'],dest,[r['move'] for r in group])
        actual = rows(dest/(tag+'-trace.csv'))
        require(len(actual)==len(group),tag+' extraction')
        for s in group:
            r, = [r for r in actual if r['move']==s['move']]
            require(all(s[k]==r[k] for k in ('core','all4')),s['source'])
    with (dest/'raw.xyz').open('wb') as stream:
        for s in selection:
            raw = (dest/(s['run']+'-'+s['move']+'.xyz')).read_bytes()
            stream.write(raw)
            table.append([s['source'],sha256(raw).hexdigest()])
    save(dest/'digests.csv','source sha256',table)


def main():
    ap = argparse.ArgumentParser()
    group = ap.add_mutually_exclusive_group()
    group.add_argument('--replay',action='store_true',help='redo 77250 native trials')
    group.add_argument('--summarize',action='store_true',help='reuse full --replay logs in cache')
    group.add_argument('--extract',action='store_true',help='only rebuild the selected native trials')
    args = ap.parse_args()
    DEST.mkdir(parents=True,exist_ok=True)
    if args.replay:
        programs = binaries()
        for tag in TAGS:
            execute(tag,programs['sweep' if tag in SWEEPS else 'combo'],DEST)
    if args.replay or args.summarize:
        summarize(DEST,DEST)
        with gzip.open(SAVED/'ranked.csv.gz','rb') as a,gzip.open(DEST/'ranked.csv.gz','rb') as b:
            require(a.read()==b.read(),'native order, labels or comparisons differ')
    classify(DEST if args.replay or args.summarize else SAVED,DEST)
    for name in ('flow.csv','screen.csv','selection.csv'):
        require(rows(DEST/name)==rows(SAVED/name),name)
    if args.extract:
        EXTRACT.mkdir(parents=True,exist_ok=True)
        extract(EXTRACT,rows(DEST/'selection.csv'))
        require(rows(EXTRACT/'digests.csv')==rows(SAVED/'digests.csv') and
                (EXTRACT/'raw.xyz').read_bytes()==stored(SAVED/'raw.xyz').read_bytes(),'extraction')


if __name__=='__main__':
    main()
