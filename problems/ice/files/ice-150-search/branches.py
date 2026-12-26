#!/usr/bin/env python3
"""150-water tests of the rules in Ephemeral6's hflip.py, CC BY 4.0.
Uses the local, hash-checked upstream module for the move comparison only.
Read both sources before running. See branches.md. dainuofei, CC BY 4.0.
"""
import argparse
from collections import defaultdict
import csv
from decimal import Decimal as Q
from functools import lru_cache
from hashlib import sha256
import importlib.util
import io
import lzma
import subprocess
import sys
import numpy as np
from sources import BASE, HERE, FILES, ROOT, OUT, TOOLS, POTS, require, compile_program, verify_tools, rows
from bindings import bound
from trials import FIELDS, benchmarks, save, EPS
import combo
import water

UP = FILES/'20261226-174410-ephemeral6-4ec5'
DEST = OUT/'branches'
SAVED = HERE/'data'/'branches'
TAGS = ('Ti','Tu','Vi','Vu','Ii','Iu')


def load_reference():
    path = UP/'hflip.py'
    digest = sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
    require(digest=='97de04becbedac16ef417fd5aa1ff19ebae1a9710ca756c377b347d9b0cd5f1b','read and use the cited version of hflip.py')
    spec = importlib.util.spec_from_file_location('reference_flip',path)
    h = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(h)
    return h


def upstream():
    from diagnostics import core_at
    xyz = sorted(UP.glob('*.xyz'))
    require(len(xyz)==7,'upstream inventory')
    official = subprocess.check_output([sys.executable,TOOLS/'water.py','check',
                                        *(p.relative_to(ROOT) for p in xyz)],text=True,cwd=ROOT)
    require(official.splitlines()==(UP/'water-check.txt').read_text().splitlines()[1:],
            'upstream check')
    table = []
    for path in [*xyz,BASE/'tip4p-n90.xyz']:
        (model,m), = water.read(path)
        r = water.report(m,model)
        require(not r['errors'] and 0<=r['force']<.01 and model=='tip4p',path.name)
        sizes = [len(core_at(m,all_inside=b)[1]) for b in (False,True)]
        require(sizes[0]==r['core'],path.name)
        table.append([path.relative_to(FILES).as_posix(),len(m),*sizes,format(r['energy'],'.4f')])
    return table


def enumerate_paths(acc):
    # Backwards, one layer per bond, independent of the forward C++ DFS.
    dest = [[int(x) for x in row if x>=0] for row in acc]
    donors = [[j for j,t in enumerate(dest) if i in t] for i in range(len(acc))]
    dang = [(i,k) for i,a in enumerate(acc) for k in (0,1) if a[k]<0]
    def encode(p,ring):
        return ('C' if ring else 'P')+''.join('-'+str(j) for j in p)
    for index,(i,k) in enumerate(dang):
        level = [([i],[])]
        for length in range(1,9):
            next_level = []
            for p,tape in level:
                choices = [j for j in donors[p[-1]] if j not in p]
                for j,new in enumerate(choices):
                    q,seq = [*p,new],[*tape,j]
                    next_level.append((q,seq))
                    yield encode(q[::-1],False)+'.'+str(k),(q[::-1],False,[index,length,*seq])
            level = next_level
    for root in range(len(acc)):
        level = [[root]]
        for length in range(1,14):
            following = []
            for p in level:
                for j in donors[p[-1]]:
                    if j==root and length>=3:
                        q = [root,*p[:0:-1]]
                        tape = [root]+[dest[i].index(j) for i,j in zip(q,[*q[1:],root])]
                        yield encode(q,True),(q,True,tape)
                    elif j>root and j not in p and length<13:
                        following.append([*p,j])
            level = following


class Choices:
    """Feed the actual upstream walker indices of a specified allowed move."""
    def __init__(self,ring,tape):
        self.ring,self.tape = ring,list(tape)

    def random(self):
        return .25 if self.ring else .75

    def integers(self,a,b=None):
        x = self.tape.pop(0)
        require(0<=x<a if b is None else a<=x<b,'choice out of range')
        return x


def inputs(tag,h,initial=None):
    path = combo.source(tag) if initial is None else initial
    model,xyz = h.read(path)
    m = h.rigid(xyz)
    acc = h.assign(m)
    require(model==POTS[tag[0]] and h.check_rules(acc) and
            [(i,int(j)) for i,d in enumerate(acc) for j in d if j>=0]==water.bonds(m.tolist()),
            tag+' assignments')
    return m,acc


def command(exe,tag,output,initial=None):
    return [exe,POTS[tag[0]],combo.source(tag) if initial is None else initial,output]


def compare(exe,tag,h,initial=None):
    m,acc = inputs(tag,h,initial)
    free = h.free_dirs(m)
    near = h.neighbours_of(m)
    codes = list(enumerate_paths(acc))
    pending = dict(codes)
    require(len(codes)==len(pending),tag+' duplicate')
    lines = subprocess.check_output(command(exe,tag,'--list',initial),cwd=ROOT,text=True).splitlines()
    worst = 0.
    for line in lines:
        code,raw = line.split(' ',1)
        p,ring,tape = pending.pop(code)
        rng = Choices(ring,tape)
        new,direction,desc,changed = h.random_flip(m,acc,free,rng,near)
        require(not rng.tape and list(changed)==(p if ring else p[::-1]) and
                desc==('ring' if ring else 'chain',len(p)) and h.check_rules(new),code)
        start = h.build(m,new,direction,changed)
        actual = np.fromstring(raw,sep=' ').reshape((len(p),2,3))
        error = float(np.max(np.abs(start[p,1:]-actual)))
        require(error<1e-9,(tag,code,error))
        worst = max(worst,error)
    require(not pending,'incomplete '+tag)
    print('compared',tag,len(lines),'max H component error',worst,flush=True)


def execute(exe,tag,folder,codes=(),initial=None):
    folder.mkdir(exist_ok=True,parents=True)
    print('starting',tag,len(codes) or 'all',flush=True)
    with (folder/(tag+'.log')).open('w') as stream:
        subprocess.run(command(exe,tag,folder/tag,initial),input='\n'.join(codes),text=True,
                       cwd=ROOT,stdout=stream,check=True)
    print(tag,(folder/(tag+'.log')).read_text().splitlines()[-1],flush=True)


def binary():
    verify_tools()
    return compile_program('branch-test',HERE/'branches.cpp')


def codes(tag,h,initial=None):
    m,acc = inputs(tag,h,initial)
    generated = list(enumerate_paths(acc))
    codes = sorted(code for code,_ in generated)
    require(len(set(codes))==len(codes),'duplicate code')
    return codes,set(water.ice(m.tolist())[1])


def reference(tag):
    return Q(combo.winners()[tag[0]]['E_'+tag[-1]])


@lru_cache(maxsize=None)
def extended(k):
    levels = benchmarks(k)
    for _,_,r,_ in bound('w'):
        if r['model']!=k:
            continue
        for j,(key,n) in enumerate(FIELDS):
            at = j,int(r[key])>=n
            levels[at] = min(Q(r['E']),levels[at] if levels[at] is not None else Q('Inf'))
    return levels


def flags(t,e,stock,targets):
    mask = 0
    for index,(field,n) in enumerate(FIELDS):
        level = targets[index,int(t[field])>=n]
        if level is not None:
            require((stock<level-EPS)==(e<level-EPS),(t['move'],level))
        if level is None or e<level-EPS:
            mask += 1<<index
    return mask


def band(cost):
    # A strict improvement is band zero. Otherwise the first inclusive upper limit.
    return 0 if cost<-EPS else 1+sum(cost>x for x in (EPS,1,2,5,10,20,50))


def trials(tag,moves,folder,ref=None,targets_after=None):
    result = {}
    trace = rows(folder/(tag+'-trace.csv'))
    graph_rows = rows(folder/(tag+'.csv'))
    log = (folder/(tag+'.log')).read_text().splitlines()
    start,end = log[0].split(),log[-1].split()
    base = reference(tag) if ref is None else Q(ref)
    require(start[0]=='base' and abs(Q(start[1])-base)<Q('1e-7') and
            0<=Q(start[2])<Q('5e-5') and end[0]=='end' and len(end)==6 and
            len(trace)==len(graph_rows)==len(moves)==int(end[1]) and end[2]=='0',tag)
    values = []
    targets = benchmarks(tag[0])
    later = extended(tag[0]) if targets_after is None else targets_after
    for t,flags_row in zip(trace,graph_rows):
        move = t['move']
        require(move==flags_row['move'] and move not in result,move)
        edge,assign = [int(flags_row[k]) for k in ('graph_match','assignment_match')]
        c,a = [int(t[k]) for k in ('core','all4')]
        e,stock,grad,dg = [Q(t[k]) for k in ('E','stock','grad','grad_diff')]
        require(edge in (0,1) and assign in (0,1) and 0<=min(c,a)<=max(c,a)<=150 and
                abs(stock-e)<=Q('1e-7') and 0<=grad<=Q('5e-5') and 0<=dg<=Q('1e-8'),move)
        values.append((abs(e-stock),grad,dg))
        hit = flags(t,e,stock,targets)
        enlarged = flags(t,e,stock,later)
        require(enlarged & hit==enlarged,move+' nesting')
        cost = band(e-base)
        require((cost==0)==(stock<base-EPS)==(e<Q(start[1])-EPS),move+' base')
        result[move] = [e,cost,c,a,edge,assign,hit,enlarged]
    require(set(result)==set(moves) and sum(t[1]==0 for t in result.values())==int(end[3]),tag)
    digest = sha256(''.join(m+'\n' for m in moves).encode()).hexdigest()
    return result,[tag,len(moves),0,end[4],end[5],*(max(col) for col in zip(*values)),digest]


def pack(moves,result):
    # Ranks reference lexicographic code IDs, *not* order of traversal.
    ranking = sorted(enumerate(moves,1),key=lambda x:(result[x[1]][0],x[0]))
    return [[index,*result[code][1:]] for index,code in ranking]


def older(tag):
    import gzip
    from trials import SAVED as RECORD
    key = 'D'+str(6+'TVI'.index(tag[0]))+tag[1]
    old = rows('data/'+key+'.csv')
    with gzip.open(RECORD/'ranked.csv.gz','rt') as f:
        strict = {int(r['id']):int(r['all4']) for r in csv.DictReader(f) if r['run']==key}
    return {r['move']:(int(r['core']),strict[i],int(r['graph_match'])) for i,r in enumerate(old,1)}


def describe(tag,moves,core,table):
    require(len(moves)==len(table) and
            sorted(t[0] for t in table)==list(range(1,len(moves)+1)),tag+' positions')
    old = older(tag)
    groups,side = defaultdict(list),defaultdict(list)
    stats = []
    for row in table:
        index,b,c,a,edge,assign,orig,full = row
        code = moves[index-1]
        key = code.split('.')[0]
        route = list(map(int,key.split('-')[1:]))
        length = len(route)-int(key.startswith('P'))
        overlap = len(set(route)&core)
        contact = ('all' if overlap==len(route) else 'some' if overlap else 'none')
        require(0<=b<=8 and 0<=min(c,a)<=max(c,a)<=150 and
                edge in (0,1) and assign in (0,1) and 0<=full<=orig<256 and full&orig==full,
                (tag,code))
        same = key in old
        diff = tuple(int(x!=y) for x,y in zip(old[key],(c,a,edge))) if same else (0,0,0)
        stats.append((int(same),*diff,int(b==0),int((c>=10)!=(tag[1]=='i')),edge,assign))
        groups[key[0],length,contact if key[0]=='C' else '-'].append(row)
        for j,(field,n) in enumerate(FIELDS):
            yes = int((c if field=='core' else a)>=n)
            side[j,yes].append(row)
    group_rows,targets = [],[]
    for group,items in sorted(groups.items()):
        bands = [r[1] for r in items]
        group_rows.append([tag,*group,len(items),sum(r[4] for r in items),sum(r[5] for r in items),
                           *(bands.count(j) for j in range(9))])
    for j,(field,n) in enumerate(FIELDS):
        for yes in (0,1):
            sub = side[j,yes]
            details = []
            for k,target in enumerate((benchmarks(tag[0]),extended(tag[0]))):
                hits = [r for r in sub if r[6+k] & (1<<j)]
                empty = target[j,yes] is None
                require(sub[:len(hits)]==hits and (not empty or hits==sub),tag+' ranks')
                details.extend([int(empty),len(hits)])
            targets.append([tag,field,n,'ui'[yes],len(sub),*details,sub[0][0] if sub else ''])
    general = [tag,len(table),*(sum(col) for col in zip(*stats))]
    print('summary',*general,flush=True)
    return general,group_rows,targets


def generate(folder):
    folder.mkdir(parents=True,exist_ok=True)
    h = load_reference()
    stats,output = [],[]
    for tag in TAGS:
        moves,_ = codes(tag,h)
        result,info = trials(tag,moves,folder)
        stats.append(info)
        output.extend(pack(moves,result))
    write_archive(folder,stats,output)


def write_archive(folder,stats,output):
    save(folder/'runs.csv','tag n failed exact_calls cpu_s max_dE max_grad max_dgrad codes_sha256',stats)
    buffer = io.StringIO()
    q = csv.writer(buffer,lineterminator='\n')
    q.writerow('id band core all4 graph_match assignment_match flags118 flags_extended'.split())
    q.writerows(output)
    (folder/'moves.csv.xz').write_bytes(lzma.compress(buffer.getvalue().encode('ascii')))


def unpack(folder,tags=TAGS):
    stats = rows(folder/'runs.csv')
    require([t['tag'] for t in stats]==list(tags),'order')
    with lzma.open(folder/'moves.csv.xz','rt',newline='') as fp:
        table = csv.reader(fp)
        require(next(table)=='id band core all4 graph_match assignment_match flags118 flags_extended'.split(),
                'fields')
        for r in stats:
            for key,cap in (('max_dE','1e-7'),('max_grad','5e-5'),('max_dgrad','1e-8')):
                require(0<=Q(r[key])<=Q(cap),key)
            require(r['failed']=='0' and int(r['n'])>0 and int(r['exact_calls'])>0 and
                    Q(r['cpu_s']).is_finite() and Q(r['cpu_s'])>0,'work')
            yield r,[list(map(int,next(table))) for _ in range(int(r['n']))]
        require(not list(table),'extra rows')


def summarize(folder,dest):
    dest.mkdir(parents=True,exist_ok=True)
    h = load_reference()
    general,group_rows,targets = [],[],[]
    for r,table in unpack(folder):
        tag = r['tag']
        moves,core = codes(tag,h)
        digest = sha256(''.join(m+'\n' for m in moves).encode()).hexdigest()
        require(r['codes_sha256']==digest,tag+' identities')
        overview,by_length,screen = describe(tag,moves,core,table)
        general.append(overview)
        group_rows.extend(by_length)
        targets.extend(screen)
        with (dest/(tag+'-codes.txt')).open('w') as fp:
            fp.writelines(m+'\n' for m in moves)
    save(dest/'summary.csv','tag n shared diff_core diff_all4 diff_match lower changed edges assignments',
         general)
    save(dest/'costs.csv','tag kind length contact n edges assignments '+' '.join(f'b{j}' for j in range(9)),
         group_rows)
    save(dest/'screen.csv','tag field threshold side n empty118 hit118 empty129 hit129 first_id',targets)
    save(dest/'upstream.csv','file n core all4 checked_T',upstream())


def sample(exe):
    from diagnostics import core_at
    folder = DEST/'sample'
    h = load_reference()
    for r,table in unpack(SAVED):
        tag = r['tag']
        moves,_ = codes(tag,h)
        chosen = {}
        for row in table:
            code = moves[row[0]-1]
            chosen.setdefault((code[0],code.count('-')),code)
        selected = set(chosen.values()) | {moves[row[0]-1] for row in table[::200]}
        execute(exe,tag,folder,sorted(selected))
        result,_ = trials(tag,sorted(selected),folder)
        record = {moves[row[0]-1]:row[1:] for row in table}
        for code,x in result.items():
            require(x[1:]==record[code],code)
            path = folder/(tag+'-'+code+'.xyz')
            (model,m), = water.read(path)
            rigid = [water.rigid(a)[0] for a in m]
            report = water.report(m,model)
            require(model==POTS[tag[0]] and not report['errors'] and
                    0<=report['force']<=5e-5 and abs(float(x[0])-report['energy'])<2e-6 and
                    x[2]==report['core'] and x[3]==len(core_at(rigid,all_inside=True)[1]),code+' official')
        print('sample',tag,len(result),flush=True)


def main():
    p = argparse.ArgumentParser()
    option = p.add_mutually_exclusive_group()
    for flag in ('geometry','sample','replay','summarize'):
        option.add_argument('--'+flag,action='store_true')
    args = p.parse_args()
    if args.geometry:
        h,exe = load_reference(),binary()
        for tag in TAGS:
            compare(exe,tag,h)
        return
    if args.sample:
        sample(binary())
        return
    if args.replay:
        exe = binary()
        for tag in TAGS:
            execute(exe,tag,DEST)
    if args.replay or args.summarize:
        generate(DEST)
        for (s,old),(t,new) in zip(unpack(SAVED),unpack(DEST),strict=True):
            require(old==new and all(s[k]==t[k] for k in ('tag','n','failed','exact_calls','codes_sha256')),
                    t['tag']+' replay')
    summarize(DEST if args.replay or args.summarize else SAVED,DEST)
    for name in ('summary.csv','costs.csv','screen.csv','upstream.csv'):
        require(rows(DEST/name)==rows(SAVED/name),name)
    print('checked all groups')


if __name__=='__main__':
    main()
