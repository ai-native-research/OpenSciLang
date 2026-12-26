#!/usr/bin/env python3
"""A second, bounded round at new class minima. No intermediate pruning.
Same moves, geometry and validation as branches.py. See branches.md.
dainuofei, CC BY 4.0.
"""
import argparse
from decimal import Decimal as Q
from hashlib import sha256
import branches as b
import gains as g
import pools
from sources import OUT, require, rows
from trials import EPS, FIELDS, save

SAVED = b.SAVED/'follow'
DEST = OUT/'follow'


def origins(groups,dest):
    dest.mkdir(parents=True,exist_ok=True)
    start = {}
    table = []
    for tag in b.TAGS:
        group = [r for r in groups[tag[0]] if r['source']!='Z0']
        minima = {}
        for j,(key,n) in enumerate(FIELDS):
            for yes in (False,True):
                minima[j,yes] = min((Q(r['E']) for r in group if (int(r[key])>=n)==yes),
                                    default=None)
        target = minima[0,tag[1]=='i']
        if target>=b.reference(tag)-EPS:
            continue
        # In archive order, take the first minimizer of the seven-decimal column.
        winner = next(r for r in group if (int(r['core'])>=10)==(tag[1]=='i') and Q(r['E'])==target)
        require(winner['ref'].startswith('z'),tag+' new start')
        initial = dest/(tag+'-start.xyz')
        initial.write_text(winner['block'])
        start[tag] = initial,target,minima
        table.append([tag,winner['ref'],winner['source'],winner['core'],winner['all4'],
                      sha256(initial.read_bytes()).hexdigest()])
    require(start,'no improved side')
    save(dest/'starts.csv','tag ref source core all4 sha256',table)
    return start


def generate(starts,dest):
    h = b.load_reference()
    stats,output = [],[]
    for tag,(initial,ref,limits) in starts.items():
        names,_ = b.codes(tag,h,initial)
        result,info = b.trials(tag,names,dest,ref,limits)
        stats.append(info)
        output.extend(b.pack(names,result))
    b.write_archive(dest,stats,output)


def summarize(starts,folder,dest):
    stats,targets = [],[]
    h = b.load_reference()
    for info,results in b.unpack(folder,list(starts)):
        tag = info['tag']
        initial,_,late = starts[tag]
        moves,_ = b.codes(tag,h,initial)
        require(sha256(''.join(m+'\n' for m in moves).encode()).hexdigest()==info['codes_sha256'] and
                sorted(r[0] for r in results)==list(range(1,len(moves)+1)),tag+' inventory')
        (dest/(tag+'-codes.txt')).write_text(''.join(m+'\n' for m in moves))
        for i,band,c,a,edge,assign,old,new in results:
            require(0<=band<=8 and 0<=min(c,a)<=max(c,a)<=150 and edge in (0,1) and
                    assign in (0,1) and old&new==new and 0<=new<=old<256,tag+' labels')
        for kind in 'CP':
            group = [r for r in results if moves[r[0]-1][0]==kind]
            stats.append([tag,kind,len(group),sum(r[1]==0 for r in group),
                          sum((r[2]>=10)!=(tag[1]=='i') for r in group),
                          sum(r[4] for r in group),sum(r[5] for r in group),
                          *(sum(r[1]==j for r in group) for j in range(9))])
        for j,(field,n) in enumerate(FIELDS):
            for side in (False,True):
                sub = [r for r in results if (r[2+int(field=='all4')]>=n)==side]
                hits = [r for r in sub if r[7] & (1<<j)]
                require(sub[:len(hits)]==hits and (late[j,side] is not None or hits==sub),tag+' ranks')
                targets.append([tag,field,n,'ui'[side],len(sub),int(late[j,side] is None),
                                len(hits),sub[0][0] if sub else ''])
    save(dest/'summary.csv','tag kind n lower changed edges assignments '+' '.join(f'b{i}' for i in range(9)),stats)
    save(dest/'screen.csv','tag field threshold side n empty hits first_id',targets)


def main():
    p = argparse.ArgumentParser()
    action = p.add_mutually_exclusive_group()
    for name in ('geometry','replay','summarize'):
        action.add_argument('--'+name,action='store_true')
    p.add_argument('--relax',action='store_true')
    p.add_argument('--local',action='store_true')
    args = p.parse_args()
    groups = g.append(pools.inputs(),g.SAVED,'z')
    starts = origins(groups,DEST)
    require(rows(DEST/'starts.csv')==rows(SAVED/'starts.csv'),'step 2 origins')
    if args.replay or args.geometry:
        exe,h = b.binary(),b.load_reference()
        for tag,(initial,_,_) in starts.items():
            if args.geometry:
                b.compare(exe,tag,h,initial)
            else:
                b.execute(exe,tag,DEST,initial=initial)
    if args.replay or args.summarize:
        generate(starts,DEST)
        for (s,x),(t,y) in zip(b.unpack(SAVED,list(starts)),b.unpack(DEST,list(starts)),strict=True):
            require(x==y and all(s[k]==t[k] for k in ('tag','n','failed','exact_calls','codes_sha256')),
                    t['tag']+' second replay')
    summarize(starts,SAVED,DEST)
    for filename in ('summary.csv','screen.csv'):
        require(rows(DEST/filename)==rows(SAVED/filename),filename)
    selected = g.choose(SAVED,starts,False)
    print('second round selected',len(selected))
    if selected:
        sub = SAVED/'gains'
        g.check(selected,starts,sub,DEST/'gains',args.relax,args.local)
        groups = g.append(groups,sub,'y')
        g.comparisons(groups,DEST/'gains')
        require(rows(DEST/'gains'/'pools.csv')==rows(sub/'pools.csv'),'step 2 intervals')


if __name__=='__main__':
    main()
