#!/usr/bin/env python3
"""Five-ring orientation costs before and after two different chains.
Use 6 re-relaxed configurations per model, retaining incidental graph changes.
dainuofei, CC BY 4.0. See branches.md.
"""
from decimal import Decimal as Q
import branches as b
import gains as g
import follow
from bindings import bound
from sources import OUT, POTS, require, rows, stored, verify_tools
from trials import save
import water

DEST = OUT/'interplay'
C = [20,56,116,68,99,20]
A = [72,21,61,86,91,136]
B = [110,30,91,40,128,77,111]


def flip(edges,path):
    changed = set(edges)
    for i,j in zip(path,path[1:]):
        changed.remove((i,j))
        require((j,i) not in changed,'already reversed')
        changed.add((j,i))
    return changed


def event(z,y):
    def select(folder,code):
        name, = [r['source'] for r in rows(folder/'origins.csv')
                 if r['tag']=='Tu' and r['move']==code and r['source']!='Z0']
        return name
    new = select(z,'P-'+'-'.join(map(str,B))+'.1')
    backward = select(y,'C-'+'-'.join(map(str,C[:0:-1])))
    tu, = [r for r in rows(follow.SAVED/'starts.csv') if r['tag']=='Tu']
    require(tu['source']==new,'follow-up parent')
    return new,backward


def records(z,y,names):
    result = {k:[] for k in POTS}
    for ref,_,r,t in bound('m'):
        e,d = Q(r['E']),Q(t['table_error_upper'])
        result[r['model']].append(dict(r,ref=ref,lo=e-d,hi=e+d))
    g.append(result,z,'z')
    g.append(result,y,'y')
    coords = {tag:list(water.read(stored(folder/'frames.xyz'))) for tag,folder in
              [('m',b.HERE/'data'),('z',z),('y',y)]}
    for key,items in result.items():
        data = {}
        for name in names:
            r, = [r for r in items if r['source']==name]
            ref = r['ref']
            model,m = coords[ref[0]][int(r['row'])-1]
            rep = water.report(m,model)
            require(model==POTS[key] and not rep['errors'] and 0<=rep['force']<5e-6 and
                    rep['core']==int(r['core'])<10 and abs(rep['energy']-float(r['E']))<1e-7,ref)
            fixed = [water.rigid(a)[0] for a in m]
            data[name] = dict(r,edges=set(water.bonds(fixed)))
        yield key,data


def analyze():
    z,y = g.SAVED,follow.SAVED/'gains'
    new,backward = event(z,y)
    pairs = [('H17u','H13u'),('D4u-u','D5u-u'),(backward,new)]
    table = []
    for k,items in records(z,y,[n for pair in pairs for n in pair]):
        def edges(name):
            return items[name]['edges']
        require(flip(edges('H17u'),A)==edges('D4u-u'),k+' first chain')
        for a,f in zip(pairs[1],pairs[2]):
            predicted = flip(edges(a),B)
            require(predicted-edges(f)=={(18,110)} and edges(f)-predicted=={(18,111)},
                    k+' second chain')
        for index,(left,right) in enumerate(pairs):
            require(flip(edges(left),C)==edges(right),k+' ring graph')
            u,v = items[left],items[right]
            lo,hi = v['lo']-u['hi'],v['hi']-u['lo']
            require(hi<0 if index==1 else lo>0,k+' sign '+str(index))
            table.append([k,index,left,u['ref'],right,v['ref'],lo,hi])
    return table


if __name__=='__main__':
    verify_tools()
    DEST.mkdir(exist_ok=True,parents=True)
    data = analyze()
    save(DEST/'orientation.csv','model stage left ref_left right ref_right cost_lo cost_hi',data)
    require(rows(DEST/'orientation.csv')==rows(b.SAVED/'orientation.csv'),'orientation table')
    for row in data:
        print(*row)
