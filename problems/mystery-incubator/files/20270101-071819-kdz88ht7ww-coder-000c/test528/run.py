# SPDX-License-Identifier: CC-BY-4.0
from imaging import maps, detail, extract, corr, MODES
import numpy as np
import csv,sys
from itertools import product

pairs = ('YY','DY','YD','DD')
metrics = ('direct_stack','horizontal_stack','direct_faces','horizontal_faces','S','F','S_minus_F')
def save(name,rows):
    with open(name+'.csv','w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        for row in rows:
            w.writerow({k:'undefined' if isinstance(v,float) and not np.isfinite(v) else v for k,v in row.items()})

def compute(data,targets,distances):
    common=np.isfinite(data[:,:,:,1:3]).all(axis=(0,3))
    rows,leaves=[],[]
    for mask,ch in [('green',0),('dark',3)]:
        for control in ('raw','detail'):
            x=data[:,:,:,ch]
            y=np.where(common,data[:,:,:,2],np.nan)
            if control=='detail':
                x,y=[np.stack([detail(z) for z in a]) for a in (x,y)]
            for d,i in product(distances,targets):
                group=[]
                for p in pairs:
                    key=dict(mask=mask,control=control,d=d,i=i,sources=p)
                    sides=[]
                    for k,step in enumerate((d,-d)):
                        u,o=i+step,i-step
                        t=y['YD'.index(p[1]),i,k]
                        a=x['YD'.index(p[0])]
                        row=dict(**key,side='rv'[k],under=str(u)+'rv'[k],opposite=str(o)+'rv'[k],
                                 facing=str(o)+'vr'[k],nonfacing=str(u)+'vr'[k],cells=int(np.isfinite(t).sum()))
                        bad=[]
                        for mode,fn in MODES.items():
                            for label,j,b in [('under',u,k),('opposite',o,k),('facing',o,1-k),('nonfacing',u,1-k)]:
                                col=mode+'_'+label
                                z=fn(a[j,b])
                                row[col]=corr(z,t)
                                if not np.isfinite(row[col]):
                                    valid=np.isfinite(z)&np.isfinite(t)
                                    reason=('source missing' if not np.isfinite(z).any() else
                                            'insufficient common light' if valid.sum()<2 else
                                            'constant source' if np.ptp(z[valid])==0 else 'constant light')
                                    bad.append(col+' '+reason)
                            row[mode+'_stack']=row[mode+'_under']-row[mode+'_opposite']
                            row[mode+'_faces']=row[mode+'_facing']-row[mode+'_nonfacing']
                        row['S']=row['direct_stack']-row['horizontal_stack']
                        row['F']=row['horizontal_faces']-row['direct_faces']
                        row['S_minus_F']=row['S']-row['F']
                        row['undefined_reason']=' | '.join(bad)
                        rows.append(row)
                        sides.append(row)
                    group.append(dict(**key,**{m:(sides[0][m]+sides[1][m])/2 for m in metrics}))
                excess=dict(key,sources='excess')
                for m in metrics:
                    yy,dy,yd,dd=[r[m] for r in group]
                    excess[m]=(yy+dd-yd-dy)/2
                complete=int(all(np.isfinite(r[m]) for r in group for m in metrics))
                for r in group+[excess]:
                    r['complete']=complete
                    leaves.append(r)
    return rows,leaves

def check():
    rows,leaves=compute(np.load('old.npy'),sorted(set(range(2,32))-{11,12,13}),[1])
    lookup={(r['control'],r['sources'],r['i'],r['side']):r for r in rows if r['mask']=='green'}
    for name,kind,score in [('stack','stack','direct_minus_horizontal'),('faces_details','faces','gain')]:
        errors=[]
        with open('../bundle526/'+name+'.csv') as f:
            for b in csv.DictReader(f):
                a=lookup[b['control'],b['sources'],int(b['i'] if 'i' in b else b['target'][:-1]),b['side']]
                for col in ('cells',score,'direct_delta','horizontal_delta',*[m+'_'+s for m in MODES for s in (('under','opposite') if kind=='stack' else ('facing','nonfacing'))]):
                    field={'direct_minus_horizontal':'S','gain':'F'}.get(col,col.replace('delta',kind))
                    errors.append(abs(a[field]-float(b[col])))
        assert len(errors)==432*8 and np.all(np.array(errors)<=1e-12)
        print(name,len(errors),'checks max error',max(errors))
    assert np.isnan(corr(np.ones(4),np.arange(4)))
    assert all(r['complete'] for r in leaves if r['mask']=='green')

def summarize(leaves):
    out=[]
    for mask,c,p in product(('green','dark'),('raw','detail'),(*pairs,'excess')):
        block={(r['d'],r['i']):r for r in leaves if (r['mask'],r['control'],r['sources'])==(mask,c,p)}
        for scope in ('distance','both_distances','both_masks_distances'):
            ids=[i for i in range(35,55) if all(block[d,i]['complete'] for d in (1,2))]
            if scope=='both_masks_distances':
                ids=[i for i in ids if all(r['complete'] for r in leaves if r['i']==i)]
            for d in ((1,2) if scope=='distance' else (1,2,'1-2')):
                use=[i for i in range(35,55) if block[d,i]['complete']] if scope=='distance' else ids
                rec=dict(scope=scope,mask=mask,control=c,sources=p,d=d,n=len(use),excluded=20-len(use),leaves=' '.join(map(str,use)))
                for m in metrics:
                    v=np.array([block[d,i][m] if d!='1-2' else block[1,i][m]-block[2,i][m] for i in use])
                    rec[m+'_mean']=v.mean() if use else np.nan
                    rec[m+'_positive']=int(sum(v>0))
                    rec[m+'_ties']=int(sum(v==0))
                out.append(rec)
    return out

if __name__=='__main__':
    if '--test' in sys.argv:
        check()
    else:
        a,inv=extract(False)
        rows,leaves=compute(a,range(35,55),(1,2))
        assert len(rows)==1280 and len(leaves)==800
        save('inputs',inv)
        save('sides',rows)
        save('leaves',leaves)
        save('aggregate',summarize(leaves))
        print([r for r in inv if r['status']!='ok'])
