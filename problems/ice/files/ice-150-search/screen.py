#!/usr/bin/env python3
"""Optional size selection check. Only screening, no new candidate search.
dainuofei, CC BY 4.0.
"""
import csv
import subprocess
import sys
import time
from sources import (HERE, BASE, CROSS, CHARGE, POTS, OUT, ROOT,
                     verify_tools, compile_program, frames, require, GAVIN, GAVIN_ID, relative)

verify_tools()
import water


def screen():
    start = time.monotonic()
    exe = compile_program('screen-polish',HERE/'polish.cpp',False)
    folder = OUT/'screen'
    folder.mkdir(exist_ok=True)
    sources = []
    for src in (BASE,CROSS):
        for path in sorted(src.glob('*.xyz')):
            sources.append(path)
    sources += [CHARGE/'relaxed.xyz',CHARGE/'controls.xyz']
    sources.extend(sorted(GAVIN.glob('*.xyz')))
    # inputs.xyz repeats coordinates already in the first two directories.
    keep = []
    for path in sources:
        for k, data in enumerate(frames(path),1):
            n = int(data.splitlines()[0])//3
            if n in (123,150,175,200):
                keep.append((n,relative(path),k,data))
    require([sum(a==n for a,*_ in keep) for n in (123,150,175,200)]==[8,27,30,107],
            'check the snapshot')
    boundary = next(i for i,(_,path,_,_) in enumerate(keep) if path.parts[0]==GAVIN_ID)
    require(boundary==151 and len(keep)-boundary==21,'selection dates')
    gap = []
    calls = 0
    cpu = 0.
    for key, model in POTS.items():
        table = {}
        final = folder/(key+'.xyz')
        with final.open('w', encoding='utf8') as f:
            for no, (n, path, k, data) in enumerate(keep,1):
                raw, opt = folder/'raw.xyz',folder/'polished.xyz'
                raw.write_text(data,encoding='utf8')
                info = subprocess.run([exe,model,raw,opt],cwd=ROOT,capture_output=True,
                                      check=True,text=True).stdout.split()
                calls += int(info[3])
                cpu += float(info[4])
                e, core = float(info[0]), int(info[2])
                require(float(info[1]) < 5e-6, (key,path,k))
                (_,mols), = water.read(opt)
                require(core==len(water.ice(mols)[1]), (key,path,k))
                lines = opt.read_text(encoding='utf8').splitlines()
                lines[1]+=f' input={path} frame={k}'
                f.write('\n'.join(lines)+'\n')
                state=n,core>=10
                if state not in table or e<table[state][0]-1e-6:
                    table[state]=(e,no)
                if no in (boundary,len(keep)):
                    label = 'original' if no==boundary else 'including_264'
                    for size in (123,150,175,200):
                        (u,iu),(i,ii) = table[size,False],table[size,True]
                        gap.append((label,model,size,iu,ii,i-u))
        with (folder/(key+'.txt')).open('w',encoding='utf8') as log:
            subprocess.run([sys.executable, 'problems/ice/tools/water.py','check',
                            final.relative_to(ROOT)],cwd=ROOT,check=True,stdout=log)
        report = (folder/(key+'.txt')).read_text(encoding='utf8')
        require('NOT VALID' not in report and 'not relaxed' not in report, key)
    gap.sort(key=lambda x:(x[0]!='original',abs(x[-1])))
    with (folder/'gaps.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(('sources','model','n','row_u','row_i','G'))
        w.writerows(gap)
    for r in (gap[0],gap[12]):
        print('Closest',*r)
    print('Full pair evaluations',calls, 'polish CPU',round(cpu,3),
          'wall seconds',round(time.monotonic()-start,2))
    require(gap[0][1:3]==('tip4p',150), 'different initial ordering')


if __name__=='__main__':
    screen()
