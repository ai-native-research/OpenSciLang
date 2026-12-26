#!/usr/bin/env python3
"""Finite-value controls on the current code, with temporary files only.
dainuofei, CC BY 4.0.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
from sources import ROOT, HERE, OUT, TOOLS, compile_program, require, verify_tools


def failed_trial(folder,cc):
    """Inject a bad coordinate immediately before one solve, in scratch copies only."""
    import combo
    from sources import rows, raw_path
    for name in ('sweep','combo','branches'):
        source = (HERE/(name+'.cpp')).read_text()
        anchor = 'solver.solve(trial,2200,4e-6);'
        require(source.count(anchor)==1,name+' fault injection')
        copy = folder/(name+'.cpp')
        # Use separate scratch directories so each #include
        # resolves to the original sweep.cpp, never another injected file.
        if name!='sweep':
            copy = folder/(name+'-test')/(name+'.cpp')
            copy.parent.mkdir()
        copy.write_text(source.replace(anchor,'trial[0].o.x=stod("nan"); '+anchor))
        exe = folder/(name+'-fault')
        subprocess.run([cc,'-std=c++17','-O3','-fno-math-errno','-ffp-contract=off',
                        '-I',HERE,'-I',TOOLS,copy,'-o',exe],cwd=ROOT,check=True)
        prefix = folder/name
        if name=='sweep':
            move = rows('data/D6i.csv')[0]['move']
            cmd = [exe,'tip4p',raw_path('D5i-i'),prefix,'10']
        elif name=='branches':
            move = next(r['move'] for r in rows('data/D6i.csv') if r['move'].startswith('C-'))
            cmd = [exe,'tip4p',combo.source('Ti'),prefix]
        else:
            move = combo.read_table('Ti')[0][0]
            goal = combo.winners()['T']
            cmd = [exe,'tip4p',combo.source('Ti'),prefix,goal['E_u'],goal['E_i']]
        out = subprocess.run(cmd if name=='branches' else [*cmd,'--audit'],cwd=ROOT,text=True,input=move+'\n',capture_output=True)
        row, = rows(prefix.with_suffix('.csv'))
        last = out.stdout.strip().splitlines()[-1].split()
        if name=='branches':
            bad = row['graph_match']==row['assignment_match']=='-1'
        else:
            bad = row['core']=='-1' and not row['lower']
        require(out.returncode==2 and 'nonfinite' in out.stderr and move in out.stderr and
                row['move']==move and bad and
                last[:2]==['end','1'] and last[3 if name=='sweep' else 2]=='1' and
                not list(folder.glob(name+'-*.xyz')) and not rows(folder/(name+'-trace.csv')),
                (name,'bad trial accounting',out.stderr))
        print(name,'one injected failure, no successful trial or product',flush=True)


def check(folder):
    start = HERE/'tip4p-n150-i.xyz'
    dest = folder/'forbidden.xyz'
    exe = compile_program('guard',HERE/'guard_test.cpp')
    subprocess.run([exe,start,dest,'nan','+inf','-inf'],cwd=ROOT,check=True)
    require(not dest.exists(),'invalid XYZ')
    # The checked compilation units must refuse fast-math.
    cc = os.environ.get('CXX','c++')
    for flag in ('-ffast-math','-ffinite-math-only'):
        run = subprocess.run([cc,'-std=c++17',flag,'-fsyntax-only','-I',TOOLS,
                              HERE/'polish.cpp'],cwd=ROOT,capture_output=True,text=True)
        require(run.returncode!=0 and 'Finite-value checks require' in run.stderr,flag)
        print('refused',flag)
    bad = folder/'bad.xyz'
    def failure(program,*args):
        cmd = [program,*args] if program.name=='guard-onearm' else [program,'tip4p',*args]
        result = subprocess.run(cmd,cwd=ROOT,capture_output=True,text=True)
        require(result.returncode==2 and 'failed:' in result.stderr and
                not dest.exists() and not result.stdout,(program,result.stderr))
    programs = dict(polish=[bad,dest],hop=[bad,dest,'10','7','1','2'],
                    erode=[bad,dest,'10','7','1'],clamp=[start,bad,dest,dest],
                    sweep=[bad,dest,'8'],combo=[bad,dest,'0','0'],branches=[bad,dest],onearm=[bad,dest])
    for name,args in programs.items():
        exe = compile_program('guard-'+name,HERE/(name+'.cpp'))
        for pos,z in enumerate(('nan','inf','-inf')):
            lines = start.read_text().splitlines()
            words = lines[2+pos].split()
            words[1+pos] = z
            lines[2+pos] = ' '.join(words)
            bad.write_text('\n'.join(lines)+'\n')
            failure(exe,*args)
        if name=='combo':
            failure(exe,start,dest,'nan','0')
        if name=='hop':
            failure(exe,start,dest,'10','7','1','inf')
        print(name,'rejected invalid inputs',flush=True)
    failed_trial(folder,cc)
    from diagnostics import finite
    for z in (float('nan'),float('inf'),-float('inf')):
        try:
            finite(1.,[[1.,2.],[z,3.]])
        except ValueError:
            continue
        raise ValueError('nonfinite diagnostic accepted')
    print('Python rejected injected components')


if __name__=='__main__':
    verify_tools()
    OUT.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=OUT) as temp:
        check(Path(temp))
