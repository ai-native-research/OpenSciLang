"""Data inventory and build routines. dainuofei. CC BY 4.0."""
from pathlib import Path
import csv
import gzip
import hashlib
import os
import subprocess
import sys
from functools import lru_cache
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ICE = HERE.parents[1]
ROOT = ICE.parents[1]
OUT = ROOT / '.cache' / 'ice150'
TOOLS = ICE / 'tools'
FILES = ICE / 'files'
BASE = FILES / 'ice-baseline'
CROSS = FILES / 'ice-baseline-tip4p-check'
CHARGE = FILES / 'ice-charge-window' / 'xyz'
GAVIN_ID = '20261226-124301-gavinnull-c2b0'
GAVIN = Path(os.environ.get('ICE150_GAVIN_DIR', FILES / GAVIN_ID)).resolve()
POTS = {'T': 'tip4p', 'V': 'tip4p-2005', 'I': 'tip4p-ice'}
sys.path.insert(0, str(TOOLS))
for env in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[env] = '1'
os.environ['PYTHONDONTWRITEBYTECODE'] = '1'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_tools():
    known = {'search.cpp': 'adf9a4d6e9629527d2e7a9671c93d0b4962acf27092976cfe6682898747d43ca',
             'water.py': '12f523c0821e236e628a3742a85b6b488f106409edd53e0f86b4f83fe3b1c318'}
    for name, expected in known.items():
        require(hashlib.sha256((TOOLS/name).read_bytes()).hexdigest() == expected,
                f'Use repository snapshot 1664697f for {name}')


def historical_program(kind):
    """Exact original source text for explicit trajectory replay, never for validation."""
    known = {
        'field.h': 'd2f06516a3571c4fcb747c269f12db0b852501839d9a817f1799ef823958cc03',
        'moves.h': 'fe2480d037089f4e1480175b856cdfe5cadcd9bb3995f1c0bf394ac39e6b3f2b',
        'erode.cpp': 'cf8500e451bfa0ab7bd620dae5c3f21ea3019e14279650a1b9ca78d6525a5657',
        'hop.cpp': '0c001ce9cef7da65a53cc1eada5d28447b06b982900488a7ba9a834eda27fcb7'}
    require(kind in ('hop','erode'),kind)
    folder = OUT/'history'
    folder.mkdir(parents=True,exist_ok=True)
    for name,digest in known.items():
        data = (HERE/'history'/(name+'.txt')).read_bytes()
        require(hashlib.sha256(data).hexdigest()==digest,name)
        (folder/name).write_bytes(data)
    return folder/(kind+'.cpp')


def compile_program(name, src, fast=False):
    """Run only the local compiler. Generated files are under .cache/ice150."""
    OUT.mkdir(exist_ok=True, parents=True)
    exe = OUT / name
    flags = ['-march=native', '-ffast-math'] if fast else ['-fno-math-errno', '-ffp-contract=off']
    subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3', *flags,
                    '-I', TOOLS, src, '-o', exe], cwd=ROOT, check=True)
    return exe


def frames(path):
    """Split XYZ into strings, preserving order and decimal input."""
    lines = path.read_text(encoding='utf8').splitlines()
    i = 0
    while i < len(lines):
        n = int(lines[i])
        rows = lines[i+2:i+2+n]
        require(len(rows) == n and n % 3 == 0 and
                [r.split()[0] for r in rows] == list('OHH')*(n//3), str(path))
        yield '\n'.join(lines[i:i+n+2])+'\n'
        i += n+2


def public():
    """Old results, with the full target name in the path if parameters changed."""
    for folder, tag in ((BASE, 'b'), (CROSS, 'x')):
        for f in sorted(folder.glob('*-n150*.xyz')):
            yield tag+'-'+f.stem, f, 1, f.read_text(encoding='utf8')
    for k, block in enumerate(frames(CHARGE/'relaxed.xyz'), 1):
        if block.startswith('450\n'):
            yield f'q{k}', CHARGE/'relaxed.xyz', k, block


def rows(name):
    path = HERE/name
    if path.parent==HERE/'data' and path.stem.startswith('D') and path.suffix=='.csv':
        with gzip.open(path.with_suffix('.csv.gz'), 'rt', encoding='utf8', newline='') as fp:
            return list(csv.DictReader(fp))
    with path.open(encoding='utf8', newline='') as fp:
        return list(csv.DictReader(fp))


@lru_cache(maxsize=1)
def packed():
    paths = rows('data/packed.csv')
    index = {r['path']:r for r in paths}
    with ZipFile(HERE/'coordinates.zip') as z:
        require(len(index)==len(paths)==len(z.namelist()) and set(z.namelist())==set(index),
                'packed XYZ inventory')
    return index


def stored(path):
    """Resolve an original relative XYZ path. Never extract arbitrary ZIP paths."""
    path = HERE/path
    rel = path.relative_to(HERE).as_posix()
    require('..' not in path.parts and path.suffix=='.xyz',str(rel))
    item = packed().get(rel)
    if item is None:
        return path
    with ZipFile(HERE/'coordinates.zip') as z:
        size = int(item['bytes'])
        require(0<size==z.getinfo(rel).file_size<6_000_000,rel)
        data = z.read(rel)
    require(hashlib.sha256(data).hexdigest()==item['sha256'],rel)
    dest = OUT/'unpacked'/rel
    dest.parent.mkdir(exist_ok=True,parents=True)
    if not dest.exists() or dest.read_bytes()!=data:
        dest.write_bytes(data)
    return dest


def raw_path(name):
    return stored('raw/'+name+'.xyz')


def raw_paths():
    names = sorted([*(p.name for p in (HERE/'raw').glob('*.xyz')),
                    *(k[4:] for k in packed() if k.startswith('raw/'))])
    require(len(names)==len(set(names))==59,'raw inventory')
    return [stored('raw/'+k) for k in names]


def relative(path):
    if path.is_relative_to(OUT/'unpacked'):
        return Path(HERE.name)/path.relative_to(OUT/'unpacked')
    if path.parent==GAVIN:
        return Path(GAVIN_ID) / path.name
    return path.relative_to(FILES)


def cut_source(start):
    folder = {'x':CROSS, 'g':GAVIN}[start[0]]
    path = folder/(start[2:]+'.xyz')
    require(path.name in ('tip4p-n175-ice-from-tip4p-ice.xyz','tip4p-n175-from-tip4p-ice.xyz',
                          'tip4p-n175-ice.xyz','tip4p-n175.xyz'), 'cut origin')
    return path


def inventory():
    old = list(public())
    require(len(old)==18, 'unexpected source count')
    for name, path, frame, block in old:
        yield name, 'old', path, frame, block
    # A file called tip4p-n175-from-n150.xyz has 175 waters.
    recent = [p for p in sorted(GAVIN.glob('*.xyz'))
              if p.read_text(encoding='utf8').splitlines()[0].strip()=='450']
    require(len(recent)==9, 'missing nine 150-molecule inputs from '+GAVIN_ID)
    for path in recent:
        block, = frames(path)
        yield 'g-'+path.stem, 'recent', path, 1, block
    for run in rows('runs.csv'):
        for name in run['products'].split():
            path = raw_path(name)
            block, = frames(path)
            yield name, run['stage'], path, 1, block

if __name__=='__main__':
    for name in packed():
        stored(name)
    print(len(packed()),'verified XYZ files in',OUT/'unpacked')
