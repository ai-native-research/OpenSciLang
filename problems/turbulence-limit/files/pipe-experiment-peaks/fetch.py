"""Optional public-source downloader and integrity checker. CC BY 4.0, dainuofei."""

import argparse
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path


def check_file(f, entry):
    if f.stat().st_size != entry['bytes']:
        raise ValueError(f'{f.name}: byte count differs; check for a changed file or HTML page.')
    h = hashlib.sha256()
    with f.open('rb') as stream:
        for part in iter(lambda: stream.read(1 << 20), b''):
            h.update(part)
    if h.hexdigest() != entry['sha256']:
        raise ValueError(f'{f.name}: SHA256 differs; do not apply old figure coordinates.')


def verify(folder, download=False, subset='all'):
    info = json.loads(Path(__file__).with_name('sources.json').read_text(encoding='utf-8'))
    selected = {
        'dns': (12, lambda f: f.endswith('.dat')),
        'small': (14, lambda f: f.endswith(('.dat', '.zip'))),
        'proof': (4, lambda f: f.endswith(('500.dat', '1140.dat', '500.dat.gz', '1140.dat.gz'))),
        'open': (
            16,
            lambda f: f.endswith(('.dat', '500.dat.gz', '1140.dat.gz')) or f.startswith('laufer'),
        ),
        'bars': (7, lambda f: f.startswith('Pipe_profiles_') or f == 'fior.pdf'),
        'all': (28, lambda f: True),
    }
    size, use = selected[subset]
    info = {name: entry for name, entry in info.items() if use(name)}
    if len(info) != size:
        raise ValueError(f'{subset}: expected {size} files, found {len(info)}.')
    if download:
        folder.mkdir(exist_ok=True, parents=True)
    for name, entry in info.items():
        if Path(name).name != name or not entry['url'].startswith('https://'):
            raise ValueError(f'Invalid source {name}')
        f = folder / name
        if f.exists():
            check_file(f, entry)
        elif download:
            print(f'Fetching {name}', flush=True)
            with tempfile.TemporaryDirectory(dir=folder) as tmp:
                dest = Path(tmp) / name
                subprocess.run(
                    [
                        'curl',
                        '-q',
                        '--fail',
                        '--location',
                        '--silent',
                        '--show-error',
                        '--proto',
                        '=https',
                        '--proto-redir',
                        '=https',
                        '--max-redirs',
                        '6',
                        '--connect-timeout',
                        '30',
                        '--max-time',
                        '1800',
                        '--retry',
                        '2',
                        '--max-filesize',
                        str(entry['bytes']),
                        '--output',
                        str(dest),
                        '--url',
                        entry['url'],
                    ],
                    cwd=Path.cwd(),
                    check=True,
                )
                check_file(dest, entry)
                dest.rename(f)
        else:
            raise FileNotFoundError(f'{f} missing; see README.md or run fetch.py --download')
    print(f"{len(info)} input hashes OK; {sum(v['bytes'] for v in info.values())} bytes.")


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('data', type=Path)
    ap.add_argument('--download', action='store_true', help='retrieve missing files via curl')
    group = ap.add_mutually_exclusive_group()
    for key, description in [
        ('dns', 'Rome profiles and single-height spectra'),
        ('proof', 'Rome B, C profiles and spectral maps'),
        ('open', 'both Rome subsets and the NBS scans'),
        ('bars', 'Rome profiles plus the Fiorini dissertation'),
        ('small', 'the dns subset plus the two research archives'),
    ]:
        group.add_argument(
            '--' + key, action='store_const', dest='subset', const=key, help=description
        )
    ap.set_defaults(subset='all')
    args = ap.parse_args()
    verify(args.data, args.download, args.subset)
