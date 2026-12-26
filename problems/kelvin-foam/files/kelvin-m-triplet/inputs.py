"""Offline input pinning. No network access and no execution of upstream programs.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See README.md for upstream terms.
"""

import gzip
import json
import sys
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions are part of the verification. Do not run with -O.")

HERE = Path(__file__).resolve().parent
FILES = Path("problems/kelvin-foam/files")
BAND = FILES / "kelvin-bloch-band"
SCALE = 1 << 26
TABLE_SHA = "15ecc68f5bed313eccc907d1531742a939973c3ab61d4add2b980593c0b0f875"
DATA = {
    "goal": (
        "research_v2/goal_b/goal_b_coercivity_cert.json",
        "1a70abe424ed1fc6c62d67a3ddcd033a5ab9e1552e4cf2f7859cec071e2584bc",
    ),
    "bulk": (
        "research_v2/cert/c1_bulk_cert.json",
        "0c46e5d6aabd46614c5e718fbf1e7e2b7926b4a54f9b23042e37d78f8f444996",
    ),
    "curve": (
        "research_v2/cert/c1_curves_cert.json",
        "801fb09b99a09224eefe4b2658b4423237345094bc652559a6536bf8b399b626",
    ),
    "sur": (
        "structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json",
        "939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4",
    ),
}
# The hashes of arc files refer to the decompressed bytes.
ARCS = {
    "12": "4f7e3e4c2310adbf6d7a7a0ca4aa57beac79327c7d8ad170aedac60d09d56e67",
    "24": "e1a576018d295691893c9c1c3386bcb10b31383ac3ed7957e80fe4e871047de8",
    "48": "40f0c4f3505ce500d9c8a6b53d415c9d399bcbf716a1970c448a95d91ea45103",
}
MOMENTS = "795965bf7bdccf99efe8598089eb106f765c771a86bf478e2418afd9787baf2f"
# Optional provenance checks. These sources are cited for comparison, not imported.
SOURCES = {
    "kelvin-x-split/proof.md": "6d69d6b9d1684039b1357b32a5481e5454b48f6227fa078fbc58b9d5134efbab",
    "kelvin-x-split/audit_torus.py": "1edf4d79d3608c4ce4316a80e3614851f8bcf3b06937390bad04ee1af6498410",
    "kelvin-x-split/check_x.py": "50b84e2386d9e1a45a46c7234d2e9beab4da87101039d286b592317632760f6f",
    "kelvin-x-split/estimates.py": "9849492d5007b5e5ae4b25d8ee2f251ef17b6c0b6cff5377c62acbcbf289fbdb",
    "kelvin-x-split/fields.py": "968d612115d5cf351315fda26f880309be441c5f10621eabc92fab2cef4498fa",
    "kelvin-x-split/lower.py": "298e2337be762807a8bd39c88874c57e4cd7861585865bdc4040775060927d12",
    "kelvin-x-split/model.py": "fdd0e6b7f8d14388d60585b3602b137d1d4281a764d9fe5eec7f1c78df842508",
    "kelvin-x-split/traces.py": "0dfcc41eff9ab5e71e6d06fd440ec7a9fbdcaa47584559a1f0cf430478b61a84",
    "kelvin-x-split/propose.py": "db1e4f9b0f57d85947ec2eba9e413fa840013c0cedf2174b48e56d6fdc647a99",
    "kelvin-bloch-band/proof.md": "5d2e2c0c7804971390d58a9454eeae6d5e4392e9f4fa867096181260c505c0e9",
    "kelvin-bloch-band/arcs.py": "9d9447ced17276f945469cee8e7be6875f62281979f7a5ea1ebfb1778455954e",
    "kelvin-bloch-band/patch.py": "5e5d6ecf38d318d0d1bf76f414bcb520a7d7aa52cff6a705929cf3d4a9886f65",
    "kelvin-bloch-band/geometry.py": "f5f2ba8d415c144f077425bb68f379bd9176c271d89130494a6e2c2d8e827d5f",
    "kelvin-odd-gap/verify.py": "59e9803f46f6f11c5af10d21a8dc7d578ec58383c91ff98c431f6361f1d40c6f",
}
_root = None


def pinned(path, digest, compressed=False):
    data = path.read_bytes()
    if compressed:
        data = gzip.decompress(data)
    if sha256(data).hexdigest() != digest:
        raise ValueError("SHA-256 mismatch for " + path.name)
    return data


def configure(root):
    """Call before importing modules that build the mesh or the chamber complex."""
    global _root
    if sys.flags.optimize:
        raise SystemExit("Assertions required")
    if _root is not None:
        raise RuntimeError("Use a fresh process for another input set")
    _root = Path(root)
    for name in DATA:
        raw(name)
    raw("mom")
    for name in ARCS:
        arc_bytes(name)
    print("Input hashes verified: four geometric JSON files, three arcs and moments")


def verify_sources():
    for name, digest in SOURCES.items():
        pinned(FILES / name, digest)
    print("Optional source hashes verified", len(SOURCES))


@lru_cache(None)
def raw(name):
    if name == "mom":
        data = pinned(BAND / "moments.json", MOMENTS)
    else:
        if _root is None:
            raise RuntimeError("Run check_m.py, controls.py or propose.py with an input directory")
        filename, digest = DATA[name]
        data = pinned(_root / filename, digest)
    return json.loads(data, parse_float=Q)


@lru_cache(None)
def arc_bytes(name):
    return pinned(BAND / (name + ".jsonl.gz"), ARCS[name], compressed=True)


def trials(path=None):
    buf = pinned(HERE / "fields.json", TABLE_SHA) if path is None else Path(path).read_bytes()
    print("Trial table SHA-256", sha256(buf).hexdigest())
    return json.loads(buf)
