"""Fetch SHA-256 pinned inputs. No downloaded code is executed by this file.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See the accompanying record.
Usage: python3 fetch.py CACHE [--full]
"""

import hashlib
import json
import sys
import urllib.request
from pathlib import Path

COMMIT = "6cf9bf96f940d0af0a2868072ed8fb23b8de515f"
URL = "https://raw.githubusercontent.com/rathmango/project-kelvin/" + COMMIT + "/"
CERT = "research_v2/goal_b/goal_b_coercivity_cert.json"
SHA = "1a70abe424ed1fc6c62d67a3ddcd033a5ab9e1552e4cf2f7859cec071e2584bc"
QUICK = [
    "research_v2/cert/c1_bulk_cert.json",
    "research_v2/cert/c1_curves_cert.json",
    "structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json",
]
FULL = [
    "research_v2/cert/c1_curves_and_traces.py",
    "research_v2/verify_p8b_interval_pilot.py",
    "experiments/scripts/s20v2_gate20a2a_certify_surrogate.py",
    "experiments/scripts/s20v2_a1_subthreshold_witness.py",
    "research_v2/p6a_chart_results.json",
    "structures/certificates/s20v2_a15_rect48_y3reg_ltps.json",
]


def obtain(root, rel, digest):
    path = root / rel
    if path.is_file():
        data = path.read_bytes()
    else:
        with urllib.request.urlopen(URL + rel, timeout=90) as f:
            data = f.read()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("SHA-256 mismatch for " + rel)
    print(rel, digest)
    if not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        with path.open("xb") as f:
            f.write(data)
    return data


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3) or sys.argv[2:] not in ([], ["--full"]):
        raise SystemExit("usage: python3 fetch.py CACHE [--full]")
    base = Path(sys.argv[1])
    pins = json.loads(obtain(base, CERT, SHA))["pins"]
    for name in QUICK + (FULL if len(sys.argv) == 3 else []):
        obtain(base, name, pins[name])
