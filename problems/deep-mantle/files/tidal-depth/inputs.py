"""Fetch or check the public model files. No raw GNSS data are fetched.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See sources.md.
"""

import argparse
import hashlib
from pathlib import Path
from urllib.request import urlopen

import numpy as np

BASE = "https://raw.githubusercontent.com/"
S40 = "SPECFEM/specfem3d_globe/b6fa4b6bea4369a9f6a933732aa15fa6c5e4df32/DATA/s40rts/"
BLQ = "bmatv/AU-OTLD-BLQ/0a82b94f90d45cbf523bcf372a226938013d7a22/"
MODELS = ("FES2014b_PREM", "GOT4.10c_PREM", "FES2014b_PREMdc", "TPXO9_atl_PREM")
DIGEST = {
    "S40RTS.dat": "56870490b155cf68ef07056608bab9bfe8147959829db9582e359dbc35353c4f",
    "GA_FES2014b_PREM_CM.blq": "043a30eae718736fcd9ed81a183fb63bf35a3786289a6227fca95daf2a46b0ab",
    "GA_FES2014b_PREM_CE.blq": "42e59249593622723d4e4d18d881efb5ea18a5a9d55bb3f75a09dac0e20e2280",
    "GA_GOT4.10c_PREM_CM.blq": "30965ef0237ab0cd39a8eaef70a1f533cb67df13370769ab338ae83d94445d2e",
    "GA_GOT4.10c_PREM_CE.blq": "623f9bc11c33606066d1165c61809737a2ae0405181ad9ed9e1a24a95a341aef",
    "GA_FES2014b_PREMdc_CM.blq": "7673f1b1c8d71ebf8b14dca42a672ff01e5a1d7ff02fcdc97d801cdb00ec92c9",
    "GA_FES2014b_PREMdc_CE.blq": "20f061e84c9f63c03f2984dca7283bb6607a1f91ca6c96ca1ed8157038386d8d",
    "GA_TPXO9_atl_PREM_CM.blq": "184039e4d8517a5f8d0886ccd2a51dcc5e06f133ec7da5b3b7c84b407633168b",
    "GA_TPXO9_atl_PREM_CE.blq": "e592b43c9e565174d5ec396f8514a7b31a85b4831df76acc84c7a70a3d382c98",
}


def check_inputs(folder, fetch=False):
    if fetch:
        folder.mkdir(parents=True, exist_ok=True)
    for key, digest in DIGEST.items():
        file = folder / key
        missing = not file.exists()
        if missing and fetch:
            url = BASE + (BLQ if key.endswith(".blq") else S40) + key
            print("GET", url, flush=True)
            with urlopen(url, timeout=60) as stream:
                data = stream.read(1_000_000)
        else:
            data = file.read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"bad digest for {file}")
        if missing:
            with file.open("xb") as f:
                f.write(data)


def blq(path, ids):
    """Column 1 (M2), positive up in m; positive Greenwich lag in degrees."""
    a = path.read_text(encoding="ascii").splitlines()
    values = {}
    for j, line in enumerate(a):
        if "lon/lat:" not in line:
            continue
        sta = line.split()[1].rstrip(",")
        lon, lat = map(float, line.split("lon/lat:")[1].split()[:2])
        amp = 1000 * float(a[j + 1].split()[0])
        lag = float(a[j + 4].split()[0])
        assert sta not in values
        values[sta] = lon, lat, amp * np.exp(-1j * np.deg2rad(lag))
    assert set(values) == set(ids) | {"LDHI", "RSBY", "TIDB"}  # 363 BLQ sites
    y = np.array([values[k] for k in ids])
    return y[:, 0].real, y[:, 1].real, y[:, 2]


def loading(folder, ids):
    fields = []
    for model in MODELS:
        lon, lat, cm = blq(folder / f"GA_{model}_CM.blq", ids)
        lo, la, ce = blq(folder / f"GA_{model}_CE.blq", ids)
        if not fields:
            pos = (lon, lat)
        np.testing.assert_array_equal(pos, (lo, la))
        np.testing.assert_array_equal(pos, (lon, lat))
        fields.append(np.stack((cm, ce, ce), axis=1))  # JPL, ESA, CODE
    return *pos, np.stack(fields, axis=-1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument(
        "--fetch", action="store_true", help="download missing public model files"
    )
    args = parser.parse_args()
    check_inputs(args.folder, args.fetch)
    print(f"Verified {len(DIGEST)} model files.")
