"""Download the seven public CSVs, or verify an existing copy offline."""
import argparse
import hashlib
from pathlib import Path
from urllib.request import urlopen

RECORD = {"v1": 14668514, "v2": 15500934, "v3": 15538252}
SHA256 = {
    "v1/Fig4.csv": "175dd4339886dabb4eaf1ef261d61b55d26ea334095c1739d57eba29334525a9",
    "v1/Sup2.csv": "c2a35e92851a11b46010763f599cd6fa2a726ba8e5d165135c76404d632a3be1",
    "v2/updated_Fig4.csv": "97419d66d74d985ad403d7df698e0a2d28eb07b5f8274ca8b3b3301d5292f926",
    "v3/Fig1.csv": "86a3cc016efed5158405b91030abfcca74909b24a2ad0315904af024a132dde7",
    "v3/Fig2.csv": "559f7874e216a4462c969d6a26fab5572d807163057d0afbb3746d05e21d73c4",
    "v3/Fig4.csv": "97419d66d74d985ad403d7df698e0a2d28eb07b5f8274ca8b3b3301d5292f926",
    "v3/Sup2.csv": "5e7adfba196105fc6da6df2b29ec48bb10fba4a25e1917e1f76eefb593c89473",
}


def verified(name, data):
    if hashlib.sha256(data).hexdigest() != SHA256[name]:
        raise ValueError(f"SHA-256 mismatch: {name}")
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    root = parser.parse_args().directory
    for name in SHA256:
        path = root / name
        if path.exists():
            verified(name, path.read_bytes())
        else:
            version, file = name.split("/")
            url = f"https://zenodo.org/api/records/{RECORD[version]}/files/{file}/content"
            with urlopen(url, timeout=45) as response:
                data = verified(name, response.read())
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as out:
                out.write(data)
        print("verified", name)
