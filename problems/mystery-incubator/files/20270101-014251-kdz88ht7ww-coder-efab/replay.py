"""Replay the retrospective ATF comparison. Python 3.8+, standard library."""
import argparse
import hashlib
from pathlib import Path
import re
from typing import NamedTuple

SHA256 = "43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2"
EXCLUDED = {"P008212", "P009204"}
CONTEXTS = ("P008976", "P008991", "P009155")
SIGN = "M379~c"
PAIR = "1(N30C) 1(N30D)"


def bucket(pid):
    return int(hashlib.sha256(pid.encode("ascii")).hexdigest()[:8], 16) % 100


class Row(NamedTuple):
    pid: str
    face: str
    line: int
    raw: str

    @property
    def fields(self):
        body = self.raw.split(maxsplit=1)[-1]
        label, _, amount = body.partition(",")
        return label.strip(), " ".join(amount.split())

    def show(self):
        print(f"{self.pid} b{bucket(self.pid):02} L{self.line} {self.face} {self.raw}")


def collect(data):
    if hashlib.sha256(data).hexdigest() != SHA256:
        raise ValueError("SHA256 mismatch. Supply the original starter ATF bytes.")
    ids = set()
    pid = None
    groups = {name: [] for name in (
        "Exact free token", "Compound component", "Modified or flagged",
        *CONTEXTS, "Exact C+D", "Other M379 family", "M064~a and M012",
        "Lone x with N30C or N30D")}
    for n, source in enumerate(data.splitlines(), 1):
        if source.startswith(b"&"):
            pid = None
            key = source[1:].split()[0].decode("ascii")
            if (re.fullmatch(r"P[0-9]{6}", key) and key not in EXCLUDED
                    and bucket(key) <= 64):
                if key in ids:
                    raise ValueError("Repeated ID " + key)
                ids.add(key)
                pid, face = key, "?"
            continue
        if pid is None:
            continue
        raw = source.decode("utf8").strip()
        if raw.startswith("@"):
            if not raw.startswith("@column"):
                face = raw[1:]
            continue
        row = Row(pid, face, n, raw)
        numbered = bool(re.match(r"^[0-9]", raw))
        if pid in CONTEXTS and face == "obverse" and (numbered or raw.startswith("$")):
            groups[pid].append(row)
        if not numbered:
            if SIGN in raw:
                raise ValueError(f"Unclassified mention at L{n}")
            continue
        label, amount = row.fields
        if SIGN in raw:
            if SIGN in label.split():
                groups["Exact free token"].append(row)
            elif re.search(r"[|+]M379~c[|+]", label):
                groups["Compound component"].append(row)
            else:
                groups["Modified or flagged"].append(row)
        elif "M379" in label:
            groups["Other M379 family"].append(row)
        if amount == PAIR:
            groups["Exact C+D"].append(row)
        if re.search(r"M064~a|M012\b", label):
            groups["M064~a and M012"].append(row)
        if label == "x" and re.search(r"N30[CD]", amount):
            groups["Lone x with N30C or N30D"].append(row)
    return ids, groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atf", type=Path)
    args = parser.parse_args()
    try:
        ids, groups = collect(args.atf.read_bytes())
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print("Verified SHA256", SHA256)
    print(len(ids), "eligible records; b = bucket; L = ATF line. Control groups overlap.")
    for name, rows in groups.items():
        print(f"\n{name} ({len(rows)} lines)")
        for row in rows:
            row.show()


if __name__ == "__main__":
    main()
