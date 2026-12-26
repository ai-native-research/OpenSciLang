"""Optional, in-memory comparison with a locally supplied copy of Milo Thielemans (2022).
No downloads or row exports. dainuofei, OpenAI Codex (GPT-6), CC BY 4.0 (code only).
"""

import argparse
import csv
import hashlib
import re
import subprocess
from pathlib import Path

import audit
from audit import F, require

PDF_SHA256 = "c7c8ffeb374cf248474be9f329d0ae4d4b76bfb4d60062ae7db4fba21cf69efd"
# A single checksum of the entire canonical comparison CSV, including its header.
# No stored reference values, per-cell digests or group statistics.
SAMPLE_SHA256 = "1b121cbdfcec9c1cf5c5f61feb5a9d4945fa6069d6d709f086cafe71975e50ad"
MANIFEST = Path(__file__).with_name("papers.csv")


def check_manifest():
    with MANIFEST.open(encoding="utf-8", newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["key"] == "Th"]
    require(
        len(rows) == 1
        and tuple(rows[0][k] for k in ("filename", "role", "spots", "sha256"))
        == ("gent.pdf", "local_only", "41", PDF_SHA256),
        "Th manifest mismatch",
    )


def check_pdf(data):
    require(
        hashlib.sha256(data).hexdigest() == PDF_SHA256,
        "gent.pdf SHA-256 mismatch; expected the edition in papers.csv",
    )


def pages_from(path):
    check_manifest()
    require(path.is_file(), "Supply the local gent.pdf listed in papers.csv")
    data = path.read_bytes()
    check_pdf(data)
    # Feed precisely the verified bytes to Poppler. Never reopen the path or save its text.
    try:
        result = subprocess.run(
            ["pdftotext", "-layout", "-enc", "UTF-8", "-", "-"],
            input=data,
            capture_output=True,
            cwd=Path.cwd(),
            timeout=90,
            check=True,
        )
    except FileNotFoundError:
        raise ValueError("Optional check requires Poppler pdftotext on PATH") from None
    pages = (
        result.stdout.decode("utf-8")
        .translate(str.maketrans({"−": "-", "–": "-", "‐": "-", "×": "x"}))
        .split("\f")
    )
    require(
        len(pages) >= 64 and "Milo Thielemans" in pages[0] and "personal use" in pages[3],
        "Unexpected edition, permission page or pagination",
    )
    return {
        p: [" ".join(line.split()) for line in pages[p - 1].splitlines() if line.strip()]
        for p in (63, 64)
    }


def parse(pages):
    """Read the first energy column. Retain the spelling of each decimal token."""
    rows = []
    for p, table, start, count in [(63, "5.1", -100, 31), (64, "5.2", 55, 30)]:
        lines = pages[p]
        require(
            len(lines) == count + 7 and lines[:3] == ["5 Tables", "J2", "J1"],
            "Th table shape or coupling header",
        )
        require(
            lines[3].startswith("E0 /(J1 N ) E0 /(J1 N ) oc ")
            and lines[3].count("E0") == 2
            and lines[3].count("MN2") == 4,
            "Th column order",
        )
        require(
            lines[-3].startswith("Tabel " + table + ":")
            and "4x4" in lines[-3]
            and "denoted oc" in lines[-2]
            and lines[-1] == str(p - 11),
            "Th caption or page",
        )
        for i, line in enumerate(lines[4:-3]):
            tokens = line.split()
            require(
                len(tokens) == 7
                and re.fullmatch(r"-?\d+(?:\.\d+)?", tokens[0])
                and all(re.fullmatch(r"-\d+\.\d+", x) for x in tokens[1:3])
                and all(re.fullmatch(r"-?\d+\.\d+", x) for x in tokens[3:]),
                "Th row layout",
            )
            g = F(tokens[0]) * 100
            require(g == start + 5 * i, "Th missing, duplicated, reordered or off-grid coupling")
            if g < 0:
                continue
            whole, hundredths = divmod(int(g), 100)
            rows.append(
                {
                    "source": "Th",
                    "L": "4",
                    "g": f"{whole}.{hundredths:02d}",
                    "pdf_page": str(p),
                    "locator": table + "/E0",
                    "method": "ED",
                    "kind": "ED",
                    "trace": "own",
                    "bc": "context",
                    "unit": "e",
                    "raw": tokens[1],
                    "sigma_raw": "",
                    "var_raw": "",
                }
            )
    require(len(rows) == len({r["g"] for r in rows}) == 41, "Th selection size")
    return rows


def reconstruct(public, extra):
    """Build new cells, including new counts for the old rows. No mutation of the public sample."""
    inputs = [c.row for group in public.values() for c in group.values()]
    require(len(inputs) == 502 and len(extra) == 41, "sample sizes")
    combined = audit.rebuild(inputs + extra)
    require(
        audit.sample_digest(combined) == SAMPLE_SHA256,
        "Reconstructed sample differs from the checked 543-row edition",
    )
    audit.verify_rows(combined)
    return combined


def check(path, public=None):
    pages = pages_from(path)
    if public is None:
        public = audit.read()
    audit.verify_public(public, lambda *args: None)
    combined = reconstruct(public, parse(pages))
    stats, ed, counts, triples = audit.audit(combined, lambda *args: None, local=True)
    # No per-coupling output, including diagnostics at g=0 and individual concavity margins.
    print("Th: PDF SHA-256 OK, 41 positions parsed, whole-sample SHA-256 OK")
    print(
        "Local only: public 502 + Th 41 =",
        sum(map(len, combined.values())),
        "rows,",
        len(combined),
        "groups,",
        counts["cells"],
        "ED cells",
    )
    for label, counter in [("All", stats), ("ED", ed)]:
        print(label, sum(counter.values()), "pairs", {k: counter[k] for k in audit.FLAGS})
    print(
        "ED over finer step",
        counts["over_finer"],
        "disjoint",
        counts["disjoint"],
        "singletons",
        counts["singles"],
        "groups without P",
        counts["without_P"],
    )
    print("Concavity triples", triples, "OK")
    return 41


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path, help="local gent.pdf matching papers.csv")
    args = parser.parse_args()
    try:
        check(args.pdf)
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
        raise SystemExit(f"Local check failed: {exc}") from None
