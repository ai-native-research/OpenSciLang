"""Negative controls; only modify in-memory copies. dainuofei, OpenAI Codex (GPT-6), CC BY 4.0."""

import argparse
import csv
import io
from pathlib import Path

import audit
from audit import F, collect, decode, read, reference, require
from pdf_check import extract, manifest, scan, verify_cells


def rejects(label, action):
    try:
        action()
    except ValueError:
        print("caught", label)
        return
    raise ValueError("missed: " + label)


def offline(t):
    require(
        decode("-8.0000(25)", 4, "E") == (F("-0.5"), F(1, 160000), F(25, 160000)),
        "uncertainty rescaling",
    )
    require(
        decode("0.1000(1)", 6, "-e") == (-F(1, 10), F(1, 10000), F(1, 10000)),
        "minus E sign and precision",
    )
    require(decode("-72.000", 6, "Pauli") == (-F(1, 2), F(1, 144000), None), "4N")
    require(
        t[6, 50]["Gol/ED"].difference(t[6, 50]["S/A1"])[1:] == ("EQ", "yes"), "touching intervals"
    )
    require(
        t[6, 40]["Gol/ED"].difference(t[6, 40]["Wei/ED"])[1:] == ("GT", "no"),
        "just over threshold",
    )
    require(
        t[4, 40]["S/ED"].difference(t[4, 40]["VB/ED"])[1:] == ("fine", "no"),
        "below coarse threshold but disjoint",
    )
    require(
        t[4, 50]["VB/DMRG"].difference(t[4, 50]["VB/ED"])[0] == -F("1.5625e-15"),
        "floating-point tail",
    )
    require(
        t[6, 45]["Chen/ED"].row["raw"] == t[6, 45]["W16/ED"].row["raw"]
        and t[6, 45]["Chen/ED"].trace == "S/missing",
        "value vs attribution",
    )
    rejects("duplicate observation", lambda: collect([t[6, 45]["Chen/ED"].row] * 2))
    rejects("dangling parenthesis", lambda: decode("-0.49023(1))", 6, "e"))
    rejects("blank ED used as zero", lambda: decode("-", 6, "e"))
    for g, wrong in [(65, "S/B1"), (70, "S/A1")]:
        group = t[6, g]
        rejects(
            f"wrong branch at g={g / 100}",
            lambda group=group, wrong=wrong: require(
                group[wrong].value == reference(group).value, "wrong sector"
            ),
        )
    papers = manifest(t)
    require(
        sum(int(r["spots"]) for r in papers.values() if r["role"] != "local_only") == 813,
        "public PDF denominator",
    )
    inputs = audit.public_rows()
    inputs[0]["gt_count"] = str(int(inputs[0]["gt_count"]) + 1)
    rejects("stale gt_count", lambda: audit.verify_rows(collect(inputs)))
    fresh = audit.rebuild(inputs)
    require(audit.energy_csv(fresh) == audit.energy_csv(t), "regeneration from inputs only")
    rejects(
        "missing source observation",
        lambda: audit.audit(audit.rebuild(inputs[:-1]), lambda *a: None),
    )
    rejects("public sample as local", lambda: audit.audit(t, lambda *a: None, local=True))
    rejects(
        "one-column source change",
        lambda: require(
            audit.sample_digest(audit.rebuild([dict(inputs[0], locator="?")] + inputs[1:]))
            == audit.PUBLIC_SHA256,
            "source metadata",
        ),
    )
    print("offline controls OK")


def local_faults(t, path):
    """Use only the verified local file, mutating copies in RAM. Never echo a cell."""
    import local_th as th

    pages = th.pages_from(path)
    extra = th.parse(pages)
    before = audit.sample_digest(t)
    combined = th.reconstruct(t, extra)
    require(before == audit.sample_digest(t), "local calculation mutated the public sample")
    rejects("changed PDF bytes", lambda: th.check_pdf(path.read_bytes() + b"x"))
    for label, index, replacement in [
        ("swapped column header", 3, pages[63][3].replace("E0", "oc", 1)),
        ("wrong caption", -3, pages[63][-3].replace("5.1", "5.2")),
        ("repeated coupling", -4, pages[63][-5]),
        ("row missing", -4, None),
    ]:
        changed = {key: list(lines) for key, lines in pages.items()}
        if replacement is None:
            del changed[63][index]
        else:
            changed[63][index] = replacement
        rejects(label, lambda changed=changed: th.parse(changed))
    changed = {key: list(lines) for key, lines in pages.items()}
    row = changed[64][4].split()
    row[1], row[2] = row[2], row[1]
    changed[64][4] = " ".join(row)
    rejects("adjacent approximation substituted", lambda: th.reconstruct(t, th.parse(changed)))
    shifted = [dict(extra[0], raw=extra[0]["raw"] + "0")] + extra[1:]
    rejects("added decimal place", lambda: th.reconstruct(t, shifted))
    rejects("local rows exported", lambda: audit.energy_csv(combined))
    rejects("local groups exported", lambda: audit.ed_groups(combined))
    rejects("local pairs exported", lambda: audit.pairs(combined, csv.writer(io.StringIO())))
    rejects("local alerts exported", lambda: audit.alerts(combined))
    print("local-only controls OK")


def pdf_faults(t, root):
    def probe(key, name, p, old, new, label):
        pages = extract(root / (name + ".pdf"))
        require(old in pages[p], f"control text absent: {label}")
        verify_cells(key, scan(key, pages), t)
        pages[p] = pages[p].replace(old, new, 1)
        rejects(label, lambda: verify_cells(key, scan(key, pages), t))

    # Preserve the PDF layout in these controls: mutate the two values or
    # move one value into the empty A1 slot without changing a single digit.
    row = next(
        s
        for s in extract(root / "9402061v2.pdf")[28].splitlines()
        if s.lstrip().startswith("0.70 ")
    )
    swapped = (
        row.replace("-0.529951", "TEMP")
        .replace("-0.530001", "-0.529951")
        .replace("TEMP", "-0.530001")
    )
    probe("S", "9402061v2", 28, row, swapped, "A1/B1 transposition")
    width = row.index("-0.530001") - row.index("-0.529951")
    probe("S", "9402061v2", 28, " " * width + "-0.848364", "-0.848364", "1.20 moved left")
    probe("S", "9402061v2", 28, "-0.503810", "-0.50381", "lost trailing zero")
    probe("S97", "9707123v1", 15, "-0.701777(7)", "-0.7017777", "error digit concatenated")
    probe(
        "Mor",
        "1410.7557v2",
        15,
        "per site with J2 = 0.6",
        "per site with J2 = 0.5",
        "silent relabelling",
    )
    probe(
        "Choo", "1903.06713v1", 6, "-0.529745 - -0.503810", "-0.529745 -0.503810", "omitted blank"
    )
    probe(
        "Gol",
        "2606.04558v3",
        15,
        "6 x 6, ED 6 x 6, ViT",
        "6 x 6, ViT 6 x 6, ED",
        "swapped header",
    )
    probe("NI@v3", "2005.14142v3", 11, "-0.503704(5)", "-0.503765(1)", "later value in older NI")
    probe(
        "Chen@v1",
        "2206.14307v1",
        9,
        "diagonalization[37]",
        "diagonalization[39]",
        "later reference number",
    )
    probe("Wang@v1", "2310.05844v1", 17, "0.03495", "0.03494", "silent correction of gap")
    probe("Chen@supp", "chen-sup", 1, "-0.678844", "-0.678868", "duplicate projection")
    probe("MM@quote", "0611572v3", 11, "-18.1372", "-18.1371", "re-rounded total")
    probe(
        "W16@journal",
        "w16-ghent",
        4,
        "075143-4",
        "075143-4 TABLE I.",
        "table invented in journal",
    )
    probe("RSH@v1", "0412662v1", 3, "Complete preprint", "Short preprint", "pointer removed")
    probe("RSH@book", "lnp645", 18, "36 6 0 0 6", "36 6 0 1 6", "wrong period vector in book")
    probe(
        "W26@v3",
        "2604.01555v3",
        32,
        "by exact diagonalization",
        "by Monte Carlo",
        "ED exception lost",
    )
    print("PDF controls OK")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdfs", nargs="?", type=Path)
    parser.add_argument(
        "--gent", type=Path, help="optional separate tests on the matching local gent.pdf"
    )
    args = parser.parse_args()
    table = read()
    offline(table)
    if args.pdfs:
        pdf_faults(table, args.pdfs)
    if args.gent:
        local_faults(table, args.gent)
