"""Cross-check a local PDF collection. No network access. dainuofei, OpenAI Codex (GPT-6), CC BY 4.0."""

import argparse
import csv
import hashlib
import re
import subprocess
from collections import Counter
from pathlib import Path

from audit import G4, G7, F, decode, read, require, show

MANIFEST = Path(__file__).with_name("papers.csv")
CATALOG_SHA256 = "47c5a0eaf5feaab700d863e99b0537325594a998e4d672448208784e57a6fd56"
MINUS = str.maketrans({"−": "-", "–": "-", "×": "x", "‐": "-"})
NUM = r"-?\d+\.\d+(?:\(\d+\))?"


# These four earlier estimates are documented in sources.md, outside energies.csv.
NI_EARLY = dict(
    zip(G4, ["-0.529709(5)", "-0.515604(4)", "-0.503704(5)", "-0.494800(8)"], strict=True)
)
NI_FIRST = ("NI@v1", "NI@v2", "NI@v3")
SIDE = {
    "Chen@supp": {
        (6, 0, "flip"): (1, "-0.67762"),
        (6, 0, "translation"): (1, "-0.678844"),
        (6, 0, "point"): (1, "-0.678868"),
    },
    "MM@quote": {(6, 50, "total"): (11, "-18.1372"), (6, 50, "site"): (12, "-0.503810")},
}
# A later paper: its column headed "QMC" explicitly uses ED for L=4 and 6.
# PDF page, table number, Sandvik reference page, Wang reference page.
W26 = {"W26@v1": (29, 8, 36, 37), "W26@v2": (34, 10, 41, 42), "W26@v3": (32, 10, 39, 39)}
for edition, (page, _, _, _) in W26.items():
    SIDE[edition] = {
        (L, 0, label): (page, raw)
        for L, numbers in [
            (4, ("-0.701780", "-0.703051", "-0.701783")),
            (6, ("-0.678872", "-0.683172", "-0.680886")),
        ]
        for label, raw in zip(("ref", "old", "new"), numbers, strict=True)
    }
# Version controls: page count and (for W16) the acknowledgement page.
NO_TABLE = {"RSH@v1": (3, None), "W16@v1": (6, 5), "W16@v2": (9, 6), "W16@journal": (6, 5)}
WANG_FIRST = ("Wang@v1", "Wang@v2", "Wang@v3")


def extract(path):
    # Retain page breaks and row breaks. Do not use the energy CSV as a search key.
    stream = (
        subprocess.check_output(
            ["pdftotext", "-layout", "-enc", "UTF-8", str(path.resolve()), "-"],
            cwd=Path.cwd(),
            timeout=90,
        )
        .decode("utf-8")
        .translate(MINUS)
    )
    pages = {}
    for i, page in enumerate(stream.split("\f"), 1):
        # Preserve columns in S Table II, including a possible blank *inside* a row.
        layout = "20(B)" in page and "36(A" in page
        pages[i] = "\n".join(
            t.rstrip() if layout else " ".join(t.split()) for t in page.splitlines() if t.strip()
        )
    return pages


def match(pattern, text):
    m = re.search(pattern, text, re.MULTILINE)
    require(m is not None, f"missing PDF pattern {pattern}")
    return m


def header(s):
    gs = [F(x) * 100 for x in re.findall(r"J2 (?:/J1 )?= (\d+\.\d+)", s)]
    require(gs and all(g.denominator == 1 for g in gs), "coupling header")
    return list(map(int, gs))


def scan(key, pages):
    source = key.split("@")[0]
    cells = {}

    def put(L, g, method, raw):
        k = (L, g, method)
        require(k not in cells and re.fullmatch(NUM, raw), f"{key} duplicate/bad {k} {raw}")
        cells[k] = (p, raw)

    def across(L, gs, method, row):
        parts = row.split()
        require(len(parts) == len(gs), f"{key} column count {method} {parts}")
        for g, raw in zip(gs, parts):
            if raw != "-":
                put(L, g, method, raw)

    if key in NO_TABLE:
        # Negative evidence is limited to the text layer and specific anchors.
        n, ack = NO_TABLE[key]
        require(
            [p for p, txt in pages.items() if txt] == list(range(1, n + 1)), key + " pagination"
        )
        full = "\n".join(pages.values())
        if ack is not None:
            match(r"J\. Richter for passing", pages[ack])
            match(r"(?:exact|act) diagonalization data for comparison", pages[ack])
            require(
                not re.search(r"TABLE I[.:]|0\.51565739|0\.523595|0\.49517770", full),
                key + " unexpected W16 table marker",
            )
            if key == "W16@journal":
                match(r"FIG\. 1\. Finite size ground state energies", pages[2])
                match(r"075143-6", pages[6])
        else:
            match(r"Complete preprint version of this article", pages[3])
            require("24.4393974" not in full, "unexpected RSH table value")
    elif source == "S":
        journal = "@" in key
        sizes = pages[6 if journal else 27]
        match(r"^16 107 3664$", sizes)
        match(r"^36 15,804,956 1,170,496,152$", sizes)
        p = 8 if journal else 28
        text = pages[p]
        # HAL OCR has comma/colon decimal marks. The unrelated N=32 field
        # at g=2 is corrupt as well; it is skipped by column, never read.
        if journal:
            text = re.sub(r"(?<=\d)[,:](?=\d)", ".", text)
        h = match(r"^ *J2 +(16) +20\(A\) +20\(B\) +32 +(36\(A[1i] ?\)) +(36\(B[1i] ?\)) *$", text)
        # Twice each header centre in the layout text. Use the x position,
        # never the coupling or energy, to decide which branch is blank.
        centres = {
            tag: sum(h.span(i)) - 2 * h.start() for i, tag in enumerate(("ED", "A1", "B1"), 1)
        }
        spacing = centres["B1"] - centres["A1"]
        for row in re.findall(r"^ *\d\.\d\d +-.*$", text, re.MULTILINE):
            fields = list(re.finditer(r"\S+", row))
            require(len(fields) in (6, 7), row)
            g = int(F(fields[0][0]) * 100)
            names = []
            for word in fields[1:2] + fields[5:]:
                candidates = [
                    k for k, x in centres.items() if 3 * abs(sum(word.span()) - x) < spacing
                ]
                require(len(candidates) == 1, f"ambiguous column: {row}")
                (tag,) = candidates
                names.append(tag)
                put(4 if tag == "ED" else 6, g, tag, word[0])
            require(names in (["ED", "A1"], ["ED", "B1"], ["ED", "A1", "B1"]), row)
        require((6, 45, "A1") not in cells and (6, 45, "B1") not in cells, "S g=.45")
    elif source == "Gr":
        p = 19
        text = pages[p]
        match(r"square triangular", text)
        match(r"J′ =0 J ′ = 21 J", text)
        match(r"L1 \(4,0\)", text)
        match(r"L2 \(0,4\)", text)
        for name, label in [("ED", "Eexact"), ("CSL", "ECSL")]:
            a, b = match(label + r" (-\d+\.\d+) (-\d+\.\d+)", text).groups()
            put(4, 0, name, a)
            put(4, 50, name, b)
    elif source == "RSH":
        book = key == "RSH@book"
        p = 18 if book else 20
        match(r"periodic boundary conditions", pages[p - 5])
        match(r"recalculated and extended Schulz", pages[p - 1])
        match(
            r"Table " + (r"2\.1" if book else "1") + r"\. Ground-state energy E0 \(singlet\)",
            pages[p],
        )
        match(r"are in agreement with those of \[55\]", pages[p])
        if book:
            match(r"^102 J\. Richter", pages[p])
            match(r"55\. H\.J\. Schulz, T\.A\.L\. Ziman", pages[65])
            match(r"J\. Phys\. I France 6, 675 \(1996\)", pages[65])
        match("N l11 l12 l21 l22 E0", pages[p])
        put(6, 0, "ED", match(r"^36 6 0 0 6 (-\S+)", pages[p])[1])
    elif source == "S97":
        p = 15
        text = pages[p]
        match(r"L=4 L=6", text)
        for tag, method in [("Eexact", "ED"), ("E1", "SSE1"), ("E2", "SSE2")]:
            a, b = match("^" + tag + r" (\S+) (\S+)$", text).groups()
            put(4, 0, method, a)
            put(6, 0, method, b)
        match(r"^L -E S", text)
        for L in (4, 6):
            put(L, 0, "minusE", match(f"^{L} " + r"(\d+\.\d+\(\d+\)) ", text)[1])
    elif source == "S26":
        p = 6
        match("L e0", pages[p])
        put(6, 0, "SSE", match(r"^6 (-\S+) ", pages[p])[1])
        put(6, 0, "Lanczos", match(r"e0 = (-?\d\.\d+) from Lanczos", pages[p])[1])
    elif source == "Mis":
        p = 15
        text = pages[p].split("Table 5:")[0]
        match(r"Table 4:.*Heisenberg model with J = 1", text)
        for L in (4, 6):
            block = text.split(f"(Ns = {L} x {L}) E/Ns")[1].split("(Ns =")[0]
            put(L, 0, "ED", match(r"^ED (-\S+)", block)[1])
            for d, Lanczos, num in re.findall(
                r"^mVMC\(([246]) x \1\)(\+Lanczos)? (-\S+)", block, re.MULTILINE
            ):
                put(L, 0, "mVMC" + d + ("+L" if Lanczos else ""), num)
    elif source == "Wei":
        p = 4
        put(4, 50, "ED", match(r"periodic lattice at J2 /J1 = 0\.5,.*E0 = (-\S+)", pages[p])[1])
        match("126,056,625", pages[13])
        p = 14
        text = pages[p]
        match(r"Table 3: .*6 x 6", text)
        match(r"J2 /J1 E0 \(exact\) E0 /N EDMRG", text)
        a, b = match(r"0\.55, (-\S+) and (-\S+), are the N = 36 values of Schulz", text).groups()
        put(6, 50, "S-check", a)
        put(6, 55, "S-check", b)
        ratios = {}
        for row in re.findall(r"^0\.\d+ -.*$", text, re.MULTILINE):
            ratio, u, v, w, gap = row.split()
            g = int(F(ratio) * 100)
            ratios[g] = gap
            for name, num in zip(("ED", "ED-site", "chi4096"), (u, v, w)):
                put(6, g, name, num)
        require(
            [ratios[g] for g in G7] == ["5.4", "7.5", "10.6", "14.8", "9.2", "0.16", "0.69"],
            "Wei gaps",
        )
    elif source == "Gol":
        p = {"Gol": 15, "Gol@v1": 7, "Gol@v2": 13}[key]
        match(r"J2 6 x 6, ED 6 x 6, ViT", pages[p])
        for raw, u, v in re.findall(r"^(\d\.\d\d) (-\S+) (-\S+) ", pages[p], re.MULTILINE):
            g = int(F(raw) * 100)
            put(6, g, "ED", u)
            put(6, g, "ViT", v)
    elif source == "Mor":
        p = 15
        text = pages[p].replace("\n", " ")
        m = match(
            r"6 x 6 lattice, the ground-state energy per site with J2 = (\d\.\d) "
            r"[^.]*?mVMC method is E/Ns = (-\S+), while .*?diagonalization is (-\d\.\d+)\.",
            text,
        )
        g = int(F(m[1]) * 100)
        put(6, g, "mVMC", m[2])
        put(6, g, "ED", m[3])
    elif source == "Fan":
        p = 3
        text = pages[p]
        match(r"6 x 6 lattice", text)
        match(r"J2 /J1 = 0\.5", text)
        match(r"setting D = 1", text)
        for name, pattern in (
            ("ED", r"state energy (-\S+) and the"),
            ("D1", r"CNN-MPS, we obtain an energy of (-\S+)"),
            ("D20", r"D = 20, the energy reaches (-\S+),"),
        ):
            put(6, 50, name, match(pattern, text)[1])
    elif source == "NI":
        p = 11 if key in NI_FIRST else 13
        text = pages[p]
        if key == "NI@journal":
            # The journal's PDF maps = ( ) to ¼ ð Þ in this table's text layer.
            text = text.replace("J 2 ¼", "J2 =").replace("ð", "(").replace("Þ", ")")
        match(r"TABLE I\. Raw data of RBM.*PP ground-state energy", text)
        cols = header(match(r"^.*J2 = 0\.40 .*J2 = 0\.55.*$", text)[0])
        nums = match(r"6 ?x ?6 (-\S+ -\S+ -\S+ -\S+)", text)[1]
        require(tuple(cols) == G4, "NI columns")
        across(6, cols, "RBM+PP", nums)
    elif source == "Hu":
        p = 3
        put(6, 50, "p2-text", match(r"p = 2 state gives E/J1 = (-\S+),", pages[p])[1])
        put(6, 50, "ED", match(r"Eex /J1 = (-\S+);", pages[p])[1])
        for p, n, label, m in [
            (6, "I", "p=0", "p0"),
            (6, "II", "p=1", "p1"),
            (6, "III", "p=2", "p2"),
            (7, "IV", "extrapolation", "var0"),
        ]:
            h, row = match(
                f"TABLE {n}: {label}" + r"\n(J2 .*)\nL = 6 S = 0 (.+)", pages[p]
            ).groups()
            across(6, header(h), m, row)
    elif source == "Gong":
        p = 11
        match("TABLE I: DMRG and VMC ground-state energies on L x L tori", pages[p])
        for h, row in re.findall(r"^(J2 = .+)\nL=6 (.+)", pages[p], re.MULTILINE):
            match(
                r"DMRG \(4096\) DMRG \(6144\) DMRG \(8192\) DMRG \(∞\) "
                r"VMC \(p = 0\) VMC \(p = 1\) VMC \(p = 2\) VMC \(p = ∞\)",
                h,
            )
            names = ["M4096", "M6144", "M8192", "Minf", "p0", "p1", "p2", "var0"]
            (g,) = header(h)
            for tag, raw in zip(names, row.split(), strict=True):
                put(6, g, tag, raw)
    elif source == "Choo":
        p = 6
        block = pages[p].split("10 x 10 J2")[0]
        cols = header(match(r"^6x6 J2 .*", block)[0])
        for tag, m in (("Exact", "ED"), ("VMC", "VMC"), ("DMRG", "DMRG"), ("CNN", "CNN")):
            across(6, cols, m, match("^" + tag + r" (.*)", block)[1])
    elif key == "Chen@supp":
        p = 1
        match(r"Supplementary Material", pages[p])
        match(r"Table 1: .*per site .*J2 = 0\) on a 6 x 6", pages[p])
        match(r"^Lattice Size 6x6 8x8 10 x 10$", pages[p])
        for label, tag in (
            ("Spin flip symmetry(SFS)", "flip"),
            ("SFS + Translational symmetry(TS)", "translation"),
            ("SFS + TS + Lattice point symmetry", "point"),
        ):
            first = match(re.escape(label) + r" (-\S+) -\S+ -\S+$", pages[p])[1]
            put(6, 0, tag, first)
    elif key == "MM@quote":
        match(r"J1 = 1 and J2 = 0\.5 throughout", pages[8])
        match(r"32 and 36 Results", pages[10])
        match(r"\[13\] H\. J\. Schulz, T\. A\. L\. Ziman and D\. Poilblanc", pages[14])
        p = 11
        match(r"Results on the 36-site lattice", pages[p])
        put(6, 50, "total", match(r"state energy E = (-\S+) \[13\]", pages[p])[1])
        p = 12
        put(
            6,
            50,
            "site",
            match(r"lattices \[13\], E/Ns = (-[\d.]+), .* for Ns = 36,", pages[p])[1],
        )
    elif key in W26:
        p, table, s97_page, wang_page = W26[key]
        first = key == "W26@v1"
        match("periodic boundary conditions", pages[6 if first else 7])
        match(r"\(4\.3\) H=", pages[7])
        match(r"^Table " + str(table) + "$", pages[p])
        match(r"^SDP Old SDP New\nL QMC\nvalue gap value gap$", pages[p])
        match(
            r"are obtained by exact diagonalization when L = 4, 6"
            if first
            else r"for L = 4, 6, the reference values are obtained by exact diagonalization",
            pages[p],
        )
        match(
            re.escape("[24]" if first else "[25]") + r" A\. W\. Sandvik, Finite-size",
            pages[s97_page],
        )
        match(re.escape("[31]" if first else "[32]") + r" J\. Wang, J\. Surace", pages[wang_page])
        for L, old_gap, new_gap in ((4, "0.18%", "0.00%"), (6, "0.63%", "0.30%")):
            row = match("^" + str(L) + r" (-\S+) (-\S+) (\S+%) (-\S+) (\S+%)$", pages[p])
            require((row[3], row[5]) == (old_gap, new_gap), "W26 gap column")
            for label, num in (("ref", 1), ("old", 2), ("new", 4)):
                put(L, 0, label, row[num])
    elif source == "Chen":
        p = 7
        ref = "37" if key == "Chen@v1" else "39"
        match(r"exact diagonalization\[" + ref + r"\]", pages[9])
        match(r"\[" + ref + r"\] HJ Schulz", pages[11 if key == "Chen@v1" else 13])
        match(r"Table 3:.*", pages[p])
        qmc, rbm = match(r"^6x6 (-\S+) \S+ (-\S+)", pages[p]).groups()
        put(6, 0, "QMC", qmc)
        put(6, 0, "RBM-3", rbm)
        for p in (6, 9):
            text = (
                pages[p].replace("-0. 599044", "-0.599044").replace("-0.49023(1))", "-0.49023(1)")
            )
            blocks = re.split(r"^6x6 J2 ", text.split("10 x 10 J2 ")[0], flags=re.MULTILINE)[1:]
            require(len(blocks) == (1 if p == 6 else 2), f"Chen 6x6 blocks p.{p}")
            for block in blocks:
                cols = header("J2 " + block.splitlines()[0])
                for title, step, row in re.findall(
                    r"^Energy\(([^)]+)\)(?: p = ([12]))? (.*)", block, re.MULTILINE
                ):
                    tag = "p" + step if step else ("ED" if title == "Exact" else title)
                    across(6, cols, tag, row)
    elif source == "Lin":
        p = 4
        text = pages[p]
        match(r"D E0 Eg δ E0 Eg δ", text)
        cols = header(match(r"^J2 = 0\.5 J2 = 0\.55$", text)[0])
        a, b = text.split("TABLE II:")
        for d, raw in re.findall(r"^([2-7]) (.+)", a, re.MULTILINE):
            vals = raw.split()
            require(len(vals) == 6, f"Lin T.I {d}")
            across(6, cols, "PEPS" + d, vals[0] + " " + vals[3])
            across(6, cols, "GFMC" + d, vals[1] + " " + vals[4])
        for label, m in [
            ("ED", "ED"),
            ("VMC", "VMC"),
            ("DMRG", "DMRG"),
            ("CNN", "CNN"),
            ("improved RBM", "iRBM"),
        ] + [(f"this work (D={d})", f"D{d}") for d in range(4, 8)]:
            row = match("^" + re.escape(label) + r" (\S+ \S+)", b)[1]
            across(6, cols, m, row)
        p = 11
        text = pages[p]
        a, b = match(r"olated values (-\S+) \(J2 = 0\.5\) and (-\S+)", text).groups()
        across(6, cols, "fitD", a + " " + b)
        a, b = match(r"the exact values (-\S+) and (-\S+) in Ref. \[38\]", text).groups()
        across(6, cols, "ED-text", a + " " + b)
    elif source == "Bec":
        p = 21
        text = pages[p]
        match("Table 1.1. Energies per site for a 6 x 6 lattice", text)
        match(r"J2 /J1 ESR-RV B ELR-RV B EpBCS E0", text)
        for row in re.findall(r"^0\.\d\d -.*$", text, re.MULTILINE):
            parts = row.split()
            g = int(F(parts[0]) * 100)
            require(len(parts) == (5 if g <= 40 else 4), row)
            put(6, g, "pBCS", parts[-2])
            put(6, g, "ED", parts[-1])
    elif source == "W16":
        p = 8 if "@" in key else 7
        text = pages[p]
        match(r"L=4 L=4 \(ED\) L=6 L=6 \(ED\) L=8", text)
        for row in re.findall(r"^J2 = 0\.\d\d -.*$", text, re.MULTILINE):
            (g,) = header(row)
            v = row.split()
            for L, a, b in [(4, v[3], v[4]), (6, v[5], v[6])]:
                put(L, g, "TPS", a)
                put(L, g, "ED", b)
    elif source == "EPS":
        p = 3
        match("L This work SSEa Exactb", pages[p])
        for L in (4, 6):
            vals = match(r"(?:^| )" + str(L) + r" (-\S+) (-\S+) (-\S+)$", pages[p]).groups()
            for m, v in zip(("EPS-II", "SSE", "ED-II"), vals):
                put(L, 0, m, v)
        p = 4
        text = pages[p]
        match(r"\(with PBC\) comprising 36 sites", text)
        match("J2 /J1 This work Exacta J2 /J1 This work PEPSa", text)
        for g, v, ed in re.findall(r"^(\d\.\d) (-\S+) (-\S+) \1 ", text, re.MULTILINE):
            put(6, int(F(g) * 100), "EPS", v)
            put(6, int(F(g) * 100), "ED", ed)
    elif source == "L22":
        p = 5
        gs = header(match(r"^6x6 J2 .+", pages[p])[0])
        across(6, gs, "ED", match(r"^Exact (-.+)", pages[p])[1])
        p = 6
        # Right column A2 starts higher on the page than left column A1.
        for L, block in zip((6, 4), pages[p].split("Table A")[1:], strict=True):
            match(f"model on the {L} x {L}", block)
            gs = header(match(r"J2 = 0\.0 J2 = 0\.55", block)[0])
            for label, tag in (
                ("RBM (optimized)", "RBM"),
                ("GFMC+RBM (optimized)", "GFMC"),
                ("Exact", "ED-App"),
            ):
                vals = match(r"(?:^| )" + re.escape(label) + r" (-\S+ -\S+)", block)[1]
                across(L, gs, tag, vals)
    elif source == "Wang":
        p = 17 if key in WANG_FIRST else (21 if "@" in key else 20)
        text = pages[p]
        for table in ("X", "XII") if key in WANG_FIRST else ("IX", "XI"):
            match("TABLE " + table + r"[.:]", text)
        match(r"J2 ESDP ENN Eexact", text)
        match(r"L ESDP EMC", text)
        # Journal typesets groups of three decimal digits separated by spaces.
        text = re.sub(r"(?<=\d) (?=\d{1,3}(?: |$)(?!\.))", "", text, flags=re.MULTILINE)
        for L, rel in [(4, "0.0018141"), (6, "0.0063317")]:
            a, b = match("^" + str(L) + r" (-\S+) (-\S+) " + re.escape(rel), text).groups()
            put(L, 0, "SDP", a)
            put(L, 0, "EMC", b)
        for g, rel in zip(
            [20, 40, 45, 50, 55, 60, 80, 100],
            ["00905", "01489", "01998", "02213", "02993", "04087", "03495", "02914"],
        ):
            row = match(
                r"(?:^| )" + re.escape(str(g / 100)) + r" (-\S+ -\S+(?: -\S+)?) 0\." + rel + r"$",
                text,
            )[1]
            names = ["SDP", "CNN"] + ([] if g == 45 else ["ED"])
            for tag, num in zip(names, row.split(), strict=True):
                put(6, g, tag, num)
    else:
        raise ValueError(f"unknown source {source}")
    return cells


def compare(record, root, groups, strict=False):
    key = record["key"]
    path = root / record["filename"]
    if key == "Th":
        # Never pass the thesis through the permissive alternate-edition path.
        import local_th

        return local_th.check(path, groups)
    require(path.is_file(), f"missing {path}")
    if hashlib.sha256(path.read_bytes()).hexdigest() != record["sha256"]:
        require(not strict, f"{key}: digest differs")
        print(f"{key}: WARNING digest differs, check edition and pagination")
    pages = extract(path)
    if "arxiv.org" in record["url"]:
        match(re.escape(record["url"].split("/pdf/")[1]), pages[1])
    else:
        match(
            {
                "RSH@book": r"Lect\. Notes Phys\. 645, 85-153 \(2004\)",
                "S@journal": "jpa-00247209v1",
                "W16@journal": "PHYSICAL REVIEW B 94, 075143",
                "Wang": "PHYSICAL REVIEW X 14, 031006",
                "NI@journal": "PHYSICAL REVIEW X 11, 031034",
                "L22": "10.1088/1674-1056/ac615f",
                "Chen": "NeurIPS 2022",
                "Chen@supp": "NeurIPS 2022",
            }[key],
            pages[1],
        )
    got = scan(key, pages)
    verify_cells(key, got, groups)
    require(len(got) == int(record["spots"]), key + " manifest count")
    info = " (earlier values, outside main CSV)" if key in NI_FIRST else ""
    if key in NO_TABLE:
        info = " (version control, target table markers absent)"
    if key in SIDE:
        info = " (supplementary comparison, outside main CSV)"
    print(f"{key}: {len(got)} matched{info}")
    if key == "Chen@supp":
        ref = groups[6, 0]["RSH/ED"].value
        values = [F(got[6, 0, name][1]) for name in ("flip", "translation", "point")]
        require(
            values[0] > values[1] > values[2] > ref
            and values[2] == groups[6, 0]["Chen/RBM"].value,
            "Chen projections",
        )
        print("  minus RSH per site, 1e-6", [show((v - ref) * 10**6) for v in values])
    elif key == "MM@quote":
        g = groups[6, 50]
        total = F(got[6, 50, "total"][1])
        site = F(got[6, 50, "site"][1])
        wei = 36 * g["Wei/ED"].value
        # Both inputs are far from exact midpoint ties.
        require(
            site == g["S/A1"].value
            and round(36 * site, 4) == total
            and round(wei, 4) == F("-18.1371"),
            "MM rounding order",
        )
        diff = abs(total - wei)
        half_sum = (F("0.0001") + 36 * g["Wei/ED"].step) / 2
        require(half_sum < diff < F("0.0001"), "MM interval test")
        print(
            "  36*S, Wei, absolute total difference, half-step sum",
            *(show(v) for v in (36 * site, wei, diff, half_sum)),
        )
    elif key in W26:
        for L in (4, 6):
            g = groups[L, 0]
            ref, old, new = (F(got[L, 0, tag][1]) for tag in ("ref", "old", "new"))
            require(
                ref == g["S97/ED"].value
                and ref != g["Wang/EMC"].value
                and round(g["Wang/SDP"].value, 6) == old < new < ref,
                "W26 column interpretation",
            )
            print(
                "  L",
                L,
                "new minus old, reference minus new, 1e-6",
                show((new - old) * 10**6),
                show((ref - new) * 10**6),
            )
    elif key in NI_FIRST:
        diffs = [
            (groups[6, g]["NI/RBM+PP"].value - decode(got[6, g, "RBM+PP"][1], 6, "e")[0]) * 10**6
            for g in G4
        ]
        require(diffs == [-17, -29, -61, -275], "NI edition differences")
        print("  NI v6 minus earlier, 1e-6", [show(d) for d in diffs])
    return len(got)


def verify_cells(key, got, groups):
    if key in NO_TABLE:
        require(not got, key + " version control")
        return
    if key in SIDE:
        require(got == SIDE[key], f"{key} supplementary comparison")
        return
    expected = {}
    for (L, g), group in groups.items():
        for c in group.values():
            row = c.row
            if row["source"] != key.split("@")[0]:
                continue
            if key == "Chen@v1" and row["method"] == "RBM+PP":
                continue  # this comparison row first appears in the conference PDF
            p = {"RSH@book": 18, "S@journal": 8, "Gol@v1": 7, "Gol@v2": 13, "W16@v3": 8}.get(
                key, int(row["pdf_page"])
            )
            raw = row["raw"]
            if key.startswith("Wang@"):
                p = 17 if key in WANG_FIRST else 21
            if key in NI_FIRST:
                p, raw = 11, NI_EARLY[g]
                require(raw != row["raw"], "NI change missing")
            expected[L, g, row["method"]] = (p, raw)
    delta = {
        k: (got.get(k), expected.get(k))
        for k in got.keys() | expected.keys()
        if got.get(k) != expected.get(k)
    }
    require(not delta, f"{key} mismatches (PDF, CSV): {delta}")


def manifest(groups):
    """Check source coverage and the two denominators without opening any PDF."""
    text = MANIFEST.read_text(encoding="utf-8")
    require(
        hashlib.sha256(text.encode("utf-8")).hexdigest() == CATALOG_SHA256,
        "papers.csv fingerprint, including authors and rights notices",
    )
    rows = list(csv.DictReader(text.splitlines()))
    papers = {r["key"]: r for r in rows}
    require(
        len(papers) == len(rows) == len({r["filename"] for r in rows}) == 52,
        "PDF count/duplicate",
    )
    by_source = Counter(c.row["source"] for g in groups.values() for c in g.values())
    require(by_source.pop("VB") == 102, "archive size")
    main = {r["key"]: int(r["spots"]) for r in rows if r["role"] == "primary"}
    require(main == by_source, "main PDF coverage")
    for r in rows:
        key = r["key"]
        require(
            Path(r["filename"]).name == r["filename"]
            and r["filename"].endswith(".pdf")
            and re.fullmatch("[a-f0-9]{64}", r["sha256"])
            and r["url"].startswith("https://")
            and r["rights_notice"]
            and r["notice_source"].startswith("https://")
            and r["authors"]
            and r["title"],
            "PDF metadata: " + key,
        )
        expected = (
            "local_only"
            if key == "Th"
            else "control"
            if key in NO_TABLE
            else "side"
            if key in SIDE
            else "alternate"
            if "@" in key
            else "primary"
        )
        require(r["role"] == expected, "PDF role: " + key)
        if expected == "alternate":
            require(
                int(r["spots"]) == main[key.split("@")[0]] - (2 if key == "Chen@v1" else 0),
                "alternate coverage: " + key,
            )
    for role, n, spots in [
        ("primary", 21, 400),
        ("alternate", 21, 390),
        ("side", 5, 23),
        ("control", 4, 0),
        ("local_only", 1, 41),
    ]:
        subset = [int(r["spots"]) for r in rows if r["role"] == role]
        require((len(subset), sum(subset)) == (n, spots), "PDF sample: " + role)
    licenses = Counter(
        r["rights_notice"] for r in rows if r["url"].startswith("https://arxiv.org/pdf/")
    )
    require(
        licenses
        == {
            "https://arxiv.org/licenses/assumed-1991-2003/": 5,
            "https://arxiv.org/licenses/nonexclusive-distrib/1.0/": 34,
            "https://creativecommons.org/licenses/by/4.0/": 4,
        },
        "version-specific arXiv notices",
    )
    return papers


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument(
        "keys", nargs="*", help="selected keys in papers.csv (default all except Th)"
    )
    parser.add_argument(
        "--strict-hash", action="store_true", help="require identical bytes (always for Th)"
    )
    parser.add_argument(
        "--include-th", action="store_true", help="read all 52, including local gent.pdf"
    )
    args = parser.parse_args()
    groups = read()
    papers = manifest(groups)
    if args.keys and args.include_th:
        parser.error("use explicit keys or --include-th for all 52")
    keys = args.keys or [k for k in papers if k != "Th" or args.include_th]
    if len(set(keys)) != len(keys) or not set(keys) <= papers.keys():
        parser.error("unknown or repeated PDF key")
    total = 0
    failed = []
    for key in keys:
        try:
            total += compare(papers[key], args.directory, groups, args.strict_hash)
        except (OSError, ValueError, KeyError, IndexError, subprocess.SubprocessError) as exc:
            print(f"{key}: FAILED {exc}")
            failed.append(key)
    if failed:
        raise SystemExit(f"Failed: {failed}")
    if not args.keys:
        require(total == (854 if args.include_th else 813), "total PDF positions")
    print(
        f"OK: {len(keys)} PDFs, {total} positions "
        "(counts alternate editions and side comparisons where selected)"
    )
