"""Check original VarBench archives. Read members in memory only. dainuofei, OpenAI Codex (GPT-6), CC BY 4.0."""

import argparse
import ast
import hashlib
import re
import shlex
from pathlib import Path
from zipfile import ZipFile

from audit import F, read, require, show

# Zenodo 13377360 (data v1.1.0), 13377380 (methods v1.0.0).
DATA = "37bde12b8dfc4e3d2a3ab1b176770eb6a86a49eabe3f932d4bc0ff68e55e0ccc"
PREVIOUS = "caf6189f72c506dd2411a695797367cc8c8006ce9c24ee94c83a792ab2aea54d"  # 8263408
METHODS = "431fef14a498fa91ce61a9fd889b08cd8f10017c977c5d244fb3866db517bdf6"


def digest(path, expected):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    require(h.hexdigest() == expected, f"different archive: {path}")


def text(z, name):
    member = z.getinfo(z.namelist()[0] + name)
    require(member.file_size < 200000, "unexpected file size")
    return z.read(member).decode("utf-8")


def method_name(name):
    if name.startswith("VQE"):
        return "VQE14" if "2^14" in name else "VQE"
    for prefix, tag in (
        ("Exact diagonalization", "ED"),
        ("Jastrow baseline", "Jastrow"),
        ("ClebschTree", "Tree"),
        ("DMRG (bond dimension", "DMRG"),
        ("RBM (alpha", "RBM"),
        ("RBM+PP with", "projRBM+PP"),
        ("RBM with", "projRBM"),
        ("VMC with projected BCS", "pBCS"),
    ):
        if name.startswith(prefix):
            return tag
    raise ValueError(name)


def data_check(path, groups, previous=False):
    digest(path, PREVIOUS if previous else DATA)
    seen = {}
    scripts = []
    with ZipFile(path) as z:
        require(
            "Apache License" in text(z, "LICENSE") and "Version 2.0" in text(z, "LICENSE"),
            "license",
        )
        require("whole system" in text(z, "README.md"), "total energy")
        require("periodic in all directions" in text(z, "lattice.md"), "PBC")
        for folder in ("Heisenberg", "J1J2"):
            require("Pauli" in text(z, folder + "/README.md"), folder)
        for full in z.namelist():
            rel = full.split("/", 1)[-1]
            m = re.fullmatch(r"(Heisenberg|J1J2)/square_(16|36)_P(?:_([\d.]+))?\.md", rel)
            if not m:
                continue
            model, size, ratio = m.groups()
            L = {"16": 4, "36": 6}[size]
            g = F(ratio or "0") * 100
            require(g.denominator == 1 and (model == "Heisenberg") == (g == 0), rel)
            g = int(g)
            lines = text(z, rel).splitlines()
            require("Energy Variance" in lines[0] and "Sigma" in lines[0], "headers")
            require(("Data Repository" if previous else "Reference") in lines[0], rel)
            for i, line in enumerate(lines[2:], 3):
                e, sig, var, dof, einf, name, link = map(str.strip, line.strip("|").split("|"))
                require((dof, einf) == (size, "0"), rel)
                method = method_name(name)
                loc = f"{rel}#L{i}"
                seen[loc] = (L, g, method, e, sig, var)
                if method == "ED":
                    if previous:
                        require(not link, "older ED references empty")
                        scripts.append((L, g, None))
                    else:
                        require("/scripts/" in link, loc)
                        if L == 6 and g in (70, 80, 90, 100):
                            require("/methods/blob/main/" in link, loc)
                        scripts.append((L, g, link.split("/scripts/")[1].rstrip(")")))
                if (L, g, method) == (6, 50, "projRBM+PP"):
                    require(
                        "Method Ref" in name if previous else "PhysRevX.11.031034" in link, loc
                    )
                if L == 6 and g in (70, 80, 90, 100) and method == "DMRG":
                    require(
                        "2048" in name and (previous or "/" + rel[:-3] + "/dmrg.sh" in link), loc
                    )
    expected = {
        c.row["locator"]: (
            L,
            g,
            c.row["method"],
            c.row["raw"],
            c.row["sigma_raw"],
            c.row["var_raw"],
        )
        for (L, g), group in groups.items()
        for c in group.values()
        if c.row["source"] == "VB"
    }
    require(
        len(seen) == 102 and len(scripts) == 29 and seen == expected,
        f"data mismatch at {[k for k in seen.keys() | expected.keys() if seen.get(k) != expected.get(k)]}",
    )
    if previous:
        print("Data v1.0.0: 29 ED rows with empty repository fields")
    record = "8263408" if previous else "13377360"
    print(
        f"Zenodo {record}: {len(scripts)} tables, {len(seen)} energies, sigma and variance matched"
    )
    return scripts


def methods_check(path, scripts):
    digest(path, METHODS)
    with ZipFile(path) as z:
        require(
            "Apache License" in text(z, "LICENSE") and "Version 2.0" in text(z, "LICENSE"),
            "license",
        )
        for L, g, script in scripts:
            raw = text(z, "scripts/" + script)
            if (L, g) == (4, 0):
                require(
                    script.endswith("/vqe.sh") and "--lattice=square4x4" in raw, "4x4 g=0 ED link"
                )
                continue
            parts = shlex.split(raw.splitlines()[3])
            require(parts[:2] == ["python3", "ed_ls.py" if L == 6 else "ed.py"], script)
            require(parts[-1] == "--zero_mag" and "--sign" not in parts, script)
            params = dict(zip(parts[2:-1:2], parts[3:-1:2], strict=True))
            require(
                params["--ham_dim"] == "2"
                and int(params["--L"]) == L
                and params["--boundary"] == "peri"
                and "--L2" not in params
                and params["--ham"] == ("j1j2" if g else "heis")
                and F(params.get("--J2", "0")) * 100 == g,
                script,
            )
        directory = "programs/vmc_netket/"
        nk = text(z, directory + "nk2ls.py")
        # Parse source as data. No imports or evaluation of archived code.
        (fn,) = [
            n
            for n in ast.parse(nk).body
            if isinstance(n, ast.FunctionDef) and n.name == "get_symmetries"
        ]
        sectors = {}
        for n in ast.walk(fn):
            if (
                isinstance(n, ast.Call)
                and isinstance(n.func, ast.Attribute)
                and n.func.attr == "Symmetry"
            ):
                require(isinstance(n.args[1], ast.Constant), "nonliteral sector")
                sectors[n.lineno] = n.args[1].value
        require(
            all(sectors[k] == 0 for k in (246, 247, 250, 251, 254))
            and "k(j, i)" in nk.splitlines()[253],
            "translation and reflection sectors",
        )
        require("spin_inversion = 1" in nk.splitlines()[117], "spin flip")
        require(
            "get_symmetries" in text(z, directory + "ed_ls.py").splitlines()[25], "ED selector"
        )
        require(
            "lattice-symmetries=2.0.4" in text(z, directory + "conda_env.yaml"), "environment"
        )
        require('eigsh(H, k=1, which="SA"' in text(z, directory + "ed_ls.py"), "selector")
        for g in ("0.7", "0.8", "0.9", "1"):
            script = f"scripts/J1J2/square_36_P_{g}/dmrg.sh"
            cmd = shlex.split(text(z, script).splitlines()[3])
            require(
                cmd[:3] == ["julia", "--project", "heisenberg_2d.jl"]
                and "--peri" in cmd
                and "--zero_mag" in cmd,
                script,
            )
            for key, arg in (("--J2", g), ("--J22", g), ("--L", "6"), ("--max_B", "2048")):
                require(cmd[cmd.index(key) + 1] == arg, script)
        require(
            "J *= 4" in text(z, "programs/dmrg_itensors/heisenberg_2d.jl"), "Pauli conversion"
        )
        print("Zenodo 13377380: 28 ED wrappers, 1 VQE link at L=4 g=0, 4 DMRG wrappers.")
        print(
            "2D square J1-J2 generators (sector):",
            [sectors[k] for k in (246, 247, 250, 251, 254)],
        )


def sector_history(path, groups):
    """Read a commit diff as text. Never apply it. Check the two ED substitutions."""
    commit = "0148e1bc96ed9433a5e5a2c882d62feec242154f"
    header, *changes = path.read_text(encoding="utf-8").split("diff --git ")
    require(
        header.startswith("From " + commit + " ") and "another symmetry sector" in header,
        "2022 commit and subject",
    )
    require(len(changes) == 2, "number of changed files")
    for block, (ratio, old) in zip(
        changes, (("0.7", "-76.312934937432"), ("1", "-101.879258854367")), strict=True
    ):
        name = f"J1J2/square_6_PP_36_{ratio}.md"
        require(block.splitlines()[0] == f"a/{name} b/{name}", name)
        g = int(F(ratio) * 100)
        group = groups[6, g]
        rows = [line for line in block.splitlines() if line.startswith(("-|", "+|"))]
        require(len(rows) == 2, name)
        for line, sign, raw, near in zip(
            rows, "-+", (old, group["VB/ED"].row["raw"]), ("A1", "B1"), strict=True
        ):
            cells = [v.strip() for v in line[1:].strip("|").split("|")]
            require(
                line[0] == sign and cells == [raw, "", "", "36", "Exact diagonalization", ""],
                "historical ED row " + name,
            )
            e = F(raw) / 144
            diffs = {s: (e - group["S/" + s].value) * 10**6 for s in ("A1", "B1")}
            require([s for s in diffs if abs(diffs[s]) < F(1, 2)] == [near], "branch proximity")
            print(
                f"2022-10-17 g={ratio} {sign} {raw}/144 = {show(e)}; minus S in 1e-6",
                {s: show(d) for s, d in diffs.items()},
            )


def compare(groups):
    for (L, g), group in sorted(groups.items()):
        if "VB/ED" not in group:
            continue
        vb = group["VB/ED"]
        if L == 6:
            diffs = {
                k: show(10**6 * (vb.value - cell.value))
                for k, cell in group.items()
                if k in ("S/A1", "S/B1", "Gol/ED", "Wei/ED")
            }
            print("L=6 g*100 =", g, "VB minus others in 1e-6", diffs)
            if g >= 70:
                require(
                    abs(vb.value - group["S/B1"].value) < F("0.0000005")
                    and abs(vb.value - group["S/A1"].value) > F("0.000049"),
                    "sector check",
                )
        for name in ("Wei/ED", "W16/ED", "RSH/ED", "S/ED"):
            if name in group:
                require(vb.difference(group[name])[1] != "GT", f"{L},{g} {name}")
    for L, g, a, b in ((4, 50, "VB/DMRG", "VB/ED"), (6, 50, "VB/projRBM+PP", "NI/RBM+PP")):
        print(f"L={L} g=0.50 {a} minus {b}", show(groups[L, g][a].value - groups[L, g][b].value))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("methods", type=Path, nargs="?")
    parser.add_argument("--previous", type=Path, help="Zenodo 8263408 data ZIP")
    parser.add_argument("--sector-patch", type=Path, help="GitHub 0148e1bc.patch (read only)")
    a = parser.parse_args()
    table = read()
    refs = data_check(a.data, table)
    if a.methods:
        methods_check(a.methods, refs)
    if a.previous:
        data_check(a.previous, table, previous=True)
    if a.sector_patch:
        sector_history(a.sector_patch, table)
    compare(table)
    print("OK")
