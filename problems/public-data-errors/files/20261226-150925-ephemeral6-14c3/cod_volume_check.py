"""COD: cell volume left at the pre-correction value after manual cell edits.

Downloads the current CIF of each listed COD entry from
https://www.crystallography.net/cod/<id>.cif (COD data are public domain / CC0),
recomputes the cell volume from the current a, b, c, alpha, beta, gamma, and
compares it with _cell_volume and _cod_original_cell_volume. It also tries
simple "old value" hypotheses (one or more angles back to 90 deg, or an old
value of a cell edge quoted in the COD revision comments).

Usage:  python cod_volume_check.py [out.csv]
Only the standard library is needed. CIFs are cached in ./cif_cache/.
"""
import csv, math, os, re, sys, time, urllib.request

IDS = """2000246 2000652 2000783 2100727 2100730 2100731 2100732 2100733 2100734
2100735 2100947 2100948 2100949 2101014 6000108 6000206 7126703 9007847""".split()
CACHE = "cif_cache"

def fetch(i):
    os.makedirs(CACHE, exist_ok=True)
    p = os.path.join(CACHE, f"{i}.cif")
    if not (os.path.exists(p) and os.path.getsize(p) > 0):
        for k in range(4):
            try:
                req = urllib.request.Request(f"https://www.crystallography.net/cod/{i}.cif",
                                             headers={"User-Agent": "cod-volume-check/1.0"})
                data = urllib.request.urlopen(req, timeout=60).read()
                open(p, "wb").write(data); break
            except Exception as e:
                print("retry", i, e, file=sys.stderr); time.sleep(3 * (k + 1))
    return open(p, encoding="utf8", errors="replace").read()

def num(text, tag):
    m = re.search(r"^\s*" + re.escape(tag) + r"\s+'?(-?[0-9]*\.?[0-9]+)", text, re.M)
    return float(m.group(1)) if m else None

def vol(a, b, c, al, be, ga):
    ca, cb, cg = (math.cos(math.radians(x)) for x in (al, be, ga))
    return a * b * c * math.sqrt(max(0.0, 1 - ca*ca - cb*cb - cg*cg + 2*ca*cb*cg))

def main(out):
    rows = []
    for i in IDS:
        t = fetch(i)
        p = [num(t, "_cell_" + k) for k in ("length_a", "length_b", "length_c",
                                             "angle_alpha", "angle_beta", "angle_gamma")]
        v_cur, v_orig = num(t, "_cell_volume"), num(t, "_cod_original_cell_volume")
        v_calc = vol(*p)
        alts = {}
        for name, idx in (("alpha=90", [3]), ("beta=90", [4]), ("gamma=90", [5]),
                          ("beta=gamma=90", [4, 5]), ("all=90", [3, 4, 5])):
            q = list(p)
            for j in idx: q[j] = 90.0
            alts[name] = vol(*q)
        # old edge values quoted in revision comments, e.g. "_cell_length_b ... from 9.594"
        pats = (r"_cell_length_([abc])\W[^\n]{0,80}?from\s+'?([0-9.]+)",
                r"\b([abc]) parameter of the unit cell has been changed from\s+([0-9.]+)")
        for m in (m for pat in pats for m in re.finditer(pat, t)):
            q = list(p); q["abc".index(m.group(1))] = float(m.group(2))
            alts[f"{m.group(1)}={m.group(2)}"] = vol(*q)
            for name, idx in (("gamma=120", 5),):
                q2 = list(q); q2[idx] = 120.0; alts[f"{m.group(1)}={m.group(2)};{name}"] = vol(*q2)
        best = min(alts, key=lambda k: abs(alts[k] - v_cur))
        dates = sorted(set(re.findall(r"\b(20[0-2]\d-\d\d-\d\d)\b", t)))
        rows.append(dict(cod_id=i, a=p[0], b=p[1], c=p[2], alpha=p[3], beta=p[4], gamma=p[5],
                         cell_volume=v_cur, V_from_current_cell=round(v_calc, 3),
                         rel_dev_current=round(v_cur / v_calc - 1, 4),
                         cod_original_cell_volume=v_orig,
                         orig_matches_current_cell=(v_orig is not None and abs(v_orig / v_calc - 1) < 1e-3),
                         best_old_value_hypothesis=best,
                         rel_dev_hypothesis=f"{abs(alts[best] / v_cur - 1):.1e}",
                         dates_in_cif=";".join(dates)))
        print(f"{i}: V={v_cur} calc={v_calc:.2f} dev={v_cur/v_calc-1:+.3f} orig={v_orig} "
              f"best={best} ({abs(alts[best]/v_cur-1):.1e})")
    with open(out, "w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    n_dev = sum(abs(r["rel_dev_current"]) > 0.01 for r in rows)
    n_hyp = sum(float(r["rel_dev_hypothesis"]) < 1e-4 for r in rows)
    n_orig = sum(r["orig_matches_current_cell"] for r in rows)
    print(f"entries {len(rows)}; |V/Vcalc-1|>1%: {n_dev}; old-value hypothesis within 1e-4: {n_hyp}; "
          f"original volume matches current cell within 1e-3: {n_orig}")

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "cod_volume_check.csv")
