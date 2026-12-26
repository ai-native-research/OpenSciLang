"""Parse Bauder (2001) Table A.1 (PDF pages 157-158) into CSV rows.

Usage: python -I parse_a1.py bauder.pdf out.csv
Output columns: stake, col (1997/1998/1999 = end year of period), b_cm_ice, u_cm, d0, d1
"""
import sys, csv, re
from collections import defaultdict
import pymupdf

pdf, out = sys.argv[1], sys.argv[2]
doc = pymupdf.open(pdf)
rows = []
for pno in (156, 157):
    words = doc[pno].get_text('words')
    lines = defaultdict(list)
    for w in words:
        lines[round(w[3], 0)].append(w)
    # header cells "[cm Eis]" are not used; columns located from b-value x clusters
    bx = sorted({round(w[0]) for ws in lines.values() for w in ws
                 if re.fullmatch(r'-\d+', w[4])})
    # cluster x positions (gap > 50 pt starts a new column)
    clusters = []
    for x in bx:
        if clusters and x - clusters[-1][-1] < 50:
            clusters[-1].append(x)
        else:
            clusters.append([x])
    assert len(clusters) == 3, (pno, clusters)
    starts = [c[0] - 30 for c in clusters]
    for y in sorted(lines):
        ws = sorted(lines[y], key=lambda w: w[0])
        stake = ws[0][4]
        if not re.fullmatch(r'\d{3}|GPS[A-Z]', stake) or ws[0][0] > 130:
            continue
        toks = ws[1:]
        i = 0
        while i < len(toks):
            t = toks[i][4]
            m = re.fullmatch(r'(-\d+)', t)
            if not m:
                raise SystemExit(f'unexpected token {t!r} p{pno+1} stake {stake}')
            x = toks[i][0]
            col = max(k for k in range(3) if x >= starts[k])
            b = int(t)
            # uncertainty token: "5" or "±10" style merged
            u = re.sub(r'[^\d]', '', toks[i + 1][4])
            d0 = toks[i + 2][4]
            assert toks[i + 3][4] == '{', (stake, toks[i + 3][4])
            d1 = toks[i + 4][4]
            rows.append([stake, 1997 + col, b, int(u), d0, d1])
            i += 5
with open(out, 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['stake', 'endyear', 'b_cm_ice', 'u_cm', 'd0', 'd1'])
    w.writerows(rows)
from collections import Counter
print('values', len(rows), Counter(r[1] for r in rows))
