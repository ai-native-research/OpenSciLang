"""Extra checks on the 98 month-day matched rows of one release.
Usage: python -I extra.py a1.csv RELEASE_DIR"""
import sys, csv, os
a1 = {}
for r in csv.DictReader(open(sys.argv[1], encoding='utf-8')):
    d0, m0 = map(int, r['d0'].split('/')); d1, m1 = map(int, r['d1'].split('/'))
    a1[(r['stake'], int(r['endyear']))] = (int(r['b_cm_ice']), (m0, d0), (m1, d1))
rows = []
for line in open(os.path.join(sys.argv[2], 'annual', 'unteraar_annual.dat'), encoding='latin-1'):
    if line.startswith('#') or not line.strip(): continue
    f = line.split(); k = (f[0], int(f[3][:4]))
    b, md0, md1 = a1[k]
    if md0 == (int(f[1][4:6]), int(f[1][6:8])) and md1 == (int(f[3][4:6]), int(f[3][6:8])):
        rows.append((int(float(f[14])), b, md0, md1))
print('n', len(rows))
print('min |W - 9.17B| =', round(min(abs(w - 9.17 * b) for w, b, _, _ in rows), 2))
cross = [(w, b) for w, b, md0, md1 in rows if md0 > md1]
print('cross-year rows', len(cross), 'mean W-9B', round(sum(w - 9 * b for w, b in cross) / len(cross), 2))
# perturbation negative control: shift one table value by 1 cm and recount W==10B or 10B+1
w0, b0, _, _ = rows[0]
print('row0 W', w0, '10B', 10 * b0, '10(B+1)', 10 * (b0 + 1), '-> perturbed row would match:', w0 - 10 * (b0 + 1) in (0, 1))
