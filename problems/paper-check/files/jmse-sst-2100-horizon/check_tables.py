"""Internal-consistency checks for Lu et al. 2021 JMSE 9(4) 367, Tables 3, 4, A1, A2.
Input: plain-text extraction of the MDPI HTML (path as argv[1]). No network."""
import sys, re, statistics as st
L = open(sys.argv[1], encoding='utf-8').read().split('\n')
def num(s): return float(s.replace('\u2212','-'))
def rows(a, b):
    out = []
    for ln in L[a-1:b]:
        cells = [c.strip() for c in ln.split('|') if c.strip()]
        out.append(cells)
    return out
M = ['ACCESS1.3','CCSM4','FIO-ESM','CESM1-CAM5','CMCC-CMS','NorESM1-ME','MPI-ESM-MR']
def find(start, name, nth=0):
    k = 0
    for i in range(start-1, len(L)):
        c = [x.strip() for x in L[i].split('|') if x.strip()]
        if c and c[0] == name:
            if k == nth: return i, [num(x) for x in c[1:]]
            k += 1
    raise KeyError(name)
def decadal(start, label, inject=None):
    print(f'== {label} (decadal) ==')
    bad = 0; d90 = []
    for m in M + ['Average']:
        nm = 'CESM1-CMS' if m == 'CMCC-CMS' else m
        _, sst = find(start, m)
        i, ch = find(start, nm, 0 if m != 'CMCC-CMS' else 0)
        if m != 'CMCC-CMS':
            i, ch = find(start, m, 1)
        rate = [num(x) for x in L[i+1].split('|') if x.strip()]
        if inject and inject[0] == m: sst[inject[1]] += inject[2]
        calc = [sst[1]-sst[0], sst[2]-sst[0], sst[3]-sst[0]]
        for k, (c, r) in enumerate(zip(calc, ch[1:])):
            if abs(c - r) > 0.015:
                bad += 1; print(f'  {m} change[{k}] calc {c:+.2f} table {r:+.2f}')
        # rates: try denominators
        steps = [ch[1], ch[2]-ch[1], ch[3]-ch[2]]
        for dn in ((20,30,30),(21,31,31)):
            ok = all(abs(s/d - r) <= 0.0006 for s, d, r in zip(steps, dn, rate))
            if ok: print(f'  {m} rates match denominators {dn}')
        if m != 'Average': d90.append(ch[3])
    print(f'  2090-2010 changes {d90}; mean {st.mean(d90):.3f} median {st.median(d90):.2f} sd {st.stdev(d90):.2f} range {min(d90)}..{max(d90)}')
    print(f'  mismatches: {bad}')
    return bad
def seasonal(start, label, inject=None):
    print(f'== {label} (seasonal) ==')
    bad = 0
    for m in M + ['Average']:
        _, s = find(start, m, 0); _, c = find(start, m, 1)
        if inject and inject[0] == m: s[inject[1]] += inject[2]
        base = s[0:4]
        for y in range(3):
            for q in range(4):
                calc = s[4*(y+1)+q] - base[q]; tab = c[4+4*y+q]
                if abs(calc - tab) > 0.015:
                    bad += 1; print(f'  {m} y{y} season{q} calc {calc:+.2f} table {tab:+.2f}')
    print(f'  mismatches: {bad}')
    return bad
t3 = [i+1 for i,l in enumerate(L) if l.strip()=='Table 3.'][-1]
t4 = [i+1 for i,l in enumerate(L) if l.strip()=='Table 4.'][-1]
a1 = [i+1 for i,l in enumerate(L) if l.strip()=='Table A1.'][-1]
a2 = [i+1 for i,l in enumerate(L) if l.strip()=='Table A2.'][-1]
decadal(t3, 'Table 3 corrected'); decadal(a1, 'Table A1 raw')
seasonal(t4, 'Table 4 corrected'); seasonal(a2, 'Table A2 raw')
# annual vs mean of seasons, and correction offsets
print('== annual vs seasonal mean; offset corrected-raw ==')
for m in M:
    _, a = find(t3, m); _, r = find(a1, m); _, s = find(t4, m); _, sr = find(a2, m)
    print(f'  {m}: corr annual2010 {a[0]} seasmean {sum(s[:4])/4:.2f} | raw annual2010 {r[0]} seasmean {sum(sr[:4])/4:.2f} | offsets {[round(x-y,2) for x,y in zip(a,r)]}')
print('== injection controls ==')
print('inject +0.10 into MPI 2090 (Table 3):'); decadal(t3, 'T3+inj', ('MPI-ESM-MR', 3, 0.10))
print('inject +0.02 into CCSM4 2010 spring (Table 4):'); seasonal(t4, 'T4+inj', ('CCSM4', 0, 0.02))
print('== annual (T3/A1) vs mean of four seasons (T4/A2), all years; flag > 0.02 ==')
for tab_a, tab_s, lab in ((t3, t4, 'corrected'), (a1, a2, 'raw')):
    for m in M:
        _, a = find(tab_a, m); _, s = find(tab_s, m)
        for y in range(4):
            sm = sum(s[4*y:4*y+4])/4
            if abs(sm - a[y]) > 0.02: print(f'  {lab} {m} year{y}: annual {a[y]} season-mean {sm:.3f}')
