"""Table 2 of Jamro et al. 2019 (Appl. Sci. 9, 4588): duration vs dates, intensity vs severity/duration.
Rows transcribed by hand from publisher HTML. Run: python check_table2.py"""
M = {m: i for i, m in enumerate("January February March April May June July August September October November December".split(), 1)}
rows = """1|16 November 1999|16 May 2001|19|-20.92|-1.10|-1.88
1|16 August 1920|16 May 1921|11|-14.98|-1.36|-1.89
2|16 July 1940|16 October 1941|16|-15.91|-0.99|-1.38
2|16 July 1920|16 June 1921|12|-17.55|-1.46|-1.94
2|16 January 1952|16 December 1952|12|-12.67|-1.06|-1.47
2|16 December 1945|16 September 1946|10|-10.37|-1.04|-1.73
3|16 January 1918|16 October 1918|10|-10.71|-1.07|-1.62
4|16 April 1968|16 May 1969|14|-15.07|-1.08|-1.42
4|16 December 1970|16 November 1971|12|-15.47|-1.29|-1.65
4|16 August 1987|16 June 1988|11|-11.27|-1.02|-1.36
4|16 December 1999|16 September 2000|10|-9.75|-0.97|-1.53
4|15 February 2004|16 November 2004|10|-12.27|-1.23|-1.94
5|16 April 1968|16 January 1970|22|-23.12|-1.05|-1.39
5|16 September 2001|16 November 2002|15|-15.80|-1.05|-1.44
5|15 February 2000|16 March 2001|14|-14.38|-1.03|-1.38
5|16 July 1920|16 June 1921|12|-13.62|-1.13|-1.39
5|16 July 1987|16 June 1988|12|-14.84|-1.24|-1.53"""
def ym(s):
    d, m, y = s.split(); return int(y) * 12 + M[m]
bad = 0
for r in rows.splitlines():
    z, a, b, D, S, I, P = r.split("|"); D = int(D); S, I, P = float(S), float(I), float(P)
    incl = ym(b) - ym(a) + 1
    ok_d = incl == D
    ok_i = abs(S / D - I) <= 0.005 + 1e-9
    ok_p = P <= I
    flag = "" if (ok_d and ok_i and ok_p) else "  <-- CHECK"
    bad += not (ok_d and ok_i and ok_p)
    print("zone %s %-17s-> %-17s D=%2d inclusive=%2d  S/D=%.3f I=%.2f  peak<=I:%s%s" % (z, a, b, D, incl, S / D, I, ok_p, flag))
print("rows flagged:", bad, "of", len(rows.splitlines()))
