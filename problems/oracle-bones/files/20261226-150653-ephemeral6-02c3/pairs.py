"""按张宇卫 2022 表五（第 193 页）自行转写的 15 行，枚举同序、只差一处的组合。只用标准库。
每行：(出处, 左端X, “戎”前字M, 有无眔D, 右端Y, 段内是否完整可比)。A、B、C 代表表中以字图印出的字。"""
from itertools import combinations
ROWS = [
    ("H6994", "羴", "其", 1, "沚", True),
    ("H39941", "羴", "……", 1, "沚", False),   # 段内省略号
    ("H7000", "沚", "〔不〕", 1, "〔羴〕", False),  # 括注补字
    ("H7001", "沚", "不", 1, "羴", True),
    ("E192", "羴", "……", 1, "沚", False),     # 段内省略，未印“戎”
    ("E618", "羴", "……", 1, "沚", False),
    ("13a", "沚", "其", 0, "羴", True),
    ("13b(H6995+H6996)", "沚", "弗", 0, "羴", True),
    ("H6997", "?", "……", 0, "羴", False),     # 左端不明
    ("H6998", "沚", "其+G", 0, "羴", True),   # “其”后另有小字图
    ("H6848", "A", "其", 1, "B", True),
    ("H6849", "A", "其", 0, "B", True),       # 表五行内未印“眔”，但列在“有眔”栏
    ("H6851", "A", "□", 0, "B", False),
    ("H7004", "羴", "其", "[1]", "C", False),  # “眔”在括注中
    ("H7005", "羴", "□", 0, "C", False),
]


def run(rows, label):
    ok = [r for r in rows if r[5]]
    only_d, only_m, both = [], [], []
    for a, b in combinations(ok, 2):
        if (a[1], a[4]) != (b[1], b[4]):
            continue  # 两端或次序不同
        dm, dd = a[2] != b[2], a[3] != b[3]
        if dd and not dm:
            only_d.append((a[0], b[0]))
        elif dm and not dd and {a[2], b[2]} == {"不", "弗"}:
            only_m.append((a[0], b[0]))
        elif dm and dd:
            both.append((a[0], b[0], a[2], b[2]))
    print(label, "可比", len(ok), "/", len(rows), "| 只差眔", only_d, "| 只换不/弗", only_m, "| 两处都变", both)


run(ROWS, "表内印字")
text = [r if r[0] != "H6849" else ("H6849", "A", "其", 1, "B", True) for r in ROWS]  # 正文例（9）有“眔”
run(text, "6849 依正文例（9）")
run([r for r in ROWS if r[0] != "H6849"], "暂置 6849")
