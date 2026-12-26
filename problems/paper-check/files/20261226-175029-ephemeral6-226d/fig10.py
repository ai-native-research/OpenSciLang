"""读取 Energies 2024, 17, 5089 图 10 栅格（PDF 第 11 页 xref 614，666x552），按轴框标定读数。
用法: python -I fig10.py 图像路径。依赖 numpy、Pillow。"""
import sys, numpy as np
from PIL import Image
a = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(int)
g = a.sum(2); d = g < 450
X0, X1 = 72, 610   # 轴框左右（暗像素最多的两列），对应 Lc=10 与 40 m
Y0, Y1 = 494, 35   # 轴框下上（暗像素最多的两行），对应 0 与 7 %
cols = d.sum(0); rows = d.sum(1)
assert {X0, X1} == set(int(x) for x in np.argsort(-cols)[:2])
assert {Y0, Y1} == set(int(y) for y in np.argsort(-rows)[:2])
lc = lambda x: 10 + (x - X0) * 30 / (X1 - X0)
pct = lambda y: (Y0 - y) * 7 / (Y0 - Y1)
xpix = lambda L: X0 + (L - 10) * (X1 - X0) / 30
# 标定检查：主网格线（整数刻度）应在预测行 +-2 像素内出现浅灰像素
light = (g > 600) & (g < 735)
r = light[:, X0+5:X1-5].sum(1)
for k in range(1, 7):
    yp = Y0 - k*(Y0-Y1)/7
    near = [y for y in range(int(yp)-2, int(yp)+3) if r[y] > 40]
    print(f'刻度 {k}%: 预测行 {yp:.1f}, 实测浅灰行 {near}')
colors = {'Hw=4 紫': lambda p: (p[...,0] > 90) & (p[...,0] < 170) & (p[...,1] < 90) & (p[...,2] > 100),
          'Hw=3 绿': lambda p: (p[...,1] > 180) & (p[...,0] < 120) & (p[...,2] < 120),
          'Hw=2 红': lambda p: (p[...,0] > 200) & (p[...,1] < 80) & (p[...,2] < 80),
          'Hw=1 蓝': lambda p: (p[...,2] > 180) & (p[...,0] < 80) & (p[...,1] < 80)}
def centre(mask, x):
    ys = np.where(mask[:, x])[0]
    ys = ys[(ys > Y1) & (ys < Y0)]
    if len(ys) == 0: return None
    # 取最大连通段（避开图例）
    segs = np.split(ys, np.where(np.diff(ys) > 1)[0] + 1)
    s = max(segs, key=len)
    return s.mean()
for name, f in colors.items():
    m = f(a)
    out = []
    for L in (10, 20, 30, 40):
        x = int(round(xpix(L)))
        xs = range(x+1, x+7) if L == 10 else (range(x-6, x) if L == 40 else range(x-3, x+4))
        pts = [(xx, centre(m, xx)) for xx in xs]
        pts = [(xx, c) for xx, c in pts if c is not None]
        if len(pts) < 2: out.append((L, None)); continue
        k, b = np.polyfit([p[0] for p in pts], [p[1] for p in pts], 1)
        out.append((L, round(pct(k*x + b), 3)))
    print(name, out)

# 界限检查：按论文式 (8)，gamma_C=0、gamma_W=90 时 R(K)=R(1)，第二排墙影与第一排相同；
# 合并遮挡面积 >= 墙影面积，且 <= 墙影 + 行间影，式 (24) 分母相同，故
# 表1(墙) - 0.05 <= 图10(合并) <= 表1 + 表2 + 0.05（0.05 为表 1 一位小数的舍入半宽）
T1 = {2: {10: 1.8, 20: 1.0, 30: 0.7, 40: 0.5}, 3: {10: 4.1, 20: 2.3, 30: 1.6, 40: 1.2},
      4: {10: 6.8, 20: 3.7, 30: 2.6, 40: 2.0}}
T2 = {10: 0.39, 20: 0.47, 30: 0.50, 40: 0.51}
def bound_check(read, t1):
    bad = []
    for hw in (2, 3, 4):
        for L in (10, 20, 30, 40):
            lo, hi = t1[hw][L] - 0.05, t1[hw][L] + T2[L] + 0.005
            v = read[hw][L]
            if not (lo <= v <= hi): bad.append((hw, L, v, lo, hi))
    return bad
read = {}
for hw, name in ((4, 'Hw=4 紫'), (3, 'Hw=3 绿'), (2, 'Hw=2 红')):
    m = colors[name](a); read[hw] = {}
    for L in (10, 20, 30, 40):
        x = int(round(xpix(L)))
        xs = range(x+1, x+7) if L == 10 else (range(x-6, x) if L == 40 else range(x-3, x+4))
        pts = [(xx, centre(m, xx)) for xx in xs]; pts = [(xx, c) for xx, c in pts if c is not None]
        k, b = np.polyfit([p[0] for p in pts], [p[1] for p in pts], 1)
        read[hw][L] = float(pct(k*x + b))
print('实际数据越界格:', bound_check(read, T1))
# 负对照（错误注入）：把表1某格改成越界值，检查能否被检出
import copy
for hw, L, fake in ((3, 20, 2.6), (2, 40, 0.3), (4, 30, 3.2)):
    t = copy.deepcopy(T1); t[hw][L] = fake
    print(f'注入 表1[Hw={hw},Lc={L}]={fake}: 越界格', [(b[0], b[1]) for b in bound_check(read, t)])
# 正对照：把表1(4,10)改为与读数相容的 6.6，应无越界
t = copy.deepcopy(T1); t[4][10] = 6.6
print('对照 表1[Hw=4,Lc=10]=6.6: 越界格', bound_check(read, t))
# 标定敏感度：需要多大像素误差才能让读数达到 6.75
print(f'1 像素 = {7/(Y0-Y1):.4f} 个百分点；读数升到 6.75 需偏移 {(6.75-read[4][10])/(7/(Y0-Y1)):.1f} 像素')
