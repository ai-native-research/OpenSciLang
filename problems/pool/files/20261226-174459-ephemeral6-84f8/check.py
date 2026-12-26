"""独立复算 Cveticanin 等 (2024) Mathematics 12, 3040 的表 1、2、4、5。
只用 mpmath / scipy；表格数值手工转录自 MDPI 网页版（出版版）。"""
import math, sys
sys.stdout.reconfigure(encoding='utf-8')
from mpmath import mp, mpf, gamma, sqrt, pi, ellipk
from scipy.integrate import solve_ivp
mp.dps = 30

def cex(a):
    a = mpf(a); u = 1/(a+1)
    return sqrt((a+1)*pi/2)*gamma(u+mpf(1)/2)/gamma(u)

def half_ulp(s):
    s = str(s); d = len(s.split('.')[1]) if '.' in s else 0
    return 0.5*10**(-d) + 1e-12

def ok(calc, printed):
    return abs(float(calc) - float(printed)) <= half_ulp(printed)

ALPHAS = ['1.5', '2', '3', '4', '5']
# 表 1 ω_ex 列印刷系数
C_PRINT = {'1.5': '0.95450', '2': '0.91468', '3': '0.84721', '4': '0.79240', '5': '0.74683'}
# 表 2
AS = {'1.5': '1.20429', '2': '1.19526', '3': '1.18034', '4': '1.16780', '5': '1.15714'}

def table2(cfun, AS=AS, label=''):
    res = {}
    for a in ALPHAS:
        p = (mpf(a)-1)/2
        target = cfun(a)**(-1/p)
        res[a] = (float(target), ok(target, AS[a]))
    return res

# ---------- 1. 表 1 系数 ----------
print('== 表 1：c_ex 复算 vs 印刷 C ==')
for a in ALPHAS:
    c = cex(a)
    print(f'α={a}: c_ex={float(c):.9f} 印刷={C_PRINT[a]} 相符={ok(c, C_PRINT[a])} 差={float(c)-float(C_PRINT[a]):+.2e}')

# ---------- 2. 表 2 ----------
print('\n== 表 2：三种假设下的目标幅值 ==')
H = {'H12': lambda a: mpf('0.84721'), 'Hex': cex, 'HC点值': lambda a: mpf(C_PRINT[a])}
for name, f in H.items():
    if name == 'H12':
        r = {a: (float(1/mpf('0.84721')), ok(1/mpf('0.84721'), AS[a])) for a in ALPHAS}
    else:
        r = table2(f)
    print(name, {a: (round(v, 9), s) for a, (v, s) in r.items()})
# HC 区间版：C 在 ±0.5e-5 内任取，A 在 ±0.5e-5 内任取，是否存在 C A^p = 1
print('HC区间', {a: (lambda p, C, A: (C-0.5e-5)*(A-0.5e-5)**p <= 1 <= (C+0.5e-5)*(A+0.5e-5)**p)
                 ((float(a)-1)/2, float(C_PRINT[a]), float(AS[a])) for a in ALPHAS})

print('α=3/2 若系数取 0.95459：A =', float(mpf('0.95459')**-4), '相符', ok(mpf('0.95459')**-4, AS['1.5']),
      '；系数可取范围', float((mpf(AS['1.5'])+mpf('0.5e-5'))**mpf('-0.25')), '–', float((mpf(AS['1.5'])-mpf('0.5e-5'))**mpf('-0.25')))

# ---------- 3. 直接积分式 (4) 求周期 ----------
def ode_period(alpha, A, c1=1.0):
    # 从 x=A, v=0 出发，第一次 x=0 的时间 = 四分之一周期
    f = lambda t, y: [y[1], -c1**2*y[0]*abs(y[0])**(alpha-1)]
    ev = lambda t, y: y[0]; ev.terminal = True; ev.direction = -1
    s = solve_ivp(f, [0, 100], [A, 0.0], events=ev, rtol=1e-12, atol=1e-14, method='DOP853')
    return 4*s.t_events[0][0]

print('\n== 数值积分：A_S 处周期 / 2π − 1 ==')
for a in ALPHAS:
    al = float(a); A = float(AS[a]); p = (al-1)/2
    T = ode_period(al, A)
    Tf = 2*math.pi/(float(cex(a))*A**p)
    # 若 A 精确为 c_ex^(-1/p)，周期应为 2π；印刷幅值舍入带来的相对偏差至多 p*0.5e-5/A
    tol = p*0.5e-5/A
    print(f'α={a}: T_ode={T:.10f} T_formula={Tf:.10f} |ode-formula|/T={abs(T-Tf)/T:.1e} '
          f'T/2π−1={T/(2*math.pi)-1:+.3e} 舍入容许={tol:.1e} 相符={abs(T/(2*math.pi)-1)<=tol}')
    # 若按 H12（0.84721）A=1.180345 积分
    T12 = ode_period(al, 1/0.84721)
    print(f'      A=1/0.84721 时 T/2π−1={T12/(2*math.pi)-1:+.3e}')

# 正对照：α=3 闭式 T = 4K(1/2)/(c1 A)；α=1 时 T=2π
print('\n正对照：α=3, A=1 ode', ode_period(3.0, 1.0), 'Jacobi', float(4*ellipk(mpf(1)/2)), '2π/c_ex', float(2*pi/cex(3)))
print('正对照：α=1 ode', ode_period(1.0, 0.7), '2π', 2*math.pi)

# ---------- 4. 表 4、表 5 ----------
W = ['0', '0.1', '0.5', '1', '5', '10']
T4 = {'1': ['6.28320', '5.98774', '5.12760', '4.44063', '2.56380', '1.89349'],
      '1.5': ['6.57874', '6.24500', '5.28639', '4.54257', '2.582976', '1.90118'],
      '2': ['6.86579', '6.48893', '5.43191', '4.63391', '2.59943', '1.90771'],
      '4': ['7.92930', '7.36451', '5.91625', '4.92450', '2.64853', '1.92731'],
      '5': ['8.40887', '7.74333', '6.10616', '5.03165', '2.66385', '1.93274']}
AROW = ['0', '0.1', '0.5', '1', 'AS', '2', '3']
T5 = {'1.5': ['6.28320', '5.53318', '4.89737', '4.54257', '4.4429', '4.15113', '3.60325'],
      '2': ['6.28320', '6.03271', '5.43191', '4.63391', '4.4429', '3.84094', '2.75842'],
      '3': ['6.28320', '6.25758', '5.78258', '4.79158', '4.4429', '3.19187', '1.33345'],
      '4': ['6.28320', '6.27803', '6.04717', '4.92205', '4.4429', '2.55886', '0.62784'],
      '5': ['6.28320', '6.27825', '6.17332', '5.03165', '4.4429', '1.74517', '0.33587']}

def Tmodel(hyp, a, w0sq, A):
    al = mpf(a); w0sq = mpf(w0sq); A = mpf(A)
    if hyp == 'H29':
        return 2*pi/sqrt(w0sq + (mpf('0.84721')*A)**(al-1))
    K = 2*pi if hyp in ('Hex', 'HC', 'HCfit') else mpf('6.28')
    if al == 1:
        return K/sqrt(w0sq + 1)
    if hyp in ('Hex', 'Hex628'):
        c = cex(a)
    elif hyp in ('HC', 'HC628'):
        c = mpf(C_PRINT[a])
    else:  # HCfit / HCfit628：同 HC，但 α=3/2 用反推系数 0.95459（非原文印刷值）
        c = mpf('0.95459') if a == '1.5' else mpf(C_PRINT[a])
    return K/sqrt(w0sq + c**2*A**(al-1))

def score(table, cells, hyps=('H29', 'Hex', 'Hex628', 'HC', 'HC628', 'HCfit', 'HCfit628'), show=True):
    tot = {h: 0 for h in hyps}; n = 0; rows = {}
    for a, row in table.items():
        rows[a] = {}
        for h in hyps:
            m = [ok(Tmodel(h, *cells(a, j)), v) for j, v in enumerate(row)]
            rows[a][h] = ''.join('✓' if x else '·' for x in m)
            tot[h] += sum(m)
        n += len(row)
    if show:
        for a in rows: print(f'  α={a}', rows[a])
        print('  合计', tot, '/', n)
    return tot, n, rows

print('\n== 表 4（A=1，列为 ω0² =', W, '）✓=末位半格内 ==')
s4 = score(T4, lambda a, j: (a, W[j], '1'))
def c5(a, j):
    A = AROW[j]
    return (a, '1', AS[a] if A == 'AS' else A)
print('\n== 表 5（ω0²=1，列为 A =', AROW, '）==')
s5 = score(T5, c5)

# 疑似转录/计算错误的格子：按 Hex628 求等效量
print('\n== 表 5 离群格 ==')
for a, row in T5.items():
    for j, v in enumerate(row):
        if not any(ok(Tmodel(h, *c5(a, j)), v) for h in ('Hex628', 'Hex', 'HCfit628', 'HCfit', 'H29')):
            al = float(a); A = AROW[j]
            y = (6.28/float(v))**2 - 1
            info = ''
            if A not in ('0', 'AS'):
                info = f'等效A={(y/float(cex(a))**2)**(1/(al-1)):.4f}；等效系数(c 非 c²)={y/float(A)**(al-1):.5f}'
            print(f'  α={a} A={A}: 印刷 {v}，Hex628 {float(Tmodel("Hex628", *c5(a, j))):.5f}，Hex {float(Tmodel("Hex", *c5(a, j))):.5f}，H29 {float(Tmodel("H29", *c5(a, j))):.5f} {info}')

# ---------- 5. 负对照（错误注入） ----------
print('\n== 负对照 ==')
cHe = lambda a: sqrt(mpf(a))/mpf(2)**((mpf(a)-1)/2)  # 式 (11)
r = table2(cHe); print('用 He 系数推表 2：相符', [a for a in ALPHAS if r[a][1]], '（应为空）')
bad = dict(AS); bad['4'] = '1.16790'
r = table2(cex, bad); print('A_S(α=4) 改为 1.16790：Hex 相符', [a for a in ALPHAS if r[a][1]], '（不应含 4）')
T4b = {k: list(v) for k, v in T4.items()}; T4b['4'][3] = '4.92452'
t, n, rows = score(T4b, lambda a, j: (a, W[j], '1'), show=False)
print('表 4 α=4,ω0²=1 末位 +2：Hex 行', rows['4']['Hex'], 'HCfit 行', rows['4']['HCfit'], '（第 4 格应为 ·）')
T4c = {k: list(v) for k, v in T4.items()}; T4c['2'][4] = '2.59945'
t, n, rows = score(T4c, lambda a, j: (a, W[j], '1'), show=False)
print('表 4 α=2,ω0²=5 末位 +2：HCfit628 行', rows['2']['HCfit628'], '（第 5 格应为 ·）')
Tw = ode_period(4.0, float(AS['5'])); print('用错 α 积分（α=4 配 α=5 的 A_S）T/2π−1 =', f'{Tw/(2*math.pi)-1:+.2e}', '（应远超容许）')

# ---------- 6. 原记录的几个附带数值 ----------
print('\n== 原记录附带数值 ==')
A5 = mpf(AS['5']); p5 = 2
print('α=5 百周期少走圈数：exact', float(100*(1-cex('5')*A5**p5)), '式(12)', float(100*(1-(mpf('0.84721')*A5)**p5)))
print('α=4 A表 高出上界', float(mpf(C_PRINT['4'])**(-2/mpf(3)) - mpf('1.167805')))
print('α=2 A* 低于下界', float(mpf('1.195255') - cex('2')**-2))
print('α=5 A* 高于上界', float(cex('5')**mpf(-0.5) - mpf('1.157145')))
print('α=3 1/0.84721 − A*', float(1/mpf('0.84721') - 1/cex('3')))
