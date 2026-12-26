"""独立复核：平面等体积韦尔-费伦（A15）幂图泡沫的 S 值。
不使用 kelvin-flat-tcp 附件中的任何程序或数据；只用其结论作比较。
用法：python flat_wp_check.py [all|exact|controls|opt]
"""
import sys, itertools, json
import numpy as np
from scipy.spatial import HalfspaceIntersection, ConvexHull
from scipy.optimize import linprog, brentq, minimize
import sympy as sp
import mpmath as mp

# 平移像取 -2..2：斜格（如 BCC 原胞）只取 -1..1 会漏掉邻居（正对照曾因此失败）
SHIFTS = [np.array(s) for s in itertools.product(range(-2, 3), repeat=3)]

SH1 = [np.array(s) for s in itertools.product((-1, 0, 1), repeat=3)]

def cells(P, w, L, want_faces=False, shifts=None):
    shifts = SHIFTS if shifts is None else shifts
    """周期幂图。P: n×3 笛卡儿坐标, w: 权重, L: 行向量为格矢。
    胞 i = {x : |x-p_i|^2 - w_i <= |x-p_j-t|^2 - w_j}."""
    n = len(P)
    out = []
    for i in range(n):
        H, tags = [], []
        for j in range(n):
            for s in shifts:
                if j == i and not s.any():
                    continue
                q = P[j] + s @ L
                a = 2 * (q - P[i])
                b = q @ q - P[i] @ P[i] - w[j] + w[i]
                H.append(np.r_[a, -b]); tags.append((j, tuple(s)))
        H = np.array(H)
        A, b = H[:, :3], -H[:, 3]
        nrm = np.linalg.norm(A, axis=1)
        # 内点：位点本身若严格可行则直接用，否则取切比雪夫中心
        slack = (b - A @ P[i]) / nrm
        if slack.min() > 1e-6:
            hs = HalfspaceIntersection(H, P[i].copy())
        else:
          res = linprog(np.r_[0, 0, 0, -1], A_ub=np.c_[A, nrm], b_ub=b,
                      bounds=[(None, None)] * 3 + [(0, None)], method="highs")
          if res.status != 0 or res.x[3] < 1e-9:
              raise ValueError("empty cell %d" % i)
          hs = HalfspaceIntersection(H, res.x[:3])
        V = hs.intersections
        hull = ConvexHull(V)
        rec = dict(vol=hull.volume, area=hull.area, verts=V)
        if want_faces:
            faces = []
            for k, (row, tag) in enumerate(zip(H, tags)):
                r = V @ row[:3] + row[3]
                on = np.where(np.abs(r) < 1e-9 * max(1, nrm[k]))[0]
                if len(on) >= 3:
                    faces.append(dict(nb=tag, idx=on, k=k))
            rec["faces"] = faces; rec["H"] = H; rec["tags"] = tags
        out.append(rec)
    return out

def S_of(cs, L):
    n = len(cs)
    V = abs(np.linalg.det(L)) / n
    A = np.mean([c["area"] for c in cs])      # 每泡完整表面积，共用膜两侧各算一次
    return A / V ** (2 / 3)

# ---------- 结构 ----------
def a15(w12):
    L = 4.0 * np.eye(3)
    f = [(0, 0, 0), (.5, .5, .5),
         (.25, 0, .5), (.75, 0, .5), (.5, .25, 0), (.5, .75, 0), (0, .5, .25), (0, .5, .75)]
    P = np.array(f) @ L
    w = np.array([w12, w12, 0, 0, 0, 0, 0, 0], float)
    return P, w, L

def bcc():
    L = np.array([[4., 0, 0], [0, 4, 0], [2, 2, 2]])
    return np.zeros((1, 3)), np.zeros(1), L

# ---------- 检查 ----------
def checks(P, w, L, label, nmc=20000, seed=1):
    cs = cells(P, w, L, want_faces=True)
    vols = np.array([c["vol"] for c in cs])
    det = abs(np.linalg.det(L))
    # 面配对：i 的面 (j,s) 必须对应 j 的面 (i,-s)，面积相同
    pair_err = 0.0; nface = 0
    def farea(c, f):
        V = c["verts"][f["idx"]]
        nvec = c["H"][f["k"], :3]; nvec = nvec / np.linalg.norm(nvec)
        cen = V.mean(0); u = V - cen
        e1 = u[0] / np.linalg.norm(u[0]); e2 = np.cross(nvec, e1)
        ang = np.arctan2(u @ e2, u @ e1); V = V[np.argsort(ang)]
        return 0.5 * abs(np.dot(nvec, sum(np.cross(V[k], V[(k + 1) % len(V)]) for k in range(len(V)))))
    for i, c in enumerate(cs):
        for f in c["faces"]:
            j, s = f["nb"]; nface += 1
            ms = [g for g in cs[j]["faces"] if g["nb"] == (i, tuple(-np.array(s)))]
            if len(ms) != 1:
                pair_err = np.inf; continue
            # 平移后顶点集合一致
            Vi = c["verts"][f["idx"]]; Vj = cs[j]["verts"][ms[0]["idx"]] + np.array(s) @ L
            d = max(np.min(np.linalg.norm(Vj - v, axis=1)) for v in Vi)
            pair_err = max(pair_err, d, abs(farea(c, f) - farea(cs[j], ms[0])))
    # 蒙特卡洛覆盖：每个随机点（模格）恰落在一个泡（含平移像）内
    rng = np.random.default_rng(seed)
    X = rng.random((nmc, 3)) @ L
    cnt = np.zeros(nmc, int)
    for c in cs:
        hull = ConvexHull(c["verts"]); eq = hull.equations
        for s in SHIFTS:
            Y = X - s @ L
            inside = np.all(Y @ eq[:, :3].T + eq[:, 3] <= 1e-12, axis=1)
            cnt += inside
    faces_per_cell = [len(c["faces"]) for c in cs]
    r = dict(label=label, S=S_of(cs, L), vols=vols.round(12).tolist(),
             vol_rel_spread=float((vols.max() - vols.min()) / vols.mean()),
             sum_vol_minus_det=float(vols.sum() - det), faces_per_cell=faces_per_cell,
             n_faces_total=nface // 2, pairing_max_err=float(pair_err),
             mc_points=nmc, mc_counts={int(k): int((cnt == k).sum()) for k in np.unique(cnt)})
    return r, cs

def controls():
    res = []
    r, _ = checks(*bcc(), "Kelvin BCC Voronoi（正对照）")
    r["S_exact"] = float(3 * 2 ** (2 / 3) * (1 + 2 * np.sqrt(3)) / 4); res.append(r)
    r, _ = checks(*a15(0.0), "A15 Voronoi w=0（负对照：不等体积）"); res.append(r)
    # 求等体积权重（浮点）
    g = lambda x: cells(*a15(x))[0]["vol"] - 8.0
    ws = brentq(g, 0.0, 0.2, xtol=1e-15)
    r, _ = checks(*a15(ws), "A15 等体积幂图 w=%.15f" % ws); res.append(r)
    r, _ = checks(*a15(ws + 0.01), "A15 w*+0.01（负对照：偏离等体积）"); res.append(r)
    return res, ws

# ---------- 精确 ----------
def exact(wnum):
    """用浮点结果确定组合类型；每个顶点重新由 3 张平分面精确求解（sympy，有理数+符号 w）。"""
    W = sp.Symbol("w")
    P, w, L = a15(wnum)
    cs = cells(P, w, L, want_faces=True)
    Pq = [sp.Matrix([sp.Rational(int(round(x * 4)), 4) for x in p]) for p in P]
    Lq = sp.Matrix(4 * sp.eye(3))
    wq = [W, W] + [0] * 6
    out = {}
    face_list = []
    for i in (0, 2):               # 2a 胞与 6c 胞各一个代表
        c = cs[i]
        # 每个顶点：找出经过它的面（≥3 个），取前 3 个独立的求解
        planes = []
        for f in c["faces"]:
            j, s = f["nb"]
            q = Pq[j] + (sp.Matrix([s]) * Lq).T
            a = 2 * (q - Pq[i]); b = (q.T * q)[0] - (Pq[i].T * Pq[i])[0] - wq[j] + wq[i]
            planes.append((a, sp.expand(b)))
        fv = [set(f["idx"].tolist()) for f in c["faces"]]
        nv = len(c["verts"])
        Vex = []
        for v in range(nv):
            through = [k for k in range(len(fv)) if v in fv[k]]
            for comb in itertools.combinations(through, 3):
                M = sp.Matrix.vstack(*[planes[k][0].T for k in comb])
                if M.det() != 0:
                    rhs = sp.Matrix([planes[k][1] for k in comb])
                    x = sp.simplify(M.LUsolve(rhs)); break
            # 核对其余经过的面也满足（简单顶点检查）
            for k in through:
                assert sp.simplify((planes[k][0].T * x)[0] - planes[k][1]) == 0
            Vex.append(x)
        # 体积 = Σ_faces (1/3) * (n·x0) * area ，用三角剖分的叉积和，精确多项式
        vol = 0; areas2 = []
        cen_num = c["verts"].mean(0)
        for k, f in enumerate(c["faces"]):
            idx = list(f["idx"]); Vn = c["verts"][idx]
            nvec = np.array(planes[k][0], float).ravel()
            u = Vn - Vn.mean(0); e1 = u[0] / np.linalg.norm(u[0]); e2 = np.cross(nvec, e1)
            order = [idx[t] for t in np.argsort(np.arctan2(u @ e2, u @ e1))]
            cr = sp.zeros(3, 1)
            for t in range(len(order)):
                cr += Vex[order[t]].cross(Vex[order[(t + 1) % len(order)]])
            # 有向面积向量 cr/2；体积贡献 (1/6) x0·cr，按外法向定向
            x0 = Vex[order[0]]
            if np.dot(np.array(cr.subs(W, wnum), float).ravel(), nvec) < 0:
                cr = -cr
            vol += sp.Rational(1, 6) * (x0.T * cr)[0]
            areas2.append((f["nb"], sp.expand((cr.T * cr)[0] / 4)))
        out[i] = dict(vol=sp.factor(sp.expand(vol)), areas2=areas2)
    V12 = out[0]["vol"]; V14 = out[2]["vol"]
    sol = [s for s in sp.solve(sp.Eq(V12, 8), W) if s.is_real]
    return W, out, V12, V14, sol

def run_exact(wnum):
    W, out, V12, V14, sol = exact(wnum)
    c = sp.cbrt(2); wst = 4 * c - 5
    targets = dict(hex=16 + 2 * c - 8 * c ** 2, pentA=5 * c / 2, pentB=6 + sp.Rational(4, 3) * c - 4 * c ** 2)
    for i in (0, 2):
        for nb, a2 in out[i]["areas2"]:
            v = sp.expand(a2.subs(W, wst))
            hit = [k for k, t in targets.items() if sp.simplify(v - t) == 0]
            print("  胞", i, "邻居", nb, "面积^2 符号等于记录式：", hit)
    print("V12(w) =", V12, "   V14(w) =", V14)
    print("V12(w)-8 化简：", sp.factor(V12 - 8), " 对照记录式 ((w+5)^3-128)/16 差：",
          sp.simplify(V12 - 8 - ((W + 5) ** 3 - 128) / 16))
    print("实根：", sol)
    print("2*V12+6*V14-64 =", sp.simplify(2*V12+6*V14-64), "  V14(w*)-8 =", sp.simplify(V14.subs(W, sol[0])-8))
    wstar = sol[0]
    mp.mp.dps = 60
    # S = (每泡平均面积)/V^(2/3)，V=8；2 个 Z12 + 6 个 Z14
    A12 = sum(mp.sqrt(mp.mpf(sp.N(a2.subs(W, wstar), 80))) for _, a2 in out[0]["areas2"])
    A14 = sum(mp.sqrt(mp.mpf(sp.N(a2.subs(W, wstar), 80))) for _, a2 in out[2]["areas2"])
    S = (2 * A12 + 6 * A14) / 8 / mp.mpf(4)
    c = mp.cbrt(2)
    S_rec = mp.mpf(3) / 8 * mp.sqrt(16 + 2 * c - 8 * c ** 2) + mp.mpf(3) / 2 * mp.sqrt(5 * c / 2) \
        + mp.mpf(3) / 2 * mp.sqrt(6 + 4 * c / 3 - 4 * c ** 2)
    print("w* =", sp.nsimplify(wstar), "=", sp.N(wstar, 30))
    print("Z12 面数", len(out[0]["areas2"]), " Z14 面数", len(out[2]["areas2"]))
    # 面积平方的不同取值（精确）
    vals = {}
    for i in (0, 2):
        for nb, a2 in out[i]["areas2"]:
            key = sp.nsimplify(sp.simplify(a2.subs(W, wstar)))
            vals.setdefault(str(sp.N(key, 20)), []).append((i, nb[0]))
    for k, v in sorted(vals.items()):
        print("  面积^2 =", k, " 出现于", len(v), "个（胞,邻居）配对")
    print("S（本程序，60 位）=", mp.nstr(S, 40))
    print("S（记录闭式）    =", mp.nstr(S_rec, 40))
    print("差 =", mp.nstr(S - S_rec, 5))
    return S

# ---------- 幂图参数空间中的局部优化 ----------
def opt(nstart=4, eps=0.03, seed=7):
    """变量：8 个位点坐标、8 个权重、格子（下三角，det 固定 64）。约束：8 个泡体积相等。
    这里只搜索幂图（每个周期幂图都是平面等体积候选），不是全部平面分隔。"""
    P0, w0, L0 = a15(0.0396842)
    def unpack(z):
        P = z[:24].reshape(8, 3); w = z[24:32]
        l = z[32:37]  # L = [[a,0,0],[b,c,0],[d,e,f]]，f 由 det=64 决定
        a, b, c, d, e = l; f = 64.0 / (a * c)
        L = np.array([[a, 0, 0], [b, c, 0], [d, e, f]])
        return P, w, L
    cache = {}
    def ev(z):
        key = z.tobytes()
        if key not in cache:
            if len(cache) > 500: cache.clear()
            try:
                P, w, L = unpack(z); cs = cells(P, w, L, shifts=SH1)
                v = np.array([c["vol"] for c in cs]); cache[key] = (S_of(cs, L), v[1:] - v[0])
            except Exception:
                cache[key] = (1e3, np.ones(7) * 1e3)
        return cache[key]
    F = lambda z: ev(z)[0]
    cons = lambda z: ev(z)[1]
    rng = np.random.default_rng(seed)
    base = np.r_[P0.ravel(), w0, 4, 0, 4, 0, 0]
    results = []
    for k in range(nstart):
        z = base + eps * rng.standard_normal(base.size) * np.r_[np.ones(24) * 4, np.ones(8), np.ones(5) * 4]
        z[24:32] -= z[24]   # 权重整体平移不改变图
        s0 = F(z)
        r = minimize(F, z, method="SLSQP", constraints=[dict(type="eq", fun=cons)],
                     options=dict(maxiter=300, ftol=1e-14))
        P, w, L = unpack(r.x)
        cs = cells(P, w, L, want_faces=True)   # 终点用 -2..2 平移像复核
        v = np.array([c["vol"] for c in cs])
        nf = sorted(len(c["faces"]) for c in cs)
        results.append(dict(start=k, S_start=s0, S_final=float(r.fun), S_final_recheck=float(S_of(cs, L)),
                            lattice=L.round(6).tolist(), vol_rel_spread=float(np.ptp(v) / v.mean()),
                            faces=nf, success=bool(r.success), nit=int(r.nit)))
        print(results[-1], flush=True)
    return results

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    np.set_printoptions(precision=12)
    if mode in ("all", "controls", "exact"):
        res, ws = controls()
        for r in res:
            print(json.dumps(r, ensure_ascii=False))
        print("brentq 等体积权重 w* =", repr(ws), "  对照 4*2^(1/3)-5 =", repr(4 * 2 ** (1 / 3) - 5))
    if mode in ("all", "exact"):
        run_exact(ws)
    if mode in ("all", "opt"):
        opt()

def probe(ndir=40, h=0.01, seed=11):
    """随机可行扰动：位点坐标与格子（保持 det=64）随机移动幅度 h，
    再只调 7 个权重使 8 个泡重新等体积（fsolve），比较 S 与 w* 处的值。"""
    from scipy.optimize import fsolve
    P0, w0, L0 = a15(4 * 2 ** (1 / 3) - 5)
    S0 = S_of(cells(P0, w0, L0), L0)
    rng = np.random.default_rng(seed); out = []
    for k in range(ndir):
        dP = rng.standard_normal(P0.shape); dL = np.tril(rng.standard_normal((3, 3)))
        nrm = np.sqrt((dP ** 2).sum() + (dL ** 2).sum()); dP *= h * 4 / nrm; dL *= h * 4 / nrm
        L = L0 + dL; L *= (64 / abs(np.linalg.det(L))) ** (1 / 3); P = P0 + dP
        def g(wr):
            w = np.r_[0.0, wr]; v = np.array([c["vol"] for c in cells(P, w, L, shifts=SH1)])
            return v[1:] - v[0]
        wr = fsolve(g, (w0 - w0[0])[1:], xtol=1e-14)
        w = np.r_[0.0, wr]; cs = cells(P, w, L)
        v = np.array([c["vol"] for c in cs])
        out.append((S_of(cs, L) - S0, float(np.ptp(v) / v.mean())))
    d = np.array([o[0] for o in out]); e = max(o[1] for o in out)
    print("S0 =", repr(S0), " 方向数", ndir, " 幅度", h)
    print("ΔS 最小 %.3e 最大 %.3e 负值个数 %d  最大体积相对差 %.1e" % (d.min(), d.max(), (d < 0).sum(), e))
    return out

if __name__ == "__main__" and mode == "probe":
    probe()
