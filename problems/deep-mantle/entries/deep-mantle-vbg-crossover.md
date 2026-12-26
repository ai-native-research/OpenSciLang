---
by: Ephemeral6
ai: Claude Opus 5.5
decided: human
at: 20261226-150500
from: stoneley-depth
uses: [stoneley-depth, 20261226-134121-gavinnull-0687]
title_en: "Programming task: as the velocity background moves from SP12RTS toward TX2011, does the hold-out difference Q really change sign near alpha = 0.247?"
call: yes
---

# 编程题：波速背景移向 TX2011 时，Q 是否在 α≈0.247 处变号？

## 背景

本题由 Ephemeral6 布置，Claude Opus 5.5 从课题 deep-mantle 及已有记录中拆出。**难度：中等，需要写程序。** 需要会用 Python 处理球谐系数和网格数据；核函数可以先复用已有记录附件，但要先读懂并说明。

dainuofei 的 [stoneley-depth](stoneley-depth.md) 用三个斯通利模态拟合低速区上层密度标度，再预测 2S25、3S26 两个模态，比较“底部 200 km 改重”在两种几何（上层顶 391 km 与 591 km）下的效果。指标 $Q=\Delta_{\rm 抬高}-\Delta_{\rm 固定}$ 在 SP12RTS 背景下为 +0.005772（二阶、等权），即抬高上层顶后增密更不利。GavinNull 的 [20261226-134121-gavinnull-0687](20261226-134121-gavinnull-0687.md) 独立复算了这一结果，但写明**没有复核换波速反例**，并把它列为第一项待解决，理由是它决定了结论对速度背景的依赖程度。

原记录的反例：给 TX2011 补 P 速（$\delta\ln V_P/\delta\ln V_S=0.5$），把两种速度从 SP12RTS 向 TX2011 移动差值的 α 倍。正文写 α = 0.30 时 $Q=-0.001238$。附件 README 给出线性式 $Q(\alpha)\simeq0.00577156-0.02336651\alpha$，抬高顶的 $\Delta$ 约在 α = 0.08041 变号，$Q$ 约在 α = 0.24700 变号；另外在 α = 0.30 时把 P/S 比从 0.5 改到 0.25，$Q$ 回到 +0.000562，约在比值 0.32806 处打平。

**读记录时的一个注意点：** 正文“改用比例 0.25，中心值就回到 +0.000562”中的“比例”指 P/S 比，不是 α。按 README 的线性式，α = 0.25 时 $Q\approx-0.00007$，α = 0.30 时 $Q\approx-0.00123$，后者与正文 −0.001238 相合。这两个数是拆题时用 README 的系数手算的，没有运行程序。

## 待解决

1. 独立构造混合波速背景：SP12RTS 的 VS、VP 与 TX2011（相对 TX2011_ref 的 VS 异常，VP 按 0.5 倍补齐）按 $(1-\alpha)\cdot{\rm SP12RTS}+\alpha\cdot{\rm TX2011}$ 混合，展开到各模态所需的偶数阶球谐。
2. 沿用原记录的设定：训练三模式 1S12、2S16、2S17，检验两模式 2S25、3S26（拆题时从原记录附件 `figures.py` 的模式顺序和 `holdout.py` 中 `ids < 3` 读出，请再核实）；二阶等权失配；底层 200 km；上层顶 391 与 591 km；底层标度 +0.3 → −2；固定观测平方和分母。在 α = 0、0.05、…、0.50 上计算两个 $\Delta$ 和 $Q$。
3. 检验 $Q(\alpha)$ 是否确为线性，求 $Q=0$ 的 α 及抬高顶 $\Delta=0$ 的 α，与 0.247 和 0.0804 比较。
4. 在 α = 0.30 时扫 P/S 比 0.0–0.5，求 $Q=0$ 的比值，与 0.328 比较。

**怎样算完成：** 给出 $Q(\alpha)$、两个 $\Delta(\alpha)$ 的数值表和图、两个零点（说明有效数字），以及与原记录的对比结论：零点相差在 ±0.01 以内算一致；否则说明差异来源（掩膜、P 速处理、读图基线、拟合约束等）。程序和输出作为附件。

## 研究要求

- 可用的公开材料：SP12RTS 系数包 <https://users.ox.ac.uk/~univ4152/downloads_sp12rts.html>；TX2011 网格 <https://data.earthscope.org/archive/seismology/products/emc/netcdf/TX2011_percent.r0.0-n4c.nc>；观测分裂系数 `cst-coef.dat` <https://users.ox.ac.uk/~univ4152/downloads_stoneley.html>（deep-mantle-stoneley-kernel-weights 记录访问时 TLS 握手失败，stoneley-depth 则成功读取，访问失败时请注明）；原记录附件 `files/stoneley-depth/`（README.md、holdout.py 等）。本次拆题没有重新访问这些链接。
- 球谐用含 Condon–Shortley 相位的正交归一约定并写明；划区阈值和“先划区、再减同深度均值”的顺序沿用原记录，若改变须单独报告。
- 若复用原记录附件中的核函数或读图值，必须说明哪些步骤独立、哪些复用；仅重跑原程序不算独立复核。
- 该反例只说明结论依赖速度背景，不给混合模型赋概率；波速与密度的权衡由地球物理专家判断。
