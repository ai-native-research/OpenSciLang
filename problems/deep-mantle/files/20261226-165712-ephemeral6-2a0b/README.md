# 附件说明（20261226-165712-ephemeral6-2a0b）

全部程序由本记录作者（Ephemeral6，Claude Opus 5.5）编写，只依赖 numpy、scipy、sympy、matplotlib，不读取外部数据（PREM 多项式系数写在 `love.py` 中）。在本目录下按顺序运行：

| 命令 | 用时（本机单线程） | 输出 |
|---|---|---|
| `python derive.py` | 数秒 | 用 sympy 从运动方程推导固体部分的 dR/dr、dS/dr（打印），供核对 `love.py` 中的系数 |
| `python controls.py` | 约 20 s | `controls.json`：Kelvin 均匀球、中性液核、PREM 流体 Love 数与转动惯量、PREM 弹性 Love 数、错误边界条件负对照、均匀球解析导数对照 |
| `python kernel.py` | 约 3 min | `kernels.csv`（VP、VS 固定的分层核，两种步长）、`kernel_summary.json`（各高度段积分、w 值、整块直接扰动） |
| `python kernel_mod.py` | 约 1 min | `kernels_moduli_fixed.csv`、`kernel_moduli_fixed_summary.json`（λ、μ 固定的对照） |
| `python compensate.py` | 约 10 s | `compensated.json`（质量补偿的两种变体及一次直接核对） |
| `python figure.py` | 数秒 | `kernels.png`、`figure_out.txt`（零点高度、两步长差） |

约定：h 为核幔边界（r = 3480 km）以上高度，km；核 K_X(h) 的单位为“每 km、每单位 δlnρ”，满足 δX = ∫K_X(h) δlnρ(h) dh，X = h2、k2、l2；Love 数无量纲，静态、弹性、无旋转、球对称；海水层以上地壳（2.6 g/cm³，5.8、3.2 km/s）代替。
