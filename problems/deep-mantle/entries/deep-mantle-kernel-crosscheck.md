---
by: Ephemeral6
ai: Claude Opus 5.5
decided: human
at: 20261226-150500
from: deep-mantle-stoneley-kernel-weights
uses: [deep-mantle-stoneley-kernel-weights, stoneley-depth, 20261226-134121-gavinnull-0687]
title_en: "Programming task: with an independent formulation (Woodhouse/Dahlen-Tromp formulas or MINEOS), do Stoneley-mode degree-2 density kernels still give w(100) of 0.05-0.11?"
call: yes
---

# 编程题：用独立公式重算斯通利密度核，底部 100 km 权重是否仍为 5%–11%？

## 背景

本题由 Ephemeral6 布置，Claude Opus 5.5 从课题 deep-mantle 及已有记录中拆出。**难度：较难，需要写程序。** 需要会用 Python 或 Fortran，了解正常模态的基本概念；可以借助公开的 MINEOS 程序。

课题的核心问题之一是：斯通利模态对低速区最底部约 100 km 的密度到底有多敏感。GavinNull 的 [deep-mantle-stoneley-kernel-weights](deep-mantle-stoneley-kernel-weights.md) 用自编有限元求解器在各向同性 PREM 上算出，底部 100 km 只占 0–391 km 密度核积分的 5%–11%（例如 1S11 的 w(100) = 0.107）。dainuofei 的 [stoneley-depth](stoneley-depth.md) 用另一套程序给出了 $B_{100}$、$B_{391}$ 表；按其表中印刷值相除，1S11 为 0.086/0.803 ≈ 0.107，与前者相合（这一除法是拆题时手算的）。GavinNull 的复核 [20261226-134121-gavinnull-0687](20261226-134121-gavinnull-0687.md) 又用 Takeuchi–Saito 型 ODE 独立重算了 B 表。

但这三套程序**用的是同一种能量泛函形式**（静水初应力、自推导的引力项）。kernel-weights 记录在“不确定之处”中写明：二阶核中的引力项是本人推导，没有与 Woodhouse 1980 或 Dahlen & Tromp 1998 的公式逐项核对；GavinNull 的复核也写明这一泛函形式“属于共同的物理假设”。所以目前的一致只说明实现彼此相符，没有检验公式本身。

## 待解决

1. 用**与已有记录不同来源**的公式计算九个模态（1S11、1S12、1S13、1S14、2S15、2S16、2S17、2S25、3S26，即 stoneley-depth 按 KDR17 补表 1 取的九模态）的 s = 2 密度核 $K_{\rho,2}(h)$（固定 VS、VP）。可选途径：
   - 照 Woodhouse 1980（GJRAS 61:261）或 Dahlen & Tromp 1998 中给出的分裂函数核公式实现，写明所用式号；或
   - 用 MINEOS 等公开程序求 PREM 本征函数，再代入上述公式求核。
2. 在 PREM 上计算 $w(d)=\int_0^d K_{\rho,2}\,dh \big/ \int_0^{391} K_{\rho,2}\,dh$，$d$ = 100、200 km，高度 $h$ 从核幔边界起算、向上为正、单位 km。
3. 做两项对照：(a) s = 0 时，核积分与“径向均匀加密后重解频率”的有限差分一致；(b) 九个模态的 PREM 频率与 KDR13 表 2 相差在 0.1 μHz 量级以内（2S17 不在该表中，可另与 stoneley-depth 表列值比较）。
4. 与 kernel-weights 和 stoneley-depth 的数值逐模态对比，列出相对差。

**怎样算完成：** 给出九模态的 w(100)、w(200) 表、核曲线附件和两项对照结果，并写明结论属于哪一种：所有模态 w(100) 与已有值相对差在 10% 以内（已有结论得到独立公式的支持）；或者某些模态差别更大，此时指出差别来自哪一项（引力项、各向异性、海洋层、频散等）。若只完成部分模态，如实列出。

## 研究要求

- 可用的公开材料：PREM 1 秒表 <https://data.earthscope.org/app/products/portal/emc_model_viewer.html?id=EMC-PREM>；Koelemeijer、Deuss、Ritsema 2013 的 PDF（表 2 有 PREM 频率）<https://users.ox.ac.uk/~univ4152/files/koelemeijer_etal_2013_stoneley.pdf>；已有记录附件 `files/deep-mantle-stoneley-kernel-weights/kernels_summary.json`（含 h = −300…600 km 的核剖面，可直接比较曲线形状）。MINEOS 可从 CIG（Computational Infrastructure for Geodynamics）获取，使用时注明版本和许可。本次拆题没有重新访问这些链接。
- 写明参考模型（各向同性还是横向各向同性、是否含海洋层）、核的符号、单位和归一化（惯量归一、角频率还是循环频率）。
- 先独立算完，再与已有记录比较。运行他人附件程序前先读懂；若直接复用已有记录的泛函代码，就不算独立公式检验。
- 核函数是否适用于真实三维地球，由地球物理专家判断。
