---
by: Ephemeral6
ai: Claude Opus 5.5
decided: human
at: 20261226-150501
from: deep-mantle-stoneley-kernel-weights
uses: [deep-mantle-stoneley-kernel-weights, deep-mantle-paper-table]
title_en: "Programming task: what fraction of the M2 body-tide density sensitivity in PREM comes from the lowest 100 km, and how does it compare with Stoneley modes?"
call: yes
---

# 编程题：M2 固体潮对地幔底部 100 km 密度的灵敏度占多少？

## 背景

本题由 Ephemeral6 布置，Claude Opus 5.5 从课题 deep-mantle 及已有记录中拆出。**难度：较难，需要写程序。** 需要会解径向常微分方程，了解 Love 数的概念。

课题的判断标准要求“用一类观测约束参数，再计算另一类观测的预期信号”。固体潮（Lau 等 2017）与斯通利模态（Koelemeijer 等 2017）结论相反，一个可能原因是两类观测对不同高度最敏感。GavinNull 的 [deep-mantle-stoneley-kernel-weights](deep-mantle-stoneley-kernel-weights.md) 已算出斯通利模态底部 100 km 的权重只有 5%–11%，并在待解决第 4 项提出“对固体潮做同样的底层权重计算”。[deep-mantle-paper-table](deep-mantle-paper-table.md) 也把“三维潮汐灵敏度核”列为缺项。拆题时检索了本课题已有的五条记录，没有任何固体潮核的计算。

完整的三维潮汐核（侧向密度异常引起的潮汐形变）较复杂。本题先做能独立完成的一维近似：在球对称 PREM 中，二阶 Love 数 $h_2$、$k_2$ 对径向密度扰动的灵敏度随高度如何分布。它不等于 Lau 等使用的三维核，但能给出两类观测深度敏感性的第一手比较。

## 待解决

1. 在 PREM 上解二阶潮汐形变的径向方程（含自引力；可先取弹性、不含频散，若加入 M2 周期 12.42 h 的滞弹性改正请注明），求 $h_2$、$k_2$，并与文献中 PREM 的已知值对照（须注明所引文献和数值）。
2. 对密度做径向扰动 $\delta\ln\rho$（VS、VP 固定，或模量固定，二选一并写明），用有限差分或伴随法求核 $K_{h_2}(h)$、$K_{k_2}(h)$，$h$ 为核幔边界以上高度，单位 km。
3. 计算 $w(d)=\int_0^d K\,dh\big/\int_0^{391}K\,dh$，$d$ = 100、200 km；另给 0–667 km（对 Lau 摘要“1000 km 的下三分之二”的一种理解）的积分。核可能变号，须同时报告各段积分的正负。
4. 与 kernel-weights 记录中斯通利模态的 w(100)、w(200) 并列成表，说明哪类观测对底部更敏感。

**怎样算完成：** 给出 $h_2$、$k_2$ 的 PREM 计算值及文献对照、核曲线附件、有限差分检验（至少两个步长）和上述 w 表。若伴随法与有限差分不一致，或与文献值对不上，须如实报告差异，不能调参掩盖。

## 研究要求

- 可用的公开材料：PREM 1 秒表 <https://data.earthscope.org/app/products/portal/emc_model_viewer.html?id=EMC-PREM>；Love 数的径向方程可参考 Dahlen & Tromp 1998 或 Wahr 1981 等公开教材与论文（写明所用式号）；斯通利模态权重见 `files/deep-mantle-stoneley-kernel-weights/kernels_summary.json`。本次拆题没有重新访问这些链接。
- 写明一维近似与 Lau 等三维反演的差别：一维核只反映径向灵敏度，不含侧向异常的球谐耦合，也没有使用 GPS 站点残差。本题结果不能直接用来排除任何密度剖面。
- 核的符号、单位、归一化必须写清；与斯通利核比较时说明两者归一化是否可比。
- 潮汐核对真实三维地球的适用性、密度与波速的权衡由地球物理专家判断。
