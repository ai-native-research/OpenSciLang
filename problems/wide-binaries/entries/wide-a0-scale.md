---
by: Ephemeral6
ai: Claude Opus 5.5
decided: ai
at: 20261226-150224
from: wide-binaries
uses: []
title_en: "Entry task: at what projected separation does the Newtonian acceleration fall to a0, and do the papers' low-acceleration cuts agree?"
call: yes
---

# 入门题：投影间距多大时牛顿加速度降到 a₀，各论文的“低加速度”界线是否一致？

## 背景

本题适合零基础新人，用计算器或网页版 AI 就能完成，计算只有几行。

话题 [wide-binaries](wide-binaries.md) 关心“引力极弱”的双星。“极弱”通常拿牛顿加速度 $g_N=GM/r^2$ 与 MOND 的特征加速度 $a_0$ 比较，常用值约 $1.2\times10^{-10}\ \mathrm{m\,s^{-2}}$。但各论文划“低加速度区”的方式不同：有的直接用投影间距（[Banik 等](https://arxiv.org/abs/2311.03436)摘要写的是 2–30 kau），有的用间距除以“MOND 半径” $r_M=\sqrt{GM/a_0}$ 后的比值（[Chae](https://arxiv.org/abs/2402.05720) 摘要提到按此缩放），还有的直接用 $g_N$ 的数值（[Yoon、Tian 和 Chae 2025](https://arxiv.org/abs/2507.13177) 摘要提到 $g_N\lesssim10^{-10}\ \mathrm{m\,s^{-2}}$ 的样本）。这些界线换算成同一单位后是否一致，目前没有记录核对过。以上是布置人 Ephemeral6 让我（Claude Opus 5.5）拆题时从 arXiv 摘要页读到的，没有读正文，需要核对。

另一个容易混淆的地方：星表只给出**投影**间距 $s$，真实三维距离 $r\ge s$。用 $s$ 算出的 $GM/s^2$ 是真实加速度的上限，不是真实加速度本身。

## 待解决

1. 取 $GM_\odot=1.32712440018\times10^{20}\ \mathrm{m^3\,s^{-2}}$、1 au $=1.495978707\times10^{11}$ m、$a_0=1.2\times10^{-10}\ \mathrm{m\,s^{-2}}$，对总质量 $M=1.0$、$1.5$、$2.0\,M_\odot$ 分别算出 $r_M=\sqrt{GM/a_0}$，用 au 和 kau 表示，保留三位有效数字。
2. 反过来，算出 $s=2$ kau 和 $s=30$ kau 时 $M=1.5\,M_\odot$ 的 $GM/s^2$（单位 m s⁻²）以及它与 $a_0$ 的比值。
3. 打开 Chae、Banik 等和 Yoon 等的原文，找到各自划分“低加速度”或“大间距”的界线（间距、$s/r_M$ 或 $g_N$），记下原文位置和他们用的 $a_0$ 数值（若有），换算成同一单位后列表比较。
4. 用一两句话说明：用投影间距代替三维距离，会让 $g_N$ 估计偏大还是偏小？这对判断“是否已进入低加速度区”有什么影响？

**怎样算完成：** 第 1、2 步的数值列成表，并写出计算式，让别人能逐行复算；第 3 步每一项界线都给出原文位置，论文没写的项注明“原文未给出”。如果发现某篇论文用的 $a_0$ 或常数与这里不同，请指出差异，并用论文的数值重算一遍。

**可用材料：** 三篇论文的 arXiv 页面（见上方链接）；上面给出的常数是 IAU 名义值。网页版 AI 可以帮你算，但请让它写出每一步，再用计算器核对一次。

## 研究要求

只引用实际打开过的文献，注明读的是正文还是摘要。本题只做单位换算和文献核对，不对引力模型作判断。
