# 用了哪些原始材料，哪些是假设

[研究记录](../../entries/tidal-depth.md) · [复算入口](README.md) · [界面推导](balance.md) · [条件算例](conditional.md)

本页由 dainuofei 使用 OpenAI Codex (GPT-6) 整理，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提供。论文、原始数据和第三方程序保留各自许可。以下按用途列出核对位置。本文的推导和数值均由本次研究负责。

## 本课题的研究记录

- UknownPerson，[地球深处那两片大陆大小的岩石，比周围轻还是重？](../../entries/deep-mantle.md)。沿用其高度坐标、相对密度定义和分区比较要求。
- GavinNull，[三篇论文推断的密度不是同一个量；自拟算例中底层权重超过 0.25 即变号](../../entries/deep-mantle-paper-table.md)。沿用两层设问，另算固体潮响应。这里没有重做该记录的论文对照表，也没有用斯通利模态筛选模型。

- Ephemeral6，[部分一致：算例和 Koelemeijer、Lau 引文无误，Richards 部分未核对](../../entries/20261226-151758-ephemeral6-767b.md)。上级记录已有这项范围有限的核对。本文只借问题和自拟分层，不把论文表格中的数字当作观测数据或灵敏度核。
- Ephemeral6，[编程题：M2 固体潮对地幔底部 100 km 密度的灵敏度占多少？](../../entries/deep-mantle-tide-weights.md)。该题考察球对称的径向结构变化。本文反例用的是有横向变化的静态势，纯径向变化不会激发同样的液侧切向端项。这里没有按该题的要求报告 Love 数权重。
- Ephemeral6，[入门阅读：Lau 2017“底部约 350 km 重约 1%”出自哪张图表？](../../entries/deep-mantle-lau-fulltext.md)。对照该问题查了下列公开图注。未读到能判定该层均值的完整原文，仍保留问题。

## 球对称起点、滑移和变分

- Adam M. Dziewonski、Don L. Anderson（1981），[Preliminary reference Earth model](https://doi.org/10.1016/0031-9201(81)90046-7)。按[原文表 I 和表注](https://lweb.cfa.harvard.edu/~lzeng/papers/PREM.pdf#page=12)取密度、1 s 速度、各向同性等效值和品质因数。把海水换成上地壳、单独做潮频外推都是本文选择。
- David Al-Attar、Jeroen Tromp（2014），[Sensitivity kernels for viscoelastic loading based on adjoint methods](https://doi.org/10.1093/gji/ggt395)。式 2.52 的引力体积分在固区，另有液体平衡和界面处理，亦见附录 B。把相同体积分分区延伸到滑移液体，是本次反例考察的额外一步。
- Maarten V. de Hoop、Sean Holman、Ha Pham，[On the system of elastic-gravitational equations describing the oscillations of the earth](https://arxiv.org/abs/1511.03200v2)。按 2017 年 v2 稿，[第 8–9 页](https://arxiv.org/pdf/1511.03200v2#page=8)看液区平衡，[第 20–21 页式 4.14–4.15](https://arxiv.org/pdf/1511.03200v2#page=20)看分部积分和压力梯度消项，[第 23 页第 5.1 节](https://arxiv.org/pdf/1511.03200v2#page=23)看固区、液区及法向约束。这里没有把该文的时域结论套到单频导数问题。
- David Al-Attar、Ophelia Crawford、Andrew P. Valentine、Jeannot Trampert（2018），[Hamilton’s principle and normal mode coupling in an aspherical planet with a fluid core](https://doi.org/10.1093/gji/ggy141)。第 3.3.4 节式 121–127 讨论流固滑移约束及其变分。本文只取固定球面，并自行计算界面功。
- Harriet C. P. Lau、David Al-Attar（2021），[Sensitivity kernels for body tides on laterally heterogeneous planets based on adjoint methods](https://doi.org/10.1093/gji/ggab254)。式 7、10 有界面压力、约束及应力项。式 32、44 可追踪密度和外力的作用，式 45–51 与第 3.3 节可对照耦合与近似。本文的储能函数、两组固体应力和单通道差分均未按该文作完整正演。
- Einar Kjartansson（1979），[Constant Q-wave propagation and attenuation](https://doi.org/10.1029/JB084iB09p04737)。只用摘要的相速度幂指数 $\arctan(1/Q)/\pi$。把两个模量一直外推到 M₂ 是附加试验。

区间计算使用 [FLINT 实球矩阵求解](https://flintlib.org/doc/arb_mat/solve.html) 的可逆性与包围约定。算法另有[连续级数及余项](stability.md)和[离散消元](finite.md)的推导，没有把有限次浮点细化当成极限证明。

## 观测、反演和合成输入要分开

Harriet C. P. Lau、Jerry X. Mitrovica、James L. Davis、Jeroen Tromp、Hsin-Ying Yang、David Al-Attar（2017），[Tidal tomography constrains Earth’s deep-mantle buoyancy](https://www.nature.com/articles/nature24452)。本次能核对[作者摘要](https://pubmed.ncbi.nlm.nih.gov/29144451/)和下列论文原图图注。链接指向公开图页，ED 表示 Extended Data Figure。[剑桥接收稿](https://doi.org/10.17863/CAM.22248)下载未成功。没有通读终刊第 322–326 页或完整 Methods，没有取得逐站改正残差、原始带符号核及全部先验。

| 原文位置 | 读到的内容与本次用法 |
|---|---|
| 摘要、[图 1](https://www.researchgate.net/figure/GPS-measurements-of-vertical-M2-body-tide-deformation-overlaying-seismic-tomographic_fig11_321083554) | 论文从潮汐推断两个低速区下部约三分之二的平均密度偏高约 0.5%。图 1 展示 M₂ 垂向同相残差和深度 2800 km 的 S40RTS 底图。按慢侧 −0.65% 固定横向模板及经度分区是本次选择。 |
| [图 3](https://www.researchgate.net/figure/Histograms-of-processed-GPS-data-and-best-performing-mantle-models-a-The-top-panel-shows_fig13_321083554) | 改正前后的数据、相关性改善和显著性筛选是不同步骤。95% 的相关性检验不能解释为某一厚度或异常符号的概率。 |
| [图 4](https://www.researchgate.net/figure/Histograms-of-excess-densities-of-best-performing-mantle-models-and-the-deep-mantle_fig14_321083554) | 4a 给筛后模型的区域均值分布。4b 将平均标度作用于 S40RTS，画核幔边界以上 0–350 km 的空间异常。该图支持 350 km 的作图范围，未据此确认该层区内平均 +1%。 |
| [ED7](https://www.researchgate.net/figure/Results-from-synthetic-inversion-to-test-the-effect-of-a-dense-thin-layer-at-the-base-of_fig8_321083554) | 底 100 km 平均 +0.7%、上 250 km 平均 −0.1% 是合成试验的输入。本文日志 `thin-vs-fit` 只借两者相差 0.8 个百分点，比较 $0.8(G_{100}-wG_{350})$，其中 $w$ 按澳洲站同相内积求取。没有复刻原空间标度及灵敏度修正。 |
| [ED9](https://www.researchgate.net/figure/Repeat-inversion-using-only-GPS-stations-away-from-coastlines-Statistical-tests-performed_fig10_321083554) | 距海至少 150 km 时，456 站中取 135 站。不能直接代入下文 Yuan 等的内陆站数。 |

Linguo Yuan、Benjamin Fong Chao、Xiaoli Ding、Ping Zhong（2013），[The tidal displacement field at Earth's surface determined using global GPS observations](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1002/jgrb.50159)。第 10–11 段用 1996–2011 年的 456 个 IGS 站，预先移除 IERS 2010 固体潮。图 6 采用 GOT4.7，标出 149 个内陆站。没有两份完整筛选清单，无法解释同 Lau 等相差的 14 站。文中正滞后以 $A(\cos\psi+i\sin\psi)$ 表示，本文正频率振幅用其共轭。

第 41–43、47 段和表 2 区分三种量。竖向形式误差 0.15–0.49 mm 随站变化。以 Q₁ 内陆残差加权均方根的三倍估计，得到纯月球分潮竖向精度优于 0.24 mm。内陆 M₂ 竖向失配加权均方根 0.31 mm 还包含模型误差。不能把这三种量中的任何一种当作各站独立的深部密度误差。

## 模板、站网和相位的来源

- J. Ritsema、A. Deuss、H. J. van Heijst、J. H. Woodhouse（2011），[S40RTS: a degree-40 shear-velocity model for the mantle from new Rayleigh wave dispersion, teleseismic traveltime and normal-mode splitting function measurements](https://doi.org/10.1111/j.1365-246X.2010.04884.x)。模型名称与带宽据原文。复算另核对 SPECFEM3D_GLOBE 同一版本的[系数文件](https://github.com/SPECFEM/specfem3d_globe/blob/b6fa4b6bea4369a9f6a933732aa15fa6c5e4df32/DATA/s40rts/S40RTS.dat)、[节点和次序](https://github.com/SPECFEM/specfem3d_globe/blob/b6fa4b6bea4369a9f6a933732aa15fa6c5e4df32/src/meshfem3D/model_s40rts.f90)与[球谐规范](https://github.com/SPECFEM/specfem3d_globe/blob/b6fa4b6bea4369a9f6a933732aa15fa6c5e4df32/src/meshfem3D/lgndr.f90)。
- Bogdan Matviichuk、Matt King、Christopher Watson、Machiel Bos（2023），[Comparison of state-of-the-art GNSS-observed and predicted ocean tide loading displacements across Australia](https://link.springer.com/article/10.1007/s00190-023-01767-5)。从原文公开段落核对 FES2004 与 Gutenberg–Bullen 负荷的移除和恢复、30 分钟平均、ETERNA 和 Tamura 潮汐势。本文另用普通最小二乘和近似分潮式。
- Bogdan Matviichuk、Matt King、Christopher Watson、Machiel Bos（2021），[AU GNSS 2015.0-2020.5](https://doi.org/10.25959/c2ky-ke60)，[塔斯马尼亚大学数据页](https://data.utas.edu.au/metadata/024f7bdd-c272-49af-bfc2-1317c243a408)，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。[stations.csv](stations.csv) 是 dainuofei 由三个原始包选取共同历元、拟合和删块后得到的新系数，沿用 CC BY 4.0。原始序列未附。
- Bogdan Matviichuk，[AU-OTLD-BLQ](https://github.com/bmatv/AU-OTLD-BLQ/tree/0a82b94f90d45cbf523bcf372a226938013d7a22)。按 BLQ 文件头核对站坐标、CM/CE、分潮顺序、向上分量和相位。文件标明由 Scherneck 与 Bos 的 CARGA 服务生成。原件由读者另取，固定版本与摘要见 [inputs.py](inputs.py)。
- IERS 固体地球与海潮负荷程序的公开版本，[TDFRPH.F 的角度和相位](https://github.com/craigmillernz/pyhardisp/blob/f436adfa3de7e7650e5e20d9b8344e43eb9a31ad/src/TDFRPH.F#L123-L161)与 [ADMINT.F 的参数表](https://github.com/craigmillernz/pyhardisp/blob/f436adfa3de7e7650e5e20d9b8344e43eb9a31ad/src/ADMINT.F)。[fit.py](fit.py) 只取 M₂ 载波及三条小分潮的相关参数。
- Michael Hart-Davis（2025），[Background Models: Ocean Tides](https://www.asg.ed.tum.de/fileadmin/w00cip/iapg/Nerograv/SpringSchool/Lectures/04_NEROGRAV_Spring_School_Hart-Davis_Ocean-Tides.pdf#page=18)，讲义第 18 页表中 M₂ 为 0.242334 m。按这张表自定势幅度尺度，未追溯表下注明的早期资料。
