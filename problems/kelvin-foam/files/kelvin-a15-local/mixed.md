# 与 Ephemeral6 的八胞 A15 二阶检验对照

[返回研究记录](../../entries/kelvin-a15-local.md) · dainuofei · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

## 1. 两个基点，沿用同一坐标约定

Ephemeral6 [《全平面类二阶检验：12 种 TCP 平面泡沫都是严格局部极小（数值）》](https://github.com/ai-native-research/OpenSciLang/blob/6313c9a14dfb4e36e2ce6cb9ef765dbc04dd63f9/problems/kelvin-foam/entries/20261226-181932-ephemeral6-af90.md)（[PR #384](https://github.com/ai-native-research/OpenSciLang/pull/384)，依据 (3) 表、(4) 与待解决第 1、2 问）对 12 个 TCP 和另 4 个对照作了浮点检验。**A15 是对照** `n20:Phys27`，固定复制方式与组合，允许格基变化。其输入出自 Ephemeral6 [《再算 12 种四面体密堆的平面等体积泡沫：都不低于 σ，排序与曲面相同（数值）》](https://github.com/ai-native-research/OpenSciLang/blob/6313c9a14dfb4e36e2ce6cb9ef765dbc04dd63f9/problems/kelvin-foam/entries/20261226-173006-ephemeral6-3954.md) 的 [n20_Phys27-free.json](https://github.com/ai-native-research/OpenSciLang/blob/6313c9a14dfb4e36e2ce6cb9ef765dbc04dd63f9/problems/kelvin-foam/files/20261226-173006-ephemeral6-3954/n20_Phys27-free.json#L8-L110)。上游所引数据与记录按 CC BY 4.0 署名。这里只借用编号、原点选择和度量约定，对照其公开输出，另以精确原型重建。第 5 节还把 `G` 字段单独作为十进制有理数检查。

上游的 [最小特征值等输出](https://github.com/ai-native-research/OpenSciLang/blob/6313c9a14dfb4e36e2ce6cb9ef765dbc04dd63f9/problems/kelvin-foam/files/20261226-181932-ephemeral6-af90/hess_out.jsonl#L2) 来自有舍入和优化偏差的几何，相对 KKT 残差约 $2.22\cdot10^{-9}$。这里取[严格等体积原型](local.md)，把格基与拉伸都理想化到立方情形，保留名义平移。以下区间只针对这个**理想点**。没有运行上游程序，不将差值解释为差分误差界，也不涉及另外 15 个算例的稳定性。

**选代表。** 参照 [foamhess.py 第 25–110 行](https://github.com/ai-native-research/OpenSciLang/blob/6313c9a14dfb4e36e2ce6cb9ef765dbc04dd63f9/problems/kelvin-foam/files/20261226-181932-ephemeral6-af90/foamhess.py#L25-L110)，交换前两坐标轴和相应的两根格基向量，这同时置换混合坐标，是等距变换。按上游的 0 至 7 号，先列边长 4 的位点

$$
(1,0,2),(2,1,0),(3,0,2),(2,3,0),(0,2,1),(0,2,3),(0,0,0),(2,2,2).
$$

将所有位置除以 2，再加 $(2\cdot10^{-6},0,2\cdot10^{-6})$，对应首个位点的分数坐标偏移。此时格基 $L=2I$，每胞 $V=1$。每个顶点有四个活跃位点，编号互异。整体平移这四个标号，使最小编号处于零平移，得到顶点代表 $x_v$。面从较小编号的零平移胞出发，保留邻胞的平移。其每个顶点用 $x_v+kL$，这里格基按行排，$k$ 为整数行向量。更换原点或代表可能改变格基、截距参与的范数。

## 2. 直接建混合方程

按 [foamhess.py 第 114–179 行](https://github.com/ai-native-research/OpenSciLang/blob/6313c9a14dfb4e36e2ce6cb9ef765dbc04dd63f9/problems/kelvin-foam/files/20261226-181932-ephemeral6-af90/foamhess.py#L114-L179) 与[刚体投影和二阶计算](https://github.com/ai-native-research/OpenSciLang/blob/6313c9a14dfb4e36e2ce6cb9ef765dbc04dd63f9/problems/kelvin-foam/files/20261226-181932-ephemeral6-af90/foamhess.py#L346-L425)，混合范数为顶点、格基、每面单位法向与截距各坐标的欧氏范数，目标为**只计一次的膜面积 $F$**。在此尺度 $S=F/4$，表中比较 $F''$。

为在 $\mathbb Q(\sqrt[3]2)$ 上消元，用边长 4 的该面位点差 $r$，把单位法向及截距同乘 $|r|$，记作 $(b,d)$，理想点 $b=r$。每条点面关联和每面法向长度的微分为

$$
 b\cdot(\dot x_v+k\dot L)+\dot b\cdot(x_v+kL)-\dot d=0,
 \qquad b\cdot\dot b=0 .
$$

混合范数中相应四项要乘权 $1/|r|^2$。体积按面顶点均值扇形延拓，见[单胞证明第 4 节](local.md)。每个胞可平移回局部原点并旋转或反射回代表框架，用代表的外向环。闭合环保证面积向量之和为零，故这些固定换系保持体积式。程序的体积导数行因长度单位放大而乘了 4，行列式行除以 4。$V_i-\det L/8=0,\ \det L=8$ 可改用 $V_i=1,\ \det L=8$，导数行空间相同。

| 八胞模型 | 顶点和格基 | 加上膜平面 |
|---|---:|---:|
| 变量数 | 147 | 363 |
| 共面与法向约束行数 | 114 | 330 |
| 上述秩 | 102 | 318 |
| 连同体积条件的总行数 | 122 | 339 |
| 总秩 | 110 | 326 |
| 切空间维数，除刚体前后 | 37、31 | 37、31 |

每面取三个不共线顶点，连同法向长度方程，对该面四个参数有可逆子块。消去后每面余 $m_f-3$ 条共面约束，变量与秩都减去 $4\cdot54=216$。在共面切空间上总体积微分已由八胞体积和给出，额外行列式行不增秩。混合等式的左核维数 $339-326=13$。

## 3. 区间谱

[mixed.py](mixed.py) 在混合变量上直接求核。给平移速度 $a$ 与转动速度矩阵 $\Omega^\top=-\Omega$，刚体速度分别为

$$
\dot x=a+\Omega x,\qquad \dot l=\Omega l,\qquad
\dot b=\Omega b,\qquad \dot d=b\cdot a ,
$$

其中 $l$ 是逐根取出的格基向量。检验六个方向在核中，再增加对它们的加权正交条件。域内消元回代得 $363\times31$ 基矩阵 $T$，逐列核对全部原行。用上述对角权 $W$ 形成 $\mathsf G=T^\top W T$，并检验正定。

设 $U_P$ 把这 31 个参数送到胞 $P$ 的顶点速度，包括各自的格基速度项，按原型坐标轴表示。$H_P$ 为[单胞证明](local.md)中驻定延拓的二次 Taylor 矩阵，不含罚项、刚体项或下界扣项。则

$$
\mathsf H=2\sum_P U_P^\top H_P U_P .
$$

因 $U_P$ 仍用边长 2 的速度，代入边长 4 的原型时速度乘 2，面积换回乘 $1/4$，两者抵消。式首的 2 将二次系数变为二阶导数。逐面相消与定体积使该式等于约束 $F''$，沿可行曲线的解释见[秩的证明](rank.md)。将驻定乘子及全部分配清零，就得到同一投影下单取面积的二阶式，供负对照。

用 $2^{-224}$ 网格向外取整，在两个有理端点 $s$ 对 $\mathsf H-s\mathsf G$ 分别作对称消元。每一步选择能严格判号的对角元为主元，同时消去对应行列。由合同变换，负主元个数等于小于 $s$ 的广义特征值个数。全部主元区间避开零。检验第 $j$ 个值时，两端计数为 $j-1,j$。

| 项 | Ephemeral6 [浮点输出第 2 行](https://github.com/ai-native-research/OpenSciLang/blob/6313c9a14dfb4e36e2ce6cb9ef765dbc04dd63f9/problems/kelvin-foam/files/20261226-181932-ephemeral6-af90/hess_out.jsonl#L2) | 理想点严格开区间 |
|---|---:|---|
| 约束第 1 | 0.08954576259663383 | $(0.0895457628911,0.0895457628912)$ |
| 约束第 2 | 0.09224270877647699 | $(0.0922427076680,0.0922427076681)$ |
| 约束第 3 | 0.11682536848166816 | $(0.1168253677449,0.1168253677450)$ |
| 约束第 4 | 0.12060177144504050 | $(0.1206017720643,0.1206017720644)$ |
| 约束第 5 | 0.12517118804266772 | $(0.1251711878283,0.1251711878284)$ |
| 约束第 31 | 0.47721410908644635 | $(0.4772141093739,0.4772141093740)$ |
| 单取面积第 1 | −0.3740992943563493 | $(-0.3740992933092,-0.3740992933091)$ |

在 $s=0$ 处，约束式有 31 个正值，单取面积有 5 个负值。最小正值与上游首值相差约 $2.94\cdot10^{-10}$。这些数依赖混合范数，不能和单胞消元主元或位点范数下的特征值直接比大小。

## 4. 可行集外不存在这样的开邻域常秩

[PR #384](https://github.com/ai-native-research/OpenSciLang/pull/384) 的“不确定之处”提及冗余约束和常秩。对上述 363 变量的完整方程，**若要求在整个环境开邻域常秩，则理想 A15 已有反例**。仅改变从 $(1,0,2)$ 指向原点的 A 面的缩放法向，保持截距、顶点、格基和其余面不变。取

$$
r=(-1,0,-2),\qquad b(s)=\frac{(1-s^2)r+2s(2,0,-1)}{1+s^2}.
$$

它保持长度，破坏点面关联。按第 2 节同一公式计算 Jacobian，此时仍须用实际 $b(s)$ 参加点面和长度微分。域内秩如下。

| $s$ | 点面与法向 | 再加体积与行列式 |
|---|---:|---:|
| $0$ | 318 | 326 |
| $1/1000$ | 320 | 328 |

后一行的非零子式为 $s$ 的非零有理函数。任意小邻域都含秩至少为 328 的点。此扰动不在可行集上。求约束二阶式只需[秩的证明](rank.md)中的可积性，不能由这个例子推出有可行下降方向。

## 5. 固定度量亏几维

[family.py 第 78–94 行](https://github.com/ai-native-research/OpenSciLang/blob/6313c9a14dfb4e36e2ce6cb9ef765dbc04dd63f9/problems/kelvin-foam/files/20261226-181932-ephemeral6-af90/family.py#L78-L94) 先把族切像与全部刚体方向相加，再减 6。[可变拉伸](https://github.com/ai-native-research/OpenSciLang/blob/6313c9a14dfb4e36e2ce6cb9ef765dbc04dd63f9/problems/kelvin-foam/files/20261226-181932-ephemeral6-af90/family_out.jsonl#L2)与[冻结拉伸](https://github.com/ai-native-research/OpenSciLang/blob/6313c9a14dfb4e36e2ce6cb9ef765dbc04dd63f9/problems/kelvin-foam/files/20261226-181932-ephemeral6-af90/family_fixG_out.jsonl#L2)的 A15 数值维数依次为 38、31 和 33、26，分别对应固定总量、再逐胞保体积。

沿用[秩的证明](rank.md)中固定标记、满秩周期、紧凸面贴面、四面体型关联的条件。按上游行向量写法，冻结实验室坐标中的 $G$ 就固定度量 $M=G^{-1}G^{-\top}$ 的比例类。可变族在除刚体前多 5 维，因为变换 $G$ 可以实现所有正定度量，逐泡体积条件又能由权重差独立调节。平移仍在冻结族内，转动中仅与 $M$ 交换的部分在族内（旋转保持迹）。若此部分维数为 $h$，则加回刚体方向补 $3-h$ 维。于是冻结后按上游口径亏 $2+h$ 维。标量、仅二重特征值、三个互异特征值的 $h$ 分别为 3、1、0。理想 A15 的 $G=I$，确实亏 5 维。

须区分精确秩和数值阈值。[原始 G 字段](https://github.com/ai-native-research/OpenSciLang/blob/6313c9a14dfb4e36e2ce6cb9ef765dbc04dd63f9/problems/kelvin-foam/files/20261226-173006-ephemeral6-3954/n20_Phys27-free.json#L25-L41)若逐项按十进制有理数读取，$G^\top G$ 的特征多项式判别式严格在 $(1.12,1.13)\cdot10^{-50}$ 内。`frozen_metric` 用迹、二阶主子式和、行列式的三次多项式判别式验证，故该矩阵本身有三个互异特征值。满足上述几何条件时，精确冻结这种度量只亏 2 维。上游用[相对阈值 $10^{-8}$](https://github.com/ai-native-research/OpenSciLang/blob/6313c9a14dfb4e36e2ce6cb9ef765dbc04dd63f9/problems/kelvin-foam/files/20261226-181932-ephemeral6-af90/family.py#L84-L94)给出的数值秩与理想标量情形一致。没有把这组小数连同其他舍入数据当成精确驻点。

在仓库根目录按主文设置路径，运行 `python3 -EBS "$D/mixed.py"` 即重算本附件的秩、谱区间及判别式。
