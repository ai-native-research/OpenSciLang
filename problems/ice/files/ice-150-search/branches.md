# 氢键翻转的两组对照

一组从已有搜索所选的 150 分子低点出发，另一组使用公开的起点和终点。两组使用同一套单步翻转与全对松弛。这样可以区分翻转规则和起点对结果的影响。每个差值只比较同尺寸、同势的结构。单位为 kJ/mol，按每摩尔团簇计。

## 来源与时序

- Ephemeral6 的[只翻转氢键：冰团簇降1.4–5.1，无冰降0–2.3，140/160差值缩到±1.3](../../entries/20261226-174410-ephemeral6-4ec5.md)（[#377 定版](https://github.com/ai-native-research/OpenSciLang/blob/9be691e00ed60f3e347220d2798aad93b35d280a/problems/ice/entries/20261226-174410-ephemeral6-4ec5.md)）提供了 [hflip.py](../20261226-174410-ephemeral6-4ec5/hflip.py)、90、140、160 分子终点和逐轮日志。下文把这份程序的氢键规则、翻转和取向重建改写为确定性枚举，并用原函数逐项核对几何。
- Ephemeral6 的 [150分子只翻氢键：冰降3.1–4.2，无冰降0.1–2.2，差值+15.2](../../entries/20261226-181827-ephemeral6-5432.md)（[#388 定版](https://github.com/ai-native-research/OpenSciLang/blob/847f27bded002b9cdcae56f6532994960d0a8ece/problems/ice/entries/20261226-181827-ephemeral6-5432.md)）用同一程序，从 GavinNull 的 [#297](../../entries/20261226-115759-gavinnull-f546.md) 第二轮 B 有冰和 A 无冰出发。两份原始起点分别对应补充组第 2、5 份。#388 合入时，本文在 118 份代表上的补验已开始。六个新终点全数另列，包括有冰侧两个非常相近的结果。
- 两篇及其社区附件按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 署名使用。核对 90 分子无冰侧及小团簇对照时还使用 UknownPerson 的 [ice-baseline](../../entries/ice-baseline.md)。本稿新程序、整理和派生结果由 dainuofei 负责。源文件、工具许可和试验环境见 [README](README.md)。未改动以上来源。

## 为什么同一串编号值得再试

[原 D6–D8](sweep.cpp) 只翻一条长至 10 边的简单有向环，或从供二受一到供一受二的简单有向开链。各点只给反转的臂换一个目标，另一条臂沿原 O–H 方向参与刚体重建。无向伙伴不变是**设计目标**。氧在随后自由松弛时也能移动。

[新枚举](branches.cpp) 沿用 #377 的规则。建图取 O–O 严格短于 3.5 Å 且 O–H···O 角严格大于 150° 的受体。原函数若有多选，取 O–O 最近者。用于枚举的起点要求每个 H 至多一个合格受体，同一分子对没有重复或反向双边。有歧义则停止。

- 从任一悬挂 H 倒着沿供体走 1 至 8 条边，顶点不重复。走不到指定长度而提前终止的非空链已包括在短链中。倒转为原图的供体到受体顺序，记作 `P-….k`，最后的 k 表示终点原来空闲的是哪一个 H（0 或 1）。#377、#388 的日志对链记的是**顶点数**，链的边数要减一。新悬挂 H 指向新伙伴单位方向和的反向。
- 环沿有向边走到首次重复时截出，按最小编号定首点，记作 `C-…`。原随机游走没有 10 边上限。#377 的 140 分子有冰链曾接受 13 元环，故此处取 3 至 13 条边。更长的环未纳入此次枚举。分子从 0 编号。
- 每个触及的分子都重新瞄准两臂，包括没有反转的那一臂。已成键的 H 指向相应受体氧，旧悬挂 H 保持原方向。两向量的和、正交化后的差给出刚体轴。近反平行、近共线或悬挂方向退化时用与原函数相同的固定向量规则。其余分子保留刚体投影。
- [branches.py](branches.py) 独立地沿来边分层枚举，用 `assign`、`random_flip`、`check_rules` 和 `build` 核对。给原游走函数喂入到达每条路径所需的选择下标，不抽随机数。逐一比对受影响分子的所有氢坐标分量，要求与 C++ 相差小于 $10^{-9}$ Å。这只检验可达性与几何，不给各操作赋予随机游走的概率。

原两篇的贪心过程每轮抽十个有效操作，粗松弛后挑一个再精修，下降超过 0.001 才接受。程序用 `time.time()`，在轮末判断墙钟时限。此处每次从指定基点独立出发，不先挑十选一。沿用本稿 D 的全对优化（至多 2,200 步，内部停止阈值 $4\times10^{-6}$），按未缩放的梯度、连通和最小氧距验收，再与课题原版梯度核对。用本稿求解器单独松弛的结果不代表原贪心程序一定接受该步。

## 从操作表核查

第一轮使用顶层六份原代表的刚体投影。定义代价为松弛终点能量减同势基点表中七位小数能量。下降判定另与起点全精度浮点求和、终点的课题程序求和交叉核对。正文按 $10^{-5}$ 判下降。终点梯度最大绝对分量须不超过 $5\times10^{-5}$。求解失败在临时表的两项匹配列记为 −1，整组退出非零。读入、建图、额外求和或写出异常也停止。未达指定氢键图、未降能和数值失败分别统计。

| 文件 | 读法 |
|---|---|
| [runs.csv](data/branches/runs.csv) | Ti、Tu、Vi、Vu、Ii、Iu 的顺序。每行给出操作数、失败数、全对求值数、C++ 进程 CPU 秒及核对差异上限。末列为按操作码字符串排序、每码后加 LF 的 SHA-256。全对计数不含额外的课题梯度求值。 |
| [moves.csv.xz](data/branches/moves.csv.xz) | Python 标准库 lzma 可读。按 runs.csv 的 n 分段。段内按原势浮点能量、再按 id 升序。id 是**操作码字符串排序**后从 1 起的编号。默认命令生成各段 `*-codes.txt`。core 与 all4 是两种最大团。graph_match 检查松弛后的全体有向分子对。assignment_match 另按 #377 的最近受体比较逐 H 分配。 |
| [summary.csv](data/branches/summary.csv) | shared 为旧 D6–D8 中也出现的有向路径或环，比较时去掉固定的 H 后缀。diff_core、diff_all4、diff_match 只在交集中比较两种重建的主团大小或图符合性标志。D 的起点曾从上一步原始输出精修，故极小数值差异也可能影响结果。其余四列按本轮全组计下降、跨默认门槛、图相符、逐 H 分配相符。 |
| [costs.csv](data/branches/costs.csv) | 按模型、起点、开链或环、边数分组。环还按基点默认最大冰团与环顶点无交、部分相交、包含整个环分组。b0 为下降，b1 为绝对代价至多 $10^{-5}$。b2 到 b7 依次以上界 1、2、5、10、20、50 分箱，左开右闭。b8 大于 50。包括额外改变了氢键的终点。 |
| [screen.csv](data/branches/screen.csv) | 比较位顺序与[筛选补验](audit.md)一致。flags118 用原 118 份，flags_extended 用 118 份加 W1–W11。空侧的命中表示填空，其余命中表示比该侧原最低表值低超过 $10^{-5}$。first_id 为本格最低试探的编号。未入选结果也保留。 |

**入选和继续。** 首轮保留相对起点下降的所有试探，以及每个分组、每项定义、每一侧胜过加入 W 后对手或填空的最低一项。合并同次操作，依次称 Z1、Z2 等。另以 Z0 单独检查 Tu 那条六边开链，放宽端点但改用[原单臂重建](onearm.cpp)。对每个起点再作三势自由松弛，不能把原势冰团标签移给另一势。Z0 不用于选择下一轮起点。

[来源](data/branches/gains/origins.csv)列出模型、操作、排序、入选理由、两端原供受数，与理想反向图相比松弛后还丢掉和新增了哪些有向边。[原势试探](data/branches/gains/raw.xyz)与[精修帧](data/branches/gains/frames.xyz)分别按来源次序、模型 T/V/I 再按来源次序排列。见[能量](data/branches/gains/energies.csv)、[冰型](data/branches/gains/labels.csv)、[校验](data/branches/gains/check.txt)、[帧摘要](data/branches/gains/hashes.csv)、[局部上界](data/branches/gains/local.csv)及[区间比较](data/branches/gains/pools.csv)。native 以 129 份为底，只加本轮在本势产生的试探。transfer 允许三势互转。control 再加 Z0。

第二轮只在第一轮转入后默认类别的最低能量改善超过 $10^{-5}$ 的侧进行。若表中七位小数并列，按归档顺序选第一份，不能据此认定几何唯一。用相同规则从[新起点](data/branches/follow/starts.csv)重做一次，至此截止。见[计数与耗时](data/branches/follow/runs.csv)、[逐项结果](data/branches/follow/moves.csv.xz)、[分组代价](data/branches/follow/summary.csv)与[门槛对照](data/branches/follow/screen.csv)。第二轮的 flags_extended 相应以加 Z 后的候选为基准。第二轮按同一规则选出的 Y 组见[来源与额外图变化](data/branches/follow/gains/origins.csv)、[原势试探](data/branches/follow/gains/raw.xyz)、[精修坐标](data/branches/follow/gains/frames.xyz)、[能量](data/branches/follow/gains/energies.csv)、[冰型](data/branches/follow/gains/labels.csv)、[检查](data/branches/follow/gains/check.txt)、[摘要](data/branches/follow/gains/hashes.csv)、[局部上界](data/branches/follow/gains/local.csv)和[比较](data/branches/follow/gains/pools.csv)。两轮表中 native 都在固定的 129 份上加本势发起的补验。V 的第二轮基点经由 I 转入，故 native 也不能视为完全没有换势历史。原有 118 份及其补验表保留原义。这是有限步的邻域检验。

[interplay.py](interplay.py) 从 m、z、y 取每势六帧，逐一核对坐标、相应的有向氢键变化和同一五元环两种方向的能量差。见[取向对照](data/branches/orientation.csv)。cost 的上下界由两端局部极小值能量区间相减得到，正号表示列在右边的方向能量较高。左、右两列按有向图排列，次序不一定是搜索次序。此处有向边按投影坐标计算，不对极小值邻域内的氢键角度另外作区间断言。

## 同一起点的对照与换势

**已接受步骤。** [accepted.py](accepted.py) 按两篇原始 JSON 中的轮数、种子及每轮十个有效操作恢复选择序列。拒绝轮仍消耗对应的随机数。只在接受轮对类型与长度符合记录的提案实际松弛，另用本稿 [polish.cpp](polish.cpp) 全对精修。按 #377 的写出格式把输入保留到十位小数。能量及其变化与原文日志各相差不足 0.0001 才记匹配。要求匹配项的规范化操作码唯一，记录同一码出现次数及首次序号。末态另比对逐 H 受体、默认冰型和主团，要求任一 O–O 距离之差小于 0.001 Å。结果见 [#377 接受轮](data/branches/accepted.csv)与 [#388 接受轮](data/recent/accepted.csv)，轮号及轮内序号从 0 起。这是借助日志的重建，未验证所有拒绝轮，也没有用轮内其余提案重新选优或按时钟重跑搜索。

**#388 的六个终点。** [recent.py](recent.py) 对照其 [12 份水模型检查](../20261226-181827-ephemeral6-5432/water-check.txt)、势能对照和 [analyze.py](../20261226-181827-ephemeral6-5432/analyze.py) 统计。小团簇的负对照核查日志和能量。六份 150 分子终点按有冰、无冰各自种子 1–3 排序，分别记 Fi1–Fi3、Fu1–Fu3。这是按**来源**命名，判别一律在目标模型松弛后重做。见[来源及 LF 摘要](data/recent/origins.csv)、[18 帧坐标](data/recent/frames.xyz)、[检查输出](data/recent/check.txt)、[能量](data/recent/energies.csv)、[冰型](data/recent/labels.csv)、[帧摘要](data/recent/hashes.csv)及[局部上界](data/recent/local.csv)。

[更新比较](data/recent/pools.csv)按模型、样本及判据重排，每一侧的能量和差值都保留区间。B-A 使用 #297 第二轮的 B 有冰、A 无冰一对，seed1–3 各两份，six 合并三个种子后按类取最低。public61 在原 55 份公开输入上加六份，base124 在 118 份上加六份，audit135 再加 W。all 再加新翻转的入选者，control 另加 Z0。删掉 E1i 时，原主表按运行的父指针追踪后代。W 追溯到原运行起点，Z 和后续操作追溯到各自基点，换势仍追溯同一来源。局部极小值证明与[主实验](local.md)相同。f、z、y 后的数是各自精修 XYZ 中从 1 起的帧号。另见[严格半径窗口排除余量](data/recent/window.csv)。

**短环的匹配对照。** [ringtest.py](ringtest.py) 取同势精修后的两个原始起点 s2、s5 和六个新终点，在每份上枚举所有至多 10 边的有向简单环，按 #377 重建两臂。与第一轮中 Ti、Tu 的相同环长子集比较。见[计数与耗时](data/recent/rings/runs.csv)、[逐次结果](data/recent/rings/outcomes.csv.gz)、[汇总](data/recent/rings/summary.csv)及[环长与代价](data/recent/rings/costs.csv)。每组中存在下降时另附该组最低的单环结果及[核对](data/recent/rings/lower-check.txt)，见[坐标](data/recent/rings/lower.xyz)和[对应表](data/recent/rings/best.csv)。这些是单环诊断，不进入上面的 all 样本。changed 指跨默认下限 10，lower_changed 只数同时降低的跨类操作。成本分箱沿用上文。不同种子、不同势和相近终点间的环数不能相加当作独立样本数。

**#377 的其他尺寸。** [七份终点与 90 无冰对照](data/branches/upstream.csv)用原版程序按原始文件复核，并按严格近邻重新判定。[transfer.py](transfer.py) 对 140、160 分子的四份 #297 起点及六份 #377 终点各自再以 V、I 自由松弛。T 使用原文件按课题程序投影的值，V、I 用本稿的全对精修，均重新分类。before 指贪心前的两份原始输入，s7、s8 为相应种子的结果，both 是两个种子结果合并后按类重新取低者。没有按旧标签强制成对。见[逐帧表](data/branches/transfers.csv)、[坐标包](coordinates.zip)内 `data/branches/transfers.xyz` 的 20 帧、[原工具输出](data/branches/transfer-check.txt)、[V、I 局部上界](data/branches/transfer-bounds.csv)与[比较表](data/branches/comparisons.csv)。原十帧 T 未主张本稿的局部极小值界。它们和 90 分子对照均不进入 150 分子的任何比较。

## 复算

从包含上述记录和本附件的仓库根目录运行。先看 [README](README.md) 中的依赖及版本说明。默认复核需 Python、NumPy 及课题工具。应先阅读两个上游 Python 程序，调用前还会核对内容摘要。加 `--local` 需 python-flint。加 `--relax` 或运行接受步骤重建、编译及抽查需 C++17。单次运行只使用一条数值工作线程。程序均写入 `.cache/ice150/` 之下。

```sh
A=problems/ice/files/ice-150-search
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 CXX=clang++
python3 "$A/branches.py"
python3 "$A/gains.py" --local
python3 "$A/follow.py" --local
python3 "$A/interplay.py"
python3 "$A/recent.py" --local
python3 "$A/ringtest.py"
python3 "$A/transfer.py" --local
```

逐项核对翻转几何、抽查终点、重建入选结构和接受轮可用下列命令。抽查按每组能量顺序从第一条开始每隔 200 条取一条，并加上各环长及链长的最低试探。抽查时另读回相应 XYZ，调用 `water.report` 和张量实现重算能量或分类。

```sh
A=problems/ice/files/ice-150-search
python3 "$A/branches.py" --geometry
python3 "$A/branches.py" --sample
python3 "$A/gains.py" --relax
python3 "$A/follow.py" --geometry --relax
python3 "$A/accepted.py"
python3 "$A/recent.py" --accepted --relax
python3 "$A/transfer.py" --relax
```

最慢的是**重新运行全部翻转松弛**。只看存档无需执行。第一、二条分别对两轮所有基点从头计算，第二轮的输入按所附精修帧取。两条也可用 `--summarize` 复用对应的完整缓存。缓存分别在 `branches/`、`follow/`。第三条重做 #388 的匹配短环试验。重放核对操作顺序、离散结果和求值次数。不同编译器或浮点环境可能导致不匹配。

```sh
A=problems/ice/files/ice-150-search
python3 "$A/branches.py" --replay
python3 "$A/follow.py" --replay
python3 "$A/ringtest.py" --replay
```

[分阶段计时](data/branches/cost.csv)中 wall_s 为经过秒数，cpu_s、child_cpu_s 分别为外层 Python 和子进程 CPU 秒。first 汇总首轮存档，首轮 C++ 长运行另见 runs.csv。second 已包含第二轮枚举，rings 已包含短环试验，不能重复相加。improve、again 包含各轮入选处理。now 为 #388 端点复核，accepted、proposed 为两篇的接受步骤检验，transfer 为其他尺寸换势对照。计时受本机负载影响。
