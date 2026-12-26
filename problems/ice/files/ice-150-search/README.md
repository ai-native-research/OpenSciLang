# 150 分子候选的来源与复算

本文及自写程序和派生数据由 dainuofei 提供，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 使用。以下命令均从仓库根目录执行。脚本只用本地数据，输出在 `.cache/ice150/`，请先审阅，按顺序运行。

**核对入口。** [143 份的删组分析](subsets.md)给出父结构图、按区间判定关键输入的方法和任意子集的排序核查。只想重算默认排序，可直接执行下文 `rank.py --updated`。全部局部证明另见[区间检验](local.md)。数据筛选过程见[未入选者](audit.md)和[后续翻转](branches.md)。

用课题自带的程序就能核对顶层九个代表，只需 Python 标准库。

```sh
python3 problems/ice/tools/water.py check problems/ice/files/ice-150-search/*.xyz
```

每种模型在顶层有三份 XYZ。`-n150-i` 为有冰代表，`-n150-u` 为基准样本的无冰代表，`-n150-flip-u` 为两轮补验后的无冰代表。有冰侧没有更低的入选者。核对基准取前两份，核对更新结果取第一和第三份。每次都只比较同一势。见[原检查](data/check.txt)和[新增检查](data/branches/new-check.txt)。

m、s、l 三组合计每种势 118 份，其中后两组分别加了 18、14 份。公开输入从 m、s、l 的 55 份增加到再计 f 的 61 份。更新样本将这 118 份、f、w、z 中除 Z0 外的五份、y 的 3 份合计为 143 份。每组都保留重复收敛的结果。

| 组别 | 每种势的输入 | 三势帧数 | 文件 |
|---|---:|---:|---|
| m 主实验 | 27 份公开 + 59 份入选 | 258 | 包内 `data/frames.xyz` |
| s 补充 | 14 份 #297 + 4 份续搜 | 54 | 包内 `data/extra/frames.xyz` |
| l 后补 | 14 份 Ephemeral6 | 42 | 包内 `data/late/frames.xyz` |
| w 筛选补验 | [9 份及 2 份抽查](data/audit/selection.csv) | 33 | 包内 `data/audit/frames.xyz` |
| f 后补公开输入 | 6 份 #388 | 18 | [三势精修](data/recent/frames.xyz) |
| z 第一轮反转 | 5 份及单臂对照 Z0 | 18 | [三势精修](data/branches/gains/frames.xyz) |
| y 第二轮反转 | 3 份 | 9 | [三势精修](data/branches/follow/gains/frames.xyz) |

[coordinates.zip](coordinates.zip) 使用标准 DEFLATE，无损保存 [清单](data/packed.csv) 中的相对文件名、坐标及注释的原字节。包含 m、s、l、w 四份 `frames.xyz` 及 140、160 分子对照 `data/branches/transfers.xyz`，坐标小数位数未变。其余输入、59 份原搜索输出和顶层九帧仍为单独的 XYZ。直接用 [sources.py](sources.py) 校验大小与 SHA-256 并提取，或由各脚本按需处理。历史检查输出和来源表使用归档时的逻辑路径，程序比对检查输出时仅归一化解包路径前缀。后补检查保留当时的 `.cache/ice150/late/` 前缀。

```sh
A=problems/ice/files/ice-150-search
python3 "$A/sources.py"
U=.cache/ice150/unpacked
python3 problems/ice/tools/water.py check "$U/data/extra/frames.xyz" "$U/data/late/frames.xyz"
python3 problems/ice/tools/water.py check "$U/data/frames.xyz" "$A/data/audit/raw.xyz" "$U/data/audit/frames.xyz"
```

[rank.py](rank.py) 仅依赖标准库和 `water.py`，不读取能量表、XYZ 注释中的能量或搜索给出的冰核标签。按模型顺序 T、V、I 及各组内的固定顺序取输入，每组排在前面的公开坐标数见上表。逐帧用 `water.report` 检查几何与松弛情况，重算能量并按氧坐标分类。m、s、l 后面是各文件内从 1 起算的帧号。取未按七位小数舍入的能量，一侧为空时差值记为短横线。默认只比较原来的 41 与 104 份。加 `--include-late` 比较 55 与 118 份，直接读取存档，不用先重新优化。加 `--updated` 比较更新的公开组与入选组，在 118 份之外加入 w、f、z、y 的 XYZ，跳过 z 组每势的最后一帧 Z0。遇到能量相差不超过 0.000001 的候选时保留先读到的代表。这条快速路径只使用默认近邻，精确比较与区间重叠另见[更新表](data/recent/pools.csv)。

```sh
python3 problems/ice/files/ice-150-search/rank.py
python3 problems/ice/files/ice-150-search/rank.py --include-late
python3 problems/ice/files/ice-150-search/rank.py --include-late --threshold 20
python3 problems/ice/files/ice-150-search/rank.py --updated
```

## 来源、署名与许可

| 署名 | 记录 | 本文使用范围 |
|---|---|---|
| UknownPerson | [How many water molecules make the first piece of ice, and what decides it?](../../entries/ice.md) | 课题判据、模型及检查要求 |
| UknownPerson | [From which number of molecules do clusters with ice have the lower energy?](../../entries/ice-range.md) | 上级尺寸问题 |
| UknownPerson | [First comparison in four water models: clusters without ice are lower up to 123 molecules, clusters with ice from 175](../../entries/ice-baseline.md) | 150 分子八份、其他尺寸的初选及 20 分子核对坐标 |
| GavinNull | [TIP4P 类能量和冰核可重现；换模型松弛使 150 分子差值增大 11–13 kJ/mol](../../entries/ice-baseline-tip4p-check.md) | 交叉松弛坐标、第一对 175 分子父坐标及另一实现 recheck.py |
| dainuofei | [三种 TIP4P 模型的参数范围内，50 个固定结构的两类最低能量次序不变](../../entries/ice-charge-window.md) | 四份改电荷起点、区间程序 bank.py 和 cores.py |
| GavinNull | [谐振动使 90 个分子的冰劣势在 150 K 减小 40–51%，但不足以让冰占优](../../entries/20261226-112844-gavinnull-7592.md) | 说明其他尺寸和极小值的自由能修正不能直接移用 |
| GavinNull | [TIP4P 140–170 个分子：有冰 − 无冰的符号随搜索、起点和冰的标准而变](../../entries/20261226-115759-gavinnull-f546.md) | #297 的 14 份输入、两轮对照和续搜起点 |
| GavinNull | [175 分子无冰团簇降低 19.9 kJ/mol，TIP4P 中冰的优势缩小到 26.8](../../entries/20261226-124301-gavinnull-c2b0.md) | #264 的 9 份输入及第二对 175 分子父坐标 |
| GavinNull | [独立复算确认 50 个固定结构的次序不变，临界电荷和松弛结果可重现](../../entries/20261226-131407-gavinnull-1930.md) | 改电荷研究的独立核对范围 |
| GavinNull | [MB-pol 中只算一体和两体时无冰团簇处处更低，冰从 150 分子起靠多体项占优](../../entries/20261226-151717-gavinnull-bf6c.md) | #313 的固定结构能量分解，仅作对照 |
| Ephemeral6 | [21 个结构全部重现：175 个分子冰的优势 26.82，150 个分子无冰低 25.12](../../entries/20261226-151936-ephemeral6-1e91.md) | #264 的后续复核，仅作对照 |
| Ephemeral6 | [独立重算谐振子自由能：90 个分子冰的劣势在 150 K 减小 40–51%，仍不占优](../../entries/20261226-152059-ephemeral6-6d16.md) | 90 分子谐振子差值的独立核对范围 |
| Ephemeral6 | [独立重做 72 次换模型松弛：终点相同，150 分子差值 +16.70 和 +23.21 成立](../../entries/20261226-161604-ephemeral6-a5b6.md) | 后补 8 + 6 份坐标，重松弛后检验冗余性 |
| Ephemeral6 | [只翻转氢键：冰团簇降1.4–5.1，无冰降0–2.3，140/160差值缩到±1.3](../../entries/20261226-174410-ephemeral6-4ec5.md) | #377 的七帧、翻转和重建规则、短环问题 |
| Ephemeral6 | [150分子只翻氢键：冰降3.1–4.2，无冰降0.1–2.2，差值+15.2](../../entries/20261226-181827-ephemeral6-5432.md) | #388 的 6 份 150 分子终点、日志、对照和统计程序 |

记录及其社区附件按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 署名。作者、题名及原记录见上表。#297 的输入按原字节串接，因打包、换序、重新投影、裁切、氢键反转、局部松弛、重编码或分类得到的结果由本文作者负责。后补记录中的原始 XYZ 只读，所附 l 帧是本次重算的终点。未提交初稿创建于 2026-12-26 12:51:43 UTC。#313 等后续记录及 #377 合入后，扩写稿于同日 18:19:05 UTC 用工具按原编号重新创建。初稿的搜索轨迹、补入 14 份公开起点的证据及 104、118 两种样本均保留。#377 的翻转规则据其 [hflip.py](../20261226-174410-ephemeral6-4ec5/hflip.py) 改写为确定性枚举，另用原程序核对几何。#388 在扩写过程中合入，其记录创建于同日 18:18:27 UTC。六帧来源保留，复算用坐标另存。最终整合时于 19:45:52 UTC 用同一编号创建正式草稿，再加入从坐标重算的子集分析。其余版本关系见正文。

[water.py](../../tools/water.py) 和 [search.cpp](../../tools/search.cpp) 属于 OpenSciLang 仓库工具，保留 [Apache 2.0](../../../../LICENSE) 与 [NOTICE](../../../../NOTICE)。直接使用原程序，S 轨迹的固定步数副本仅在缓存中生成并标明变动。本文没有为工具重新授权。第三方材料保留原许可。20 分子对照逐字节取自 UknownPerson 的 [n20.xyz](../ice-baseline/n20.xyz)，参考数值来自 Wales 与 Hodges 的 [Cambridge Cluster Database](https://www-wales.ch.cam.ac.uk/~wales/CCD/TIP4P-water.html)。

模型文献依次为 Jorgensen 等的 [TIP4P](https://doi.org/10.1063/1.445869)、Abascal 与 Vega 的 [TIP4P/2005](https://doi.org/10.1063/1.2121687)、Abascal 等的 [TIP4P/Ice](https://doi.org/10.1063/1.1931662)。几何与参数按课题程序实现，静电前因子为 1389.3526，气体常数为 0.00831446262，kcal 转 kJ 乘 4.184。这些换算位数来自工具。冰型参考 Nguyen 与 Molinero 的 [CHILL+](https://doi.org/10.1021/jp510289t)。默认和严格两种具体实现分别按课题 `water.py` 与 GavinNull 的 [recheck.py](../ice-baseline-tip4p-check/recheck.py)，均只计 Ih、Ic。

本地基线为 [1664697f 的冰课题](https://github.com/ai-native-research/OpenSciLang/tree/1664697f65b92cb82e5f91dc432e388d8a1156f8/problems/ice)。主实验验证程序按摘要检查这个版本的 [water.py](../../tools/water.py) 与 [search.cpp](../../tools/search.cpp)。搜索期间新增了 GavinNull 的记录，主实验公开对照补至 [d93931cf](https://github.com/ai-native-research/OpenSciLang/tree/d93931cf7e494a4a4145eed8068485c9dcdb2675/problems/ice)。此时两个工具未变。完整复算可用 [含 #297、#313、后补记录、#377 及 #388 的版本](https://github.com/ai-native-research/OpenSciLang/tree/c4d53b91507971af81575ee58cd0152954a3a934/problems/ice) 加上本稿。

- UknownPerson 的 [ice-baseline](../../entries/ice-baseline.md) 提供 `b-` 开头的 8 帧，含两个 MB-pol 起点。刚体投影保留氧位置，把两条 O–H 单位方向的和、差分别归一化后确定分子取向。本次没有计算 MB-pol 能量。
- GavinNull 的 [ice-baseline-tip4p-check](../../entries/ice-baseline-tip4p-check.md) 提供 `x-` 开头的 6 帧。两个初始搜索系列中，A 指 `b-tip4p-n150` 和 `b-tip4p-n150-ice`，B 指 `x-tip4p-n150-from-tip4p-ice` 和 `x-tip4p-n150-ice-from-tip4p-ice`。按文件名定位结构，能量一律从坐标算。
- dainuofei 的 [ice-charge-window](../../entries/ice-charge-window.md) 提供 `q43` 到 `q46`。四帧是其 `xyz/relaxed.xyz` 中 150 分子改变氢电荷后的松弛终点。原库 `xyz/inputs.xyz` 的 150 分子坐标已逐帧包含在前两项。其扩充库另两帧为 200 分子，即 `xyz/relaxed.xyz` 第 12 和 13 帧。受限对照 `xyz/controls.xyz` 也是 200 分子。
- GavinNull 在 [#264](https://github.com/ai-native-research/OpenSciLang/pull/264) 合入的[新搜索](../../entries/20261226-124301-gavinnull-c2b0.md) 提供 `g-` 开头的 9 帧。逐帧按原子数筛选，未把文件名中含 `from-n150` 的 175 分子结构误计入。H11 直接从其 150 分子的 TIP4P 两侧最优结构出发，E2 用同一作者新发表的 175 分子两侧起点。若旧副本缺少 #264，可把环境变量 `ICE150_GAVIN_DIR` 指向同一份上游附件目录，只需其中的 XYZ 文件。
- 供裁切的四个 175 分子起点在筛查时用 TIP4P 重新松弛。[parents.xyz](data/parents.xyz) 按 E1i、E1u、E2i、E2u 排列，见 [water.py 核对输出](data/parents-check.txt)。实际裁切从 GavinNull 公开的原坐标开始，重松弛版只作对照。
- 来源表 [inputs.csv](data/inputs.csv) 的路径相对于 `problems/ice/files/`，帧号从 1 开始。最后四行 before_cut 只记录裁切之前的 175 分子起点，其余为 150 分子。摘要按 UTF-8、LF 换行、含末尾换行的一帧计算。自行生成的 `raw/` 文件保留每次搜索的入选终点，文件名对应 [runs.csv](runs.csv) 的 products。保留全部 59 份入选起点，包括重复终点。原实验没有保存所有中间提案。

## 运行

需要 Python 3.10 或更新、NumPy 和本地支持 C++17 的 C++ 编译器。直接复算存档仅需 Python 和 NumPy。区间复核另需 python-flint，详见下文。原实验实测 macOS arm64、Python 3.12.16、NumPy 2.5.5、Apple clang 21。本次补验另用 NumPy 2.2.6、SciPy 1.15.3 和 python-flint 0.9.0。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 CXX=clang++
A=problems/ice/files/ice-150-search
python3 "$A/verify.py"
python3 "$A/verify.py" --relax
python3 "$A/search.py" D1i
```

- 第一条 Python 命令以 `data/frames.xyz` 的每帧坐标为输入。检查几何、能量、六分量梯度、冰核成员、分类改变、最低者和刚体曲率。逐帧对照表见 [energies.csv](data/energies.csv) 和 [labels.csv](data/labels.csv)。另外调用原版 `water.py check`，对照 [check.txt](data/check.txt)。
- 第二条从旧文件及 `raw/` 重新生成全部局部松弛。用 [polish.cpp](polish.cpp) 按三个标准模型分别精修，不用近场近似，不限制冰核，不沿用另一个模型的终点。每次对水分子的 3 个平移、绕氧的 3 个转动分量检查最大绝对导数。优化内部转角变量乘 1.35，停止阈值为该组变量的最大梯度分量低于 0.000001 或 2000 步。输出前检查原单位下的最大分量小于 0.000005，以 12 位小数写出 Å 坐标，再用 Python 投影和重算。不同平台最后几位可有差异。
- 第三条只重做指定的搜索。例如 `python3 "$A/search.py" --historical --chain E1i H7i H9i H13i` 从头检验较大冰核的来路。可把 `D1i` 换成 [runs.csv](runs.csv) 的一个或多个 id。`all` 按表逐行重做，耗时较长。默认每行以归档起点独立运行。加 `--chain` 时，若起点是本次已经重做的另一步的结果，后续直接使用重做的结果，逐份比较能量、冰核和字节是否相同。种子、试验次序、编译器、标准库随机数实现和浮点优化都能影响长轨迹。脚本报告轨迹偏离，核对给定终点请用前两条命令。

另可运行 `python3 "$A/screen.py"` 复查选题。初选时对 123、150、175、200 分子分别取 8、18、18、107 帧。补入 #264 后增至 8、27、30、107 帧。用与正式对照相同的程序在三种势下重新松弛，保留两次选择的最低者及差值排序。分子数和帧号、原文件路径均写进 `.cache/ice150/screen/` 下的三个多帧文件，另有对应的 `water.py check` 输出。该筛选不产生搜索新起点。

在 [runs.csv](runs.csv) 中，H16i 和 H17u 分别带来最后一组低点的有冰、无冰起点。下面两条命令可分别从 GavinNull 的两份公开 175 分子坐标重建每侧的后续来源。只复现单段请去掉 `--chain` 并选相应 id。对于 D 行，表内全部操作、分类、是否下降和氢键图检查都必须与归档表相同。原表未收录的补验终点另见[筛选补验](audit.md)。下面的长轨迹重放使用历史快算源码。

```sh
A=problems/ice/files/ice-150-search
python3 "$A/search.py" --historical --chain E1i H7i H9i H13i H16i D4i D5i D6i D7i D8i
python3 "$A/search.py" --historical --chain E2u H12u H13u H17u D4u D5u D6u D7u D8u
```

## 搜索细节

模型缩写 T、V、I 依次是 TIP4P、TIP4P/2005、TIP4P/Ice。给出的总能和差值为 kJ/mol 团簇。位移和转动的梯度单位分别是 kJ mol⁻¹ Å⁻¹ 与 kJ mol⁻¹ rad⁻¹。所有相互作用都在不同分子之间。使用仓库的常数和真空边界，不截断验收能量。分子编号从 0 开始，同一帧变换时跟随分子。不同搜索之间编号未必对应。

1. S 行调用 UknownPerson 的 [search.cpp](../../tools/search.cpp)。温度参数是能量尺度 `--temperature 1.55`。两个起点各用 `--minutes 5`，按程序的 CPU 时钟停止。复现脚本在临时副本中仅把时间判断换成已记录的尝试次数，原始文件保持不变。原实验的 S、H、E 和 P 行用 `-std=c++17 -O3 -march=native -ffast-math`。另行逐帧全对精修、取向交换和反转枚举用 `-std=c++17 -O3 -fno-math-errno -ffp-contract=off`。
2. H 行运行 [hop.cpp](hop.cpp)。规则为正表示最大冰团至少达到该数，非正表示至多为其绝对值。温度参数 T 每 1800 次轮换，`t mod 1800` 小于 400、400 到 1299、1300 到 1799 分别用 1.24、1、0.68 倍的 T。距上次更新最佳或重启超过 1800 次就从本轮最佳重新开始。按 `E_new ≤ E_current − T_eff log U` 筛选，U 是均匀随机数。与当前总能相差不足 0.0005 的跳步不接受。搜索只用来找坐标，接受频率没有热力学解释。
3. [moves.h](moves.h) 的六类尝试按 [hops.csv](data/hops.csv) 的 move 从 0 开始，分别为反转定向路径或环、交换相邻两个供体的目标、用空余供受位置搭桥移走再补回表面水、随机补回表面水、邻域扰动、仅作氢键排布退火。按从 0 开始的编号，分配概率为 25%、10%、20%、17%、14%、14%。编号 1 可能改用 0，编号 2 可能改用 3。移位可连做至多 5 次，按单分子相互作用能偏向移走较弱结合的分子。编号 2 至 4 另有 42% 概率先作 36 步以内的预松弛，再作氢键退火。退火调用原工具的 `Network`，补回可调用 `insert`，评分 `Sites.one` 含软化项。随机路径试探用 3.35 Å 内与 O–H 夹角余弦大于 0.8 且夹角最小的伙伴。正式氢键数和 D 行使用下述更严格的定义。
4. [field.h](field.h) 用空间坐标下的受力与力矩，配合有限记忆拟牛顿步、回溯和 Cayley 转动。预筛在每次重建时按氧距分组，近处每对都显式更新，远处分项在四个位点的坐标上用常数加一阶项。第一轮最多 54 步，半径 5.1 Å，每 18 步刷新，能量比接受上限高至少 3 的舍弃。第二轮最多 100 步，半径 6.1 Å，每 25 步刷新，超过或等于上限加 0.2 的舍弃。随后用全对能量判断接受。接近最佳时再全对松弛和重判冰核，保留降低超过 0.00001 的新最佳。普通中间状态没有逐个精修。两轮筛选可能错失好候选。
5. [erode.cpp](erode.cpp) 的 E1i 和 E1u 从 GavinNull 的 [175 有冰](../ice-baseline-tip4p-check/tip4p-n175-ice-from-tip4p-ice.xyz) 和 [175 无冰](../ice-baseline-tip4p-check/tip4p-n175-from-tip4p-ice.xyz) 出发，各 64 次裁到 150。每次取随机方向，按分子相互作用能、在该方向上的投影和 Gumbel 扰动选择移除对象，分 1、5 或 25 个一批。保冰一侧额外降低当前冰核成员被选中的概率。各批次之间预松弛，在每减少 5 个分子或整批删除 25 个后优化氢键网络。最后按两侧的规则和预松弛得分筛选，只有仍可能有竞争力的一部分作全对精修。H7 沿用这两个终点搜索。H8、H9、H10 分别直接使用 T、V、I，都是独立从 H7i 和 H5u 的存档起步。第二批 E2 用 GavinNull 的 [175 有冰](../20261226-124301-gavinnull-c2b0/tip4p-n175-ice.xyz) 和 [175 无冰](../20261226-124301-gavinnull-c2b0/tip4p-n175.xyz) 重做 64 次，H12 沿用 E2。H13 另外从 H9i、H12u 起步，门槛为至少 16 和至多 5。H14 从同一无向氢键图上的两个短环反转结果 D2i-i、D3i-u 起步，用默认限制。H15 至 H17 各自从 H13 的两侧出发，恢复默认冰核限制，分别在 T、V、I 各跑 3 万次。
6. [sweep.cpp](sweep.cpp) 的 D 行对一个给定起点枚举单次反转。用 O–O 严格小于 3.5 Å、O–H···O 严格大于 150° 的有向氢键。若起点一个 H 有多个接受者、同一分子对双向供氢或重复供氢则停止。列出长度不超过给定边数的所有有向简单回路，最小编号为首点，并列出 2 出 1 入至 1 出 2 入的所有有向简单路径。内部点不限制度数。路径终点用空闲 H 指向前一点，起点腾出的方向取原三条邻边单位向量和的反向。其余改动点用原来指向下一点的 H 指向前一点。每点另一条 H 沿原方向作为目标，沿两条目标单位向量的和、差重建等角偏移的刚体。每次都从同一原始极小值另行启动，全部自由度按完整势优化。起点按至多 2,000 步及 0.000001 的梯度阈值精修，反转后至多 2,200 步，梯度阈值为 0.000004。试探终点的原单位最大梯度分量必须不超过 0.00005，各氧间距离至少为 2.3 Å，按严格小于 4 Å 的氧间距连边时全团簇须连通。这个操作只规定启动几何，不强制终点保留任何边。每份 D 表中 C 标回路，P 标开链。lower 为比未改动起点低超过 0.00001，changed 为最大团是否跨过 10，graph_match 为精修后全部有向边是否恰好只反转指定边。采用 [network.py](network.py) 用 `water.bonds` 和另一种遍历顺序独立核对所有操作码，按入选终点复核图变化、分类和改善方向。D 的入选规则是在各自操作表内按默认门槛 10 分侧，能量降低超过 0.000001 才换代表，不要求低于基点。全部原势操作的另一次核对见 [trials.py](trials.py)。

7. D3 沿用 D2 的两个起点，枚举至少两条互不共用顶点的定向简单回路。每条至多 10 条边，合计至多 14 条边。总长上限是在 D2i 最低的两个结果分别出现八元环和六元环后选的。这些环以最小点开头，按分子编号序列的字典序排列，用 `+` 相连。共同反向，不作中间松弛。保留 D2i 两条指定环合并的终点，若恰为入选者，只列一次。只计符合条件的离散启动操作，未穷尽氢键图或连续取向。

8. H17 结束后，把前面入选的每个结构放到 TIP4P 中自由松弛，得到最低的 H16i 和 H17u。D4 沿用 D2 的单环及开链定义。先分别列举两个起点上的全部操作，再从每类新的最低者重复。看到 D4 已有下降后才决定重复，原计划在 TIP4P 中至多试到编号 D7，且受附件总大小约束。实际在 D6 已经双侧无下降。D6u 有一帧在 TIP4P/Ice 中更低。为此分别从当时 V、I 的最低两帧做同样的单次反转枚举 D7 和 D8。循环覆盖的是这组确定的方向重建和局部优化，不涉及所有可能的初始取向。

## 哪些检查在什么时间运行

| 用途 | 实际编译与含义 |
|---|---|
| 原 S、H、E、P 搜索与相应的历史重放 | `-std=c++17 -O3 -march=native -ffast-math`。H、E、P 程序内部的全对求值也在此编译单元中。原始运行表、拒绝数、保存坐标及 CPU 秒只属于这些运行。 |
| 原 D、组合、单列的 polish 和 clamp | `-std=c++17 -O3 -fno-math-errno -ffp-contract=off`。原先有些检查用最大值归约，仍有漏报 NaN 的风险。 |
| 本次带检查的重放和默认编译 | 使用后一组选项。新写的 C++ 单元拒绝 fast-math 和有限数假设。S 使用仓库程序的定步副本，未给其中的每个内部步骤加检查。 |
| 数值及区间复核 | C++ 的 `exactFG` 指全分子对双精度求和。坐标写到小数点后 12 位，能量注释写 10 位。S 的原工具坐标写 8 位、能量注释写 6 位。严格区间的输入为实际写出的十进制坐标，在 Python 中经刚体投影及 Arb 运算另行核验。 |

历史版本的 `max(a,abs(b))` 可跳过 NaN。快速编译还允许编译器假定数值有限。旧 H 在初态只检查类别，精修入选时检查类别和梯度。普通提案通过全对求能后未必精修，不能从保留的坐标反推所有提案都收敛、有效或逐项有限。原 H、P 的 rejected_hop 分别为 4,459 和 1,184，混合了类别不符和近最佳精修未通过。无法从这一栏拆出各原因，更不能把它当成异常数。没有据此推断历史轨迹中实际出现过 NaN。

| 历史尝试 | 提案数 | 过第一轮预筛 | 被接受 | 创新低 |
|---|---:|---:|---:|---:|
| H | 1,213,000 | 538,452 | 394,467 | 392 |
| P | 120,000 | 49,928 | 34,492 | 57 |

未过第一轮包括未能构造操作的情况。接受数包括只经过预松弛及全对求能的中间状态。四组 E 共裁切 256 次，7、7、4、6 次进入最后全对精修，这 24 次都通过旧版验收。未精修的 232 次按预筛或类别排除。E 每组只留最好一份。H、P 每次运行留各自最终纪录。未入选的随机提案没有逐步坐标，无法复算每项的替代分类。

当前 [field.h](field.h) 在 OHH 读入时和求值前检查坐标与刚体状态，检查全对及近似求和的能量、梯度各分量，`maxabs` 在取最大值前逐项查有限性。[clamp.cpp](clamp.cpp) 在将平移分量清零前检查所有分量。H、E 发现非有限值时在标准错误报告提案号或裁切号，以非零状态停止，不能把残留文件当成成功结果。精修未通过的有限结果按类别、梯度、几何的顺序记录首个拒因。D 和组合的求解或终点检查出现数值失败时写 `core=-1`，不参加取优，整组返回非零。重放另查原版梯度等项目，核对出错也返回非零。上游工具内用于提议取向的每个临时量没有逐个插桩。

```sh
A=problems/ice/files/ice-150-search
python3 "$A/guards.py"
```

[guards.py](guards.py) 和 [guard_test.cpp](guard_test.cpp) 在普通编译中从运行时参数注入 NaN 与正负无穷，覆盖最大值、能量、坐标、梯度、力矩及写出，再检查重合分子和八个程序的非法输入。还对 D、组合和 #377 枚举各做一次故障注入。仅在缓存副本的指定反转求解前注入 NaN，要求该行记为失败、无成功记录和入选产物。另检查快速编译被拒绝。Python 端在能量、导数、刚体曲率、特征对及差分误差比较前查有限性，方向二次型用显式收缩。输入坐标相同时，存档 LJ 与静电分项相差须小于 0.0000002，重新松弛时小于 0.00002。m208 的静电项接近第七位小数的舍入分界，见[局部检验](local.md)。

`search.py` 和 `extra.py --search` 默认运行补强后的程序。它们仍与原轨迹比较，出现偏离时会报告，不能用来宣称复现旧数据。要核对历史随机轨迹，须显式加 `--historical`。这会从 [原 field.h](history/field.h.txt)、[原 moves.h](history/moves.h.txt)、[原 hop.cpp](history/hop.cpp.txt) 和 [原 erode.cpp](history/erode.cpp.txt) 校验摘要，在缓存中恢复原编译条件。历史模式不带新增检查，只供复现。程序从未把快速编译本身当作数值验证。D 和组合始终按普通方式编译。

### E1i 的构建对照

本次用旧源码和原快速选项重放 H1u 全部 6,500 次提案和四组 E 各 64 次裁切，五份产物都与归档逐字节一致。H、P 的其余长搜索未在本次重做。另以普通编译运行当前代码，两侧 H1 都只取前 96 次，均没有替代起点。E1i 按原起点、规则、种子 22513 作完整 64 次裁切，这次有 6 次进入并通过最终精修，入选第 47 次，默认主团 21。原快速版本为 7 次进入并通过、第 30 次入选，主团 20。普通编译的这组三次试运行约 7 CPU 秒，没有用这些输出续跑 H7i 或生成正式候选。

再用归档的旧源码、相同的普通编译选项重做这 64 次 E1i 裁切，也有 6 次进入并通过精修，仍选第 47 次，输出和修订程序逐字节一致。在本机这个例子里，仅换编译条件就足以改变轨迹。此对照没有区分具体是哪一个编译选项起了作用，也没有证据把分歧归因于某次异常值。

[build_control.py](build_control.py) 按 [cases.csv](data/guards/cases.csv) 检查[普通版本的三个终点](data/guards/checked.xyz)，顺序为 H1u、H1i、E1i，另见 [water.py 输出](data/guards/check.txt)。当前 E1i 与归档 [E1i](raw/E1i.xyz) 的差异说明不能用默认的 `search.py E1i` 复现原轨迹。该命令完成一次裁切运行后会按归档结果核对，有差异就报错。原档案只用下列最后一条命令的编译方式核对。第三条用缺少新检查的旧源码配普通浮点选项，专用于区分源码和编译条件。跨编译器不保证相同字节。

```sh
A=problems/ice/files/ice-150-search
python3 "$A/build_control.py"
python3 "$A/build_control.py" --repeat
python3 "$A/build_control.py" --former-source
python3 "$A/search.py" --historical H1u E1i E1u E2i E2u
```

## 如何读表

- [runs.csv](runs.csv) 的 steps_or_bound 对 S 和 H 是尝试总数，对 E 是裁切试验数，对 D 是边数上限。D3 的 `10+14` 表示单环和总长的上限。cpu_s 是 C++ 进程时钟，不含编译。best_step 记最终更新最佳的位置，0 表示未改善。表中每行独立编号，各 D 行的一或两份入选坐标共用一次成本。H 行日志摘要 [hops.csv](data/hops.csv) 的 attempts、screened、accepted、records 分别为分配给该类的尝试、通过第一轮能量预筛、接受、新最佳的次数。
- [work.csv](data/work.csv) 是自写 C++ 搜索的计数。n 为尝试或枚举数。failed_sweep 是穷举后梯度、连通性等未通过的数目。rejected_hop 是能量通过后类别不符或入选精修检查失败的总数，restarts 是重启数。refined_cuts 和 kept_cuts 为裁切后进入全对精修和通过检查的数目。exact_calls 含所有全对求值，以及每次远场重建。near_calls 只数近场加一阶远场的求值。空栏表示不适用。
- [坐标包](coordinates.zip)内 `data/frames.xyz` 与 [energies.csv](data/energies.csv) 从 1 逐行对应。模型、起点、阶段、能量、最大绝对梯度分量、氢键数、Ih 和 Ic 数、最大冰团、三种近邻变体、LJ 排斥、LJ 吸引、静电。所有能量列均按同一行的模型。每个入选坐标都试遍三个模型，按终点重分类后才比较。根据各结构势能差超过 0.000001 才更新最低者，数值相同的保留先列的帧。文件中多行代表同一能谷是预期现象。
- [gaps.csv](data/gaps.csv) 按 runs.csv 的阶段累计加入候选，old 为最初 18 帧，recent 再加 #264 的 9 帧。旧集合始终保留。每个阶段的 `G = E_i − E_u`，i 为有冰，u 为无冰。所有入选坐标最后均自由松弛并重分类。中间提案若未入选，便不参加此比较。
- [lineages.csv](data/lineages.csv) 保留全部 27 份公开对照，按 runs.csv 的 start 和 products 从子代逐次追溯，去掉指定裁切试验及所有接续坐标，包括松弛后跨到另一类的结果。没有据此更换起点或重新搜索。用 `python3 "$A/lineages.py"` 从保留 7 位小数的能量表重算，末位可能有舍入差。
- [parts.csv](data/parts.csv) 中固定对照用 `raw/H5u.xyz`、`raw/H7i.xyz` 的坐标，见 [fixed-check.txt](data/fixed-check.txt)。改用其他模型时预期出现 `not relaxed`。relaxed 在每个模型下重松弛这一对。final_T_fixed 用最后两份 TIP4P 最低坐标固定后换参数，final_T_relaxed 用相同来源的原始起点分别在每种势下重新松弛，all 在所有松弛候选里重新选一对。`--relax` 还从最终 T 坐标再换到 V 和 I，要求与从同一原始起点直接松弛相比，能量之差小于 0.00001，最大氧间距离差小于 0.0001 Å，全部冰型、最大团和氢键图相同。E_u 和 E_i 是能量，后三个分项均为有冰减无冰。分项取各自模型的全对求和。
- [sensitivity.csv](data/sensitivity.csv) 对同一批松弛坐标重分组，不重做搜索。core 为默认近邻，threshold 改最大团门槛。r34 和 r36 把最近至多 4 个的截断改为 3.4 和 3.6 Å。all4 用 3.5 Å 内的所有邻居计算方向相关，只对恰有 4 邻居者判型。le5-or-ge16 只比最大团至多 5 与至少 16 的两组，中间全排除。agree 只留下默认判定与三个变体对有无冰给出一致标签的坐标。一侧没有结构时留空。独立实现把单位方向的一阶张量和与三阶张量和分别作内积，再组合出三阶 Legendre 核。默认下逐帧与 `water.ice` 的全部冰型和最大团成员核对。
- [exchange.csv](data/exchange.csv) 和 [exchange.xyz](data/exchange.xyz) 比较 H2i 和 D1i-u 的八元环、H10i 和 D2i-u 的六元环。各模型按同一分子编号在两种氧排列上互换取向。[clamp.cpp](clamp.cpp) 先固定氧、用全对力矩优化取向，再放开全部自由度。[crossover.py](crossover.py) 检查固定时氧坐标未动，束缚力仍显著，释放后另一端点的能量和冰核均重现，并核对有向氢键。cost 相对供给氧排列的起点，单位 kJ/mol。固定氧的 12 帧是 [check.txt](data/check.txt) 中仅有的 `not relaxed`，不能当作自由极小值。
- [joint.csv](data/joint.csv) 的 rings 对照从 H10i、D2i 的两条单环反转及它们同时反转的四种取向出发。path_ring 对照看 H17u、D4u-u、H13u、D5u-u，依次为起点、只反转开链、只反转五元环、两者都反转。后者是在看过 D4u 和 D5u 的结果后选择的。四点分别在三模型下松弛。graph_match 检查相对于各模型的起点，实际氢键方向是否仅反转指定的边。cost 为相对于起点的能量差。excess 为反转两者的代价减去两次单独反转的代价之和，只解释为包含几何响应的有限差分。
- `verify.py --relax` 中的 [network.py](network.py) 另用 Python 从 TIP4P 起点原子坐标，按供氢角确定 H 编号、重建取向并用 `water.write` 保留 10 位小数后重松弛。两组各检查 5 种路线，从起点单独反转任一操作，两个同时反转，以及从两个单独反转的终点分别做另一个操作。每条路线与目标坐标比较能量、刚体导数、所有 O–O 距离、具体有向边、所有冰型和最大团。各能量对应的实际 XYZ 帧号在 row 列，未把单纯的图同构当作同一极小值。
- [stability.csv](data/stability.csv) 给出主实验三势松弛终点的结构和二阶检查。rings4 到 rings6 为无向氢键图中无弦简单环的个数，起点取最小编号且只计一个方向。这里没有再按最短路径筛选“原始环”。`water.py check` 的 Ih 和 Ic 计所有分子，最大连通分量只取其中一团。标签表的 component_sizes 按从大到小列出所有冰团大小。D2A2 计整团中恰供出、接受各两条氢键的分子数，D2A2_core 只计最大冰团中的这些分子。编号用 O、H、H 为一组，从 0 开始。

## 第二个反转例子

D1i 从 H2i 枚举 89 个回路和 712 条指定开链，反转后有 91 个落入无冰类，其中 55 个的有向图恰好只反转指定边。沿 0、34、100、65、75、54、101、16 回到 0 的八元环给出 D1i-u。281 条氢键的无向图与所有氧的最近邻集合均未改变。刚体对齐后，氧的均方根位移为 0.0826 Å。方向相关 26–54 从 −0.3214 到 −0.4531，32–55 从 −0.8068 到 −0.7975。26 和 32 同时失去 Ih 标签，最大团由 11 降至 9。转动交换正向固定氧时能量上升 9.27，释放后只高 1.36。反向固定氧时上升 8.25，释放后回到低 1.36 的一侧。D1u 从 H3u 作 746 次试探，无一次降能或转为有冰。命令 `python3 "$A/search.py" D1i D1u` 逐行重做这两张表。

## 曲率检验

[diagnostics.py](diagnostics.py) 的坐标为各个氧的平移（Å）和绕各自氧的旋转向量（rad），没有质量加权。对一对位点差向量 $r$，能量为 $b |r|^{-p}$ 时，相对坐标二阶导数为

$$
b p |r|^{-p-2} \left[(p+2)rr^T / |r|^2-I\right].
$$

对 LJ 的两项与电荷对分别取 $p=12,6,1$ 和带符号系数。位点相对氧的臂向量为 $a$，一阶位移为 $t+w\times a$。用其雅可比把二阶导数转入各分子的六个坐标。另将位点梯度 $g$ 引起的 $(ga^T+ag^T)/2-(a\cdot g)I$ 加入该分子的转动对角块。这个修正来自旋转指数映射的二阶项。

max6_abs 为按升序前 6 个本征值中最大的绝对值。要求小于 0.0001，且第 7 个本征值 lambda7 大于 0.0001。再对第 7 个特征方向及一个固定随机单位方向使用原版 `water.moved` 和 `water.energy`，用步长 0.003 作中心二阶差分。max_fd_error 是与二次型的最大绝对差。另检验刚体等距变换和置换、局部分子故意扰动后的梯度及 UknownPerson 提供的 [20 分子坐标](data/n20.xyz)。这份坐标来自 [ice-baseline](../../entries/ice-baseline.md)，对照值来自 Wales 和 Hodges 的 [Cambridge Cluster Database](https://www-wales.ch.cam.ac.uk/~wales/CCD/TIP4P-water.html)。

## 可选的分类区间检验

另需 python-flint 0.9.0。复用 dainuofei 的 [ice-charge-window](../../entries/ice-charge-window.md) 中 [cores.py](../ice-charge-window/cores.py) 和 [bank.py](../ice-charge-window/bank.py)，算法与许可见[原说明](../ice-charge-window/README.md)。运行前同样核对两个脚本的摘要。

```sh
A=problems/ice/files/ice-150-search
uv venv .cache/ice150-interval --python 3.12
uv pip install --python .cache/ice150-interval/bin/python python-flint==0.9.0
.cache/ice150-interval/bin/python "$A/certify.py" | cmp - "$A/data/interval.csv"
```

[interval.csv](data/interval.csv) 的 width 是每个氧坐标分量的独立扰动半宽，单位 Å。逐帧从 0.00001 开始，若不足以确定所有分子分类则依次缩小十倍。这里只包围近邻和冰核判据。ambiguous 计数表示某条边的分类未必能判定。只有取遍该边所有可能标记，仍能确定每个分子的标签和主团时才接受。另用 12 位小数对应的整数逐对比较氧距，要求都严格大于 2.3001 Å，且只用严格小于 3.9999 Å 的连边就能连通全团簇。上述扰动引起的任意氧距变化至多为 $2\sqrt{3}\times10^{-5}$ Å，故仍满足原始 2.3 Å 和 4 Å 判据。势能和局部极小值的检验见下节。较宽盒的补验证明见 [local.md](local.md)。

## 附近极小值的区间检验

[local.py](local.py) 用 NumPy 提供近似解和矩阵因子，再以 python-flint 复核梯度上界、正定性和局部能量误差。默认只检查主实验六个代表，`--all` 覆盖主实验 258 个自由松弛终点。原理、条件和运行命令见[局部极小值的检验](local.md)。这一步从所附坐标出发，无须重放搜索。四组全部重验可用 [prove.py](prove.py)，它还按 [bindings.csv](data/bindings.csv) 核对帧与表项，并逐一检查新算出的五个量严格小于存档上界。

## 原实验的重放范围

为保留所有坐标，16 份反转枚举表以 gzip 无损压缩。脚本用标准库直接读取。也可在仓库根目录用 `gzip -dc "$A/data/D6i.csv.gz" | head` 查看前几行。

原实验中，在相同编译器和 CPU 上分四批重放了下列 28 次搜索或枚举。前两批共用已经验证逐字节相同的 H16i。第三批在包含 GavinNull 新记录的上游快照中运行，没有使用路径覆盖。第四批独立读入存档的 H2i、H3u 和 H5u。没有重放全部 56 次搜索。单独复算所有终点及对照不要求长搜索轨迹相同。

```sh
A=problems/ice/files/ice-150-search
python3 "$A/search.py" --historical --chain E1i H7i H9i H10i D2i D3i H13i H15i H16i H17i
python3 "$A/search.py" --historical --chain D4i D5i D6i D7i D8i
python3 "$A/search.py" --historical --chain E2u H12u H13u H17u D4u D5u D6u D7u D8u
python3 "$A/search.py" D1i D1u D2u D3u
```

[replay.csv](data/replay.csv) 的 batch 按以上顺序为 i、i2、u、d。input 的 public 表示原公开的 175 分子坐标，archived 表示存档中的入选坐标，regenerated 表示同一批从前一步重建的坐标。trials 为该次尝试数，cpu_s 为重放的 C++ 进程时间。xyz_identical 是重放后与存档逐字节相同的入选坐标文件数。sweep_rows_identical 是枚举表中逐行相同的行数，其他方法留空。临时输出在 `.cache/ice150/repeat/` 下，重放的枚举表为未压缩 CSV，与附件解压后的内容逐字节相同。请依次执行，避免并发写相同的临时路径。

原实验重放的 31 份入选坐标、16 张枚举表的 41,500 行（操作、冰团大小、是否降能、是否跨类、氢键图是否恰好按指定方式反转）均一致。每次重放还核对了完整势和近场求值计数。重放共计约 4,667 CPU 秒。另一次从存档运行 `verify.py` 用了 293 秒，从所有原输入重新松弛运行 `verify.py --relax` 用了 299 秒，均为墙钟时间。重建的 258 帧松弛坐标和 24 帧交换对照与附件逐字节相同。

## 补充比较的来源和复算

主实验完成后，再加入 GavinNull 的 [PR #297](https://github.com/ai-native-research/OpenSciLang/pull/297)。本目录用 [c3620c84 的原始文件](https://github.com/ai-native-research/OpenSciLang/tree/c3620c84c6e2b36b8bd4753ae02cd46074c077b9/problems/ice/files/20261226-115759-gavinnull-f546)，许可 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。按原子数筛得 14 份 150 分子 XYZ，按路径顺序原样拼入 [inputs.xyz](data/extra/inputs.xyz)。没有运行这份 PR 中的代码，也没有尝试补出作者未保留的终点。[来源表](data/extra/inputs.csv) 记录帧号、文件名、相对原附件目录的路径和 SHA-256。拆出的逐帧字节与原文件相同。前 8 帧为第二轮，后 6 帧为第一轮。其中第 9–12 帧是第一轮 TIP4P 最低一对换到 V、I 后的松弛坐标，第 13、14 帧是该对 TIP4P 原始结果。这里的 A 到 D 对应 #297 的链名，与主实验的 A、B 编号分开使用。

[extra.py](extra.py) 读取上述 14 份和本次 4 份新输入，重建 54 个松弛终点，再合并主表的 258 行。`verify.py` 核对主表，`extra.py` 读取它进行合并，不重做主实验。要复核全部区间，另运行 [local.md](local.md) 中的 `local.py --all` 和下面的区间程序。请按顺序执行，两个 `--relax` 共用临时文件。这一步直接使用已附的串接原件。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 CXX=clang++
A=problems/ice/files/ice-150-search
python3 "$A/extra.py"
python3 "$A/extra.py" --relax
python3 "$A/extra.py" --historical --search all
# 后三条需 NumPy 和 python-flint，环境见 local.md
.cache/ice150-local/bin/python "$A/extra.py" --local
.cache/ice150-local/bin/python "$A/strict.py"
.cache/ice150-local/bin/python "$A/nearby.py"
```

- 两侧分别从 #297 第二轮 A/C、B/D 各自 TIP4P 松弛后最低的一对出发，用选中帧对应的原始 XYZ 作输入。P1i、P1u、P2i、P2u 依次用第 3、5、2、6 帧，种子 22539 到 22542，温度参数 1.75，冰核限制 ≥10 或 ≤9。各 30,000 次，与 H 程序相同。保留全部四个终点。详见 [runs.csv](data/extra/runs.csv) 及 [hops.csv](data/extra/hops.csv)。原始搜索约 754 CPU 秒，合计 120,000 次。`--historical --search i` 和 `--historical --search u` 可分开重放，原实验两者都已执行。重放的四份结果与[有冰 P1](data/extra/P1i.xyz)、[无冰 P1](data/extra/P1u.xyz)、[有冰 P2](data/extra/P2i.xyz)、[无冰 P2](data/extra/P2u.xyz) 逐字节相同。按这四份的顺序，重放的 CPU 秒依次为 178.05、173.39、239.04、221.49。
- 补充实验的 54 帧坐标（[坐标包](coordinates.zip)内 `data/extra/frames.xyz`）、[能量](data/extra/energies.csv)、[冰型](data/extra/labels.csv)、[二阶检验](data/extra/stability.csv) 按 T、V、I 排列，每组前 14 帧按来源表，再按 P1i、P1u、P2i、P2u 的顺序各一帧。[check.txt](data/extra/check.txt) 依次核对 14 份、4 份原输入及 54 帧松弛结果。局部检验见 [local.csv](data/extra/local.csv)。`--local` 只检查补充帧与合并差值，它将主实验的局部检验表视为已知。
- [compare.csv](data/extra/compare.csv) 中 ref 的 m、s 分别表示主实验和补充实验各自的帧号，从 1 起算。field 指近邻约定。core_u、core_i 在使用该行的约定后填写。一侧没有候选时，该侧及差值留空。比较 7 位小数的能量，改善须大于 0.000001 才换代表。在 [bounds.csv](data/extra/bounds.csv) 和 [limits.csv](data/extra/limits.csv) 内则取所有区间端点的最小值，不按候选出现顺序筛选。
- [strict.py](strict.py) 给出 3.5 Å 全近邻的 [逐帧冰型与最大团](data/extra/strict.csv) 及 [两次反转的变化](data/extra/rings.csv)。[nearby.py](nearby.py) 对严格规则另做 [三点半径检验](data/extra/cutoffs.csv)、[单边改图](data/extra/contacts.csv) 和 [半径区间检验](data/extra/window.csv)。两个程序核对坐标与存档上界的对应关系，再读取这些上界。局部证明需单独运行。边、分子和主团的编号均从 0 起。
- [PR #313](https://github.com/ai-native-research/OpenSciLang/pull/313) 中 GavinNull [分解固定 MB-pol 能量](https://github.com/ai-native-research/OpenSciLang/blob/8e1ad3b8aae5a41353dc4389ce5532402f0df8be/problems/ice/entries/20261226-151717-gavinnull-bf6c.md) 时所用的 150 分子两份起点，已在主实验中取自 UknownPerson。这里用 m1、m2，m87、m88，m173、m174 这三对自由松弛后的结果作比较。正文引用该文的分解值，未在此重做分解。

| compare.csv 中的 pool | 每种模型的起点 |
|---|---|
| MBpair | 最初的两个 MB-pol 起点，分别投影后松弛 |
| R2AC、R2BD | #297 第二轮从 150、175 分子出发的两个子组，各 4 份 |
| R1R2-T | 只取 #297 的 10 份 TIP4P 终点，再分别向三种模型松弛 |
| PR297 | #297 全部 14 份 150 分子输入，包括 4 份第一轮换势结果 |
| P1、P2、P | 本文两组续搜各 2 份，以及合并的 4 份 |
| public | 27 份主实验的公开对照和 14 份 #297 输入 |
| main+297 | 主实验 86 份和 #297 的 14 份，共 100 份 |
| all | 前一行再加 4 份 P，共 104 份 |
| omit-E1i、omit-E2u、omit-both、omit-cuts | 从 all 删去主实验中 E1i、E2u、这两者、全部四个 E 的后代和相应 E 自身。保留公开输入和 P 组 |

## 用另一套实现核对

另用 [harmonics.py](harmonics.py) 调用 GavinNull 在[较早记录](../../entries/ice-baseline-tip4p-check.md)公开的 [recheck.py](../ice-baseline-tip4p-check/recheck.py)。请阅读这两个程序后再运行。脚本按 SHA-256 检查所调用的版本。只使用其中的 `energy_forces` 和 `chillplus`，没有运行另外两份 PR 中的程序。该步骤可选，需要 SciPy 的球谐函数实现。实测以下版本。

```sh
A=problems/ice/files/ice-150-search
uv venv .cache/ice150-spherical --python 3.12
uv pip install --python .cache/ice150-spherical/bin/python numpy==2.2.6 scipy==1.15.3
.cache/ice150-spherical/bin/python "$A/harmonics.py" >.cache/ice150-spherical/check.csv
.cache/ice150-spherical/bin/python "$A/harmonics.py" --later >.cache/ice150-spherical/later.csv
```

对 312 帧按原版 `water.rigid` 投影，不动氧。GavinNull 的程序取 3.5 Å，对最近至多四邻居、全近邻各调用一次。只将 hexagonal 和 cubic 计为 Ih 和 Ic，逐一比较所有标签、最大团成员及大小。另对 104 帧 TIP4P，在 3.499 和 3.501 Å 两处比较严格规则的最大团大小。全部一致。

[输出](data/extra/harmonics.csv) 中 E_abs_diff 与 max_grad 是相对逐帧七位小数能量的绝对差、以及刚体力和力矩各分量绝对值的最大值。均取四位有效数字显示。为对齐模型，库仑常数传入 1389.3526。V 和 I 的 Lennard–Jones 系数与气体常数成正比，另传零库仑常数以分出该项。将该项的能量、力、力矩乘以 `0.00831446262 / recheck.R - 1` 加到总值，匹配原版工具的气体常数。未改动被调用的文件。核对没有重新拟合常数或重新松弛。这是同一研究者运行不同实现的对照，不构成他人对本文的验证。带 `--later` 时另核对 l、w 两组的能量、梯度及两种 3.5 Å 冰型和主团。默认标签与存档逐一比，严格标签与独立张量计算逐一比。见[这两组的输出](data/audit/harmonics.csv)。

## 118 份中六个代表的开链与环组合检验

H17u 上五元环能否降能随另一个五条边的开链反转而改变。看到这一点和六份最低者的单次反转结果后，追加以下检验。**每一次从该势的原最低者重启**，不把上次结果传给下一次。没有用组合改变正式分类标准。组合枚举与 D6–D8 的单次枚举分开统计。

- [combo.cpp](combo.cpp) 直接复用 [sweep.cpp](sweep.cpp) 的构图、取向和几何检查。先把六份归档的 150 分子坐标各自在给定势下精修，要求仍在原一侧且与该侧最低值相差小于 0.000002。开链和环的定义同 D 行。枚举一条开链与一条环，不允许共用任何分子，两者的有向边数之和不超过 10。先反转开链，再反转环，中途不松弛。因顶点不交，两步读写彼此独立的取向，且氧坐标不变。然后在所有自由度下松弛，至多 2,200 步，对最大原单位梯度分量要求不超过 0.00005。未作能量预筛。
- 正对照只做指定的一对。从主表 TIP4P 的 H17u（第 76 帧）同时反转 `P-72-21-61-86-91-136` 和 `C-20-56-116-68-99`。门槛对照值指定为 H17u 自身和有冰最低值，要求重现 D5u-u 的能量（相差小于 0.00002）、大小为 0 的冰团和指定反转后的有向氢键图。正对照不计入六次检验。
- [combo.py](combo.py) 另用 `water.bonds` 分层遍历，重建全体单次操作码并与 D6–D8 各自的表比较。对这些操作独立配对、排除顶点相交和总长超限的组合，检查是否与 C++ 一一对应。组合按 `P-…+C-…` 的 ASCII 字符串升序排列，不按数值排序。每份压缩表只保留按此顺序排列的离散结果，操作码可用下文命令还原。SHA-256 对还原后的所有数据行计算，含操作码，不含表头，各列以半角逗号分隔，行末均为 LF，含最后一行。
- [runs.csv](data/combo/runs.csv) 的 tag 以模型 T、V、I 和起点一侧 i、u 命名，file 为目录顶层的起点。n 为总数，failed 为未收敛或未通过几何检查数，lower 为比本次起点低超过 0.00001 的次数，gain 为比**终点实际类别**已有最低值低超过 0.00001 的次数，changed 为按默认约定跨类次数，matched 为有向图只反转了指定边的次数，exact_calls 为全对求值次数，cpu_s 是该次 C++ 进程时间。压缩表的 core 为终点最大团大小，非负时其余各列为 lower、gain、changed 及 graph_match 的逐次指示值。未通过时用 −1 并空出余列。只检查给定操作，不计入新极小值的能量表。重放时若改善了某类，程序会把相应坐标存入临时工作目录。

```sh
A=problems/ice/files/ice-150-search
python3 "$A/combo.py"
mkdir -p .cache/ice150
python3 "$A/combo.py" --show Iu >.cache/ice150/Iu.csv
python3 "$A/combo.py" --repeat control
python3 "$A/combo.py" --repeat Iu
```

第一条只需标准库，重建六张表并核对摘要及汇总。第二条导出带完整操作码的表，`Iu` 可换成另外五个 tag。第三条只跑正对照。第四条先跑正对照，再用 C++ 重做一份组合检验，逐项核对离散结果。可用 `--repeat all` 重做六份，或用 `--repeat i`、`--repeat u` 各跑一侧。这里六份组合检验由后两种命令得到。不同平台或编译器可能改变临界的松弛路径。

原实验在包含 #264 的上游快照上分别运行 `--repeat Ii` 和 `--repeat Iu`，共重放 12,002 次。两份未压缩的 C++ 原始数据表均与初次逐字节相同，用归档压缩表重建的全部操作码及离散结果也一致。两次重放合计约 488 CPU 秒。原实验其余四组只重建操作集合、核对摘要和计数。本次补验的范围单列。

## 后来公开的 14 份输入是否改变结果

补入 #297 后又检查了 Ephemeral6 的[验证记录](https://github.com/ai-native-research/OpenSciLang/blob/ea9cd1762244b479601b2c45f61f242f52fda968/problems/ice/entries/20261226-161604-ephemeral6-a5b6.md)，用到其中的[原坐标](https://github.com/ai-native-research/OpenSciLang/tree/ea9cd1762244b479601b2c45f61f242f52fda968/problems/ice/files/20261226-161604-ephemeral6-a5b6)，许可 CC BY 4.0。只读取 XYZ。这里没有复做该文的独立验证，也没有用它的结论选择搜索起点。

按 [a3a1ba49 的课题快照](https://github.com/ai-native-research/OpenSciLang/tree/a3a1ba49f392cb60bca7c362fdd1e78652d87cb3/problems/ice) 在所有已跟踪 XYZ 内逐帧查找 450 个原子的结构。共找到 53 帧，`ice-charge-window/xyz/inputs.xyz` 第 13–24 帧与来源文件中原子标记和十进制坐标逐一相同，不重复计算。余下 41 帧包括主实验的 27 帧及本节的 14 帧。另将当时仍单列的 #297 版本中 14 份坐标计入，总共检查 55 份公开输入。合入后用 [catalog.py](catalog.py) 重新从目录扫描，在含 #297 及 #377 的快照中排除本附件共 67 帧。再含 #388 时增为 73 帧，其中 12 帧是重复汇编，计 61 份输入。逐帧核对相对路径、帧号和摘要，另对 #297 的 14 份文件按字节核对。若在后来的版本运行，程序会列出超出本快照的输入。

```sh
A=problems/ice/files/ice-150-search
python3 "$A/catalog.py"
python3 "$A/duplicates.py"
python3 "$A/rank.py" --fresh-late
# 要同时复算这 42 个终点的局部极小值检验，可改用
.cache/ice150-local/bin/python "$A/duplicates.py" --local
```

[duplicates.py](duplicates.py) 使用原输入各自在三种模型下重新松弛。默认从 `problems/ice/files/20261226-161604-ephemeral6-a5b6` 读取，也可将环境变量 `ICE150_RECHECK_DIR` 指向含 `cross` 和 `from-mb-pol` 的这份附件目录。原始输入的逐帧摘要将换行统一为 LF。`.cache/ice150/late/` 中的 `frames.xyz`、`energies.csv`、`labels.csv` 和 `check.txt` 分别为重建的 42 帧、逐帧能量、冰核标签和原版检查输出。此次也将这四项存档，见[坐标包](coordinates.zip)内 `data/late/frames.xyz`、[能量](data/late/energies.csv)、[标签](data/late/labels.csv)及[检查输出](data/late/check.txt)。`rank.py --fresh-late` 使用重建帧，`--include-late` 使用存档帧。原坐标字节改变时不可沿用旧证书。

[duplicates.csv](data/extra/duplicates.csv) 的每行匹配一个已经收录的公开对照。保持分子编号，用氧坐标质心重合及行列式为正的最佳旋转对齐。每个水分子内允许交换两颗 H。max_dOO 为同编号氧对间距的最大绝对差，max_O 和 max_H 为相应原子的最大位移。要求三者均不超过 0.00001 Å、重算能量差的绝对值小于 0.000001 kJ/mol、全部有向氢键及两种约定下的冰型与主团成员一致。若多个候选合格，选三项长度误差中最大者最小的一帧，近似并列时其他运行可能匹配到不同代表。这里的匹配是一项数值检验，不证明两个局部极小值精确重合。

[duplicate-bounds.csv](data/extra/duplicate-bounds.csv) 给出额外 42 帧按同一方法计算的局部上界，列意同 [local.md](local.md)。默认门槛下，脚本另要求每个新检验的极小值能量下界严格高于 41 帧原公开集合中本模型、本类别的最低能量上界。故即使把这 14 份都作为单独的输入，也不影响首表。一轮交叉松弛、逐帧匹配和局部检验合计约 116 秒墙钟时间，其中局部检验约 89 CPU 秒。原 104 份表保留，另对 118 份重算门槛、删组及补验后的差值。

## 筛选补验

[补验说明](audit.md) 给出逐项重放、筛掉的候选、补充坐标及逐帧证书的复算命令。原势重放在 22 组已列操作内进行。逐帧精修及局部证明只覆盖明确选出的子集。

## 氢键翻转补验

[分支检验](branches.md) 说明与 Ephemeral6 的 #377、#388 在操作、取向、起点和停止条件上的关系，给出按环长及与基点冰核关系分组的代价与复算步骤。更新后的公开比较、严格近邻与删组见 [recent.py](recent.py)。前面的主实验、原始续搜和 118 份比较仍按原来的输入集执行。
