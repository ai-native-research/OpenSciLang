# 已试过但未入选的对手

在 118 份基准样本中改分类规则，只能看出同一批入选结构怎样重新分组。若第一次取舍就使用新规则，还会有哪些对手？这里先在原来的每组确定性操作内回查，再对筛出的具体起点单独作三势精修。两步都不替换原搜索档案。

## 快速复核与逐项重放

按 [README](README.md) 设置单线程环境。下列命令在仓库根目录按顺序执行。仅检查操作和排序需 Python 标准库及课题的 `water.py`。重新生成坐标另需 C++17 编译器，复算位点及曲率需 NumPy，重做证明需 python-flint 0.9.0。用另一实现对照时再装 SciPy。所有缓存均在 `.cache/ice150/` 下。

```sh
A=problems/ice/files/ice-150-search
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 CXX=clang++
python3 "$A/trials.py"
python3 "$A/pools.py"
python3 "$A/witnesses.py"
python3 "$A/trials.py" --extract
python3 "$A/witnesses.py" --extracted --relax
python3 "$A/prove.py"
python3 "$A/harmonics.py" --later
```

- [trials.py](trials.py) 默认从原操作表、补验排序和分类位重建筛查及选择表。这个快速路径没有重做局部优化。加 `--extract` 在原始基点只运行选中操作并比对 XYZ 和摘要，独立写到 `audit-extract/`。[witnesses.py](witnesses.py) 默认从所附坐标重算数值。加 `--extracted --relax` 从刚恢复的各个试探分别向三个模型优化。
- [prove.py](prove.py) 重新计算存档 m、s、l、w 四组的五项上界并检查两种冰型。只核对补验时可用 `--sets w`。[pools.py](pools.py) 直接使用已绑定的存档上界算差值，单跑它不会重做证明。[harmonics.py](harmonics.py) 的 `--later` 核对 l 与 w 两组，范围见 README。
- **复核全部试探的能量顺序和比较位**需要下面的较长命令。程序编译审阅过的 [sweep.cpp](sweep.cpp)、[combo.cpp](combo.cpp) 和 [trace.h](trace.h)。完整追踪表、每次操作的两个原势能量和导数检查值只写入缓存 `audit-trials/`。若缓存已有完整的逐项结果，可用 `--summarize` 重新汇总。跨平台或编译器的细微差异可能改变优化轨迹和极接近的试探顺序，程序不把不匹配计为通过。

```sh
A=problems/ice/files/ice-150-search
python3 "$A/trials.py" --replay
```

## 逐行对应

1. D1–D8 各两组，原始基点见 [runs.csv](runs.csv) 的 start，读取同名 raw 坐标。每次从该基点精修后的构型另行反转。原始 16 份 gzip 表共 41,500 行。另有六组互不共用顶点的开链加环，在顶层六帧分别执行，见[组合记录](data/combo/runs.csv)，共 35,750 行。操作范围、几何重建和梯度阈值同[原实验](README.md)。组合码按 [combo.py](combo.py) 的字符串顺序，D 表沿用原文件顺序。两者的 id 都从 1 起算，不含表头。分子编号从 0 开始。
2. [flow.csv](data/audit/flow.csv) 给出组别、模型、起点、计数及按上述 id 顺序每个操作码加 LF 后的 SHA-256。lower 指全对重松弛后比本组基点低超过 $10^{-5}$，changed 指跨过**默认**门槛 10，graph_match 指有向氢键图只发生指定反向。dropped 各列限制在原来未保留的操作。入选由各次运行的 products 和 XYZ 中的 move 确定。同一个码在不同基点、不同势重新出现仍单列。
3. [replay.csv](data/audit/replay.csv) 的 CPU 秒是此次带检查重放的 C++ 进程时间。exact_calls 按原求解器计数，不含额外的课题程序梯度调用、选中操作的单独重建或补验精修。每个已收敛试探另用原版 `search.cpp::gradient` 按同一模型重算，检查全部分量有限、最大绝对分量不超过 $5\times10^{-5}$、连通和氧距。max_dE、max_grad、max_dgrad 分别为组内两种求和的最大绝对能量差、原求解器最大绝对梯度分量、两套梯度的最大绝对分量差。原求解器和额外求和对下述比较位必须一致。min_margin 记录有基准对手的比较中，原势能量到判定线的最小绝对距离。
4. 原势求解、梯度或几何验收失败在原表位置记为 −1，该组不得作为完整筛查通过。已通过但发生额外氢键变化的试探仍参与取优。四类状态应分开看，包括原先入选、试过未入选、数值或几何失败，以及压根没有枚举的操作。随机预筛掉的提案也没有可用的最终自由松弛结果。

## 筛查规则和补验选择

逐势取 118 份在该势下的自由松弛终点，按最大团是否达到指定门槛分两类。每种近邻定义和门槛都重新分组，取表内七位小数能量的最小值作筛查基准。每项试探按**原势下的终点**落入相应一侧。只有原势能量比该侧基准低超过 $10^{-5}$ 才记 beat。若该侧缺失，另记 fill。两者只是浮点初筛结果。没有把该容差当成误差界或区别能谷的尺度。

[ranked.csv.gz](data/audit/ranked.csv.gz) 保留每个操作在本组的能量顺序、严格主团大小及八个比较位。组内按原势试探能量升序，精确并列时按 id 升序。默认主团大小可由原表同一 id 查得。all4 用 3.5 Å 内全部邻居计算三阶方向相关，只有恰好四邻居的氧可判为 Ih 或 Ic。bits 是十进制整数，最低四位从低到高对应默认门槛 10、15、20、22，高四位依次对应严格近邻下同四个门槛。相应位为 1 表示 beat 或 fill，由基准中该侧是否缺失区分。原操作的全体浮点结果不能从这些位恢复，可由上面的完整重放重算。

[screen.csv](data/audit/screen.csv) 按组、定义、门槛和所落一侧列出 22 × 2 × 4 × 2 行。side 的 u 表示未到门槛，i 表示达到门槛。unretained 是该格未入选操作数，empty 指 118 份中这一侧缺失，first_id 是未入选中能量最低的操作编号。未入选数为零时 first_id 留空。不同门槛的计数不能相加当作不同试探。

[selection.csv](data/audit/selection.csv) 取每个有 beat 或 fill 的格子中原势能量最低的未入选操作。同一运行的同一操作只取一次。另保留一个系统抽样对照方案中找到的对手。该方案在 Iu 看全组，在其余五个组合组按操作码从第一条起每隔 20 条取一条，再在各格选上述最低者。与全组已选操作重复时只记全组原因。sample 标记只因这一抽样纳入的操作。rank 是包括入选操作在内的原势组内次序。W 编号仅用于追踪，不按三个势的最终结果排序。

## 从试探到可比的终点

[data/audit/raw.xyz](data/audit/raw.xyz) 是重建的原势试探，按 W 次序，[逐帧摘要](data/audit/digests.csv) 与原码一起核对。每个起点独立地在 T、V、I 三势全对精修，不沿用另一势的精修输出。[坐标包](coordinates.zip)内 `data/audit/frames.xyz` 按 T、V、I 分段，段内仍按 W 次序，w 为从 1 起的文件帧号。[原版检查输出](data/audit/check.txt) 先查 raw 再查 frames。[能量](data/audit/energies.csv)、[冰型](data/audit/labels.csv)、[曲率](data/audit/stability.csv)、[局部上界](data/audit/local.csv) 各行与 frames 对应。[严格标签表](data/audit/strict.csv) 列出 l 和 w 每帧的可行近邻图数、全部冰型及主团成员。[转换表](data/audit/transitions.csv) 将每个入选操作的原势主团大小与三势精修后结果并列，native 表示仍用原势，transfer 表示改用另一势。

[pools.csv](data/audit/pools.csv) 与 [single.csv](data/audit/single.csv) 在每一类分别对所有局部能量区间的两个端点取最小值。若无冰类区间为 $[a,b]$、有冰类为 $[c,d]$，则 $G$ 在 $[c-b,d-a]$。n_u、n_i 计来源数，refs 列出下界不高于本类最低上界的全部代表。区间重叠不足以证明并列或相同能谷。一类缺失时该类计数为 0，差值与该类的能量留空。

| pool | 每个模型的范围 |
|---|---|
| public | m、s、l 中的 55 份公开输入 |
| original | m + s，原来的 104 份 |
| base | m + s + l，118 份 |
| omit-… | 从 base 去掉相应裁切及其后代，保留公开组和 P 组 |
| native | base 加入只在本势生成的入选补验操作，以本势精修 |
| transfer | base 加入全部补验操作，各自在本势精修，包含 native |
| W… | 仅在 single.csv，每行只向 base 加入该 W 的一个目标势结果 |

[window.csv](data/audit/window.csv) 单独检验新输入能否影响严格门槛 15 的 TIP4P 半径分界，证明方法见 [local.md](local.md)。局部证明只覆盖所给自由松弛坐标。原势初筛不排除精修会改变次序或标签，也不检查其余每个未入选操作换到另外两势后的结果。试探共用基点和优化程序，不能用操作数推算独立发现概率。
