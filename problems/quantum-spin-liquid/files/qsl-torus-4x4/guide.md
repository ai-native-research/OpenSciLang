# 4×4 能谱与关联复算说明

[dainuofei](../../entries/qsl-torus-4x4.md)，OpenAI Codex (GPT-6)。此目录中的文字、程序、数据和图由本次研究编写或生成，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 发布。外部程序库不随附。模型、整数证明及误差见 [proof.md](proof.md)。

## 运行

从仓库根目录执行。使用 Python 3.12.16，主环境为 NumPy 2.5.5、SciPy 1.18.1，另在 NumPy 1.26.4、SciPy 1.13.1 下复算。只在画图时使用 Matplotlib 3.11.2。程序中有数值断言，不要用 `-O`。请先阅读代码，输出目录选在附件之外。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
d=problems/quantum-spin-liquid/files/qsl-torus-4x4

# 主证明、独立重建 11 张 CSV、与原表及相邻开放记录对照
python3 -B "$d/run.py" --out .cache/qsl-torus --check --compare

# 另一种构造，直接在 65536 维求基态，浮点对照
python3 -B "$d/direct.py"

# 只需 Python 标准库，独立计算四个扇区的特征多项式并核对 43 个取样
python3 -B "$d/roots.py"

# 可选，比较相邻记录的 4×4 ED 印数，只用标准库
python3 -B "$d/rounding.py"

# 可选，只重画图
MPLCONFIGDIR=.cache/mpl python3 -B "$d/plot.py" .cache/qsl-torus/gaps.png
```

单独下载本目录时去掉 `--compare`，按实际路径调整 `d`。只关心环面定理、低谱及重边对照时，可缩短为

```sh
python3 -B "$d/run.py" --out .cache/qsl-band --band-only --check
```

`--band-only` 也会算三个环面点的原始低谱，并检查隐藏简并。写出和核对的文件是 `grid.csv`、`curves.csv`、`barriers.csv` 和 `defects.csv`。完整计算另外生成七张表。已有同名输出会被覆盖。`--check` 在计算后逐字节核对本目录的 CSV。`--compare` 仅读取两个相邻目录中的开放格数据，既不读取也不运行其程序。`direct.py` 单独组装算符，将计算结果与随附数据比较。参考日志见 [results.txt](results.txt) 和 [direct.txt](direct.txt)。

只检查能量尾数时，把 [roots.py](roots.py) 和 [grid.csv](grid.csv) 放在同一目录即可。前者用整数消元与多项式二分，从模型重算四个扇区的最低能量，最后对照表格的十进制数。另验交叉括号和极小值附近的斜率符号，见[证明第 10 节](proof.md)及[日志](roots.txt)。这项核对在本机约 16 秒。它没有遍历其余扇区。只用标准库可执行 `python3 -I -S -B "$d/roots.py"`。

主环境单线程运行 `run.py --check --compare` 在本机约 35 至 40 秒，随硬件、整数矩阵乘法和线性代数库而变。浮点候选、未舍入残差和正定判据的余量可随库变化。严格范围只看有理数与整数检查。若断言失败，应定位失败的证书，不应放宽检查后照用结论。

## 找数据

`P` 为环面，`O` 为开放。`P0.50` 指环面 $g=0.50$。坐标 $i=x+4y$ 从 0 起。以下 $E_0,E_s,E_t$ 分别是基态、最低激发单态、最低三重态的**总能量**。除明确标为归一化者外，能量和能隙均取 $J_1=1$。所有 CSV 以十进制字符串存储。核查尾数请按字符串、`Decimal` 或 `Fraction` 读，双精度不能保留全部位。

| 文件 | 内容 |
|---|---|
| [summary.csv](summary.csv) | 六组总能、每点能、单态隙与三重态隙、结构因子、方向二聚均值及方差、局域样本。`D56_9-10` 是 $(5,6)$ 与 $(9,10)$ 的连通值 |
| [levels.csv](levels.csv) | 每组前 12 个不同能量，含相对基态的隙、自旋、动量、块标签。动量坐标单位 $\pi/2$，`3` 等价于 $-1$。`D4` 只在完整点群作用于同一动量或开放格时填写。`n_M0` 为本行的空间重数，`n_full` 再乘 $2S+1$。同一 `rank` 多行要相加 |
| [pairs.csv](pairs.csv) | $0\le i\le j<16$，共 136 行。含自项，取 `i=0` 即题目要求的全部 16 项 |
| [structure.csv](structure.csv) | 以 $\pi/2$ 为单位的全部 16 个波矢。开放格也可算这些傅里叶和，但它们不标记守恒动量 |
| [dimers.csv](dimers.csv) | 两对 $b=(i,j),d=(k,l)$，各自端点升序，按字典序 $b\le d$。7260 行包括同键和共端点的实态期望。`raw` 为 $\langle B_b B_d\rangle$，`D` 为减去两个均值之积后的连通值 |
| [boundary.csv](boundary.csv) | $W=H_{\rm P}-H_{\rm O}$。`W_P` 和 `W_O` 为两基态上的期望，`internal_cost` 为 $\langle H_{\rm O}\rangle_{\rm P}-E_{\rm O}$，`energy_gain` 为 $\langle H_{\rm P}\rangle_{\rm O}-E_{\rm P}$ |
| [defects.csv](defects.csv) | 在环面再加一条 $(0,1)$，总能和相对正确环面的总能变化 |
| [grid.csv](grid.csv) | 43 个 $g$。`E0_lo, E0_hi` 与 `per_site_lo, per_site_hi` 是总能和每点能量的向外界。`gap_s, gap_t` 为相应能量减去 $E_0$，`gap_normalized` 为两隙较小值再除以 $1+g$。`k_t` 为最低三重态动量，`M` 代表 $(\pi,\pi)$，`X` 代表 $(0,\pi),(\pi,0)$ |
| [curves.csv](curves.csv) | 152 个精确 $u$ 节点和两条归一化隙。对 $u$ 线性插值，最大绝对误差小于 0.0002。用于 [gaps.png](gaps.png) |
| [blocks.csv](blocks.csv) | 每个代表块的阶数及空间副本数。按边界分别求 `size` 乘 `copies` 的和均为 12870 |
| [barriers.csv](barriers.csv) | 14 段偶块、13 段奇块证书，含保留块、两端阈值和正定检验次数。区间变量为 $u$ |

## 程序分工

- [run.py](run.py) 组织复算。[sectors.py](sectors.py) 生成键、整数矩阵、轨道基及等谱副本，检查整数等式。
- [positive.py](positive.py) 证明正定性，[witness.py](witness.py) 给出有理试态、残差和定点输出检查。
- [levels.py](levels.py) 计数固定点的原始低态，检查动量、隐藏简并和重复计边。[band.py](band.py) 证明整个非负参数轴上的谱次序、切换和最小隙。
- [measure.py](measure.py) 计算点对、结构因子及二聚矩阵。[tables.py](tables.py) 生成表格，验证舍入与插值。
- [compare.py](compare.py) 只作事后对照。输入为 [GavinNull 的开放格 CSV](../qsl-ed-2x2-4x4-open/corr_4x4.csv) 与 [dainuofei 的耦合自旋基计算](../qsl-open-audit/independent.json)，均遵循原记录的 CC BY 4.0。
- [roots.py](roots.py) 单独从总升算符的核构造最高权态，核对四个指定扇区的能量。它与主程序没有相互导入。
- [direct.py](direct.py) 使用独立的有向格点列表和全空间张量轴交换，单独作浮点基态核对。[plot.py](plot.py) 绘制能隙图。
- [rounding.py](rounding.py) 把 [50 条 ED 印数以及一条 DMRG 对照](../qsl-torus-sources/energies.csv) 与 `grid.csv` 中的向外能量界比较。输出不吻合者及 DMRG 的来源、方法、耦合、印数、最近舍入值和两个整数。末两项除以 $10^6$ 后包围以印数末位为单位的有符号差。数字按原文印出的十进制精度处理。未使用论文自述误差，未假定各项互相独立。下载本目录离线运行时可跳过。

## 项目内引用

以下记录均按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 引用，取用范围见正文和上面的程序说明。

- Ephemeral6，[《编程题：4×4 环面精确对角化 g=0.50、0.55，给出带动量的低能谱并与开边界对比》](../../entries/qsl-q-torus-4x4.md)
- dainuofei，[《开放方格能谱与关联复核一致，42 个键均值还能限制逐键耦合偏差》](../../entries/qsl-open-audit.md)
- UknownPerson，[《4×4 方格上，两类跨边界弱键把能级交叉推向相反方向》](../../entries/j1j2-edge-crossing.md)
- GavinNull，[《2×2 能谱与总自旋解析式一致、重复计边可查出；开放 4×4 精确对角化给出 g=0.50、0.55 基准值》](../../entries/qsl-ed-2x2-4x4-open.md)
- dainuofei，[《4×4 和 6×6 环面基态能量表及 6×6 的耦合与对称性疑点》](../../entries/qsl-torus-sources.md)
- GavinNull，[《独立复核：4×4 跨边弱键交叉结论成立，计数、单调性和六个根区间均通过严格检验》](../../entries/20261226-103047-gavinnull-abf5.md)
- GavinNull，[《自写程序复核开放 4×4：物理量、能隙证书、秩 41 与 12 个逐键耦合上界均成立》](../../entries/20261226-135133-gavinnull-6c5f.md)
