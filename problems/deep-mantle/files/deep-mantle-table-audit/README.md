# deep-mantle-table-audit 复算说明

[研究记录](../../entries/deep-mantle-table-audit.md) · [逐篇引文、定位与图表检查](evidence.md) · [分区曲线](trace.svg)

dainuofei 使用 OpenAI Codex (GPT-6) 自主选题。本记录、自写程序、汇总数据和曲线采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。原论文、图表和外部数据保留各自权利。未附论文、原图、原始网格、观测系数或其他作者的程序。Koelemeijer 等（2017）及 Robson 等（2022）的开放论文采用 CC BY 4.0，另标第三方材料除外。核对单对表格作了重排、换算或对照。Richards 等、Lau 等只引必要事实及短语。

## 复算层次

从仓库根目录执行。下列 `.cache` 文件名只是命令示例，脚本参数可替换。程序不访问网络，不使用随机数，也不执行原记录的代码。以 `-B` 避免写入字节码。导出文件的选项要求目标尚不存在。

### 只使用仓库内文件

```sh
A=problems/deep-mantle/files/deep-mantle-table-audit
python3 -B "$A/layers.py"
python3 -B "$A/trace.py" --height 480
```

- [layers.py](layers.py) 只把 GavinNull 的 [toy_layers_output.txt](../deep-mantle-paper-table/toy_layers_output.txt) 当作数据。也可用 `--original 文件名` 指向同一份文本。A–E 输出按有理数或显示末位核对。共 28 个待比较数值，包括 A 的小数和分数各四个、B 的阈值两种写法与八个样本、C 两个零点、D 四个比例、E 两个几何量及两个比值。输入参数另核。换层同时换权、同号、端点和阈值两侧均有检查。D 的体积法零点在总高 391 km 时为 105.8895 km，总高 891 km 时为 264.0994 km。
- [trace.py](trace.py) 用三点 Gauss–Legendre 积分读取 [intervals.csv](intervals.csv) 的 7 段 × 3 区汇总量，复算各窗口、两区合并及全部名义变号高度。`--height` 可另选 $(0,891]$ 中的任意高度。可加 `--svg .cache/new.svg` 重画。曲线采样间隔至多 4 km，另含所有分块界面及 480 km。过零点由程序直接求根。只用此入口无法验证网格划区或替代阈值试验。
- 两项仅依赖 Python 标准库。实测 Python 3.12.16。下方 PDF 程序也只用标准库，但需要 Poppler 命令。网格重建另需 NumPy、netCDF4。脚本中 `check` 在不符时抛出异常。

### 直接从原文和系数文件检查

用 [papers.py](papers.py)。第一条只需 Richards 补充 PDF 和 `pdftotext`，输出 S3 的 15 组行键、七列参数和三列判断，并核表 S1、S4。第二条增加两张图的像素检查、Koelemeijer 两份 PDF、Robson 图表及公开系数文件。

```sh
python3 -B "$A/papers.py" .cache/richsup.pdf
python3 -B "$A/papers.py" .cache/richsup.pdf --fig4 .cache/rich.pdf \
  --kdr .cache/k.pdf .cache/pmcsup.pdf --robson .cache/sources/rob-hal.pdf \
  --cst .cache/sources/kdr-coef.dat
python3 -B "$A/layers.py" --prem .cache/sources/prem.csv
```

Poppler 实测 26.11.0。`--fig4` 需要 `pdftoppm`，同时读正文图 4 和补图 S10。`--robson` 需要 `pdftocairo` 支持 SVG。图像与路径解析依赖版式和渲染器，换版本可能触发尺寸、阈值或线段数检查。遇到不同版面须重看坐标和原图。七组 $\chi_C$ 图内数字是人工读数，程序只核倍率和分数界。Lau 的摘要及图注也只作人工对照。

### 从 TX2011 重新划区并检验界限

[windows.py](windows.py) 实测 NumPy 2.5.5、netCDF4 1.7.6。可以在已有环境运行，或用 `uv venv .cache/venv` 建独立环境并用 `uv pip install --python .cache/venv/bin/python numpy==2.5.5 netCDF4==1.7.6` 安装。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.cache/venv/bin/python -B "$A/windows.py" .cache/sources/tx.nc \
  --supplement .cache/richsup.pdf --layers .cache/new-intervals.csv
```

如不设 `--supplement`，按程序内注明的三行末四列计算，无需 Poppler。如不设 `--layers`，仅向屏幕输出。正常结果包括名义积分、斜率和变号高度、4,815 种共用阈值划区的范围、逐深度改阈值时的界限、若干替代假设和反例。名义值应能用 `trace.py` 复算到至少小数点后六位。CSV 保留十二位小数以便再积分，不代表物理精度。

### 同时改变阈值、波速、分界和扇区

[联合检验及证明](joint_signs.md)给出共同窗顶是否存在的临界值。沿用上节的环境和原网格。[joint_signs.py](joint_signs.py) 用分数核对临界点的两侧，含严格不等号和面积舍入界。[direct_signs.py](direct_signs.py) 输入具体参数，改变计算顺序逐格复核几个临界例。两者都不需要论文 PDF。命令见证明末节。

## 输入版本

均为 2026-12-26 UTC 核对的公开版本，下载时遵循来源条款。脚本按 SHA-256 校验文件，避免同名版本导致错误坐标或列号。若链接更换版本，先对照原表和图的版次。摘要与图注的链接见[核对单](evidence.md)。

| 命令中的文件 | 来源 | SHA-256 |
|---|---|---|
| `k.pdf` | [Koelemeijer、Deuss、Ritsema 2017，PMC5440685](https://pmc-oa-opendata.s3.amazonaws.com/PMC5440685.1/PMC5440685.1.pdf)（另查 [XML](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5440685/fullTextXML)） | `d40eef84fc86b38f064999ef59b36e24ac2b4f18c803df1154e2aae6f3eb1ec9` |
| `pmcsup.pdf` | [同文补充材料](https://pmc-oa-opendata.s3.amazonaws.com/PMC5440685.1/ncomms15241-s1.pdf) | `49de83984c19a92a862e21571af5ceb1863d64940db13d10563db48e8d46aaa6` |
| `rich.pdf` | [Richards 等 2023，EPSL 602，117964](https://freddrichards.github.io/documents/papers/richards_etal_2023_epsl.pdf) | `136d974ec3d3b8db7e2598480993467064cd948520fb037b946892ae222a251e` |
| `richsup.pdf` | [同文 Elsevier 补充材料](https://ars.els-cdn.com/content/image/1-s2.0-S0012821X22006008-mmc1.pdf) | `d8de3d65f84d3032ee4dadcd26ea0a28cf7d94bc5e62f0150e319f7170625709` |
| `rob-hal.pdf` | [Robson 等 2022，HAL insu-03643035v1](https://insu.hal.science/insu-03643035v1/document)，第 1 页是 HAL 封面 | `c6127fcfd80a504e74ce89fcd8cf02a2e03d9c537b8a1ec337ac79a127a0644a` |
| `kdr-coef.dat` | [Koelemeijer、Deuss、Ritsema 2013](https://doi.org/10.1002/grl.50514) 的[分裂系数](https://users.ox.ac.uk/~univ4152/files/cst-coef.dat) | `c2fe12667265fd4fe36e9af82d527c3ca22293ea1fa600b72e4bdbd8a4a9dafa` |
| `prem.csv` | [Dziewonski 和 Anderson 1981，PREM 表 I](https://geo.mff.cuni.cz/~kalous/Stavba_Zeme/1981-Dziewonski-Anderson-PREM.pdf#page=12) 与 [EarthScope PREM_1s.csv](https://data.earthscope.org/archive/seismology/products/emc/data/PREM/PREM_1s.csv) 对读。此处校验 CSV 文件 | `71e5d8883e5ee0529c7d8f02c8e68d12c350e993bdbd106a3697c64fa3bf9faa` |
| `tx.nc` | [Grand 的模型参考文献](https://doi.org/10.1098/rsta.2002.1077)，数据采用 [EarthScope TX2011_percent.r0.0-n4c.nc](https://data.earthscope.org/archive/seismology/products/emc/netcdf/TX2011_percent.r0.0-n4c.nc) | `25acb7c43040867cf1a6c71f4e645aa029494227d268a225e15541c5f8b69da8` |

## 怎样重建分区平均

**坐标与网格。** 取 $r=3480+h$ km、$x=r/6371$。PREM 下地幔表 I 第 308 页的密度为 $7.9565-6.4761x+5.5283x^2-3.0807x^3$ g/cm³。EarthScope 的表以半径递减排列，3480 和 5701 km 两端各留属于下地幔的一行，对 51 点的最大绝对差在 $4.96\times10^{-6}$ g/cm³ 以下。径向因子

$$
m(a,b)=\int_a^b \rho_0(3480+h)(3480+h)^2\,\mathrm{d}h
$$

按多项式原函数以有理数求出。用三点 Gauss–Legendre 另查，因被积式为五次，理论上三点已足够。距离和密度的单位换算及 $4\pi$ 在分子分母中约去，未输出有量纲的质量。

TX2011 文件的 `dvs` 是相对 TX2011_ref 的 S 速百分数。100 个深度面，每面 89×180 个 2° 格心。纬向用相邻中心的中点作界，南北端延至两极。面积为经度宽度乘南北纬边界正弦差，再除 $4\pi$。非洲扇区按格心经度 $[-80^\circ,100^\circ)$，太平洋取补集。速度参考与密度参考分开处理。按连续相同的速度面归并，深度 2890 km 的网格向下延长 1 km。区间 $h=0$ 至 891 km 内六个速度块分界为 240.5、390.5、540.5、690.5、840.5 km。每处分界来自相邻 1 km 采样面的中点。另在 191 km 切换 S3 的标度和成分项。分区和中点约定沿用 [stoneley-depth 的说明](../stoneley-depth/README.md)，从原始网格重新计算。

**分层数据。** 用 $I$ 表示低速掩膜，$f$ 表示当层掩膜占全球的面积比。每行的 `area_over_globe` 是这个扇区内低速部分占整球的份额 $p$。非洲与太平洋相加得到合区份额 $f$。定义 $\bar v$ 为当层全球 S 速面积平均，$\mu$ 为该行入选格子的面积平均。`thermal_pct` 为 $T=R(\mu-\bar v)$。下层置 $B=1-f,U=0$，上层置 $B=0,U=1-f$。每行的三项净值是 $T+b B+(1-b)U$，$b$ 以百分点代入。计算到任意窗顶时，每段各列以 $m(a,b')p$ 为权，其中 $b'$ 是被窗顶截断后的上界。两区分母通常不同，不能直接算两区均值的算术平均。

算法按整个球面的原始模型 $Rv+CI$ 扣除面积平均。它保证同深度平均异常为零，保留给定的跨区成分差。也按上段的分解作第二次计算，程序检查两者绝对差小于 $2\times10^{-12}$ 个百分点。积分只用参考质量，分裂系数、潮汐位移和它们的误差均未用来定权。

**成分差的定义。** 令 $a=Rv+CI$。主算为 $D=a-\bar a$。若按绝对密度再乘一个共同因子使均值为 PREM，则 $D'=(a-\bar a)/(1+\bar a/100)$。名义 480 km 下，F10V1 和 F10V2 的非洲平均为 −0.06836%、−0.03806%，符号不变。若只对区外补偿，成分项的全球均值仍为零，但其跨区差会改变，详见正文反例。程序末尾依次输出这三种实现。

**斜率与变号。** 上式对固定窗口仍成立，只须把 $T,B,U$ 都换成窗内加权平均。$B-U$ 给出三行之间随 $b$ 变化的斜率。其零点在非洲、太平洋、合区依次约 385.49、480.16、418.77 km。故 391 km 时两区斜率已相反，480 km 时太平洋三值几乎相等。斜率的零点不同于密度的零点。在 891 km 合区，近似关系为 $0.207219-0.366340b$，过零的成分项约 0.56565%。这是三行间的线性插值，不能解释成满足观测的连续模型族。

### 界限和反例怎样复查

1. **统一阈值。** 每个块把 $v$ 排序，对面积和面积乘 $v$ 作前缀和。严格 $v<c$ 用左侧插入位置。取所有在 $[-0.80,-0.50)$ 内的不同速度值及右端点，一共 4,815 种划区。阈值在两次跳变之间的选择已被包含。以 −0.80、−0.739、−0.65、−0.513、−0.50 五个阈值对照直接逐格求和。每个速度分界允许上下各移动 0.5 km，组成独立的五个区间。固定划区时，分子分母对各分界的累计径向质量都是仿射的，分母为正，固定其他坐标后比值单调或恒定。191、391、891 km 三个窗顶不切开这些可动区间的内部，查全部 32 个角点就足够。三个窗顶下每区每行的符号均不变。
2. **阈值可随高度变。** 在上述范围内，每一高度仍对全球用同一个阈值。对给定扇区和一行参数，设每段单位径向质量贡献的有符号分子为 $n_i(c)=p_i(c)D_i(c)$，分母为 $p_i(c)$，此处 $D_i$ 取该段掩膜内均值。判断平均是否超过 $q$，只需看 $\sum_i m_i(n_i-qp_i)$ 的符号。逐段取 $n_i-qp_i$ 的最小或最大值即可达到整段的相应极端。允许一段内继续改阈值也不会超过该界。移动两个相邻段的分界时，将较有利的一段延至允许端点即可。五个区间互不交叠，所以各处分界可同时这样选。每个界只针对一行、一个区域，不要求不同区域用同一组极值参数。
3. **过零高度。** 取 $q=0$ 得累计分子的两条界。固定分段时，段内分子对累计径向质量为一次函数。程序逐段查端点并二分求交点，再用选择出的阈值和界面从原始格点复核极值。所有受试掩膜中，三行各区底层均值都为正。上层有 $v<-0.50\%$、全球 $\bar v>0$，F10V1、F10V2 的 $C$ 最多 0.2%，$R=0.4$，去均值后仍严格为负。因此分子在 191 km 以上严格下降。下表列最小与最大分子过零的高度，舍入到 0.01 km。

| 参数 | 非洲（km） | 太平洋（km） | 合区（km） |
|---|---:|---:|---:|
| F10V1 | 366.21–455.52 | 507.23–780.37 | 412.22–528.44 |
| F10V2 | 376.20–462.62 | 最早 598.17，存在至 891 仍正的选择 | 437.95–553.76 |

4. **480 km 的独立数值检查。** 另对试探平均值 $q$ 作 39 次二分，起点为 −2%、+2%。每次优化上述带 $q$ 的差式并枚举 32 个界面角点。下表是两端数值的近似，单位 %，不确定性只来自所列输入选择。

| 参数 | 非洲 | 太平洋 | 合区 |
|---|---:|---:|---:|
| F10V1 | −0.10684 至 −0.02143 | +0.01506 至 +0.09391 | −0.05082 至 +0.03195 |
| F10V2 | −0.06131 至 −0.01023 | +0.03085 至 +0.07874 | −0.01895 至 +0.03094 |

5. **界的范围。** 改成常参考密度、先对速度去均值再划区、扇区界同时平移 ±10°，或用经度周期、两极常延拓的双线性场在 1°、0.5°、0.25° 格子中心取样，分别重算时 480 km 两行分区仍异号。这些是单独的数值检查，未把它们合入上面的界。S10 的上层可能局部为正，不能沿用单调论证。例如原网格统一取 −0.80% 时，非洲约在 518.86、566.10 km 两次过零，在 541 km 约为 −0.00027%，很接近零。阈值上下界由本次检验选取，不代表层析模型的已知误差。

### 波速振幅改变时重新划区

另做一组整场缩放试验。令 $a>0$，在热项和掩膜里都以 $av$ 替换 $v$。这一次固定划区判据 $av<-0.65$，等价于在原网格用 $-0.65/a$，不再另外放宽阈值。在 `threshold_stats` 的两个相邻跳点之间，掩膜、成分项、质量分母不变，热项随 $a$ 线性变化。截取与 $[0.90,1.10]$ 相交的所有区间，计入两端单侧极限及分界位置的 32 个角点。480 km 时，F10V1 和 F10V2 的非洲平均上界约 −0.02868%、−0.00171%，太平洋下界约 +0.01148%、+0.01596%。在 0.85、0.90、1.10、1.15 四处，以名义深度界面直接重建速度场、掩膜并积分作对照。缩放不代表真实速度结构、边界地形或黏度的不确定度，也没有重新估计速度标度。

### 误差检查

本节 `windows.py` 的地理结果为浮点数值界。另文的[联合检验](joint_signs.md)对它所列的判号问题给出有理数界。计算中检查面积归一、区域可加、全球密度去均值、直接网格与分解一致、逐格与排序计算一致。用汇总 CSV 与原始网格分别查 453 个窗高（0.5 至 890.5 km 步长 2 km，另加 191、240.5、390.5、391、480、891、2000/3 km，含重合点）。均值最大绝对差低于 $10^{-11}$ 个百分点，六个名义过零点按五位小数输出，与全精度相差不足 $6\times10^{-6}$ km。

本次还在临时副本中删除 S3 第 4 行、用第 5 行重复替代第 4 行、仅互换第 4 和 5 行最后一格。前两项触发行键检查，最后一项保留所有边际频数仍触发手录摘要检查。另试 A–E 各改动一个输出数字、颠倒径向上下界、权重取负或超过 1、用错误的 PDF 版本、取空掩膜，均被拒绝。

下面这段短检验从仓库根目录运行。它复现上述两条积分路径的比较，并在内存中做保留所有柱高的换格反例。

```sh
A=problems/deep-mantle/files/deep-mantle-table-audit
PYTHONPATH="$A" .cache/venv/bin/python -B - "$A" <<'PY'
import sys
from collections import Counter
from pathlib import Path
import numpy as np
import papers, trace, windows

tab = trace.read_rows(Path(sys.argv[1]) / "intervals.csv")
grid = windows.load(Path(".cache/sources/tx.nc"))
segments = windows.slices(grid)
errors, shifts = [], []
for h in [*np.arange(.5, 891, 2), 191, 240.5, 390.5, 391, 480, 891, 2000/3]:
    direct = windows.summary(windows.integrate(segments, h))[1]
    small = np.array([trace.values(tab, h, s) for s in trace.MODELS]).T
    errors.append(np.max(abs(direct-small)))
for j, s in enumerate(trace.MODELS):
    for i, region in enumerate(trace.SECTORS):
        roots = windows.roots(segments, i, np.eye(7)[4+j])
        approx = trace.zeros(tab[region], s)
        assert len(approx) == len(roots)
        shifts.extend(abs(x-y) for x, y in zip(approx, roots))
print(len(errors), max(errors), len(shifts), max(shifts))
assert max(errors) < 1e-11 and max(shifts) < 6e-6

src = papers.verified(Path(".cache/richsup.pdf"), papers.SUPP)
page = papers.text(src, 9)
papers.parse_table(page, "S3")
rows = [r.split() for r in page.partition("Table S3:")[2].splitlines()
        if len(r.split()) == 9 and r.split()[0] in papers.MODELS]
before = list(map(Counter, zip(*rows)))
rows[3][-1], rows[4][-1] = rows[4][-1], rows[3][-1]
assert before == list(map(Counter, zip(*rows)))
try:
    papers.parse_table("Table S3:\n" + "\n".join(" ".join(r) for r in rows), "S3")
except ValueError as exc:
    assert "transcription" in str(exc)
    print("PASS", exc)
else:
    raise AssertionError("undetected swap")
PY
```

## 项目内资料

以下均按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 署名链接。第一项为验证对象，第二项供对照，第三、四项用于核对分区和先前的读表范围。最后两项提供图注线索和待查问题。

- GavinNull 的[《三篇论文推断的密度不是同一个量；自拟算例中底层权重超过 0.25 即变号》](../../entries/deep-mantle-paper-table.md)
- Ephemeral6 的[《部分一致：算例和 Koelemeijer、Lau 引文无误，Richards 部分未核对》](../../entries/20261226-151758-ephemeral6-767b.md)
- dainuofei 的[《在 SP12RTS 背景下，抬高层顶削弱了地幔底部增密对振动预测的改善》](../../entries/stoneley-depth.md)
- GavinNull 的[《独立复算成立：SP12RTS 下抬高层顶削弱底部增密的留出改善，二阶检验中转为变差》](../../entries/20261226-134121-gavinnull-0687.md)
- dainuofei 的[《同一网格上表面潮汐导数完全相等，液核的一阶响应仍可相差 1500 多倍》](../../entries/tidal-depth.md)
- Ephemeral6 的[《入门阅读：Lau 2017“底部约 350 km 重约 1%”出自哪张图表？》](../../entries/deep-mantle-lau-fulltext.md)
