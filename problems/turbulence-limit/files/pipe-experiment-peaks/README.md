# 圆管近壁轴向方差峰的复算

本目录附于[研究记录](../../entries/pipe-experiment-peaks.md)。输入是第三方论文、统计剖面和罗马 DNS。原文图号与页码、实验条件、短引和必要峰值见记录。这里给出获取与校验程序、确定的图轴和符号规则、条件计算及三张自制概要图。PDF、原图、ZIP、逐点剖面和稠密复算结果均不随附。

**先选复核范围。** 只核罗马两律、NBS 低档下界和历史实验，可全用明确开放的文件。检验全部热线测点的误差棒另需 Fiorini 论文。只有核对两套档案或完整图读才需相应的其他输入。每条命令中的 `--download` 都是可选的主动下载。请在符合下方原始使用条件时选择相应路径。已有文件则按 [sources.json](sources.json) 左侧名称放入 `$D`，省略下载。

[标定偏差的推导](calibration.md)和 [calibration.py](calibration.py) 给出第二套读图与拟合。它用同一组七件输入核对棒约束，并计算允许共同偏差时各档还需要的最大调整量。末节列出本次调查参考的项目记录。

## 从仓库根目录复现

以下为单线程、非交互式命令。基础路径仅用 Python 3 标准库和支持 HTTPS 的 `curl`。实测基础路径用 Python 3.12.16，主分析用 macOS arm64、Python 3.14.9。`-B` 避免生成字节码，切勿用 `-O` 关闭断言。所有输出均留在本地，选择空的输出目录。

```sh
A=problems/turbulence-limit/files/pipe-experiment-peaks
W=.cache/pipe-experiment-peaks
D="$W/inputs"
mkdir -p "$W"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1
export MPLCONFIGDIR="$PWD/$W/mpl"
```

### 仅用开放文件

```sh
python3 -B "$A/fetch.py" "$D" --dns --download
python3 -B "$A/verify.py" --data "$D" --dns
python3 -B "$A/fetch.py" "$D" --proof --download
python3 -B "$A/proof.py" --data "$D"
```

- `--dns` 为六个剖面和六张单点谱，合计 3,867,150 字节。[verify.py](verify.py) 用不等距差商取三点峰，用中心化求和拟合，不调用主分析。22892 的 B–E、B–F、B–G 间距应约为 0.587730、0.433481、0.273674。逐行壁波长换算的 $D(15,21)$ 约为 0.98734–1.01000。
- `--proof` 为 B、C 剖面与两张谱图，共 4 件、5,891,515 字节，已有者不重取。[proof.py](proof.py) 全程用整数和有理数作界，打印固定位置混合下界 7.59965867 和五段同步重标下界与余量。此命令只核模型，图读上限和参考区间是外部前提。
- 下方 `--open` 取这两类的并集和两份 NBS 扫描件，共 16 件、12,795,467 字节。安装图读依赖后，用 `laufer.py` 从扫描件自动复核，预期约为 $6.855@17.16$ 和 $7.001@14.40$。

### 图读依赖

已有环境可将 `P` 设为其解释器路径。以下安装例使用 `uv`，只对新环境执行。标准库路径无需安装下列包。

```sh
P="$W/env/bin/python"
uv venv "$W/env" --python 3.14
uv pip install --python "$P" numpy==2.5.5 scipy==1.18.1 matplotlib==3.11.2 PyMuPDF==2.3 Pillow==13.0.0
python3 -B "$A/fetch.py" "$D" --open --download
"$P" -B "$A/laufer.py" --data "$D"
```

### 两个独立的缩小范围复核

```sh
python3 -B "$A/fetch.py" "$D" --bars --download
"$P" -B "$A/bounds.py" --data "$D"
"$P" -B "$A/calibration.py" --data "$D"
```

`--bars` 只需六个剖面和 `fior.pdf`，7 件、16,101,181 字节。重新提取 11 组原测与修正图、五档共 224 个点的综合误差棒，窗口内取峰，无需大谱图。预期峰差 0.531941。两式在 `BG_window`、`BG_all`、`BF_window`、`BF_all`、`BE_window` 都是 `YYYYY`，`BE_all` 为 `YYY--`。最后两档的对数 / 幂律预测分别有 3 / 14、20 / 17 个越界点。输出的 `Cut templates too` 再把测点模板限制在拟合所用档次，对两律仍得相同判定。`--bars` 与下面的 `--small` 可各自单跑。

`calibration.py` 先用两端刻度重读图 4.7、4.8 与附录 A 的相关图，再与 `bounds.py` 的五刻度读图计算互核。预期 180 个反算、12 个共同增益检验全部通过。B–F 的共同偏差预算反转点约 1.65376%，改变修正图读数后落在 1.52% 到 1.79% 内。B–G 的半极差打平位移约 0.05258 pt。下方全量命令另用 `--audit` 把对照对象换成已生成的 `audit.json`。全量输出的小数位与内存原值可能不同，程序打印两条路径各字段的最大差。

```sh
python3 -B "$A/fetch.py" "$D" --small --download
python3 -B "$A/verify.py" --data "$D"
```

`--small` 取 12 件罗马小文件和两份实验 ZIP，共 14 件、3,907,411 字节，只需标准库。预期看到 27 条档案剖面、1144 行、24 个有包围的最大值。Hi-Reff 两版主窗各 85 点，59 对同时同位同值，七档离散峰高相同。这里不读 PDF。

### 全部输入与离线复算

以下首条下载所有尚缺的输入，其中有仅供特定使用的版本，请先读使用条件。如果只做上面的局部核验，到该步骤即可结束。

```sh
python3 -B "$A/fetch.py" "$D" --download
python3 -B "$A/fetch.py" "$D"
"$P" -B "$A/analyse.py" --data "$D" --out "$W/run1"
python3 -B "$A/checks.py" "$W/run1"
python3 -B "$A/verify.py" --data "$D" --audit "$W/run1/audit.json"
"$P" -B "$A/calibration.py" --data "$D" --audit "$W/run1/audit.json"
```

28 份输入合计 443,737,809 字节。清单中的文件名、字节数和 SHA-256 锁定本次读取版本。下载器只访问清单里的 HTTPS 链接，以临时文件接收并校验。遇到失效链接、限流或 HTML 页面，可从同一作者存档手动取对应版本。若散列不同，需先检查列名和图版是否改变。程序按成员名直接读 ZIP，流式解压六个谱图，只保留各自最近壁面的 62 层，不把解压后的谱图写到磁盘。

[analyse.py](analyse.py) 检查输入哈希、表列、图框、符号对应和合成算例，之后把 `audit.json`、9 张 CSV、5 张 PNG 写进空目录。[checks.py](checks.py) 另查本文特定版本的经验结果，若失败请保留数据核对。`verify.py --audit` 另比 30 个顶点、三次拟合、六张单点谱和六对峰差的算术。需独立核验图读时，请按下面的行号、图版和坐标回看原件。

```sh
"$P" -B "$A/analyse.py" --data "$D" --out "$W/run2"
diff -qr "$W/run1" "$W/run2"
"$P" -B "$A/figures.py" --input "$W/run1/audit.json" --out "$W/redraw"
for g in comparison sensitivity nbs peaks pairs; do
  cmp "$W/run1/$g.png" "$W/redraw/$g.png"
done
for g in comparison sensitivity nbs; do
  cmp "$A/results/$g.png" "$W/run1/$g.png"
done
```

同一环境重复和重画均期望无差异。不同环境的浮点末位、字体或 PNG 编码可能不同，先比较输入哈希、索引、点数和可行性。JSON 最多 11 位有效数字，普通 CSV 浮点字段最多 8 位。**不要把 `$W` 复制进附件。** 例如离散最大、相邻横坐标和抛物线顶点合在一起能反推两侧读数。成套坐标、邻点诊断、分面图 `peaks.png` 与 `pairs.png` 仅供依原条件本地核查。

## 来源与使用条件

- S. Pirozzoli、J. Romero、M. Fatica、R. Verzicco、P. Orlandi，[罗马光滑圆管库，2024–2025](https://newton.dma.uniroma1.it/pipe/README.txt)，数据 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。B–G 各取 `Pipe_profiles_Retau*.dat`、`specth_map_Retau*.dat.gz` 和 `specth_Retau*_yp15.dat`。依据 [Pirozzoli 2024](https://doi.org/10.1017/jfm.2024.467)、[Pirozzoli、Wei 2025](https://doi.org/10.1017/jfm.2025.264)、[Pirozzoli 等 2021](https://doi.org/10.1017/jfm.2021.727)。本文重选峰、插值和计算探头响应。
- `spr.zip` 为 [Princeton Superpipe 光滑管 NSTAP 档案](https://smits.princeton.edu/superpipe-turbulence-data/)，M. Hultmark、M. Vallikivi、S. C. C. Bailey、A. J. Smits，[2012](https://doi.org/10.1103/PhysRevLett.108.094501)、[2013](https://doi.org/10.1017/jfm.2013.255)。该页公开下载，未见明确再分发许可。按 JFM 组号读取。`Superpipe`、`Willert_Superpipe`、`facilities` 和 `sensors` 的 NSTAP 行为本地重算。
- `hi.zip` 为 M. Ono、N. Furuichi、Y. Tsuji，[Turbulence statistics at Hi-Reff](https://doi.org/10.57765/2003450)，[AIST 2026-07-27 发布](https://aist.repo.nii.ac.jp/records/2003450)，数据 [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/)。[权利字段和版本](https://aist.repo.nii.ac.jp/api/records/2003450)要求哪怕只用一部分也引用 DOI [10.57765/2003450](https://doi.org/10.57765/2003450)。本次 ZIP 的 `version_id` 是 `ee100877-42db-4fa9-9ea9-1e639e8211d2`。选轴向分量、按窗重取峰、反算壁单位、比较两版并按测点作图。涉及 `HiReff`、`version_matches`、`facilities`、`Ono*registration`、`sensors` 以及相关本地输出。依据此许可使用原数据须遵守非商业条件，不能把所依赖的许可转授为 CC BY。
- `ono.pdf` 是 [Ono 等 2022](https://doi.org/10.1063/5.0084863)，[名古屋 2003799](https://nagoya.repo.nii.ac.jp/api/records/2003799) 的版本 `0f50f93f-7fa5-4343-bb91-10aa84cfa1c9`。该版标个人下载，其他用途须事先获作者与 AIP Publishing 许可。`ono23.pdf` 是 [Ono、Furuichi、Tsuji 2023](https://doi.org/10.1017/jfm.2023.842) 的作者稿，[名古屋 2009516](https://nagoya.repo.nii.ac.jp/api/records/2009516) 版本 `e59c6209-65fa-450f-9d7f-627e972d0818`，只供私人研究学习，明示限制再分发与复用。参看两条记录的 `item_9_rights_12`、`item_files`。`Ono*`、`selection`、`ldv_model.csv` 中图版的使用条件与 AIST 的 ZIP 分开。
- `fior.pdf` 为 [T. Fiorini 博士论文，2017](https://amsdottorato.unibo.it/id/eprint/8158/)，[DOI](https://doi.org/10.6092/unibo/amsdottorato/8158)。校方说明可供个人学习、研究、教学查阅和保存一份副本，保留其他权利并限制商业用途。提取程序用矢量标记、误差棒和刻度作数值对照。对应 `Fiorini*`、`timing`、`gains`、`pairs`、`friction_bounds` 等及本地 `hotwire.csv`。
- `cic.pdf` 为 [C. E. Willert 等 2017 作者稿](https://elib.dlr.de/113813/1/JFM-17-RP-0577-Rev1.pdf)，[JFM 826 R5](https://doi.org/10.1017/jfm.2017.498)。另一个[逐点存档](https://doi.org/10.26180/5b46578964c4e)标 CC BY 4.0，[v3 的五文件元数据](https://api.figshare.com/v2/articles/6807110)要求同时引用相应 JFM 文章。[澳大利亚研究数据目录](https://researchdata.edu.au/near-wall-statistics-40-000/1332880)也收录该资料。整包请求返回空响应或 HTTP 502，逐文件下载重定向后未完成 TLS 连接。未取得可验证的逐点表，程序未用这些文件。`bellani.pdf` 为 [G. Bellani 等 2026 会议稿](https://doi.org/10.55037/lxlaser.22nd.179)。`cosma.pdf` 为 [S. Richter 等 2021，GALA 论文 24](https://www.gala-ev.org/images/Beitraege/Beitraege2021/pdf/24.pdf)。三份 PDF 对应 `Willert*`、`Bellani*` 和 `CoSma`，未核到涵盖图版再分发的开放许可。Monash 数据的许可只针对相应数据。
- `laufer53.pdf`、`laufer.pdf` 为美国 National Bureau of Standards 的 John Laufer 撰写的 [NACA TN 2954 (1953)](https://ntrs.nasa.gov/citations/19930083975) 和 [TR 1174 (1954)](https://ntrs.nasa.gov/citations/19930092199)。NASA 两项都标明美国政府作品允许公开使用。读取的是 University of North Texas 存档的[早版](https://digital.library.unt.edu/ark:/67531/metadc57194/)和[后版](https://digital.library.unt.edu/ark:/67531/metadc60553/)。后版调整了图形和标记，未计作新测次。
- 记录及原创说明、代码、计算和作图由 dainuofei 使用 OpenAI Codex (GPT-6) 制作，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提供，范围限有权授予的部分。第三方资料各循原条件。区分孤立事实、原著表达与数据库中的受保护部分。本记录不对原表、原图、数据库或任何受原许可约束的衍生部分另行授权。许可条款见 [BY 第 2–4 节](https://creativecommons.org/licenses/by/4.0/legalcode.en) 和 [BY-NC 第 2–4 节](https://creativecommons.org/licenses/by-nc/4.0/legalcode.en)。

**清单之外的人工核对。** `sources.json` 仅锁定程序实际读取的 28 件。下列文字依据采用原件页码或章节，未把网页响应当作带哈希的论文。

|材料|核对位置和用途|
|---|---|
|[Princeton](https://smits.princeton.edu/superpipe-turbulence-data/)、[PRL 作者稿](https://link.aps.org/accepted/10.1103/PhysRevLett.108.094501#page=3)、[JFM 原刊页镜像](https://scispace.com/pdf/logarithmic-scaling-of-turbulence-in-smooth-and-rough-wall-2o39ygbo2d.pdf#page=4)|PRL 表 I、图 2 和 JFM pp.379–382 表 1–2、图 2 核对工况、长度、最近位置和误差。JFM 图 7、第 3.3 节核对可辨峰的范围。网页供档与文章图版分开|
|[Smits 等 2011](https://people.eng.unimelb.edu.au/imarusic/publications/Journals/Smits_JFluidMech_2011.pdf#page=8)、[Smits 2022](https://doi.org/10.1017/jfm.2022.83)|前者 pp.47–49 式 3.6、3.8、3.10–12 核对参数和指数外加一。后者第 5 节讨论高雷诺数下的分辨率|
|[Örlü 等 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5311457/)、[Furuichi 等 2015](https://doi.org/10.1063/1.4930987)、[Monkewitz 附录 B](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/asymptotics-of-streamwise-reynolds-stress-in-wall-turbulence/FF726964113F585141827531E0C7D3F7)|分别核对第 2(a) 节及图 5，第 II.A、B.1 节和跨装置对照，均不增加独立峰数|
|[罗马说明](https://newton.dma.uniroma1.it/pipe/README.txt)|2024–2025 常规 B–G 的工况表、单边谱定义、文件列与作者引用要求。剖面文件头的 $r$ 另存 `header`，谱首模反算另存 `r_spec`|

概要图 `comparison.png` 左图仅复用主表四个已引峰值，罗马数据重新拟合，右图由同组读数求差并逐次更换训练集。`sensitivity.png` 画所需倍率相对于容许量的比值。`nbs.png` 用罗马数据及两版美国政府报告的换算。每张均按本记录定义另作。

## 从数字回到输入

正文表格用 $P@x$，表示方差值及其壁距。输出字段 `y` 表示 $y^+$，`re` 用半径。均方根不能直接作 `P`。下列数据路径只引用原文，读图数值与表中条件分开。PDF 页码从 1 起，引用图号以主文原件为准。

|问题|文件和键|原始位置、取值规则|
|---|---|---|
|主峰、位置、重新开窗|`hotwire.csv`、`nstap.csv`、`ldv.csv`|`measure.py` 构建剖面，`physics.summary` 计算。`total` 包含窗外点，`n` 只数主窗，`row1` 是数据区从 1 起的行号或标记按壁距排序后的序号|
|如何解释最大值|三个表的 `status`、`P`、`y`、`qP`、`qy`、`lnP`、`lny`|`empty` 窗内无样本，`edge` 最大点缺一侧，`bracketed` 窗内两侧都有邻点。只有最后一种试作三点顶点，`q` 用实际坐标，`ln` 用对数坐标。`margin` 是与较高的相邻点之差，`secondGap` 是与全窗次高之差|
|窗口、长度、摩擦速度|上述三个表的 `w3_30_` 等、`L`、`re_star`、`re_uv`、`re_y`|分别为改窗结果、壁单位探头长度、印刷黏性长度反算、文件给的 $u_\tau R/\nu$ 和逐行 $x/(y/R)$ 的中位数。无对应输入留空。`minus5um_` 和 `plus5um_` 仅平移位置|
|传感器匹配|`sensors.csv`|`point_P` 及 `wire_P` 都在该组实测位置重新选峰。`at_exp_y` 为实验最大点位置，`point_at_exp_y` 与 `wire_at_exp_y` 在该处取值。单热线的实验位置用原测点，`n_corr,point_P_corr,grid_offset_corr` 在修正图自身坐标上计算。`corr_at` 是实测修正峰位。`G_fixed` 始终是 G 模板，`*_template` 的差值在 G 以上不能当作同雷诺数误差|
|哪几组是换探头|`pairs.csv`、`pair_tests`、`floors`|按 Fiorini 图 4.20–23 分组。原测降幅为短减长，`excess_log` 为预测降幅减观测。`corr_long_minus_short` 为修正后的长减短。`floors` 允许组内共同平移，`raw` 用原测和滤后，`corr` 只比拟合峰高，`corr_grid` 加修正图网格偏移，`corr_raw_grid` 改加原测图网格偏移。`training` 标 B–G、B–F、B–E|
|水管及光学响应|`ldv_model.csv`、`piv.csv`|LDV 同一行的原测与修正符号可在不同位置，`disk` 在原测位置计算。`disk90`、`disk110` 和 `disk_left3px`、`disk_right3px` 为单因素变化。PIV 两年各按图号列，2026 多个曲线同色也分列，表中未强配红实圆|
|其他|`audit.json`|保留上述表的来源、额外的重配和阴性对照。`DNS`、`laws`、`BE_control`、`design`、`planning` 涵盖基线和设计。`facilities` 是同档跨装置的比较。`gains` 和 `friction_bounds` 区分整档方差倍率与摩擦速度|
|哪些点限制倍率|`gain_tests.csv`、`gains`、`common_gain`|3 种训练 × 2 种约束 × 5 档 × 2 条律 × 3 种目标。`_grid` 用修正图网格及可用到 G 的模板，`_cutoff` 将模板也截到拟合末档，`_ideal` 不加测点偏移。`template` 标所用模板。`first_shift_pt` 是二分所得的左右界|
|标记回投|`trace.csv`|本地符号和棒端定位，含输入、页、子图、尺寸、符号、坐标、轴锚、读法、遮挡备注及 JSON 索引。索引从 0 起，PDF 页从 1 起|

**Superpipe。** ZIP 内 `Smooth pipe data/Properties__Case1.txt` 至 `9` 及相应 `Statistics_Case*.txt`。后者第 1 列必须连续，第 2 列用米，第 3 列为壁距，第 5 列已是无量纲方差。`file_line=row1+1` 为实际文件行。2013 表 1 另作人工核对。图中误差按表 2，未另叠加摩擦速度项。`Willert_Superpipe` 将 2017 图 5 下半两色圆点反投到这套数据。横轴 $10^0$ 刻度在 155.8454 pt，每十倍 50.88815 pt。两个图例圆点在零线下方，另排除圆心越出右框者。

**Hi-Reff。** ZIP 两个 `Streamwise component YYYY/Ret*.txt` 目录。`tag` 是文件名后缀。首三行为单位、工况和列名。`version_matches` 按相同档位配对，`paired` 是主窗内数值坐标与方差都相同的点对数，`sameV` 只比较不同方差数值的集合。`worst_row` 指壁距与半径比反算相对差最大的行。2023 的三处超过 0.1% 者为 `Ret6000` 数据行 42 和 `Ret11000` 数据行 42、43，均在主窗之外。`file_line=row1+3` 是文件行。`U_peak_m_s` 仅在有均速列的 2022 档计算。`D_lo,D_hi` 用表头各末位半单位的独立区间反推内径。`nominal` 来自 2023 稿第 5 页 181–184 行。图 7 倒数第二档另取图例 14450。

**图轴与读数。** `digitize.py` 和 `timing.py` 的数字定位参数只对应清单中的文件。PyMuPDF 矢量坐标为左上原点、点（pt）单位，除 NBS 扫描件外，点阵图直接取嵌入对象，以左上角为像素 (0,0)，向右、向下为正。不用浏览器缩放后的坐标。对数横轴按 $10^{(X-X_0)/h}$ 或相应两端比换算，$h$ 为十倍间距。用上下刻度换算线性纵轴。轴、图例与搜索区在源码中明列。点阵图只保留两处被遮挡棒帽的人工端点，需先检验该处墨迹。图素检查不能自动判断遮挡处哪个形状在最前面。

- Fiorini 论文 PDF 页比印刷页大 11。`fiorini` 用第 88、89、90 页菱形和第 141–143 页右图误差棒。五个实刻度拟合对数轴，图 4.7 与 4.8 纵轴为 2–11，图 4.9 为 4–16。`fiorini_other` 用第 101、102 页的菱形、斜叉、圆与方块，排除图例，要求修正线与标记按个数和位置唯一配对。圆心与线顶点允许 0.18 pt，其余 0.015 pt。23049 组最后两个顶点次序反向，均在 $x>4600$，按横坐标重排。`Fiorini_checks` 给出配准距离、独立峰图差异、分母改取离散最大值及故意改错式 4.3 参数符号的对照。表 2.2 的 11 行由 `wire_specs` 读取。式 4.4 的 $+1$ 在这版 PDF 中排入指数，`max_err_print` 用常数分母 16 作对照。`max_err` 按 Smits 等式 3.11 取指数外加一，用原测横坐标选窗、配对修正线位置计算形状和 $V_m(15)$ 插值。`_rawx` 改回原测位置，`_vmax` 用原测峰作分母，`circle_down_017pt_max_err_vmax` 为圆心偏移试验。
- `timing` 在 PDF 第 136–138、140 页按每幅图的刻度独立标定误差棒。两竖段交点给中心，另两端给下、上界。A.3、4、5、6 是有量纲图。A.8、9 及综合棒是壁单位图。`T80_div1` 等表示用图注或表中秒数除以一个或两个 $R/U$。`max_dlogy` 对照图 4.7，均速图与方差图另检验 $|\Delta\ln y|<0.00015$。`components` 中成对数值按图示向下、向上。`d` 是假设对称摩擦速度扰动，由不对称半宽反算的大小，不是另一次实验测得的数。
- Ono 2022 的 PDF 第 8、9、11、12 页分别取图 3、4、7–8、9–10。图 3b 实心符号，3c、3d 用不同尺寸的放大框，分别以 10–100、6–11 校准。图 4 的九组分别用三对坐标框，横轴每十倍约 349.5 像素。只读能辨认的近峰符号。图 8a 低五档遮挡严重，不补齐单支原测峰。图 9 的黑圆以两帽中点重读，同色点作检验。图 10 以橙、绿连通区域复核二次引用，阈值 30、60 两次检查。图 7 同色检验只要求 ±3 像素方框内有至少一个像素的 RGB 三通道与图例各相差小于 20。2023 的 PDF 第 6 页图 2a 用较大开口符号，要求半径 11.5 像素内至少十个像素、各通道差小于 35。两者都另做错色检验，不能单靠色块判定数据版本。2023 第 8 页图 3a 只读黑三角的上下帽。
- `ldv_marks.py` 的图 3、4 匹配各自图例的三角、方、菱形。用 25×25 像素模板内的平均深色度减去邻接外圈均值的 0.4 倍。三角形在外框中心向下 2 像素取近似重心。实心、空心最低分分别 0.71、0.51。不同形状中心相差均不超过 6 像素时去掉低分候选。只选峰区可辨的最高标记，`near` 留下垂直相差不超过 6 像素的其余候选。此法未证明没有漏点。
- 图 8a 高四档用图例模板、实心分数大于 0.90。图 8b 同形按长度排序作假定配对，半灰点用两幅之间的图形匹配，末档黑圆取距离变换中心。`selection` 比较保留第一支、前两支、三支的算术平均。图 8b 按式 17 反算时，`Ono_Fig9.inferred_mean_delta` 用图 9 自己的横坐标，`selection.figure8b` 用名义 20750。
- 图 9、10 及 2023 图 3a 据标称位置在 ±11 像素内寻找深色竖棒和端帽。图 9 第一上帽取墨迹 (267,391)，第五下帽取 (510,290–291) 的中间纵坐标，`trace.csv` 中 `X` 为竖棒横坐标，手工覆盖只改 `Z`。检查 2023 图 2a 最高档，另从右侧图例中心 (2108,253) 取 23×23 模板。将 $5\le x\le1500$ 的点投至 $(215.5+252.86\log_{10}x,712.5-672V/11)$，每轴平移至多 2 像素，取绿色墨迹各通道差不超过 32 的最高命中比例。`down35` 为错位检验。
- Willert 2017 稿第 7 页图 5 为放大框线迹，第 8 页图 7 为五档主图和插图的彩色棒。`curve15` 以对数横轴在线迹上内插。`scenario15` 只是在 15 处用表中滤波与噪声百分数作情景换算。Bellani 2026 的第 9、12、13 页读矢量曲线，第 10 页图 7 的红实圆用原图 1084 像素宽、两轴均为对数的标度。对红色与绿色通道差用两个阈值，取闭运算后距离变换的局部极大，内半径至少 11 像素。`Bellani_Fig7_candidates` 的多个中心可能来自同一簇，不能数作不同测次。图 8 右面板用菱形四尖角中至少三个距目标颜色不超过 2 像素判命中。颜色互换是阴性对照。`vector_sensitivity` 给出矢量坐标单移 0.1 pt 的量级。`filter_loss_pct` 存 Willert 表 1 负号滤波项的正幅值。图 6 颜色与标称用图 7 两图反读的横坐标另验。Bellani 的图 6 与 8 在 $11\le x\le40$ 重采 100 个等对数位置比较。图 7 叉号另用 25×25 斜叉模板，不以叉号替代实圆。
- Richter 等 2021 图 5 的嵌入位图为 1479×849 像素。只在空心环处找中心。`cosma` 比较两个环形响应阈值，以 1/8 像素步长细化峰位。对每个候选的纵坐标容许 1 像素误差，于是相差 2 像素之内者都可能并列。

`trace.csv` 字段 `axis` 把各类定位参数按下表次序保留。`X,Z` 均向右、向下为正。可按 `audit_key` 跳回对应数据项，并与原件上的符号和棒帽核对。行号和标记顺序是定位依据，不代表独立测次。

|图版|轴参数和读法|
|---|---|
|Fiorini 图 4.7–8、4.20–23|`[left,step,top,bottom]`，$x=10^{(X-left)/step}$，$V=2+9(bottom-Z)/(bottom-top)$|
|Ono 图 3、4|`[left,step,top,height]`，对数横轴起点 1，图 3 放大框起点 10。通常纵轴自上而下 14 至 0，放大框 11 至 6|
|Ono 图 8a、8b|`[left,step,base,unit]`。8a 为 $r=1000\cdot10^{(X-left)/step}$，$V=6+(base-Z)/unit$。8b 横轴起点为 1，偏差比例为 $(base-Z)/unit$|
|Ono 图 9、10 与 2023 图 3a|参数顺序同上。横轴起点分别为 1000、100、1000。高度为起点 6、11、11 分别加 $(base-Z)/unit$。两端均值为中心，差的一半为半棒|
|Bellani 图 7|`[left,right,bottom,top]`，双对数轴分别为 $10^3$ 到 $10^5$、7.5 到 11.5|
|NBS 四张扫描图|`[corners,counts,steps]`，含四个框角、网格数和每格单位，实际以邻近拟合网格线内插|

## NBS 历史对照的复核

`laufer.py` 从两版报告独立读图。`NBS.cases` 中每行对应一个中心线雷诺数，`point`、`short`、`long` 依次为未滤、取报告线长范围下端和上端的 DNS 预测。每个数组依次列重选的峰位、峰值、实验峰位置的预测。`NBS.curve` 是 31 个假设物理线长的计算结果。`equal_length` 依次对实测升幅、改用高档次大点和零增长求一个解。只要求两端异号且解代回相合，没有假定整个区间单调，也未估计哪个长度更可信。

**标记。** 各页以 300 dpi 灰度渲染，128 以下算有墨。`FRAMES` 依次指定 1953 年 PDF 第 30、34、53 页图 2、6、25 和 1954 年第 20 页图 25 的框角、格数与刻度。用每条网格线沿程的墨迹拟合斜率和截距，剔除标记、缺口，在邻近两条线间内插，另只用外框换算作对照。`REGIONS` 给出搜索框。以实心、空心两种圆和空心方块匹配局部极大，排除图例与其他分量，未内置逐点初值。图 25 只取轴向分量，1953 年低档为空心圆、高档为实心点，1954 年高档改用空方块。每一中心周围 ±5 像素比较边缘、填充和外圈。另查中心 7×7 像素的墨迹，早版实心点均超过 95%，空心符号均不足 70%。网格穿过圆心时也可能有墨，需借另一版本复核。搜索半径改动 1 像素，中心变化至多 3 像素。`detection` 给出两版结果。图 6 高档的峰附近符号相连，位置核对只用另外三个孤立点。符号配准只能做读图检查，绝不据此增加样本量。

**压降。** 用图 2 压降符号中心的两个坐标回归。另试过原点、只取后七点、后七点改用 24 英寸的名义间距、逐点留一和只用外框定轴。各中心横纵各试移 −3 到 +3 像素，逐一算 49 个整数位置，横、纵坐标变化均在 0.03、0.0006 以内。再每点各放宽到这两个半宽。设 $X_{ij}$ 和 $Y_{ij}$ 为两个点按横坐标升序的横纵坐标之差。这里所有差值在各自范围内仍为正。带截距斜率等于 $\sum_{i<j}X_{ij}Y_{ij}/\sum_{i<j}X_{ij}^2$，取分子下端和分母上端得保守下界，反之得上界。按 $r=(Re_c/2)\sqrt{s/8}$ 换算，得到 `re_3px_box`。这个范围只针对读数，未估计摩擦速度的物理误差。更紧的 `re_corners` 以十位小数中心为输入。记 $X_i=x_i-\bar x,Y_i=y_i-\bar y$，则斜率对纵坐标的导数为 $X_i/\sum X_j^2$，对横坐标为 $(Y_i-2sX_i)/\sum X_j^2$。以双倍半宽包住去均值坐标，用粗斜率界的两端检验各偏导符号，符号不变即可逐坐标选最不利端点。分数运算后用整数开方将 $r$ 的两端向外取到小数点后四位。

**任意允许线长的低档下界。** 以下在图上给出的壁单位中算。把 $r$ 变化仅用于 DNS 选取和线长换算，不再重新标定图上坐标。原测峰附近取 $x\in[16.9,17.4]$，$1000\le r\le1100$，则 $\ell^+\le1100\times0.025/4.86$。单模 $t=\pi\ell^+/\lambda^+$。令 $a,b$ 独立均匀分布于单位区间，$(\sin t/t)^2=E\cos(2t(a-b))$。用 $1-\cos z\le z^2/2$ 和 $E(a-b)^2=1/6$，损失率在 $[0,\min(1,t^2/3)]$。用最大长度逐模取上界，乘非负谱求和，得各谱网格点损失 $D_j$ 的上界 $M_j$。这里不需要损失随长度单调。

对 B、C 两个 DNS，所考察的 $x$ 区间各在一个剖面网格单元及一个谱网格单元内。剖面 $V(x)$ 和谱图样条权重 $w_j(x)$ 分别为一个三次多项式。权重由对单位矩阵各列做同样三次样条得到。区间 $[a,b]$ 长度 $h$ 上任一这样的多项式 $p$ 的 Bernstein 系数依次为

$$
p(a),\quad p(a)+hp'(a)/3,\quad p(b)-hp'(b)/3,\quad p(b).
$$

第 $k$ 项分别记为 $V_k,w_{jk}$。基函数非负且和为一，故整个区间上都有

$$
V(x)-\sum_j w_j(x)D_j\ge
\min_{0\le k\le3}\left(V_k-\sum_j\max(w_{jk},0) M_j\right).
$$

主计算的 `low_bound` 用双精度检查 Bernstein 重建。另由 [proof.py](proof.py) 直接读 B、C 两件剖面和两件谱图，以表内十进制数为精确输入。用 Machin 公式 $16\arctan(1/5)-4\arctan(1/239)$ 分别取前 15、6 项，为 $\pi$ 取上界 $\pi_u$。记首模壁波长为 $\lambda_1$，上端无量纲长度为 $L$。在谱层 $y_j$，置 $K=(L\pi_u/(\lambda_1-2\pi_u y_j))^2/3$。对第五列 $a_n=nE_n$，在 $Kn^2=1$ 处分段，对前段 $a_n n$ 和后段 $a_n/n$ 分别向上取整至 $10^{-18}$，前段再乘 $K$。求和给出 $M_j$。每档只用与主程序相同的 62 层近壁谱，未假定线长和损失单调。

三次样条采用 not-a-knot 端点条件。解一阶导数的三对角方程，逐列对基向量构造插值权重，另检验 0–3 次单项式。分段时在两套网格的所有内结点切开。B、C 固定位置下界大于 7.11084555、7.68612285。各段均查明 C 下界高于 B。因 $10000^{10000}>11322^{8497}4956^{1503}$，$r\ge1000$ 时 C 的对数插值权重大于 0.8497，固定位置混合下界大于 7.59965。

同步重标另假定 $1055\le r_0\le1056$，至少有一处原测位置在 [16.9,17.4]，所有候选原测方差不超过 6.890。对每段 $[l,h]$ 取位置 $[16.9l/1056,17.4h/1055]$，上限长度 $h\times0.025/4.86$，观测上界 $6.890(1056/l)^2$。五段最小余量出现在 [1000,1004]，向下取八位小数为 0.02491048。这里只给指定模型和假设下的界，不涵盖文件自身舍入误差或原实验误差。`NBS.separate` 另以浮点求高档绝对匹配线长及低档区间外的示例根。

## 条件计算与对照

1. `physics.py` 先检验窗外更高峰、窗边、空窗和非等距抛物线。用无噪声合成数据分别检验两式。主拟合用 B–G 的三点峰等权最小二乘。另用同组网格峰、B–F 及 B–E 的三点峰重算。精确落在六个锚点时直接读对应档，低于 B 或非有限的输入拒绝处理，略高于 G 时标 `G_fixed`。F、G 的结果在本研究之前已经公开。
2. 读取周向谱图第 1、2、5 列，即波长、壁距和 $nE_{zz}^+$。检验列名、交错方向、非负性、首模半径、节点数量和谱序。按模式序号除一次，无需再乘 2 或波数间隔。每个模的当地波长为 $2\pi(r_s-x)/n$。对一段等权长度积分，传递系数为 $\sin t/t$，$t$ 为 $\pi$ 乘长度与当地波长之比。程序用数值积分正弦波作对照。`l1_slice` 对照公开的 $x=15$ 单点谱，`nearest_bias` 对比另一种三点选择。`min_rem`、`max_rem` 为剖面方差减非零模之和，未将差额自动解释成零模。
3. `compare.py` 先在各 DNS 自身的网格上插值到实验壁距，再在相邻两档的 $\ln Re_\tau$ 间插值。高于 G 的固定模板不预测高雷诺数谱。探头损失只用于周向单热线近似。`lift_P` 是给各原测值加回模型损失后重选峰。`pair_tests` 有主算法、换谱模板、壁面半径、长度变化、改用图例长度、线性或保形插值、舍去剖面与非零模之差、原测峰位置、固定 15 和三点顶点等单因素对照。共同长度倍率只是敏感性参数。
4. LDV 使用圆截面投影 $s=(L/2)\cos\theta$，权重与 $\sin^2\theta$ 成正比。以第二类 Gauss–Chebyshev 求积，64 与 128 节点作对照，另用线性均速的精确方差验证。越过壁面的截面会直接触发断言。`d_shear` 是均速混合贡献，`d_within` 是局地方差平均的变化。`PIV_span` 仅试算周向厚度，不假设三个方向滤波可相加。
5. `gains` 分别计算 `window` 和 `all`。每条记录有 `scope`、约束数 `n`、选峰数 `n_peak`、两端的控制行 `row_lo,row_hi` 和附录横坐标。`grid_source` 和 `cutoff_source` 记录测点模板来源。`cutoff_shift` 用最后一个训练档作外推时的固定模板，B–E 的五档全用 E，B–F 的五档全用 F。B–G 两个版本取同一偏移，是重复对照。主计算把图 4.7 的 $v_i$ 和附录实际两端 $l_i,h_i$ 直接比较。`recentered` 把附录半宽平移到图 4.7 中心。`g_formula` 按 Smits 理解的形状重算修正点。`outside` 数越界点，`peak_miss` 是可达峰区间到目标的距离。`common_gain` 在五档交集上二分平衡残差的两个极值，必要时取公共端点。
6. `friction_bounds` 只改变摩擦速度。对移动后始终在窗内和可能进窗的点分别作界，另在 101 个倍率上检查。最高档测点移动的偏移界取样条两端和内部驻点极值。
7. `planning` 假设按固定样本数测量，在给定原测方差 $v$ 下，用自由度 $n-1$、两尾分位数 $p=0.05/(2m)$ 与 $1-p$ 计算 $v(n-1)/\chi^2_{n-1,p}$ 等两个区间端点。二分搜索较大半宽首次低于单点预算的整数 $n$，逐一验算 $n$ 与 $n-1$。取最大值的误差不超过各点误差的最大值，由此用同一预算控制每端的峰。`hours_R`、`hours_2R` 是 37558 档峰附近单点的条件时长估算，未把不同位置当作可相加的独立证据。

### 图读扰动怎样复核

**变动倍率构造。** 固定横坐标、窗、目标，分别允许 $v_i,w_i,l_i,h_i$ 上下移动对应于 $\delta$ pt 的方差值。综合棒两端向外放宽成 $L_i,H_i$，原测范围记为 $[v_i^-,v_i^+]$。这里是“是否存在一组读数”的问题，向外取端点恰好容纳其余方向。一个 $g$ 可行，当且仅当它在所有约束的

$$
[L_i/v_i^+ -1,\ H_i/v_i^- -1]
$$

内。给定 $g$ 后各原测值可在 $[\max(v_i^-, L_i/(1+g)),\min(v_i^+, H_i/(1+g))]$ 中独立选择。修正读数取自己的端点，原测值按 $g$ 的符号和求上界或下界选择端点。由于 $g$ 和 $g/(1+g)$ 都递增，且各原测量和棒端均为正，$w_i+gv_i$ 的两条包络均随 $g$ 递增。取窗内最大仍递增。此处可行区间含零，两侧极值间可沿连续读数路径达到中间峰高。于是只算两个倍率端点就够。允许的图读范围随 $\delta$ 嵌套，`critical_shift` 在 [0,1] pt 二分 32 次。这是纵向扰动的临界值，不能解释为概率分位数。`offset_xbox` 和 `miss_xybox` 还对 G 以上四档允许原测与修正横坐标分别乘除 1.0048，锁定配对，先查主窗成员必定相同。对每个修正位置，计算 G 三次样条在该横坐标区间两端及全部内部驻点的极值。逐点下界的最大和逐点上界的最大分别包住 $S_0$，与纵移 0.1 pt 的可达区间求最小间隙。此检验不改 $r$ 或拟合系数。

**灰点权重。** 最高档保留点读数为 $a$，两灰点为 $b,c$。若灰点总权重为 $t$，两点之间任意分配，且每个读数可变化 $\epsilon=3/59.5$，所得均值在 $a-\epsilon-t(a-\min(b,c))$ 到 $a+\epsilon-t(a-\max(b,c))$ 之间。两律单增，$r$ 变化 3% 时在端点求中点范围。若上述下界高于中点上界，对数式较近。若均值上界低于中点下界，幂式较近。两种情形给出正文的保守阈值。`selection` 的 `BG,BF,BE` 各有一份 `gray_weight`、`log_if_below`、`pow_if_above`。`checks.py` 用提取的三点重算 $t=1/4$ 时的距离次序。

## 项目内的题目、方法与交叉核查来源

- Ephemeral6，[《调研题：公开的圆管实验测到的近壁峰是多少，探头多大，能否与 DNS 用同一个峰比较？》](../../entries/turb-exp-peaks.md)
- GavinNull，[《用 B–E 外推近壁峰：对数律高估 G 0.26，−1/4 幂律低估 0.105》](../../entries/20261226-075019-gavinnull-36cb.md)
- dainuofei，[《圆管近壁峰的两种增长律能否区分，取决于低雷诺数工况和摩擦速度标定》](../../entries/pipe-y5197-drift.md)
- UknownPerson，[《复核圆管近壁峰外推，负四分之一次幂式在两点平均误差上占优，F 单点对提峰方法敏感》](../../entries/20261226-132117-uknownperson-8a08.md)
- Ephemeral6，[《独立重算与 drift 一致：两律能否区分取决于最低工况和摩擦速度标定》](../../entries/20261226-151209-ephemeral6-e743.md)
- GavinNull，[《独立重算逐位一致：负四分之一次幂式两点误差更小，F 单点随提峰方法翻转》](../../entries/20261226-143259-gavinnull-5860.md)
- UknownPerson，[《管壁附近的湍流强度有没有上限？》](../../entries/turbulence-limit.md)
