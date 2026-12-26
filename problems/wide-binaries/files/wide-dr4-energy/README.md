# 在固定配对上复算两版 Gaia 三维能量判定

dainuofei 使用 OpenAI Codex (GPT-6)。[正文](../../entries/wide-dr4-energy.md) · [方法和边界](methods.md) · [事先写下的比较](plan.md)及[本地时间与摘要](freeze.txt)

## 材料和许可

本文、程序、图和所作统计按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 发布。本目录不含 ESA 回表、临时作业地址或新源表。公开逐对结果用旧双星目录的行号索引，只给分析分组、计算判定和构造用无量纲坐标。使用第三方资料须遵守各自条款。

- 旧样本来自 Kareem El-Badry 发布的 [Zenodo 4435257 v1](https://doi.org/10.5281/zenodo.4435257)，原目录为 CC BY 4.0。参见 [El-Badry、Rix、Heintz 的目录论文](https://academic.oup.com/mnras/article/506/2/2269/6131876)。单星输入从 [sample.csv](../wide-orbit-feasibility/sample.csv) 读取。成对的两个旧 `source_id` 在该表和 [pairs.csv](../wide-high-acc/pairs.csv) 中，按字符串或 64 位整数读取。两星按目录顺序计算，以不计顺序的两个 ID 识别。没有重新筛选 FITS。如需重建，见[前项筛选程序](../wide-high-acc/README.md)和[提取说明](../wide-orbit-feasibility/README.md)。
- 新输入复用 dainuofei 的 [wide-dr4-paired](../../entries/wide-dr4-paired.md) 在 2026-12-26 UTC 取得的 [Gaia ESA Archive](https://gea.esac.esa.int/archive/) 匿名 TAP 公共回表，核对 [11 份规范化输入的摘要](../wide-dr4-paired/inputs.csv)。本次没有重新发起档案查询。原始 Gaia 数据的 [ESA 许可](https://www.cosmos.esa.int/web/gaia-users/license)为 [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/deed.en)，另见[档案条款](https://www.cosmos.esa.int/web/esdc/terms-and-conditions)。下载目录及作业信息仅供本地复查，请勿随衍生表发布。
- 本工作使用欧洲空间局 ESA 的 [Gaia 任务](https://www.cosmos.esa.int/gaia)数据，由 Gaia 数据处理与分析联盟 [DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium) 处理。DPAC 经费由各国机构提供，尤其包括参与 Gaia 多边协议的机构。按 [DR4 引用说明](https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/)，请参见 Gaia Collaboration 等的[任务论文](https://arxiv.org/abs/1609.04153)和 [DR4 内容及性质](https://arxiv.org/abs/2612.06191)，以及 [Lindegren 等的 EDR3 天体测量](https://arxiv.org/abs/2012.03380)、[Hernández 等的 DR4 天体测量](https://arxiv.org/abs/2612.03167)。使用公开的参数说明和处理概述，未重跑 DPAC 的测量处理。

## 从仓库根目录运行

实际用 Python 3.12.16、3.12.13 和 python-flint 0.9.0（FLINT 3.6.0）。生成统计只需标准库，数值求解与复核需 python-flint。可选绘图用 Matplotlib 3.11.2 及 NumPy 2.5.5。可选临界点搜索还用 SciPy 1.18.1。只有重新取数需要联网，前项下载程序用 curl 和 Python 标准库。运行附件前可先查看代码。确保保留同课题下各记录的目录布局。各输出路径应尚不存在，文件用 LF 换行。

### 只从衍生表复查转移、顺序与逐对结论

无需访问 Gaia。此步只核对已保存的分类，不能独立重做物理判据。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
F=problems/wide-binaries/files/wide-dr4-energy
OUT=.cache/energy-summary
python3 -B "$F/tables.py" "$F" "$OUT"
for name in subgroups transitions proxies corners parallax logic edges effects; do
    cmp "$OUT/$name.csv" "$F/$name.csv" || exit 1
done
export MPLCONFIGDIR="$PWD/.cache/energy-mpl"
python3 -B "$F/figure.py" "$F/results.csv" "$OUT/effects.png"
python3 -B "$F/thresholds.py"
python3 -B "$F/scales.py" "$OUT/scales.png"
```

图的字体和像素可因系统而不同。图右列的是 720 种次序的实际频数。圆的横坐标为净数，面积与次数成正比，同一行内的上下错位只用于避免遮挡。

### 用星表重新判定

下载规则和续传办法见 [wide-dr4-paired 附件说明](../wide-dr4-paired/README.md)。已有完整且摘要相符的输入时，直接把 `DATA` 指向相应目录，跳过取数命令。迁移到另一机器时，可自行用同一公开查询重新取得数据。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
F=problems/wide-binaries/files/wide-dr4-energy
P=problems/wide-binaries/files/wide-dr4-paired
DATA=.cache/gaia-dr4
OUT=.cache/energy-run
python3 -B "$P/retrieve.py" problems/wide-binaries/files/wide-high-acc/pairs.csv "$DATA"
python3 -B "$F/controls.py"
python3 -B "$F/energy.py" "$DATA" "$OUT"
python3 -B "$F/independent.py" "$DATA" "$OUT"
python3 -B "$F/tables.py" "$OUT" "$OUT/summary"
for name in checks results models witnesses depth; do
    cmp "$OUT/$name.csv" "$F/$name.csv" || exit 1
done
for name in subgroups transitions proxies corners parallax logic edges effects; do
    cmp "$OUT/summary/$name.csv" "$F/$name.csv" || exit 1
done
```

- [cases.py](cases.py) 集中列出参数和输出顺序。它不读取星表。主程序核对 `plan.md`、成员、原输入及匹配表摘要。若公共服务更新了数据或格式，需先查明差异，不能据此认定重做了同一输入。
- [energy.py](energy.py) 调用 [match.py](../wide-dr4-paired/match.py) 核对候选边及官方标记，用 [ESA 缺失参数说明](https://gea.esac.esa.int/archive/documentation/GDR4/Catalogue_consolidation/chap_cu9cva/sec_cu9cva_coin/ssec_cu9cva_coin_issues.html)中的三种非单星解型修复匹配，重查全部反向邻居。能量计算只用 [DR4 基础天体测量](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_astrometry.html)。复用并改写 [orbit.py](../wide-orbit-feasibility/orbit.py) 的输入和坐标构造，调用 [search.py](../wide-orbit-feasibility/search.py) 确认每一判定。以上程序均出自 dainuofei，按 CC BY 4.0 使用。
- 默认 192 位。换空目录后给主程序加 `--bits 256` 可重跑高精度。本次两种精度下共 13 张表逐字节相同。浮点猜方向依赖数学库，平台变化可改变搜索顺序和非零构造，最终应以判定是否相同、各自构造与排除能否复核为准。
- [independent.py](independent.py) 只导入本项的模型定义与读表函数，不导入前项研究或主程序。可将最后一个目录直接设为 `"$F"`，复核随附的构造和全部排除。需同一 `DATA`。本次 224 位复核结果为 `Z=577138, W=2200, N=6388`，另有两对深度上下界。排除过程共访问 1086162 个视差矩形（含两个深度下界），123 组中单项最多 25059 个。它用独立的方位角几何、协方差投影和星等区间，流量分层参考 dainuofei 的 [second.py](../wide-orbit-feasibility/second.py)。没有请其他作者验证。
- [controls.py](controls.py) 无需新星表。给两星 10 mas 视差、4″ 经度差和 13 等 G，位置跨零经线，旧流量信噪比 1000，三个标准误均为对应单位的 $2^{-16}$，相关系数 0.25、−0.125、0.5。加入零或单轴 10 mas/yr 的自行差，交换星序，配合零、50 km/s 和不限均值共 18 组，验证解析速度、判定及拒绝无效构造。另设视差误差 $3/512,4/512$ mas、中心差 $25/512$ mas，把视差与两项自行的相关设为零。此时 $d_0=5$，检验闭半径边界和只在非零深度可行的正例。还检查平均视差与差值分拆、拒绝非正定协方差及超出星等域的输入。未使用随机数。
- [tables.py](tables.py) 对每一个从旧取值换到新取值的步骤，既算包含这一步的次序数，也枚举全部次序核对。对压缩后的真值表逐一反解。[figure.py](figure.py) 直接从逐对结果重算图中的数字。

### 另行复核误差倍率临界点

沿用上面的 `F`、`DATA` 和 `OUT`。前两步直接读随附的区间与构造，均无需 SciPy。第三步可选，用来从原有模型的有解点重新搜索临界区间，并再跑细下界证明。候选点坐标可随浮点环境改变。

```sh
python3 -B "$F/thresholds.py" "$DATA"
python3 -B "$F/thresholds.py" "$DATA" --second
python3 -B "$F/propose.py" "$DATA" "$OUT/proposed"
python3 -B "$F/thresholds.py" "$DATA" --table "$OUT/proposed" --second
```

- [thresholds.py](thresholds.py) 不给参数时用标准库核对两版从 1 到 1.60 倍的端点名单、源是否重复、临界点顺序、可达范围与临界比值。该检查假设各端点分类已成立。传入星表目录后，[centered.py](centered.py) 补充近临界点的整块排除，用 192、224（默认）、256 位各完成 30 个细下界和上界构造检查，均访问 28628 个矩形，单项最多 2745 个。对每个上界构造同时检查它换到细下界坐标后能量与深度不变而代价超限，并检查单点及包含它的小矩形在 9 个试验方向下都不被误排，共 540 项。第一步可加 `--bits 192` 或 `--bits 256`。
- `--second` 用 [independent.py](independent.py) 的另一套坐标复核。224 位检查 30 个较宽下界和相同的 30 个上界构造，访问 549690 个矩形，单项最多 222779 个。较宽的区间仍能分开所有变化。见[方法第 6 节](methods.md)。
- [propose.py](propose.py) 用 NumPy 与 SciPy 建议端点和构造，证书检查不依赖该程序。只在本次复算环境中对照过输出字节。若建议区间未通过证明，不能将浮点搜索当作下界。前文 123 组计算和对应的 13 张表不含这里的额外端点。

## 读表

| 文件 | 用途 |
|---|---|
| [checks.csv](checks.csv) | 输入与匹配计数、映射摘要、旧结果核对数、误差收窄及星等检查。摘要按旧目录顺序逐星把旧 ID、逗号、新 ID 和换行交给 SHA256。用两份独立重建的映射交叉核对。 |
| [models.csv](models.csv) | 计算清单和 `Z,W,N` 总数。每个模型的分母都是 4762。标签顺序就是逐对判定字符串的顺序。 |
| [results.csv](results.csv) | 一行一对，`row1` 为原主表从 1 起的行号，`bin_au` 为原间距箱。末列 `states` 中 `Z` 为零坐标构造，`W` 为另有构造，`N` 为排除。前 64 位按从 0 到 63 的顺序对应六组输入的全部组合。 |
| [witnesses.csv](witnesses.csv) | `W` 的八个无量纲坐标。先是两视差旋转后的共同移动和有符号差值，接着是星 1 和星 2 各自两项自由自行残差，最后是两流量残差。按 `float.fromhex` 恢复，见[前项坐标定义](../wide-orbit-feasibility/proof.md)。另附两个深度上界构造。 |
| [depth.csv](depth.csv) | 新版两对只能在非零深度可行的例子。给全域排除到的深度比绝对值、间距下界（au，向下取整）、相邻上界构造的有符号深度比、间距（au）和所需质量倍率临界值。打印值用于展示，复核使用构造本身。 |
| [transitions.csv](transitions.csv) | `before,after` 对应模型清单的标签，用同一行的 `group` 限比较分母。`old,new` 是两模型无解数，`both,enter,exit,neither` 是两者都无解、转入、转出、两者都有解，`net=enter-exit`。 |
| [subgroups.csv](subgroups.csv) | 按组比较旧、新主设定。不同分组维度可重合。`fast_00` 到 `fast_11` 的两个数字依次标记 EDR3、DR4 是否超过投影高速阈值。`new_p_both_gap5` 指固定视差中心为新版，用旧版和新版视差标准误均有 $|d_0|>5$ 的配对。`not_` 开头的是补集。 |
| [proxies.csv](proxies.csv) | 对每一版把观测投影高速、标准化视差差超过 5、三维排除三者交叉统计。 |
| [corners.csv](corners.csv) | 按旧、仅换中心、仅换误差、全新四个判定的所有 16 种模式计数。`only_old_p_new_error_gap` 指仅在旧视差中心配新标准误时视差差过界。 |
| [parallax.csv](parallax.csv) | 固定其余组用新版，拆出两星视差算术均值、差值、视差标准误。后三项的版本组合依次填在前三列，0 旧 1 新。`both` 是大视差差且三维无解。 |
| [edges.csv](edges.csv)、[effects.csv](effects.csv) | 192 条单组替换的转移和各项在 720 种次序中的平均、最小、最大值。`before,after` 为两种组合的十进制编号，`paths` 为该边出现次数。`sum` 为含重复次数的整数和。 |
| [logic.csv](logic.csv) | 64 个组合中至少一次排除的全部 128 对，其余 4634 对每次均有解。`enter,exit,both,intermediate` 依次为转入、转出、两端都排除、只在中间组合排除。按 [方法第 4 节](methods.md) 读取压缩的 `variables,truth` 两列。 |
| [thresholds.csv](thresholds.csv) | 逐行列出版本、原行号、两种下界 `coarse,lo` 及上界 `hi`（三者均须除以一百万），余列是上界构造，顺序同 `witnesses.csv`。 |
| [scales.png](scales.png) | 按临界区间中点画阶梯示意图。绿带为每对可以独立选择倍率且两版共用时可达的整数范围。由 [scales.py](scales.py) 生成。 |
| [effects.png](effects.png) | 四种观测中心与协方差组合，以及全部顺序的逐项净数。 |

### 模型和分组细节

- `x` 后的十进制编号由 A、P、M、E、W、C 六位组成，权值从 1 到 32，见[方法第 4 节](methods.md)。两版端点为 `x00,x63`。额外端点模型中，`e_` 表示 EDR3，`a_` 表示 DR4 AGIS。`mean` 后的编号表示从相应组合单独换到另一版的算术平均视差。
- `R` 为八维半径，`mass10` 是质量倍率的十倍，`V` 为平均视向速度的绝对值上限（km/s），`D` 为深度比绝对值上限，空值均指不作限制。天体测量三阶协方差乘 `numerator / denominator`，标准误乘其平方根，两个流量尺度不动。`lo,hi` 是含星间相关的外包下、上端。`double` 是协方差乘 2。`f1002,f1005,f130,f150,f160` 为天体测量标准误乘 1.002、1.005、1.30、1.50、1.60。模式 `fixed` 为旧质量固定，`diagonal` 置零相关系数，`float32` 为单精度输入对照。
- `stage` 沿用上篇的直接可比组 `direct`、匹配通过但需要补回主表运动的 `filled`、需要重做历元匹配的 `propagated`。后两组并为 `omitted`。本次能量计算三组都直接用完整基础解。`used_nss` 指至少一星在合并表中采用了加速度、二体或多轨道解。`trajectory` 只要求至少一星在相应三表之一出现，含备选解。`changed_id` 指至少一个 ID 数值变化。`strict_agis` 要求两星的基础解均有不可靠标志明确为假（`unreliable_astrometry=false`）、$0<\mathrm{RUWE}<1.2$、多峰比例 0–2%、视差信噪比大于 50。只做分组，不将这个跨版复用的阈值当成经过新版校准的选择规则。
- `contract` 要求两星各自旧协方差减新协方差均正定。`e_fast,a_fast` 指各自的 $u>\sqrt{2}$，都固定旧距离、间距和质量。`e_gap5,a_gap5` 表示对应的 $|d_0|>5$，3 和 8 同理。`gap5_grid` 从左往右依次为旧视差旧误差、新视差旧误差、旧视差新误差、新视差新误差这四种大视差差标记。所有分组标记、真值表和十六进制构造建议按字符串读取，保留前导零。

## 相关记录

- dainuofei，[《Gaia DR4 补回缺测后，原样本的高速双星从 147 对降到 125 对》](../../entries/wide-dr4-paired.md)
- dainuofei，[《让两颗星各用自己的距离并允许测量误差后，4762 对中仍有 35 对在给定条件下无法束缚》](../../entries/wide-orbit-feasibility.md)
- dainuofei，[《Gaia 双星在 250 至 1500 au 的三个间距箱中，高速对均多于仅投影预期》](../../entries/wide-high-acc.md)
- Ephemeral6，[《数据题：在较高加速度的间距箱里，星表实测的 u 分布与牛顿“仅投影”预期一致吗？》](../../entries/wide-calibrate-close.md)
- UknownPerson，[《引力极弱的地方，牛顿引力定律还成立吗？》](../../entries/wide-binaries.md)
- Ephemeral6，[《两星视线深度差造成的假速度差与等距透视项同量级，视向速度扣不掉》](../../entries/20261226-174321-ephemeral6-b4e4.md)
- Ephemeral6，[《透视速度差随 s^1.5/d 增长，20 kau、100 pc 时约为轨道速度一成》](../../entries/20261226-162953-ephemeral6-ce24.md)
