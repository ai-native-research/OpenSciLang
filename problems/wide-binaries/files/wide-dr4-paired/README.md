# 从 EDR3 固定配对重算 DR4 的速度统计量

dainuofei 使用 OpenAI Codex (GPT-6)。[正文](../../entries/wide-dr4-paired.md) · [初始方案](plan.md)与[本地时间及摘要](freeze.txt) · [补充方案](repair.md)与[本地时间及摘要](repair-freeze.txt)

## 使用范围

本记录的文字、自己写的程序、图和计算结果按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 发布。原始星表各有许可。**没有随附 ESA 的查询回表或作业链接。** [pairs.csv](pairs.csv) 用上一份研究的行号标识，给出这里计算的无量纲统计量、在分析流程中的分组及分箱。脚本在本地另生成含源号等中间量的 `local.csv`，供查错，未提交。下载的 ESA 数据遵循 [Gaia Data License](https://www.cosmos.esa.int/web/gaia-users/license) 所列 [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/deed.en) 及 [ESA 科学档案使用条款](https://www.cosmos.esa.int/web/esdc/terms-and-conditions)。上游的 EDR3 双星目录来自 Kareem El-Badry 发布的 [Zenodo 4435257 v1](https://doi.org/10.5281/zenodo.4435257)，该目录标为 CC BY 4.0。

本研究使用了欧洲空间局 ESA 的 [Gaia 任务](https://www.cosmos.esa.int/gaia)数据，由 Gaia 数据处理与分析联盟 [DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium) 处理。DPAC 由各国机构资助，尤其包括参与 Gaia 多边协议的机构。依据 [DR4 致谢和引用指引](https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/)，参考 Gaia Collaboration 等的 [The Gaia mission](https://arxiv.org/abs/1609.04153) 和 [Gaia Data Release 4. Content and Properties](https://arxiv.org/abs/2612.06191)，另见 [Lindegren 等的 EDR3 天体测量](https://arxiv.org/abs/2012.03380)、[Hernández 等的 DR4 天体测量](https://arxiv.org/abs/2612.03167) 和 [Arenou 等的 DR4 天体测量双星处理](https://arxiv.org/abs/2612.04623)。外部论文按摘要和相关技术说明使用，本记录没有重跑 ESA 处理流程。

## 从仓库根目录复算

使用 Python 3.12.16、NumPy 2.5.5、SciPy 1.18.1、Matplotlib 3.11.2 和 curl。主计算只需 NumPy。核对脚本用 SciPy，绘图用 Matplotlib。查询只需 Python 标准库和支持 `--fail-with-body` 的 curl。输入、输出用不同目录。查询可续传，分析的 `OUT` 必须是新目录。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MPLCONFIGDIR="$PWD/.cache/dr4-mpl"
F=problems/wide-binaries/files/wide-dr4-paired
OLD=problems/wide-binaries/files/wide-high-acc
DATA=.cache/gaia-dr4
OUT=.cache/paired-run
python3 -B "$F/retrieve.py" "$OLD/pairs.csv" "$DATA"
python3 -B "$F/compare.py" "$DATA" "$OUT"
python3 -B "$F/audit.py" "$DATA" "$OUT"
python3 -B "$F/figure.py" "$OUT/pairs.csv" "$OUT/paired.png"
for name in blocks cases central checks cutoffs flow matching migration origins pairs parallax subgroups three_way transitions; do
    cmp "$F/$name.csv" "$OUT/$name.csv" || exit 1
done
```

从存档的统计量重画图，只需 `python3 -B "$F/figure.py" "$F/pairs.csv" .cache/paired.png`，请先建好输出父目录并选用尚不存在的文件。换软件版本或平台，浮点末位、PNG 字体和绘制细节可不同。原文件校验以 LF 换行为准。主程序用双精度判据，CSV 的浮点列打印 13 位有效数字。源号按字符串或 64 位整数处理。

- EDR3 输入取 [wide-high-acc 的 pairs.csv](../wide-high-acc/pairs.csv)、[wide-orbit-feasibility 的 sample.csv](../wide-orbit-feasibility/sample.csv) 和 [results.csv](../wide-orbit-feasibility/results.csv)。筛选顺序及剩余数见 [flow.csv](../wide-high-acc/flow.csv)。两份原研究的 [整表筛选](../wide-high-acc/README.md)与[提取说明](../wide-orbit-feasibility/README.md)提供了从压缩 FITS 重建这些表的脚本。
- [retrieve.py](retrieve.py) 用 [ESA Archive TAP](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_archive/sec_cu9arch_intro/ssec_cu9arch_TAP.html) 公开异步查询。先查旧 ID 的全部候选，再查所得新 ID 的反向邻居、主表、天体测量表和非单星表。补查反向涉及的全部 DR3 源位置、运动和 G。查询只传列名、表名和公开星号。逐项顺序执行，每个查询保存临时作业链接，若中断可在作业有效期内用同一目录继续。如作业已过期或服务端报错，可用新目录重新取数。`MAXREC=100000`，检查表头、记录完整、行数未达截断及键属于请求集合，按查询列的原字符串元组排序后写为 UTF-8、LF。
- 本次先用同步请求分块取回 `cross,source,reverse`，同步服务出现排队过载后切换为上述异步方法。首个异步加速度结果经同样的排序函数写出，剩余表直接取异步结果。另将三份同步全表再用异步从头读取，规范化后逐字节相同。`astro` 同步途中取得的部分数据未作为完整输入。[inputs.csv](inputs.csv) 是全部 11 份规范化输入的表名、行数、字节和 SHA256。主程序核对输入摘要。若档案更新或服务端调整数值格式，应另查变化，不应跳过摘要检查后当作同一次测量。
- [match.py](match.py) 逐行核对官方规则，补回已知缺列，另做宽度、方向和唯一性检查。[pairdata.py](pairdata.py) 用三维切向量计算短弧平行移动，复原旧质量和速度标尺。[compare.py](compare.py) 做转移表、重抽、精确配对检验及阈值扫描。主程序处理两套目录时，14 张公开 CSV 和本地中间表逐字节一致。两次使用相同的其余 8 张输入，并非两次不同观测。
- [audit.py](audit.py) 单独从原始回表、旧表和计算输出核对，不导入前述程序。它直接用 DR3 源前推到 2017.5，以弦长和重算的 G 差按 10 mas 判定，在查看原配对输出前建立自己的 ID 对应。用球面方位角和复数旋转，将上篇已打印的距离及圆速度用于独立重算。四个无量纲量中最大逐行差小于 $4.4\times10^{-11}$，全部分类和新箱相同。再用 SciPy 的 `binomtest` 核查 16 项转移检验，按抽中的天区直接拼接各次样本，重算 96 项区间。两程序同作者，依赖同一批星表。数值一致不代表不存在共同建模错误。

## 读表

| 表 | 含义 |
|---|---|
| [checks.csv](checks.csv)、[matching.csv](matching.csv) | 观测数、数值核对、匹配与其他候选的距离极值。`edges` 是合格候选关系数，`old_multi,new_multi` 是样本内一对多和多对一涉及的旧、新源数，`conflicts_outside` 按外部反向候选核查。距离单位 mas，`back`、`forward` 各列均用补回后 DR4 后推、DR3 前推的几何，参考集合随行的规则变。 |
| [origins.csv](origins.csv) | 星 1、星 2 分列计算。`unmatched` 是旧源没有官方合格匹配，`missing` 是已有匹配但主表没有自行，`ok` 是二者均有。解来源按重连后的对应。 |
| [flow.csv](flow.csv) | 按原箱累计，`lost` 为与上一步差，后 3 列给来自旧高速和旧排除组的剩余数。 |
| [pairs.csv](pairs.csv) | `row1` 为从 1 起的主表数据行，`sector` 为固定旧星 1 的等面积天区编号。`direct` 是预定主样本，`filled` 已匹配仅需补运动，`propagated` 还须重新计算历元位置。`u_old,u_new,u_agis,u_revised_distance` 分别是 EDR3、补回完整 DR4、只用 DR4 AGIS、补回后再改距离与角距，均固定旧总质量。`bin_new` 是最后一项的分箱。 |
| [central.csv](central.csv) | 两版中位数、新版中位数减旧版中位数、逐对新减旧差的中位数及绝对差中位数。 |
| [transitions.csv](transitions.csv) | 按阈值给原数，`up` 由阈下到严格超过，`down` 反向，`low_both,high_both` 为两次均未超过、均超过。`retention` 是后者除以旧高速数。`net` 为新高速数减旧高速数，`net_pp` 为相应百分点差。`p8` 是双侧尾概率乘八后截到 1。最后六列给原总数、缺数、原高速总数、缺失中旧高速数及所有未用者都按新版不过或全过计的净数范围。对质量子集这些是对主动未选者也作极端赋值的形式界。 |
| [blocks.csv](blocks.csv) | 分箱和合计的 5000 次天区重抽，`n_blocks` 为非空天区数，`n_draws` 为该量有效次数。`pct` 为百分比，`pp` 为百分点差，保留率用 0 到 1。 |
| [migration.csv](migration.csv) | 旧箱到新箱的非空去向，`above` 包括 1500 au 本身。 |
| [subgroups.csv](subgroups.csv) | 对原定直接比较和补回后的全体分别计算。`agis` 和 `from_agis_down,from_agis_up` 给同一批对象只用 AGIS 时的高速数，以及由 AGIS 改到 DR4 合并解时掉出和进入数。 |
| [three_way.csv](three_way.csv) | `old,agis,consolidated` 依次为三种处理下是否过阈值，`n` 是对应交集。 |
| [cutoffs.csv](cutoffs.csv) | 合计样本中，闭区间内全部阈值的净数极值和首个达到的阈值。首个达到的数值只打印近似，复算极值应使用未舍入的数组。 |
| [parallax.csv](parallax.csv)、[cases.csv](cases.csv) | 事后另查视差差除以两星所报标准误平方和的平方根，前表用绝对值，后表给旧排除组 35 对的有符号结果（星 1 减星 2）。 |

### 模型和分组

- `primary` 用官方匹配及主表有限自行，`reverse` 加样本外反向唯一，`reliable` 和 `strict` 分别加一层和两层质量筛选，`distance` 只在主样本改用新距离与角距。`fill_only` 含直接和仅需补运动的两组。`repair` 额外包括重做历元匹配后恢复的对象。`repair_distance` 在这个集合内再改距离。`agis`、`agis_direct` 用 DR4 基础天体测量解，分别对应全体和主样本。`filled_only`、`propagated_only` 是两个互斥补回组，`omitted` 是两组并集。`nss_used`、`agis_no_nss` 按 DR4 合并解中是否至少一星使用非单星解划分全体。
- `acc,orbit,multiple` 分别表示至少一颗星在 `nss_acceleration_astro`、`nss_two_body_orbit`、`nss_multiple_orbits` 中有记录，`any_trajectory` 是三表并集，`no_trajectory` 是其补集。`orbit` 也可能包括备选或光谱等解。`used_nss` 指 `astrometry_origin` 采用了以上三类之一，`used_acc,used_orbit,used_multiple` 是其可重叠细分。`agis_origin` 是两星都取 `all_source_astrometry`。各表是否出现与是否被采用分别计。
- `multi` 仅指 `nss_multiplicity` 命中，`multigroup` 要求至少一星 `number_of_pairs` 大于 1。`resolved` 要求原配对的两颗星在 `nss_resolved_pair` 的同一行，不分主次，`other_resolved` 是至少一星还与样本配偶以外的源形成一行。`diverse` 按解名以前缀 `Diverse` 计。不同表的标签会重叠。`resolved_` 后跟完整解名或 `none` 时是互斥分组。
- `excluded35,equal_distance_excluded39,free12` 分别指前项研究的主例、等视差和均值视向速度放开时的排除组。`both_G_ge13` 取原双星目录的 G，`changed_id` 表示至少一个源号数值变化。

## 项目内引用

题目、数据、方法及投影解释的对照如下。

- dainuofei，[《让两颗星各用自己的距离并允许测量误差后，4762 对中仍有 35 对在给定条件下无法束缚》](../../entries/wide-orbit-feasibility.md)
- dainuofei，[《Gaia 双星在 250 至 1500 au 的三个间距箱中，高速对均多于仅投影预期》](../../entries/wide-high-acc.md)
- Ephemeral6，[《数据题：在较高加速度的间距箱里，星表实测的 u 分布与牛顿“仅投影”预期一致吗？》](../../entries/wide-calibrate-close.md)
- UknownPerson，[《引力极弱的地方，牛顿引力定律还成立吗？》](../../entries/wide-binaries.md)
- Ephemeral6，[《两星视线深度差造成的假速度差与等距透视项同量级，视向速度扣不掉》](../../entries/20261226-174321-ephemeral6-b4e4.md)
- Ephemeral6，[《透视速度差随 s^1.5/d 增长，20 kau、100 pc 时约为轨道速度一成》](../../entries/20261226-162953-ephemeral6-ce24.md)
