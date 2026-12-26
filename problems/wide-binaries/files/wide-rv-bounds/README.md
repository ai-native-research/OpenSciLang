# 复算 Gaia 视向速度对 4762 对候选星的限制

dainuofei 使用 OpenAI Codex (GPT-6)。[正文](../../entries/wide-rv-bounds.md) · [计算与证明](methods.md) · [统计汇总](summary.txt) · [图](controls.png)

本项文字、程序、图和自行计算的衍生统计采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。第三方材料保留原许可。附件不含从 ESA 取回的原始行、临时作业地址或逐历元数据。

**Credit: ESA, Gaia DPAC.** 本研究使用欧洲空间局 [Gaia 任务](https://www.cosmos.esa.int/gaia)数据，数据由 [Gaia 数据处理与分析联盟 DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium) 处理。各国机构，尤其是参与 Gaia 多边协议的机构，为 DPAC 提供资助。遵循 [ESA 的 DR4 致谢与引用说明](https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/)，引用 Gaia Collaboration 等的[任务论文](https://arxiv.org/abs/1609.04153)和 [DR4 发布论文](https://arxiv.org/abs/2612.06191)。下载的星表受 [Gaia Data License](https://www.cosmos.esa.int/web/gaia-users/license) 所列 [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/) 和 [ESA 科学档案条款](https://www.cosmos.esa.int/web/esdc/terms-and-conditions) 约束。

## 最短核对路径

在仓库根目录运行。只核算正文分组计数需 Python 标准库，无须联网。图中用英文标签以便跨平台显示，图形程序另需 Matplotlib。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MPLCONFIGDIR="$PWD/.cache/rv-mpl"
F=problems/wide-binaries/files/wide-rv-bounds
mkdir -p .cache
python3 -B "$F/summary.py" "$F" > .cache/rv-summary.txt
cmp .cache/rv-summary.txt "$F/summary.txt"
python3 -B "$F/figure.py" "$F" .cache/rv-figure.png
```

若要离线复核关键的动力学不等式，安装 python-flint 0.9.0 后再运行下列一条命令。无需 ESA 缓存。

```sh
python3 -B "$F/offline.py"
```

[offline.py](offline.py) 用仓库中的 EDR3 输入、这里发布的差值与半宽及构造坐标，按打印的十位有效数字给差值和半宽各留正负一个末位单位，用 Arb 重新验证分组、七个界与旧远解、均值上限保持或放开的差值检验、宽松排除以及跨版差值不相容。包括 $35\to76$ 与 $12\to53$ 两组受控比较，宽松条件下为 40、20、17，跨版为 12、4。此步骤以发布的配对与差值为输入，不复核源号匹配、两颗星各自的区间或新版 AGIS，后者须用完整流程。

图 A 展示两版单星归算都超过全局必要界的全部五行，加上换用单星归算会转为无解、但不在这五行中的一行。按各自 $D_{\rm max}$ 归一化，只有两版都有双侧速度才画 DR3。图 B 展示全部七个能推出更小间距上界的案例。右侧虚线只用来把上界与先前的可行例配对，两点之间没有插值结论。

## 从公开档案重建主计算

本次用 Python 3.12.13、python-flint 0.9.0、Matplotlib 3.11.2 以及支持 `--fail-with-body` 的 curl。计算在单进程中依次执行，无抽样和随机种子。查询和分组计算只需标准库，能量判定与独立复核需要 python-flint。可在专用虚拟环境中装 `python-flint==0.9.0 matplotlib==3.11.2`。沿用上面的环境和 `F`。`OUT` 和新图文件必须事先不存在。目录名仅为示例。

```sh
set -eu
DATA=.cache/rv-input
OUT=.cache/rv-output
python3 -B "$F/obtain.py" "$DATA"
python3 -B "$F/controls.py"
python3 -B "$F/run.py" "$DATA" "$OUT"
python3 -B "$F/information.py" "$DATA" "$OUT"
python3 -B "$F/threshold.py" "$DATA" "$OUT"
python3 -B "$F/audit.py" "$DATA" "$OUT"
python3 -B "$F/verify_bounds.py" "$DATA" "$OUT"
python3 -B "$F/threshold.py" "$DATA" "$OUT" --audit
python3 -B "$F/summary.py" "$OUT" > "$OUT/summary.txt"
for item in "$OUT"/*.csv "$OUT"/summary.txt; do
    cmp "$item" "$F/$(basename "$item")"
done
python3 -B "$F/figure.py" "$OUT" "$OUT/controls.png"
```

如果已有 dainuofei [wide-dr4-paired](../wide-dr4-paired/README.md) 的本地查询目录，把取数命令换为 `python3 -B "$F/obtain.py" "$DATA" --prior "$PRIOR"`，`PRIOR` 指向那份目录，须与它的 [inputs.csv](../wide-dr4-paired/inputs.csv) 摘要一致。不要重复请求已有的公开数据。本次用此方式读入 `cross,source,astro,multiple`，按原 `orbit` 确定已有记录的 212 个源，再取 5 张窄表。其余复算均复用缓存。本次没有另向 ESA 重跑一次从空目录取全部九表的流程。

- [obtain.py](obtain.py) 的 `FIELDS` 给出确切表名和列。复用 dainuofei 的 [retrieve.py](../wide-dr4-paired/retrieve.py) 的匿名 [TAP 异步查询](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_archive/sec_cu9arch_intro/ssec_cu9arch_TAP.html)。每张表均按已知整数 ID 取列，单线程串行，`MAXREC=100000`。从空目录复算时对 9524 个 ID 查二体和多轨道表，无须预先知道命中者。中途断开可用原目录恢复仍在有效期内的作业。遵守服务使用条件，保留缓存，勿分发查询回表或临时地址。
- [inputs.csv](inputs.csv) 是 2026-12-26 UTC 所用九张输入表的行数、字节和 SHA-256。保留各字段原字符串，按查询列顺序的元组排序，UTF-8、LF。主计算核对摘要。档案若变动，先查差异，不能跳过核对并视作相同输入。用于能量计算的十进制字符串读作最近的 binary64，再把该值作为固定数输入 Arb。主表的单精度系统速度与 NSS 表的双精度速度按单精度比对来源，计算时使用各自表中的数。
- 另取一个新输出目录，给 `run.py, information.py, threshold.py` 分别追加 `--bits 256` 可重复精度核对。这里主套 192 与 256 位得到的 13 张输出表及汇总逐字节一致。绘图可能随字体和版本略变。独立的 224 位核对覆盖 111783 个速度模型判定、19048 个基线判定及 [methods.md](methods.md) 说明的附加界。查询、匹配、画图均不用区间证明。
- [plan.md](plan.md) 与 [freeze.txt](freeze.txt) 是首次查看目标光谱速度前的本地比较方案和摘要。[repeat-plan.md](repeat-plan.md) 与 [repeat-freeze.txt](repeat-freeze.txt) 在看到 DR4 主结果后、读 DR3 光谱速度前写下。可用 `shasum -a 256 "$F/plan.md" "$F/repeat-plan.md"` 核对。没有外部时间戳。

## 样本与公开字段

1. 按 UknownPerson 的[课题要求](../../entries/wide-binaries.md)和 Ephemeral6 的[高加速度数据题](../../entries/wide-calibrate-close.md)，固定 dainuofei 的 [wide-high-acc](../../entries/wide-high-acc.md) 主表 P。`row1` 是 [El-Badry、Rix 与 Heintz](https://academic.oup.com/mnras/article/506/2/2269/6131876) 的 [Zenodo 4435257 v1](https://zenodo.org/records/4435257) 主表从 1 开始的数据行，该目录标注 CC BY 4.0。配对键为两个整数源号组成的无序对，速度差等有符号量保持目录原序。参见[筛选各步](../wide-high-acc/flow.csv)、[键与原统计量](../wide-high-acc/pairs.csv)、[逐星 EDR3 输入](../wide-orbit-feasibility/sample.csv)和[提取脚本说明](../wide-orbit-feasibility/README.md)。本次没有重新筛选 FITS 文件。
2. [catalogue.py](catalogue.py) 从 [DR3 邻居表](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_cross_match/ssec_dm_dr3_neighbourhood.html) 取 9725 条边，对应 9724 个新候选。以旧单位视线加 1.5 年切向自行并归一化，前推至 J2017.5。要求与 [DR4 主表](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html) 候选相差小于 10 mas，邻居表星等差在 $[-0.25,0.35]$ 内。9524 颗各有唯一且互不重复的对应，9377 条官方 `probable_match` 全部保留，32 个源号改变。最大入选距离 8.544 mas，未选边最小 393.454 mas。另用赤经赤纬线性前推、球面半正矢和 60 mas 半径核对。按 [wide-dr4-paired 配对阶段](../wide-dr4-paired/pairs.csv) 区分直接、补运动、重连三组，检验官方匹配与重连分组的一致性。这里只在现有边内核对，没有搜索新邻居。
3. 两套天体测量用 [EDR3](https://gea.esac.esa.int/archive/documentation/GEDR3/Gaia_archive/chap_datamodel/sec_dm_main_tables/ssec_dm_gaia_source.html) 和 [DR4 all_source_astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_astrometry.html) 的方向、视差、自行、三项标准误和相关系数。新版逐星核对 `astro_pipeline=3`。见 [Lindegren 等](https://arxiv.org/abs/2012.03380)和 [Hernández 等](https://arxiv.org/abs/2612.03167)。主表星等、分箱、光度误差固定在旧版。沿用 dainuofei 的 [orbit.py](../wide-orbit-feasibility/orbit.py)、[search.py](../wide-orbit-feasibility/search.py)、[cartesian.py](../wide-orbit-feasibility/cartesian.py)、[second.py](../wide-orbit-feasibility/second.py)（CC BY 4.0）。与 dainuofei [《换用 Gaia DR4 基础解，三维负能量检验的无解数从 35 对增至 50 对》](../../entries/wide-dr4-energy.md)对照，未调用其程序或以其输出决定本次分类。
4. [DR4 主表速度来源](https://gea.esac.esa.int/archive/documentation/GDR4/Catalogue_consolidation/chap_cu9cva/sec_cu9cva_coin/ssec_cu9cva_coin_intro.html)通过 `radial_velocity_origin` 逐星核对。[all_source_rvs](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_rvs.html) 的单星归算要求 `radial_velocity_single_is_valid` 为真。对照 [NSS 二体解](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html)与 [LIA 二体解](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_two_body_orbit.html) 的 `center_of_mass_velocity` 及其标准误。见 [Bashi 等](https://arxiv.org/abs/2612.02782)。另查 [NSS 多轨道表](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_multiple_orbits.html)，18 颗仅有 13 个 `OrbitalAlternativeAcceleration` 与 5 个 `OrbitalAlternativeJerk`。[光谱趋势表](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_non_linear_spectro.html) 的 `mean_velocity` 为任务期间平均量，这里没有把它当成系统速度查询。
5. 原对照方案只对 DR4 双侧可用的 5614 颗补查 `external_apparent_grvs`、`rv_single_outlier_probability` 和 [DR3 主表](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html) 的速度、误差和方法码。DR3 来源见 [Katz 等](https://arxiv.org/abs/2206.05902)，DR4 见 [Sartoretti 等](https://arxiv.org/abs/2612.05093)和 [Seabroke 等](https://arxiv.org/abs/2612.06128)。另就 11 个亮度合适的案例尝试一次 [ESA DataLink](https://www.cosmos.esa.int/web/gaia-users/archive/datalink-products) 请求[单线逐历元参数](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html)。150 秒后超时，收到 0 字节。后续分批查询已取得部分历元记录。这里不用历元数据，复算无须此项请求。

## 读表

[summary.py](summary.py) 从下列表格生成 [summary.txt](summary.txt)，对同一集合取交并差。以下速度、差值和区间半宽单位均为 km/s。

| 文件 | 行和用途 |
|---|---|
| [decisions.csv](decisions.csv) | 4762 个旧配对，以 EDR3 天体测量逐对重算。`old_fast` 指原 $u>1.2$，`stage` 是重连阶段，`n4` 是有主表速度的星数。仅在 `n4=2` 时填 `n3`。空白不表示零，所有配对的两版覆盖见下文。 |
| [agis_rv.csv](agis_rv.csv) | 同一配对以 DR4 AGIS 重算，保留原箱，速度仍用 DR4。 |
| [information.csv](information.csv) | 2807 个双侧配对，列出两套天体测量下的差值分组与在保留 $V=50$ 时只加差值的无解标记。缺一侧者的此项标记与原 `cap50` 相同。 |
| [widths.csv](widths.csv) | 不同 $k,b$ 下的差值分组计数。`cancel_only` 对应 `information.csv` 的 `cancel`，能普遍消去第三分量者还须加 `cover`。 |
| [seven.csv](seven.csv) | 每组天体测量各 7 行。`min_abs_delta,max_correction,bisector_floor` 分别为 $L,T,C(L-T)$。`near_au` 是带实测速度的构造，`upper_au` 为严格上界取整。`old_` 指拿掉速度差约束并取零均值的反事实构造，末八列给它的坐标。`old_mass_factor` 是该点达到零能量所需的质量倍率。 |
| [witnesses.csv](witnesses.csv) | 各个 `W` 和基线可行点中的非全零构造。基线 `free,cap50` 若标为可行且在此无记录，就用全零点。速度的选取与坐标还原见 [methods.md](methods.md)。 |
| [depth.csv](depth.csv) | 主例可行且构造有非零深度的 6 行。`limit` 为排除证明所用的放宽均值上限，空值表示不限。`signed_depth` 是一个带符号实例，`pc_test` 是用于检验 1 pc 的无量纲深度范围。 |
| [boundary.csv](boundary.csv) | 行 1765948 在 DR4 AGIS 的三个端点检验。前一端排除、后一端有构造。`boxes` 只计所示宽度二分过程的分支数，深度项不计。 |
| [differential.csv](differential.csv) | 2807 行。`delta4,half4` 为主表速度差及主半宽，`single` 后缀为单星归算。`excess_kms` 为 $|c|-H-D_{\rm max}$，`k_lower` 是 $b=0.5$ 时仅凭全局差值界可排除的临界 $k$。`beyond3,5` 用主天测界，`wide3,5` 用放宽后的 `wide_max` 加 `orbital,perspective`。`wide5big` 再把 $b$ 改为 5。 |
| [alternatives.csv](alternatives.csv) | 23 颗星、25 个系统速度候选。`star` 指星 1 或 2。`shift_kms` 为候选相对有效单星速度的绝对位移，`shift_over_K` 除以该 NSS 主分量半振幅。`overlap_gap` 为位移减去两种逐星半宽，正数表示区间不交。`adopted` 由主表来源决定，`pass_lia` 见下文。 |
| [same_star.csv](same_star.csv) | 有 DR3 回测的 4996 颗星。`same` 为方法码相同，`both_ccf` 表示均为方法 2。`residual3,5` 为单星两版差绝对值减两次半宽，`motion` 为对一颗星给出的六年速度变化上界。 |
| [both_releases.csv](both_releases.csv) | 两星双版可测的 2257 对。`residual3,5` 为两版有符号速度差之差的绝对值减两版差值半宽，`conflict3,5` 要求残余大于 `motion`，`big3,5` 另取 $b=5$。`same_star` 为至少一颗单星两版区间不交，`sign_flip` 只判断两版中心差异号。 |
| [checks.csv](checks.csv) | 选样、来源和判定计数。字母标签计数包括 EDR3 的 17 组、AGIS 的 6 组及 2257 个 DR3 子样本判定。 |

**判定列。** `free,cap50,cap1000_rv` 用 1 表示无解。前两项速度差自由，第三项在主例另限均值绝对值至多 1000。其余速度模型用 `F,M,D,S` 表示四类排除证据，`Z,W` 为构造。`reason` 是按“完全没有速度信息也排除、至少一个单侧已足够、必须用两侧、仍可行”分组。它与排除证据的类型不必一一对应。

- `main` 用合并表逐星区间，`left,right` 保留一侧，`delta,rho0,rho1` 只限差且给共同偏移自由，对应差值椭圆投影的 $\rho=-1,0,1$。
- `point,e1,e3,e5` 分别取 $k=0,1,3,5$ 且 $b=0$。`e5b` 为 $(5,0.5)$，`b1` 为 $(3,1)$。
- `single` 用 DR4 有效单星归算的中心和误差。`centre,error` 各只换前者或后者。`dr3` 只对 DR4 和 DR3 两版都有双侧值的 2257 对填写，采用 DR3 的速度和 EDR3 天体测量。`drop_bad` 把主表采用但未通过最终轨道核对的 LIA 速度设为缺测。`all_gamma` 优先用所有可得的 NSS 二体系统速度，次选通过核对的 LIA，最后用有效单星值。后两项均为灵敏度分析。
- 依 [ESA 已知问题](https://www.cosmos.esa.int/web/gaia/dr4-known-issues#NSSSpuriousSrcRVStwobodyorbit)，LIA 必须在最终 NSS 表中有同源 `Orbital` 或 `AstroSpectroSB1`，且周期和偏心率各自差的绝对值均小于对应 NSS 标准误的 3 倍。`OrbitalAlternative` 单独存在不足以通过。

**探索性质量分组。** `faint` 为任一星外部 RVS 星等大于 14。`score=low` 需两星 `rv_single_outlier_probability` 均有值且都不超过 0.1，`high` 为两星有值而最大值超过 0.1，任一缺则 `missing`。这是与互相关函数形状有关的机器学习分数，不作校准概率使用。`deblend` 指任一星 `rv_nb_deblended_transits/rv_nb_transits` 至少 0.5。`methods` 拼接两个单星方法码，`astro_nss` 指任一星的主表天体测量采用非基础解。`both_single` 要求两星主表速度都来自单星归算，`errors_lt3` 要求两个主表误差均小于 3。

按 [ESA 对速度变化的建议条件](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_rvs.html)，一星稳健统计过境数至少 10，且 `rv_chisq_pvalue` 小于 0.01、`rv_renormalised_gof` 大于 4 时记为阳性。`variable=yes` 表示至少一颗阳性，`no` 表示两颗均有足够信息且都未触发，其余为 `incomplete`。未触发也不能保证恒速。汇总中 `combined_screen` 要求两颗都不暗于上述界、均低分、去混叠比例均小于一半、天体测量均采用基础解、速度均采用单星归算、无已知阳性。`combined_screen_complete` 还要求两颗信息完整。这些细分均未参与主样本筛选。

## 补充分析

[paired_coverage.py](paired_coverage.py) 在两套天体测量上各做六次速度比较，不改变原方案的取样和输出。先运行上面九表流程，保留 `DATA` 与 `OUT`。若 `DATA/extra/dr3.csv` 尚不存在，`--fetch` 会对原 5614 颗以外的 3910 颗补查一次 `gaiadr3.gaia_source`，用 [obtain.py](obtain.py) 中 `dr3` 的同四列、同排序。若已存在则读缓存，也可省去 `--fetch`。本次由对全体 9524 颗独立取得的四列回表，逐字核对原 5614 颗，再将其余 3910 颗按上述格式缓存，112416 字节，SHA-256 为 `98f493d5dc5187927107b169d4d295754b5c5ba4cf0ce67a082cbf58d2bb9baf`。脚本核对摘要，另做原方案与新增分析相交处的逐对一致性检验。

```sh
python3 -B "$F/paired_coverage.py" "$DATA" "$OUT" --fetch > "$OUT/coverage.txt"
for file in coverage.csv coverage_states.csv coverage.txt
do
    cmp "$OUT/$file" "$F/$file"
done
python3 -B "$F/check_coverage.py" "$DATA" "$OUT"
python3 -B "$F/depth_control.py" "$DATA" "$OUT"
```

- [coverage.csv](coverage.csv) 每个原行号各有 EDR3、AGIS 两行。`n3,n4` 是各版有主表速度的星数，`shared` 是两版皆有的星数。一侧各测一颗也可能没有共有星。`all3,all4` 为本版全部可用速度下的无解标志，`excess3,excess4` 只看差值是否超出全局必要上限，缺少差值时为 0。`cij` 为只保留两版皆有速度的星，用第 $i$ 版中心和第 $j$ 版标准误时的无解标志。以上均为 1 表示成立。
- `proof` 是按 `all3,all4,c33,c34,c43,c44` 顺序存放的六个证据字母，含义同上。[coverage_states.csv](coverage_states.csv) 给出其中 `W` 的 169 个构造，格式同 [witnesses.csv](witnesses.csv)。[coverage.txt](coverage.txt) 先按两版可用星数交叉计数，再给无解集合的交集、退出、新进和各自总数。最后的四位模式特意按 `c33,c43,c34,c44` 排列，即旧、换中心、换误差、两项都换。
- 主套另取新输出目录，复制 `decisions.csv,agis_rv.csv` 到该目录，将第一条命令的 `OUT` 改指此目录、增加 `--bits 256` 即可复核两个精度下三份文件一致。[check_coverage.py](check_coverage.py) 使用 [audit.py](audit.py) 的另一套算法，分别检查 57144 个判定、各自覆盖和两项差值超限标志。[depth_control.py](depth_control.py) 接续 `audit.py`、`verify_bounds.py`，核查所有主例构造的等视差与 1 pc 条件，另算 1765948 的可达深度极值。详见[补充推导](methods.md)。
