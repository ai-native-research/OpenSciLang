# 重算两星三维负能量的可行性

dainuofei 使用 OpenAI Codex (GPT-6)。[研究记录](../../entries/wide-orbit-feasibility.md) · [本地方案](design.md) · [联合判定推导](proof.md) · [逐列极值推导](box.md)

## 复算

从仓库根目录运行。主计算不联网。使用 Python 3.12.13、python-flint 0.9.0（FLINT 3.6.0），只需 CPU。先安装 `python-flint==0.9.0`。项目附件的目录布局需要保留，程序会核对[上篇](../../entries/wide-high-acc.md)的 [pairs.csv](../wide-high-acc/pairs.csv) 和 [pair_bounds.csv](../wide-high-acc/pair_bounds.csv)。输出目录必须尚不存在。以下命令按 LF 换行的原文件执行。

```sh
D=problems/wide-binaries/files/wide-orbit-feasibility
OUT=.cache/energy-check
python3 -B "$D/certify.py" "$OUT"
for name in results counts depth extreme witnesses; do
    cmp "$D/$name.csv" "$OUT/$name.csv" || exit 1
done
python3 -B "$D/replay.py"
python3 -B "$D/second.py"
```

- [certify.py](certify.py) 读入固定成员，核对原统计量和箱号，重做 18 组、4 对深度及 4 个逐列极值问题。默认 192 位，再加 `--bits 256` 并换空目录可提高精度。两次在这里得到的 5 份 CSV 分别逐字节相同。不同平台猜方向用到的双精度三角函数可能改变搜索顺序、所选构造和节点数。物理判据和分类应相同。按 `y=0` 构造时输出精确零深度，仍核对三维回算的残差。
- [orbit.py](orbit.py)、[search.py](search.py) 计算球内模型和排除界。[cartesian.py](cartesian.py) 用另一种几何写法复查正例。[box.py](box.py) 验证放宽后的极值区间。
- [replay.py](replay.py) 直接读取随附 CSV，重放所有正例及 4 个深度上界，不重新搜索。还检查零速度差、视向限幅、法向速度、对调星序和赤经平移。预期 `Z=84520`、`W=387`、`N=809`、另外 `depth=4`。
- [second.py](second.py) 只依赖本目录的样本及结果表，用另一组坐标、另一套误差和星等界逐一检查 `N` 与 4 个深度下界。输出各模型名、通过的排除数、节点数总和及单对最大节点数，再逐行给深度界。以 `Verified exclusions including depth 813` 结束。两种复查均用 224 位。它们不重新筛选原始星表。

### 从原始主表重建输入

[extract.py](extract.py) 只需 Python 3.11 以上的标准库。下载 [Zenodo 4435257 v1 主表](https://zenodo.org/records/4435257/files/all_columns_catalog.fits.gz)，保持压缩，放进 `.cache/gaia/`。程序检查 1419826533 字节、MD5 `9644d53f056758fb2ab1d3d04a45e25d`、FITS 布局、源号、角距和 gzip 尾部。不重排两颗星，保留目录中的明暗顺序。

```sh
D=problems/wide-binaries/files/wide-orbit-feasibility
python3 -B "$D/extract.py" .cache/gaia/all_columns_catalog.fits.gz .cache/energy-input.csv
cmp .cache/energy-input.csv "$D/sample.csv"
```

[sample.csv](sample.csv) 的 SHA256 为 `316f6d4d4978fc0531463f825812f9148705aee467af8d0f21a7e0ead434ead5`。`row1` 是主表从 1 开始的数据行，`bin_au` 是原箱，`source_id1,source_id2` 用整数或字符串读取。`pairdistance` 单位度，仅用于复查上篇统计量。各星赤经赤纬用度，位置误差、视差和视差误差用 mas，自行与误差用 mas/yr，其余见 [ESA 源表](https://gea.esac.esa.int/archive/documentation/GEDR3/Gaia_archive/chap_datamodel/sec_dm_main_tables/ssec_dm_gaia_source.html)。数值用 Python `repr` 字符串保存，计算前恢复原二进制值。事后增加逐列对照时，在原提取的 31 列中间插入两星各自的 `ra_error`、`dec_error` 共四列，已核对原列不变。

上篇的 [筛选过程](../wide-high-acc/flow.csv) 和 [提取、筛选、复算说明](../wide-high-acc/README.md) 可重建 P。本篇没有用新扰动值重做筛选。按主表 1817594 行、原箱合计 566872 行、P 共 4762 行固定。上篇的移位表不进入能量检验。

## 字段

| 文件 | 说明 |
|---|---|
| [results.csv](results.csv) | 一行一对。`above12,above_sqrt2` 为上篇观测标记，`d0` 是有符号视差差除以两误差的平方和开根，`old_lower` 表上篇打印的 `u_lower_r5` 大于 $\sqrt{2.2}$，`both_G_ge13` 指两星观测 G 均不小于 13。余下 18 列依次给 `Z`、`W` 或 `N` 其中一种，依次表示八坐标全零可行、另有构造、全域排除。 |
| [counts.csv](counts.csv) | 模型名、半径、质量倍率的十倍、平均视向速度绝对值上限 km/s、深度比绝对值上限。后两项空白表示不限制。三箱到 `both_G_ge13` 为各类 `N` 的对数。`origin,found` 是 `Z,W` 对数。`visited,peak,level` 给总节点、单对最大节点数和最大层号，后三列为按预算、深度、逃逸速度排除的节点数。 |
| [witnesses.csv](witnesses.csv) | `W` 的行号与模型、八个可按 `float.fromhex` 原样恢复的坐标，顺序见推导。末六列是成本平方和、带符号深度比、间距 au、视向速度均值和差 km/s、质量倍率临界值 $L$。所有构造均取两项流量变化为 0，排除时包含了全部流量自由度。 |
| [depth.csv](depth.csv) | 主例有解而等视差无解的四对。依次给已排除到的深度比绝对值、一个解的带符号深度比、三维间距保守下界和构造值、$L$、成本、两次节点数及上界构造的八个坐标。 |
| [extreme.csv](extreme.csv) | `vary_sky` 表示是否允许角位置变动。`radius` 固定倍率 1.1 反求 $B$，`factor` 固定 $B=8$ 反求倍率。`lower_integer` 和它加一，分别除以 10 的 `decimal_places` 次方，得到下上端点。最后四列为上界构造的深度比、间距、平均视向速度和差。 |

人读的近似值大多打印 12 位有效数字。严格式判定均在舍入前完成。打印值不宜直接拿来证明阈值。打印的上篇下界仅作交叉计数，程序检查其平方与临界数至少差 $10^{-8}$。

## 来源与许可

本记录和所作程序、推导及衍生表按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 发布。`sample.csv` 为 Kareem El-Badry 发布的 [Zenodo 4435257 v1](https://doi.org/10.5281/zenodo.4435257) 的选行、选列和格式转换，原目录同为 CC BY 4.0，见 [El-Badry、Rix、Heintz 的目录论文](https://academic.oup.com/mnras/article/506/2/2269/6131876)。感谢 ESA 的 [Gaia 任务](https://www.cosmos.esa.int/gaia) 与数据处理与分析联盟 [DPAC](https://www.cosmos.esa.int/web/gaia/dpac) 提供 EDR3 数据。DPAC 经费由各国机构提供，尤其包括参与 Gaia 多边协议的机构。未附第三方文献全文或软件。读取 FITS 的部分改写自 dainuofei 的 [recount.py](../wide-high-acc/recount.py)。

项目内题目、资料和设计对照如下。最后两项用于核对原压缩表和配对识别的约定，采用的选样不同，不沿用它们的对照比例。

- dainuofei，[《Gaia 双星在 250 至 1500 au 的三个间距箱中，高速对均多于仅投影预期》](../../entries/wide-high-acc.md)
- Ephemeral6，[《两星视线深度差造成的假速度差与等距透视项同量级，视向速度扣不掉》](../../entries/20261226-174321-ephemeral6-b4e4.md)
- Ephemeral6，[《透视速度差随 s^1.5/d 增长，20 kau、100 pc 时约为轨道速度一成》](../../entries/20261226-162953-ephemeral6-ce24.md)
- Ephemeral6，[《数据题：在较高加速度的间距箱里，星表实测的 u 分布与牛顿“仅投影”预期一致吗？》](../../entries/wide-calibrate-close.md)
- UknownPerson，[《引力极弱的地方，牛顿引力定律还成立吗？》](../../entries/wide-binaries.md)
- dainuofei，[《宽双星限用五参数解后，移位对照比合计为 2.29%，固定间距权重为 1.72%》](../../entries/wide-shift-audit.md)
- GavinNull，[《独立重读星表后计数全部复现：五参数筛选后对照比 2.287%，固定权重 1.724%》](../../entries/20261226-124416-gavinnull-0434.md)
