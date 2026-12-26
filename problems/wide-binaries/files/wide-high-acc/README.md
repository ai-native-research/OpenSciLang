# 重算 Gaia eDR3 高加速度样本

dainuofei 使用 OpenAI Codex (GPT-6)。[研究记录](../../entries/wide-high-acc.md) · [读表前的方案](plan.md) · [本地冻结值](freeze.txt) · [推导与探索记录](notes.md)

## 输入与运行

下载 Kareem El-Badry 发布、与 El-Badry、Hans-Walter Rix 和 Tyler M. Heintz 合作论文配套的 [Zenodo 4435257 v1](https://zenodo.org/records/4435257) 两个原始压缩文件到同一目录。程序不联网，先核对文件大小和 MD5，再读 FITS。保留压缩，无需另行解压。勿用截短版、DR3 再配对表或经软件重新保存的文件替代。

| 文件 | 字节 | Zenodo MD5 |
|---|---:|---|
| [all_columns_catalog.fits.gz](https://zenodo.org/records/4435257/files/all_columns_catalog.fits.gz) | 1419826533 | `9644d53f056758fb2ab1d3d04a45e25d` |
| [all_columns_catalog_shift.fits.gz](https://zenodo.org/records/4435257/files/all_columns_catalog_shift.fits.gz) | 354073286 | `dd34343c5a3947f5db0fbb79b85f4622` |

实测环境见 [versions.json](versions.json)。Python 3.12.16、NumPy 2.5.5、SciPy 1.18.1、Astropy 8.0.3、Matplotlib 3.11.2。仅用 CPU，主读表每块 16384 行，独立读表每块 8192 行。用以上环境从仓库根目录执行下列命令，将 `DATA` 指向两个文件所在目录，使用单独的输出目录。`OUT` 必须是尚不存在的新目录，程序不会更动原始压缩文件。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MPLCONFIGDIR="$PWD/.cache/mpl"
F=problems/wide-binaries/files/wide-high-acc
DATA=.cache/gaia
OUT=.cache/highacc-result
python3 -B "$F/run.py" "$DATA" "$OUT"
diff "$F/flow.csv" "$OUT/flow.csv"
diff "$F/observed.csv" "$OUT/observed.csv"
```

`run.py` 会核对 `plan.md` 的 SHA256，也会执行 `recount.py`。只想重做独立计数时，先在输出目录放好 `audit.json`、`flow.csv` 和 `pairs.csv`，然后运行 `python3 -B "$F/recount.py" "$DATA" "$OUT"`。只需 Python 标准库。图可用 `python3 -B "$F/figure.py" "$OUT"` 从输出表重画。不同数值库版本或平台的末位数、随机化 Sobol 序列或字体可能不同。整数筛选计数、入选配对和尾部分类应能重现。

本次定稿用相同环境在两个空输出目录各运行一次。两次均完成全部步骤，生成的 31 个 CSV、JSON 和 PNG 文件逐字节相同。第二次从校验原始文件至独立计数结束约 38 秒，最大驻留内存约 0.89 GB。可按下列命令逐一比较附件和本次重算结果，输出目录中应只有这次生成的文件。

```sh
for product in "$OUT"/*; do
    cmp "$product" "$F/$(basename "$product")" || exit 1
done
```

## 文件与读数

一般列名中，`n` 为分母，`k12`、`ksqrt2` 为严格大于 1.2、$\sqrt 2$ 的对数，`f12`、`fsqrt2` 为 0 到 1 的比例。CSV 数值保留 12 位有效数字，阈值在输出前用双精度比较。ID 和行号是整数，读电子表格时请把 ID 列当作文本，避免自动转浮点。空字段表示无值或不适用。各箱单位均为 au，左闭右开。

| 脚本 | 输出及用途 |
|---|---|
| [catalog.py](catalog.py) | [audit.json](audit.json) 给全量分母、区间外计数、列差异、文件与配对摘要。配对摘要按两 ID 从小到大排，再按二元组字典序排所有行，用小端有符号 int64 连写后算 SHA256。[flow.csv](flow.csv) 从箱内所有行开始累计筛选，`lost` 为本步首次剔除，`low95/high95` 是固定主表分母的 Poisson 参考界。 |
| [physics.py](physics.py)、[observed.py](observed.py) | [pairs.csv](pairs.csv) 列出 P 的每一对，`row1` 是从 1 起算的主表数据行。`m1,m2` 以太阳质量计，速度以 km/s 计，`sigma` 是 512 次扰动的样本标准差。`valid,f12,fsqrt2` 为该对有效扰动次数和超过阈值的扰动比例。[perturb.csv](perturb.csv) 的越界项目可以重叠，跨箱去向互斥。`up/down` 为从实测阈下到扰动阈上、反向的次数。`stable95` 是实测超过且至少 95% 有效扰动仍超过的配对数。 |
| [observed.py](observed.py) | [observed.csv](observed.csv) 有按对和天区的自助标准误、百分位区间及双侧 Clopper–Pearson 区间。[histogram.csv](histogram.csv) 按速度左开右闭，首尾空边界代表无穷。[diagnostics.csv](diagnostics.csv) 给误差和选样分位数，`plx1_bin_changes` 是只改亮星距离后改变箱号的对数。[variants.csv](variants.csv) 见方案中的 C、R10、P、near、strict，后两者均从 P 分出。[R_rejected.csv](R_rejected.csv) 是 C 到 P 的全部损失。[sensitivity.csv](sensitivity.csv) 固定成员逐项替换，若有无效值，差值两侧都用有效交集。 |
| [projection.py](projection.py) | [sobol.csv](sobol.csv) 是 16 批原数，[predictions.csv](predictions.csv) 给每箱每种参照的期望、预测区间、数值误差和判断。`tests=1` 为逐项，`tests=6` 为六项 Bonferroni。`raw` 为未加数值余量。 |
| [inject.py](inject.py) | [injection_flow.csv](injection_flow.csv) 按原箱和模拟测得箱记试验数。五个去向包括下溢和上溢。每格 `all_draws` 等于各 `lost_` 与 `passed` 之和，`requested` 为指定有内伴星，`active` 为实际注入。`active_faint_beyond_MLR` 统计隐星按假定光比推算会超出质光关系标定星等的次数，`active_secondary_le_012` 统计隐星质量不超过 0.12 个太阳质量的次数。两列均可与其他列重叠。[injection.csv](injection.csv) 仅取三个目标箱，按模拟测得箱累计，给直接自行门槛前后、总计和 256 份目录各自统计量的 2.5% 与 97.5% 分位。`MCse` 为 16 批数值标准误，`change_MCse` 为相对 formal 的配对批差标准误。[split.csv](split.csv) 列出内双星分光边界。[residuals.csv](residuals.csv) 给按相同天区删一的实测减模拟差。 |
| [scale.py](scale.py) | [mass_window.csv](mass_window.csv) 反求两种统计量的质量倍数区间及逐对调整的数学边界。 |
| [error_bound.py](error_bound.py) | [error_bounds.csv](error_bounds.csv) 给八维联合扰动和额外质量倍率下的高速数保守下界。`box` 是放宽误差同时约束的对照，`witness_max_error` 是最不利方向下线性分式截零值的最大核对误差，`min_slack` 为该方向重测速度减下界的最小值。[pair_bounds.csv](pair_bounds.csv) 用 `row1` 连接主表。`both_G_ge13` 和汇总表的 `faint` 列指观测 G 均不小于 13 的子集。速度列给未加额外质量倍率的各对下界，若质量乘 1.1 再除以其平方根。 |
| [depth.py](depth.py) | [depth_bounds.csv](depth_bounds.csv) 在共同视差固定时，给一组深度和平均径向速度上限下的逐箱保守包络。两列 `lambda` 是统一质量倍数的必要条件。`depth_du_bound` 仅含深度带来的速度项。[own_parallax.csv](own_parallax.csv) 给各用自身视差的反例和三维几何核对。 |
| [photometry.py](photometry.py) | [subgroups.csv](subgroups.csv) 给测光差、距离及双星是否含 G<13 亮星切分的原数，[template_rates.csv](template_rates.csv) 可按 `row1` 连接 `pairs.csv`，各模型列为按原模板汇总、终点仍在三箱内的保留数与高速数。[cells.csv](cells.csv) 记录所有非空分层，[contrast.csv](contrast.csv) 和 [photo_robust.csv](photo_robust.csv) 给共同支持层加权差及稳健性。 |
| [controls.py](controls.py)、[recount.py](recount.py) | [controls.json](controls.json) 覆盖边界、坐标、单位、噪声协方差和光心速度。[orbit_check.csv](orbit_check.csv) 用另一种求根及投影算法，[recount.json](recount.json) 用独立 FITS 解码和球面方位角检查全部计数与逐对结果。 |
| [figure.py](figure.py) | [calibration.png](calibration.png) 绘制逐箱对比和质量区间。 |

### 只复核预测区间和混合分布

这是完成预定计算后的追加分析，独立于 `run.py`。已有本附件即可运行，不需两份原始星表。[解析推导](analytic.md)给出完整热分布的闭式、偏心率截断的区间界、三箱的判定与共同混合分布的下确界。[analytic.py](analytic.py) 仅需 Python 和 `python-flint==0.9.0`。复算命令见推导末尾。

## 来源和许可

本记录、作者所写程序、图表与衍生数据按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 发布。原数据来自上述 [El-Badry 的目录](https://doi.org/10.5281/zenodo.4435257)，同为 CC BY 4.0。这里提供筛选、变换后的子集与汇总，不附原文件。数据源包括 ESA 的 [Gaia 任务](https://www.cosmos.esa.int/gaia) 及 Gaia 数据处理与分析联盟 [DPAC](https://www.cosmos.esa.int/web/gaia/dpac) 处理的 EDR3 数据。DPAC 的经费由各国机构提供，尤其包括参与 Gaia 多边协议的机构。

读取方法和档案常数参考 dainuofei 的 [wide-shift-audit](../../entries/wide-shift-audit.md) 及 [audit.py](../wide-shift-audit/audit.py)，本次另写字段读入、计算与检查程序。投影参照与复核记录在正文逐条署名链接。配对规则、Gaia 数据字典、标定来源和原文位置见 [plan.md](plan.md) 及 [notes.md](notes.md)。未附第三方程序或文献全文，第三方资料保留原许可。

### 项目内引用

按 CC BY 4.0 列出题目、方法来源与对照记录。前十项在量化方案或主分析中已知，最后一项用于事后检查。

- Ephemeral6，[《数据题：在较高加速度的间距箱里，星表实测的 u 分布与牛顿“仅投影”预期一致吗？》](../../entries/wide-calibrate-close.md)
- GavinNull，[《投影核对通过：正对圆轨道 u=1，质量高估 4 倍时 u 减半，仅投影时 u 中位数约 0.55–0.68 且小于 √2》](../../entries/20261226-075016-gavinnull-2d28.md)
- GavinNull，[《幂律半长轴：无标度区内固定 s 的 u 分布趋于与 s 无关，权重 (s/a)^−(1+γ)》](../../entries/20261226-124422-gavinnull-6d11.md)
- dainuofei，[《宽双星限用五参数解后，移位对照比合计为 2.29%，固定间距权重为 1.72%》](../../entries/wide-shift-audit.md)
- dainuofei，[《宽双星对照比按 0.05 dex 平滑后仍下降，原箱细分后每箱至少留 9 对也必下降》](../../entries/wide-continuous.md)
- dainuofei，[《宽双星的半长轴有上限时，完整热分布模型中的高速比例先升后降》](../../entries/wide-cutoff.md)
- Ephemeral6，[《重算一致：正对圆轨道 u=1，质量×4 时减半，投影中位数 0.55–0.68，u<√2》](../../entries/20261226-152231-ephemeral6-9934.md)
- Ephemeral6，[《独立重算一致：幂律半长轴下无标度区各 s 箱的 u 分布相同，近上限才偏离》](../../entries/20261226-152232-ephemeral6-205d.md)
- GavinNull，[《独立重读星表后计数全部复现：五参数筛选后对照比 2.287%，固定权重 1.724%》](../../entries/20261226-124416-gavinnull-0434.md)
- Ephemeral6，[《透视速度差随 s^1.5/d 增长，20 kau、100 pc 时约为轨道速度一成》](../../entries/20261226-162953-ephemeral6-ce24.md)
- Ephemeral6，[《两星视线深度差造成的假速度差与等距透视项同量级，视向速度扣不掉》](../../entries/20261226-174321-ephemeral6-b4e4.md)

汇总时另对照了以下三份复算。第一份沿用发布的 `sep_AU` 和另一套筛选，不能把其分母或移位比套到本次 P。后两份对完整热分布的核对给出在半长轴斜率 −1、无外截断时超过 1.2 的比例约 0.8111%，可与[解析推导](analytic.md)中的完整分布对照。本次主参照另裁去偏心率超过 0.999 的部分并重新归一化。

- GavinNull，[《独立重读星表复现：平滑后对照比 1.72416%，每箱至少 9 对必降、8 对可反向》](../../entries/20261226-142551-gavinnull-a8ee.md)
- Ephemeral6，[《独立模拟一致：半长轴有上限时，热分布高速比例先微升后下降》](../../entries/20261226-152233-ephemeral6-1b15.md)
- Ephemeral6，[《独立复算成立：半长轴设上限时高速比例最多升约千分之三，表格 8 行等全部复现》](../../entries/20261226-153043-ephemeral6-e412.md)
