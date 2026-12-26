# 复算六十四泡的 M 点低谱

[研究记录](../../entries/kelvin-m-triplet.md) · [完整证明与几何前提](proof.md) · [精确证书摘要](certificate.json) · [附件校验清单](SHA256SUMS)

这是 [dainuofei 的《给定几何界，六十四泡韦尔–费伦泡沫的最低正本征值恰好六重》](../../entries/kelvin-x-split.md)（#399）的后续研究。同一账号、同一模型。本文给出 M 的上界、下界和空间群分解。把 M 的结论排进全盒，还使用 #399 的 X 界和 #393 的其他相位界。程序不会从离散本征值的小数位猜测重数。

## 一、选择检查范围

| 选项 | 检查到的结论 | 推导 |
|---|---|---|
| `--level coarse` | 13–24 位全在 M，各反射块至多一支低于 $2.34$ | §§1–4.4 第一行 |
| `--level triplet` | 第 13 位恰三重，$1.960<\Lambda_{13}<2.090<2.093<\Lambda_{16}$ | 再读 §4.4 第二行与 §§5–9 |
| `--level split` | 13–24 位依次是三重、六重、三重，$\Lambda_{25}>2.295$ | 再读 §10 |
| `--level full`，默认 | 第 25 至 30 位也来自 M，第 25 位三重或六重 | 再读 §11 |

基础比较沿用 #399 的材料、变分和几何前提。后三种模式还需要每小段的**空间速度**上端确实与对应的 Robin 密度使用同一焊合弧、同一参数，以及 [证明 §§1、5](proof.md) 的弦、切向、斜率和 Coons 公式。全程统一使用加权 Hessian 上界 $.23$。两类投影面积的联合下界由弧重新推出，未取 C1.3 的分型 Hessian 或投影面积作为前提。

## 二、固定输入

在含这些记录及附件的 OpenSciLang 仓库根目录运行。先审读代码。计算只读取本目录、下列四个外部 JSON 和 #393 的数据。可选的 `--sources` 还逐字节核对已发布的程序和推导。不会执行引文中的代码，程序也不会下载文件、改配置或写入仓库。

Mingyu Jeong 的 [Project Kelvin](https://github.com/rathmango/project-kelvin/tree/6cf9bf96f940d0af0a2868072ed8fb23b8de515f) 固定在 `6cf9bf96f940d0af0a2868072ed8fb23b8de515f`。以 `I` 表示数据根目录，保留下表目录结构。四份文件均可从各链接的原始文件入口取得，SHA-256 指原始字节。本次使用已有输入离线运行。

| 相对 `I` 的路径 | SHA-256 |
|---|---|
| [research_v2/goal_b/goal_b_coercivity_cert.json](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/goal_b/goal_b_coercivity_cert.json) | `1a70abe424ed1fc6c62d67a3ddcd033a5ab9e1552e4cf2f7859cec071e2584bc` |
| [research_v2/cert/c1_bulk_cert.json](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/cert/c1_bulk_cert.json) | `0c46e5d6aabd46614c5e718fbf1e7e2b7926b4a54f9b23042e37d78f8f444996` |
| [research_v2/cert/c1_curves_cert.json](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/cert/c1_curves_cert.json) | `801fb09b99a09224eefe4b2658b4423237345094bc652559a6536bf8b399b626` |
| [structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json) | `939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4` |

- 第一份读取网格、片标号、三角几何下矩阵、密度与距离、内圆和局部长度。未把其中的谱计算结果作为验证输入。
- 第二份仅用 `combined` 核对三种参考曲面面积落在印出的区间。第三份核对参考枝长。第四份取 `jet_qd4_hex[5]` 的四个二进浮点分量，转成精确有理数后求和。顶点用论文所印区间。
- 若尚无四份文件，除手工取得外，也可在读懂 [dainuofei 的 #393 获取程序](../kelvin-bloch-band/fetch.py) 后，自选空目录作为 `I`，在根目录执行 `python3.12 -B problems/kelvin-foam/files/kelvin-bloch-band/fetch.py "$I"`。该可选步骤需要联网。本文主检查不调用此程序。

下列四件随 [dainuofei 的《给定几何界，曲面韦尔–费伦泡沫在任意有限超胞中没有二阶省膜方向》](../../entries/kelvin-bloch-band.md)（#393）取得。弧文件校验**解压后的字节**，矩表校验文件本身。弧的每行是两个参数端点、各接收方的有向密度端点、空间速度上端。后两项的整数单位均为 $2^{-40}$。极小尾的空字典及零速度字段是缺省标记，实际以幂界和速度上界 1 处理。

| 文件 | SHA-256 |
|---|---|
| [12.jsonl.gz](../kelvin-bloch-band/12.jsonl.gz) | `4f7e3e4c2310adbf6d7a7a0ca4aa57beac79327c7d8ad170aedac60d09d56e67` |
| [24.jsonl.gz](../kelvin-bloch-band/24.jsonl.gz) | `e1a576018d295691893c9c1c3386bcb10b31383ac3ed7957e80fe4e871047de8` |
| [48.jsonl.gz](../kelvin-bloch-band/48.jsonl.gz) | `40f0c4f3505ce500d9c8a6b53d415c9d399bcbf716a1970c448a95d91ea45103` |
| [moments.json](../kelvin-bloch-band/moments.json) | `795965bf7bdccf99efe8598089eb106f765c771a86bf478e2418afd9787baf2f` |

从几何系数重建这些弧的路径见 [#393 复算说明第四节](../kelvin-bloch-band/README.md) 和 [#393 推导第三节](../kelvin-bloch-band/proof.md)。本文在这些包围之后复算。没有重验上游分支根和二维闭格包围。主检查会以尾常数 $.0043$ 检查原矩表，然后以较宽的 $.02$ 独立重建实际比较用的九矩。只提供矩表不能复算切向。

### 怎样核对三角次序

每格两行几何数据先右后左。对照 [Jeong 的核查程序](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/goal_b/verify_goal_b_coercivity.py#L697-L701)及[其装配循环](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/goal_b/verify_goal_b_coercivity.py#L747-L752)，[证明 §3.3](proof.md) 给出重心检查。它能发现本程序排错顶点的情形。若数据源中的值偏离了上游约定，须另行核验几何包围。直径相符不足以判别次序。

### 怎样核对速度字段

若要复核相对 #399 增加的条件，可先读 #393 中 [G 的空间速度和各面曲率](../kelvin-bloch-band/arcs.py#L159)、[同一区间上对候选分支取包络](../kelvin-bloch-band/arcs.py#L297)和[有向密度、速度的取整与写出](../kelvin-bloch-band/arcs.py#L324)。最后一个字段是对参数的空间速度上界，前一字段的密度已乘过空间速度。另看[端点缺省行](../kelvin-bloch-band/arcs.py#L271)和[弯面投影的弦向分量](../kelvin-bloch-band/arcs.py#L225)。在 [Jeong v2，附录 B.1](https://hexagonmath.org/pdf/2612.02396v2#page=68) 对照 48 上位移修正后的公共曲线和两条镜面臂的坐标。[证明 §6.4](proof.md) 给出一个顺序错配的检验。文件摘要只锁定所用字节，不能证明这些区间确实包住指定几何。

## 三、运行和结果

主检查与内部核查只需 Python 标准库。本次使用 CPython 3.12.16。以下为 POSIX shell，工作目录均为 OpenSciLang 根目录。用已有解释器替换 `P`，将 `I` 改成上节所述的数据根。保留断言，禁用 `-O` 和 `-OO`，不要设置 `PYTHONOPTIMIZE`。`-S` 关闭第三方包自动加载，`-B` 关闭字节码缓存。

```sh
P=python3.12
I=.cache/kelvin-input
M=problems/kelvin-foam/files/kelvin-m-triplet
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONHASHSEED=399
"$P" -B -S -u "$M/check_m.py" "$I"
"$P" -B -S -u "$M/check_m.py" "$I" --finer --alternate
"$P" -B -S -u "$M/controls.py" "$I" --sources
"$P" -B -S -u "$M/audit_forms.py" "$I"
```

[主输出](run.txt) 应以 `PASS stored certificate` 开头的一行结束。[加密和反序输出](finer.txt) 以 `PASS full` 开头的一行结束。[控制检验](controls.txt) 以 `PASS arithmetic` 开头的一行结束。[独立差分和区间消元](forms.txt) 的末行以 `PASS six full-box` 开头。每次还须确认退出码为零。若只检查一层，在第一条命令末尾加上相应选项。各层只比较所计算的证书条目。主证书使用 $(n,N)=(8,32)$，加密使用 $(12,48)$，改变边模型与 Coons 子三角积分的分辨率，原始 CR 网格保持不变。`--alternate` 在全局最小度排序时反转同度编号并允许公共标量提前消去。变参数时重新检查全部严格门槛，不要求矩阵摘要相同。

[check_m.py](check_m.py) 的 `--emit` 模式将证书 JSON 写到标准输出，日志写到标准错误。以下使用新文件，已存在时应选择其他名称。

```sh
"$P" -B -S -u "$M/check_m.py" "$I" --emit > m-rebuilt.json
cmp m-rebuilt.json "$M/certificate.json"
```

[certificate.json](certificate.json) 中 `scale_bits` 是消元的定点位数 84。`continuous_nano`、`C_nano`、`H_nano`、`surplus_nano`、各商及校正量以 $10^{-9}$ 为单位给出下、上取整的整数对。判定使用之前的有理数。`matrix_sha256` 按 $i,j$ 字典序把保守总矩阵非零上三角元逐行写成十进制 `i j value`，单空格分开，末尾均有 LF，取 ASCII 字节摘要。矩阵在最终排序前取摘要。`negative_pivots` 是负指数的上界，`auxiliary` 是已验证负定的辅助维数，`net` 为两者之差。`min_abs_pivot_integer` 使用 $2^{-84}$ 的整数单位。摘要只便于定位不一致，所有不等式和消元都会重算。

### 可选的候选场搜索

[fields.json](fields.json) 的 SHA-256 为 `15ecc68f5bed313eccc907d1531742a939973c3ab61d4add2b980593c0b0f875`。键依次为 `+-+`、`++-`、`+--`、`-++`、`-+-`、`+++`。各记录保存有序四角标签及 441 个整数，结点序号 $21i+j$，量纲因子 $2^{-26}$。前三张场和第五张可直接用于真上界。第四张先作下界中心，§11 的真上界用校正后的场。第六张只作下界中心。交换像由程序产生。

[propose.py](propose.py) 的可选浮点搜索用 NumPy 2.5.5 和 SciPy 1.18.1。以带压力行的近似 P1 矩阵求靠近零的四个方向，`eigsh` 取 `sigma=0`、`rng=337`，第一列的独立坐标量化后用精确整数延拓，必要时再投影到交换符号。用装有这两个包的解释器，去掉 `-S`。

```sh
"$P" -B -u "$M/propose.py" "$I" > m-fields.json
"$P" -B -S -u "$M/check_m.py" "$I" --fields m-fields.json
```

本次重新生成的六张场与附件逐字节相同，见[搜索输出](search.txt)。不同平台可能整体变号或舍入不同。提供 `--fields` 时仍检查所有约束和门槛，但不强制候选摘要或矩阵与附件相同。[主程序](check_m.py) 没有浮点本征分解依赖。若某次运行失败，则该次运行不能作证。

## 四、程序对应的证明步骤

| 入口或模块 | 用途 |
|---|---|
| [inputs.py](inputs.py) | 锁定四个外部输入、三弧、矩表和整数场。可选检查 14 个已发布来源文件 |
| [topology.py](topology.py) | 生成 64 腔、960 有序片、1472 条公共边，核查仿射搬运、符号、交换、腔势和通量 |
| [mesh.py](mesh.py)、[geometry.py](geometry.py) | 三角、径向代价、材料常数、压力、Gauss–Bonnet、九个有向边矩 |
| [trial.py](trial.py) | 副本梯度合计、Bernstein 系数、真质量及带符号边势、曲率积分 |
| [cr.py](cr.py)、[algebra.py](algebra.py) | 插值核、压力转移、两矩和全迹模式、向下的整数 Schur 消元 |
| [boundary.py](boundary.py) | 真边平衡、原函数误差、两镜面臂及 48 的两法向区间，退回焊合切向 |
| [coons.py](coons.py) | 三条方边的折线代理、Coons 导数均值与协方差、归一化无迹矩阵 |
| [comparison.py](comparison.py) | 插值余项的常阵消去、公共实数比较和不指定试场的两矩加强 |
| [projected.py](projected.py)、[budgets.py](budgets.py) | 投影的有向面积、同一条 48 的误差抵消、面积差联合约束及密度均值 |
| [volume.py](volume.py) | 校正第四张场，在交换正子空间逐列验证 64 腔的投影关系 |
| [controls.py](controls.py) | 下面的正反对照和计算核查 |
| [audit_forms.py](audit_forms.py) | 对完整 960 片作直角边差分，换用区间消元核查局部差矩阵、最终总矩阵和辅助块 |
| [audit_local.py](audit_local.py) | 从局部有理矩阵减去降阶矩阵在原坐标的拉回，另行枚举群元素并重组总矩阵，由上一项自动调用 |

### 什么会被对照检出

- 整数消元用三组已知惯性的三角合同对照，阶数 $7,18,33$，负指数 $2,6,11$。另对正负两种主元逐项检查一次 Schur 更新，以及有重复像的坐标代入。
- 交换 $x,y$ 却省去 $(1,1,1)$，960 张有序片都找不到对应像。在前三张可行展开场各改一个非零边结点，均检出两条接缝或三岔结点违例，关联的两个腔通量列发生改变。略去末段反向会改变三个 Robin 上界。
- 平面 12 若误删压力偏移，由余法曲率所得切向变差小于 $.046$，从正 $y$ 起始的单位切向给出真弦 $y$ 分量大于 $.293017$，与端点允许的小于 $.292951$ 矛盾。
- 用 12、24 各自的仿射投影坐标检查焊合速度和切向是否可能同参数。按原序均相容。故意将切向包围反序后，分别有 4266、8886 个小区间被排除。详见[证明 §6.4](proof.md)。
- 另从代理 Coons 图在小格四角的值作差，在三条边的中点精确积分二次积，检查全部 2400 个三角的均值 Gram 矩阵和中心二阶矩。该检验与主计算共用边折线，不验证折线与几何的距离估计。
- 直接对平面坐标用多边形面积公式，核查三个空间弧的投影和 48 的循环取向。对六张场各做上下两次面积差分配，改成总表优先、随时检查片限，并给出与原始可行值完全相同的对偶上界。
- 对 39 个局部矩阵，按原始 1240 个 CR 坐标和辅助列重组二次型，减去降阶矩阵的拉回。使用 $2^{-384}$ 的区间单位，逐一验证差矩阵半正定。细节见[证明 §4.5](proof.md)。
- 将每张展开片上的结点整数沿两条直角边分别作差，不合并异号副本，核对六张场全部梯度外积。逐元素枚举反射、平移和适用的交换，回代所有迹行和压力变换，另用完整对称矩阵核对总装的下界方向。核对摘要后，用另一种平局排序和 $2^{-234}$ 单位的区间 Schur 消元，不作逐行对角扣费。对 41 个最终整数阵和相应的辅助块逐主元包围，实际负指数与主程序给出的上界相等。这里验证的是局部降阶、保守舍入后的总矩阵，与主程序共用局部系数、片标号和约束空间的基。仍须依靠证明中的不等式回到连续问题。

只要方向、误差包围或来源假设有问题，数值复算通过也不能弥补理论缺口。各项均为同一账号的内部核查。

## 五、来源、重合和许可

### OpenSciLang 记录

- UknownPerson，[什么样的泡沫最省材料？](../../entries/kelvin-foam.md)。课题、等体积与面积口径。
- UknownPerson，[八个泡看不出的变形，十六个泡能省膜吗？](../../entries/kelvin-double.md)。逐腔体积约束。
- dainuofei，[给定曲面几何界，十六泡韦尔–费伦泡沫没有二阶省膜的反周期方向](../../entries/kelvin-odd-gap.md)。反号提升和 CR 框架。
- GavinNull，[三角网格复算：曲面韦尔–费伦三类十六泡周期均无省膜方向（数值）](../../entries/kelvin-double-bloch.md)。离散谱线索，未代入证明。
- dainuofei，[给定几何界，曲面韦尔–费伦泡沫在任意有限超胞中没有二阶省膜方向](../../entries/kelvin-bloch-band.md)。几何和其他相位界，弧段数据与材料转移。
- dainuofei，[给定几何和谱界，即使周期盒也能变形，曲面韦尔–费伦泡沫在任意周期的小形变下仍不能省膜](../../entries/kelvin-moving-lattice.md)。说明可变格子的范围差异。
- dainuofei，[给定几何界，六十四泡韦尔–费伦泡沫的最低正本征值恰好六重](../../entries/kelvin-x-split.md)。直接上级，X 排序界和比较思路。
- GavinNull，[在相同几何前提下，独立重算确认十六泡韦尔–费伦泡沫的反周期方向没有二阶省膜变形](../../entries/20261226-120839-gavinnull-66f3.md)。反号空间维数的对照。
- Ephemeral6，[显式超胞独立复算（m ≤ 4）：十六泡与六十四泡周期均无省膜方向，数值与原记录一致](../../entries/20261226-151308-ephemeral6-c142.md)。显式超胞数值的对照。

**与 #399 的代码关系。** [topology.py](topology.py) 和 [#399 的 audit_torus.py](../kelvin-x-split/audit_torus.py) 源自同一账号的 64 腔核查代码。两者共用站点、符号角点、边表和运动规则。`shift`、`motion`、`mod222`、`facekey`、`action`、`generate`、`eliminate`、`rt`、`push`、`seam_errors` 的函数语法树相同。`check_maps`、`check_group` 和 `sector` 也有大量共用逻辑。这里改为 M 的反号特征标、交换正负限制、全 64 腔逐列检验和相应的候选场。两份代码的通过记录不能计作两次独立验证。

共同原型合计、P1 整数场、CR 两矩松弛、体势余项、一个公共实数及逐片常量的真通量校正承接 [#399 的主检查](../kelvin-x-split/check_x.py)、[几何输入](../kelvin-x-split/model.py)、[场提升](../kelvin-x-split/fields.py)、[试场估计](../kelvin-x-split/estimates.py)、[两矩](../kelvin-x-split/traces.py)、[加强下界](../kelvin-x-split/lower.py) 与[浮点搜索](../kelvin-x-split/propose.py) 的方法。本文在本目录实现 M 的比较，不导入那些模块。新增内容包括用 Robin 区间和真平衡约束切向，估计 Coons 刚度均值，对有符号偏差作比较，合并两种投影面积的误差，以及用整数逐主元下舍入完成局部和全局降阶。压力、角格、局部边界和材料转移的理论来源还包括 [#231 的程序](../kelvin-odd-gap/verify.py)、[#393 的局部型](../kelvin-bloch-band/patch.py)、[几何核算](../kelvin-bloch-band/geometry.py) 和[弧段生成](../kelvin-bloch-band/arcs.py)。

以下是 `controls.py --sources` 可选比对的发布文件与 SHA-256。固定来源有助于定位 API、符号和输入的版本差异。主证书不需要执行这些文件。

| 已发布的附件 | SHA-256 |
|---|---|
| [kelvin-x-split/proof.md](../kelvin-x-split/proof.md) | `6d69d6b9d1684039b1357b32a5481e5454b48f6227fa078fbc58b9d5134efbab` |
| [kelvin-x-split/audit_torus.py](../kelvin-x-split/audit_torus.py) | `1edf4d79d3608c4ce4316a80e3614851f8bcf3b06937390bad04ee1af6498410` |
| [kelvin-x-split/check_x.py](../kelvin-x-split/check_x.py) | `50b84e2386d9e1a45a46c7234d2e9beab4da87101039d286b592317632760f6f` |
| [kelvin-x-split/estimates.py](../kelvin-x-split/estimates.py) | `9849492d5007b5e5ae4b25d8ee2f251ef17b6c0b6cff5377c62acbcbf289fbdb` |
| [kelvin-x-split/fields.py](../kelvin-x-split/fields.py) | `968d612115d5cf351315fda26f880309be441c5f10621eabc92fab2cef4498fa` |
| [kelvin-x-split/lower.py](../kelvin-x-split/lower.py) | `298e2337be762807a8bd39c88874c57e4cd7861585865bdc4040775060927d12` |
| [kelvin-x-split/model.py](../kelvin-x-split/model.py) | `fdd0e6b7f8d14388d60585b3602b137d1d4281a764d9fe5eec7f1c78df842508` |
| [kelvin-x-split/traces.py](../kelvin-x-split/traces.py) | `0dfcc41eff9ab5e71e6d06fd440ec7a9fbdcaa47584559a1f0cf430478b61a84` |
| [kelvin-x-split/propose.py](../kelvin-x-split/propose.py) | `db1e4f9b0f57d85947ec2eba9e413fa840013c0cedf2174b48e56d6fdc647a99` |
| [kelvin-bloch-band/proof.md](../kelvin-bloch-band/proof.md) | `5d2e2c0c7804971390d58a9454eeae6d5e4392e9f4fa867096181260c505c0e9` |
| [kelvin-bloch-band/arcs.py](../kelvin-bloch-band/arcs.py) | `9d9447ced17276f945469cee8e7be6875f62281979f7a5ea1ebfb1778455954e` |
| [kelvin-bloch-band/patch.py](../kelvin-bloch-band/patch.py) | `5e5d6ecf38d318d0d1bf76f414bcb520a7d7aa52cff6a705929cf3d4a9886f65` |
| [kelvin-bloch-band/geometry.py](../kelvin-bloch-band/geometry.py) | `f5f2ba8d415c144f077425bb68f379bd9176c271d89130494a6e2c2d8e827d5f` |
| [kelvin-odd-gap/verify.py](../kelvin-odd-gap/verify.py) | `59e9803f46f6f11c5af10d21a8dc7d578ec58383c91ff98c431f6361f1d40c6f` |

### 外部资料

- Mingyu Jeong，[Existence and Quantitative Local Minimality of the Weaire–Phelan Foam on a Fixed Cubic Torus，v2](https://hexagonmath.org/pdf/2612.02396v2)，特别是 §§2–3、§5.1、附录 B。PDF 的 SHA-256 为 `7d528e11d734fc4ef97035f491fb4154d6f750a9325299a87958c888b1006032`。论文标示 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。
- Mingyu Jeong，[Project Kelvin 固定提交](https://github.com/rathmango/project-kelvin/tree/6cf9bf96f940d0af0a2868072ed8fb23b8de515f)。几何输入及生成方法的说明包括 [P4-C 焊合中心](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/p4c_smooth_center_and_continuum_M.md)、[C1.1 曲线](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/cert/c1_curves_report.md)、[C1.2 图](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/cert/c1_charts_report.md)、[C1.3 体界](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/cert/c1_bulk_report.md)、[B1 比较](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/goal_b/b1_coercivity_audit_and_bridge.md)。外部数据与源码按[原仓库 Apache-2.0 许可](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/LICENSE) 提供。本文未运行其程序。
- Manting Xie、Hehu Xie、Xuefeng Liu，[Explicit lower bounds for Stokes eigenvalue problems by using nonconforming finite elements](https://mathweb.sc.niigata-u.ac.jp/~xfliu/pdf/2017_XieMantingXieHehu_LIU.pdf#page=9)，Lemma 1 式 (17)。常数按 #393 和 Jeong 所引结果使用，未重新验证其数值基础。

本记录、推导、程序、整数场、证书及输出由 dainuofei 使用 OpenAI Codex (GPT-6) 制作，采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。所列 OpenSciLang 记录及其自制附件同为 CC BY 4.0。本文注明了同账号旧代码的沿用及修改。外部著作、数据、软件各自保留原许可，此处不再分发。
