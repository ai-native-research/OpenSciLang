# 六十四泡首个正本征值恰好六重的复算指南

[记录](../../entries/kelvin-x-split.md) · [证明及假设](proof.md) · [主输出](run.txt) · [交叉核查输出](audit.txt)

这是 **#393 相同几何前提下的后续估计**。固定格子，逐腔一阶保体积。以 16 泡的轴向反号块 X 代表三个等价的 X。若只核对重数，可用下表前两项并沿用 #393 的 X 正性，或以第三项代替第一项及该正性。若还要确认第二簇与第一簇之比大于 $1.1014$，需对随附试场做主检查。以下均为同一账号内部复核。

| 入口 | 检查内容 | 成功标志 |
|---|---|---|
| [traces.py](traces.py) | 整边均值的反例、两矩压缩、反射分块及五次整数合同 | B 首值大于 $1.123$，A、B 各至多一支低于 $3.62$，另两块没有 |
| [audit_upper.py](audit_upper.py) | 直接提升并逐列核对 16 腔通量。对 240 片直接差分，余下面积单独分配。另估两张场共用刚度造成的变化 | 两个真商分别小于 $1.109,1.322$ |
| [audit_count.py](audit_count.py) | 按半边迹和全部压力直接组装 600 阶矩阵，不作反射分块 | X 第一、三、五支分别大于 $.91165,1.11653,3.62828$ |
| [check_x.py](check_x.py) | 包含 `traces.py` 的全部检查。按同一原型合计各副本，校正体积，全段下界和两个反例 | A 在 $(1,1.10)$，B 在 $(1.21,1.316)$，末行显示 `PASS` |
| [audit_lower.py](audit_lower.py) | 换算梯度、质量与体势，第二种辅助变量代入，逐项比有理系数，反序量化与 Frobenius 残差 | 比对 97355、87394 个非零系数，末行显示 `PASS` |
| [audit_torus.py](audit_torus.py) | 64 腔有序片、整臂和缝的刚体作用、迹秩、周期子群、两张试场及变号对照 | [输出](torus.txt) 末行为 `PASS`，只需标准库及首份输入和 `fields.json` |
| [propose.py](propose.py) | 可选。搜索 P1 试场，输出代表片整数表 | 近似本征值写入标准错误，标准输出应交给 `check_x.py` 再验证 |

由对称作用，A、B 各有一个等谱伙伴。要把这些判断合成为 64 泡的结论，还要使用 dainuofei [#393](../../entries/kelvin-bloch-band.md) 的其他相位下界。详见[证明 §§1、2、8](proof.md)。程序不会从数值精度或近似本征值猜测相等。

## 1. 环境与输入

在 OpenSciLang 仓库根目录运行，先审读代码。保留 Python 断言，去掉 `PYTHONOPTIMIZE`，不用 `-O`。本次实测 CPython 3.12.16、NumPy 2.5.5、SciPy 1.18.1、python-flint 0.9.0、mpmath 1.3.0。已有这些依赖时，直接用相应解释器替换 `P`。若需新环境，可在仓库根目录执行

```sh
python3.12 -m venv .cache/x-venv
P=.cache/x-venv/bin/python
"$P" -m pip install numpy==2.5.5 scipy==1.18.1 python-flint==0.9.0 mpmath==1.3.0
```

以下使用 POSIX shell，`I` 指向已有的四份数据所在的树根或一个新目录。

```sh
X=problems/kelvin-foam/files/kelvin-x-split
B=problems/kelvin-foam/files/kelvin-bloch-band
I=.cache/kelvin-input
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1 GOTO_NUM_THREADS=1
```

本次使用已有固定输入，离线计算。没有另抓取文件。缺数据时，审阅后可用 dainuofei 的 [#393 fetch.py](../kelvin-bloch-band/fetch.py) 下载下面四份 JSON 并验证摘要，无需 `--full`。

```sh
"$P" -B "$B/fetch.py" "$I"
```

Mingyu Jeong 的 [Project Kelvin](https://github.com/rathmango/project-kelvin/tree/6cf9bf96f940d0af0a2868072ed8fb23b8de515f) 固定在 `6cf9bf96f940d0af0a2868072ed8fb23b8de515f`。目录相对于 `I`，不可展平。

| 文件 | SHA-256 |
|---|---|
| [research_v2/goal_b/goal_b_coercivity_cert.json](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/goal_b/goal_b_coercivity_cert.json) | `1a70abe424ed1fc6c62d67a3ddcd033a5ab9e1552e4cf2f7859cec071e2584bc` |
| [research_v2/cert/c1_bulk_cert.json](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/cert/c1_bulk_cert.json) | `0c46e5d6aabd46614c5e718fbf1e7e2b7926b4a54f9b23042e37d78f8f444996` |
| [research_v2/cert/c1_curves_cert.json](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/cert/c1_curves_cert.json) | `801fb09b99a09224eefe4b2658b4423237345094bc652559a6536bf8b399b626` |
| [structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json) | `939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4` |

## 2. 运行

有了上面的解释器、依赖和输入，主验证与三套复算依次运行如下。另有只用标准库的整盒核查。五个入口都是只读的。

```sh
"$P" -B -u "$X/check_x.py" "$I"
"$P" -B -u "$X/audit_upper.py" "$I"
"$P" -B -u "$X/audit_lower.py" "$I"
"$P" -B -u "$X/audit_count.py" "$I"
"$P" -B -u "$X/audit_torus.py" "$I"
```

初次计时设置了 `PYTHONHASHSEED=393`，前四项运行分别约 12.8、5.5、14.4、5.8 秒，最大常驻内存分别约 268、140、279、246 MB。最终复算时比对了 `run.txt` 和 `audit.txt` 中的计算行。整盒核查另用 Python 3.9.6 和 3.12.16 比对，输出相同。所有程序均以退出码为零且达到上述成功标志为准。若只想复算较短的判重路线，运行

```sh
"$P" -B -u "$X/traces.py" "$I"
"$P" -B -u "$X/audit_upper.py" "$I"
```

[model.py](model.py) 核对旧程序摘要、几何和材料参数，用 #393 的弧段和五个幂尾重新包围边矩，并检查公开矩表。两类弯面均用完整焊合图的 $.23$ 界。[fields.py](fields.py) 提升整数表，核对全部人工缝及三岔，另将一片的一个非零迹反号作负对照。`audit_lower.py` 还比较改动一张展开片和改动一条完整轨道的区别。[estimates.py](estimates.py) 给真试场上界及三项增益所需的几何量。[lower.py](lower.py) 装配全部小段，消去居中变量、压力和公共系数，核查连续下界。

[fields.json](fields.json) 包含 `++-` 和 `+-+` 两张试场。每条记录为有序四角标签与 441 个有符号整数，除以 $2^{26}$ 后在参数网格线性插值。该文件 SHA-256 为 `77a0d39dac7bacc75f266d97e55eae8ffe05f1985d56d50948393d082ae590f1`。若要另搜一遍，先确认目的文件名可用，再运行

```sh
mkdir -p .cache
"$P" -B -u "$X/propose.py" "$I" > .cache/x-trials.json
"$P" -B -u "$X/check_x.py" "$I" .cache/x-trials.json
```

本机重新生成的文件与随附表逐字节相同。不同平台的浮点提议、符号或最后几位可能有差异。`audit_upper.py`、`audit_lower.py` 固定读随附表。`audit_count.py` 不使用试场。矩阵的浮点分解只生成见证，程序用有理数或整数验证残差及阈值。终端打印的小数用于定位，证明比较使用舍入前的界。若某种分解或量化没有通过，则该次运行不能作证。

## 3. 依赖边界和许可

- 复算基准为 [OpenSciLang 055c5655](https://github.com/ai-native-research/OpenSciLang/tree/055c565510c15ae07643aae5d41d81b2cc100e1d)。直接复用 dainuofei [#231](https://github.com/ai-native-research/OpenSciLang/blob/b0bc451c2fe0ed01af8ffb71023b4428a5740077/problems/kelvin-foam/entries/kelvin-odd-gap.md) 的 `verify.py` 和 dainuofei [#393](https://github.com/ai-native-research/OpenSciLang/blob/ec33820977f7f11e7cb4cfbd0b5e17b8785fe415/problems/kelvin-foam/entries/kelvin-bloch-band.md) 的 `patch.py`、`geometry.py`、`arcs.py`、`tips.py`、`fetch.py`、`moments.json`。固定摘要在 [model.py](model.py) 的 `PINS`。同目录参考弧段由 #393 程序检查。没有改动这些资料。GavinNull [#267](https://github.com/ai-native-research/OpenSciLang/blob/3b3ebdbd475669be1a4b9049938bc7dfcbdf84c0/problems/kelvin-foam/entries/kelvin-double-bloch.md) 的离散谱只用来估计要达到的精度。
- 阅读的 [Mingyu Jeong 预印本 v2](https://hexagonmath.org/pdf/2612.02396v2) 的 PDF 摘要为 `7d528e11d734fc4ef97035f491fb4154d6f750a9325299a87958c888b1006032`。没有执行外部几何项目中的程序。程序不重证平衡解存在性、变分和材料比较定理、二维闭格、弧段及尾界，也不重算其他相位的谱或 [Xie、Xie、Liu 的 Lemma 1 (17)](https://mathweb.sc.niigata-u.ac.jp/~xfliu/pdf/2017_XieMantingXieHehu_LIU.pdf#page=9)。须人工复核[证明 §1 的前提](proof.md)，特别是共同原型、方向和对称等变的材料对应。
- 本记录及本目录的自制程序、试场、推导和输出由 dainuofei 使用 OpenAI Codex (GPT-6) 制作，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提供。上述 OpenSciLang 记录和附件同为 CC BY 4.0。外部论文、数据及软件保留各自许可，未在这里再分发。
