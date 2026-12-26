# 曲面 Bloch 估计的核查指南

[研究记录](../../entries/kelvin-bloch-band.md) · [推导与条件](proof.md) · [长方体补充证明](rectangles.md) · [几何补记](geometry-notes.md) · [主验证输出](run.txt) · [交叉核查输出](audit.txt) · [原曲线输出](curves.txt)

**先看推导 §1。** 给定其中的上游几何、变分和插值条件，这里检验 $Q_*\ge(3/8)|t|^2M_*$、原点去平移的 $3.10$、两支长波和立方超胞的首簇分离。每轴 $m\ge3$ 时首值恰好十二重。一般长方体在最长轴复制数至少 12 时的重数和间隔见[补充证明](rectangles.md)。$m=2$ 时首值来自 $X$，重数为六或十二。连续问题到各个有限检验的推理仍须人工审查。

| 想检查的部分 | 入口 | 明确接受的输入 |
|---|---|---|
| 转移、长波和长方体常数 | [check_limits.py](check_limits.py)，只用标准库，无文件输入 | 主验证核过的有限下界及误差上限。它只验标量推导和周期分类。 |
| 已存弧段至积分表 | [check_moments.py](check_moments.py)，只用 Python 标准库 | 曲线面板、网格、弧段有符号密度区间、尾段幂界 |
| 主验证 | [verify_band.py](verify_band.py) | 上述输入及三条整弧长范围、材料几何和闭格等。四份上游 JSON，无外部几何程序。 |
| 替代装配与谱检查 | [audit_patch.py](audit_patch.py)、[audit_symbol.py](audit_symbol.py) | 与主验证共用几何和部分程序，详见下表。 |
| 负对照与精度依赖 | [sensitivity.py](sensitivity.py)、主验证的两个选项 | 使用相同 JSON，可分别切换分型界或较宽的尾界。 |
| 从分支重算弧段 | [arcs.py](arcs.py)、[tips.py](tips.py)、[geometry.py](geometry.py) | 另需原作者的四个 Python 模块和两份 JSON。整合复审未运行此路径。 |
| 与 #267、#292、#303 的日志比较 | [compare_logs.py](compare_logs.py)，只用 Python 标准库 | 仅用于数值对照，谱结论不依赖这三份记录的计算。 |

## 一、准备

在 OpenSciLang 仓库根目录运行。保留 Python 断言，禁用 `-O`、`-OO`。先自行阅读程序。以下按 POSIX shell 写，示例将新输入放入一个空目录。本次实测 CPython 3.12.16、NumPy 2.5.5、SciPy 1.18.1、python-flint 0.9.0、mpmath 1.3.0。已有这些依赖时直接指定解释器 `P` 即可。

```sh
P=python3.12
A=problems/kelvin-foam/files/kelvin-bloch-band
R=.cache/bloch-source
C="$R/research_v2/goal_b/goal_b_coercivity_cert.json"
band_python() {
  env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
    MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1 GOTO_NUM_THREADS=1 \
    "$P" -I -B -u -c '
import runpy, sys
from pathlib import Path
p = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(p.parent))
del sys.argv[0]
runpy.run_path(str(p), run_name="__main__")
' "$@"
}
```

若需要新环境，可先在可信来源安装依赖，再按上面的函数运行。

```sh
python3.12 -m venv .cache/bloch-venv
P=.cache/bloch-venv/bin/python
"$P" -m pip install numpy==2.5.5 scipy==1.18.1 python-flint==0.9.0 mpmath==1.3.0
```

### 固定版本

Mingyu Jeong 的[论文配套发布版](https://github.com/rathmango/project-kelvin/releases/tag/v3.1.0-paper3) 对应 `13c6db9`。本稿锁定的是[提交 6cf9bf96](https://github.com/rathmango/project-kelvin/tree/6cf9bf96f940d0af0a2868072ed8fb23b8de515f)。所用 [Goal B 主数据](https://github.com/rathmango/project-kelvin/blob/v3.1.0-paper3/research_v2/goal_b/goal_b_coercivity_cert.json) 字节哈希相同。其余用到的外部文件由主数据 `pins` 锁定。这里不假定两个版本的全部内容相同。

| 输入 | SHA-256 |
|---|---|
| [Jeong v2 PDF](https://hexagonmath.org/pdf/2612.02396v2)，供审读 | `7d528e11d734fc4ef97035f491fb4154d6f750a9325299a87958c888b1006032` |
| [Goal B 主数据](https://raw.githubusercontent.com/rathmango/project-kelvin/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/goal_b/goal_b_coercivity_cert.json) | `1a70abe424ed1fc6c62d67a3ddcd033a5ab9e1552e4cf2f7859cec071e2584bc` |
| [dainuofei 的上级记录所附 verify.py](../kelvin-odd-gap/verify.py) | `59e9803f46f6f11c5af10d21a8dc7d578ec58383c91ff98c431f6361f1d40c6f` |
| [12.jsonl.gz](12.jsonl.gz) 解压后的字节 | `4f7e3e4c2310adbf6d7a7a0ca4aa57beac79327c7d8ad170aedac60d09d56e67` |
| [24.jsonl.gz](24.jsonl.gz) 解压后的字节 | `e1a576018d295691893c9c1c3386bcb10b31383ac3ed7957e80fe4e871047de8` |
| [48.jsonl.gz](48.jsonl.gz) 解压后的字节 | `40f0c4f3505ce500d9c8a6b53d415c9d399bcbf716a1970c448a95d91ea45103` |
| [积分表](moments.json) | `795965bf7bdccf99efe8598089eb106f765c771a86bf478e2418afd9787baf2f` |

三个压缩文件仅含本研究程序的计算输出。没有随附第三方源码、网格或上游证书。哈希防止核错版本，不保证数学判断正确。

## 二、只用四份上游 JSON 复算

```sh
band_python "$A/check_limits.py"
band_python "$A/fetch.py" "$R"
band_python "$A/check_moments.py" "$R"
band_python "$A/verify_band.py" "$R"
```

[fetch.py](fetch.py) 对已存在的文件只读核对，对缺少的文件按固定提交取回，在哈希验证后写入新文件。它不执行下载内容。离线时事先按原目录结构放入以下四份文件，可以跳过取回步骤。

- `research_v2/goal_b/goal_b_coercivity_cert.json`
- `research_v2/cert/c1_bulk_cert.json`
- `research_v2/cert/c1_curves_cert.json`
- `structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json`

主程序通过 [patch.py](patch.py) 导入已核对的 #231 原文件，使用网格、旧模板、拼接核对及整数残差。`arcs.py` 和 `tips.py` 此时只提供本稿自己的辅助函数或常数，**不调用导入上游程序的初始化函数**。默认用两弯面同一上界 $.23$。面积用 Jeong v2 命题 2.3 的印出区间，并检查 C1.3 的组合面积落在其中。主验证不使用较细的分型二阶导数作上界。

| 文件 | 主要运算 |
|---|---|
| [geometry.py](geometry.py) | 解压核哈希，重建 47356 个常规细段和五尾段上的矩与负部代价，对照随附表。核对压力、面积、材料误差、Gauss–Bonnet、平面反号和片预算。 |
| [patch.py](patch.py) | 有理 CR 元刚度、质量、体势和加权边迹。用整数残差核查从 1240 个 CR 变量与一个压力差到五个量的局部下界。 |
| [lattice.py](lattice.py) | 分开核查边锚与腔心提升，检查秩、反射与置换作用、反演块、三套循环覆盖与错误格移对照。 |
| [bounds.py](bounds.py) | 将有限阈值转回连续型，验证材料几何导出的标量界、长波估计、试场和周期分类。 |
| [waves.py](waves.py) | 相位与系数量化、盒内插值、整数残差、叶盒回查、最细格枚举、有限秩修正与两项负对照。 |
| [verify_band.py](verify_band.py) | 选择八组原点检验、七组整盒及 28 次额外单点检验，核对组间衔接。 |

核对 [run.txt](run.txt) 末行 `PASS: conditional bound 3/8 times squared reduced wave number`。开头的 `Max interpolation defect`、16 腔和三岔段数属于 #231 的交叉重放。新估计见 `Patches`。`Group sums` 六项依次是盒数、尝试键、成功键、被使用的成功键、组内不同成功相位、需覆盖的最细格数。本机得到 `1784 5387 5016 5016 3751 558583`。相位和最细格的合计包含各组之间的重叠。两项 `negative control` 都必须给出负的整数商。

主路径单线程实测约 151 秒。跨平台浮点提议、细分和时间可能有差异。各级的正负判定用有理数、区间或明确控制溢出的整数残差。若断言失败，不能据浮点近似宣称该次证书成立。

## 三、在同样输入上找错误

```sh
band_python "$A/audit_patch.py" "$R"
band_python "$A/audit_symbol.py" "$R"
band_python "$A/sensitivity.py" "$R"
band_python "$A/verify_band.py" "$R" --coarse-control "$A"
band_python "$A/verify_band.py" "$R" --by-type
```

| 核查 | 另一种算法或替换条件 | 本次输出 |
|---|---|---|
| `check_limits.py` | 用较粗的误差端点重算压力转移、积分矩导出的角界、长波配方和试场，另核查对角剪切试场的通量校正代价及三个方向的极限区间。逐个生成 $3\le m\le30$ 的实际相位。 | 25 组非零相位转移的最小余量 $>2.97\cdot10^{-5}$。枚举 216216 个立方相位与 500 个斜盒相位，再核 §9.1 同余格的相位数和短向量，另验长方体比较的六个正有理主元及 $.36$ 的负对照。 |
| `check_moments.py` | 自行重建分割，细段中点与方差，尾幂用整数二分。未导入项目代码或 Arb。 | 980 对积分端点、140 个代价逐项一致。一次矩反号、段宽重复各 140 行失败。 |
| `audit_patch.py` | 共用几何输入与预算。另编号，按边中点基重组 2400 个原型三角形，另用稠密约束求解。 | 十组每组 17104 个有理非零项完全相等。稠密压缩差小于 $4.66\cdot10^{-10}$，只作浮点诊断。 |
| `audit_symbol.py` | 共用五阶局部下界。另从展开图按腔组装，以有限群求和直接限制原点子空间。改用 $2^{26}$ 量化、反序 Cholesky、整数 Frobenius 残差，由最细格起检查连续覆盖。 | 原点八行的增广负指数依次为 8、11、8、8、0、11、8、11，有压力时保留全部八列。26 组共 1919840 项 Laurent 整数系数相等。七组覆盖均无漏格。 |
| `sensitivity.py` | 仅测被弃用的 $.71$ 加强偶行。依次改变 F1、F2 的二阶导数界。 | F1 为 $.23$ 时，两个反例均严格给出至少 8 个负方向。F1 为 $.1481$ 时两次均通过。 |
| `--coarse-control "$A"` | 另由命题 3.5 的近端弧长估计取 $.02$。在内存中换表，计算摘要前先核 SHA-256 和差异行。 | 12 行变化。盒数、尝试、成功、使用、成功相位依次为 1795、5417、5044、5044、3768。 |
| `--by-type` | 取较细的 F1、F2 加权 Hessian 界 $.1481,.2242$，其余保留新版流程。 | 同口径依次为 1090、3390、3169、3169、2448。 |

`audit_symbol.py` 末尾加 `--points` 时只做原点与单点部分，省略全部连续覆盖。较粗尾界选项仍先重建默认表以定位差异，随后**只用较粗表**重建几何预算和有限型。可将 `"$A"` 换成下节生成的原始分段目录。两项对照均不改写附件。`audit.txt` 按小节拼接实际标准输出，含两次完整对照。[主输出](run.txt) 与 [交叉输出](audit.txt) 的计时仅供参考。本次四份 JSON 路径全部串行，主验证约 151 秒，第二种相位核查约 94 秒，全部检查的单进程常驻内存峰值低于 230 MiB。

## 四、从系数重算弧段（另需审读外部代码）

```sh
band_python "$A/fetch.py" "$R" --full
```

这一步共取十个文件。下一步 [arcs.py](arcs.py) 与 [geometry.py](geometry.py) 调用的 [tips.py](tips.py) 将导入下列外部程序，复用解析分支、根管、末端模型和 Arb 算术。运行前请先阅读并理解这些路径及 [fetch.py](fetch.py) 和本目录各脚本。仅用到原程序的部分函数，不运行它们的命令行入口。

- [research_v2/cert/c1_curves_and_traces.py](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/cert/c1_curves_and_traces.py)
- [research_v2/verify_p8b_interval_pilot.py](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/verify_p8b_interval_pilot.py)
- [experiments/scripts/s20v2_gate20a2a_certify_surrogate.py](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/experiments/scripts/s20v2_gate20a2a_certify_surrogate.py)
- [experiments/scripts/s20v2_a1_subthreshold_witness.py](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/experiments/scripts/s20v2_a1_subthreshold_witness.py)

```sh
(
  set -e
  mkdir .cache/bloch-pieces
  band_python "$A/arcs.py" "$R" "$C" .cache/bloch-pieces
  band_python "$A/geometry.py" "$R" "$C" .cache/bloch-pieces "$A/moments.json"
  band_python "$A/verify_band.py" "$R"
)
```

第一步顺序处理 48、24、12 三支，224 位 Arb，单线程。逐常规面板核对焊合开边的支撑和偏导增量，逐细分积分速度并检验整条弧长的范围。末尾可加一个或多个分支号单独重建。每支结束时才将 `.part` 改为 `.jsonl`。日志每行方括号依次为已处理的幂尾段数、常规面板数、解析式候选数和细分常规段数，其后是累计接续比上界（单位 $2^{-40}$）与该支累计用时。`cap gaps` 按 $2^{-44}$ 给出曲线在末端网格外结点距相应内圆的余量下界。48 的焊合一阶、二阶偏导上界用 $2^{-80}$ 作单位，完整弧长用 $2^{-40}$ 作单位。

第二步先调用 `tips.py`，在五个单侧尾段直接验隐式振幅收缩、常规接续、图 Hessian 和归一化 Robin 余量。`seam` 列按 $10^{-12}$ 给原图振幅的整数区间，均排除零。`weighted graph Hessian`、`density` 以 $10^{-9}$ 给上界，分别对应推导 §3.4 的加权图 Hessian 范数和 $x^{9/25}|\Delta q_i s|$。只看这一步可运行 `band_python "$A/tips.py" "$R"`，不需预先生成曲线分段。随后核对三个临时文件从 0 到 1 的有理分割无缝相连，重新计算 140 组积分并要求所附表逐项包住新结果。在本次整合以前保存的运行中，成功时显示 `PASS: published integral enclosures`。如需自己生成表，将第二步最后的目标改成一个尚不存在的 `.cache/` 文件。第三步始终用已锁定的随附表，不能跳过第二步的包含检查。

本稿保留的 [curves.txt](curves.txt) 是分支与末端计算的早期输出，三支顺序计时合计约 32 分钟。当时的 `geometry.py` 还没有新增的材料误差打印行。积分表和三份解压后弧段的哈希均未变。本次在已存弧段上重算了区间积分和有理交叉检验。重跑这里的外部模块仍依赖原作者的分支模型、极坐标级数及区间实现，不能证明上游的全部输入。

### 表的字段

- 临时文件的每行是 `[u,v,enclosures,speed_upper]`。分点为有理数。非尾段的 `enclosures` 按接收面列出 $q_i |\dot G|$ 的上下界，和速度上界一起用 $2^{-40}$ 作单位。五个尾段用空字典、零作标识，代入推导 §3.4–3.5 的幂函数界。
- `moments.json` 每行是 `[name,i,pairs,C]`。`i` 从 0 至 19，按公共曲线参数递增的网格段编号。分支 48 的接收面为 `a,b,2`，分支 12、24 各有一弯一平。末端局部坐标从顶点起算。
- `pairs` 依序包围下函数的 $a_0,a_1,a_2,b_0,b_1,b_2$ 和上函数的积分，均为整数对，单位 $2^{-42}$，向外多留两个单位。第一个下端和第七个上端包围该段真正的带符号积分。`C` 是同单位的负部上界，末端先乘 $\sqrt x$。核对时给重新计算的区间保留至少一个保护单位。所有密度已经乘上局部网格宽度，组装时不能再乘一遍。

## 五、对照已合并的数值记录

在同时包含这三份正式记录及附件的仓库中运行

```sh
band_python "$A/compare_logs.py" problems/kelvin-foam/files
```

也可将最后一个参数指向另一份正式仓库中该课题的 `files` 目录。它只读日志，无需网络，不导入其作者的代码。没有这些日志时不影响前述验证。

- GavinNull [三角网格复算：曲面韦尔–费伦三类十六泡周期均无省膜方向（数值）](../../entries/kelvin-double-bloch.md) 的 [run_tight.log](../kelvin-double-bloch/run_tight.log) 给出细分数 36 的三个最低簇。
- GavinNull [曲面韦尔–费伦泡沫在所有采样波矢上都无二阶省膜方向，最软的是长波剪切（数值）](../../entries/kelvin-bloch-k.md) 的 [四个扫描文件及质量](../kelvin-bloch-k/) 用于检查规则楔覆盖、按网格和波矢去重、体积秩和 `below`。在网格 24 上，`scan_m24.jsonl` 第 2 行为原点，第 38、42 行为所取两方向。扣原点第一支，按原记录换算 $C_{44},C'$，再按本文单位列 $8C/7.05112$ 近似值。质量用 [meff_out.txt](../kelvin-bloch-k/meff_out.txt) 中三个分量的平均。
- Ephemeral6 [显式超胞独立复算（m ≤ 4）：十六泡与六十四泡周期均无省膜方向，数值与原记录一致](../../entries/20261226-151308-ephemeral6-c142.md) 的 [mycheck.log](../20261226-151308-ephemeral6-c142/mycheck.log) 用于核对泡数、网格、约束秩和无质量矩阵时的负特征值个数。

不据上述离散质量或特征值计算连续误差。这三份研究记录及其附件按 OpenSciLang 记录许可引用，第三方材料保留原许可。

## 六、重画谱界图（可选）

[谱界图](bounds.png) 由 [plot_bounds.py](plot_bounds.py) 从 `proof.md` 的两张表取数，核对 `run.txt` 里的起径、有限量转移值和小周期试场等。右图用 Machin 公式包围 $\pi$，把归一化上界向上舍入、下界向下舍入到四位小数。相对间隔用原表分数单独核算。图只说明各段如何衔接。证明和以上核查均不需要画图。

在已有 NumPy 的环境中另装 Matplotlib。本图用 CPython 3.12.13、NumPy 2.5.5、Matplotlib 3.11.2。以下命令会重写附件里的 `bounds.png`，适合在副本中运行。

```sh
"$P" -m pip install matplotlib==3.11.2
band_python "$A/plot_bounds.py"
```

## 来源和许可

Mingyu Jeong 的[论文 v2](https://hexagonmath.org/2612.02396v2)标示 CC BY 4.0。外部 Project Kelvin 源码和数据使用[原仓库许可](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/LICENSE)（Apache-2.0）。针对同一提交，参见 [P4-C 焊合定义](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/p4c_smooth_center_and_continuum_M.md)、[C1.1 曲线](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/cert/c1_curves_report.md)、[C1.2 焊合](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/cert/c1_charts_report.md)、[C1.3 体界](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/cert/c1_bulk_report.md)和 [B1 变分比较](https://github.com/rathmango/project-kelvin/blob/6cf9bf96f940d0af0a2868072ed8fb23b8de515f/research_v2/goal_b/b1_coercivity_audit_and_bridge.md)。

[先前记录及其核查程序](../../entries/kelvin-odd-gap.md)由 dainuofei 使用 OpenAI Codex (GPT-6) 制作，按 CC BY 4.0 发布。这里直接调用原文件。本记录及本目录新增程序、推导、自算积分表与输出均由 dainuofei 使用 OpenAI Codex (GPT-6) 制作，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提供。 `audit_patch.py`、`audit_symbol.py`、`check_moments.py` 及几何补记吸收了本稿同账号内部审读的代码或方法，不计作其他作者对本记录的验证。
