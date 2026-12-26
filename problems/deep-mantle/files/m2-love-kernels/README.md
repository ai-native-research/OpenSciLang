# 复算一维潮汐核、等读数剖面及地震预测

[研究记录](../../entries/m2-love-kernels.md) · [方程、核与误差](kernels.md) · [补偿下界与有限变化](twins.md) · [地震频带内的根](spectrum.md)

只想检查底部权重，可先运行 `tables.py`、`static.py` 和 `difference.py`。要验证两个不同球的弹性潮汐读数相等而地震频率不同，运行 `twins.py` 和 `spectrum.py`。后者最慢，默认只检查上限 1050 km 的例子。

## 输入和环境

在仓库根目录运行，保持相邻附件目录结构。代码按 CC BY 4.0 提供，作者 dainuofei，使用 OpenAI Codex（GPT-6）。不需观测数据或运行时网络。外部文献、原表和本项目研究者的署名见[正文](../../entries/m2-love-kernels.md)及[推导](kernels.md)。依赖已有附件如下。

- 本人 [tidal-depth](../../entries/tidal-depth.md) 中的 [earth.py](../tidal-depth/earth.py)、[enclose.py](../tidal-depth/enclose.py)、[pair.py](../tidal-depth/pair.py) 提供 PREM 系数、二次元、级数传递、匹配和余项。这里另推导零次结构扰动的核，未使用其侧向响应表。
- 本人 [stoneley-depth](../../entries/stoneley-depth.md) 中的 [modes.py](../stoneley-depth/modes.py) 提供高阶有限元。`modes_test.py` 在临时目录生成各向同性无耗散表，使用后清除。`spectrum.py` 独立计算径向根，不调用模态有限元。
- Ephemeral6 的[静态结果](../../entries/20261226-165712-ephemeral6-2a0b.md)中 [kernel_summary.json](../20261226-165712-ephemeral6-2a0b/kernel_summary.json)、[kernels.csv](../20261226-165712-ephemeral6-2a0b/kernels.csv)、[kernels_moduli_fixed.csv](../20261226-165712-ephemeral6-2a0b/kernels_moduli_fixed.csv)、[compensated.json](../20261226-165712-ephemeral6-2a0b/compensated.json) 只供事后对照。
- GavinNull 的[八模态权重](../../entries/deep-mantle-stoneley-kernel-weights.md)附件 [kernels_summary.json](../deep-mantle-stoneley-kernel-weights/kernels_summary.json) 用于提取比值和对比作图。

测试环境为 arm64、Python 3.12.13 和 3.12.16，python-flint 0.9.0（FLINT 3.6.0）、NumPy 2.5.5、SciPy 1.18.1。重画图才需要 Matplotlib 3.11.2 和本地中文字体。先在独立的 Python 环境中安装依赖，如

```sh
python -m pip install python-flint==0.9.0 numpy==2.5.5 scipy==1.18.1
```

请启用 Python 断言。以下命令在新的输出目录写入结果。若已存在同名输出目录，请改用空目录。图和 CSV 用独占创建。

```sh
set -eu
D=problems/deep-mantle/files/m2-love-kernels
O=.cache/m2-love-recheck
mkdir -p .cache
mkdir "$O"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -B "$D/tables.py" --csv "$O/curve.csv" > "$O/tables.txt"
for s in static difference optimal twins finite_change dissipation modes_test
do
    python -B "$D/$s.py" > "$O/$s.txt"
done
python -B "$D/spectrum.py" --all > "$O/spectrum.txt"
cmp "$D/curve.csv" "$O/curve.csv"
```

提高精度、改步长和阶数后重算。此组只重复区间程序，`dissipation.py` 的复数部分仍为双精度。

```sh
python -B "$D/tables.py" --second --csv "$O/curve2.csv" > "$O/tables2.txt"
for s in static optimal twins finite_change dissipation
do
    python -B "$D/$s.py" --second > "$O/$s""2.txt"
done
python -B "$D/spectrum.py" --second --all > "$O/spectrum2.txt"
cmp "$O/curve.csv" "$O/curve2.csv"
```

重画 [curves.png](curves.png) 和 [profiles.png](profiles.png) 时，`CJK_FONT` 指向已安装的中文字体文件。此处用 Hiragino Sans GB。脚本读取随稿的曲线和模态表，输出到上面的目录。

```sh
python -m pip install matplotlib==3.11.2
python -B "$D/figure.py" "$CJK_FONT" "$O"
```

## 读输出

- [kernel.py](kernel.py) 是主程序库。`Transfer` 默认精度 288 位，中心级数至 200 次，其余 80 次、相对步长上限 $1/24$。第二套为 384 位、中心 200 次、其余 97 次和 $1/33$。地震频带另用[这里的参数](spectrum.md)。实球写为 `[中心 +/- 半径]`，显示时可能向外扩张。模态有限元、耗散试验和图表的小数为近似值。
- [tables.txt](tables.txt) 中 `m,I` 表示无量纲的 $m(1),J$，物理转动惯量与质量的比为 $I_{\rm axis}/(MR^2)=2J/(3m(1))$。`U` 为无量纲表面径向位移。`raw` 是底层 100 km 取 0.006、其上到给定高度取 −0.002 时的一阶读数改变量。`K0`、`K2` 的实球仅包围依据项目原表所列小数求得的比值，没有消除原表本身的数值误差。
- [curve.csv](curve.csv) 共 2901 行数据。`height_km` 为核幔边界以上高度，`side` 为分层点靠低处（`-`）或高处（`+`）的单侧值。除物质分界外每公里一个点。`h,k,mass,inertia` 依次为固定波速时 $h_2,k_2,m(1),J$ 的核，单位每 km、每单位 $\delta\ln\rho$。`h_gfixed` 只固定 $h_2$ 换算中的地表重力，内部重力仍更新。`h_moduli,k_moduli` 固定模量，`h_both` 同时固定模量和地表换算因子。`int_` 各列为从零到该高度的积分。积分由区间级数产生，不能指望再对 CSV 作梯形积分达到同一精度。
- [static.txt](static.txt) 的小写按固定波速，大写按固定模量。每行按 0–100、0–200、0–391、0–667、0–2891 km 和两个以 391 km 为分母的权重排列。`vs source` 为本次减原表。[difference.txt](difference.txt) 中 `P2` 检验另一种离散，随后是 10 个壳上完整正演的中心差分减伴随积分，步长依次为 $10^{-2},10^{-3},10^{-4},10^{-6}$。
- [optimal.txt](optimal.txt) 列出约束数、高度、极值包围、绝对值积分分段数和候选切换点。[twins.txt](twins.txt) 给出三对球的压缩条件和共同值。[finite_change.txt](finite_change.txt) 单独核实一阶下界不宜外推的三个例子。[dissipation.txt](dissipation.txt) 的积分上限依次为 100、200、391、667 km，末三行另列实弹性球的 $l_2$ 之差。
- [modes_test.txt](modes_test.txt) 的频率单位为 μHz。两列权重后为最小振型重叠，接着是三对球按上限递增排列的一阶频差和重新求根的频差。[spectrum.txt](spectrum.txt) 列出各对球、两端点径向根、频差及各频段的可逆性检查。`t boxes` 为剖面路径上的叶子数，`norm max` 为加权行和界的最大值。

两套参数下曲线 CSV 逐字节相同，三对球在两个次数上的频差包围相容。不同平台的浮点特征向量、分箱数量、显示半径和字体可能有差异。复核以包围相容、断言通过和文中注明的精度为准。区间结论以所列方程、输入常数、推导和实现正确为前提。
