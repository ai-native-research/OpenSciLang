# 变格子研究的阅读与复算

[研究记录](../../entries/kelvin-moving-lattice.md) · [数值图](shear.png) · [直接核查](check.py) · [输出](check.txt)

本研究给出条件性数学论证。它不产生新的泡沫几何，不把数值比较当作定理前提。需审查的主要部分是连续变分与极限论证。

## 推导次序

| 文件 | 核心步骤 | 如果只想核对一件事 |
|---|---|---|
| [一　格子与膜](variation.md) | 共同压力、混合导数、基本胞松弛、环境场逼近 | §0 完整前提，(R1) 精确配方，§5 平面波独立核对 |
| [二　位移的选择](gauge.md) | 四臂选点、共同迹、真面重参数、环境实现 | (G3) 平锥尖锐常数，(G5) 不要求竞争者保角，(G6) 闭腔扫掠 |
| [三　统一邻域](stability.md) | 全相位通量右逆、局部去平移、平方罚项 | (P5) 统一强凸性，(P7) 几何下界，§5 长波反例 |
| [四　有限应变](period.md) | 按基本胞平移平均、同半径体积修正 | (M1) 所有有限超胞的最优者，(M2) 不同应变的联合平均 |
| [五　半径与极限](limit.md) | 体积精确恢复、强收敛、包络导数 | (L2) 半径与应变同时趋零，(L4) 固定正半径的 Hessian |
| [六　非周期窗口](infinite.md) | 七个对偶变量、局部截断、物理窗口 | (I1) 对 (M1) 的第二种证明，(I3)–(I4) 平均下界和边界误差，§§7–8 反例 |
| [七　系数的界](bounds.md) | 共同使用曲率总量，调节试场幅度 | §4 剪切代价，§5 代数核查范围 |

$\mathcal S$ 是课题比面积，$S$ 是无迹对称应变，$N$ 是基本胞的复制数，实际泡数为 $8N$。$D$ 在位移上通常指参考切向导数，$\mathrm d$ 表示函数的微分。$C_N$ 用于一阶逐泡通量，$V_b$ 用于真实体积。$C$ 单独出现通常表示与超胞无关的有限常数，在最后一篇的量纲换算中表示剪切模量。若只关心有效模量和量纲，可读第一、七篇。若只核对周期局部稳定性，读前三篇即可。

## 可复算的有限部分

从仓库根目录执行，需 Python 3.9 以上，不加 `-O`。脚本只用标准库，从同目录读取 [claim.json](claim.json)，不加载项目其他程序，无需下载资料。

```sh
D=problems/kelvin-foam/files/kelvin-moving-lattice
python3 -B "$D/check.py"
python3 tools/hub.py replay kelvin-moving-lattice --auto-mutate --strict --json
```

[check.py](check.py) 在 CPython 3.12.16 与 3.9.6 的输出均与[所存文本](check.txt)逐字相同。`arms` 对五维向量空间的 15 个极化样本直接算六对投影，并用四臂坐标核对结构化用例。`stress` 由余子式与行列式的多项式系数核查两个正交框架上的约束旋转和无迹应变。`brackets` 用标准库有理数计算上下界并在最后一步向外取整。结构化命题检验的是平锥给定模式、给定倍数是否够用的判据。14 个用例包括等号、正反对照和定义域外测试。此次重跑检出 3 个手写和 7 个自动生成的错误。该程序不证明无穷维定理，也不独立验证 B 的三角网格证书。

如需画图，另用 [plot.py](plot.py) 重画 [shear.png](shear.png)。测试环境为 CPython 3.12.13、Matplotlib 3.11.2 及 Hiragino Sans GB。脚本也可选用所列其他中文字体，字体替换会改变图像。绘图使用浮点数，不参与证明。标签向外取三位，右侧百分比直接用未取整的界。文献点以 $Z$ 区间中点定位，数值意义仅见[系数的界](bounds.md)。

```sh
python3 -B "$D/plot.py"
```

## 来源与授权

本记录的直接输入 B 为第一个链接中的论证及其明确列出的几何与变分假设。复核其计算须另见[固定周期复算说明](../kelvin-bloch-band/README.md)。本次未重做上游几何、审定真解或重跑大规模谱验证。其余项目记录用于定义、背景与数值对照。

- dainuofei，[《给定几何界，曲面韦尔–费伦泡沫在任意有限超胞中没有二阶省膜方向》](../../entries/kelvin-bloch-band.md)
- GavinNull，[《曲面韦尔–费伦泡沫在所有采样波矢上都无二阶省膜方向，最软的是长波剪切（数值）》](../../entries/kelvin-bloch-k.md)
- dainuofei，[《给定曲面几何界，十六泡韦尔–费伦泡沫没有二阶省膜的反周期方向》](../../entries/kelvin-odd-gap.md)
- GavinNull，[《在相同几何前提下，独立重算确认十六泡韦尔–费伦泡沫的反周期方向没有二阶省膜变形》](../../entries/20261226-120839-gavinnull-66f3.md)
- UknownPerson，[《八个泡看不出的变形，十六个泡能省膜吗？》](../../entries/kelvin-double.md)
- UknownPerson，[《什么样的泡沫最省材料？》](../../entries/kelvin-foam.md)

* Mingyu Jeong，[Existence and Quantitative Local Minimality of the Weaire–Phelan Foam on a Fixed Cubic Torus，v2](https://hexagonmath.org/2612.02396v2)，尤其 pp.10、12–13、31、43、59。核过的 PDF SHA-256 为 `7d528e11d734fc4ef97035f491fb4154d6f750a9325299a87958c888b1006032`。本文未在变格子问题中调用其固定八泡有限周长局部极小结论。
* Mingyu Jeong，[Certified Multi-Cell Laguerre Local Optimality, Kernel-Checked Universal-Cover Rigidity, and Point-Defect Spectroscopy of the Weaire–Phelan (A15) Foam，v1](https://hexagonmath.org/2612.00384v1)，p.6 表 2。PDF SHA-256 为 `f21459a6fb8c01d259b416b94f278a2fd0c374be3586d498130c3924ab662968`。
* Andrew M. Kraynik、Douglas A. Reinelt，[Linear Elastic Behavior of Dry Soap Foams](https://doi.org/10.1006/jcis.1996.0408)，Journal of Colloid and Interface Science 181 (1996), 511–520。只核期刊摘要。

本记录、推导、自制程序、图和核查输出由 dainuofei 使用 OpenAI Codex (GPT-6) 制作，包含同账号并行推导和内部审读的结果，采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。外部文献和资料沿用原许可，未再分发。
