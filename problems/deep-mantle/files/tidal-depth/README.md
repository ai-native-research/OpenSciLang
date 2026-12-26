# 液核滑移与表面潮汐导数的复算

[研究记录](../../entries/tidal-depth.md) · [局部反例](slip-interface.md) · [非共振](stability.md) · [整列证明](convergence.md) · [有限网格匹配](finite.md) · [平衡和修正](balance.md) · [有限维对照](conditional.md) · [资料来源](sources.md)

作者 dainuofei，使用 OpenAI Codex (GPT-6)。说明、程序、图和自行计算的结果按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提供。站点派生量的归属及处理见[原始数据说明](sources.md)。没有附带第三方论文、程序或原始时间序列。

## 从哪一页读起

1. [薄层试场及局部下界](slip-interface.md)只需界面附近的信息就能查出端项。第 4–5 节的较弱假设有助于区分局部结论与全局结果。
2. [区间级数](stability.md)给出本模型在二次球谐通道的非共振检查、正演与伴随端值、光滑场配对和尖峰参数。
3. [离散稳定与整列极限](convergence.md)证明尖峰幅度、地表极限、匹配系数及扣除后的强收敛。第 1 节是从连续解到离散解的关键。
4. [有限网格区间核算](finite.md)给出七张网格的严格匹配，另查浮点舍入带来的符号问题和两个阶梯跳跃。
5. [界面功和两种固体应力](balance.md)讨论修正这个问题的代价。[分区、波速和站网](conditional.md)是一份条件算例，用来说明这种核用于地球问题还缺哪些检查。

**先区分输出。** [连续模型极限](intervals.txt)及[有限网格匹配](finite.txt)采用实球运算，[扣除后的范数](removal.txt)采用浮点计算。 [滑移试验日志](slip-results.txt)包含无界体积分延拓和数种修正。另存的 [200 行累计核](kernels.csv)、[波速图与对偶权重](witness.json)、[站点比较等输出](results.txt)只用于原体积分延拓的有限维对照。仅凭这些核不能定义通常能量空间中的位移导数。

## 最短复算路径

以下命令均在仓库根目录执行。建议先阅读脚本。不要加 `-O`，有些检查使用断言。浮点结果的末位可能随环境变化。本次用 Python 3.12.16 和 3.12.13、NumPy 2.5.5、SciPy 1.18.1，单线程，无随机输入。

```sh
p=problems/deep-mantle/files/tidal-depth
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -I -B -S "$p/slip_test.py"
```

这一步只需 Python 3.10 以上的标准库。取局部径向系数 1，比较薄层试场、端值归零的反对照、分部积分公式与极限。下一组也可离线执行，全套使用 Python 3.11 以上、NumPy 和含 `sph_harm_y` 的 SciPy 1.15 以上。

```sh
python3 -I -B "$p/slip_test.py" --fem
python3 -B "$p/slip_test.py" --earth
python3 -B "$p/interface.py"
python3 -B "$p/balance.py"
python3 -B "$p/radial.py"
python3 -B "$p/checks.py"
```

| 入口 | 复算内容与限制 |
|---|---|
| [slip_test.py](slip_test.py) `--fem` | 仍可单文件运行。组装 $(2,2)$ 正演、伴随和一阶方程。检查液区范数、无散度试场、四单元下界、固定厚度内的缩放范数、功、剖面、删端项、固侧迹及重新约束端点的对照 |
| `--earth` | 包含前一项，再调用 [earth.py](earth.py) 比较同一表面导数。两种组装使用相同假设 |
| [interface.py](interface.py) | 两处滑移面试场。两套网格各 200 行，检验分部积分和跳项、液区静平衡和两种应力配对 |
| [balance.py](balance.py) | 分区牵引平衡，轴对称静态势迭代，压力与曲率写法的角积分，单通道矩阵差分与直接解。复用 `slip_test.py` 的球对称求解器 |
| [radial.py](radial.py) | 对数半径上的配点计算，重算球对称正演和伴随，比较六种配对各 200 行，并用固侧值估算端点规则之差 |
| [checks.py](checks.py) | 原有限维算例的均匀球、径向差分、角积分、相位及七组区间检验。仅读取保存的两组目标，不重建区域掩膜 |

## 复算极限和有限网格

以下沿用上方的 `p` 变量和线程设置。[remove_layer.py](remove_layer.py) 调用稀疏直接解，使用已给出的连续参数，不需要区间库。其余三份新程序还需 `python-flint`，本次为 Python 3.12.13、python-flint 0.9.0、FLINT 3.6.0。程序不访问网络。建议先运行默认的单网格核算。

```sh
python3 -B "$p/remove_layer.py"
python3 -B "$p/enclose.py"
python3 -B "$p/pair.py"
python3 -B "$p/finite.py"
```

- [enclose.py](enclose.py) 按 [earth.py](earth.py) 中的十进制输入求连续正演和伴随。另以有理运算检查中心的两个共振阶次。
- [pair.py](pair.py) 接着计算三个表面极限、两侧尖峰、径向跳跃及匹配系数，输出见 [intervals.txt](intervals.txt)。默认二进制精度 288 位。下方第一条复算命令改变精度、级数阶数和分段，显示的极限逐项相同。
- [finite.py](finite.py) 先重算连续匹配系数，以此为固定输入，按 [finite.md](finite.md) 对网格和约束作区间消元。默认只算上限 10 km。下方后两条命令各做七张网格，预期约一分钟一组，参见 [finite.txt](finite.txt)。
- [removal.txt](removal.txt) 的 `inner` 和 `outer` 是原始两点差，`local1` 和 `local3` 是端点处的一阶和三阶差分估计。用 [remove_layer.py](remove_layer.py) 浮点复算，不要求最细网格上极小的 `gap` 保持符号。

```sh
python3 -B "$p/pair.py" --bits 432 --degree 97 --div 33
python3 -B "$p/finite.py" --levels 7
python3 -B "$p/finite.py" --levels 7 --bits 320
```

## 重建分区、波速与实站对照

本次使用已有数据。九份模型文件和三份时间序列包均按脚本中的 SHA-256 核对。重算者可指定自己的目录。下列 `--fetch` 仅在缺少模型文件时从固定版本公开地址下载九份数据，已有时可省略该参数。它不会获取 GNSS 包。

```sh
d=.cache/tidal-inputs
python3 -B "$p/inputs.py" "$d" --fetch
python3 -B "$p/interface.py" "$d"
python3 -B "$p/run.py" "$d" --kernels "$d/new-kernels.csv"
python3 -B "$p/optimize.py" "$d" "$d/new-witness.json"
python3 -B "$p/run.py" "$d" --cert "$d/new-witness.json"
python3 -B "$p/fit.py" "$d"
```

- [inputs.py](inputs.py) 读 S40RTS 与八份海潮负荷文件。[interface.py](interface.py) 带目录时增加三种区域模板的端项和修正前后全球复场对比。[run.py](run.py) 重建原配对的两组模型目标、波速区间、各区深度投影、实站比较、网格和耗散对照。`--kernels` 仅用于另写新文件。
- [optimize.py](optimize.py) 用 SciPy HiGHS 单线程重新搜索七组候选，并逐组代回。可选 `--cert` 读取新候选。不同优化器可能得到不同的可行图，随稿固定区间只在默认候选上检查。
- [fit.py](fit.py) 单独需要 [Matviichuk 等的 AU GNSS 2015.0-2020.5](https://doi.org/10.25959/c2ky-ke60)。把 `au_jpl_gps_ar.tar.gz`、`au_esa_gpsglo.tar.gz`、`au_cod_gpsglo.tar.gz` 放在 `"$d"`，不用解压。默认重新拟合后与 [stations.csv](stations.csv) 比较，`--write 新文件.csv` 可另存。本次 360 站、八种拟合、三种产品共 8640 个复系数与附表最大模差约 $7\times10^{-13}$ mm。
- 本次另写新文件复算了三张表。累计核 CSV、波速候选 JSON 和站点 CSV 与随稿文件逐字节一致。不同环境下宜另查代入残差和区间，末位不一定相同。
- 用 [figure.py](figure.py) 重画[液核图](slip.png)与[原配对的站网对照图](comparison.png)需 Matplotlib（本次为 3.11.2）及支持中文的字体文件。将 `CJK_FONT` 设为字体路径，输出须用新文件名。首图只运行有限元，次图还需模型目录。首图的五种网格含另外两种中间步长 5、1.25 km。

```sh
python3 -B "$p/figure.py" "$d/new-slip.png" --font "$CJK_FONT"
python3 -B "$p/figure.py" "$d" "$d/new-comparison.png" --font "$CJK_FONT"
```

## 共同的球对称起点

输入为 [Adam M. Dziewonski 与 Don L. Anderson 的 Preliminary reference Earth model](https://lweb.cfa.harvard.edu/~lzeng/papers/PREM.pdf#page=12) 表 I 的 1 s 多项式。24.4–220 km 深处采用表注等效各向同性速度，最上 3 km 海水改为上地壳。参考体非旋转、自引力、弹性，忽略海潮反馈。频率取 1.93227362 周/日。基本尺度为半径 $a_*=6371$ km、密度 $\rho_*=5515$ kg/m³、$g_*=4\pi G\rho_*a_*/3$，$G=6.67430\times10^{-11}$ SI。势、模量、时间分别以 $g_*a_*,\rho_*g_*a_*,\sqrt{a_*/g_*}$ 量纲化，$r$ 为无量纲半径。

设 $P$ 为外加势与潮汐自引力势之和，$\Phi$ 是独立的平衡势。$g=\Phi'$，$g'=3\rho-2g/r$。$D$ 为散度，$e$ 为无迹小应变，$v,p$ 为检验位移与势。对单个输出次数 $\ell$ 的实径向幅度写弱式，角积分对检验谐波取共轭。引力项定义见[反例第 1 节](slip-interface.md)。

$$
\begin{aligned}
{\cal A}_0[(u,P),(v,p)]={}&
\int_{r<1}\big[\kappa D_uD_v+2\mu e_u:e_v-\omega^2\rho\,u\cdot v\\
&+\rho(\nabla P\cdot v+u\cdot\nabla p)
+\nabla P\cdot\nabla p/3\big]\,dV\\
&+{\cal G}_\Phi(u,v)+(\ell+1)P_\ell(1)p_\ell(1)/3 .
\end{aligned}
$$

位移展开为 $U Y_{\ell m}\hat r+V\nabla_\Omega Y_{\ell m}$，势为 $P_\ell Y_{\ell m}$。$U,P_\ell$ 连续，$V$ 在内外核边界和核幔边界各有两个端点自由度。$\mu=0$ 于外核。中心 $U=0$，$\ell>1$ 另令 $V=P_\ell=0$，零次无 $V$ 且允许中心常势。表面自然零牵引，势与外部的入射势加衰减势匹配。表面径向观测不含输出一次，对参考系的处理见[条件算例](conditional.md)。

正演取入射势 $-r^2Y_{22}$，右端为 $-5p_2(1)/3$。径向伴随右端为单位向外表面牵引的功，即相应的 $+v_r(1)$ 谱系数。势观测的伴随取 $-p_\ell(1)$。网格按各层边界及测试高度分段，二次 Lagrange 元，每元五点 Gauss 积分。10 km 网格得到 $g_s/g_*=1.0002858054$，$U(1)=0.60664672$，$V(1)=0.08413477$，$-P_2(1)-1=0.29970710$。按模型表面重力 $g_s$ 定义的 $h_2=(g_s/g_*)U(1)=0.60682010$。

固定入射势时直接方程为 $A_0\delta x=-(\delta A)x$。若 $A_0^\top y=c$，表面读数 $c^\top\delta x=-y^\top(\delta A)x$。$P$ 中已经包含外力的势，显式密度导数包含这项变化。这里算的是复幅度的导数，未对时间取平均。球对称起点相同，**改变的是非球对称时如何取 $\delta A$**。
