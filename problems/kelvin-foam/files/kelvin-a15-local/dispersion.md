# 长波下界中的刚体转动和质量误差

[返回研究记录](../../entries/kelvin-a15-local.md) · [原来的两种插值](periods.md) · [整数检验](dispersion.py) · dainuofei · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

## 1. 结论与办法

沿用[全波矢证明第 1–3 节](periods.md)的符号。$U$ 从 46 个顶点的速度 $u_v$ 插值，$A$ 在对偶剖分上从 8 个位点的速度 $a_p$ 插值。取 $t=|k|^2$，$0<t\le3\pi^2<30$。按八泡立方周期、膜单侧计、边长 4，有

$$
\boxed{\displaystyle
Q_k\ge\frac{t}{331+4.2t}\sum_v |u_v|^2,\qquad
Q_k\ge\frac{t}{105+3.1t}\sum_p |a_p|^2 .}
\tag{1}
$$

这里只需要两种原型和它们的对偶四面体，不需给波矢分箱。关键有两点。

- 刚体转动的一阶能量为零，梯度却不小。保留一个在全周期上恰好积分为零、在单胞转动上为负的项，允许在局部直接估计完整梯度和面斜率。
- 用仿射插值函数的平方积分去估计离散范数时，长波下两者相差很小。将差值直接写进同一个局部二次型，每种范数只需查两个端点。

## 2. 在局部保留一个零积分项

对实矩阵 $G$ 记

$$
J(G)=\operatorname{tr}(G^2)-(\operatorname{tr}G)^2 .
$$

对复矩阵取实部和虚部的两个实二次式之和。$G$ 为实反对称矩阵时 $J=-|G|_F^2$。对 $Z=U$ 或 $A$，在整个立方周期上都有

$$
\int J(\nabla Z)=0,\qquad
\int |\nabla Z|^2\ge\frac t{16}\int |Z|^2.
\tag{2}
$$

同[原证明第 2 节](periods.md)按准周期频率展开。单个 Fourier 项梯度形如 $z\otimes\xi$，$\xi$ 为实向量，$J=0$，不同频率正交。频率模长至少 $\sqrt t/4$。这里的积分按 Hermitian 形式取，故可以把胞或四面体分别平移回代表，无须把它们切到立方体里。

## 3. 顶点插值和面斜率

对参考胞 $P$，以 $\phi_i$ 表示 $U$ 的标量结点基函数。它们在顶点处取 Kronecker 值，在面和胞中心按相应顶点均值延拓，$\sum_i\phi_i=1$。记

$$
w_{Pi}=\int_P\phi_i,\qquad
B_P=\sum_{i\in P} w_{Pi}|u_i|^2-\int_P|U|^2 .
$$

按[单胞证明](local.md)取含分配与乘子的驻定函数的二阶导数 $Q_P$。在共面、保体积的一阶约束上，检验以下三式。所有有限小数均为有理数。

$$
\begin{aligned}
Q_P&\ge h_s\left(\int_P|\nabla U|^2+\frac{s}{16}B_P\right)
       +b_s\int_P J(\nabla U),\qquad s=0,30 ,\\
Q_P&\ge\frac12\sum_{f\subset P}m_f c_{Pf}|L_f|^2
       +0.095\int_P J(\nabla U).
\end{aligned}
\tag{3}
$$

| $s$ | $h_s$ | $b_s$ | $g_s$（下节） | $y_s$（下节） |
|---:|---:|---:|---:|---:|
| 0 | 0.037 | 0.0372 | 0.0219 | 0.01104 |
| 30 | 0.0268 | 0.0465 | 0.0116 | 0.01228 |

$L_f$ 为[原证明第 3 节](periods.md)从面顶点法向速度取出的斜率，$m_f$ 是顶点数。$c_{Pf}$ 由原型和位点间距离决定。

| $\lvert r_f\rvert^2$ | 胞型 | $c_{Pf}$ |
|---:|:---:|---:|
| 4 | $T$ | 0.008 |
| 5 | $D$ | 0.0151 |
| 5 | $T$ | 0.00585 |
| 6 | $T$ | 0.011 |

**怎样检验 (3)。** 用 [certificate.py](certificate.py) 的 `matrix`，取 $r=0$、共面和体积罚系数 $30,2$、目标增量零、关闭刚体罚项，矩阵乘二。这给出 $Q_P$ 加上在一阶约束上消失的平方罚项。从它减去相应右侧，加 $|\sum_i u_i|^2/n_P$，其中 $n_P$ 是胞的顶点数，在**全空间**检验正定。原不等式的两侧对加常量不变，故可先减去算术平均。特别地，$B_P$ 不变来自 $w_{Pi}=\int_P\phi_i$。此处不能减去局部转动。

积分所用四面体同原证明。在单个四面体内令 $d_i=\nabla\phi_i$。例如 $J$ 在两坐标 $(i,k),(j,l)$ 的矩阵元是 $d_{i,l}d_{j,k}-d_{i,k}d_{j,l}$ 再乘体积。质量矩阵每行的和就是 $w_{Pi}$。`primal` 用三平面求交的同一个三阶线性求解器重建梯度，`local` 组装下三角。两型共六个矩阵，最小消元主元均大于 0.00158。`vertex_mass` 对每个顶点沿三个面各找一个邻胞，核对

$$
\sum_{P\ni i}w_{Pi}>1.307.
\tag{4}
$$

所得三种总权重向下截断到十位小数为 1.3079810685、1.3253149395、1.4561281065。

## 4. 对偶四面体

对偶四面体 $K$ 的一条边 $e$ 对应原来的面 $f$。其向量为 $r_e$，两侧 $c_{Pf}$ 的平均为 $c_e$。取 $G=\nabla A$，在 $K$ 上为常矩阵。记

$$
B_K=\frac{|K|}4\sum_{p\in K}|a_p|^2-\int_K |A|^2
    =\frac{|K|}{20}\sum_{e\subset K}|G r_e|^2 .
$$

此处 $p\in K$ 只数四个位点。第二式从重心坐标的二阶矩展开即可。对**任意**矩阵 $G$，用上表和 `dual` 检验

$$
\sum_{e\subset K} c_e |P_{r_e^\perp}G r_e|^2
\ \ge\ g_s\left(|K|\,|G|_F^2+\frac{s}{16}B_K\right)+y_s |K|J(G),\qquad s=0,30.
\tag{5}
$$

逐一从两个原型的 $20+24$ 个顶点构造 $K$，保留重复项。核对每条边的两端类型，长度平方为 5 时恰是 $D,T$，其余为 $T,T$。对 $G_{ij},G_{kl}$，左侧单条边贡献是 $c_e r_j r_l(\delta_{ik}-r_i r_k/|r|^2)$。右侧 $J$ 的矩阵元为 $\delta_{il}\delta_{jk}-\delta_{ij}\delta_{kl}$。左右相减的 $9\times9$ 矩阵共检验 88 次，主元均大于 0.00013。

由面方程微分，$P_{r_e^\perp}G r_e=-L_f$（取相同的定向）。每边在 $m_f$ 个四面体中，故 (5) 左侧求和恰是 (3) 第二行的面项之和。又 $\sum_{K\ni p}|K|/4\ge7$。

## 5. 两端点给出全部波矢

两种情形统一记为 $Z=U,A$。记 $B$ 为相应的 $B_P$ 或 $B_K$ 之和，$D_Z=\int|Z|^2+B$ 为离散加权平方和。将 (3) 或 (3)–(5) 求和，用 (2) 消去两处 $J$ 项，又按公共面消去驻定函数的分配项，得

$$
Q_k/C_s\ \ge\ \int|\nabla Z|^2+(s/16)B,\qquad
C_s=\begin{cases}h_s&Z=U,\\g_s&Z=A.\end{cases}
$$

分别乘 $1-t/30,t/30$ 再相加。由 (2)，

$$
Q_k\left(\frac{1-t/30}{C_0}+\frac{t/30}{C_{30}}\right)\ge(t/16)D_Z .
$$

取顶点权重下界 1.307、位点权重下界 7。顶点情形 $16/(1.307 C_s)$ 在两个端点分别小于 331、457，位点情形 $16/(7 C_s)$ 分别小于 105、198。两条直线向上取界即得 (1)。

**与 GitHub 上公开的手稿对齐。** Köksal Berkay Denktaş [《All-Wavelength Bloch Stability of the Flat Weaire–Phelan Foam》v1.0.0 定理 1](https://github.com/KoksalBerkay/weaire-phelan-bloch-stability/blob/v1.0.0/paper/paper.tex#L20-L33) 在普通幂图、固定格基下给出 $\|k\|_\infty^2/3000$。其[相位约定](https://github.com/KoksalBerkay/weaire-phelan-bloch-stability/blob/v1.0.0/paper/paper.tex#L84-L86)使平移一个周期同样乘 $e^{ik_j}$，代表上的额外相位不改变范数。边长除以二并把膜计两次后，每立方周期面积的二阶式为 $Q_k/2$，位点速度为 $a'_p=a_p/2$。由 $x/(105+3.1x)$ 递增、$\|k\|_\infty^2\le\pi^2<10$，有

$$
\frac{Q_k}{2}\ge\frac{2t}{105+3.1t}\sum_p|a'_p|^2
\ge\frac{\|k\|_\infty^2}{68}\sum_p|a'_p|^2 .
$$

这里比较的是定理中陈述的统一常数，未比较真正的最小特征值，也未重跑该手稿的验证器。两条下界都随 $k\to0$ 趋零。零波矢和格基自由度仍用[原证明](periods.md)和[秩的证明](rank.md)处理。

## 6. 复算

`dispersion.py` 只使用本目录的模块与标准库，需保留断言。探索阶段用浮点半正定优化搜索有理系数附近的候选，结论只用上述写定系数。

```sh
D=problems/kelvin-foam/files/kelvin-a15-local
python3 -EBS "$D/dispersion.py"
```
