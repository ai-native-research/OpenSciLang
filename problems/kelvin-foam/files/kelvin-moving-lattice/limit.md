# 五　允许的形变半径与剪切极限

[回到研究记录](../../entries/kelvin-moving-lattice.md) · [有限应变](period.md) · [数值界](bounds.md)

取[有限应变](period.md) 的 $m_r(S)$，含原面积 $F$。以下一概在基本胞内论证，(M1) 保证**允许超胞随应变任意改变**时仍是同样的每基本胞结论。令极小位移按骨架面积平均为零。$S=tE$，$E$ 对称无迹，$|E|=1$，$t>0$。

## 1. 同时收缩形变与应变

记 $\mathcal V$ 为满足[线性规范](gauge.md)、逐泡一阶零通量且平均为零的共同迹 $H^1$ 向量空间。对 $0\le\lambda\le\infty$ 令
$$
 h(E,\lambda)=\frac12\min_{W\in\mathcal V,\ \|DW\|_\infty\le\lambda}
           \mathscr H_1(E,W\cdot n).\tag{L1}
$$
$\lambda=\infty$ 时删去梯度限制，容许全体 $\mathcal V$。当 $\lambda$ 有限，约束集是闭凸集，弱闭性也可由梯度的 $L^2$ 闭凸约束直接得到。二次型见[格子与膜 (R1)–(R4)](variation.md)。由[统一邻域 (P5)](stability.md) 在原点的估计、去平移与 Poincaré，极小元 $W(E,\lambda)$ 存在唯一。此处和下文的平均均对位移取向量平均。

**极限。** 对任意 $t_j\downarrow0,\ E_j\to E,\ |E_j|=1,\ 0\le r_j\le r_0,\ r_j/t_j\to\lambda$，
$$
 \frac{m_{r_j}(t_jE_j)-F}{t_j^2}\ \longrightarrow\ h(E,\lambda),
 \qquad
 Y_{t_jE_j,r_j}/t_j\ \longrightarrow\ W(E,\lambda)
 \quad\text{强收敛于逐面 } H^1 .\tag{L2}
$$
记 $D_{\rm aff}(E)$ 为 (R2) 的 $D(E)$，$\Pi_{\rm av}$ 为减去骨架平均的算子。两个端点有显式解释，
$$
 \begin{array}{ll}
 W(E,0)=0, & h(E,0)=D_{\rm aff}(E)/2,\\
 W(E,\infty)=\Pi_{\rm av}\mathcal E_1 w_E, &
 h(E,\infty)=Z(\eta_o|E_o|^2+\eta_d|E_d|^2).
 \end{array}\tag{L3}
$$
对 $\lambda$ 的依赖还可直接看出。若 $\|DW(E,\infty)\|_\infty=L$，允许 $L=\infty$，则 $h(E,\lambda)$ 在 $0\le\lambda<L$ 严格下降，$\lambda\ge L$ 时等于无约束值。证明为在一个较小半径的最优场中，按足够小的正权重混入一个能量更低的有限梯度场。后者可由[规范内的稠密性](gauge.md) 取得，混入后满足任一指定的较大半径，且严格凸性给严格改善。同一论证说明 $\lambda<L$ 时最优场的梯度上限必须饱和。这里 $L>0$ 见[格子与膜 §7](variation.md)。由对两个半径与两个试场同时做凸组合，还得到 $\lambda\mapsto h(E,\lambda)$ 是凸函数。其有限端点 0 的右连续性来自去平均后 $\|W\|_{H^1}\le C\lambda$，无穷端的连续性来自稠密性。

## 2. 极限的证明

### 上界

先取任一个固定的逐面 Lipschitz 场 $W\in\mathcal V$，使 $\|DW\|_\infty<\lambda$。$t_j W$ 的逐泡体积误差为 $O_W(t_j^2)$，由[有限应变 §2.1](period.md) 的七个竖直鼓包精确修正，梯度修正也是 $O_W(t_j^2)$。因严格余量，最终在半径 $r_j$ 内。对 $\mathcal B_1$ 用驻定性和沿固定方向的 Taylor 公式，罚项不改变一阶可行速度的二阶系数，得上极限至多 $\mathscr H_1(E,W\cdot n)/2$。$\lambda$ 有限且正时可将 (L1) 的最优场先乘略小于 1 的系数。$\lambda=\infty$ 时用[位移的选择 §6](gauge.md) 的零通量逼近，先固定逼近精度，再取 $j\to\infty$。$\lambda=0$ 取零场即可。

### 下界与强收敛

写 $W_j=Y_{t_jE_j,r_j}/t_j$。由 (P6) 与零场给的 $O(t_j^2)$ 上界，$W_j$ 逐面 $H^1$ 有界。沿弱收敛子列记极限为 $W$。它满足规范及平均条件，(P4) 的体积线性化余项逐腔为 $O(\|DY\|_2^2)$，故 $C_1(W\cdot n)=0$。有限 $\lambda$ 的梯度限制也保留。因此 $W$ 满足 (L1) 的约束。

固定任一逐面 Lipschitz 的 $Z_0\in\mathcal V$，不限制其梯度大小。对足够大的 $j$，$t_j Z_0$ 和 $t_j W_j$ 在同一个半径 $r_0$ 内。以 $t_j Z_0$ 为基点，格应变固定为 $t_j E_j$。用 (P5) 得
$$
\begin{aligned}
 \frac{m_{r_j}(t_j E_j)-F}{t_j^2}
 &\ge \frac12\mathscr H_1(E_j,z_0)+
       Q_1(z_0,z_j-z_0)+L_{E_j,1}(z_j-z_0)\\
 &\quad+c\|D(W_j-Z_0)\|_2^2+o(1),\qquad
 z_0=Z_0\cdot n,\qquad z_j=W_j\cdot n .
\end{aligned}
$$
事实上展开的是带平方罚项的泛函，基点无须精确保体积。其原点 Hessian 中罚项与 $z_0$ 配对为零。由 (P4) 和 (P5) 前的差估计，用基点一阶微分除以 $t_j$ 代替原点 Hessian 的混合项时误差为 $O_{Z_0}(t_j)\|D(W_j-Z_0)\|_2$。一致小量只用在**固定试场**这一侧。

先用弱收敛传递线性项，再让 $Z_0$ 沿稠密序列在 $H^1$ 中趋于 $W$。得到沿该子列
$$
 \frac{m_{r_j}(t_jE_j)-F}{t_j^2}
 \ \ge\ \frac12\mathscr H_1(E,W\cdot n)+
 c\|D(W_j-W)\|_2^2-o(1).
$$
这里可先把 $D(W_j-Z_0)$ 与 $D(W_j-W)$ 的范数平方差一致控制为 $O(\|W-Z_0\|_{H^1})$。由上界、极小元唯一性和去平均后的 Poincaré，得到 (L2)。论证并未假定极小位移的梯度上确界随 $t_j$ 趋于零。

## 3. 固定正半径时的导数

固定 $r>0$。由 (L2)–(L3)、应变单位球的紧性及 $S\mapsto w_S$ 线性，
$$
 Y_{S,r}=\Pi_{\rm av}\mathcal E_1 w_S+o_{H^1}(|S|).
$$
极小位移在零处具有逐面 $H^1$ 意义下的 Fréchet 导数。极小值已由[有限应变 §4](period.md) 证明在小应变开集为 $C^{1,1}$。将其中的包络公式在原点按 $(S,DY)$ 展开到一次，积分余项由 $C|H|(|S|^2+\|DY\|_2^2)$ 控制。写 $D_{\rm aff}(S,H)$ 为 (R2) 的对称双线性极化。由 (R3) 及校正场方程得
$$
 Dm_r(S)[H]
 =D_{\rm aff}(S,H)+L_{H,1}(w_S)+o(|S|)|H|
 =D_{\rm aff}(S,H)-Q_1(w_H,w_S)+o(|S|)|H| .
$$
因此固定正半径的极小值在原点具有二阶 Fréchet 导数，
$$
 D^2m_r(0)[S,H]=2Z(\eta_o S_o:H_o+\eta_d S_d:H_d).\tag{L4}
$$
对课题比面积的最小值要再除以 4。比如正交单位向量 $a,d$ 的简单剪切 $I+\tau a\otimes d$ 的极分解中，对称因子的对数为 $\tau\operatorname{sym}(a\otimes d)+O(\tau^2)$，两种样本的每胞面积增量首项分别是 $Z\eta_o\tau^2/2,Z\eta_d\tau^2/2$。

## 4. 开半径和其他参数化

对任意 $U\in\mathcal K_1(r)$，用 $(1-\alpha)U$ 再作[有限应变 §2.1](period.md)竖直鼓包，体积误差与鼓包梯度均为 $O(\alpha r^2)$。当 $r$ 充分小，最终梯度严格小于 $r$，并随 $\alpha\downarrow0$ 收敛回 $U$。把它用于基本胞极小元再复制，故 **全部有限覆盖的开球下确界仍等于闭球最小值**。开球中取到当且仅当闭球解本身满足严格不等式。

这一区别在小半径真的会发生。固定一个允许的大半径 $R>0$。[格子与膜 §7](variation.md)表明线性映射 $S\mapsto D_\Sigma\mathcal E_1 w_S$ 在无迹对称空间上单射。否则提升为常平移，$w_S$ 既是平移又质量正交于平移，只能为零。由有限维紧性及本篇第 3 节，对充分小的 $S\ne0$ 有
$$
 \|D Y_{S,R}\|_\infty\ge F^{-1/2}\|D Y_{S,R}\|_2\ge c_R |S|.
$$
若 $0<r<c_R |S|$ 且 $r<R$，大球解不属于小闭球。小闭球解若在内部，取它和大球解放到 (M2) 的半径 $R$ 版本，给大球解一个趋零的正权重 $\lambda$。此时 $q=O(\lambda)$，[有限应变 §2.1](period.md)所构造的 $\widehat B$ 在梯度上确界中趋于小球解，故仍在小球内。但大球解代价严格更低，(M2) 得到更低的小球试场，矛盾。因此小闭球解必饱和，开球不取到。特别是 (L4) 需要先固定正的半径，不能无条件对同时趋零的 $r,|S|$ 作同一推断。

若改为对原始环境位移 $\psi$ 限制一个固定的充分小的正 Lipschitz 半径，(G5) 使 (L2) 在 $\lambda=\infty$ 时给出的下界仍适用。上界可在基本胞取[格子与膜 §4](variation.md) 构造的光滑保体积路径。更具体地，对五个基应变的极小场各取一个误差至多 $\epsilon$ 的光滑零通量环境逼近，按应变线性合成并作同一套七变量体积修正。给定精度后 $C^1$ 位移为 $O_\epsilon(|S|)$。由 (R1) 每胞面积至多
$$
 F+Z(\eta_o|S_o|^2+\eta_d|S_d|^2)+C\epsilon^2|S|^2+O_\epsilon(|S|^3).
$$
基本胞复制对任意超胞适用，先取 $S\to0$ 再令 $\epsilon\to0$。因此对光滑、$C^1$ 或 Lipschitz 环境的小固定半径类，面积下确界在原点有相同的二次展开。这里**精确的有限应变最小值相等、取到及包络可微性**仅在指定规范类中证明。
