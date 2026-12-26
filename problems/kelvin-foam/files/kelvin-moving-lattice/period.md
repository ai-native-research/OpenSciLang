# 四　小的有限应变下，超胞能否比基本胞省膜？

[回到研究记录](../../entries/kelvin-moving-lattice.md) · [统一邻域](stability.md) · [下一篇推导，半径与极限](limit.md)

## 1. 比较类和结果

采用[位移的选择](gauge.md) 的线性规范及 (G6)–(G7) 的真实体积和面积。$r$ 限制的是**重新选好对应点后**位移的参考面切向梯度。把 $\|DY\|_\infty$ 定为各整面切向导数的 Frobenius 范数的本性上确界之最大值。记
$$
 \begin{aligned}
 \mathcal X_N&=\{Y\in\mathcal Y_N:\ Y=\mathcal E_N(Y\cdot n),\
                       Y|_f\in W^{1,\infty}(f;\mathbb R^3)\},\\
 \mathcal K_N(r)&=\{Y\in\mathcal X_N:\ \|DY\|_\infty\le r,\quad
              V_b(Y)=1\ \text{对全部 }8N\text{ 个腔}\}.
 \end{aligned}
$$
由 (G5) 每个固定的正半径都容纳一个真正的小梯度环境邻域，且所有足够小半径内的场都有实际的双 Lipschitz 环境实现。环境梯度允许上限与这里的 $r$ 数值未必相同。规范参数固定，$S=S^T$、$\operatorname{tr}S=0$，整体旋转已去掉。

**结论。** 存在 $r_0,s_0,c>0$，仅依赖基本胞输入及固定规范。对 $0<r\le r_0,\ |S|\le s_0$，有一个 $Y_{S,r}\in\mathcal K_1(r)$ 使任意有限指数子格、同一个 $r$ 和每个 $Y\in\mathcal K_N(r)$ 均满足
$$
 \boxed{ A_N^S(Y)\ \ge\ N A_1^S(Y_{S,r})+
 c\,\|D(Y-Y_{S,r}^{\rm per})\|_2^2 . } \tag{M1}
$$
上标表示向整个超胞复制。最小元模平移唯一，最小值按基本胞平均后完全相同。允许 $r$ 远小于 $|S|$，此时最小元可能贴到允许范围的边界。$r=0$ 只剩下平移，可直接处理。

## 2. 先平均，再修复体积

取有限个 $Y^k\in\mathcal K_N(r)$，权重 $\lambda_k\ge0$，和为 1，允许它们配不同的应变 $S_k$，均在上述范围。先按权重选一对，再从 $N$ 个基本胞平移中等权选一个平移，所得随机对记为 $(T,X)$。这只代表有限求和。记
$$
 S=\mathbb E T,\quad B=\mathbb E X,\quad
 p=\mathbb E|T-S|^2,\qquad q=N^{-1}\mathbb E\|D(X-B)\|_2^2 .
$$
$B$ 满足线性规范，具有基本胞周期，$\|DB\|_\infty\le r$，且 $0\le q\le C_0r^2$，可取 $C_0=4F$。$p$ 在此仅代表应变方差。

用[统一邻域](stability.md) 的平方罚泛函 $\mathcal B_N$。在 $(S,B)$ 展开，沿每条线段积分 (P5)，一阶项在平均中消失。各样本可行，故
$$
 \sum_k\lambda_k A_N^{S_k}(Y^k)/N
 \ge \mathcal B_1(S,B)+c_0(p+q).
$$
对每条体积行也在 $B$ 处展开，(P4) 给 $|V_b(B)-1|\le C\mathbb E d_b(X-B)^2$。每种基本胞腔的 $N$ 个复制在右边有相同值，故各自均至多 $C N^{-1}\mathbb E\sum_b d_b(X-B)^2=2Cq$。于是平均位移只需修复二阶大小的体积误差。

### 2.1 不越过原半径的恢复

在基本腔图取生成树。每条树边选一张面，在参考投影域内部选非负 $\zeta_j\in C_c^\infty$，$\int\zeta_j=1$。以该面的固定单位投影竖直方向 $\nu_{0,j}$ 置
$$
 H_j(X_f(y))=\zeta_j(y)\nu_{0,j},
$$
其他面为零，方向与定向不合时相应改列符号。它在 $\mathcal X_1$ 内，因边迹全零，投影位移全零，法向分量由 (G1) 恢复出的垂直分量正好是它自己。

对任意小梯度 $U$，在对应面写 $b_U=\pi U$。加 $\sum_j c_jH_j$ 不改边、投影域及投影映射 $y\mapsto y+b_U(y)$，所以所改体积 **精确** 为
$$
 V_1\left(U+\sum c_j H_j\right)-V_1(U)
   =\sum_j c_j\,\beta_j(U)\,\mathbf i_j,\qquad
 \beta_j(U)=\int\zeta_j(y)\det(I+D b_U(y))\,dy=1+O(r).
$$
$\mathbf i_j$ 为有向腔关联列。可由竖直扫掠直接验证，含鼓包导数的叉积与 $\nu_{0,j}$ 点积为零。因七个列在 $\mathbf1^\perp$ 上可逆而体积误差之和恒零，存在校正 $h=\sum c_j H_j$ 使终态体积逐泡为 1，且 $\|Dh\|_\infty\le C\max_b|V_{1,b}(U)-1|$。所有常数与 $r,N,S$ 无关。

现在令 $U=(1-\alpha)B$，$0\le\alpha\le1/2$。按齐次次数，
$$
 V_{1,b}(U)-1=(1-\alpha)(V_{1,b}(B)-1)
 +[(1-\alpha)^2-(1-\alpha)]B_b(B,B)
 +[(1-\alpha)^3-(1-\alpha)]T_b(B,B,B).
$$
所以可取固定 $K_1\ge1$ 使 $\|Dh\|_\infty\le K_1(q+\alpha r^2)$。令
$$
 D_0=4K_1,\qquad \alpha=D_0q/r,\qquad
 r_0\le \min\{(2 D_0 C_0)^{-1},D_0^{-1}\}.
$$
则 $\alpha\le1/2$ 且
$$
 \|Dh\|_\infty\le2K_1q=\alpha r/2,\qquad
 \widehat B=(1-\alpha)B+h\in\mathcal K_1(r),\qquad
 \|D\widehat B\|_\infty\le r-\alpha r/2 .
$$
当 $q=0$ 时取 $\alpha=0,h=0$。对 $q>0$ 还留有严格余量。注意缩放误差是 $O(q+\alpha r^2)$ 而非 $O(q+\alpha r)$，前者来自平均体积已精确到 $O(q)$。对位移本身不要求按原点有界，缩放的常平移不产生能量代价。

### 2.2 保留严格差额

在线段 $B$ 到 $\widehat B$ 上梯度仍在原闭球内，$\|D(\widehat B-B)\|_\infty\le Cq$。基本胞原点一阶项消失，(P5) 的极化给
$$
 A_1^S(\widehat B)=\mathcal B_1(S,\widehat B)
 \le\mathcal B_1(S,B)+ C_3(r+|S|)q.
$$
这里若只看面积，一般还有 $O(q)$ 的压力功。它必须和体积变化一起处理。取更小但固定的 $r_0,s_0$，使得 $C_3(r_0+s_0)\le c_0/2$。于是
$$
 \boxed{\quad
 A_1^S(\widehat B)+c_*(p+q)
   \ \le\ \sum_k\lambda_k A_N^{S_k}(Y^k)/N,\qquad
 \widehat B\in\mathcal K_1(r),\quad c_*=c_0/2>0.
 \quad} \tag{M2}
$$
$\widehat B$ 依赖平均的场。证明中没有要求每个偏差 $X-B$ 逐泡一阶保体积，也没有把半径扩大成 $Cr$。

## 3. 存在性、唯一性和精确的最小值

取共同应变 $S$，于是 $p=0$。记 $m=\inf_{\mathcal K_1(r)} A_1^S$。取 $N=1$、两个等权场 $Y_1,Y_2$，此时 $q=\tfrac14\|D(Y_1-Y_2)\|_2^2$。(M2) 给
$$
 \tfrac{c_*}{4}\|D(Y_1-Y_2)\|_2^2
 \le \tfrac12\big(A_1^S(Y_1)+A_1^S(Y_2)\big)-m . \tag{M3}
$$
取极小序列，逐项减去骨架面积平均的常向量。规范保平移，面积与体积不变。由 (M3) 梯度是 $L^2$ 柯西列。连通骨架有共同迹 Poincaré 界，证明同[统一邻域 §3.1](stability.md)，故是逐面 $H^1$ 柯西列。极限保共同迹，且 $Y\mapsto\mathcal E_1(Y\cdot n)$ 在 $H^1$ 上有界，因而保规范。取导数几乎处处收敛的子列知 $\|DY\|_\infty\le r$，每面 $H^1$ 加梯度有界给 $W^{1,\infty}$ 代表。面积、体积都连续通过极限。具体地，$D Y_j\to D Y$ 强 $L^2$ 且一致有界，故一次与二次面积向量都强 $L^2$ 收敛，位移乘积的积分也收敛。这证明存在性。(M3) 对两个极小元又给梯度差为零，连通和公共迹给它们相差全局常平移。

对一般 $N$，只放一个场进 (M2)，得 $A_N^S(Y)/N\ge m$，基本胞极小元复制后取到，且在原半径内。为得到定量的 (M1)，把 $Y$ 和 $Y_{S,r}^{\rm per}$ 各以一半权重放入。写 $\bar Y$ 为仅对 $Y$ 取基本胞平移平均，方差恒等式给
$$
 q=\frac1{2N}\|D(Y-\bar Y)\|_2^2+
    \frac1{4N}\|D(\bar Y-Y_{S,r}^{\rm per})\|_2^2
 \ge\frac1{4N}\|D(Y-Y_{S,r}^{\rm per})\|_2^2 .
$$
在 (M2) 左边用 $A_1^S(\widehat B)\ge m$ 即得 (M1)，可取 $c=c_*/2$。只要 $Y$ 的梯度不等于极小元复制的梯度，即有严格差。这个证明同时排除了原闭球边界上另有非基本周期极小元的可能性。

## 4. 应变响应

记 $m_r(S)=A_1^S(Y_{S,r})$，包含 $F$。在 (M2) 中选两个基本胞最小元和应变 $S_1,S_2$，以权重 $\lambda,1-\lambda$ 平均。左边用 $m_r(\lambda S_1+(1-\lambda)S_2)$ 替换面积，仍可保留 $c_*\lambda(1-\lambda)|S_1-S_2|^2$。因此 $m_r$ 关于**对数应变**强凸。这里没有对任意格基矩阵主张凸性。

将极小位移归一化为骨架面积平均零。体积条件和规范闭球都不依赖 $S$，因为外因子行列式是 1。写 $U=Y_{S,r},V=Y_{T,r}$，对 (M1) 交换两种格应变相加，
$$
 2c\|D(U-V)\|_2^2\le
 A_1^S(V)-A_1^S(U)+A_1^T(U)-A_1^T(V)
 \le C |S-T|\|D(U-V)\|_2 .
$$
最后一步只用面积密度在小梯度、小应变上的有界混合导数。Poincaré 给 $\|U-V\|_{H^1}\le C|S-T|$，常数对允许的 $r$ 一致。用分别将两个极小元放到另一个应变中试验的上下界，得到
$$
 D m_r(S)[H]=\partial_S A_1^S(Y_{S,r})[H].
$$
具体地，$m_r(S+H)-m_r(S)$ 夹在两个面积差之间，分别把位移固定为 $Y_{S+H,r}$ 和 $Y_{S,r}$，这两个差相差 $O(|H|^2)$。右端对 $S$ 是 Lipschitz 的，故 $m_r$ 在小应变开集为 $C^{1,1}$，即使最小值位于半径边界也如此。

$S=0$ 时原分隔可行，(P6) 给出 $m_r(0)=F,\ Y_{0,r}=0$。由此 $\|Y_{S,r}\|_{H^1}\le C|S|$。固定半径下，极小值在零处的二阶导数见[半径与极限](limit.md)。以上存在性针对规范的闭球，没有由此断言光滑类、无梯度限制的类或任意改变邻接的类也取到相同最小值。
