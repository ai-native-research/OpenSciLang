# 三　统一的小梯度邻域

[回到研究记录](../../entries/kelvin-moving-lattice.md) · [位移的选择](gauge.md) · [下一篇推导，有限应变](period.md)

沿用[格子与膜](variation.md) 的符号，B 指[固定周期推导](../kelvin-bloch-band/proof.md)。这里要避免两处随超胞扩大而发散的常数。一是全局位移对梯度的比值，二是用跨越整个超胞的生成树恢复逐泡体积时的代价。对体积残差加上有限的平方罚项，可同时处理这两点。

给定 $2\mathcal L$，把有限商群的全部特征标记为 $\Theta_{\mathcal L}=\{\theta\pmod {2\mathbb Z^3}:\theta\cdot\mathcal L\subset 2\mathbb Z\}$，平移 $2j$ 乘 $e^{i\pi\theta\cdot j}$，取代表在 $[-1,1]^3$。记
$$
 \rho_{\mathcal L}=\min(\{1\}\cup\{|\theta|:\theta\in\Theta_{\mathcal L},\ \theta\ne0\}).
$$
所有 $C,c,K$ 均为正的有限常数，可随公式改变，独立于 $N$ 和子格。$C_N$ 是通量算子，$C_0$ 专指零相位通量，非零相位的通量用向量下标。

## 1. 一致通量罚项

对一个相位写 $\xi=\pi\theta/2=\kappa d$，$|d|=1$。在固定的基本胞周期耦合 $H^1$ 空间上令
$$
 u=e^{i\xi\cdot x}v,\qquad v=T+w,\quad T=\operatorname{proj}_{\mathcal T,M} v,\qquad
 J_\xi(v)^2=\|w\|_{H^1}^2+\kappa^2 M(v).
$$
复化平移空间按质量投影。记 $Q_\xi(v)=Q(u)$，$C_\xi v$ 为八个完整腔提升边界上 $u$ 的通量，不另乘站点相位。乘站点的常相位不改其范数。目标是全相位、全耦合场的一致估计
$$
 |Q_\xi(v)|\le K J_\xi(v)^2,\qquad
 Q_\xi(v)+K\|C_\xi v\|^2\ge c J_\xi(v)^2. \tag{P1}
$$
此处 $J_0$ 在平移上为零。

首先 $Q_0(v)=Q_0(w)$ 用了对任意耦合场的平移 Ward 恒等式。去扭时仅把梯度替换为 $\nabla v+i v P\xi$。一次交叉项中两个平移因子的部分积分为零，因为反演使每个平移标量为奇、其梯度为偶，方向符号在乘积中相消。于是
$$
 |Q_\xi(v)-Q_0(w)|\le C\big(\kappa\sqrt{M(v)}\|w\|_{H^1}+\kappa^2 M(v)\big).
$$
这里用 $\|\nabla T\|_2\le C\sqrt{M(T)}$。这给上界及极化后的双线性有界性。若 $C_\xi v=0$，记 $z_b$ 为腔内固定站点。在各完整腔以 $e^{i\xi\cdot(x-z_b)}$ 与 1 作差得 $\|C_0v\|\le C\kappa\sqrt{M(v)}$。由 B §8.1 式 (4) 及 Young 不等式，
$$
 Q_\xi(v)\ge c_1\|w\|_{H^1}^2-C_1\kappa^2 M(v).
$$
再与 B 的 $Q_\xi(v)\ge (3/(2\pi^2))\kappa^2 M(v)$ 合用，得约束核上 $Q_\xi\ge c_2 J_\xi^2$，包括原点。这个证明不使用 (P1) 自身或新的非线性结论。

为撤去通量约束，只需在 $\operatorname{ran}C_\xi$ 上有右逆 $R_\xi$ 满足 $J_\xi(R_\xi y)\le C|y|$。原点取七个基本胞鼓包 $b_j$ 使 $C_0 b_j$ 张成 $\mathbf1^\perp$。对 $0<\kappa$ 很小取八个列场
$$
 b_1,\ldots,b_7,\quad (d\cdot n)/(i\kappa).
$$
最后一列的第 $b$ 条通量由散度定理正好等于 $\int_{C_b} e^{i\xi\cdot x}\,dx$，趋于 $1$ 且关于 $d$ 一致。其 $J_\xi$ 为 $\sqrt Z$。八列的通量矩阵一致趋于可逆矩阵 $[C_0 b_1,\ldots,C_0 b_7,\mathbf1]$，故给出所需右逆。其通常 $H^1$ 范数可以发散，这里没有要求统一 $H^1$ 右逆。远离原点，B §2 给秩 8。固定空间上的 $C_\xi$ 连续，每点选八列能在邻域保持有界逆，紧性给有限覆盖。原点本身只用七列即可。

置 $z=R_\xi C_\xi v$。在 $v-z$ 上用约束强制性，在含 $z$ 的交叉项上用前述极化上界和 Young 不等式，再用 $J_\xi(z)\le C\|C_\xi v\|$。这给出 (P1)。整个论证中 $K$ 为某个有限常数，没有宣称可把原点的 $.39$ 原封不动搬到全相位。

## 2. 从相位半范数到局部平移

在无限提升中固定一个有限面族 $\mathcal P$，包含一套基本胞整面代表、其所有顶点处的完整四臂及各臂的入射整面。可再扩大任意固定层。对每个 $j\in\mathbb Z^3/\mathcal L$ 取 $\mathcal P_j=\mathcal P+2j$，在小商上重合的不同提升按重数计算。定义
$$
 U_N(u)^2=\sum_j\inf_{a_j\in\mathbb R^3}
     \sum_{f\in\mathcal P_j}\|u-T_{a_j}\|_{H^1(f)}^2,\qquad
 G_N(u)^2=\inf_a\|u-T_a\|_{H^1(\Sigma_N)}^2.
$$
$U_N$ 为局部平移后的量，$G_N$ 只用一个全局平移。在每个局部面族上，取下确界等于施加固定的 $H^1$ 正交投影到平移补空间后求范数。该投影与面族平移后的识别相同，因而复化后能用有限群 Parseval。对一个相位，固定 $\mathcal P$ 上直接试 $T$，得
$$
 \|e^{i\xi\cdot x}(T+w)-T\|_{H^1(\mathcal P)}\le C J_\xi(v).
$$
这是因为 $\mathcal P$ 有界，$|e^{i\xi\cdot x}-1|\le C\kappa$，$D_\Sigma e^{i\xi\cdot x}=O(\kappa)$。移到 $\mathcal P_j$ 时只差整个块的常相位。同样，非零相位的 $\rho_{\mathcal L}\|u\|_{H^1(\Sigma_1)}\le C J_\xi(v)$，原点在减去 $T$ 后成立。这里 $\Sigma_1$ 指整面代表的积分，非零相位不被当作基本胞周期函数。对实场复化取共轭配对，利用 (P1) 得
$$
 Q_N(u)+K\|C_Nu\|^2
 \ge c\left(U_N(u)^2+\rho_{\mathcal L}^2 G_N(u)^2\right). \tag{P2}
$$
实空间中局部最小化与复化投影相符，因为所有基场实值。有限群分解按一胞归一时，每项同时乘 $N$。

[格子与膜](variation.md) 的配方恒等式 (R1) 本身写在可行速度上。对一般 $u$，$w_S$ 的方程仅在零通量子空间给出，不能直接断言同一配方。正确的额外项为
$$
 \mathscr H_N(S,u)=N R(S)+Q_N(u-w_S)
       +2\{Q_N(w_S,u)+L_{S,N}(u)\}.
$$
花括号只作用于基本胞平均。基本胞上的该泛函消灭 $\ker C_0$，通过七个鼓包的有界右逆得其绝对值至多 $C|S|\|C_0\bar u\|$，计入覆盖后至多 $C\sqrt N|S|\|C_Nu\|$。故由 (P2)、$C_Nw_S=0$、$R(S)\ge c_3|S|^2$ 和 $\|w_S\|_{H^1(\Sigma_N)}\le C\sqrt N |S|$，
$$
 \mathscr H_N(S,u)+K'\|C_Nu\|^2
 \ge c'\left(N|S|^2+U_N(u)^2+\rho_{\mathcal L}^2 G_N(u)^2\right). \tag{P3}
$$
先用 Young 不等式保留一半 $NR(S)$，再以三角不等式从 $u-w_S$ 换回 $u$。这是无约束场上的稳定估计。

## 3. 以真实体积为变量的平方罚项

$Y$ 是[位移的选择](gauge.md) 中的规范场，$v=Y\cdot n$。记 $D$ 为参考面切向导数。从 (G4) 得
$$
 \|DY\|_2\le C U_N(v),\qquad
 \inf_a\|Y-a\|_{H^1}\le C G_N(v).
$$
第一个不等式逐族取不同的 $a$，第二个只取一个 $a$，使用有限重叠。在 $U_N$ 中取的面族包含 (G4) 用到的全部面。定义
$$
 \begin{aligned}
 \mathcal B_N(S,Y)&=A_N^S(Y)-\sum_b p_b(V_b(Y)-1)
                    +\tfrac K2\sum_b (V_b(Y)-1)^2,\\
 \mathfrak d_N(S,Y)^2&=N|S|^2+\|DY\|_2^2 .
 \end{aligned}
$$
$S$ 为无迹对称矩阵，格矩阵为 $O e^S$，$O\in SO(3)$。$A_N^S,V_b$ 见 (G6)–(G7)，$p_b$ 按[格子与膜 §1](variation.md) 取。取 $K$ 足够大使 (P3) 成立。$\mathcal B_N$ 在逐泡等体积时等于真实面积。原点的一阶微分为零，二阶微分为
$$
 \mathscr H_N(S,v)+K\|C_Nv\|^2 .
$$
以上系数先由[格子与膜 §§1–2](variation.md) 在光滑环境迹上计算，再由其 §4 的强逼近逐项传递。用 (P3) 得二阶下界。要在固定的小梯度邻域保持正性，还须控制二阶微分的变化。

### 3.1 逐腔估计

对共同迹位移 $H$ 写 $d_b(H)=\|DH\|_{L^2(\partial C_b^{\rm ref})}$。在单腔边界上，以 $\langle H\rangle_b$ 表面积平均，
$$
 \|H-\langle H\rangle_b\|_{L^2(\partial C_b^{\rm ref})}\le C d_b(H).
$$
由逐面 Poincaré、迹连续性、共同边迹及有限邻接链即得。具体地，每面先减自己的均值。相邻两均值之差可由两面在共享边上到均值的 $L^2$ 迹范数之和除以边长平方根控制。这里只有固定种类的提升腔，不能改用整个超胞的 Poincaré 常数。

体积多项式记为
$$
 V_b(X)=1+C_{N,b}(X\cdot n)+B_b(X,X)+T_b(X,X,X)
$$
其中 $B_b,T_b$ 为二次、三次项的对称极化。由 (G6) 之后的面积向量恒等式及其极化，每一项都可以在无导数因子中减去该因子的腔平均。于是
$$
 \begin{aligned}
 |C_{N,b}(H\cdot n)|&\le C d_b(H),\\
 |B_b(H,J)|&\le C d_b(H)d_b(J),\\
 |T_b(X,H,J)|&\le C\|DX\|_{L^\infty(\partial C_b^{\rm ref})}d_b(H)d_b(J).
 \end{aligned}
$$
第三式中若 $X$ 没有导数，使用其局部振幅界。若 $H$ 或 $J$ 没有导数，用上面的 Poincaré 估计，再与另一个导数用 Cauchy–Schwarz。对 $\|DX\|_\infty\le r<1$，三式给出
$$
 \begin{aligned}
 |V_b(X)-1|&\le Cr,\\
 |\mathrm d V_b(X)H-C_{N,b}(H\cdot n)|&\le Cr d_b(H),\\
 |\mathrm d^2 V_b(X)[H,H]|&\le C d_b(H)^2,\qquad
 |(\mathrm d^2 V_b(X)-2B_b)[H,H]|\le Cr d_b(H)^2.
 \end{aligned}\tag{P4}
$$
平方罚项二阶导数和原点值的差，逐腔由 $CKr d_b(H)^2$ 控制。最后只须用 $\sum_b d_b(H)^2=2\|DH\|_2^2$。

### 3.2 面积与强凸性

(G7) 的密度仅依赖 $S,DX$ 和有界的参考切向量。$|N_0|$ 有统一正下界，故在 $|S|\le s,\ \|DX\|_\infty\le r$ 且 $s+r$ 小时，面积 Hessian 对任何增量 $(T,H)$ 的二次值相对原点的变化至多为 $C(s+r)\mathfrak d_N(T,H)^2$。这用逐点三阶导数界，并对面积求和。原点的面积及其余项的 Hessian 本身也有 $C\mathfrak d_N^2$ 上界，由上述局部估计即得。先固定 $K$，再取正数 $s_0,r_0$ 足够小。对 $s\le s_0,\ r\le r_0$ 和满足规范的 $X,H$ 就有
$$
 \begin{aligned}
 C\mathfrak d_N(T,H)^2
 &\ge \mathrm d^2\mathcal B_N(S,X)[(T,H),(T,H)] \\
 &\ge c\left(\mathfrak d_N(T,H)^2+U_N(H\cdot n)^2+
          \rho_{\mathcal L}^2\inf_a\|H-a\|_{H^1}^2\right) .\tag{P5}
 \end{aligned}
$$
这里微分在逐面 Lipschitz 空间沿直线计算，二阶型在给定基点上还连续延拓到共同迹 $H^1$ 的规范增量。没有使用面积在整个 $H^1$ 开球上二次连续可微的说法。若去掉罚项，二阶型绝对值的同一上界仍成立，且一阶微分在原点仍为零。

## 4. 对实际变形的后果

取 $G=I+\psi$，$\operatorname{Lip}\psi$ 充分小，取 $|S|\le s_0$。由 (G5) 使 $\|DY\|_\infty\le r_0$，沿 $(tS,tY)$ 的线段对 (P5) 积分，用驻定性和终态逐泡体积 1 得
$$
 A_N^S(Y)-NF\ \ge\
 c\left(N|S|^2+\|DY\|_2^2+U_N(Y\cdot n)^2
      +\rho_{\mathcal L}^2\inf_a\|Y-a\|_{H^1}^2\right) .\tag{P6}
$$
这一条也适用于直接给出的小梯度规范位移。等号为零当且仅当 $S=0$ 且 $Y$ 常值，即标记的腔与格一起只作平移与转动。在所有辅助步骤中，$\|Y\|_\infty$ 可以很大。

在参考环面上记
$$
 D_N=\inf_{a}\tfrac12\sum_b |G(C_b^{\rm ref})\triangle(C_b^{\rm ref}+a)|.
$$
每个集合取商上的标记像。对 $G-a$ 及位移 $Y-a$ 用 (G6)，取 $|g|\le1$ 的光滑周期函数上确界，按腔求和得 $D_N\le C\sqrt N\inf_a\|Y-a\|_2$。因此按课题计数有
$$
 \mathcal S-\mathcal S_*=\frac{A_N^S(Y)-NF}{4N}
 \ \ge\ c\left(|S|^2+\rho_{\mathcal L}^2(D_N/N)^2\right) .\tag{P7}
$$
这里对比前先去掉外层格变形。因它保体积，同步变换两边后距离不变。

## 5. 长波损失不能去掉

**去掉全局长波因子。** 取复制数 $(m,1,1)$，$m\ge3$，$k=\pi/m$。对任意小实 $\delta$，
$$
 \Phi_\delta(x)=x+\delta e_2\cos(kx_1)
$$
是显式环境剪切微分同胚，体积 Jacobian 恒为 1。$u=T_{e_2}\cos(kx_1)$ 与全部平移正交，$M_N(u)=NZ/2$。把 $T_{e_2}\cos^2(kx_1)$ 与 $T_{e_2}$ 作平移 Ward 配对得到
$$
 Q_N(u)=\int_{\Sigma_N} T_{e_2}^2|\nabla_\Sigma\cos(kx_1)|^2
     \le k^2 NZ/2 .
$$
故全局去平移的质量或 $H^1$ 谱隙不能统一为正常数。这族例子严格保体积，故障不是线性约束造成的。

对 (P7) 的几何距离也可检验同样的量级。固定 $m$ 先让 $\delta\downarrow0$。有
$$
 \liminf_{\delta\downarrow0} D_N/\delta\ge NZ/2 .
$$
证明如下。取实现 $D_N$ 的平移 $a_\delta$，由扫掠上界距离为 $O_N(\delta)$。沿子列，$a_\delta$ 收敛到某个保持原有标记分隔的平移，减去该平移可假设趋零。平移 $h$ 引起的标记改变体积在 $h\to0$ 时有下界 $(NZ-o(1))|h|$。确实，取 $h/|h|$ 的收敛子列，用 (G6) 测试各腔的归一化指标差，弱极限为边界上的方向法向分量，取总变差下半连续性，半和给 $\int|n\cdot h/|h||\ge NZ$。三角不等式遂得 $a_\delta=O_N(\delta)$。再取 $a_\delta/\delta\to b$ 的子列，用同一弱极限得
$$
 \liminf D_N/\delta\ge\int_{\Sigma_N}|u-T_b|
   \ge \int_{\Sigma_N}(u-T_b)u= NZ/2,
$$
用到 $|u|\le1$ 和质量正交。故每体积面积差控制 $(D_N/N)^2$ 时常数也至多为 $O(m^{-2})$。这与统一邻域 (P6) 相容。

更具体地，对 $m\ge3$ 的这族周期有 $\rho_{\mathcal L}=2/m$。按 $\mathcal S$ 计，固定 $m$ 时先令 $\delta\to0$，则
$$
 \limsup_{\delta\downarrow0}
 \frac{\mathcal S(\Phi_\delta)-\mathcal S_*}{(D_N/N)^2}
 \le \frac{\pi^2}{4Zm^2}.
$$
分子二阶系数至多 $k^2Z/16$，分母的对应下极限至少 $Z^2/4$。所以上述平方因子的量级在这个长方体序列上两面相合。
