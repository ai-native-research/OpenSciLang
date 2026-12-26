# 任意波长与任意超胞

[返回研究记录](../../entries/kelvin-a15-local.md) · dainuofei · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

本附件用两个分片仿射插值来估计长波。插值只在参考多面体上延拓顶点或位点的速度，所有积分都能精确计算。没有把一张平面膜拆成可独立弯折的三角膜。

[加强证明](dispersion.md)从同一对插值出发，同时估计梯度和质量误差，以较大的常数替代下文的式 (4)、(7)。

## 1. 二阶型与归一化

采用参考边长 4、单胞体积 8。$t=4j,\ j\in\mathbb Z^3$。波矢 $k\in[-\pi,\pi]^3$ 表示顶点速度满足

$$
u(v+t)=e^{ik\cdot j}u(v).
$$

要求每张面一阶共面、每个胞一阶体积不变、两侧共用同一顶点速度。对 $k=0$ 先固定晶格。

令 $Q_k$ 为[单胞证明](local.md)中 $E$ 的**二阶导数**的 Hermitian 延拓，按八个代表胞求和。亦即对实部和虚部分别求实二阶导数再相加。它含二次 Taylor 项前的因子 2。分配项 $J$ 按面抵消，因为两侧实空间对应项相同，取不同的周期代表只多同一个单位模因子。对有限周期的真实等体积变形，$E$ 除了体积常数和相消项就是只计一次的膜面积。驻定性使沿曲线二阶导数与加速度无关，所以这里得到的正是约束面积 Hessian。一般相位则用同一有限邻接二阶型的 Bloch 块定义，不断言单个无理波就给出周期变形。

记

$$
d_P(u)^2=\min_{b,\ \Omega^\top=-\Omega}
             \sum_{v\in P}|u(v)-b-\Omega v|^2 .
$$

复场允许复平移与复反对称矩阵。每个胞独立地选最佳刚体速度。单胞证明的切空间行给出

$$
Q_k(u)\ge\frac{1}{25}\sum_P d_P(u)^2 .
\tag{1}
$$

## 2. 顶点坐标的全波矢界

每个参考胞取全部顶点的平均点，面也取顶点的平均点。将胞中心、面中心与该面相邻两顶点组成四面体。在两个中心赋相应的顶点速度均值，在四面体内作仿射插值 $U$。两侧完全相接，此插值精确保持仿射场。

对单个胞、任意标量顶点值 $z$ 和其插值 $Z$，[waves.py](waves.py) 证明

$$
\int_P|\nabla Z|^2\le\frac95\sum_{v\in P}|z_v|^2,\qquad
\int_P |Z|^2\ge\frac1{25}\sum_{v\in P}|z_v|^2 .
\tag{2}
$$

具体做法是将每个四面体四个结点值写成 $Bz$。令 $R$ 的三行为从第一结点到其余各点的边，$Y$ 的三行为 $B$ 相应的行差，$G=R^{-1}Y$。体积 $v=\det R/6>0.072$。两矩阵的单元贡献为 $vG^\top G$ 和 $v B^\top(I+\mathbf1\mathbf1^\top)B/20$。后一式来自重心坐标两两乘积的积分，平方积分为 $v/10$，不同坐标相乘为 $v/20$。逐胞在 $\mathbb Q(c)$ 中组装，再检验相应差矩阵正定。

在每个胞先减去最佳刚体速度，令 $\operatorname{sym}A=(A+A^\top)/2$。因为刚体速度不影响对称梯度，(1)–(2) 给出

$$
Q_k\ge\frac1{45}\int|\operatorname{sym}\nabla U|^2
\ge\frac1{90}\int|\nabla U|^2 .
\tag{3}
$$

积分遍及边长 4 的一周期，等于把代表胞上的积分相加。第二步可用频率 $(k+2\pi j)/4$ 的 Fourier 展开逐项看出，因为 $|\operatorname{sym}(a\otimes\xi)|^2=(|a|^2|\xi|^2+|a\cdot\xi|^2)/2$。$U$ 连续分片仿射，乘 $e^{-ik\cdot x/4}$ 后为周期 $H^1$ 场，故可用 Parseval 等式。

当 $k\ne0$ 时，每个频率模长至少 $|k|/4$。每个参考顶点在四个胞中，故 (2)–(3) 得

$$
\boxed{\displaystyle Q_k(u)\ge\frac{|k|^2}{9000}
             \sum_{v\bmod 4\mathbb Z^3}|u(v)|^2 } .
\tag{4}
$$

右侧计 46 个顶点。$k=0$ 时减去 $U$ 的均值，用下一频率 $2\pi/4$，可把 (4) 中 $|k|$ 换成 $2\pi$，顶点和换成减去最佳常向量后的平方和。若晶格自由，零块另含仿射场。减去整体旋转后，仿射梯度可取对称矩阵。其与周期梯度的积分交叉项为零，(3) 仍成立。这给出模刚体的严格正性。

## 3. 普通周期幂图的位点坐标

[秩与公共度量](rank.md)第 3 节说明，$k\ne0$ 时所有上述速度都可唯一写成普通幂图的位点速度 $a_p$ 和逐胞保体积决定的权重速度 $\beta_p$。这里对位点范数另给显式下界，避免在 $k\to0$ 时使用未经控制的变换条件数。

对相邻位点 $p,q$，设 $r=q-p$，$m_f$ 为面顶点数，$Z_j=X_j-\bar X$ 为局部面顶点的中心化向量。取

$$
L_f(u)=\left(rr^\top+\sum_{j\in f}Z_jZ_j^\top\right)^{-1}
                  \sum_{j\in f} Z_j(r\cdot u_j).
$$

微分幂平分面方程，减去面顶点均值后得 $r\cdot(u_j-\bar u)+(a_q-a_p)\cdot Z_j=0$，所以 $L_f=-P_{r^\perp}(a_q-a_p)$。权重不出现在此式中。`dual_checks` 检查下面两个矩阵不等式。

**胞内插值。** 对每个胞、任意顶点速度，

$$
\frac12\sum_{f\subset P}m_f|L_f(u)|^2\le19\int_P|\nabla U|^2 .
\tag{5}
$$

在右减左的矩阵上加 $|\sum_{v\in P}u_v|^2$ 检验正定。两侧都杀常量，故可先减均值。

**对偶四面体。** 对参考顶点的四个活跃位点构成的对偶四面体 $K$ 和任意三阶方阵 $G$，

$$
|K|\,|G-\tfrac13(\operatorname{tr}G)I|_F^2
    \le0.34\sum_{e\subset K}|P_{r_e^\perp}G r_e|^2 ,
\tag{6}
$$

其中 $e$ 走六条边，$r_e$ 为边向量。两侧都杀标量矩阵。对右减左加 $|\operatorname{tr}G|^2$ 后检验 $9\times9$ 正定。全部四面体都由参考胞的顶点三元组重建，重复核对无妨。

这些对偶四面体确实铺满空间。考虑 $f(y)=\max_p(p\cdot y-(|p|^2-w_p)/2)$。给定 $z$，$f(y)-z\cdot y$ 在无穷远趋向正无穷（每点附近有距其一致有界的位点）。其在 $y$ 取最小当且仅当 $z$ 在活跃位点的凸包中，必要性可用严格分离给出下降方向。每个活跃集都包含于某顶点的活跃集。若 $z$ 在两个这样的凸包中，把 $z$ 表为第一个活跃集的凸组合。因为在两处都达到相同最小值，所有正系数的仿射函数在第二处也必须活跃。故两个凸包的交恰为公共位点的凸包。由仿射独立性得到面对面剖分。

在此剖分上将 $a_p$ 分片仿射延拓成 $A$。由同一 Fourier 展开，

$$
\frac23\int|\nabla A|^2\le\int|\nabla A-\tfrac13(\operatorname{div}A)I|^2
\le 0.34\sum_f m_f |L_f|^2 \le 0.34\cdot19\int|\nabla U|^2 .
$$

中间计数是因为每个对偶边恰在 $m_f$ 个四面体中。(5) 的因子 $1/2$ 消去原膜的两侧。每个位点的对偶四面体体积之和，$D$ 为 28，$T$ 为 $100/3$。同样用重心坐标积分得 $\int |A|^2\ge(28/20)\sum_{p\bmod 4\mathbb Z^3}|a_p|^2$。代入 (3) 并用最低频率得

$$
\boxed{\displaystyle Q_k\ge\frac{|k|^2}{10000}
                 \sum_{p\bmod 4\mathbb Z^3}|a_p|^2 } ,
\qquad k\ne0 .
\tag{7}
$$

此处向下放宽了 $(28/20)/(16\cdot90\cdot1.5\cdot0.34\cdot19)=7/69768$。位点和计 8 项。换成边长 2、单胞体积 1 的归一化，位点速度为 $a'_p=a_p/2$，每周期平均的 $S$ 的二阶型为 $Q_k/16$，故相对 $\sum|a'_p|^2$ 的下界是 $|k|^2/40000$。不能把它与不同坐标、不同总量约定的有限波矢特征值直接相比。

## 4. 零波矢附近的连续性

此节说的是普通幂图、固定格基、保留三维平移零空间的 $24\times24$ 位点 Hessian。令 $\xi=k/4$，把位点和权重速度各写成 $e^{i\xi\cdot p}$ 乘 8 个代表上的振幅。体积方程为 $L(\xi)\beta=b(\xi,a)$，右端为仅移动位点产生的体积导数的相反数。这些有限邻接项关于 $\xi$ 解析，$b(0,a)$ 总和为零。权重矩阵是

$$
(L(\xi)\beta)_p
 =\sum_{q\sim p}w_{pq}\bigl(\beta_p-e^{i\xi\cdot(q-p)}\beta_q\bigr),
\qquad w_{pq}=\frac{|F_{pq}|}{2|q-p|} .
$$

此处 $\beta_q$ 取代表上的振幅，$w_{pq}$ 是导数系数。在 $\xi=0$ 取权重速度均值为零。

**常量权重的主项。** 对有向面 $p\to q$ 记 $r=q-p,\ \gamma_f=|F_{pq}|/|r|$，记 $z_f$ 为该面相对 $p$ 的**面积重心**，区别于第 3 节的顶点算术平均。微分幂平分面并积分法向速度，得

$$
-b_p=\sum_{q\sim p}\gamma_f
  \big[z_f\cdot a_p+(r-z_f)\cdot a_q\,e^{i\xi\cdot r}\big] .
$$

散度定理给第一式。将 $(r,z_f)$ 与 $(-r,z_f-r)$ 配对，八个胞的第一式相加得到第二式。

$$
\sum_{q\sim p}\gamma_f r z_f^\top=8I,\qquad
\sum_{p,q\ \text{有向}}\gamma_f rr^\top=128I .
$$

[waves.py](waves.py) 的 `moments` 用三角扇的一阶矩在代数域中核对两式。以 $\mathbf1$ 表示八个 1 组成的列向量。将 $b$ 的一阶项按终点 $q$ 收集，在反向面上用 $-r,z_f-r$ 代替 $r,z_f$，故

$$
\begin{aligned}
\mathbf1^*b &=-8i\,\xi\cdot\sum_p a_p+O(|\xi|^2\|a\|),\\
\mathbf1^*L\mathbf1&=32|\xi|^2+O(|\xi|^4),\qquad
L\mathbf1=O(|\xi|^2).
\end{aligned}
$$

中间一项来自 $\sum_{p,q}(\gamma_f/2)(1-\cos(\xi\cdot r))$，末项因为每胞 $\sum_q\gamma_f r=0$。把 $\beta$ 分解为 $\bar\beta\mathbf1+\beta_\perp$。正交补块在零处正定，逆在邻域有界。消去补块后，常数方程的分母修正为 $O(|\xi|^4)$，分子修正为 $O(|\xi|^2\|a\|)$。令 $\bar a=\sum_p a_p/8$，则

$$
\bar\beta=-2i\frac{\xi\cdot\bar a}{|\xi|^2}+O(\|a\|),\qquad
\beta_\perp=\beta_\perp(0,a)+O(|\xi|\|a\|).
$$

**速度映射有方向依赖。** 在有限个代表胞及邻居中，常数振幅产生的实际权重速度差为 $-i\,\xi\cdot r\,\bar\beta+O(|\xi|\|a\|)$。它在顶点的三面微分方程中乘 $1/2$。解三面方程，每个顶点速度等于零波矢速度加上

$$
-\frac i2\xi\bar\beta+O(|\xi|\|a\|)
=-\frac{\xi\xi^\top}{|\xi|^2}\bar a+O(|\xi|\|a\|).
$$

余项对方向一致，因为只有有限种三面逆且分母主项各向同性。例如八个振幅都取 $e_1$，沿 $k\parallel e_1$ 趋零时顶点速度趋零，沿 $k\perp e_1$ 则趋 $e_1$。

这个方向相关的主项是共同平移，落在各胞驻定 Hessian 的核中。故约化位点 Hessian 与零处之差的算子范数为 $O(|k|)$，可连续延拓。去掉胞内相位只是连续的酉换基。对三维等振幅试验空间，零处速度本身也是平移，故能量为 $O(|k|^2)\|a\|^2$。零处的普通幂图位点空间恰有三个平移零模，其余 21 维严格正（见第 2 节及[秩的证明](rank.md)）。结合 (7) 与极小极大原理，最低三个特征值均为 $\Theta(|k|^2)$，其余在零附近一致离零。这里的三条支按位点范数计，完整平面零块还多五维度量变化。不能由有限超胞的正隙推出所有非零波矢上一致的正常数。

## 5. 有限变形也能控制整个超胞

对固定拼接，令 $y$ 为把实际顶点位置按第 2 节规则延拓的映射。在整个参考超胞 $W$ 上 $y(x)=Lx+v(x)$，$v$ 周期。等体积和覆盖给出 $|\det L|=1$。必要时作一次共同反射，让各胞最佳刚体的正交部分 $R_P$ 都是正旋转。事实上各对齐坐标下参考外向环仍外向，而相邻胞沿共面的外向相反，故标号的取向在连通铺砌上不能逐胞翻转。

由 (2) 和单个四面体的体积下界，

$$
\int_P|\nabla y-R_P|^2\le1.8\,d_P^2,\qquad
|\nabla y-R_P|\le\sqrt{1.8/0.072}\ d_P\le1/4 .
$$

用 Frobenius 范数。若 $G=R_P(I+H)$，则

$$
|G-\operatorname{cof}G|\le
|H+H^\top-(\operatorname{tr}H)I|+|\operatorname{cof}H|
\le (2+|H|/\sqrt3)|H|\le\sqrt5|H|.
$$

第二步对称部分分解为标量和无迹两部分，并对三个奇异值用 $\sum_{i<j}s_i^2s_j^2\le(\sum_i s_i^2)^2/3$。

周期平均满足 $\overline{\operatorname{cof}\nabla y}=\operatorname{cof}L$ 和 $\int_W \langle\nabla v,\operatorname{cof}\nabla y\rangle_F=0$。前者把二阶子式展开，纯周期导数的二阶子式积分由分部积分相消。后者用余子式矩阵各行散度为零，由混合偏导交换直接得到。两式可先周期平滑再取极限，因为 $v$ 连续分片仿射且梯度有界。两式也给出
$\overline{3\det\nabla y}=\overline{\langle\nabla y,\operatorname{cof}\nabla y\rangle_F}=\langle L,\operatorname{cof} L\rangle_F=3\det L$。
由 $\nabla y$ 与正旋转相距至多 $1/4$ 可知每个四面体上行列式为正，所以 $\det L=1$。因此

$$
\int_W|\nabla y-\operatorname{cof}\nabla y|^2
\ge \int_W|\nabla v|^2+|W|\,|L-\operatorname{cof}L|^2
\ge \min_{R\in SO(3)}\int_W|\nabla y-R|^2 .
$$

最后一步取 $L$ 的极分解旋转，因 $\det L=1$，每个奇异值 $s$ 满足 $|s-1/s|\ge|s-1|$。结合[拼接不等式](gluing.md)得

$$
F-F_0\ \ge\ \frac{1}{3000}\min_{R\in SO(3)}
                         \int_W|\nabla y-R|^2,\qquad \max_P d_P\le0.05 .
$$

式中 $y$ 已按本节开头统一取向。若保留原始取向，右侧最小化群相应改为 $O(3)$。系数来自 $0.003/(5\cdot1.8)=1/3000$，原来的 $1/4500$ 仍为较弱推论。当 $\max_P d_P\le0.025$ 时，由同一推导可换成 $0.012/(5\cdot1.8)=1/750$。常数不依赖超胞体积、纵横比或取向。这里 $F$ 是一整个超胞内的单侧总面积。
