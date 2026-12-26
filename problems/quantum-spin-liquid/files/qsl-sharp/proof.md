# 有限开放方格的反问题怎样达到上界

按[记录](../../entries/qsl-sharp.md)的约定，$J$ 为参考权重，$\widehat C$ 是 CSV 的十进制有理数，$\epsilon=10^{-8}$。每个 $g$ 单独计算。本文及随附程序由 dainuofei 使用 OpenAI Codex (GPT-6) 完成，CC BY 4.0。

## 1. 可行集与基态

记 $B_r=P_r/2-I/4$，$P_r$ 交换第 $r$ 条键的自旋。记 $H(a)=\sum_r a_r B_r$，$w=24+18g$，$C_r(a)$ 为基态键期望。权重可正可负。采用 [dainuofei 的《开放方格能谱与关联复核一致，42 个键均值还能限制逐键耦合偏差》证明第 2、5 节](../qsl-open-audit/proof.md)及[输出](../qsl-open-audit/results.txt)的两个结论。

- 若非零模型的一种基态满足 $\|C'-\widehat C\|_\infty\le\epsilon$，则系数总和为正。正比例归一到 $\mathbf1^T a'=w$ 后，$\|a'-J\|_1\le T_0$。
- 在 $J$ 处计重数的全空间第二能量大于 $c$。

| $g$ | $T_0$（向上取整） | $c$ |
|---|---:|---:|
| 0 | 0.006025 | −8.9 |
| 0.50 | 0.001999 | −7.1 |
| 0.55 | 0.001540 | −7.1 |

总和相同时 $\|H(a)-H(a')\|\le\|a-a'\|_1/2$，因为只剩交换项。这里及以下算符取谱范数。极小极大原理给出每个有序能量同样的扰动界。第 6 节验证 $J$ 处能隙下界大于 $T_0$，故上述闭球与归一超平面的交集中基态简单。哈密顿量实对称，基态可取实向量。旋转对称和非简并性保证总自旋为零，故只需在 $M=S^z_{\rm tot}=0$ 的 12870 维空间计算。初始允许混态也归到此情形。均值在此闭集上连续，归一可行集紧，[六个显式模型](models.csv)给出非空性，故极值取得。

## 2. 以任一已知模型为中心的比较式

取中心 $a=J$ 或显式模型，基态、能量、均值记为 $\psi,E,C$，候选量为 $\phi,E',C'$。向量取二范数，基态归一。记

$$
\delta=a'-a,\quad V=H(\delta),\quad t=\|\delta\|_1\le T,\quad
q=C'-C,\quad \|q\|_\infty\le h,\quad
A=H(a)-EI,\quad X=V-(E'-E)I.
$$

设中心能隙至少为 $\gamma>T$，则 $\|V\|\le t/2$，$\|X\|\le t$，候选能隙至少为 $\gamma-t$。定义两个非负数

$$
b=\psi^T(H(a')-E'I)\psi,\qquad
c'=\phi^T A\phi=a^Tq .
$$

若 $\theta\in[0,\pi/2]$ 为两条基态直线之间的夹角，则
$(2\gamma-t)\sin^2\theta\le b+c'=-\delta^Tq\le th$。程序检查 $Th<2\gamma-T$，由此排除正交。取相位使

$$
\phi=\frac{\psi+\xi}{\sqrt{1+\ell^2}},\qquad
\psi^T\xi=0,\qquad
\ell=\|\xi\|=\tan\theta\le
\sqrt{\frac{Th}{2\gamma-T-Th}}=:L .
$$

因 $B_r$ 谱宽为 1，均值差至多 $\sin\theta$。这可由 $\phi\phi^T-\psi\psi^T$ 两个可能非零的特征值为 $\pm\sin\theta$ 看出。故也可以把 $h$ 取小到 $L$。

令 $P=I-\psi\psi^T$，$\bar B_r=B_r-C_r I$，$\bar B(v)=\sum_r v_r\bar B_r$，$W$ 的第 $r$ 列为 $\bar B_r\psi$。有 $\|\bar B(v)\|\le\|v\|_1$，$Wa=0$。投影本征方程及展开期望给出

$$
A\xi=-W\delta-PX\xi,\qquad
X=\bar B(\delta)+bI,\qquad b=-\psi^TV\xi\le t\ell/2,
$$

$$
u=2W^T\xi=(1+\ell^2)q-e(\xi),\quad e_r(\xi)=\xi^T\bar B_r\xi,
\quad a^Tu=0,\quad \|u\|_\infty\le U=h+(1+h)L^2 .
$$

## 3. 用逐行残差代替精确求逆

给第 $i$ 条键找一个实系数向量 $y_i$ 和 $z_i\perp\psi$，并验证

$$
\|y_i\|_1\le m_i,\quad \|z_i\|\le n_i,\quad
\|Az_i-Wy_i\|\le r_i,\qquad
\|2W^Tz_i-(\mathbf e_i-a_i\mathbf1/w)\|_\infty\le d_i .
$$

$\mathbf e_i$ 为坐标向量。第 6 节说明如何取得这些数。用 $2z_i^T$ 左乘第 2 节的方程，并用 $\mathbf1^T\delta=0$，得到

$$
\delta_i=-(1+\ell^2)y_i^Tq + \xi^T\bar B(y_i)\xi - 2z_i^TX\xi+\omega_i,\qquad
|\omega_i|\le 2r_i L+d_i T .
$$

于是

$$
|\delta_i+y_i^Tq|\le R_i=(1+h)m_iL^2+2(n_iT+r_i)L+d_iT .
\tag{1}
$$

还要估计 $\xi$ 在这些方向以外的部分。令 $v=\xi-\sum_i z_i u_i$，用下标 $\Sigma$ 表示各界对 42 行求和。由于 $a^Tu=0$，$\|2W^Tv\|_\infty\le U d_\Sigma$。又有

$$
Av=-W(\delta+\sum_i y_i u_i)-PX\xi-\sum_i(Az_i-Wy_i)u_i .
$$

对 $v$ 取内积，利用 $v\perp\psi$，得

$$
\gamma\|v\|^2\le (TL+U r_\Sigma)\|v\|+(T+U m_\Sigma)U d_\Sigma/2 .
\tag{2}
$$

记此二次式的非负大根上界为 $Z$，即 [refine.py](refine.py) 的 `deviation`。

**先筛掉其余键。** [solve.py](solve.py) 的 `other` 在 $a=J$ 处取 $T=T_0$，$h=\epsilon+\|C-\widehat C\|_\infty$ 的上界。按 $D_4$ 的八个操作生成每条键的轨道，并核对各轨道权重和 CSV 的值严格相同。唯一基态在对称操作下至多差一个符号，故每轨道只验一行即可将各界按重数求和。用 $L\leftarrow\min(L,Z+Un_\Sigma)$，再用

$$
|\delta_i|\le m_i\epsilon + |y_i^T(C-\widehat C)|+R_i
$$

的 42 项之和更新 $T$，两者只取更小的界。循环 20 次，结果见 [results.txt](results.txt)。三组分别只有 $(1,2)$、$(0,1)$、$(0,1)$ 的轨道尚可能达到后文的可行下界。

## 4. 在可行例子附近排除更大的偏差

对筛出的代表键 $i$，分别取 $s=\pm1$ 最大化 $s(a'_i-J_i)$。每个符号都有一个自己的中心 $a$，由 CSV 文件 [models.csv](models.csv) 的 `offset_times_1e44` 除以 $10^{44}$ 再加 $J$ 得到。只需考虑 $s\delta_i\ge0$ 的候选。相对于新中心取 $T=T_0+\|a-J\|_1$，$h=2\epsilon$。对更好的模型不必另假定局部性，前面的比较式对整个候选集合有效。

**用离边界的距离计入损失。** 每个中心另有两个键号 $f,j$。按键端点对的字典序从零编号。选择 $j$ 使 $a_j>0$，在全部 42 行取 $y_{lj}=0$，其中 $y_{lr}$ 表示 $y_l$ 的第 $r$ 个分量。让 $f$ 记录另一条约束特别弱的键，$a_f>0$。其余 40 条组成集合 $R$。对 $r\ne j$ 令 $p_r=\pm1$ 为 `face` 一栏，$p_j=0$。程序检查

$$
0\le\epsilon-p_r(C_r-\widehat C_r)\le\sigma\le2\cdot10^{-34}\quad(r\ne j),
\qquad s\,p_r y_{ir}<0\quad(r\in R).
$$

令 $d'_r=\epsilon-p_r(C'_r-\widehat C_r)\ge0$，$D$ 为 $\sum_{r\in R}|y_{ir}|d'_r$ 的上界，初值 $2\epsilon m_i$。由 $|q_r|\le \sigma+d'_r$，对任何非负权 $v_r$，

$$
\sum_{r\in R}v_r|q_r|
\le \sigma\sum_{r\in R}v_r+
D\max_{r\in R}\frac{v_r}{|y_{ir}|}
=:P_D(v).
$$

令 $F\ge |q_f|$，初值 $2\epsilon$。若 $s\,p_f y_{if}<0$，下文称作计入 $f$。将式 (1) 中的界或下文较紧的界记为 $R^*_i$，按 $-s y_{ir}q_r$ 的符号展开，得

$$
s\delta_i+\sum_{r\in R}|y_{ir}|d'_r+
\begin{cases}|y_{if}|d'_f & \text{计入 } f\\0 & \text{其余}\end{cases}
\le m_i\sigma+R^*_i+
\begin{cases}0 & \text{计入 } f\\ |y_{if}| F & \text{其余}.\end{cases}
\tag{3}
$$

记右侧为 $G$。因左侧各项非负，这同时更新增量上界和 $D$，若计入 $f$ 还可取 $F\le \sigma+G/|y_{if}|$。只有 $g=0,s=-1$ 未计入 $f$。

**沿最弱约束保留二次项。** 置

$$
v_l=y_{lf},\quad c_r=\sum_l|y_{lr}|,\quad
\zeta_r=z_r-(a_r/a_j)z_j,\quad
\lambda_r=n_r+|a_r/a_j|n_j,\quad
\zeta=\zeta_f,\quad N\ge\|\zeta\|.
$$

由 (1) 对所有行求和，又由 $a^Tu=0$ 可将 $\sum z_r u_r$ 换为 $\sum_{r\ne j}\zeta_r u_r$。用 (2) 和 $|u_r-q_r|\le(1+h)L^2$，有

$$
\|\delta+v q_f\|_1\le R_\Sigma+P_D(c)=:B,\qquad
\|\xi-\zeta q_f\|\le Z+P_D(\lambda)+\lambda_\Sigma(1+h)L^2=:Y .
$$

因此可以更新 $T\leftarrow\min(T,B+c_f F)$，$L\leftarrow\min(L,Y+NF)$。还可直接用第 3 节的恒等式，把 $\xi$ 替为 $\zeta q_f$，把 $\delta$ 替为 $-v q_f$，单独保留两项之和的系数绝对值

$$
K=\left|\zeta^T\bar B(y_i)\zeta+2z_i^T\bar B(v)\zeta\right| .
$$

第一项的替换误差至多 $m_i(L+NF)Y$。第二项先换 $\xi$ 再换 $\delta$，加回 $bI$ 的贡献，得到

$$
|\delta_i+y_i^Tq|\le
K F^2+m_i[(L+NF)Y+hL^2]+
2n_i[TY+BNF+T\min(h,L/2)L]+2r_iL+d_iT .
\tag{4}
$$

令 $R^*_i$ 为 (1) 和 (4) 两界的较小者。这里对所有未保留项都给了界，没有假设泰勒级数收敛。

**再用第 $j$ 条键。** 设 $l_r=\epsilon+C_r-\widehat C_r$，$u^+_r=\epsilon-C_r+\widehat C_r$。由 $-l_r\le q_r\le u^+_r$ 和 $0\le a^Tq\le Th$，

$$
-q_f\le\min(l_f,(a_j u^+_j+P_D(|a|))/a_f),\quad
q_f\le\min(u^+_f,(Th+a_j l_j+P_D(|a|))/a_f).
$$

当 $g=0,s=1$ 时，$i=3$ 为 $(1,2)$，$f=14$ 为 $(4,8)$，$j=25$ 为 $(7,11)$。左右镜像保持目标和误差盒，且交换 $f,j$。只考虑 $C'_f\le C'_j$ 即可。代入 $a^Tq\le Th$ 得

$$
q_f\le \frac{Th+P_D(|a|)+a_j(C_j-C_f)}{a_f+a_j}.
$$

取两方向上界的最大者更新 $F$，并用 $F\le h$。各项只取已得上界的较小值，最多做 32 轮。初始式 (3) 左侧至多 $T+2\epsilon m_i$。迭代次数只影响紧度。程序最后把增量上界加到 $s(a_i-J_i)$，后者自身就是可行下界。

三组正向下界均超过负向和另外七类键的上界。下节只需考虑 $s=1$。

## 5. 为什么有且仅有八个归一极值模型

先固定一条代表键。第 4 节的最终 $T,L$ 只用于 $s\delta_i\ge0$ 的候选，且在 $g=0$ 时先按 $C'_f\le C'_j$ 排序。未排序的另一个镜像解不要求在相同的小球内。任一达到正向极值的 $a'$ 均在中心 $a$ 的 $T$ 球内，其态与 $\psi$ 之差至多 $L$，因为 $2\sin(\theta/2)\le \tan\theta$。因此 $j$ 的两面都有严格余量，程序用 $\epsilon-|C_j-\widehat C_j|-L$ 的下界验证。$g=0$ 时还检验 $C_f+2L<C_j$，保证排序严格。

现在用 $a'$ 取代 $a$ 作为比较式中心。保持 $y_l$，将原 $z_l$ 再投影到新基态的正交补。新能隙至少 $\gamma-T$。$A$ 改变的范数至多 $T$，$W$ 每列改变的范数至多 $2L$，因为该列等于中心化后的算符乘基态，均值差也至多 $L$。新 $A,W^T$ 均消去新基态，故投影不增加以下残差界。

$$
r'_l=r_l+T n_l+2m_l L,\qquad
d'_l=d_l+4n_l L+T/w.
$$

本节 $d'_l$ 仅指新残差，与上一节离边界的距离分开使用。比较 $a'$ 与另一个这样的极值模型，或与归一超平面上足够近的任意权重。记两者之差为 $\Delta$，均值之差为 $\Delta C$，$\tau=\|\Delta\|_1\le 2T$。不要求后者也通过 CSV 检验。此处 $\tau\le2T<\gamma-T$，两基态不正交。若正交，后一个态在前一个模型中的能量超额至少 $\gamma-T$，但由两次变分界至多 $\tau$。投影到 $a'$ 基态的正交补，第 2 节的方程给出两态夹角的正切至多 $\tau/(2G_0)$，其中 $G_0=\gamma-3T>0$。具体地，$W'\Delta$ 是 $H(\Delta)$ 乘以新基态再投影，范数至多 $\tau/2$，另一个含角度的项吸收到左侧即可。在式 (1) 中取 $h=1$，得到

$$
|\Delta_l+y_l^T\Delta C|\le k_l\tau,\qquad
k_l=d'_l+\frac{r'_l}{G_0}+2T\left(\frac{m_l}{2G_0^2}+\frac{n_l}{G_0}\right).
$$

[refine.py](refine.py) 的 `unique` 验证

$$
k_\Sigma<1,\qquad
\max_{r\ne j}\frac{k_i c_r}{(1-k_\Sigma)|y_{ir}|}<1 .
\tag{5}
$$

1. 因全部 $y_{lj}=0$，求和得 $(1-k_\Sigma)\tau\le\sum_{r\ne j}c_r|\Delta C_r|$。所以两个极值模型若其余 41 项均值相同，权重就相同。
2. 同一不等式对任意小的归一扰动成立，取微分知这 41 项对 41 个独立权重的雅可比无核。可微性只需简单本征值。对本征方程与单位长度约束应用隐函数定理即可，因为在正交补上 $H-EI$ 可逆，而平行方向固定归一及能量。故由逆函数定理，41 项均值可作局部坐标。
3. 只改变一个坐标 $r\ne j$，得 $|\Delta_i+y_{ir}\Delta C_r|\le k_i c_r|\Delta C_r|/(1-k_\Sigma)$。由 (5)，权重 $i$ 随该坐标严格沿 $-\operatorname{sign}(y_{ir})=p_r$ 方向增加。若还没到该面，可微调此均值，保持另 40 个坐标固定，余下第 $j$ 项由连续性仍合格，严格的镜像排序也保持。微调只受归一超平面和读数约束，$T_0$ 与 $T$ 球是上述推论，不给可行域另加约束。这与极大矛盾。故恰有 41 项取到指定面。

结合存在性，固定代表键和排序后极值模型唯一。$g=0$ 时撤掉排序产生两个不同的镜像解，另两组不用排序。并且

$$
(a_i-J_i)-\max_{l\ne i}|a_l-J_l|-T>0
$$

由 `lead` 验证，因为目标键和任意另一键的改变量绝对值之和至多 $T$，故极值模型里最大偏差键本身也唯一。不同目标键的解不会重复。乘轨道大小分别得 $2\times4,1\times8,1\times8$，都是按给定格点标号计的八个模型。

## 6. 怎样复核向量和误差

**试探基态。** [line.py](line.py) 用 [witness.py](../qsl-open-audit/witness.py) 的 `swaps`、`apply` 在八个向上自旋的集合基中计算。$S=10^{44}$，$a_*=Sa$ 为整数，记 $D(p)=\sum_r p_r(I-P_r)$。有 $4SH(a)=(\sum_r a_{*r})I-2D(a_*)$。取非零整数向量 $v$，$n=v^Tv$，$v_0=v/\sqrt n$，$p_r=v^TP_rv$。其第 $r$ 项均值为 $C^0_r=(2p_r-n)/(4n)$。程序以整数算瑞利商 $\rho$、方差 $\nu$，取

$$
\gamma\le c-\|a-J\|_1/2-\rho,\quad \eta=10^{-42},\qquad
\nu < \eta^2\gamma_{\rm raw}^2,\quad \nu < \eta\gamma_{\rm raw}.
$$

这里 $\gamma_{\rm raw}$ 是第一式未舍入的右端，严格为正，程序用其向下取整值作能隙下界 $\gamma$。从第二态起相对 $\rho$ 的距离至少 $\gamma_{\rm raw}$，故试探态与真基态夹角正弦小于 $\eta$。又在谱分解里 $(H-EI)(H-(\rho+\gamma_{\rm raw})I)$ 非负，取期望得 $0\le\rho-E\le\nu/\gamma_{\rm raw}<\eta$。故 $\|v_0-\psi\|\le2\eta$，$|C^0_r-C_r|\le\eta$。凡用到均值的地方均带上这项误差，包括第 4 节的单边余量和镜像排序。

**生成方向。** 浮点只提议整数。设 $X_0\approx A^+W$，其中上标 $+$ 指正交补上的逆，令 $M\approx 2W^TX_0$（对称化）。试用 $(M+\mathbf1\mathbf1^T)^{-1}-aa^T/w^2$ 的第 $i$ 行作为 $y_i^T$，减去 $a^T$ 的倍数令第 $j$ 项为零。再用 $X_0y_i$ 提议 $z_i$。动机是微分本征方程得到均值的响应矩阵 $-2W^TA^+W$，而 $a$ 是其零方向。整个证明只依赖第 3 节两条残差通过，未要求浮点逆正确。`--propose` 沿这些方向迭代，使规定的 41 项距边界约 $10^{-34}$。采用已经存好的模型时不用重复这一步。

**逐行残差。** [cert.py](cert.py) 的 `step` 取 $y_i=y_*/10^{38}$，整数向量 $z_*$ 表示 $z_0=z_*/\sqrt n$。先用 $W_0$ 表示以 $v_0,C^0$ 代替 $\psi,C$ 得到的矩阵。程序用整数算

$$
(H-\rho I)z_0-W_0y_i,\qquad
2W_0^Tz_0-\mathbf e_i+a_i\mathbf1/w .
$$

如第一项，令 $G=10^{38}$，$u=v^TD(a_*)v$，$m=n\sum y_{*r}-y_*^Tp$，同乘 $2GSn^{3/2}$ 后得到

$$
G[uz_*-nD(a_*)z_*]-S[mv-nD(y_*)v].
$$

第二项中 $2(W_0^Tz_0)_r=(n v^TP_r z_* -p_r v^Tz_*)/n^2$。程序可以先用浮点修正整数再复算。取 $n_i\ge\|z_0\|$，$m_i=\|y_i\|_1$。将两条试算残差的二范数和最大范数分别加 $\eta(n_i+3m_i)$ 和 $6\eta n_i$ 即得 $r_i,d_i$ 的界，因为 $W$ 的列误差至多 $3\eta$。真正使用 $z_i=Pz_0$，投影不改变 $Az_0,W^T z_0$。程序另算

$$
\|z_i-z_0\|\le |v^Tz_*|/n+2\eta n_i=:b_i .
$$

**二次系数。** `second` 用未投影向量算式 (4) 所需 $K$，两项加完才取绝对值。设未投影的 $\zeta$ 范数上界为 $N$，投影改变量上界为 $b_\zeta=b_f+|a_f/a_j|b_j$。使用试探均值，并把 $z_i,\zeta$ 换为未投影向量时，逐项替换的总补偿为

$$
m_i(2Nb_\zeta+\eta N^2)
+2\|v\|_1(b_i N+n_i b_\zeta+\eta n_iN),
$$

这里 $v_l=y_{lf}$。所有上界用有理数，平方根用整数平方根后向上补一单位，常规中间量向上取至 $10^{-52}$，能隙向下取。输出区间左端向下、右端向上。浮点迭代若不满足精度条件则终止报错。

## 7. 独立路径复查可行性与有限位模型

[cross.py](cross.py) 不调用本目录的其他程序或上条记录的程序，仍使用第 1 节的第二能量阈值。用 16 位二进制字中恰有八位为一的所有状态，按整数递增排列。两个相应比特不同就同时翻转，用此规则生成每个 $P_r$ 在全部 12870 个状态上的下标。令模型权重等于整数 $b_r$ 除以尺度 $D$，直接算 $K=4DH=\sum_r b_r(2P_r-I)$ 的作用。另用 MINRES 修正整数试探向量。记 $N=v^Tv$，$E_K=v^TKv$，$\rho=E_K/(4DN)$，$c_*=c-\|b/D-J\|_1/2$。要求 $\rho<c_*$，并验证

$$
\|E_K v-NKv\|^2 < (4DN\cdot 10^{-39}(c_*-\rho))^2 N .
$$

与第 6 节相同，逐键真均值与直接求出的 $v^TP_rv/(2N)-1/4$ 相差小于 $10^{-39}$。程序要求每个合格或超差判定离阈值都更远。`margin` 是 $\epsilon$ 减 42 项最大绝对误差的下界。

[portable.csv](portable.csv) 的 `integer_coefficient` 可直接乘 $B_r$。这些整数均小于 $2^{53}$（绝对值），用 binary64 可以精确表示。$D=20\cdot2^{40}$，同除 $2^{40}$ 也仍可精确表示，所得能量是上述归一单位的 20 倍。归一偏差按整数除以 $D$ 后与 $J$ 比较。

具体地，取正向模型，把 $a-J$ 乘 $9999/10000$，再乘 $D$。全部向下取整后，按小数部分从大到小各加一，直到总和为零（相等时端点字典序在先）。最后加整数 $DJ$。对照只去掉 $9999/10000$ 这一步。两个版本的实际均值都按本节方法重新计算。正向模型的已证上界与其第 $i$ 项偏差相差小于 $3\cdot10^{-30}$，用后者加这段误差作分母，即得短表保留的比例下界。
