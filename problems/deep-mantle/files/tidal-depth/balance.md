# 补回界面功以后，还要指定什么

[研究记录](../../entries/tidal-depth.md) · [反例](slip-interface.md) · [计算顺序](README.md) · [输出](slip-results.txt)

dainuofei 使用 OpenAI Codex (GPT-6) 编写，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。本页给出固定区域上的一组构造。界面压力与滑移的处理参考 [Al-Attar 等的变分推导及 de Hoop 等的分部积分](sources.md)。下面的平衡剖面、储能函数及数值对照由本文选取。

## 1　能量空间上有界的引力项

沿用[反例](slip-interface.md)的 $F,S,a,b$。$\Sigma=\partial F$，$n$ 从液体指向固体。$u_n,v_n$ 是共同法向位移。为简洁，以下对实场写公式，复场对检验量取共轭。令 $p_g=\nabla\phi|_F$。对光滑场在液区分部积分，

$$
\int_F\rho F_\phi(u,v)\,dV
=\int_\Sigma\rho_f v_n(u_F\cdot p_g)\,dS
-\int_F(2\rho D_v+v\cdot\nabla\rho)(u\cdot p_g)\,dV.
$$

交换 $u,v$ 并对称化。仅把面上的位移换成固侧值，得到

$$
\begin{aligned}
{\cal G}^{\,b}_\phi(u,v)
={}&{\cal G}^S_\phi(u,v)\\
&-\frac12\int_F\big[(2\rho D_v+v\cdot\nabla\rho)(u\cdot p_g)
 +(2\rho D_u+u\cdot\nabla\rho)(v\cdot p_g)\big]\,dV\\
&+\frac12\int_\Sigma\rho_f\big[v_n(u_S\cdot p_g)+u_n(v_S\cdot p_g)\big]\,dS .
\end{aligned}
$$

假定液区密度有界且一阶弱导数有界，固体各层密度有界，势逐层有界至二阶导数并有单侧梯度迹。液区只需位移和散度的 $L^2$ 乘积，固区至多一阶导数，边界两侧法向值都可用固体 $H^1$ 的迹控制。故

$$
|{\cal G}^{\,b}_\phi(u,v)|\le C\|u\|_X\|v\|_X,\qquad
\|u\|_X=\|u_S\|_{H^1}+\|u_F\|_{H(\mathrm{div})}.
$$

球对称时 $\nabla_\Sigma\phi=0$，两式对逐片光滑场一致。非球对称时差别恰在两处滑移面。记 $c=s(s+1),\ j=\ell(\ell+1)$，$\alpha=(6+c-j)/2,\ \beta=(j+c-6)/2$。正演和伴随的径、切向系数分别记为 $(u,v)$、$(U,V)$。对静态势更新 $Q_sY_{st}$，带负号的配对 $-\delta{\cal A}$ 去掉角因子后的增量为

$$
\Delta K=\frac12\sum_{x=a,b}\sigma_x x\rho_f(x)Q_s(x)
[\alpha(v_F-v_S)U+\beta(V_F-V_S)u]_x,\qquad
\sigma_a=-1,\quad\sigma_b=+1 .
$$

[interface.py](interface.py) 的 `bounded` 直接用液体体项与固侧迹计算，另用原式加跳项核对。两个网格各 200 行，含下文的液核反馈和无反馈两种情况，最大绝对差小于 $10^{-15}$。在两处界面、$(s,\ell)=(2,2),(6,8)$ 放缩窄试场，最后一次支撑宽度缩为四分之一时，原式的功除以范数约加倍，替换后约减半。内外核界面端项较小，较宽试场上体积分仍很显著。

[slip_test.py](slip_test.py) 的 `control` 仅从原载荷删去液侧切向端项，相当于把增量中的固侧切向值也置零。`solid trace` 才是上式。两者也都不同于完全冻结静态势。

## 2　为什么出现固侧迹

从一个明确的弹性选择出发。取当前平衡位置为参考，初始应力 $T=-pI+\tau$。这里 $p$ 在固体内是指定的标量，$\tau$ 是剩余应力，无须无迹。要求

$$
\operatorname{div}T=\rho\nabla\Phi,\qquad
\tau|_F=0,\quad \tau_S n=0,\quad p_S=p_F\ \text{于}\ \Sigma .
$$

自由表面取 $p=0,\ \tau n=0$，固固界面两侧位移、$p$ 和牵引连续。以下构造的 $\tau$ 没有径向列。考察局部储能函数，记变形梯度为 $F_d$，$J_d=\det F_d$，$E=(F_d^\top F_d-I)/2$，

$$
{\cal W}=-p(J_d-1)+\frac\kappa2(J_d-1)^2+\mu|\operatorname{dev}E|^2+\tau:E .
$$

液区取 $\mu=0$。这一选择使单位变形处的一阶应力等于 $T$，并明确了应力改变时增量弹性如何改变。在单位形变处取二阶变分，除通常体积项和剪切项外，还有

$$
p[\operatorname{tr}(AB)-D_uD_v]+\tau:(A^\top B),
\qquad A_{ij}=\partial_j u_i,\quad B_{ij}=\partial_j v_i .
$$

令 $C(u,v)=[Av+Bu-vD_u-uD_v]/2$。第一项为 $p\,\operatorname{div}C$。分部积分后用 $\nabla p=\operatorname{div}\tau-\rho\nabla\Phi$，再加平衡势 Hessian 项 $\rho v\cdot(\nabla^2\Phi)u$，体内得到

$$
{\cal G}_\Phi(u,v)+\int_S[\tau:(A^\top B)-(\operatorname{div}\tau)\cdot C]\,dV .
$$

还要合并边界功。先取 $v=u$，令 $d=u_F-u_S$ 为切向滑移，$\mathrm{II}(d,d)=d\cdot(\nabla_d n)$。同一界面在两侧的材料标签沿面相对移动，写作 $\varphi_F(x,t)=\varphi_S(\chi(x,t),t)$，$\chi(x,0)=x$，$\dot\chi=d$。对约束求两次导数并取法向，得

$$
n\cdot(\ddot\varphi_F-\ddot\varphi_S)
=2n\cdot A_S d-\mathrm{II}(d,d).
$$

这里 $t$ 是取变分的参数。静力平衡消去体内二阶路径项，界面牵引留下 $-p$ 乘上式。将它加到刚才分部积分的 $p\,n\cdot(C_F-C_S)$，曲率项相消，合为 $-p\,\operatorname{div}_\Sigma(u_n d)$。闭合界面积分后用 $\nabla_\Sigma p=-\rho_f\nabla_\Sigma\Phi$ 得

$$
-\int_\Sigma \rho_f u_n\, d\cdot\nabla_\Sigma\Phi\,dS .
$$

极化得到第 1 节的固侧替换。于是本构给出的总变化在原引力体积分之外包含两部分，分别是界面功和固体剩余应力项。球对称起点 $\tau=0$。若只换迹但保留分层液核密度不变，虽然配对有界，通常还不满足静力平衡。

## 3　固定球面上的一阶平衡

### 液体与引力联立

对非零结构次数，液体静力平衡先给出 $\delta p=-\rho_f Q_sY_{st}$，径向方程再给出 $\delta\rho_f=(\rho_f'/g)Q_sY_{st}$，这里是绝对密度导数。于是

$$
Q_s''+2Q_s'/r-s(s+1)Q_s/r^2=3(\rho_f'/g)Q_s .
$$

内核无密度源。界面固定，无面密度源，$Q_s,Q_s'$ 连续。记地幔单独产生的势为 $Q_m$。内核正则、外核诱导的势在外侧衰减，给出

$$
aQ_s'(a)=sQ_s(a),\qquad
bQ_s'(b)+(s+1)Q_s(b)=(2s+1)Q_m(b).
$$

[interface.py](interface.py) 先解常微分方程，再把诱导密度与地幔源一起代入全域 Green 积分。两套网格、结构次数 2–8、十个高度下，液区 $Q_s,Q_s'$ 与积分式最大绝对差小于 $2\times10^{-13}$。更新 $\Phi$ 之外还加上显式液核密度变化。`fluid-K` 固定液体 $\kappa$，`fluid-Vb` 令 $\delta\kappa/\kappa=\delta\rho_f/\rho_f$。两者均暂略固体剩余应力。

### 固体如何支撑

仅考虑 $s\ge2$，令 $Y=Y_{st}$，$I_t=I-\hat r\hat r^\top$，$H^0Y=\nabla_\Omega^2Y+(c/2)Y I_t$。记固体绝对密度导数为 $d_sY$。取 $\delta p=-R(r)Y$，即 $R$ 为径向正应力系数。定义

$$
\begin{aligned}
A_r&=g d_s+\rho Q_s'-R',\qquad A_t=\rho Q_s-R,\\
M&=-rA_r/2,\qquad N=(M-A_t)/(c/2-1),\\
\delta\tau&=M Y I_t+N H^0Y,\qquad
\delta T=R Y I+\delta\tau .
\end{aligned}
$$

球面上 $\operatorname{div}_\Omega H^0Y=(1-c/2)\nabla_\Omega Y$。于是 $\operatorname{div}\delta\tau=A_rY\hat r+(A_t/r)\nabla_\Omega Y$，加上 $\nabla(RY)$ 恰为 $\delta\rho\nabla\Phi+\rho\nabla\delta\Phi$。仅有切向块的应力可以跨球面跳变而不产生牵引跳。选

$$
R(r)=
\begin{cases}
\rho_f(a^+)Q_s(a)(r/a)^s,&0\le r\le a,\\
\rho_f(b^-)Q_s(b)[(1-r)/(1-b)]^k,&b\le r\le1 .
\end{cases}
$$

$k=1,2$ 分别记为 `stress-1`、`stress-2`。二者都与液体压力匹配，表面牵引增量为零。均固定液体 $\kappa$，地幔仅在指定壳内令 $\delta\kappa/\kappa=\delta\mu/\mu=\delta\rho/\rho$。这里的“固定波速”指用模量与密度比参数化。加入初应力后没有保证真实增量波速张量不变。

**逐区的平衡检查。** [balance.py](balance.py) 的 `check_tractions` 另作一次弱式积分。用 $W Y\hat r+w\nabla_\Omega Y$ 检验每个区域，不同区域的端值彼此独立。在液体置 $R=\rho_f Q_s,M=N=0$，记 $d$ 为该域的绝对密度导数。对模平方积分为 1 的谐波，检验等式为

$$
\begin{aligned}
\int_{r_1}^{r_2} r^2\Big[
 R W'+\frac{(R+M)(2W-cw)+Nc(c/2-1)w}r
 +(dg+\rho Q_s')W+\frac{c\rho Q_s w}r\Big]\,dr
=[r^2 R W]_{r_1}^{r_2}.
\end{aligned}
$$

程序用角向导数直接积分收缩系数，再逐个检查全部径向二次元自由度。9 km 薄壳、10 km 网格、次数 2–8、每次取零阶和最高阶、两种应力、三个区域，共 84 组。最大绝对残差约 $4.12\times10^{-17}$，故意略去右侧牵引后约为 $2.43\times10^{-4}$。检查只涉及受迫平衡，不限制应力的唯一性。

## 4　单个轴对称源的有限扰动检验

还可以问，第 3 节的液体源是否来自某个附近的静态模型。给出一种选择，限于本次固定几何。用球对称液体的单调势定义函数 $F_0(\Phi_0(r))=\rho_f(r)$，两侧稍作光滑延拓。令扰动后 $\rho_F=F_0(\Phi)$，液体压力由 $dp/d\Phi=-F_0$ 积分，积分常数不变。这是给一族参考态规定静态分层，动力学中的绝热体积模量另行指定。

设 $\phi_m$ 为单位地幔密度扰动的势，$\psi=\Phi-\Phi_0$。在液核求

$$
\psi(x)=\varepsilon\phi_m(x)
-\frac{3}{4\pi}\int_F
\frac{F_0(\Phi_0(y)+\psi(y))-F_0(\Phi_0(y))}{|x-y|}\,dV_y .
$$

对这里的 PREM 多项式，$g(r)\ge \rho_f(b^-)r$，因为内球的平均密度不低于外核顶密度。于是

$$
|F_0'|=\frac{|\rho_f'|}g\le
\frac{1.2638/r+7.2852+16.5843r}{5.515\,\rho_f(b^-)}<1.89 .
$$

右边的凸函数在两个端点取较大者即可。延拓可在足够小的邻域保持斜率小于 1.90。球壳积分给出最大范数下的收缩因子不超过 $1.90\times3(b^2-a^2)/2<0.746$。小 $\varepsilon$ 时可取映入自身的小球，逐次迭代得局部唯一的静态势。减去零阶式、除以 $\varepsilon$，用连续导数与同一收缩界即得第 3 节的液体线性响应。这个估计只对静态势成立。

对 $Y_{20}$ 还可说明固体应力如何延续。设扰动后总径向应力为 $R_0(r,\theta)$，在球对称初值 $-p_0(r)$ 上加相邻液面实际法向应力差乘第 3 节相应的径向因子（内核取 $s=2$）。令总切向主应力为 $T_0+Z,T_0-Z$，径向剪切为零。若各层逐片光滑，则

$$
T_0=R_0+\frac r2(\partial_r R_0-\rho\partial_r\Phi),\qquad
\partial_\theta(\sin^2\theta\,Z)
=\sin^2\theta(\rho\partial_\theta\Phi-\partial_\theta T_0)
$$

正好是轴对称应力平衡。由北极积分，南北镜面对称使全程积分为零，故两极都可以取正则值。线性化后给出第 3 节的 $s=2$ 选择。这个构造允许在参考态之间改变材料参数和初应力，未要求由同一个无应力构型弹性变形而来。未把它推广成任意非轴对称有限扰动的平衡解。

[balance.py](balance.py) 的 `static_check` 只对液体势做了有限扰动迭代。在外核用 28 或 56 个 Gauss 半径点、16 个余纬点，保留 0 到 10 的偶数次 Legendre 项。用背景势的原函数反解 $F_0$，对两种符号的 $0.06,0.03,0.015$ 做中心差分。各格点势和密度导数同径向解的绝对差均小于 $10^{-12}$。偶次非线性改变量除以 $\varepsilon^2$ 后，零次与四次势系数的最大绝对值约为 $4.54\times10^{-9}$ 与 $4.28\times10^{-10}$。这些数检查了程序中的小扰动极限，没有计算完整三维非线性潮汐。

## 5　两种功的计算怎样对应

- [interface.py](interface.py) 用第 1 节的有界积分和第 2 节的剩余应力项。`stress_work` 把固体积分缩并为径向式。为便于重算，记 $H=(6+j-c)/2$，正演与检验角因子为 $Y_1,Y_2$（后者已共轭），结构因子为 $Y$，$J=\int YY_1Y_2$。下表给出与 $H^0Y$ 双缩并再积分后应乘 $J$ 的系数。前三项由球面分部积分及单位球面曲率得到。最后一项利用两个无迹对称二阶矩阵的对称乘积在二维里正比于单位阵。

| 被缩并项 | 系数 |
|---|---|
| $\nabla_\Omega Y_1\otimes\nabla_\Omega Y_2$ | $(6\beta+j\alpha)/2$ |
| $Y_1\nabla_\Omega^2Y_2$ | $b_2=\beta(\beta-1)-cj/2$ |
| $Y_2\nabla_\Omega^2Y_1$ | $b_3=\alpha(\alpha-1)-3c$ |
| $(\nabla_\Omega^2Y_1)(\nabla_\Omega^2Y_2)$ | $-(6b_2+jb_3)/2$ |

- [balance.py](balance.py) 的 `angular_work` 直接做三维梯度和 Hessian 双缩并，36 点 Gauss 余纬积分，经度指数恰相消。它保留 $p[\operatorname{tr}(AB)-D_u D_v]$、平衡势 Hessian、剩余应力和曲率牵引，未先分部积分。这里的界面矩阵在 $(U,V_S,V_F)$ 上为 $\sigma_x x \rho_f Q_s HJ(da^\top+ad^\top-dd^\top)$，其中 $d=(0,-1,1)^\top$，$a=(1,-1,0)^\top$。这是正的 $\delta{\cal A}$ 中的项，求右端时再取负。
- 两种计算都使用相同背景、静态势和应力剖面。对 9 km 薄壳、$s=2,\ldots,8$、所有保留的 $\ell$，取 $t=-2$ 及 $\min(s,\ell-2)$，重复的阶只算一次。两种应力共 78 个配对，最大绝对差小于 $10^{-15}$。这项检查能发现缩并、符号和界面功的差别。
- 对 $(s,t)=(2,0)$、$(\ell,m)=(2,2)$ 另以压力写法组装导数矩阵，复用 [slip_test.py](slip_test.py) 的球对称因子分解，直接求一阶位移。三网格两种应力下与分部积分伴随结果最大差约 $6.1\times10^{-12}$。10 km 网格还对单通道仿射矩阵 $A_0\pm t\,\delta A$ 的解做中心差分，$t=0.04,0.02,0.01$，与直接导数最大相差约 $2.6\times10^{-10}$。该差分不包括高阶通道反馈，也没有重新求非球对称动态背景。

### 数值对照

同为单位分数 $Y_{20}$ 导数，地幔薄壳固定两种模量与密度之比。表面列由伴随配对算出，范数列来自 10 km 一阶直接解。横线表示未做该直接解。

| 方案 | 最大单元 10 km 的表面 $\delta U$ | 2.5 km 的表面 $\delta U$ | 液区 $H(\mathrm{div})$ |
|---|---:|---:|---:|
| 原体积分 | −0.00044649485 | −0.00044649549 | 0.110446 |
| 固侧迹 | −0.00043603906 | −0.00043603906 | 0.00057456 |
| 再补液核，固定 $\kappa$ | −0.00043710044 | −0.00043710044 | — |
| 再补液核，固定 $V_b$ | −0.00043700613 | −0.00043700613 | — |
| 液核固定 $\kappa$，加应力 1 | −0.00056495376 | −0.00056495376 | 0.00021301 |
| 液核固定 $\kappa$，加应力 2 | −0.00057295678 | −0.00057295678 | 0.00021183 |

对[同一组分区模板](conditional.md)另算了 10 km 网格的全球复场。以下为比较两配对得到的**差场**均方根除以原场均方根，已去输出一次。没有调整波速图。

| 相对体积分延拓的改变 | 非洲 | 太平洋 | 两区同幅 |
|---|---:|---:|---:|
| 固侧迹 | 4.91% | 3.26% | 3.54% |
| 固侧迹和液核平衡，固定 $\kappa$ | 4.88% | 3.19% | 3.44% |
| 再加应力 1 | 31.69% | 30.87% | 29.88% |
| 再加应力 2 | 34.55% | 34.02% | 32.81% |

选择能支撑同一静态密度的不同应力，或改变储能函数，均可能改变响应。上表只展示指定选择的敏感性。未估计潮频与自由模态的距离、连续动力算子的稳定裕量或地形形状导数。没有把旧配对的速度区间或站点预测移用到任何新配对。

## 6　换一种径向算法，差别落在哪里

[radial.py](radial.py) 用 $\log r$ 作自变量，直接积分球对称一阶系统。液体切向位移由动量方程代数消去，不给它设置独立节点。记 $j=\ell(\ell+1)$，$\lambda_e=\kappa-2\mu/3$，上点表示对 $\log r$ 求导。状态为 $(U,P,t,f,V,s_t)$，其中 $t,s_t$ 是乘以 $r$ 的径向和切向牵引，$f=r(P'+3\rho U)$。令 $d=rD$。由[球对称弱式](README.md)逐层分部积分得

$$
\begin{aligned}
\dot U&=[t-\lambda_e(2U-jV)]/(\lambda_e+2\mu),\qquad d=\dot U+2U-jV,\\
\dot P&=f-3r\rho U,\qquad \dot f=-f+j(P+3r\rho V),\\
\dot t&=2\lambda_e d-t+js_t+2\mu(2U-jV)
       +r\rho[(-4g-r\omega^2)U+jgV+f],\\
\dot V&=s_t/\mu+V-U,\\
\dot s_t&=-2s_t-\lambda_e d+2\mu[(j-1)V-U]+r\rho(gU+P-r\omega^2 V).
\end{aligned}
$$

液体去掉末两式，取 $s_t=0$，$V=[r\rho(gU+P)-t]/(r^2\rho\omega^2)$。零次全域去掉末两式，取 $V=s_t=0$。流固界面前四个状态连续、固体切向牵引为零。每一小段将右端在 Gauss 点插值并积分，解出段内状态相对左端的线性映射，再联立各段的衔接与边界条件。以小球截断中心，非零次在截断面取 $U=V=P=0$，零次取 $U=f=0$。这只是近似中心条件。

两次计算的截断半径分别为 2、0.5 km，共 50、58 段，每段 8、12 个 Gauss 点。按地幔多项式直接积分静态壳源。所有区域的引力项均分部积分，保留各段两端的单侧值，分别使用液、固两套迹。参考多项式、显式密度和模量缩并、液核静态反馈常微分方程及应力缩并与前面共用。更换的是球对称动力求解器和静态引力积分方法。

[原始输出](slip-results.txt)中 `last column` 是附加项，即原式或固侧式的引力核，在其他方案中还含所列的液核反馈和应力项。`total` 再加地幔的 $D+S+K$。下表比较附加项在 200 行中的最大绝对差，不含角积分和幅度换算。

| 算法 | 原体积分 | 固侧迹 | 固侧和液体平衡，固定 $\kappa$ | 再加应力 1 | 再加应力 2 |
|---|---:|---:|---:|---:|---:|
| 两套配点 | 7.61e−12 | 8.74e−13 | 1.16e−12 | 1.38e−12 | 1.28e−12 |
| 10 km 二次元与细配点 | 5.14e−7 | 3.56e−12 | 2.10e−12 | 3.74e−12 | 3.79e−12 |
| 2.5 km 二次元与细配点 | 3.20e−8 | 7.07e−12 | 3.86e−12 | 3.82e−12 | 3.86e−12 |

原式对离散方法更敏感。换成固侧迹后，两种算法的差已经很小，网格细化没有使每一列都继续减小。这些差值用于检查计算，不能当作连续误差界。细配点法还用球对称的固侧场预测[两种端点规则的读数差](slip-interface.md)。它没有求原式的一阶液体位移。
