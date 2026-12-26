# 由 Woodhouse 耦合矩阵到固定波速的密度核

dainuofei · OpenAI Codex (GPT-6) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

这里用统一记号写出实现，给出从文献到程序的对应关系。原始计算笔记见 [basis.md](basis.md) 和 [extension.txt](extension.txt)。第 1–5 节对应封存前的计算，第 6–9 节为读过已有结果后的诊断。

## 1　求导对象

令 $x=r/R_\oplus$，$R_\oplus=6371$ km，$h=6371x-3480$ km。密度单位 $\rho_*=5515$ kg/m³，时间单位 $(\pi G\rho_*)^{-1/2}$，$G=6.6723\times10^{-11}$ SI。以下密度、模量、位移、位势、角频率 $\omega$ 等均按这套单位无量纲化，Poisson 方程的常数为 $p=4$。另用 $\nu$ 表示以 μHz 计的循环频率，$\omega=2\pi\,10^{-6}\nu/\sqrt{\pi G\rho_*}$。撇号表示对 $x$ 求导。

取球谐正交归一，本征位移 $\mathbf u=UY_{\ell m}\hat r+V\nabla_1Y_{\ell m}$，$\nabla_1$ 在单位球面上。动位势为 $P Y_{\ell m}$。结构扰动为 $\delta\ln\rho=a(x)Y_s^t$，相应的**静**位势为 $\Psi Y_s^t$，取 $\Phi_0'=g>0$ 的约定。分裂系数对这个球谐分量的一阶响应是

$$
\delta c_{st}=\int K_{\rho,s}(h)a(x)\,dh .
$$

矩阵元另乘 $\int Y_{\ell m'}^*Y_s^tY_{\ell m}\,d\Omega$。球对称增密时直接令角向函数为常数 1。若写成 $Y_0^0$，其系数须乘 $\sqrt{4\pi}$，和 Gaunt 因子抵消。$s=2$ 的正核表示正结构系数增大相应的分裂系数，具体单条谱线还要做角投影。

主计算固定所有界面和液体材料，改变指定固体层的密度、保持 1 s 参考波速、各向异性参数 $\eta$、品质因子及各半径。因而相同频率下体积模量、剪切模量或五个 Love 参数**全按密度同比例变**。扰动区域取 $0<h<d$。密度增量是当地参考密度的同一分数，故每立方米增加的千克数随深度而变。允许重力场在全地球改变。下文的“静水”包括初应力和引力项，未引入独立的固体偏应力变化。单独改变固体密度的这种偏导一般不满足三维液体平衡，见第 5 节。

## 2　球对称本征问题和频散

参考 Dziewonski 与 Anderson 的 [PREM，表 I、式 (3)、附录 A](https://lweb.cfa.harvard.edu/~lzeng/papers/PREM.pdf)，以及 Masters、Woodhouse、Gilbert 的 CIG Mineos [模型和单位](https://github.com/geodynamics/mineos/blob/26f842dbe95b0c27d5e77146d415268db1239913/minos_bran.f#L384-L521)、[外核传播](https://github.com/geodynamics/mineos/blob/26f842dbe95b0c27d5e77146d415268db1239913/minos_bran.f#L2580-L2608)、[固体传播](https://github.com/geodynamics/mineos/blob/26f842dbe95b0c27d5e77146d415268db1239913/minos_bran.f#L2730-L2782) 和 [本征函数输出](https://github.com/geodynamics/mineos/blob/26f842dbe95b0c27d5e77146d415268db1239913/minos_bran.f#L1155-L1235)。这里只对照物理变量和方程。`waves.py` 用下列变量自写边值求解器，未调用 Mineos。

参考卡保留径向横向各向同性和 3 km 水层。令 $J=\ell(\ell+1)$，$A,C,L,N$ 分别为密度乘水平 P、竖直 P、竖直 S、水平 S 速度平方，$F=\eta(A-2L)$。先在卡片节点上形成模量，再分段三次样条插值密度和模量。重复半径处分开，两端斜率用各侧三点二次拟合，只有两点则线性。用局部 Voigt 组合

$$
\kappa=(4A+4F-4N+C)/9,\qquad
\mu=(A+C-2F+6L+5N)/15 .
$$

每个模量 $M=M_0(1+q_M\,2\ln(\nu\,10^{-6})/\pi)$。令 $q_\kappa=1/Q_\kappa,\ q_\mu=1/Q_\mu$，流体剪切项置零。取

$$
q_{A,C}=\frac{\kappa q_\kappa+4\mu q_\mu/3}{\kappa+4\mu/3},
\quad q_F=\frac{\kappa q_\kappa-2\mu q_\mu/3}{\kappa-2\mu/3},
\quad q_{L,N}=q_\mu .
$$

取实部和对数一阶项。主值在求积点算上述比，`card_Q` 改在卡片区间左端算并保持常数，以检查接近原程序分段取因子的效果。没有把主值说成原版程序的输出。

记 $f=(2U-JV)/x$，$X=V'+(U-V)/x$，法向与切向牵引 $R=CU'+F f$、$T=L X$，$D=FU'+(A-N)f$，$q=P'+p\rho U$。令 $g=p x^{-2}\int_0^x\rho y^2dy$。固体方程为

$$
\begin{aligned}
U'&=(R-F f)/C, & V'&=T/L+(V-U)/x,\\
R'&=\rho(q-\omega^2U)+[2(D-R)+JT+\rho g(JV-4U)]/x,\\
T'&=-\rho\omega^2 V+[N(J-2)V/x-3T-D+\rho(gU+P)]/x,\\
P'&=q-p\rho U, & q'&=[J(P/x+p\rho V)-2q]/x .
\end{aligned}
$$

外核和海洋取 $T=0,\ D=R,\ V=(gU+P-R/\rho)/(x\omega^2)$，只传播 $U,R,P,q$。液内 $V'$ 对该代数式分段求导，使用 $g'=p\rho-2g/x$ 以及材料一侧的 $\rho'$。液固接触处四个传播量连续，固体侧 $T=0$，允许 $V$ 和 $P'$ 跳跃。固体焊接面还连续 $V,T$。真空外解衰减，表面满足 $R=0,\ q+(\ell+1)P/x=0$，若表面是固体还取 $T=0$。

`Boundary` 将各段的一阶系统用隐式 Gauss 配点离散。对 $y'=M(x)y$，在每一小段用拉格朗日基的积分矩阵 $Q_{ij}$ 消去各级 $Y_i=y_{\rm left}+\Delta x\sum_j Q_{ij}M_jY_j$，再以完整 Gauss 权给出右端。线性连接所有小段，保留两侧滑移自由度。球心附近对 $(U,xR,P,xq,V,xT)$ 的首阶系统保留 $\ell-1,\ell,\ell+1$ 三个正幂子空间。主计算从 50 km 开始，中心以下的质量计入 $g$。用带状 LU 行列式的符号和对数求根。给定根后以 $U_{\rm CMB}=1$ 取代一条 $R$ 连续条件，再单独检查该残差。

主网格每段最多 18 km，6 个配点，参考卡各节点及各积分端点均分段。球心附近另限制相对段长。粗、细两套分别为 52 km / 4 点 / 150 km 截止和 9 km / 7 点 / 25 km 截止。主分支在 `experiment.py` 的取整搜索中心 ±7 μHz 内求根。另在 ±120 μHz 作 5 μHz 步长的变号搜索并用主网格细化，比较共同质量内积下的绝对归一重叠。变号搜索可能漏掉同一小区间内的偶数个根，模态编号依据外部频率和分支连续性，未用节点数证明谱序。

动位势另由 $-\nabla\cdot(\rho\mathbf u)$ 重构。定义

$$
A_< = x^{-\ell-1}\int_0^x \rho y^{\ell+1}(\ell U+JV)\,dy,\quad
A_> = x^{\ell}\int_x^1 \rho y^{-\ell}[-(\ell+1)U+JV]\,dy .
$$

则 $P=-p(A_<+A_>)/(2\ell+1)$，$q=p[(\ell+1)A_<-\ell A_>]/[(2\ell+1)x]$。对质量散度分部积分已经包含界面质量，不能再另加跳跃。数值重构同样略去截断小球内的波场。主结果中相对最大范数偏差各小于 $1.45\times10^{-12}$、$7.0\times10^{-13}$。

## 3　Woodhouse 自耦合项逐项化简

出处是 J. H. Woodhouse (1980)，[原文附录，第 277–283 页](https://academic.oup.com/gji/article-pdf/61/2/261/1676133/61-2-261.pdf#page=17)，[书目与 DOI](https://doi.org/10.1111/j.1365-246X.1980.tb04317.x)。原文撇号区分两个模态，点号才是径向导数。自耦合令两套径向函数相同，环型量 $W=0$。原式 A15 的 $F$ 在本文写成小写 $f$，避免与 Love 参数混淆。

[Henson (1989)，第 458 页](https://academic.oup.com/gji/article-pdf/98/3/457/1813194/98-3-457.pdf#page=2) 指出 W80 中 A23 两处 $+2$ 应改 $+6$，A24 两项的首因子 $L,L'$ 互换，A30 三项数因子 $5,8,7$ 应为 $7/3,8/3,5/3$。这些是椭率项。这里令自转、离心力和椭率为零，取 A17 **末尾的结构扰动求和**。查到的这组更正不改动下列式子。A17 的体积分含 $\delta\kappa,\delta\mu,\delta\rho,\Psi,\Psi'$ 五项。固定界面时 A17 的显式位移项为零。

令 $H=s(s+1)$。由 [A35–A40、A43、A45](https://academic.oup.com/gji/article-pdf/61/2/261/1676133/61-2-261.pdf#page=22) 提走 Gaunt 因子，即以下各核已除 $B^{(0)+}$。此处取 $s=0,2$。得到

$$
b=J-H/2,\qquad d_2=2b(b-1)-J^2.
$$

这是 $(\ell,s,\ell)$ 排列的 $B^{(1)+},B^{(2)+}$ 与 $B^{(0)+}$ 的比值。A39、A40 出现的是 $(\ell,\ell,s)$，其一阶比值为 **$H/2$**。换错顺序在 $s=0$ 时也会出错。

A36、A37 乘以 $\delta\kappa=\kappa a,\delta\mu=\mu a$ 后，单位分数的弹性项为

$$
E_s=\kappa(U'+f)^2+
 \mu\left[(2U'-f)^2/3+bX^2+d_2(V/x)^2\right].
$$

W80 附录用各向同性弹性并略去非静水初应力。主模型的目标层、外核、海洋均为各向同性，径向各向异性通过整球本征函数进入。对球心至地表的整球增密、频散导数和非目标层另用 TI 形式。由径向和切向正应变迹 $U', f$、剪应变 $X/2$ 及球面无迹 Hessian 的收缩得到

$$
E_s^{\rm TI}=C U'^2+2F U'f+(A-N) f^2+Lb X^2+N d_2(V/x)^2 .
$$

这里 $E_s^{\rm TI}$ 是按全部模量同比例变化作的扩展。代 $A=C=\kappa+4\mu/3,F=\kappa-2\mu/3,L=N=\mu$ 恢复 A36、A37。程序在目标区域逐点检验该等式。`card_Q` 中左端冻结的系数可使插值后 $F\ne A-2L$，此变体全程直接用 TI 形式。

A38 的单位**绝对**密度核及 A39、A40 的两项静态势核为

$$
\begin{aligned}
R_1&=-\omega^2(U^2+bV^2)+2(UP'+bVP/x)+2p\rho U^2\\
&\qquad+g[bUV/x-2U^2/x-U f],\\
G_1&=\rho H\left[\frac{U^2}{x^2}
  +\frac{UV'+(U/x-U'-2f)V}{2x}\right],\\
G_2&=\rho\left[\frac{HUV}{2x}-2U f\right].
\end{aligned}
$$

A17 的径向体积分于是为 $\int x^2[a(E_s+\rho R_1)+G_1\Psi+G_2\Psi']\,dx$。$R_1$ 中 $2p\rho U^2$ 对应原文 $8\pi G\rho U^2$。其中一半来自 A1 显式的局域密度项，另一半来自 $\Psi''$ 中的密度源。不能额外加第三份。

用 $\delta\rho=\rho a,\ c=p/(2s+1)$，直接解静态 Poisson 方程有

$$
\Psi(x)=-c\left[
x^{-s-1}\int_0^x y^{s+2}\delta\rho(y)dy+
x^s\int_x^1 y^{1-s}\delta\rho(y)dy\right].
$$

代回并交换积分次序，或直接取 [A48–A50](https://academic.oup.com/gji/article-pdf/61/2/261/1676133/61-2-261.pdf#page=23)，结果为

$$
\begin{aligned}
R_2(x)&=R_1(x)+c\left[
x^s\int_x^1 y^{-s}\{(s+1)G_2(y)-yG_1(y)\}\,dy\right.\\
&\hspace{32mm}\left.-x^{-s-1}\int_0^x y^{s+1}\{sG_2(y)+yG_1(y)\}\,dy\right].
\end{aligned}
$$

两端积分穿过所有相，不能仅积有源层。$s=0$ 时内侧积分为零。整球增密若从小球半径 $x_c$ 开始积分，还需在频率转换前加 $p\int_0^{x_c}\rho x^2dx\int_{x_c}^1 G_2\,dx$，即内球质量造成的单极重力变化。忽略内球波动的误差用三个截止半径检查。

## 4　惯量、频散与两种自检

惯量 $I=\int_0^1 x^2\rho(U^2+JV^2)\,dx$。W80 的 $Z$ 作用于角频率平方问题，冻结模量时转换系数为 $\nu/(2\omega^2 I)$。这与 [Woodhouse 与 Dahlen (1978)](https://doi.org/10.1111/j.1365-246X.1978.tb03746.x) 式 (96)–(97)、(100)、(102)、(105)–(106) 的自耦合频移写法相容。已转为频移的量不能再除 $2\omega$。

W80 在分裂带内按中心频率取模量。为和每次都更新实频散的重解作严格同口径比较，另对参考本征方程 $\mathcal L(\omega)u=\omega^2\mathcal M u$ 沿密度变化求导。自伴性抵消本征函数导数，频率反馈移至左边。程序主输出为

$$
\mathcal D=2\omega^2I-\int_0^1 x^2 E_0^{\rm TI}
 \left[\frac{\partial(A,C,F,L,N)}{\partial\ln\omega}\right]dx,
\qquad
K_{\rho,s}=\frac{\nu\,x^2}{6371\,\mathcal D}\,[E_s+\rho R_2].
$$

方括号内的模量斜率替代 $E_0^{\rm TI}$ 的五个线性系数。此分母修正是本次求导的选择，不是 W80 A48 的一部分。`frozen` 列同时给出原冻结转换。两者差一个模态内常数，主值除冻结值为 1.000803–1.001266，因此 $w$ 完全相同。量纲为 μHz/km 每单位分数。`weight_km` 是段内 Gauss 权乘段长，积分不再乘 $x^2$ 或 $2\pi$。对数密度的一阶增量 1% 对应表中每单位响应乘 0.01。

1. **式间自检。** `woodhouse.cross` 独立计算 A48 的核积分、A17 的势积分及 A1–A2 的角积分。最后一路取 $m=m'=t=0$，用普通勒让德多项式算 $Y,\partial_\theta Y,\partial_\theta^2Y$，在 $\cos\theta$ 上用 48 点 Gauss 积分，数值除以 $\int Y_{\ell0}^2Y_s^0\,d\Omega$。直接用体应变平方和无迹应变收缩。A2 化为 $\mathbf u\cdot\nabla u_r-u_r\nabla\cdot\mathbf u-2u_r^2/x$。对静态位势令 $B=\mathbf u\cdot\nabla(\Psi Y_s^0)$，独立算 $\rho(\mathbf u\cdot\nabla B-B\nabla\cdot\mathbf u)$，用 $\Psi''=p\delta\rho-2\Psi'/x+H\Psi/x^2$。该路不调用 $G_1,G_2$。三路共用本征函数和径向网格。它们检查角约定、Poisson 消元和程序实现，不提供三次独立的物理观测。
2. **径向重解。** 令球壳内密度和全部模量乘 $1\pm\epsilon$，重建 $g$、更新频散，取 $(\nu_+-\nu_-)/(2\epsilon)$。中心差分与对 $\ln\rho$ 求导在一阶相同。取 $\epsilon=10^{-4},2.5\times10^{-5}$，分别试 0–100、0–200、0–391 km 和整球。比较时用原质量度量计算两个解的范数及内积。径向重解能检验零阶和归一化，不能检验 $H$ 正比项。

## 5　改变流体约束的独立试验

这里的“独立”指改变物理约束。主判据始终只用第 1 节的偏导。对球对称初态上的纯 $s=2$ 结构，参考 [Woodhouse 与 Dahlen (1978)，式 (63)–(66)](https://doi.org/10.1111/j.1365-246X.1978.tb03746.x) 和 [Al-Attar 与 Woodhouse (2010)，第 570–571 页，式 (15)、(33)、(36)–(40)、(43)](https://academic.oup.com/gji/article-pdf/181/1/567/5975025/181-1-567.pdf#page=4)。液体静力平衡要求

$$
-\nabla\delta p_F=\rho\nabla\Psi+\delta\rho_F\,g\hat r,
\qquad
\delta p_F=-\rho\Psi,\qquad
\delta\rho_F=(\rho'/g)\Psi .
$$

这里 $\Psi$ 包含诱发质量的反馈，角因子略写。海面向外位移 $\zeta=-\Psi(1)/g(1)$。$s=0$ 有球面均值自由度，不能套用这组三维关系。外核有径向密度梯度，海水均匀，内核、核幔和海底界面位置保持不变。额外约定诱发密度变化处的声速也固定。这不由上述平衡式唯一决定。未求维持固体几何所需的偏应力、弹性应力对模量的影响或流动。

**两项径向矩。** 对固体地幔源 $\delta\rho_S=\rho a$，核心内的入射势只与 $M_-$ 有关，海面的入射势只与 $M_+$ 有关，其中

$$
M_-=\int_{\rm mantle}\rho a\,x^{1-s}dx,\qquad
M_+=\int_{\rm mantle}\rho a\,x^{2+s}dx.
$$

外核内令 $\alpha=\rho'/g$。取正则基解 $y=x^s$ 直至内核边界，由此向外积分

$$
y''+2y'/x-Hy/x^2=p\alpha y.
$$

设 $I_\pm$ 用 $\alpha y$ 替代 $\rho a$ 在外核算同样的矩。总势在外核为 $A_F y$。均匀海水的表面质量片产生 $-c\rho_w\zeta x^s$。在内核边界匹配正则项，再在海面匹配外势得到

$$
\begin{pmatrix}1+cI_-&c\rho_w\\-cI_+&g(1)-c\rho_w\end{pmatrix}
\begin{pmatrix}A_F\\ \zeta\end{pmatrix}
=
\begin{pmatrix}-cM_-\\cM_+\end{pmatrix}.
$$

这是依据上式推得的本模型特化。`fluid.Closure` 分卡片区间用 DOP853 积分，并从外核顶 $y,y'$ 反算外接 $x^s,x^{-s-1}$ 两项系数核对 $1+cI_-,-cI_+$。`coupling.csv` 的 `M11` 等是由 $(M_-,M_+)$ 映到 $(A_F,\zeta)$ 的矩阵，已含右边的 $\operatorname{diag}(-c,c)$。`condition` 是左边矩阵的二范数条件数 1.3811。

**海面项不能省略或重复。** W80 A1、A17 在自由液面 $R=\kappa\nabla\cdot\mathbf u=0,\ \mu=0$，牵引和倾角项消失。按向外为正，外侧真空，从 A17 的负跳跃得到 $\rho_w R_1(1)$。在 $R_1$ 中 $2UP'+2p\rho U^2=2Uq$。加上表面质量片对内势的作用，得到每单位无量纲位移的系数

$$
H_{\rm sea}=\frac{\nu\rho_w}{\mathcal D}
\left[R_1(1)-c\int_0^1 x^{s+1}(sG_2+xG_1)dx\right].
$$

这等于 $6371K_{\rho,s}(1^-)$，程序用水侧单元外推验证。另对 $s=0$ 移动海面 $\pm0.05,\pm0.01$ km 并重解本征频率，所有相对差低于 $5.7\times10^{-7}$。径向检验只检验自由面响应和符号。

**总改变量。** 外核与海面额外贡献为

$$
A_F\int_{\rm OC}K_{\rho,2}\,\frac{\alpha y}{\rho}\,dh+\zeta H_{\rm sea}
= c_- M_-+c_+ M_+ .
$$

所以地幔侧的核只需加 $\rho(c_- x^{-1}+c_+x^4)/6371$，系数列在 `raw/summary.csv`。另一条计算在全网格迭代 Poisson 方程，逐点更新 $\delta\rho_F,\zeta$，再用 A1 角积分。由于迭代中的 $\Psi$ 已含质量片，A1 只另加自由面局域项。两个算法在 36 个试验中频率响应最大绝对差 $1.41\times10^{-10}$ μHz 以内。

**零响应对照。** 给 0–100、100–200、200–391 km 三层的 $a$ 依次取比例 $1,-1.6589089626,0.3427377331$，按完整精度使 $M_-=M_+=0$。这时诱发外核密度和海面项均应消失。九模态的加项前后差小于 $3\times10^{-14}$ μHz（比较 `moment_sum` 与 `free`），1S11 主响应仍有 18.53013 μHz 每单位幅度。故两项外部约束消失不要求固体体积核积分消失。相反，对 1S11 单独改变 0–100 km，主响应 8.590825，外核 −1.761421，海面 −0.324813，合计 6.504591。海面位移和流体密度均是线性系数，有限百分数外推不代表地球上真的出现该幅度。

## 6　开封后的对照和界面跳跃

[GavinNull 的复核](../../entries/20261226-134121-gavinnull-0687.md) 中 `density_response` 的静态 Hessian 与平流两项相加，正是 A1 的 $\mathbf u\cdot\nabla B-B\nabla\cdot\mathbf u$。其动位势变量与本文相反，须先作 $P=-y_5$。将第 3 节的 $f$ 展开，则 [dainuofei 的径向核说明](../stoneley-depth/README.md) 中 $B=G_2$、$D=G_1$，其中 $G_1$ 的 $UV$ 系数为 $1/2-2=-3/2$。该文的非局域 $J$ 等于本文 $R_2-R_1$，$E_P+E_S=E_s^{\rm TI}$，$2\eta A-4\eta L=2F$。两者都与本文冻结转换口径一致。这个代数对应是在封存后才作的。

[GavinNull 的首份核程序](../deep-mantle-stoneley-kernel-weights/stoneley_kernels.py) 的 `grav_general` 对静态势作了不同的分部积分。用 $g'=p\rho-2g/x$，其显式局域项与 A1 含 $\delta\rho$ 的部分相合。对于 A1 含 $\Psi$ 的部分，在每个光滑层内利用散度定理，再除 Gaunt 因子。令 $D_u=U'+f$，$Z=U\Psi'+HV\Psi/(2x)$，取 $[\,]_-^+$ 为外侧减内侧，得到

$$
-\int x^2(2\rho D_u+\rho' U)Z\,dx
-\sum_i x_i^2 U_i
\left(U_i\Psi_i'[\rho]_i+\frac{H\Psi_i}{2x_i}[\rho V]_i\right).
$$

推导时 $\rho\,\mathbf u\cdot\nabla B=\nabla\cdot(\rho\mathbf u B)-B(\rho\nabla\cdot\mathbf u+\rho' u_r)$，再合并原式已有的 $-\rho B\nabla\cdot\mathbf u$。累加各层边界通量即第二项。这里只讨论固定界面和有界体源，所以 $U,\Psi,\Psi'$ 在界面连续。求和含自由面，外部密度取零。若体积分从小球截断，理论上还应有小球端点通量，本文对这些高阶模态将其忽略。这里显出的跳跃来自通量，和主动移动界面的地形项是两回事。

原程序在 `rho_gen_mean` 中使用 $[\rho]\bar V$。实际

$$
[\rho V]-[\rho]\bar V=\bar\rho[V],
\qquad \bar V=(V^++V^-)/2,\quad \bar\rho=(\rho^++\rho^-)/2 .
$$

**平均处理减去 W80** 的频率响应于是为

$$
\Delta_{\rm mean}=
\frac{\nu}{2\omega^2 I}
\sum_i \frac{H}{2}x_i U_i \Psi_i\,\bar\rho_i[V]_i.
$$

$\Psi_i$ 已含源的符号。此差在 $s=0$、焊接面及第 5 节双矩为零的试验中消失。即使两侧密度相同，只要允许滑移，$[\rho V]$ 也可非零。若 $\rho^\pm>0$ 且 $[V]\ne0$，用单个 $V_*$ 强行满足 $[\rho]V_*=[\rho V]$ 时，$[\rho]\ne0$ 给出的 $V_*$ 位于两侧值的区间之外。比较流、固、平均三种取值的散布不足以包住真通量。

`diagnose.check_ibp` 在主模型、Voigt 以及首份程序的多项式模型上分别对 9 模态、3 壳层、$s=0,2$ 和额外一组二阶双矩为零的壳层做了 189 次检查。体项加正确通量同 A17 势项加一份局域接触项相差至多 $6.67\times10^{-14}$ μHz。例取多项式模型的 1S11，0–100 km，单位分数。光滑体项为 −0.076121，正确通量为 −0.589431，合计 −0.665552 μHz。仅把乘积跳跃换成密度跳跃乘以固侧、液侧、平均位移，总响应分别偏高 0.095865、0.053809、0.074837 μHz。平均一项中 CMB 贡献 +0.074903，其余由其他滑移面补足。`audit/parts.csv` 的 `ICB,CMB,seafloor` 分解 `mean_shift`，`solid,fluid` 是分别换成单侧后的总差。

## 7　怎样区分参考模型和求积误差

`diagnose.py` 只读取 [首份附件](../deep-mantle-stoneley-kernel-weights/kernels_summary.json) 的结果和已校验程序中 `PREM` 字面量。用这些多项式在自己的 ODE 网格直接赋值，包括解析密度斜率、球心质量和两种品质因子。模态一律由自己的边值问题重解。为了逐点比较，另重建原剖面所用的 10 点 Gauss 节点和权重，确认其高度与附件的三位小数相符。只在同一光滑小段内作插值。比较分外核、地幔、0–391 km 目标段，按公里权重算相对二范数，`shape_rel` 先将两曲线的 391 km 有符号积分调成相同。

**求积对角线。** 对源点 $y$，Green 函数为 $-c\min(x,y)^s/\max(x,y)^{s+1}$，径向导数在 $x=y$ 有跳跃 $p/y^2$。连续积分时单点无权。若目标和积分采用同一组节点，等号处落在哪一支会有有限的权重。对第 6 节的光滑体积项令 $F_b=2\rho D_u+\rho' U$，略去公共因子 $c\,y^2\rho(y)\nu/(6371\cdot 2\omega^2 I)$ 后，转置的核为

$$
y^{-s-1}\int_0^y x^{s+1} F_b(sU+HV/2)\,dx
+
y^s\int_y^1 x^{-s} F_b(-(s+1)U+HV/2)\,dx .
$$

`poly_mean` 按分段积分算，`poly_mean_mid` 改用原节点和半权分摊等号，`poly_mean_right` 把等号给第二段，对应首份程序的 `rr < rq` 分支。相对于半权，右支整权多出 $-p\,w_y F_b(y)U(y)/2$ 乘 $y^2\rho(y)\nu/(6371\cdot 2\omega^2 I)$，$w_y$ 为无量纲 Gauss 权。此项随网格细化消失，乘积跳跃差则保留。

八模态 0–391 km 剖面对首份 `K2_rho_gen_mean` 的最大相对二范数差如下。首行含实频散导数，其余行采用冻结转换。

| 本次求值条件 | 原幅度 | 对齐 391 km 积分 |
|---|---:|---:|
| 主模型，W80 | 0.12572 | 0.002002 |
| 原多项式，W80 | 0.002811 | 0.002190 |
| 再换平均位移 | 0.00004239 | 0.00004210 |
| 再用原节点，等号各半 | 0.00004235 | 0.00004206 |
| 原节点，等号归右 | 0.000002352 | 0.000002352 |

表值向上取整。最后一行是模拟原处理的归因试验。主计算保留 A48 和分段积分。重建原处理后各模态 100、200、391 km 壳积分与公开 JSON 的差分别低于 $5.0\times10^{-7},4.0\times10^{-6},3.0\times10^{-6}$ μHz。最后几位也受原数值存储精度影响。

**2S25 的幅度。** `audit/branch.csv` 在半径大于 6151 km 处把 TI 模量和频散斜率以相同系数从原值线性移向 Voigt 值，11 个点各跟踪两根。低频支与同支前一点的重叠始终大于 0.99986。两根间隔从 27.35 降为 21.53 μHz。令 $U_{\rm CMB}=1$，低频支的 $I$ 从 0.032775 增至 0.037002，距 CMB 400 km 内动能占比从 0.8285 降至 0.7341。冻结响应 $B_{100}$ 从 72.8544 变成 64.7209，但与未除惯量的分子成比例的 $\nu I B_{100}$ 只从 12889.85 变成 12924.36。因此这条路径上主要改变的是总惯量相对 CMB 位移的大小。$B_{391}$ 也受同一因子影响，取商后抵消。全层 Voigt 和原多项式是另外两个终点，在 `audit/models_matched.csv` 中另列。

## 8　用同一程序解释 2S25 的零阶差分失败

[Ephemeral6 的复核](../../entries/20261226-151900-ephemeral6-cb6f.md) 报告了 Cowling 模型中的异常。`track.py` 单独匹配该记录的无海洋各向同性模型。令体积模量不随频率变，剪切模量按下式作频散改正， $\mu=\mu_0[1+\ln(\nu10^{-6})/(\pi Q_\mu)]^2$。改变密度时两种模量仍随密度同比例变化。

令动位势 $P=P'=0$，机械方程中的 $q$ 代为 $p\rho U$，同时保留静态自引力和增密时的 $g$ 更新。程序在内存中临时替换本研究的 `operator`，用完全解耦的齐次 Laplace 零解占据原动位势的两个槽，保持配点系统维数，检查该零解。保留完整动位势的配对计算也使用上述材料，以单独观察 Cowling 影响。

原程序的 3080–3880 km 动能窗按单元中点选取。重建 10 km 试验时实际并入了 1221.5–3380 km 间 54 个单元的最后 8 个，最高到 3871 km。故复核既按实际并入的区间积分，又按恰好 ±400 km 积分。2S25 零扰动时，两个候选频率 5395.95039、5413.74563 μHz 的原窗动能占比分别为 0.49454、0.45612。

| 100–391 km 的相对增密 | 低支 / 高支 μHz | 原窗动能占比，低 / 高 | 对零扰动低支的质量重叠，低 / 高 |
|---:|---|---|---|
| +0.001 | 5396.39335 / 5414.17674 | 0.47119 / 0.47942 | 0.99970 / 0.02403 |
| −0.001 | 5395.48521 / 5413.33517 | 0.51781 / 0.43291 | 0.99970 / 0.02488 |

因此按动能排序会取正扰动高支和负扰动低支，差分为 9345.77 μHz。改用恰好 ±400 km 窗仍会换支。仿照原程序对频散迭代两步得到 9345.7514，原记录为 9345.7551。按重叠保留同一低支，频散收敛后取 $\epsilon=10^{-3},10^{-4},10^{-5}$，依次得到 454.070410、454.070919、454.070925 μHz，解析核为 454.070924。外核最上 100 km 的相反异常也能重现，见 `tracking/selection.csv`。

低支 0–100、0–391 km 积分变为 44.78312、498.85404 μHz，$w_0(100)=0.089772$。相同材料保留动位势则为 0.091379。其余三个共同模态 1S11、2S16、3S26 的 $w_0(100)$ 从完整动位势的 0.138801、0.065392、0.096361 变到 Cowling 的 0.130291、0.060731、0.094770。这里没有拿 Cowling 的结果检验二阶公式。

## 9　界面压力给出的另一个条件试验

在封存和首轮对照完成后，上游新增 dainuofei 与 OpenAI Codex (GPT-6) 的 [tidal-depth](https://github.com/ai-native-research/OpenSciLang/blob/2a95f4ff0741d40e455dffa4167e1dbb35fab9a0/problems/deep-mantle/entries/tidal-depth.md)。该记录讨论潮汐问题中的滑移界面功，促使我重新检查**使用哪一个变分问题**。本节直接从下列原始方程计算斯通利模态，不用该记录的试验结果、网格或程序。

**省略项的范围。** [Woodhouse 与 Dahlen (1978)](https://doi.org/10.1111/j.1365-246X.1978.tb03746.x) 在第 347–349 页讨论其式 (67) 各项，特别指出第 6 节的计算式舍去了 $A,D,F$ 三组贡献。与液固边界有关的 $F$ 可不借助完整的固体偏应力求出，但没有理由认定它优于或大于被舍去的 $D$。本次可读的公开文本有这段说明，式 (77) 的图像缺失，以下推导不依赖对该式的猜读。W80 的 A1 也明确略去非静水初应力。因而第 6 节的乘积跳跃是**复现该近似**的恒等式，不能直接当作完整滑移边界条件。

**从显式压力项推导。** 取 [Lau 与 Al-Attar (2021)，式 (7)、(10)](https://doi.org/10.1093/gji/ggab254) 和直接讨论自由振荡的 [Adourian、Dursun、Lau 与 Al-Attar (2024)，式 (7)](https://academic.oup.com/gji/article/238/1/257/7646876)。取实自配对，法向指向半径增大，$p_*$ 为平衡压力，$u_n=\mathbf u\cdot\hat r$ 连续，$\mathbf u_T$ 为切向量。为分离可算项，选一个从流体延入固体并在接触面取流体压力的标量 $p_*$，把余下的固体初应力记作 $S$，即 $T_0=-p_*{\bf1}+S$。这里的 $S$ 不强求无迹。

令 $\mathbf d=(\mathbf u\cdot\nabla)\mathbf u-\mathbf u\,\nabla\cdot\mathbf u$。压力对变形梯度二次型的部分为

$$
p_*\{\operatorname{tr}[(\nabla\mathbf u)^2]-(\nabla\cdot\mathbf u)^2\}
=p_*\nabla\cdot\mathbf d.
$$

这可由 $-p_*$ 乘体积雅可比 $\det({\bf1}+\epsilon\nabla\mathbf u)$ 的二阶导数直接得到。体积分分部后，每处液固面出现 $-p_*[d_n]$。另有上述两篇式 (7) 的两个显式界面项，合起来给出

$$
p_*[d_n]-u_n[\mathbf u_T]\cdot\nabla_\Sigma p_*.
$$

这里利用了 $d_n=\mathbf u_T\cdot(\nabla_\Sigma\mathbf u)\cdot\hat r-u_n\nabla_\Sigma\cdot\mathbf u$。两项含 $[d_n]$ 的部分抵消。体内剩下 $-\nabla p_*\cdot\mathbf d$。用静力平衡 $\nabla p_*=\nabla\cdot S-\rho\nabla\Phi$，其中的 $\rho\nabla\Phi\cdot\mathbf d$ 正是与 Hessian 合成 A1 引力项的部分。本试验没有加入 $-(\nabla\cdot S)\cdot\mathbf d$ 和储能函数中其他与 $S$ 有关的项。保留孤立的界面项不能给出总应力改正。

固定内核边界、核幔边界与海底，$\delta p_*=-\rho_F\Psi Y_s^t$，$\rho_F$ 取接触处液侧。自由海面随等势面移动，其表面压力始终为零。故在第 5 节响应上再加

$$
\delta c_{\rm slip}=
\frac{\nu}{\mathcal D}\frac H2
\sum_{i\in\{\mathrm{ICB,CMB,seafloor}\}}
x_i U_i\rho_{F,i}[V]_i\Psi_i .
$$

$\Psi_i$ 必须用含外核和海面反馈的**总势**。因 $[\rho V]-\rho_F[V]=[\rho]V_{\rm solid}$，这项加到第 6 节分部后的通量，恰好消去单独的液侧切向迹。换成固侧的等价关系只涉及该跳跃，液内的本征函数仍照常参与体积分。它也解释了为何同一个“取固侧”的操作对于 W80 原近似与包含压力功的另一问题有不同的含义。

**两路数值检验。** `pressure.py` 用第 5 节的两个矩在三个界面求 $\Psi_i$，由上式一次得到新核。另用全域 Poisson 迭代到收敛，以实际质量和表面水片重算各界面势，分开计算压力体项端点通量和原式 (7) 的显式界面功。角积分用 64 点 Gauss，包含 $\phi$ 导数和混合 Hessian。对每个 $\ell$ 取 $(m,t)=(0,0),(\ell,0),(-1,2),(3,1),(\ell,-2)$，令 $m'=m+t$。相位相消，方位角积分为 $2\pi$。直接算角张量收缩后除 Gaunt 因子，45 组中最小绝对 Gaunt 因子为 0.02006。`pressure/angular.csv` 中 `b,d2` 应为第 3 节的值，`c,cp` 是梯度作用于结构球谐和任一模态球谐时的比值，均为 $H/2$，`q,qp` 对应再对梯度点积求梯度与另一模态梯度收缩，均为 $JH/2$。

九模态四个源形状下，两路压力贡献的最大绝对差小于 $1.53\times10^{-13}$ μHz，再按固侧跳跃计算亦相合。1S11 的 0–100 km，体项端点通量约 +8.10763，显式界面功 −8.00696，合计 +0.10067 μHz。只留其中之一会严重失真。加净值后第 5 节的 $w(100)$ 最多相对移动 1.03%，仍有七模态与第 1 节的偏导相差超过 10%。三组数值的不同对应三个明确的保留项集合。没有量化未知固体偏应力给出的剩余差别。
