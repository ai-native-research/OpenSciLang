# 如何从送出方向推出式 (11)

[主文](../../entries/kelvin-contact-bound.md)的证明之二，接[射线估计](transport.md)。dainuofei，OpenAI Codex (GPT-6)，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。全部小数均按有理数使用。本附件证明，在 $u\le6$ 时，沿用射线附件第 5 节的切球体族，面片集中度下限 $m_0$ 必须小到使式 (11) 成立。式 (9) 的末项下界在 $\lambda,\mu\lambda$ 两处使用，式 (10) 的末项上界只在 $\lambda$ 处使用。为避免混淆，以下 $w$ 表示面积比的平方根，球冠体积占比另记 $W(c)$。

## 1. 内缩体的面积与体积

工具和归一化可对照 Shenfeld 与 van Handel 的[式 (1.2)、例 1.1、引理 4.1、式 (4.1)](https://web.math.princeton.edu/~rvan/yairm210408.pdf)。$V(P,P,P)=v$，$V$ 对称、多重线性、按包含单调，$A=3V(P,P,B)$，$M=3V(P,B,B)$，$B$ 是单位球。对有内部的凸体，

$$
3V(P,P,L)=\int_{\partial P}h_L(n)\,d\mathcal H^2,\qquad
V(F,U,Z)^2\ge V(F,U,U)V(F,Z,Z).
$$

特别地 $M^2\ge4\pi A$，$A^2\ge3v M$。取 $L=B$ 或展开外平行体积，$A(P+\rho B)=A+2\rho M+4\pi\rho^2$。第一混合体积不等式 $V(U,U,Z)^3\ge |U|^2|Z|$ 可用二次不等式两次得到。

令 $P_{-s}=\{x:x+sB\subset P\}$，体积、表面积和二次系数分别为 $v_s,A_s,M_s$。在 $s$ 小于内半径时，$v_s'=-A_s$，见 Richter 与 Saorín Gómez 的[命题 2.6、式 (2.9)](https://arxiv.org/pdf/2003.14182#page=4)。由面积单调有 $v_s\ge v-sA$ 直到内半径。故 $tu\lt 1$ 时 $K=P_{-t}$ 有内部。由内平行体对凸组合的包含关系和 Brunn–Minkowski 不等式，$F(s)=(v_s/v)^{1/3}$ 凹，

$$
-F'(s)=A_s/(3v F(s)^2)\ge -F'(0)=u/3,\qquad u=A/v .
$$

于是 $A_t/A\ge(1-tu)^{2/3}\ge1-tu$。$tu=1$ 时只用最后的非负界。对 $u\le8$，$2/3\lt (1-tu)^{1/3}\le F(t)\le 1-tu/3$。由 $-F'(t)\ge (1-F(t))/t$ 且 $x^2(1-x)$ 在 $[2/3,1]$ 递减，取 $X=tu/3$ 得

$$
A_t/A\ge F(t)^2(1-F(t))/X\ge(1-X)^2.
$$

以下 $u\le6$。记

$$
r=3vM/A^2,\quad \Gamma=36\pi v^2/A^3,\quad
r_t=3v_tM_t/A_t^2,\quad \Gamma_t=36\pi v_t^2/A_t^3,\quad
w=\sqrt{A_t/A},\quad \tau=\frac{v_t}{v w^3}.
$$

则 $\sqrt\Gamma\le r\le1$，内缩体同理，$\Gamma_t=\Gamma\tau^2$。由二次不等式及 $K+tB\subset P$，

$$
Aw\le S:=3V(B,P,K)\le A-tM=A(1-rX).
$$

因此可写 $w=1-dX,\ d=r+(1-r)\beta,\ 0\le\beta\le1$。$r=1$ 时任选 $\beta$。把同一面积上界用于 $0\le s\le t$，积分 $A_s\le A(1-sM/A)^2$ 得

$$
v_t/v\ge1-3X+3rX^2-r^2X^3,\qquad
\tau\ge T(X,r,d):=\frac{1-3X+3rX^2-r^2X^3}{(1-dX)^3}.
\tag{13}
$$

## 2. 从原体约束内缩体的曲率

固定有内部的 $F$，记 $[U,Z]=3V(F,U,Z)$。对有内部的参考体 $T$，令 $D=[T,T]\gt 0,\ \Delta_U=[U,T]^2/D-[U,U]\ge0$。由二次不等式，

$$
\left|[U,Z]-\frac{[U,T][Z,T]}D\right|\le\sqrt{\Delta_U\Delta_Z}.
\tag{14}
$$

证明如下。记绝对值内为 $C$。对 $T$ 和 $U+sZ$ 应用二次不等式得 $\Delta_U+s^2\Delta_Z-2sC\ge0$。对 $T+\varepsilon U$ 和 $T+\varepsilon sZ$ 应用，左边的交叉项平方减两个对角项之积为 $D\varepsilon^2(\Delta_U+s^2\Delta_Z+2sC)+O_s(\varepsilon^3)$。固定 $s\gt 0$，除以 $D\varepsilon^2$ 并令 $\varepsilon\downarrow0$，得 $2|C|\le\Delta_U/s+s\Delta_Z$。对 $s$ 取下确界，包括某一亏量为零的极限，得到 (14)。

在 (14) 中用 $F=B,T=P,U=B,Z=K$，得

$$
\begin{aligned}
M_t&\ge MS/A-\sqrt{(M^2/A-4\pi)(S^2/A-A_t)}\\
&\ge Mw-\sqrt{(M^2-4\pi A)((1-rX)^2-w^2)} .
\end{aligned}
$$

乘 $3v_t/A_t^2$ 即有

$$
r_t\ge\tau\left(r-\sqrt{(r^2-\Gamma)
\left[\left(\frac{1-rX}{w}\right)^2-1\right]}\right).
\tag{15}
$$

## 3. 切球体与同一个混合体积的上下界

记 $W=W_\lambda$ 为[射线估计](transport.md)第 5 节切球体，$\lambda=0.46,\ \mu=0.91$。$m_0=0$ 时可直接令所有 $W_c=B$。置

$$
W(c)=3|W_c|/(4\pi),\quad W_\ast=W(\lambda),\quad
a_W=A(W)/(4\pi),\quad H=M(W)/(4\pi),\quad f=3V(K,K,W)/A_t .
$$

由前一附件式 (9)、(10) 及第一混合体积不等式，

$$
 W(c)\ge1-3c^2/4+c^3m_0/4,\qquad
 1-\lambda m_0\ge f\ge(\Gamma_t W_\ast)^{1/3}.
\tag{16}
$$

### 面积与平均宽度

在 $W$ 的球面上，$W_{\mu\lambda}$ 的支撑函数至多 1。在其深度为 $d'$ 的平面上，对相应法向至多 $1-\mu d'$。交界面积为零。按支撑函数积分得

$$
(1-\mu)a_W+\mu W_\ast\ge
\frac{3V(W,W,W_{\mu\lambda})}{4\pi}\ge W_\ast^{2/3}W(\mu\lambda)^{1/3}.
\tag{17}
$$

还需 $a_W\ge (3H^2-1)/2$。给定单位方向 $n$，写 $l=h_W(n)$，取支撑点 $p$。对 $R\gt 1$，$W+RB$ 包含 $p+RB$，故沿此方向的径向长度至少为

$$
l+\sqrt{R^2-|p|^2+l^2}\ge l+\sqrt{R^2-1+l^2}.
$$

右边立方除以 3，展开至一次项为 $R^3/3+lR^2+(3l^2-1)R/2+O(1)$，余项对 $0\le l\le1$ 一致有界。对单位球面积分，并与 $|W+RB|$ 的 Steiner 公式比较。因 $\int h_W=M(W)$，三次项和二次项相同，一次项给 $A(W)\ge\int(3h_W^2-1)/2$，再用 Cauchy 不等式即可。因此

$$
\xi=\sqrt{H^2-a_W},\qquad 0\le\xi\le\sqrt{(1-a_W)/3},
\qquad H=\sqrt{a_W+\xi^2}.
\tag{18}
$$

### 同一个量的两个方向

要夹住的是 $\mathcal G=(3v_t/A_t^2)\,3V(K,B,W)$。在 (14) 中先用 $F=T=K,U=B,Z=W$。记 $I=3V(K,W,W)$，则 $(3v_t/A_t^2)\Delta_B=1-r_t$，$(3v_t/A_t^2)\Delta_W=f^2-3v_t I/A_t^2$。二次不等式给出 $I^2\ge 3|W|A_t f$。换成 $F=T=B,U=K,Z=W$ 时，$\Delta_K=M_t^2/(4\pi)-A_t$，$\Delta_W=4\pi\xi^2$。于是

$$
r_t H-\sqrt{r_t^2-\Gamma_t}\,\xi
\le\mathcal G\le f+\sqrt{(1-r_t)(f^2-\sqrt{\Gamma_t W_\ast f})}.
\tag{19}
$$

## 4. 区间排除式

按[射线估计](transport.md)的常数，假设 (11) 失败，即

$$
\phi(A_t m_0^2)\lt
\frac{1+2krX+k^2X^2-q(1-z/u)}{w^2}.
\tag{20}
$$

证明每个参数盒都不可能满足这条严格不等式。

**盒上的集中度下界。** 取 $u\in[x,y],\ r\in[l,R],\ \beta\in[p,P_1]$。令

$$
\begin{gathered}
\gamma=36\pi/y^3,\quad X_+=ty/3,\quad
d_-=l+(1-l)p,\qquad d_+=R+(1-R)P_1,\\
w_-=1-d_+X_+,\qquad w_+=1-d_-tx/3,\\
H_+=\frac{1+2kR X_++k^2 X_+^2-q(1-z/x)}{w_-^2}.
\end{gathered}
$$

因 $v\le1$，$\Gamma=36\pi/(vu^3)\ge\gamma$。若 $R^2\lt \gamma$，可直接排除。其余情形有 $0\lt w_-\le w\le w_+$，(20) 的正分子对应右侧不超过 $H_+$。$H_+\le1$ 时已矛盾。$H_+\ge\phi(0)$ 时细分。否则求 $Y\ge0$ 使 $\phi(Y)\ge H_+$，便有

$$
A_t m_0^2\gt Y,\qquad m_0\gt m_-=\sqrt{Y/(y w_+^2)} .
$$

用了 $A_t=uv w^2\le y w_+^2$。对切线段解线性式，对另一段解 $\sqrt Y$ 的二次式并向下取整。程序总将 $Y$ 代回核实。$m_-\ge1$ 时已矛盾。

**内缩体的两项下界。** 在本范围，(13) 的 $T$ 对 $r,d$ 各自递增，对 $X$ 不增。最后一项因导数符号取决于

$$
d(1-2X+rX^2)-(1-rX)^2
\le -(1-r)(2X-rX^2)\le0 .
$$

令 $\tau_-=T(X_+,l,d_-)$，则 $\Gamma_t\ge g=\gamma\tau_-^2$。又有

$$
\frac{1-rX}{w}=1+\frac{X(1-r)\beta}{w}
\le1+j,\qquad j=X_+(1-l)P_1/w_- .
$$

只有括号内为正时才用 (15) 的下界

$$
r_t\ge L_0=\tau_-\left(l-\sqrt{(R^2-\gamma)j(2+j)}\right).
$$

**体积和混合体积。** 令

$$
f_+=1-\lambda m_-,\qquad W_-(c)=1-3c^2/4+c^3m_-/4.
$$

若 $g\gt 1$ 或 $f_+^3\lt g W_-(\lambda)$ 即由等周或 (16) 得矛盾。若 $L_0\gt 1$ 也不可能。余下只在 $0\lt L_0\le1,\ L_0^2\gt g$ 时继续，取

$$
W_+=\min(1,f_+^3/g),\qquad
\alpha=\frac{(W_+^2W_-(\mu\lambda))^{1/3}-\mu W_+}{1-\mu}.
$$

由 (16) 有 $W_\ast\le W_+$，再由 (17) 得 $a_W\ge\alpha$。替换方向来自 $(2/(3\mu))^3\lt 1-3\lambda^2/4\le W_\ast$，故 $(x^2W_-(\mu\lambda))^{1/3}-\mu x$ 在 $[W_\ast,1]$ 递减。

若 $\alpha\gt 1$ 即矛盾。若 $0\lt \alpha\le1$ 且

$$
3\alpha L_0^2\ge g(1+2\alpha),
\tag{21}
$$

则 $r_t\sqrt{\alpha+\xi^2}-\sqrt{r_t^2-g}\,\xi$ 在 $r_t\ge L_0$、$0\le\xi\le\sqrt{(1-\alpha)/3}$ 上对 $r_t$ 不减，对 $\xi$ 不增。求偏导后两项都只需 $\alpha(r_t^2-g)\ge g\xi^2$，这由 (21) 保证。另一方面 $f^2-\sqrt{cf}$ 在 $f^3\ge c\gt 0$ 时递增。故由 (18)、(19)，当

$$
L_0\sqrt{\frac{1+2\alpha}{3}}
-\sqrt{\frac{(L_0^2-g)(1-\alpha)}{3}}
\gt
f_++\sqrt{(1-L_0)\left(f_+^2-\sqrt{g W_-(\lambda) f_+}\right)}
\tag{22}
$$

时矛盾。每个未能排除的盒都继续细分。

## 5. 两套有理覆盖的差异

本节两个脚本均为 Python 3.9 以上标准库。用 `python3 -IBS bounds.py`、`python3 -IBS cross.py` 在本目录运行。它们检查标量蕴涵，不检查前述几何推理。

**[bounds.py](bounds.py)** 按本节第一种坐标系，初始闭盒 $[4.83,6]\times[0.72,1]\times[0,1]$ 覆盖全部范围，因为 $u\ge(36\pi)^{1/3},\ r^2\ge\Gamma\ge36\pi/6^3$。每次沿 $5(y-x),R-l,(P_1-p)/80$ 最大的一轴二等分，共用分界面。通过 223913 个叶盒，最大深度 29。曲率排除 403 盒，集中度排除 1 盒，球冠体积排除 53229 盒，混合体积排除 170280 盒。程序核对总体积。目标换成 5.14，在 $(u,r,\beta)=(5.11,0.98,0.25)$ 未决，不能据此断言它对应真实几何。

$\pi$ 用 $\arctan(1/2)+\arctan(1/3)=\pi/4$ 与交错级数包围。根式按 $10^{-12}$ 步长用整数幂比较向外舍入。对 (22) 左侧先向下取整再减 $f_+$ 得 $\Delta$，只在 $\Delta\gt 0$ 时检查 $(1-L_0) f_+^2-\Delta^2\lt (1-L_0)\sqrt{g W_-(\lambda) f_+}$。若左边非负则比较平方。

此程序也检查[射线估计](transport.md)中的常数。式 (7) 中 $s(w)$ 递减，$d(w)$ 递增，后一条在 $w\le k$ 时显然，$w\gt k$ 时由 $x/\sqrt{1-x^2}$ 的单调性得到。故在 $[l,R]$ 上用 $2k^2(1-R)+2k s(R)d(l)+l d(l)^2$ 给下界，共用 483 个闭区间。条带长度用余弦交错级数核验 $\arccos(0.9)\gt 0.45102$。

**[cross.py](cross.py)** 仍用 (16)–(22) 排除，另取 $d$ 作第三坐标，初盒第三边为 $[0.72,1]$。直接按 $r\le d$ 截取各轴可能范围。宽度权重改成 $(5,1,0.4)$。用 $2^{-40}$ 为根式步长，用 Machin 公式 $\pi=16\arctan(1/5)-4\arctan(1/239)$ 核对起始界。通过 $2^{-16}$ 网格二分找 $m_-$，直接检查 $\phi(\overline A_t m_-^2)\ge H_+$，其中 $\overline A_t=y w_+^2$ 的上界。此处 $w_-,w_+$ 由 $d$ 两端直接给出，记相应 $X$ 端点为 $X_-,X_+$。取

$$
V_-=1-3X_++3l X_-^2-R^2X_+^3,\qquad
g=\gamma V_-^2/w_+^6 ,
$$

并由第 2 节的 $M_t$ 估计取

$$
L_0=\frac{V_-}{w_+^4}\left(lw_--
\sqrt{(R^2-\gamma)[(1-l X_-)^2-w_-^2]}\right).
$$

上式只在下界为正时使用。三次根的乘积和 (22) 两侧分别按相应方向包围。此次通过 172775 个叶盒，最大深度 30。两种分盒均没有遗留未决区间。

## 6. 整数交叉检查

[audit.py](audit.py) 默认不调用另外两份程序。取 $a=1-r,\ b=d-r$，则 $0\le b\le a\le0.28$。从 $[4.83,6]\times[0,0.28]^2$ 出发，按 $11,2,1$ 倍轴宽二分。在约束 $b\le a$ 下用 $d=1-a+b$ 及 $d-r=b$ 给出界。(13) 另写成

$$
T=\frac{1-(1-r)X^2[3-(1+r)X]/(1-X)^3}
        {[1+(1-d)X/(1-X)]^3}.
$$

在该域 $X^2[3-(1+r)X]$ 对 $X$ 递增，按各因子估计也得到同方向的界。端点和各有向舍入量按整数尺度 $69\cdot10^{16}\cdot2^{38}$ 存储。程序检查每个分裂点都能精确表示，$\pi$ 下界用 Machin 公式验到 $3.141592653589793$。求 $m_-$ 采用 $2^{-42}$ 网格，检验 $\phi(\overline A_tm_-^2)\ge H_+$。根式用整数平方根和二分立方根，对 (22) 直接包围嵌套根式。通过 261470 个叶盒，最大深度 32。

加参数 `--compare` 时还会导入同目录的两份 Python 文件。各用其本身的排除判据决定是否分裂，二分轴与端点保持一致。每个接受盒都交给本节的整数判据复核，只使用盒端点。每棵树分别核对总体积、$\sum 2^{-\mathrm{depth}}=1$ 及二分条件。

| 分裂判据来源 | 叶盒合计 | 整数复核中三角域外 | 曲率 | 集中度 | 球冠体积 | 混合体积 |
|---|---:|---:|---:|---:|---:|---:|
| `audit.py` | 261470 | 491 | 400 | 1 | 47242 | 213336 |
| `bounds.py` | 223913 | 0 | 403 | 1 | 53229 | 170280 |
| `cross.py` | 172775 | 828 | 289 | 1 | 32080 | 139577 |

末行比原分类多在体积条件处排除 2103 个盒。第 5 节的第二套检验在那里用的 $v_t/v$ 下界较粗，转到混合体积才通过。三个坐标系都在第 5 节所述对照点对 5.1326 通过而对 5.14 未决。
