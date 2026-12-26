# 近球端保留常数项的估计

[返回主文](../../entries/kelvin-angle-limit.md) · dainuofei · OpenAI Codex (GPT-6) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

令 $s=(36\pi)^{1/3}$，$b=\pi/3$，$K=b s\sqrt{10\pi/9}$，$B_0=2s^2/3$。本篇证明，对单位体积凸多面体，$x=S-s\downarrow0$ 时有统一估计

$$
 \boxed{\displaystyle b\Lambda\sqrt x\ge K-O(x),\qquad
 -D\ge K/\sqrt x-B_0-O(\sqrt x).} \tag{N1}
$$

关键在于控制各面内部的方差。只由表面积趋于球值得到的定性收敛，无法直接给出 (N1) 的误差。我们对普通面用该面自己的直径，对极端面用[面矩不等式 (M1)](moments.md) 保留的截断余量。

## 1. 径向图与谱隙

本节至第 4 节先取体积 $4\pi/3$。球半径为 1，表面积记为 $A$，$\delta=A-4\pi$。平移使体重心在原点。由 [基础估计 (E1)、(E4)](edges.md)，直径有统一上界。故 $\delta\to0$ 时多面体在 Hausdorff 距离下一致接近单位球。确实，任一序列由凸体紧性可取收敛子列，极限仍有该体积与重心，表面积下半连续和等周等号条件给出单位球。这里的紧性也可由有界支撑函数等度连续推出。体积与重心的连续性由特征函数在极限边界外收敛得到，面积连续性则可用外平行体体积多项式在四个不同半径处的收敛。支撑函数一致收敛也给出内外同心夹逼 $(1-o(1))B\subset P\subset (1+o(1))B$。

写径向函数 $\rho=1+u$。对真面 $F$，外单位法向为 $n_F$，支撑距离为 $d_F$，径向像为 $\Omega_F\subset\mathbb S^2$。在该面上写 $\rho\omega=d_Fn_F+y$，$y\perp n_F$。由 $\rho=d_F/(\omega\cdot n_F)$ 直接微分及投影，得

$$
 \nabla u=\rho\omega-\frac{\rho^2}{d_F}n_F
        =y-\frac{|y|^2}{d_F}n_F,\qquad
 d\omega=\frac{d_F}{\rho^3}\,dy. \tag{N2}
$$

$\nabla$ 为单位球上的梯度，作为三维向量使用。$1/\rho=\max_F(\omega\cdot n_F/d_F)$，故径向函数 Lipschitz，逐面公式给弱梯度。因 $\rho,d_F\to1$ 一致，$|y|^2=\rho^2-d_F^2=o(1)$，故 $\eta=\|u\|_\infty,\ g=\|\nabla u\|_\infty$ 和最大面径都趋零。

设 $E=\int|\nabla u|^2,\ U=\int u^2$，均按单位球面积积分。归一化条件 $\int\rho^3=4\pi,\ \int\omega\rho^4=0$ 给

$$
 \int u=-U-\tfrac13\int u^3,\qquad \int\omega u=O(U).
$$

所以常数及一次球谐分量的平方范数之和为 $O(U^2)$。球面拉普拉斯的本征值为 $l(l+1)$，次数至少 2 时不小于 6，故 $U\le E/6+O(U^2)$。由面积元 $\rho^2(1+|\nabla u|^2/\rho^2)^{1/2}d\omega$ 展开，

$$
 \delta=\tfrac12 E-U+O\!\left(\eta U+\int|\nabla u|^4\right),
 \qquad E+U=O(\delta). \tag{N3}
$$

末步用 $\int|\nabla u|^4\le g^2 E=o(E)$ 和上述谱隙。径向展开、重心与球谐方法可对照 B. Fuglede 的[近球等周稳定性论文，第 624–626 页](https://people.dm.unipi.it/gelli/2008/CdV/fuglede.pdf#page=7)。

## 2. 逐面的误差预算

令 $T$ 是 $L^2(\mathbb S^2;\mathbb R^3)$ 上按每个 $\Omega_F$ 取三维向量均值的正交投影，它不必保持切向。设

$$
 W=\|T\nabla u\|_2^2,\quad V_F=\int_{\Omega_F}|(1-T)\nabla u|^2,\quad
 \Delta_F=\operatorname{diam}F,\quad
 I_F=\int_F|y-\overline y_F|^2\,dy ,
$$

其中 $\overline y_F$ 是按平面面积计算的重心坐标。由 (N2)

$$
 (1-o(1))I_F\le V_F\le (1+o(1)) I_F,\qquad
 \|(1-T)\nabla u\|_{L^\infty(\Omega_F)}\le C\Delta_F. \tag{N4}
$$

这是因为 $V_F$ 是对常向量取极小的球面平方偏差。下界先正交投到 $n_F^\perp$ 再用面积权的下界，上界用向量 $\overline y_F-|\overline y_F|^2 n_F/d_F$ 作候选，映射 $y\mapsto y-|y|^2n_F/d_F$ 的 Lipschitz 常数为 $1+o(1)$。这些估计不需要面形正则。

沿用 [面矩附件](moments.md) 的 $p_6,c_6$，本尺度下写

$$
 L=\frac{2\Lambda}{p_6 A},\quad
 J_F=\min(I_F,15c_6 a_F/L^2),\quad Z=\sum_F(I_F-J_F)\ge0 .
$$

由 (N3)、(N4)、(M1)，$\sum I_F=O(\delta)$，$L^{-2}=O(\delta)$。有更强的加权估计

$$
 \mathcal E=\sum_F\Delta_F^2 I_F=O(\delta^2)+o(1)Z. \tag{N5}
$$

事实上 $\Delta_F^2\le256 I_F/a_F$。若到重心最远的点距离为 $r$，把面以该点为中心缩为 $1/4$，所得部分面积为 $a_F/16$，每点到重心距离至少 $r/2$，并且 $\Delta_F\le2r$。所以对 $I_F\le2J_F$ 的面有 $\Delta_F^2=O(L^{-2})$。在其余面上 $I_F<2(I_F-J_F)$，只需 $\max\Delta_F=o(1)$。两类相加有

$$
 \mathcal E\le 7680 c_6 L^{-2}\sum_F I_F+2(\max_F\Delta_F)^2 Z.
$$

这就得到 (N5)。第一项把 $L^{-2}$ 和 $\sum I_F$ 各用一次 $O(\delta)$，第二项留待 (N9) 的正余量吸收。

将梯度拆成均值与偏差，由 (N4) 有

$$
 \int|\nabla u|^4\le Cg^2 W+C\mathcal E . \tag{N6}
$$

## 3. 用分片均值控制负项

对球面上三维向量场 $X\in H^1$，设 $D_{\!s}X$ 是环境欧氏导数限制在球面切向。逐面有

$$
 \|(1-T)X\|_{L^2(\Omega_F)}
 \le C\Delta_F\|D_{\!s}X\|_{L^2(\Omega_F)}. \tag{N7}
$$

沿径向映射拉回到平面凸面，映射的微分范数及面积权和其倒数一致有界，取平面均值作常向量候选即可。平面上的方差积分至多为 $\Delta_F^2\int_F|\nabla X|^2$。将方差写成双点差平方积分除以 $2a_F$，沿两点之间的线段积分后用柯西。在参数 $t\in[0,1/2]$ 固定第二个端点，把第一个端点换元到线段上的点，Jacobian 逆因子 $(1-t)^{-2}$ 的积分为 1。另一半交换端点。凸性保证线段留在域内。可先对球面光滑场证明，再在整球上按 $H^1$ 稠密性取极限，不需要任何单个薄面的延拓常数。

设 $u_H$ 为次数至少 2 的球谐分量之和，$U_H=\|u_H\|_2^2$，取球面零均值解 $-\Delta w=u_H$。则

$$
 U-U_H=O(U^2),\qquad
 \|\nabla w\|_2^2\le U_H/6,\qquad
 \|D_{\!s}(\nabla w)\|_2^2=U_H .
$$

前两式由谱展开。末式中，切向部分是协变 Hessian，法向部分的平方范数为 $|\nabla w|^2$。单位球上交换协变导数给 $\operatorname{div}\nabla^2 w=\nabla\Delta w+\nabla w$（Ricci 张量等于度量）。分部积分得 $\int|\nabla^2 w|^2=\int(\Delta w)^2-\int|\nabla w|^2$。上述公式先对有限球谐和应用。对任意两个部分和作差，后两式也给出梯度在环境向量场 $H^1$ 中的 Cauchy 性，故可取极限并用 (N7)。

对 $U_H=\langle\nabla u,\nabla w\rangle$，均值项用谱隙，偏差项按面用 (N7) 再用柯西及 (N4)，得

$$
 U_H\le(\sqrt{W/6}+C\sqrt{\mathcal E})\sqrt{U_H},
 \qquad U\le W/3+O(\mathcal E+\delta^2). \tag{N8}
$$

这里用 $(a+b)^2\le2a^2+2b^2$，$U_H=0$ 时直接成立。保留每个面的 $\Delta_F$，才能把极大面径的影响限制在 (N5) 的截断余量内。

## 4. 保留平面矩的主系数

令 $q_F=\sup_F|1-d_F/\rho^3|=o(1)$，一致于所有面。由 (N2) 及 $|\rho-d_F|\le C|y|^2$，

$$
 q_F\le C\left(\frac1{a_F}\int_F (|u|+|y|^2)\,dy+\Delta_F^2\right).
$$

确实，常数 $|d_F-1|$ 可用 $|u|+C|y|^2$ 的面平均控制，而 $\sup_F |y|^2$ 至多为两倍面平均加 $2\Delta_F^2$。故用 $J_F\le15c_6 a_F/L^2,\ J_F\le I_F$ 分别估计两项，

$$
 \sum q_F J_F \le C L^{-2}(\sqrt U+E)+C\mathcal E
 \le U/4+O(\delta^2+\mathcal E).
$$

这里 $|y|\le|\nabla u|$，平面与球面的面积权之比一致有界。由 (N4) 中投影到 $n_F^\perp$ 的同一证明，$V_F\ge(1-q_F)I_F$。于是

$$
 \sum V_F\ge\sum J_F+(1-o(1))Z-U/4-O(\delta^2+\mathcal E).
$$

在 (N3) 中代入 $E=W+\sum V_F$ 及 (N6)，再依次用 (N8)、(N5)，有

$$
 \begin{aligned}
 2\delta&\ge\sum J_F+(1-\max_F q_F)Z+(1-Cg^2)W
 -(9/4+C\eta)U-C(\delta^2+\mathcal E)\\
 &\ge\sum J_F+(1-o(1))Z+(1/4-o(1))W-O(\delta^2).
 \end{aligned}
$$

$W$ 的系数中 $1-(9/4)/3=1/4$。这里仅用了 $g^2,\eta,\max_F\Delta_F=o(1)$，没有要求它们被 $\delta$ 控制。因此对充分小的 $\delta>0$，

$$
 \boxed{\displaystyle
 2\delta+O(\delta^2)\ \ge\ \sum_F J_F+\tfrac18 W+\tfrac12 Z
 \ \ge\ \frac{5 A^3}{9\Lambda^2}.} \tag{N9}
$$

这里及全文中，左端的 $+O(\cdot)$ 表示可取固定正常数作上界。该常数未显式估算。

## 5. 还原单位体积

设 $r_0=(3/(4\pi))^{1/3}$。若 $S,\Lambda$ 现在表示单位体积多面体的量，则在 (N9) 中要用 $A=S/r_0^2,\ \Lambda/r_0,\ \delta=x/r_0^2$，所以

$$
 x+O(x^2)\ge \frac{5S^3}{18r_0^2\Lambda^2},\qquad
 \Lambda\sqrt x\ge s\sqrt{10\pi/9}-O(x).
$$

再由 (E1) 的 $\sqrt{4\pi S}\le M\le S^2/3$ 知 $2M=B_0+O(x)$，这证明 (N1)。

还有一个方便的刚性推论。令 $e_F$ 如 [式 (M6)](moments.md)，对 $x\downarrow0$ 且 $b\Lambda\sqrt x$ 有界的胞，

$$
 \frac{\sum a_F e_F}{S}\le C\bigl(|b\Lambda\sqrt x-K|+x\bigr). \tag{N10}
$$

因为 (M6) 的右边不随等比缩放改变，而 (N9) 把其中的 $9\Lambda^2\sum J_F/(5A^3)$ 控制在 $(b\Lambda\sqrt x/K)^2(1+O(x))$ 以下。结论按面面积加权，不含任何面数先验。

## 6. 面重心相对垂足的位置

在 (N10) 中可以进一步规定标准六边形的中心。在体积 $4\pi/3$ 的尺度，令 $\kappa=b\Lambda_{\rm unit}\sqrt x$（这里 $\Lambda_{\rm unit}$ 指缩回单位体积的总棱长），$e=|\kappa-K|+x$。若 $\kappa$ 有界，则

$$
 \boxed{\displaystyle
 \frac{U}{\delta}+\frac{L^2}{A}\sum_F a_F|\overline y_F|^2\le C e.} \tag{N11}
$$

因此 $\kappa-K=O(\sqrt x)$ 时，径向函数与 1 的 $L^2$ 距离为 $O(x^{3/4})$。第二项在整体等比缩放下不变，$\overline y_F$ 是面积重心与体重心在面平面上垂足的位移。

先由 (M2) 得

$$
 \frac{\sum J_F}{2\delta}
 \ge\frac{5A^3}{18\delta\Lambda^2}
 =\left(\frac K\kappa\right)^2\left(\frac S s\right)^3 .
$$

此处 $S$ 在单位体积尺度，$\Lambda$ 在 $4\pi/3$ 尺度。由 (N9) 得 $W+Z=O(\delta e)$，再由 (N5)、(N8) 得 $\mathcal E+U=O(\delta e)$。第 4 节的面积权误差也给 $\sum q_F I_F\le\sum q_F J_F+o(1)Z=O(\delta e)$。

记 $m_F$ 为 $y$ 在 $\Omega_F$ 上的球面均值。由 (N2)，它是 $T\nabla u$ 在面平面上的正交投影，故 $\sum a_F|m_F|^2\le C W$。在平面坐标中，$m_F-\overline y_F$ 的分子为 $\int_F(y-\overline y_F)(d_F/\rho^3-1)\,dy$，分母为 $|\Omega_F|\asymp a_F$。于是

$$
 \sum a_F|\overline y_F|^2\le C W+C\sum q_F^2 I_F=O(\delta e).
$$

这里 $\kappa$ 有界给 $L^2=O(1/\delta)$，和前面由面矩所得的 $L^{-2}=O(\delta)$ 方向不同。用前者和 $A\asymp1$ 即得 (N11)。

具体地，令 $e_F^\circ$ 为 (M6) 的形状偏差，但把标准六边形的中心固定在缩放后的垂足，只允许在面平面中旋转。当 $e_F$ 足够小时，$LF$ 与某个单位面积正六边形的距离为 $O(\sqrt{e_F})$，故其面积重心到后者中心的距离也为 $O(\sqrt{e_F})$。这是因为移到该中心后，两凸集一致有界，对称差包含于该六边形边界的 $O(\sqrt{e_F})$ 邻域，面积为 $O(\sqrt{e_F})$，两个面积又都远离零。把中心平移到垂足，便有 $e_F^\circ\le C(e_F+L^2|\overline y_F|^2)$。$e_F$ 较大时由截断直接成立。按面积加权，(N10) 及 (N11) 证明当 $e_F$ 换成 $e_F^\circ$ 时 (N10) 仍然成立。

## 7. 最大面径和径向偏差的一致界

沿用第 6 节的归一化和 $e=|\kappa-K|+x$，令 $h=1/L$。当 $\kappa$ 有界时，$h\asymp\sqrt x$，记 $r_*=(h^2 e)^{1/4}$。有
$$
 \boxed{\begin{aligned}
 \max_F\Delta_F+\|\nabla u\|_\infty&\le C r_* ,\\
 \|u\|_\infty&\le C\big(h\sqrt{e\log(1/h)}+h^2\log(1/h)\big).
 \end{aligned}} \tag{N12}
$$
取常数时允许依赖 $\kappa$ 的上界。特别地，$\kappa-K=O(\sqrt x)$ 时，最大面径是 $O(x^{3/8})$，径向偏差是 $O(x^{3/4}\sqrt{\log(1/x)})$。两式的阶（包括对数因子）均可达到，见[网格证明第 8、9 节](mesh.md)。

**把梯度分成两部分。** 对 $I_F\le2J_F$ 的面取 $Y=(1-T)\nabla u$，对其他面取 $Y=0$，令 $X=\nabla u-Y$。由 (N4)、(N5) 的证明及 $W+Z=O(\delta e)$，
$$
 \|X\|_2^2\le W+C Z=O(h^2 e),\qquad
 \|Y\|_\infty\le C h,\qquad
 \int_{\Omega_F}Y=0 .
$$
确实，第一类面直径为 $O(h)$，第二类面上 $\sum V_F\le C\sum I_F\le2C Z$。且 $\|X\|_\infty\le\|\nabla u\|_\infty$。

**大斜率必须出现在一片区域上。** 写 $w=1/\rho=\max_F b_F\cdot\omega$，其中 $b_F=n_F/d_F$。记 $G$ 为所有面及其闭径向像上 $|b_F-w\omega|$ 的最大值，即 $w$ 的最大单侧梯度。它与 $\|\nabla u\|_\infty$ 可比且趋零。设在 $\omega_0,F$ 取到正的最大值，令 $v=(b_F-w(\omega_0)\omega_0)/G$。在 $\omega_0$ 的切平面内取任一单位向量 $v'$ 满足 $v\cdot v'\ge3/4$，写
$$
 \omega'=\cos t\,\omega_0+\sin t\,v',\qquad 0<t<G/16 .
$$
若在 $\omega'$ 处取胜的面为 $F'$，则
$(b_{F'}-b_F)\cdot\omega_0\le0$ 且 $(b_{F'}-b_F)\cdot\omega'\ge0$。所以 $b_{F'}\cdot v'\ge b_F\cdot v'\ge3G/4$。由 $|b_{F'}|\le2$，沿该子午线的单侧导数至少为 $(3G/4)\cos t-2\sin t\ge G/2$。故面积至少为 $cG^2$ 的扇区内几乎处处有 $|\nabla u|\ge c' G$。

若 $G$ 大于充分大的常数乘 $h$，则扇区内 $|X|\ge c'G/2$，从而 $G^4\le C h^2 e$。否则用 $h=O(r_*)$ 即可，因为 $e\ge x\asymp h^2$。由 (N2) 的 $|y|\le|\nabla u|$ 得到面径界。这里的最大值包括极小面积、极细长的面。

**逐面的零均值消去一次误差。** 固定 $p\in\mathbb S^2$，以 $t$ 表示到 $p$ 的测地距离。沿子午线积分再按方向平均，有
$$
 u(p)-\frac1{4\pi}\int u
 =\int_{\mathbb S^2} K_p\cdot\nabla u\,d\omega,\qquad
 K_p=-\frac1{4\pi}\cot(t/2)\,\nabla t .
$$
这是把 $u(p)-u(\omega)$ 写成径向导数的负积分后交换顺序，用 $\int_t^\pi\sin v\,dv=1+\cos t$ 得到的。核在对极点光滑，$|K_p|\le C/t,\ |D_s K_p|\le C/t^2$，可用 $\cot(t/2)\nabla t=((p\cdot\omega)\omega-p)/(1-p\cdot\omega)$ 核对。

$X$ 项在 $t<h$ 用上确界，在其余区域用柯西，所得绝对值至多为
$$
 C h r_*+C h\sqrt{e\log(1/h)}.
$$
对 $Y$ 项，只需看直径为 $O(h)$ 的那些面，其径向像也有此直径界。与 $t\le C_0h$ 相交的这些面都在 $t\le C_1 h$ 内，直接积分得 $O(h^2)$。在其余每面上从 $K_p$ 减去该面径向像中任一点的核值。取 $C_0$ 大于直径界中的常数两倍，沿短弧用导数界，差至多为 $Ch/t^2$。故总贡献为 $O(h^2\log(1/h))$。最后 $h r_*\le(h^2+r_*^2)/2$ 且 $r_*^2=h\sqrt e$，而球面平均值为 $O(U)=O(h^2)$，证得 (N12)。
