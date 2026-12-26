# 单胞化、余项和近极值多重集

[返回主文](../../entries/kelvin-angle-limit.md) · dainuofei · OpenAI Codex (GPT-6) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

设 $x=S-s$ 是单位体积凸多面体的面积超额，$s=(36\pi)^{1/3}$。平均 $S$ 的下确界 $R_n$ 取遍 $n$ 个这种胞组成的多重集，唯一联合约束为 $\sum D_i\ge0$。记 $y^+=\max(y,0)$，并取

$$
 b=\pi/3,\quad d=\pi/(9\sqrt3),\quad K=b s\sqrt{10\pi/9},\quad
 B_0=2s^2/3,\quad a=(K/(16d))^{2/5},\quad A_0=\frac{B_0}{8da}.
$$

以下 $N=n-1,\ t=N^{-1/5}$。本篇都在 $n\to\infty$ 的意义下使用大 $O$。核心比较是

$$
 \boxed{\displaystyle R_n=s+\frac{N m_N-s}{n}+O(n^{-11/5}),\qquad
 m_N=\inf_P w_N(P),\quad
 w_N(P)=x+\sqrt{\frac{(-D)^+}{dN}} .} \tag{R1}
$$

这里 $P$ 只取一个胞，不约束其 $D$ 的符号。该式对近极值的形状也有含义。下确界无需取到。[阈值证明 (T7)](threshold.md) 另给保留大胞最优供给曲线的精确公式。本篇前六节只需 (E3)、(E5) 给出的大胞双侧估计，可独立于供给曲线凸性和有限阈值阅读。最后两节再用精确公式、支撑线和大胞误差的增量界。

## 1. 单胞目标的尺度

令 $z=x/t^2,\ \kappa=b\Lambda\sqrt x$。由[近球估计 (N1)](near-sphere.md) 和 $2M=B_0+O(x)$，当 $z$ 处在 $(0,\infty)$ 的任意固定紧子区间时，$D<0$ 且

$$
 \frac{w_N(P)}{t^2}
 =z+\sqrt{\frac{\kappa}{d\sqrt z}-\frac{B_0}{d}t+O(t^3)},\qquad
 \kappa\ge K-O(t^2). \tag{R2}
$$

设 $\psi(z)=z+\sqrt{K/d}\,z^{-1/4}$。它在唯一极小点 $a$ 取值 $5a$，且 $\psi''(a)=5/(4a)$。取 [球面网格 (G1)](mesh.md) 中 $h=\sqrt{72a/(5s)}\,t$，即得 $z=a+O(t^{2/3}),\ \kappa=K+O(t)$。因 $\psi'(a)=0$，代入 (R2) 给 $m_N/t^2\le5a+O(t)$。

任取 $w_N/t^2$ 有上界的胞，必有 $z$ 有上界。此时由 (N1) 知 $-D\ge K/(2t\sqrt z)$，故 $z$ 也有正下界，且 $-D\asymp t^{-1}$。可在这一紧区间上用 (R2) 得到

$$
 w_N/t^2\ge\psi(z)-\frac{B_0 t}{2\sqrt{dK}}z^{1/4}-O(t^2)
 \ge 5a-A_0t-O(t^2).
$$

末步用 $\psi(z)-5a\ge c(z-a)^2$ 及 $t|z^{1/4}-a^{1/4}|\le C t|z-a|$，并代 $K=16d a^{5/2}$。于是

$$
 5a-A_0 t-O(t^2)\le m_N/t^2\le 5a+O(t). \tag{R3}
$$

## 2. 从单胞到多重集，并反向比较

**上界。** 取 $w_N(P)\le m_N+t^{11}$ 的胞，复制 $N$ 次。令 $F=N(-D)\asymp t^{-6}$。由[尖针构造 (E5)](edges.md)，加一根 $D\ge F$ 的正三棱锥，面积为 $\sqrt{F/d}+O(F^{-1})$。所以

$$
 n(R_n-s)\le N m_N-s+O(t^6),
$$

其中 $N t^{11}=t^6$。这里保留了大胞自身也要扣除一次球面积的 $-s$。

**下界。** 只需考虑 $\sum x_i\le C N t^2$ 的可行多重集，取足够大的固定 $C$ 即可，因上面已有这种竞争者。取最大 $x_i$ 对应的指标 $j$，写 $X=x_j,\ S_j=X+s$。先证明

$$
 X\asymp Nt^2=t^{-3}. \tag{R4}
$$

至少半数胞有 $x_i\le 2Ct^2$，由 (N1) 给出的 $(-D_i)^+$ 之和至少为 $cN/t$。另一方面 $D\ge0$ 的胞有 $x\ge c_0>0$（由 (N1) 即够），所以由 (E2) 有 $D^+\le C' x^2$。总约束给 $cN/t\le C' X\sum x_i$，从而有 (R4)。这一步还没有假设最大胞的 $D$ 为正。

令 $T=\sum_{i\ne j,\ D_i\ge0}x_i$。由 (E3)，$D_j^+\le d S_j^2+3000/S_j$。同理每个其余的非负胞有 $D_i\le d x_i^2+C''x_i\le(d X+C'')x_i$，用到了 $x_i\ge c_0$。写

$$
 Y=\frac1{\sqrt{dN}}\sum_{i\ne j}\sqrt{(-D_i)^+}.
$$

柯西、总约束、再对平方根用切线，得到

$$
 \begin{aligned}
 Y&\le\sqrt{\frac1d\sum_i D_i^+}\\
 &\le\sqrt{S_j^2+\frac{3000}{d S_j}+(X+C''/d)T}\\
 &\le S_j+O(S_j^{-2})+.6T .
 \end{aligned} \tag{R5}
$$

最后系数可用 $.6$ 是因为 $(X+C''/d)/(2S_j)\to1/2$。对 $i\ne j$ 写 $r_i=w_N(P_i)-m_N\ge0$。若 $D_i\ge0$ 则 $r_i=x_i-m_N\ge.75x_i$，因 $m_N=O(t^2)$。故

$$
 \sum_i x_i-Nm_N+s
 =\sum_{i\ne j} r_i+S_j-Y
 \ge .2\sum_{i\ne j} r_i-O(t^6). \tag{R6}
$$

这样其他大胞的正 $D$ 所能减少的用量，已由这些胞的面积超额支付。两侧除以 $n$，证明 (R1)。尤其在 $O(n^{-11/5})$ 的精度内，可只考察 $n-1$ 个相同胞加一个正三棱锥。

由 (R3) 立即得到

$$
 s+5a n^{-2/5}-A_0 n^{-3/5}-O(n^{-4/5})
 \ \le R_n\le\
 s+5a n^{-2/5}+O(n^{-3/5}). \tag{R7}
$$

## 3. 第二项还缺哪一个量

用单胞面积和总棱长定义修正量

$$
 J(t)=\inf_{\substack{|P|=1\\a/2\le z\le 2a}}
 \left[
 \frac5{8a}(z-a)^2+\frac{2a}{K}(\kappa-K)
 \right],\qquad z=\frac{S-s}{t^2},\quad \kappa=b\Lambda\sqrt{S-s}.
$$

则 $-O(t^2)\le J(t)\le O(t)$，并有

$$
 \boxed{\displaystyle
 n^{3/5}(R_n-s-5a n^{-2/5})
 = -A_0+\frac{J(t)}t+O(\sqrt t).} \tag{R8}
$$

事实上第 1 节的构造和 (N1) 直接给 $J$ 的两界。逼近 $J(t)$ 至 $t^2$ 以内的胞有 $|z-a|=O(\sqrt t),\ |\kappa-K|=O(t)$。对逼近 $m_N/t^2$ 至 $t^2$ 以内的胞也如此，先用第 1 节的强凸下界，再将 $w_N/t^2\le5a+O(t)$ 与 (R2) 比较，平方后求出 $\kappa$ 的上界。两组胞最终都在规定区间内。在这些范围将 (R2) 的光滑函数在 $(a,K,0)$ 处展开，有

$$
 w_N/t^2=5a-A_0t+\frac5{8a}(z-a)^2+\frac{2a}{K}(\kappa-K)+O(t^{3/2}).
$$

双向代入下确界，再用 (R1) 以及 $N=n-1$，得 (R8)。所以第二项系数是否存在，等价于 $J((n-1)^{-1/5})/(n-1)^{-1/5}$ 是否收敛。[曲率附件 (C1)](curvature.md) 进一步证明 $\kappa-K\ge c_*\sqrt x$。代入上式的下确界，$J(t)/t$ 最终至少为 $(2a/K)c_*\sqrt{a/2}>0$，从而排除第二项系数等于 $-A_0$。

## 4. 近极值多重集的必要形状

对任意可行序列令

$$
 \gamma=t+\left|n^{2/5}(\bar S-s)-5a\right|\to0.
$$

还是令 $j$ 为面积最大的胞，$z_i=x_i/t^2$，$e_{i,F}$ 为 [式 (M6)](moments.md) 中在胞 $i$ 上定义的截断形状偏差平方。也可用 [式 (N11) 后的加强版](near-sphere.md)，将正六边形中心固定在胞体重心到该面平面的垂足上。则

$$
 \begin{aligned}
 &\frac1N\sum_{i\ne j}|z_i-a|=O(\sqrt\gamma),\qquad
 \frac{S_j}{Nt^2}=4a+O(\sqrt\gamma),\qquad D_j/S_j^2=d+O(\gamma),\\
 &\frac1N\sum_{i\ne j}\frac1{S_i}\sum_F a_{i,F} e_{i,F}=O(\gamma).
 \end{aligned} \tag{R9}
$$

**面积与唯一大胞。** 由 (R3)、(R6)，$N^{-1}\sum_{i\ne j}r_i/t^2=O(\gamma)$，且 $T/(Nt^2)=O(\gamma)$。对每个 $i\ne j$ 有

$$
 \min\{(z_i-a)^2,|z_i-a|\}\le C(r_i/t^2+t). \tag{R10}
$$

当 $w_N(P_i)/t^2$ 小于某个固定大数时，$z_i$ 位于固定紧子区间，用第 1 节的 $\psi$ 强凸性。否则 $r_i/t^2$ 至少为 $w_N(P_i)/(2t^2)$，并可直接控制 $|z_i-a|$。平均并用柯西即得第一式。由总超额为 $(5a+O(\gamma))Nt^2$ 得第二式。也有 $\max_{i\ne j}x_i/(Nt^2)\to0$，因为 $\max_{i\ne j}z_i\le a+\sum_{i\ne j}|z_i-a|$。

**正 $D$ 的集中。** 由 (R6) 的恒等式部分有 $Y=S_j+O(\gamma Nt^2)$。用 (R5) 第一行，扣去其余胞的 $D_i^+$ 之和至多 $(d X+C'')T=O(\gamma S_j^2)$，得 $D_j^+\ge d S_j^2-O(\gamma S_j^2)$。所以 $D_j>0$，再用 (E3) 即得第三式。[尖针形状定理](edges.md) 因而适用于这个唯一占主阶的胞。

**其余胞的面。** 平均形状项的每一项至多为 1，故 $r_i/t^2>1$ 者贡献 $O(\gamma)$。其余胞的 $z_i$ 位于固定紧子区间，令 $v_i=\sqrt{t(-D_i)/d}$。由 (R2)、(R3) 和 $\psi(z_i)\ge5a$，

$$
 -O(t)\le v_i-\sqrt{K/d}\ z_i^{-1/4}
 =r_i/t^2+m_N/t^2-\psi(z_i)\le r_i/t^2+O(t).
$$

两项都一致有界。平方并用 $2M_i=B_0+O(t^2)$，得 $|\kappa_i-K|\le C(r_i/t^2+t)$。代入 [近球形状界 (N10) 及其加强版](near-sphere.md)，再按胞平均即得最后一式。

这相当于先在 $i\ne j$ 中均匀抽一个胞，再在其中按面积抽一个面。直接按其余所有面的面积抽样也给 $O(\gamma)$，因为 $S_i=s+x_i$，截断偏差至多为 1，且 $N^{-1}\sum_{i\ne j}x_i=O(t^2)$。两种抽法都给 $z_i\to a,\ \kappa_i\to K$ 依概率成立。若 $L_i$ 表示 (M6) 在单位体积胞上的缩放因子，那么

$$
 tL_i=\frac{2\kappa_i}{b p_6 S_i\sqrt{z_i}}
 \ \longrightarrow\ \frac{2K}{b p_6 s\sqrt a}
 \quad\text{依概率}.
$$

故在典型面趋于全等正六边形的定性结论中，也可用共同尺度。这些估计未给出按面数抽样的结论。特别地，若达到 (R7) 的 $O(n^{-3/5})$ 精度，面积加权、再按胞平均的形状偏差平方即为 $O(n^{-1/5})$。

## 5. 哪些单胞能决定第二项

还可以去掉 (R8) 的移动区间，把第二项下极限和全极限问题分开。取 [式 (C1)](curvature.md) 的 $x_*$，只考虑 $0<x<x_*$ 的单位体积凸多面体。定义

$$
 \xi(P)=x^{-1/4},\qquad
 c(P)=\frac{\kappa-K}{\sqrt x}=b\Lambda-\frac{K}{\sqrt x},\qquad
 c_\infty=\lim_{\eta\downarrow0}\inf_{0<x<\eta}c(P).
$$

由 (C1) 和 (G1)，$0<c_\infty<\infty$。令 $u_n=a^{-1/4}(n-1)^{1/10}$，对实数 $u$ 定义

$$
 H(u)=\inf_{0<x<x_*}\left\{c(P)+5K(\xi(P)-u)^2\right\}.
$$

那么

$$
 \boxed{\displaystyle
 8da\, n^{3/5}(R_n-s-5a n^{-2/5})=H(u_n)-B_0+O(1/u_n).} \tag{R11}
$$

固定 $u=(at^2)^{-1/4}$。把 (R8) 中 $J$ 的被极小化式乘以 $8da/t$，用 $z=a(u/\xi)^4,\ K=16da^{5/2}$，恰得

$$
 \frac{5K}{16}\,u^2\big((u/\xi)^4-1\big)^2+(u/\xi)^2 c(P).
$$

在 $J$ 的区间中，$\xi/u$ 落在固定正紧区间。(G1) 中取第 1 节的 $h$，给出 $|\xi-u|=O(t^{1/6})=o(1),\ c(P)=O(1)$ 的竞争者，因为 $\xi/u=(a/z)^{1/4}$。因此上述式子和 $H$ 中的式子在各自逼近下确界至 $1/u$ 以内时，都有 $|\xi-u|=O(1),\ c(P)=O(1)$，因为 $c(P)\ge0$。对大 $u$，这些胞同时满足两个下确界的限制。将 $(1+(\xi-u)/u)^{-4}$ 展开，第一项为 $5K(\xi-u)^2+O(1/u)$，第二项为 $c(P)+O(1/u)$。双向取下确界得到 (R11)。

特别地，

$$
 \boxed{\displaystyle
 \liminf_{n\to\infty} n^{3/5}(R_n-s-5a n^{-2/5})
   =\frac{c_\infty-B_0}{8da}.} \tag{R12}
$$

**全极限存在的充要条件**为对每个 $\epsilon>0$，集合

$$
 E_\epsilon=\{\xi(P):0<x<x_*,\ c(P)\le c_\infty+\epsilon\}
$$

满足 $\operatorname{dist}(u,E_\epsilon)\to0$（实数 $u\to\infty$）。

确实，$H$ 在充分大的半轴上一致有界，在距离不超过 1 的两点间有统一 Lipschitz 界。取一个点的任意近极小胞，因 $|\xi-u|=O(1)$，用同一个胞在另一点比较平方项，再反向比较即可。因此 $u_{n+1}-u_n\to0$ 保证离散取样和实变量有同一组极限点。该组是闭区间，允许退化成一点，理由是连续性和介值定理。其下端是 $c_\infty$。下界用 $|\xi-u|=O(1)$，上界取 $\xi(P)\to\infty,\ c(P)\to c_\infty$ 的胞并令 $u=\xi(P)$。这就证得 (R12)。若 $H(u)\to c_\infty$，则每个近极小胞必有 $c(P)\to c_\infty$ 且 $|\xi-u|\to0$，得到必要条件。反过来用 $E_\epsilon$ 中距离趋零的点作比较，再令 $\epsilon\downarrow0$ 即可。

所以，一个稀疏的优良单胞序列就可能决定下极限。若要由同样的单胞代价得到全极限，还需要控制它们在 $(S-s)^{-1/4}$ 坐标中的间隔。由 [式 (G9)](mesh.md)，放宽为 $c(P)$ 不超过某个充分大的常数后，每一个足够大的实数坐标都能达到。

## 6. 相邻两个胞数的差

即使第二项是否收敛还未知，已有

$$
 \boxed{\displaystyle R_n-R_{n+1}=2a\,n^{-7/5}+O(n^{-3/2}).} \tag{R13}
$$

这个式子不能直接对带 $O(n^{-3/5})$ 余项的展开作差得到。写 $B(P)=\sqrt{(-D)^+/d}$，则 $w_N=x+B(P)N^{-1/2}$。取 $P_N$ 满足 $w_N(P_N)\le m_N+t^{11}$。由 (R3) 及第 3 节对 $z$ 的定位，

$$
 B(P_N)=\sqrt N\,t^2(4a+O(\sqrt t))=N^{1/10}(4a+O(N^{-1/10})).
$$

对 $N+1$ 也有相同估计。令 $\Delta=N^{-1/2}-(N+1)^{-1/2}$。在两个下确界中交叉代入所选的胞，得

$$
 B(P_N)\Delta-t^{11}\le m_N-m_{N+1}\le B(P_{N+1})\Delta+t^{11}.
$$

用 $\Delta=\tfrac12 N^{-3/2}+O(N^{-5/2})$ 即得所需的相邻差主项。最后由 (R1)，$R_n-s=m_N-(s+m_N)/n+O(n^{-11/5})$，其中中间一项的相邻差为 $O(n^{-2})$。这证明了 (R13)。对具体的有限 $n$，[阈值证明 (T5)](threshold.md) 另有不带隐常数的严格下降判据。

若 (R12) 的间距条件成立，则 (R13) 的误差还可改为 $o(n^{-3/2})$。事实上 $P_N$ 在 (R8) 中展开后，所给的二次目标距 $J(t)$ 至多 $O(t^{3/2})$。乘 $8da/t$ 后按第 5 节转换，它在 $H(u_n)$ 中仍为误差趋零的近极小胞。由 $H(u_n)\to c_\infty$ 及 $\liminf c(P_N)\ge c_\infty$，有 $\xi(P_N)-u_n=o(1)$，即 $z(P_N)-a=o(\sqrt t)$。所以上述 $B(P_N)=4aN^{1/10}+o(1)$，交叉代入即得。这个推论以间距条件为前提。

## 7. 指定少数胞的面积要多付多少

第 4 节给出典型胞的估计。这里用[阈值证明 (T7)、(T10)](threshold.md) 处理单个或任意 $o(n)$ 个胞。在 $1\le k=o(n)$ 时，给定 $z_1,\ldots,z_k$，均在 $(0,\infty)$ 的某个固定紧区间内。记 $G_n(z_1,\ldots,z_k)$ 为原可行条件下再指定
$$
 S_i=s+n^{-2/5}z_i\qquad(1\le i\le k)
$$
时的**总面积**下确界。则一致有
$$
 \boxed{\begin{aligned}
 n^{2/5}\big(G_n(z_1,\ldots,z_k)-nR_n\big)
 &=\sum_{i=1}^k H_0(z_i)+O\!\left(k(n^{-1/10}+\sqrt{k/n})\right),\\
 H_0(z)&=z-3a+2a^{3/2}/\sqrt z .
 \end{aligned}} \tag{R14}
$$
$H_0$ 在 $a$ 处取零，其余处严格为正，可由导数直接验证。这里与未经近似的 $nR_n$ 比较。当 $k=1$ 且 $z_1\ne a$ 固定时，该增量的阶是 $n^{-2/5}$，而 (R7) 允许总面积有 $O(n^{2/5})$ 的误差。

**供给曲线的斜率。** 沿用 (T7) 的 $\mathcal B$ 和逆函数 $\mathcal A$。当 $y\to\infty$ 时，$\mathcal B(y)$ 的任一支撑斜率均为 $2dy+O(y^{-1/2})$。由凸性，斜率被以 $y$ 为端点、左右各长 $y^{-1/2}$ 的两条弦的斜率夹住。将 [式 (E7)](edges.md) 第一行代入即可。两点间的弦斜率也夹在两端的支撑斜率之间。(E8) 还将这里的斜率误差改进为 $O(y^{-2})$，本节用较宽的界就够。

**上界。** 在 (T7) 取一个小胞，写其面积为 $S_0$，需求为 $F_0=-D_0$，取 $Y_0=\mathcal A(NF_0)$，使
$$
 0\le NS_0+Y_0-nR_n\le n^{-1}.
$$
面积 $Y_0$ 可从上面以误差 $<n^{-1}$ 逼近，取大胞使 $D>NF_0$。对这样的多重集应用 (R7)、(R9)，得
$$
 S_0=s+n^{-2/5}(a+O(n^{-1/10})),\quad
 Y_0=n^{3/5}(4a+O(n^{-1/10})),\quad
 F_0=n^{1/5}(16da^2+O(n^{-1/10})).
$$
末式用 $\mathcal B(Y_0)=NF_0$。由 [式 (G9)](mesh.md) 和 $2M=B_0+O(x)$，可为每个指定面积选取需求 $F_i=K n^{1/5}/\sqrt{z_i}+O(1)$ 的胞。替换前 $k$ 个小胞，并把大胞的目标面积改为
$$
 Y_1=\mathcal A\left(NF_0+\sum_{i=1}^k(F_i-F_0)\right).
$$
由 (E7)，$Y_1/Y_0=1+O(k/n+n^{-9/5})$。故
$$
 Y_1-Y_0=
 \frac{\sum_{i=1}^k(F_i-F_0)}
 {n^{3/5}(8da+O(n^{-1/10}+k/n))}.
$$
两端相同则分子为零。以 $Y_1$ 从上方任意逼近，合计 $\sum_{i\le k}(S_i-S_0)+Y_1-Y_0$，用 $K/(8da)=2a^{3/2}$，得到上界。

**下界。** 由上界，只需考虑 $\Delta=\sum S_i-nR_n=O(k n^{-2/5})$ 的可行配置。记 $\eta_n=n^{-1/10}+\sqrt{k/n}$。由 (R7)、(R9)，以 $j$ 表示最大面积胞，$\mu=R_n$，采用 (T10) 的记号，
$$
 \begin{aligned}
 Y=S_j&=n^{3/5}(4a+O(\eta_n)),\quad
 A=Y-\Delta=n^{3/5}(4a+O(\eta_n)),\\
 \bar S_-&=s+n^{-2/5}(a+O(\eta_n)),\quad
 \alpha=n^{3/5}(8da+O(\eta_n)).
 \end{aligned}
$$
这里 $\gamma=O(n^{-1/5}+k/n)$，$\bar S_-$ 用总和减去 $Y$ 即得。于是 $Y\ge500,\ \Delta\le Y/10$，且 $j$ 不可能是已指定的胞。由 (N1) 及 (T10)，每个已指定胞都有
$$
 \frac{g_i}{n^{1/5}}
 \ge \frac K{\sqrt{z_i}}-16da^2+8da(z_i-a)-O(\eta_n)
 =8da H_0(z_i)-O(\eta_n).
$$
又 $\mathcal B(Y)-\mathcal B(A)\le (8da+O(\eta_n))n^{3/5}\Delta$。只保留这 $k$ 个非负项即得 (R14)。这里不曾对其余 $n-1-k$ 个胞逐项作带误差的展开。

**从典型到全部。** 若 $\Delta=o(n^{-2/5})$，则除最大胞外，一致有
$$
 n^{2/5}(S_i-s)\longrightarrow a,\qquad
 n^{-1/5}(-D_i)\longrightarrow16da^2,\qquad
 b\Lambda_i\sqrt{S_i-s}\longrightarrow K .
$$
确实，(T10) 给 $\sum_{i\ne j}g_i=o(n^{1/5})$，故第二种下界排除了 $S_i>\mu$，第一种给 $\max_{i\ne j}|S_i-\bar S_-|=o(n^{-2/5})$。再从 $g_i$ 的定义求 $-D_i$，用 $2M_i=O(1)$ 即得。反过来指定一个 $z_1\ne a$，(R14) 表明只花常数乘 $n^{-2/5}$ 的总面积就能破坏第一项的一致收敛。因此不能仅将这里的小 $o$ 放宽为同阶的大 $O$。

## 8. 最小总面积的二阶差分

写 $G_n=nR_n$，$L_n=2G_n-G_{n-1}-G_{n+1}$。除了[有限界 (T9)](threshold.md)，还有
$$
 \boxed{\displaystyle
 n^{7/5}L_n\ge a-O(n^{-1/10}),\qquad
 \frac{n^{7/5}}{m}\sum_{i=0}^{m-1}L_{n+i}\longrightarrow\frac65a
 \quad(n^{9/10}=o(m),\ m=o(n)).} \tag{R15}
$$
第一式是逐点下界，第二式为区间平均，尚未证明逐点极限等于 $6a/5$。

在 (T7) 取同一个小胞，令 $F=-D,\ A=\mathcal A(NF),\ A_\pm=\mathcal A((N\pm1)F)$，取到 $0\le NS+A-G_n\le n^{-3}$。由第 7 节上界证明中对 $Y_0$ 的估计，$A=n^{3/5}(4a+O(n^{-1/10}))$。由 (E7) 先得 $A_\pm\asymp A,\ |A_\pm-A|=O(A/N)$。再用[误差的增量界 (E8)](edges.md)，
$$
 d\left(A_\pm^2-(1\pm1/N)A^2\right)
 =(1\pm1/N)E(A)-E(A_\pm)=O(1/(NA)).
$$
因此 $A_\pm=A\sqrt{1\pm1/N}+O(1/(NA^2))$。两边的总面积用同一小胞给出的值作上界，得
$$
 L_n\ge 2A-A_--A_+-2n^{-3}
 =\frac{A}{4N^2}+O(A/N^4+1/(NA^2)+n^{-3}).
$$
这给出第一式。其中必须控制 $E$ 的增量，直接用 $E=O(A^{-1})$ 会给过大的误差。

由 (R7) 和 (R13)，$G_n-G_{n-1}=R_n-(n-1)(R_{n-1}-R_n)=s+3a n^{-2/5}+O(n^{-1/2})$。将 $L_n$ 到 $L_{n+m-1}$ 相加，化成两个一阶差之差。乘 $n^{7/5}/m$ 后主项为 $6a/5+O(m/n)$，余项为 $O(n^{9/10}/m)$，得第二式。
