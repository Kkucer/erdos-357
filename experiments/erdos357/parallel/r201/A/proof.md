# §202 A｜共同尺度的相对峰形；全谱覆盖时推回 X

**候选自然语言证明，待独立复核。** 全文在问题 M 的合法段及参数下工作。设 $w(x)=(1-|x|)_+$，$e(x)=\exp(2\pi i x)$，$E_H=C_H+d_H$，$d_H=(m+1)/H$，$K(t)=(\sin(\pi t)/(\pi t))^2$（零点取 1），$L_H=F_H/H$ 为峰高 1 的 Fejér 核。写 $p_n=\sum_{i=1}^m1/a_i$。§1–3 不用 (F)、好尺度或全谱覆盖。§4–6 另加全谱覆盖，§6 说明何时由 (F) 得到。主要工具是 [mixed_spectrum §2](../../../mixed_spectrum.md) 的平移帽函数，以下重算增长中心数时的误差。

## 1. 自审 [A1–A5](report.md)

* (A1) 核 $2F_{2X}-F_X$ 在全部 $|h|<X$ 的乘子是 1；用在非负的 $E_X$ 后才取核绝对值。$W_Y$ 在半圆处的折角不产生函数跳跃。$\int W_Y^2\ll1/Y$，$\int |W_Y'|^2\ll Y$，故卷积后的采样预算为常数。实际还证明了以 $s_j=\sup_{I_j}|C_X|$ 替代 $\sqrt{u_j}$ 的版本。
* (A2) 每簇尾和至多该簇 $\sum\sqrt{u_j}$ 的平方除以 $h+1$；(A3) 取 $L=2^B$ 为不超过 $Q/\sqrt k$ 的最大二进数，$k\ge1$。簇数 $X/L$ 最终为偶数，跨零着色无误。$k=0$ 无事可证。$r\le k$ 给 $rL^2/Q^2\le1$。
* (A4) 在长度 $1/(2T)$ 的不交弧上做一次 Sobolev 采样，常数项必须另付 $kd_T^2$。$E_T-E_{2T}$ 的分母是 $4T^2$。在 (A5) 可直接强化为
  $$\sum_j(E_{T/2^b}(\alpha_j)^2-E_T(\alpha_j)^2)\ll b/B.\tag{B1}$$
  同一选尺法对平方望远镜；每一项都控制 $E_{T/2^b}(E_{T/2^b}-E_T)$。更一般地，若可用的 a 在连续 N 个整数内，$T=X/2^a$，且末端再下 b 级的平方和有常数上界，则能选同一个 a 令右端为 $O(b/N)$。这里必须先固定中心集。

## 2. 有限引理：平移帽函数给出正核混合

取整数 $H=Mh$，$M\ge2$，中心 $\alpha_j$ 间距至少 $2R/H$，$1\le R\le M/2$，$2R\le H$。记

$$K_M(t)=\left|M^{-1}\sum_{q=0}^{M-1}e(qt/M)\right|^2=M^{-1}\sum_{|l|<M}w(l/M)e(lt/M),\qquad \kappa_M=\int_{-M/2}^{M/2}K_M^2=2/3+1/(3M^2).$$

在长度 M 的圆上存在正测度 $\sigma_j$，质量 $A_j=E_h(\alpha_j)$，令 $P_j(t)=\int K_M(t-y)d\sigma_j(y)$。则

$$P_j(0)=E_H(\alpha_j),\qquad \sum_j\|E_H(\alpha_j+\cdot/H)-P_j\|_{H^1[-R,R]}^2\ll (R/M)^4.\tag{B2}$$

这里 $H^1$ 平方范数是函数及一阶导数的平方积分之和，积分均不除以区间长度。

**平移。** 置 $V_j(z)=h^{-1}\sum_{z\le S_i<z+h}e(\alpha_j S_i)$，$G_{jl}=\sum_z V_j(z+lh)\overline{V_j(z)}$。有 $G_{j0}=A_j$；由整数轴 Parseval，把 $|\widehat V_j(\xi)|^2d\xi$ 经 $y=-Mh\xi\pmod M$ 推前（傅里叶变换取负号），得 $G_{jl}=\int e(-ly/M)d\sigma_j(y)$。写 $N(0)=m+1,N(d)=I(d)$ 对 $d\ne0$，则

$$G_{jl}=h^{-1}\sum_d N(d)e(\alpha_jd)w(d/h-l).$$

故 $P_j(t)$ 是在 $H^{-1}\sum_d N(d)e(\alpha_jd)$ 的每项乘上 $w(x)e(tx)$ 在 $l/M$ 网格上的分段线性插值，$x=d/H$。$t=0$ 插值精确。特别对角从未按一般差估计。

**误差。** 令 $\phi_l(x)=w(Mx-l)$，$b_s(x)=\sum_l\phi_l(x)w(l/M)(l/M-x)^s$，$s\ge1$。$b_s$ 在 $[-1,1]$ 外及零点为零，$|b_s|\le M^{-s}$，且 $|b_1|\le M^{-2}$，因 $\sum_l\phi_l(x)(l/M-x)=0$，可先减 $w(x)$。设

$$D_s(\theta)=H^{-1}\sum_{|d|<H} I(d)b_s(d/H)e(d\theta).$$

插值减原值恰为 $\sum_{s\ge1}(2\pi it)^s D_s(\alpha_j+t/H)/s!$。因频率弧不交，

$$\sum_j\int_{-R}^R(|D_s|^2+|D_s'/H|^2)(\alpha_j+t/H)dt\le H\int_{\mathbb T}(|D_s|^2+|D_s'/H|^2)\ll\|b_s\|_\infty^2.$$

由三角不等式连导数一起估计，合并范数至多 $O(R/M^2)+O((R/M)^2)$，因 $R\ge1,R/M\le1/2$。这证明 (B2)，不对各中心分别累加插值误差。

**两种后果。** 由 $w^2\le w$ 和圆上 Parseval，$\|K_M(\cdot-y)-K_M\|_2^2\le2(1-K_M(y))$，求导的版本多至多 $(2\pi)^2$。因此

$$\|P_j-A_jK_M\|_{H^1(\mathbb R/M\mathbb Z)}^2\ll A_j(A_j-E_H(\alpha_j)).\tag{B3}$$

另一方向不要求下降量小。$\|P_j\|_2^2\le\kappa_M A_j^2$，且当 $A_j>0$ 时

$$\int\|P_j-A_jK_M(\cdot-y)\|_2^2\frac{d\sigma_j(y)}{A_j}=\kappa_M A_j^2-\|P_j\|_2^2.\tag{B4}$$

右边接近零可重选峰位。两式中圆范数均按总长 M 的 Lebesgue 测度计算。另在 $|t|\le M/2$，$K_M(t)=K(t)((\pi t/M)/\sin(\pi t/M))^2$，故 $\|K_M-K\|_{H^1[-M/2,M/2]}^2\ll M^{-3}$：乘因子减 1 为 $O(t^2/M^2)$、导数为 $O(|t|/M^2)$，$|K|+|K'|\ll(1+t^2)^{-1}$。

## 3. 无附加假设的相对轮廓

令 $k=o(Q^2)$，$L=2^B$ 如 §1。对任意预先给定的至多 k 个中心、间距至少 $L/(2X)$，取整数 $b\to\infty,b=o(B)$，$M=2^b$，$1\le R=o(M)$。存在 $B/4\le a\le3B/4$，$T=X/2^a$，使 $A_j=E_{T/M}(\alpha_j)$ 满足

$$\sum_j\|C_T(\alpha_j+\cdot/T)-A_jK\|_{H^1[-R,R]}^2\ll b/B+(R/M)^4+M^{-3}+kR d_T^2=o(1).\tag{B5}$$

确实 $L/2^a\ge 2^{B/4}$，弧不交。由 (A4)、(B1)–(B3) 直接相加；$kRd_T^2\ll R2^{-B/2}$。可把 $A_j$ 换成 $E_T(\alpha_j)$，因 $\sum(A_j-E_T)^2\ll b/B$。例如 $b=\lfloor\sqrt B\rfloor,R=2^{b/2}$；也可预定任意 $R\to\infty,\ \log R=o(B)$ 再取 b。区间长度至少 2，$H^1$ 控制一致范数的常数独立于 R。

若 M 问题失败，按 (A3)–(A4) 选出的这些中心满足 $\sum E_X(\alpha_j)^2\gg1$、$\max E_X=o(1)$。故 (B5) 的 $\sum A_j^2\gg1$，且删去 $o(1)$ 的 $E_X^2$ 权后，每中心函数及一阶导数的合计 $L^2$ 误差、函数的一致误差均为 $o(E_X(\alpha_j))$：右端记作 $\epsilon$，按相对范数 $\epsilon^{1/4}$ 删点。还可删 $A_j>\sqrt{\max E_X}$ 的中心，仅损失 $O(\max E_X)$ 的原平方权。因而稳定轮廓确实可落在趋零小峰。这里没有推出 $A_j/E_X(\alpha_j)\to1$，也没有把 T 处的结论径直移到 X。

## 4. 全谱覆盖定理（额外假设）

设 $1\le k=o(Q^2)$，存在 k 个标准格的并 U，满足

$$X\int_{\mathbb T\setminus U} C_X^2=o(1).\tag{S}$$

对**任意** $g_n\to\infty$，存在整数 $T_0\le \min(X,g_n n\sqrt k)$，至多 k 个中心 $\gamma_j$ 及非负权 $A_j$，使 $T_0\min_{i\ne j}\|\gamma_i-\gamma_j\|\to\infty$（至多一点时空条件），$\sum A_j^2=p_n+o(1)$，且

$$\boxed{\sup_{T_0\le H\le X,\ H\in\mathbb N} H\int_{\mathbb T}\left|C_H-\sum_j A_j L_H(\cdot-\gamma_j)\right|^2=o(1).}\tag{B6}$$

其中 $T_0/(n\sqrt k)\to\infty$。同一组权和频率贯穿所有 H。以下只用 (S)、合法性及 $Q\to\infty,Q=o(n)$。由 [mixed_spectrum §1](../../../mixed_spectrum.md) 的计数夹逼 $\sum_{1\le d\le y}I(d)=p_n y+O(n+(y/n)^2)$，分部求和得

$$H\int C_H^2=2p_n/3+O(n/H+H/n^2),\tag{B7}$$

对 $n\ll H\le X$ 误差在 $H/n\to\infty$ 时一致消失。无需对 $p_n$ 取极限。

### 4.1 先固定簇，再选尺度

在 U 内的格取 $s_i=\sup_{I_i}|C_X|$，由 §1 加强版 (A1)，

$$\sum_{i,l:\ \operatorname{dist}_X(i,l)\le L}s_is_l\ll 1+kL^2/Q^2\ll1.$$

这里 $\operatorname{dist}_X$ 是循环格距，近对只在同簇或相邻簇出现，非空簇至多 k。取整数 $w_0=\lfloor\min(B/2,(\log_2 g_n)/2)\rfloor$，$v=\lfloor\sqrt{w_0}/4\rfloor$。在 $[B-w_0,B]$ 内放不交的半开指数段 $[u,u+4v)$，有趋于无穷个。选一个使格距在 $[2^u,2^{u+4v})$ 的有序对权和为 $o(1)$。按 $s_i$ 最大贪心取一个中心格，移走与它格距 $<2^{u+4v}$ 的全部格，重复。每次移走而格距 $\ge2^u$ 的格 l，其平方权至多 $s_i s_l$。因此贪心格中点 $\alpha_j$ 间距至少 $2^{u+4v}/X$，以这些点为心、半径 $R_0/X$，$R_0=2^u+1$ 的不交弧仍捕获 $X\int C_X^2-o(1)$。该选取不涉及此后选择的 a。

在 $u+v\le a\le u+2v$ 中用 (B1) 取 $T=X/2^a$，$b=\lfloor\sqrt v\rfloor$，$h=T/2^b$，令 $A_j=E_T(\alpha_j)$。末端尺度平方和有界由 (A4) 的同一证明：中心距乘该尺度至少 $2^{2v-b}$，对角平方和 $\ll k(2^{u+2v+b}/Q)^2\ll1$。故

$$\sum_j A_j^2\ll1,\qquad \sum_j(E_h(\alpha_j)-A_j)^2=o(1).\tag{B8}$$

取 $R=2^{b/2}$，由 (B2)、(B3) 在 T 上如 (B5) 得到 $\sum_j\|C_T(\alpha_j+\cdot/T)-A_j K\|_{L^2[-R,R]}^2=o(1)$；对角误差 $kR d_T^2\ll R2^{-4v}$。弧不交，$\int_{\mathbb R}K^2=2/3$，(B7) 给 $\sum_j A_j^2\le p_n+o(1)$。

### 4.2 回到 X，迫使每个混合接近单峰

对 $H=X,M=2^a,h_{\rm short}=T,R=R_0$ 用 (B2)。$R_0/M\ll 2^{-v}$，对角误差 $kR_0d_X^2=o(1)$，故

$$2p_n/3+o(1)=\sum_j\int_{-R_0}^{R_0}|P_j|^2\le\sum_j\int_{-M/2}^{M/2}|P_j|^2\le\kappa_M\sum_j A_j^2\le 2p_n/3+o(1).$$

这里 $P_j$ 的质量正是 $E_T(\alpha_j)$。于是 $\sum A_j^2=p_n+o(1)$，(B4) 给 $y_j\in[-M/2,M/2]$，使 $\sum_j\|P_j-A_jK_M(\cdot-y_j)\|_2^2=o(1)$；$A_j=0$ 时取零。各 $P_j$ 在 $[-R_0,R_0]$ 外的平方和也为 $o(1)$。若 $|y_j|>R_0+1$，则其圆上半径 $1/2$ 邻域都在外部，且 $K_M$ 在中心邻域有绝对常数下界。因此这些 j 的 $\sum A_j^2=o(1)$，可将相应 $y_j$ 置零而不改变误差阶。取 $\gamma_j=\alpha_j+y_j/X$。峰位变动乘 T 至多 $O(2^{-v})$，新点间距至少原下界的一半。

在原选弧上，$L_X((t-y_j)/X)=K_X(t-y_j)$，$|t-y_j|\le 2R_0+1<M/2$；用 §2 的核比较即得 $C_X$ 与相应单峰的局部平方误差总和 $o(1)$。由前面混合的外部平方界，单峰在选弧外的平方和亦为 $o(1)$：对以 $y_j$ 为心的坐标 $|s|\le M/4$，原坐标 $t=s+y_j$ 不绕回，$K_X(s)$ 与 $K_M(s)$ 可作同一比较；其余部分用 $K_X(s)\ll(1+s^2)^{-1}$（$|s|\le X/2$）。

**全圆合并。** 对 H 尺度间距 $D/H$ 的点，$D\to\infty$，有

$$H\int L_H(\theta-\gamma_i)L_H(\theta-\gamma_j)d\theta\ll(1+H^2\|\gamma_i-\gamma_j\|^2)^{-1}.$$

因为两距离至少一个达到互距的一半，且 $H\int L_H=1$。各行非对角和 $O(D^{-2})$，用 $2A_iA_j\le A_i^2+A_j^2$，全部交项为 $o(1)$；任意截掉部分的非负核也满足相同上界。故去掉各自选弧外的全部模型尾部只损失 $o(1)$ 的缩放平方范数。结合 (S) 和贪心覆盖，这证明 (B6) 在 X 成立。

## 5. 同一组峰位和权重向下传递

在 X 上对 (B6) 误差多项式按 $\gamma_j$ 采样（次数 $<X$），由 Sobolev 及 Bernstein 得误差值的平方和 $o(1)$。各中心处其他模型峰的贡献亦有平方和 $o(1)$，因非对角矩阵行列和均为 $O(D^{-2})$。加上 $kd_X^2=o(1)$ 得

$$\sum_j|E_X(\gamma_j)-A_j|^2=o(1).$$

在 h 上，$h|\gamma_j-\alpha_j|\ll2^{-v}$（差取近零代表），各移动线段不交。Cauchy 得 $\sum_j|E_h(\gamma_j)-E_h(\alpha_j)|^2\ll (2^{-v}/h)\|C_h'\|_2^2\ll2^{-v}$。由 (B8) 和半窗单调性，

$$\sup_{h\le H\le X,\ H\text{ 二进}}\sum_j|E_H(\gamma_j)-A_j|^2=o(1).$$

现在任取二进 $T\le H\le X$，在新中心对 $M'=H/h\ge2^b$、$R=2^{b/2}$ 用 (B2)、(B3)。下降代价总和至多 $\|(E_h(\gamma_j))_j\|_2\,\|(E_h(\gamma_j)-E_H(\gamma_j))_j\|_2=o(1)$；对角仍至多 $kR d_T^2=o(1)$。得到局部 $A_jK$ 的合计平方误差一致 $o(1)$。因 $\sum A_j^2=p_n+o(1)$，(B7) 给弧外平方质量 $o(1)$，核尾及交项按 §4.2 合并，证明二进范围的 (B6)。并未把各尺度的误差相加。

对一般整数 H，取上邻二进 $H'\in[H,2H)$。对任意权和中心，(B6) 的单尺度左端恰等于

$$H^{-1}\sum_{d\in\mathbb Z}w(d/H)^2\left|I(d)-\sum_j A_j e(-d\gamma_j)\right|^2.\tag{B9}$$

故至多为 $H'$ 相应值的两倍。最后 $T_0=T$，有 $2^{2v}\le T/(n\sqrt k)\le2^{w_0+1}\le g_n$ 最终成立，且 $T\min\|\gamma_i-\gamma_j\|\gg2^{2v}$，证毕。

## 6. 适用范围、传递与首缺

* **条件性应用。** 若 $m\asymp n$ 且 (F) 成立，慢选 $L_n\to\infty$ 使 $V(L_nd_X)=o(1)$。如 §200 审计第 8 项，$\sum\sup_{I_j}|C_X|^2\ll1$，故取所有碰到 $|C_X|>L_nd_X$ 的格即给 (S)，$k\ll Q^2/L_n^2=o(Q^2)$。这一步无需 §49 的好尺度。反过来在 $m\asymp n$ 下 (S) 也推出 (F)，因为固定 $c$ 的小峰质量在 U 内至多 $kc^2d_X^2$。问题 M 失败一般只给**一部分**质量，不能推 (S)。
* **新的条件性结论。** (B6) 使 (F) 对所有 $T_0\le H\le X$ 一致传递。确实可取 $Z\to\infty$ 使 $kZ(n/T_0)^2=o(1)$ 且 $2Z<T_0\min\|\gamma_i-\gamma_j\|$。半径 $Z/H$ 弧外总质量由核尾、交项和 (B6) 为 $o(1)$；弧内固定 $c$ 下 $|C_H|\le cd_H$ 的平方质量至多 $2kZ c^2d_H^2=o(1)$。更强的是 (B9) 在各长度用同一个非负权指数和逼近真实零一差指示。§49 的固定大峰轮廓与这里可增长的峰族不同。
* **首缺。** 对一般 M，(B5) 允许分离中心平方和为常数；§4.2 左端若只知 $c>0$，混合的总方差最多得到 $2p_n/3-c+o(1)$，不能推出单峰。即使 (F) 使全谱方差消失，(B9) 中 $d=0$ 的代价 $H^{-1}(\sum A_j)^2\ll k/H=o(1)$，不限制无界一次和。下降至 $H\asymp n\sqrt k$ 时对角采样代价 $kd_H^2$ 可为常量，还缺新的约束。下一步可直接检验同一个指数和在 (B9) 的全部长度上逼近零一占用能否限制中心差的多重性。没有从这些结论推出 $f(n)=o(n)$ 或其否定。

复核方式：纸笔逐式核对，主要检查 (B2) 的对角、分段插值的一阶矩、(B4) 的圆积分归一化、(B7) 的合法段计数及 (B9) 的零频。无计算或 Lean 结论，未运行构建。
