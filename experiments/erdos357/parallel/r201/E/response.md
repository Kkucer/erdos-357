# §204 E｜作者回应与对角下界的独立推导

## 一、对 A 审稿的回应

采纳 [A 审稿 §§7–8](../A/review.md) 的范围说明。旧稿原样保留，以下明确哪些结论可用。

* **E4 撤下作为新成果的主张**，只保留为 §201 的失败记录。其保留项系数超过实际允许值 $\sqrt Q$ 倍，等距点一次和亦不符 §85。历史 §6 的 Singer 模板保留了系数界，A 补充的 (278) 反检成立：在 $o(q^{-2})$ 宽的单弧上，平移 $N\asymp q^2$ 个核后的积分可移回互不交的弧，未删谱的缩放绝对一次积分有界；删短差项按平方误差和 Cauchy 处理。两个模型都不构成真实 M 或 #357 的反例。
* **E5 保留** [原证明](proof.md) 的数值式 (E5) 及受限 M 推论。实际 $I$ 和模板 f 均实偶、取值在 $[0,1]$，$C\ge-d$、$0\le d\le c_0/Q$。固定 $A,c_0$，整数 $N\le Q^A$，$N=o(X)$，不要求整除。模板有理时，“代数次数至多 K”指每个归一化离散 Fourier 系数对 $\mathbb Q$ 的次数，等于该阶轨道内不同系数的个数。例中“指数”明确为单位子群的**群指数** $[(\mathbb Z/N)^\times:H]\le K$，即陪集数。直接采用重数版时，只要求每个有正值的同阶轨道上最大正值占比至少 $1/K$，可去掉有理性，仍保留实偶性。只限不同值个数而不加有理性或重数条件不够，Singer 正是警示。
* 对固定 K、加权均方误差 $\mathcal E=o(1)$，(E5) 推出 M；K 随 n 变化只保留带 K 的数值界，须核对各误差趋零。删短差和改 $o(X)$ 项只能保证相应误差小，仍需检验谱下界等前提。原稿的 $\liminf\mathcal E\gg_{A,c_0}m_*/K$ 是**条件推论**，沿 E3 所需的同一正密度、全有理好尺度、(F) 子列，先固定 L 并取误差趋于下极限的进一步子列，再让 L 增大。常数不依赖 K。没有由一般合法性得到这种近周期逼近。E1、E2 保留，E3 仍按条件使用。

## 二、独立候选证明：$V_X(d)\gg_\sigma Q^{-4/5}$

本段形成于开放对角组合稿前；本阶段未读 `main.md`、`diagonal.md` 或 A 审查的后续新部分。下面使用题给的中间尺度正量输入，未引用其他会话推导。所有圆周积分为概率 Lebesgue 测度，距离取圆周最短距离。

**量词和唯一渐近输入。** $n\to\infty$，正整数步 $n/2\le a_1<\cdots<a_m\le n$，$m\ge\sigma n$，固定 $\sigma>0$，全体非空区间和互异。$X=nQ$ 为整数，$Q\to\infty$，$Q^{7/5}\le n$。设 $S_i$ 为前缀和（含零），$M=m+1$，$d_H=M/H$，$d=d_X\asymp_\sigma Q^{-1}$，$v=V_X(d)$。准用：对这些段的任意子列与任意整数 $Y$ 满足 $n=o(Y),Y=o(n^2)$，有

$$\liminf V_Y(\sqrt{n/Y})>0.\tag{I}$$

实际只需下文 $XQ^{1/10}/2\le Y=o(XQ^{1/5})$ 的这一条选尺序列。这里 Y **大于 X**；若“中间”只允许 $Y\le X$，则输入的适用范围仍须补证。允许的 $v\gg_\sigma 1/Q$ 可简化选尺，下文也给不用它的做法。

### 1. 真实正测度及截取后的平方误差

记 $w_H(h)=(1-|h|/H)_+$，$L_H=F_H/H$，$K_H=H L_H*L_H$。设

$$d\tau(\theta)=\left|\sum_{i=0}^{m} e(S_i\theta)\right|^2d\theta,\qquad E_H=L_H*\tau=C_H+d_H.$$

$\widehat\tau(0)=M$，非零系数恰为有符号差指示 I，使用全窗单射。记 $T_H=H\int C_H^2$，$p_n=\sum 1/a_i\ge\sigma$。有

$$T_H=2p_n/3+O(n/H+H/n^2),\qquad T_H\le1.\tag{1}$$

确实，长 l 的正窗和介于 l 倍首、末步之间，所以和不超过 y 的这种窗数与 $\#\{i:la_i\le y\}$ 相差至多 l；求和至 $l\le2y/n$，加上取整代价 $O(n)$，得正差计数 $p_n y+O(n+(y/n)^2)$。对 $w_H^2$ 分部求和即得，平凡上界用 $I^2=I\le1$。

对任意 $0\le\mu\le\tau$ 记 $u=\mu(\mathbb T)$，$D_H=L_H*\mu$，$B_H=H\int D_H^2=\iint K_H(x-y)d\mu(x)d\mu(y)$。从 $0\le D_H\le E_H$ 和 $H\int D_H=u$ 展开得

$$0\le H\int |C_H-D_H|^2\le T_H-B_H+2d_Hu.\tag{2}$$

关键是同一份真实子测度同时用于 $X,\lfloor X/2\rfloor,Y$。从截断的 $C_X$ 构造的辅助测度只用于估计 u，不代入 (2)。

### 2. 高格分段：每段由一次过阈收费

反设沿某子列 $v=o(Q^{-4/5})$。称标准 $1/X$ 格 J 为高格，若 $\sup_{\bar J} C_X>d$。令 G 为所有高格的并，按循环相邻关系分成极大连续段。以下证明

$$\#\{\text{高格}\}\ll d^{-2},\qquad \#\{\text{段}\}\ll v/d^2.\tag{3}$$

先记 $W_J(y)=(1+X\operatorname{dist}(y,\bar J))^{-2}$。对所有 y 有

$$X\int_J L_X(x-y)dx\gg W_J(y),\qquad \sup_{x\in J}\big(L_X(x-y)+X^{-1}|L_X'(x-y)|\big)\ll W_J(y).\tag{4}$$

下界用 $L_X(z)=\sin^2(\pi Xz)/(X^2\sin^2(\pi z))$：分母至多 $\pi^2(1+X\operatorname{dist}(y,\bar J))^2$，分子在整格平均 $1/2$。上界在 $\|z\|\ge1/X$ 直接求导，在更近处用三角和。故 $\sup_J|C_X'|\ll X\cdot X\int_J E_X$，右边也可换成相邻格平均乘 $O(X)$，因相邻的 W 至多差常数倍。

设 $a_J=X\int_J E_X$。若高格有 $a_J\le2d$，则从某处 $C_X>d$ 和导数界知格中长 $\gg1/X$ 的部分 $C_X\ge d/2$；若 $a_J>2d$，由平均直接有 $X\int_J(C_X)_+\ge a_J-d>a_J/2$。两种情形都给

$$X\int_J(C_X)_+\gg a_J+d,\qquad X\int_J C_X^2\gg d^2.\tag{5}$$

由 (1) 得格数界。$d^{-2}=O_\sigma(Q^2)=o(X)$，故不可能全圆高；$T_X\ge2\sigma/3-o(1)>v$ 且 $C_X\ge-d$，故也不可能没有高格。每段首格前有一低格，低格上 $E_X\le2d$。由 (4)，这相邻两格上 $|C_X'|\ll Xd$。从低格左端走至首格某个 $C_X>d$ 的点，取首次达到 d 的点；若此前始终未低于 $d/2$，低格本身已付 $\gg d^2$。否则从最后一次达到 $d/2$ 至此次达到 d 有长 $\gg1/X$ 的区间全在 $[d/2,d]$（若首次达到 d 恰在低格左端，可改为从首格中超 d 的点倒走，取其左侧最后一个 d）。更直接地，取超 d 点左方**最后**一个 d，至低格左端的距离若不足 $c/X$，则当取 c 足够小时，低格内其右方长 $c/X$ 仍在 $[d/2,d]$；否则其左侧长 $c/X$ 不一定全部低于 d，需用下面的统一选择。

**统一的过阈选择（用此证明计数）**：若整个低格 $C_X\ge d/2$，直接收取低格；否则从低格任一小于 $d/2$ 的点走到首格的超 d 点，先取其后第一次达到 d 的点，再取前面最后一次达到 $d/2$ 的点。两点间全部落在 $[d/2,d]$，且由导数界长 $\gg1/X$。各段的这一对格互不重叠（端点除外），故每段确实付给 v 至少常数倍 $d^2$，得到 (3)。

### 3. 合并短段和长段：$u\ll_\sigma Q\sqrt v$

现在取 $\mu=1_G\tau$。由 (4) 在本格的下界及 (5)，

$$u\ll X\int_G E_X\ll \lambda(\mathbb T),\qquad d\lambda=X1_G(C_X)_+\,d\theta.$$

辅助正测度 $\lambda$ 满足 $\sum_h|\widehat\lambda(h)-w_X(h)I(h)|^2\le Xv$，因为被舍弃的点都有 $|C_X|\le d$。取 $s=\lfloor1/v\rfloor$，$H=\lfloor X/(2s)\rfloor$。由 (3) 至少一段给 $v\gg d^2$，故 $s=O_\sigma(Q^2)=o(X)$；亦可用题给 $v\gg_\sigma1/Q$。由 Parseval 和 $sv\le1$，

$$\iint L_H(x-y)d\lambda(x)d\lambda(y)=H^{-1}\sum_h w_H(h)|\widehat\lambda(h)|^2\ll1+Xv/H\ll1.\tag{6}$$

将每一段切成至多 s 格的连续块（每块尽量取满）。总块数至多段数加高格数除以 s，即 $O(v/d^2)$。块直径 $\le s/X\le1/(2H)$，所以块内 $L_H\ge4/\pi^2$；块间项非负。由 (6) 各块的 $\lambda$ 质量平方和有界，Cauchy 给

$$u\ll\lambda(\mathbb T)\ll\sqrt v/d\ll_\sigma Q\sqrt v.\tag{7}$$

该切法对所有长短段只付一次平方预算。直接按高格个数用 Cauchy 会损失 $\sqrt v$ 因子。

### 4. 真测度的截取误差与核差

对每个 $x\in G$ 有 $0\le E_X(x)-D_X(x)\ll d$。证明：按从 x 到 $y\notin G$ 的最短有向弧分左右两类，任选方向的第一个低格记 J。该弧至少到达 $\bar J$，故 $\operatorname{dist}(y,\bar J)\le\|x-y\|$；没有这类 y 的方向不计。因此这一侧的 $L_X(x-y)$ 积分至多

$$O\left(\int W_J(y)d\tau(y)\right)\ll X\int_J E_X\le2d\cdot O(1).$$

低格总平方质量至多 v。在 G 上 $C_X\le D_X+O(d)$，负值处 $|C_X|\le d$，故 $C_X^2\le D_X^2+O(d D_X+d^2)$；由 (5)、(7) 还有 $d X|G|\ll\sqrt v/d$。于是

$$B_X\ge T_X-O(v+\sqrt v),\qquad B_{\lfloor X/2\rfloor}\le T_{\lfloor X/2\rfloor}+O(\sqrt v),\tag{8}$$

第二式由 (2)。由 (1) 得 $B_{\lfloor X/2\rfloor}-B_X\ll \sqrt v+1/Q+Q/n$。对 $Y\ge X$ 用题给逐点比较，利用 $\mu\ge0$ 积分，得

$$B_Y\ge B_X-O\big((Y/X)^2(\sqrt v+1/Q+Q/n)\big).\tag{9}$$

**独立检验核比较。** 对 $0<t=\pi\|\theta\|\le\pi/2$，由三角权平方的二阶差分有 $K_H(\theta)=[1-a\sin b/b]/(H^2\sin^2 t)$，$a=t\cot t\in[0,1],b=2Ht$。对右式按实 H 插值，其负导数为 $[2(1-a)+a(2+\cos b-3\sin b/b)]/(H^3\sin^2 t)$。括号函数 $2+\cos b-3\sin b/b\asymp\min(b^4,1)$：零点 Taylor 首项 $b^4/60$，$(0,\pi]$ 上乘 b 后导数 $2(1-\cos b)-b\sin b>0$（$\tan(b/2)>b/2$），$b\ge\pi$ 时下界 $1-3/\pi$。故负导数在 $H\ge X$ 至多为 X 处的常数倍乘 $H/X$，在 $[X/2,X]$ 与 X 处可比。积分即得所需比较；$\theta=0$ 由连续性。此处使用整数端点，实插值仅用于比较。

### 5. 选 Y 与矛盾

置 $b_n=Q^{2/5}\sqrt v=o(1)$，$c_n=b_n+Q^{-1/10}\to0$，$Y=\lfloor c_n XQ^{1/5}\rfloor$。则 $Y/X\to\infty$，$Y/n\asymp c_nQ^{6/5}$，且 $Y/n^2\ll c_nQ^{-1/5}=o(1)$。由 $Q/n\le Q^{-2/5}$，(9) 的误差至多 $O(c_n^2(1+b_n))=o(1)$。故由 (1)、(2)、(7)、(8)，

$$Y\int |C_Y-D_Y|^2=o(1),\qquad \sqrt{n/Y}\,u\ll_\sigma b_n/\sqrt{c_n}=o(1).$$

对 $|C_Y|\le t=\sqrt{n/Y}$，有 $C_Y^2\le tD_Y+|C_Y||C_Y-D_Y|$，且 $Y\int D_Y=u$。由 Cauchy 和 (1) 得 $V_Y(t)=o(1)$，与 (I) 矛盾。取任一违反统一下界的序列即能作上面的反设，故得到 $V_X(d)\gg_\sigma Q^{-4/5}$。

**状态和首缺。** 这是本人独立组合稿，仍待非作者核对，尤其是 (3) 的按段收费、(6) 选辅助尺度与 (8) 低格对段外真测度的控制。渐近输入 (I) 此处只作准用；若其量词仅覆盖 $Y\le X$ 或亦要求 $(Y/n)^{7/5}\le n$，须另核本次所选较大 Y 是否可用。所得下界趋零，尚未推出真实碰撞或原题结论。未构建、未改旧稿。
