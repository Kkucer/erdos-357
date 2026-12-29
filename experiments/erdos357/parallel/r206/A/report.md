# §206 A｜在低值区间检测 Fejér 核的端点频率

**候选证明，待独立复核。** 设正密度合法上半段 $m\ge\sigma n$，整数 $X=nQ$，$Q\to\infty$，$Q^4=o(n)$，$d=(m+1)/X$，$v=V_X(d)\to0$。沿用 [对角稿](../../r201/diagonal.md) 的真实测度及原来的 $4X$ 格截取 $\nu$，$u=\nu(\mathbb T)$，$G_H=L_H*\nu$。得到

$$d u+dX\int_{C_X>d}C_X\ll_\sigma v^{6/11},\qquad Y\int|C_Y-G_Y|^2\ll_\sigma (Y/X)^2v^{6/11}\quad(Y\ge X\text{ 整数}).\tag{A1}$$

结合对角稿 §3 的固定平方根阈值，推出 **$V_X(d)\gg_\sigma Q^{-11/15}$**。新步骤是从低值区间对核尾部作局部调制积分，结合相隔一定距离的正质量乘积预算，限制能留在大格内的一次质量。原三尺度比较在证明前后各用一次，第一次只取已有的粗界。没有使用其他组本批结果。

## 1. 长圆、正相关和低区

以下常数可依赖 $\sigma$。写 $s=v^{-1/11}$、$D=s^3$、$P=s^5$、$W=s^2/10$、$N=v/d^2$。由对角稿 §1，$Q^{-1}\ll v$，故 $s\to\infty$，$P=o(Q)$，$Q/n\ll v$。长 X 圆以 Lebesgue 长度积分，$|x|_X$ 为圆距，$e(x)=\exp(2\pi i x)$。把真实测度 $|\sum_{j=0}^m e(S_j\theta)|^2d\theta$ 推前到 $x=X\theta$ 得 $\mu$；下文 $\nu$ 同样用推前记号。令

$$k(x)=L_X(x/X)=\frac{\sin^2(\pi x)}{X^2\sin^2(\pi x/X)},\quad f(x)=C_X(x/X)=k*\mu-d,\quad A=\{f>d\},\quad F=f1_A.$$

有 $\int k=1$，$\|f\|_2^2\le1$，$f\ge-d$，$\|f-F\|_2^2=v$。先列三个预算。

**(i) 环带。** 凡 $1\le R\le 100P$，有

$$\iint_{R/2\le |x-y|_X\le 4R} F(x)F(y)\,dxdy\ll R^{-1}+\sqrt{vR}+vR.\tag{A2}$$

这是 [原审稿 (T1)–(T2)](../../r201/A/review.md#L97) 的积分形式。也可仅用对角稿 §1 差计数复算：取固定非负偶光滑 $\rho$，离零紧支，$1/2\le |t|\le4$ 上至少为 1。以 $B_R f=\int\rho(t)f(\cdot+Rt)dt$，有 $\|B_R f\|_2^2\ll1/R$，由 $I^2=I$，

$$\langle f,B_R f\rangle=X^{-1}\sum_h w_X(h)^2 I(h)\widehat\rho(Rh/X)=p_n\int_{-1}^1(1-|z|)^2\widehat\rho(Rz)dz+O(1/Q+Q/n).$$

分部求和的权总变差一致有界，累计计数误差除 X 为 $O(1/Q+Q/n)$。主积分把权换成全线常数 1 后是 $\rho(0)/R=0$，代价 $O(R^{-2})$。两处换回 F 的交项为 $O(\sqrt{v/R}+v)$。乘 R 得 (A2)，利用 $Q^{-1}+Q/n\ll v$。此处仅在 $F$ 非负后才缩小积分域。

**(ii) 低区。** 长度至少 1 的 $A^c$ 分量数 $\ll N$，由对角稿 §2 的单位区间导数界：自入口 $f=d$ 的首个单位区间全部低，$|f|\le d$，故 $|f'|\ll d$，每个至少付 $c d^2$。长度小于 1 的分量总长 $\ll N\log^2(e/v)$。后者可用 [原审稿 (T4)](../../r201/A/review.md#L123)，简证如下。各短分量 $J$ 在左端取 $l-1$ 阶 Taylor 多项式，$l=\lceil100\log(e/v)\rceil$。积分余项的平方范数加总至多 $\|f^{(l)}\|_2^2/(l!)^2\le(2\pi e/l)^{2l}\le v$，这是每段上截断卷积的 Young 界。多项式端点评价平方至多 $l^2/|J|$ 乘其平方积分（Legendre 正交基）。端点值 d，累加即得。孤点不计，$A$ 非空由 $f(0)=p_n+o(1)$，$A^c$ 非空由零均值。

**(iii) 高区长度。** 对 $x\in A$ 考虑 $x+[D,2D]$。碰到长低分量的 x 在其入口前 $2D$ 内，总长 $O(DN)$。短低分量占该平移区间至少一半的 x，由 Fubini 总长 $O(N\log^2(e/v))$。其他 x 的平移区间上 $\int F\ge dD/2$。对这些 x 用 $F(x)\ge d$ 及 (A2) 得

$$d^2|A|\ll Dv+v\log^2(e/v)+D^{-2}+\sqrt{v/D}+v\ll s^{-6}.\tag{A3}$$

## 2. 每个长块只需保留一个代表格

沿对角稿 §4，细格长度 $1/4$，保留 $\mu(J)>10d$ 的整格，得 $\nu$，余测度 $\lambda=\mu-\nu$ 每格质量至多 $10d$。保留格上 $f\ge(4/\pi^2-1/10)\mu(J)>d$，故 $\nu(J)\ll\int_J F$。由 (A2)，对 $s\le R\le 20P$，

$$\iint_{R\le |x-y|_X\le 2R} d\nu(x)d\nu(y)\ll R^{-1}+\sqrt{vR}+vR.\tag{A4}$$

因为扩为所涉两整格只需把距离范围扩大到 (A2)。同理一侧用 F、另一侧用保留格的中点乘格质量，也可这样估计。

先用对角稿原 (2)、§4 第 64–66 行的粗界：$du\ll\sqrt v$，$N_T-N_X\ll\sqrt v$，这里 $T=\lfloor X/2\rfloor$，$N_H=H\int G_H^2$（回到概率圆积分）。在长圆距离 $1/16\le t\le s$ 上，$K_T(t/X)-K_X(t/X)\gg s^{-2}$：由该稿第 61–62 行，$y=\pi t/X$ 时 $y\cot y\ge1/2$，对 $-g'$ 在 $[\pi t/2,\pi t]$ 积分给 $\gg\min(t^2,t^{-2})$。核差处处非负。故此段的 $\nu\otimes\nu$ 质量 $\ll s^2\sqrt v$。其余至 $10P$ 按 (A4) 二进求和，得到

$$\iint_{1/16\le |x-y|_X\le 10P}d\nu(x)d\nu(y)\ll s^2\sqrt v+s^{-1}+\sqrt{vP}+vP\ll s^{-1}.\tag{A5}$$

将整圈按连续细格合并成长 $[P,2P]$ 的块（取每块 $\lceil4P\rceil$ 格，余格均分给各块，充分大时可行）。记每块质量 $m_i$，非空块数 $O(N)$：填平短低分量后的高区有 $O(N)$ 个区间，总长 $O(s^{-6}/d^2+N\log^2(e/v))=O(PN)$，且覆盖所有保留格。每块选质量最大的细格 $J_i$，中点 $x_i$，质量 $A_i$，下文仅计非空块。由保留格下界及 Cauchy，$\sum A_i^2\ll\int F^2\le1$。对块内任一点，距它小于 $1/16$ 的质量至多 $2A_i$，故

$$\sum_i(m_i-2A_i)_+^2\le\sum_i m_i(m_i-2A_i)_+\ll s^{-1},\quad \sum_i m_i^2\ll1,\quad du\le2d\sum_i A_i+O(s^{-6}).\tag{A6}$$

末步用 $d\sqrt{N/s}=s^{-6}$。这里所取代表格并未改变用于放大的 $\nu$。

## 3. 为代表格找低值测试区间

取 $B_i=x_i+[D,2D]$。这些区间重数有绝对上界，因为每个长块只取一处，$D=o(P)$。以下三类代表格合计 $d\sum A_i\ll s^{-6}$：

1. $|A\cap B_i|\ge D/3$。由 (A2) 及 $A_i\ll\int_{J_i}F$，有 $dD\sum A_i\ll D^{-1}+\sqrt{vD}+vD\ll s^{-3}$。
2. 短低分量在 $B_i$ 内占长至少 $D/3$。由重数界及 §1(ii)，个数 $O(N\log^2(e/v)/D)=O(N/s)$，再用 $\sum A_i^2\ll1$。
3. $B_i$ 碰到超过 s 个长低分量。除跨越 $B_i$ 左端的一条外，每条都在 $B_i$ 内有入口，故这样的 i 只有 $O(N/s)$ 个，仍用 Cauchy。

余下的 i 称为好指标。各 $B_i$ 至少 $D/3$ 的长度被至多 s 条长低分量覆盖，可在其中一条内取长 $W=s^2/10$ 的区间 $U_i\subset B_i\cap A^c$。因此

$$\sum_{i\text{ 好}}\int_{U_i}|f|^2\ll v.\tag{A7}$$

## 4. 局部调制：判别同相核心与可能抵消的背景

固定非负 $\psi\in C_c^\infty(0,1)$，积分 1。以 $b_i$ 为 $U_i$ 左端，记 $\psi_i(x)=W^{-1}\psi((x-b_i)/W)$（周期化）。定义

$$Z_i=\int\psi_i(x)e(-(x-x_i)) f(x)dx,\qquad B_i(y)^*=\int\psi_i(x)e(-(x-x_i)) k(x-y)dx.$$

此处 $B_i(y)^*$ 表示测试核，与区间 $B_i$ 区分。X 是整数，调制函数在长圆上单值。对 $t=|y-x_i|_X$，有下列一致界：

* $t\le3/16$ 时 $-\Re B_i(y)^*\gg D^{-2}$。事实上把 $\sin^2\pi(x-y)$ 展开，调制后常数项为 $-e(x_i-y)/4$，实部严格负且离零；分母倒数在 $U_i$ 上 $\asymp D^{-2}$，导数 $O(D^{-3})$。其他两项频率为 $-1,-2$，分部积分各付 $O(D^{-2}/W+D^{-3})$。因此整个代表格同号贡献，邻近的这部分质量也同号。
* 对全部 y，$|B_i(y)^*|\ll W^{-2}$。利用 $k(z)=X^{-1}\sum_{|h|<X}(1-|h|/X)e(hz/X)$ 及 $1-|h|/X\le (X-h)/X$，绝对值至多
$$\frac{C}{X}\sum_{l=1}^{2X}\frac lX(1+Wl/X)^{-4}\ll W^{-2}.$$
这是调制到三角权消失端点所获的因子。若 $t\le D/2$ 或 $t\ge4D$，还分别有直接界 $O(D^{-2})$、$O(t^{-2})$，由核尾即可。
* 对舍格，$\int|B_i(y)^*|d\lambda(y)\ll d/W$。距 $U_i$ 不超过 W 的 $O(W)$ 格用 $W^{-2}$；其余格用距区间的平方倒数逐格累加。常数背景 $-d$ 的调制积分也为 $O(d/W)$。这一步没有把舍格的总质量当作小量。

写 $t_i(y)=|y-x_i|_X$，$M_i(E)=\nu\{y:t_i(y)\in E\}$。对好指标，把核心外一切可能抵消的项按绝对值放到右侧：

$$A_i\ll D^2|Z_i|+D^2d/W+M_i((3/16,4P])+(D/W)^2 M_i([D/2,4D])+D^2\int_{t_i>4P}t_i^{-2}d\nu.\tag{A8}$$

乘 $A_i$ 后对好指标求和，记 $S=\sum_{i\text{ 好}} A_i^2$：

1. 由 (A7)，$\sum|Z_i|^2\ll v/W$。第一项合计 $\ll\sqrt S D^2\sqrt{v/W}\le c S+O_c(D^4 v/W)$，而 $D^4v/W\ll s^{-1}$。常数 c 可任取小。
2. 第二项合计 $\ll D^2\sqrt v/W\ll s^{-3/2}$，只用原粗界 $d\sum A_i\le du\ll\sqrt v$。
3. 第三项合计 $O(s^{-1})$，因为将 $x_i$ 换为 $J_i$ 中任一点后，距离仍至少 $3/16-1/8=1/16$，可用 (A5)。第四项须单独用 (A4) 的 D 量级环带（有限次放宽端点），总计 $\ll(D/W)^2(D^{-1}+\sqrt{vD}+vD)\ll s^{-1}$。此处若仅用 (A5) 会丢失所需幂次。
4. 末项合计 $O(D^2/P^2)$。按两长块循环序号距离 j 求和，在 $t_i>4P$ 限制下核 $t_i^{-2}\ll P^{-2}(1+j)^{-2}$，再用 $A_i\le m_i$、$\sum m_i^2\ll1$ 和离散 Cauchy。

吸收首项得 $S\ll s^{-1}$。于是好指标的 $d\sum A_i\ll d\sqrt{N/s}=s^{-6}$，合并 §3、(A6) 得 $du\ll s^{-6}$。再由 $|f-k*\nu|\ll d$（舍格逐格核尾）、$\int k*\nu=u$ 及 (A3)，有

$$d\int_A f\le du+O(d^2|A|)\ll s^{-6}=v^{6/11}.\tag{A9}$$

## 5. 放大和适用范围

回到概率圆。对角稿 §4 原式中的两处 $\sqrt v$ 现在均可替换：$P_X-N_X\le v+O(d\int_A f)\ll s^{-6}$，且 $d_Tu\ll du\ll s^{-6}$。由 $P_H=2p_n/3+O(n/H+H/n^2)$ 及原核比较 (5)，对所有整数 $Y\ge X$、$r=Y/X$，

$$0\le N_X-N_Y\ll r^2(N_T-N_X)\ll r^2s^{-6},\qquad Y\int|C_Y-G_Y|^2\le P_Y-N_Y+2d_Yu\ll r^2s^{-6}.$$

其中 $n/Y+Y/n^2\ll r^2 v$。这给 (A1)。固定倍时误差 $O(v^{6/11})=o(\sqrt v)$；任意慢增 $r=o(v^{-3/11})$ 时一致消失，特别可指定 $r\asymp v^{-\alpha}$、$0<\alpha<3/11$。端点 $r\sim\eta v^{-3/11}$ 只给 $O_\sigma(\eta^2)$。未从 $v\to0$ 推出可任取某个固定正幂的 Q 放大。

取固定小 $\eta>0$，$Y=\lfloor\eta Xs^3\rfloor$，则 $Y/n\sim\eta Qs^3\to\infty$，$Y/n^2=o(1)$。由对角稿 §3，$c_\sigma\le V_Y(\sqrt{n/Y})\ll_\sigma\eta^2+u\sqrt{n/Y}$，这里用 $C_Y^2\le |C_Y-G_Y|^2+2|C_Y|G_Y$。固定 $\eta$ 使首项小于 $c_\sigma/2$，故

$$Qs^3\ll_\sigma u^2\ll_\sigma Q^2s^{-12},\qquad s^{15}\ll_\sigma Q,\qquad V_X(d)\gg_\sigma Q^{-11/15}.$$

该下界如沿许可列失败，抽比值趋零子列即自动 $v\to0$。全部幂次只需手算，未运行构建。

**反检及下一步。** 单峰 $k$ 在整数零点可很小，不能用低区孤点排除；整段调制利用了峰旁长区间。两相反调制相位的近邻峰可以相消，但须在 (A5) 支付离开核心的成对质量；处在测试区间内的其他重格更危险，(A8) 第四项必须使用 (A2) 的 $D^{-1}$ 量级。平滑背景逐格只有 $O(d)$，直接用此界会把第二项估成 $D^2\sqrt v=s^{1/2}$；调制后才有 $d/W$。这里依赖真实正测度、差指示的幂等及累计差计数，未断言对任意正核混合成立。建议独立复算 (A8) 的同相半径、环带项与舍格项。新下界仍趋零，首个未证目标是排除 $v\to0$，亦未由此推出碰撞。
