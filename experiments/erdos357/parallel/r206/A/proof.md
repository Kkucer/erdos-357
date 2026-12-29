# §207 A｜可变调制窗、块质量分布与放大

**独立候选证明，待复核。** 本节只以 [§206 本组稿](report.md) 和 §205 以前的证据为起点。复算未发现旧稿 (A2)、低区计数或 (A8) 的反例。下面改用随代表格质量变化的窗宽，并对同一环带内一批低窗平均。所得块质量分布在向上放大后仍可使用，因而末端不必对所有峰统一支付一次积分。

## 1. 命题与输入

固定 $\sigma>0$。合法上半段 $n/2\le a_1<\dots<a_m\le n$，$m\ge\sigma n$，所有非空连续和互异。$X=nQ$ 为任意整数，$Q\to\infty$，$q=Q/n\to0$。圆周概率积分，$I(h)$ 为非零有符号前缀差指示，$I(0)=0$，$w_H(h)=(1-|h|/H)_+$，$e(z)=\exp(2\pi i z)$。记

$$C_H(\theta)=H^{-1}\sum_h w_H(h)I(h)e(h\theta),\quad d_H=(m+1)/H,\quad V_H(t)=H\int_{|C_H|\le t}C_H^2.$$

设 $d=d_X\le a\le Q^{-1/2}$，$v=V_X(a)$，$z=a^2Q$，$\delta=v^{4/7}+q$，$E=(\sqrt v+q)^{1/3}$。沿用 [对角稿](../../r201/diagonal.md) §4 的 $4X$ 格、阈值 $10a$ 截取真实正测度得 $\nu$，$u=\nu(\mathbb T)$、$G_H=L_H*\nu$，其中 $L_H=H^{-1}\sum_h w_H(h)e(h\cdot)$。下列常数仅依赖 $\sigma$。对所有整数 $Y\ge X$、$r=Y/X$、$t>0$，有

$$a u+aX\int_{C_X>a}C_X\ll v^{4/7}+\sqrt v\,q^{1/6},\qquad Y\int|C_Y-G_Y|^2\ll r^2\delta,\tag{B1}$$

$$V_Y(t)\ll r^2\delta+E+v^{2/5}\max(1,t/a)^{3/5}.\tag{B2}$$

特别，

$$\boxed{v^{4/3}\sqrt{v^{4/7}+q}\gg z,\qquad v\gg\min\{z^{21/34},\ z^{3/4}q^{-3/8}\}.}\tag{B3}$$

若 $n\ge Q^{23/17}$，整个阈值区间均有 $v\gg z^{21/34}$，特别 $V_X(d)\gg Q^{-21/34}$。集合补集推论见 §7。只需证明 $v\to0$ 情形，其余由 $v\le1$、$z\le1$、$a\int_{C_X>a}X C_X\le1$、$au\ll1$ 及 $Y\int G_Y^2\le X\int G_X^2\ll1$ 得到；或对失败比值抽子列。最后的核单调性见下文。

上游只调用对角稿的 §1 差计数、$v\gg1/Q$、§2 局部导数及一次积分粗界、§3 固定平方根高度的正下限、§4 核比较 (5) 和截取基本式。下文重新给出环带、低区、调制和放大的各项估计。无需 (F)、好尺度或 $Q^4=o(n)$。

## 2. 环带和低区复算

转到长 X 圆，长度积分，距离记 $|\cdot|_X$。$S_j$ 为前缀含 $S_0=0$，$\mu$ 是 $|\sum_{j=0}^m e(S_j\theta)|^2d\theta$ 推前到长圆的测度，$\nu$ 亦用推前记号。写

$$k(x)=L_X(x/X)=\frac{\sin^2\pi x}{X^2\sin^2(\pi x/X)},\quad f(x)=C_X(x/X)=k*\mu-d,\quad A=\{f>a\},\quad F=f1_A,\quad B=f-F.$$

有 $\|B\|_2^2=v$（因 $f\ge-d$），$\|f\|_2^2\le1$，$a\int F\ll\sqrt v$。置 $P=v^{-1/2}$，$N=v/a^2$。则 $P=o(Q)$。细格长 $1/4$，$\mu(J)>10a$ 时保留整格，否则舍去。保留格上 $f\ge(4/\pi^2-1/10)\mu(J)>a$，故 $\nu(J)\ll\int_J F$；$\lambda=\mu-\nu$ 各格质量至多 $10a$，$|f-k*\nu|\ll a$。

### 2.1 任意中间尺度的环带

对 $1\le R\le100P$，有

$$\iint_{R/2\le |x-y|_X\le4R} F(x)F(y)dxdy\ll R^{-1}+\sqrt{vR}+vR.\tag{B4}$$

旧稿若直接把全段计数误差 $O(1/Q+q)$ 乘 R，在 $q\gg v$ 时不能用。取非负偶光滑 $\rho$，离零紧支，在上述归一环带至少为 1，$B_R f(x)=\int\rho(t)f(x+Rt)dt$。由 Fourier 乘子，$\|B_R f\|_2^2\ll 1/R$，$\|B_R\|_{2\to2}\ll1$。由 $I^2=I$，写 $p_n=\sum 1/a_i$、$b_R(x)=(1-|x|)_+^2\widehat\rho(Rx)$，有

$$\langle f,B_R f\rangle=X^{-1}\sum_h I(h)b_R(h/X)=p_n\int b_R+O(1/Q+q/R^2).$$

确实从 0 到 $Xx$ 的正差计数误差除 X 为 $O(1/Q+qx^2)$，$\int_0^1|b'_R|\ll1$、$\int_0^1 x^2|b'_R|\ll R^{-2}$，分部求和即可。主积分换掉三角平方权为 $\rho(0)/R=0$，代价 $O(R^{-2})$。换成 F 的交项 $\ll\sqrt{v/R}+v$，再乘 R；$1/Q\ll v$，$q\le1$，得 (B4)。只有在换成非负 F 后才限制积分域。若 $R\to\infty$，两侧或一侧改用保留格质量或其格中点的点质量，对任意固定常数倍环带仍成立：先扩大为所涉整格，使用格积分下界，再作有限次环带覆盖。

### 2.2 低区的无对数判据

记 $b(J)=\int_J|B|^2$。存在绝对 $c>0$，使长 $l\ge1$ 的任意区间 J 若遇 A，就有

$$b(J)\ge c a^2\qquad\text{或}\qquad \int_J F\ge c a l.\tag{B5}$$

先取单位窗 U 遇 A。若 $\int_U F\le a$，则 $\int_U|f|\le2a$，对角稿 §2 给 $\sup_U|f'|\ll a$。从见证点沿较长一侧，有绝对正常长度保持 $f\ge a/2$。故若 $b(U)<c_1 a^2$，必有 $\int_U F\ge c_1 a$，取 $c_1$ 足够小。在 $b(J)<c_1a^2$ 时，J 内每个单位窗的一次积分要么为 0，要么至少 $c_1a$。随左端连续，且至少一个窗取正值，故全部取后者。取 $\lfloor l\rfloor$ 个不交窗即得。这同时处理密集短低谷及端点相切，无须给每个短低谷单独收费。

取 $R=v^{-1/3}$。对 $x\in A$，若 $b([x,x+2R])\ge c a^2$，此类 x 总长 $O(RN)$；其余 x 由上证的连续性，$[x+R,x+2R]$ 的 F 积分 $\gg aR$。结合 (B4)，

$$a^2|A|\ll Rv+R^{-2}+\sqrt{v/R}+v\ll v^{2/3}.\tag{B6}$$

将整圈合并为细格对齐的长块，长度在 $[P,2P]$（均分格数给 $\lfloor X/(3P/2)\rfloor$ 块）。非空指块内有保留格。由 (B5) 及 $a\int F\ll\sqrt v$，非空块数 $\ll N+\sqrt v/(a^2P)\ll N$。后面只用这一批块，尺度 D 与窗宽可以另选。

## 3. 代表格与非核心质量

写 $P_H=H\int C_H^2$、$N_H=H\int G_H^2$（此处积分回到概率圆），$T=\lfloor X/2\rfloor$，$K_H(x)=H\int L_H(\theta)L_H(\theta+x)d\theta$。对角稿 §4 给 $0\le N_T-N_X\ll\sqrt v+q$；这里用 $P_X-N_X\le v+O(a\int F)$ 和 $N_T\le P_T+2d_Tu$，暂用旧粗界。由该稿的 $-g'$ 估计，对 $1/16\le t\le E^{-1}$，

$$K_T(t/X)-K_X(t/X)\gg\min(t^2,t^{-2})\gg E^2.$$

在长圆上积分核差，利用处处非负得这段距离的 $\nu\otimes\nu$ 质量 $O(E)$。其余至 $10P$ 按 (B4) 二进求和，代价 $O(E+\sqrt{vP}+vP)=O(E)$。故

$$\iint_{1/16\le |x-y|_X\le10P} d\nu(x)d\nu(y)\ll E.\tag{B7}$$

每个非空块质量 $m_i$，取最大质量细格 $J_i$，中点 $x_i$，质量 $A_i$，记 $w_i=A_i/a$。由 $A_i\ll\int_{J_i} F$ 有 $\sum A_i^2\ll1$。块内任一点距其 $1/16$ 内的本块质量至多 $2A_i$，所以

$$\sum(m_i-2A_i)_+^2\le\sum m_i(m_i-2A_i)_+\ll E,\qquad\sum m_i^2\ll1.\tag{B8}$$

## 4. 关键分布式：随格质量调节窗宽

要证对任意 $w\ge1$，

$$\boxed{\sum_{m_i\le aw}m_i^2\ll E+v^{2/5}w^{3/5}.}\tag{B9}$$

由 (B8) 只需估 $\sum_{w_i\le w} A_i^2$。若 $w\ge v^{-2/3}$ 平凡。否则置

$$D=(w/v)^{1/5},\qquad v^{-1/5}\le D\le v^{-1/3},\qquad w=vD^5\le D^2,\qquad vD^3=w/D^2.$$

固定充分大的绝对常数 L。$w_i\le100LD$ 的全部代表格合计平方量 $\ll_L vD^2$，由块数界。以下只计 $100LD<w_i\le w$。令

$$W_i=L D^2/w_i,\qquad L\le W_i<D/100,\qquad B_i=x_i+[D,2D].$$

各 $B_i$ 重数有界，因为 $D=o(P)$，每块只选一处。由 (B4) 和 $vD^3\le1$，

$$\sum_i A_i\int_{B_i}F\ll D^{-1},\qquad \sum_i A_i\nu\{D/2\le|y-x_i|_X\le4D\}\ll D^{-1}.\tag{B10}$$

### 4.1 无足够低窗的指标

将 $B_i$ 左起切成 $\lfloor D/W_i\rfloor$ 个长 $W_i$ 的窗，余段不用。若至少一半窗遇 A，则由 (B5)，或 $\int_{B_i}F\gg aD$，或 $b(B_i)\gg a^2 D/W_i$。第一类由 (B10) 得 $\sum A_i^2\le aw\sum A_i\ll w/D^2$。第二类有 $a^2D/W_i=a A_i/(LD)$，故 $A_i^2\ll_L wD b(B_i)$，加总 $\ll_L vwD\le C_L vD^3$。

对其余指标，取所有不遇 A 的完整窗 $U_{ij}$，其数 $h_i\asymp D/W_i$。固定非负光滑 $\psi$ 紧支于 $(0,1)$、积分 1，将它缩放到各 $U_{ij}$，每份积分仍为 1，再取算术平均得 $\psi_i$。有 $\int\psi_i=1$，$\|\psi_i\|_\infty\ll1/D$ 且支撑在低区。令

$$Z_i=\int\psi_i(x)e(-(x-x_i))f(x)dx,\qquad H_i(y)=\int\psi_i(x)e(-(x-x_i))k(x-y)dx.$$

于是 $\sum |Z_i|^2\ll v/D$，较仅取一个短低窗时节约 $W_i/D$ 的因子（逐指标的局部平方积分系数从 $1/W_i$ 降到 $1/D$）。

### 4.2 对旧 (A8) 的逐项反检

写 $t_i=|y-x_i|_X$。下列常数与 L 无关，只要求 L 超过绝对常数。

1. **核心。** $t_i\le3/16$ 时 $-\Re H_i(y)\gg D^{-2}$。展开 $\sin^2\pi(x-y)$，调制后的常数项为 $-e(x_i-y)/4$，余两项频率为 $-1,-2$。分母倒数在每窗 $\asymp D^{-2}$、导数 $O(D^{-3})$，每窗归一分部积分误差 $O(D^{-2}/W_i+D^{-3})$，平均仍成立。$\cos(3\pi/8)>0$，故整个 $J_i$ 同号贡献；离开该核心的质量才需计入可能抵消项。X 整数保证调制在长圆上单值。
2. **可能与测试窗重叠的外格。** 一份长 $W_i$ 的测试核绝对值至多 $C W_i^{-2}$：由三角权在调制频率处消失，离散 Fourier 上界是 $C X^{-2}\sum_{l=1}^{2X}l(1+W_i l/X)^{-4}$。另有到该窗的距离平方倒数界。对固定 y，长 $W_i$ 的窗不交，按距离求和至多 $C/W_i^2$；再除以 $h_i$，得 $|H_i(y)|\ll1/(D W_i)$。若 $t_i\le D/2$ 或 $t_i\ge4D$，还分别有直接界 $O(D^{-2})$、$O(t_i^{-2})$。没有假设不同外格的抵消独立。
3. **舍格。** 对每个单窗，距窗不超过 $W_i$ 的 $O(W_i)$ 个细格用 $C W_i^{-2}$，其余用平方倒数，得 $\int |H_i|d\lambda\ll a/W_i$，平均不变。常数 $-d$ 的调制积分也 $O(a/W_i)$。乘 $D^2$ 后是 $O(A_i/L)$，可预先取 L 充分大逐点吸收。若去掉调制，直接用 $O(a)$ 无此结论。

因此，令 $M_i(I)=\nu\{y:t_i\in I\}$，由 $f=k*\mu-d$ 得

$$A_i\ll D^2|Z_i|+M_i((3/16,4P])+(D/W_i)M_i([D/2,4D])+D^2\int_{t_i>4P}t_i^{-2}d\nu.\tag{B11}$$

乘 $A_i$ 后求和。首项由 Cauchy 和吸收至多付 $O(D^4v/D)=O(vD^3)$。第二项用 (B7)，因 $3/16-1/8=1/16$，付 $O(E)$。第三项由 $D/W_i\le w/(LD)$ 及 (B10) 付 $O(w/D^2)$；若仍用旧单窗的 $(D/W_i)^2$ 就不足。末项 $O(D^2/P^2)=O(vD^2)$，按两块循环序号距离 j 有 $1_{t_i>4P}t_i^{-2}\ll P^{-2}(1+j)^{-2}$，再用 (B8)。合并得 (B9)。所有窗口均在选出代表格后按其质量选定，求和没有把 $\nu$ 改成随 Y 变化的测度。

## 5. 一次量及传播误差

由 (B9) 对 $m_i>aw$ 作二进分层，所有 $w\ge1$ 有

$$a\sum_{m_i>aw}m_i\ll E/w+v^{2/5}w^{-2/5}.\tag{B12}$$

小块由数目上界给 $a\sum_{m_i\le aw}m_i\ll vw$。取 $w=\max(v^{-3/7},\sqrt{E/v})$，得 $au\ll v^{4/7}+\sqrt{vE}\ll v^{4/7}+\sqrt v\,q^{1/6}$。由 (B6)，$a\int F\le au+O(a^2|A|)$，故同界。这里 $\sqrt v\,q^{1/6}\ll v^{4/7}+q$，例如按 $q\le v^{4/7}$ 与否分开。

回到概率圆。$P_X-N_X\le v+O(a\int F)$，$N_T\le P_T+2d_Tu$，$P_T-P_X=O(Q^{-1}+q)$。此时 $N_T-N_X\ll\delta$。由核比较 (5) 积分以及 $C_Y-G_Y\ge-d_Y$，有

$$0\le N_X-N_Y\ll r^2\delta,\quad Y\int|C_Y-G_Y|^2\le P_Y-N_Y+2d_Yu\ll r^2\delta,$$

因 $|P_Y-P_X|\ll Q^{-1}+rq$。这证明 (B1)。若把此处新界再代回 (B7)，可把 $E$ 改为 $O(\delta^{1/3}+v^{1/4})$（近端分界取 $\delta^{-1/3}$，远端仍付 $\sqrt{vP}$）。这不改变 (B12) 中 $v^{2/5}w^{-2/5}$ 与 $vw$ 的交点，因而未再改进 (B1) 幂次。

## 6. 在 Y 保留块分布，推出 (B3)

按 $m_i\le aw$ 与否将 $G_Y$ 分成 $G_Y^{\rm lo}$、$G_Y^{\rm hi}$。对任意正子测度，核单调性给 Y 尺度的缩放平方量至多 X 尺度的。又 $K_X(x/X)\ll(1+|x|_X^2)^{-1}$，由对角稿核公式或卷积直接得。对本块及相邻块用常数界，其余按块距平方倒数求和，故

$$Y\int (G_Y^{\rm lo})^2\ll\sum_{m_i\le aw}m_i^2,\qquad Y\int G_Y^{\rm hi}=\sum_{m_i>aw}m_i.$$

取 $w=\max(1,t/a)$。在 $|C_Y|\le t$ 上用 $C_Y^2\le |C_Y-G_Y^{\rm hi}|^2+2t G_Y^{\rm hi}$，再用 (B1)、(B9)、(B12) 得 (B2)。这一步若只使用 $t u$ 会丢失指数。

固定小 $\eta>0$，$Y=\lfloor\eta X/\sqrt\delta\rfloor$，则 $Y/X\sim\eta/\sqrt\delta\to\infty$，$Y/n^2\le\eta\sqrt\delta\to0$。对角稿 §3 在此整数尺度给 $V_Y(\sqrt{n/Y})\ge c_\sigma>0$。先取 $\eta$ 使 (B2) 的 $O(\eta^2)$ 小于 $c_\sigma/3$，再用 $E\to0$，得

$$v^{2/5}\left(\frac{\sqrt{n/Y}}a\right)^{3/5}\gg1,\qquad v^{4/3}\gg a^2Y/n\gg z/\sqrt\delta.$$

因 $v\to0$，最大值中的 1 最终不起作用。按 $v^{4/7}$ 与 q 的大小分支，即得 (B3)。其中 $4/3+2/7=34/21$。当 $q\ll z^{6/17}$ 采用首支即可，隐常数随该限制的常数；由 $z\ge\sigma^2/Q$ 可取全区间条件 $n\ge Q^{23/17}$。

## 7. 与 P14c 的比较、极限及首缺

任意可测 S，$k_0=X|S|$，$h=\max(1,k_0/Q)$。在任意中间尺度，只要

$$h\le c_\sigma\min\{Q^{13/34},\ Q^{1/4}q^{-3/8}\},$$

就有

$$X\int_{S^c}C_X^2\gg_\sigma \min\{h^{-21/13},\ h^{-3}q^{-3/2}\}.\tag{B13}$$

确实取 $z=c\min(h^{-34/13},h^{-4}q^{-3/2})$，c 先取小使 (B3) 两支各至少 $2hz$，再取 $c_\sigma$ 小保证 $z\ge d^2Q$（$d\le2/Q$）。扣除 $k_0a^2\le hz$ 即得，含零测集。若 $n\ge Q^{23/17}$，可直接用 (B3) 首支得 $k_0\le c_\sigma Q^{47/34}$ 时下界 $\gg h^{-21/13}$。原 [P14c，即 (284)](../../../shift_energy.md#L3367) 在 $n\ge Q^{7/5}$、$k_0\le c_\sigma Q^{6/5}$ 给 $h^{-4}$。两者在 $h=O(1)$ 均为正量，$h\to\infty$ 下新下界仍消失；没有得到任意 $o(Q^2)$ 格内质量上界。

**量词。** (B1) 固定倍误差 $O_\sigma(\delta)$，$q=o(\sqrt v)$ 时为 $o(\sqrt v)$；一般只保证 $r=o(\delta^{-1/2})$ 时一致消失。若 $q=O(v^{4/7})$，可指定 $r\asymp v^{-\alpha}$、$0<\alpha<2/7$；$r\sim\eta v^{-2/7}$ 只给 $O(\eta^2)$。未由 $v\to0$ 指定 Q 的固定正幂。$a\sqrt Q\to0$ 时 (B3) 给出的下界仍趋零，尤其 $a=d$；在固定正倍平方根高度则不消失。

**首个未证步骤。** 当前环带内，低区测试误差按总平方量给 $vD^3$，高窗及可能抵消的外格代价给 $w/D^2$。前者来自 $D^{-2}$ 振幅在长 D 窗上的平方，后者用到无符号环带界 $O(D^{-1})$。二者相等即 (B9) 的选择。单独迭代近核预算或再缩短单窗并不降低这两项。继续改善需例如在同一批代表格所见的低窗上控制调制后平方量小于 $v/D$，或从高窗中分离本峰核尾后证明更小的交叉项；这里均未证，也未证明指数最优。原题仍未解决。全程仅纸笔推导，未运行构建。
