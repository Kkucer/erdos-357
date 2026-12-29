# 对角高度下界：从真实前缀测度到三个窗长的比较

§203 组合稿，原始推导见 [主稿](main.md) P201、P202、P13、P14。本文把所用的有限比较写在一起，便于逐条审查。这里只研究正密度合法段的必要条件，不能由下界推出存在两个区间等和。

## 命题

固定 $\sigma>0$，假设 $n/2\le a_1<\cdots<a_m\le n$ 为整数，$m\ge\sigma n$，前缀 $S_i=\sum_{j=1}^i a_j$（含 $S_0=0$）的正差互异。令 $M=m+1$，$I(h)$ 为非零有符号差指示，$I(0)=0$。用圆周概率测度、$e(t)=\exp(2\pi it)$，定义
$$w_H(h)=(1-|h|/H)_+,\quad C_H(\theta)=H^{-1}\sum_h w_H(h)I(h)e(h\theta),\quad d_H=M/H,\quad V_H(a)=H\int_{|C_H|\le a} C_H^2.$$
若整数 $X=nQ$，$Q\to\infty$、$Q/n\to0$，每个 $d_X\le a\le Q^{-1/2}$ 都满足
$$v\sqrt{\sqrt v+Q/n}\gg_\sigma a^2Q,\qquad v=V_X(a).\tag{1}$$
当 $Q^{7/5}\le n$ 时，$v\gg_\sigma(a^2Q)^{4/5}$，特别 $V_X(d_X)\gg_\sigma Q^{-4/5}$。所有渐近断言都对任意满足前提的序列成立；统一下界若失败，可让 $Q,n/Q$ 逐项至少为 j，同时选使比值小于 $1/j$ 的数据。

## 1. 预备估计

写 $p_n=\sum_{i=1}^m1/a_i$，$\sigma\le p_n\le\log2+O(1/n)$。对 $y\ge0$，按窗口第一步计上界、按末步计下界，有
$$p_n y-O(n+(y/n)^2)\le\sum_{1\le h\le y} I(h)\le p_n y.$$
末步 i 至少可取 $\min(i,\lfloor y/a_i\rfloor)$ 种长度；取整损失至多 n，边界至多 $2y/n$ 项各丢 $2y/n$。由分部求和及 $I^2=I$，
$$C_H(0)=p_n+O(n/H+H/n^2),\quad P_H:=H\int C_H^2=2p_n/3+O(n/H+H/n^2),\qquad P_H\le1.$$
令 $L_H=|H^{-1}\sum_{0\le j<H} e(j\cdot)|^2$，$d\mu=|\sum_i e(S_i\cdot)|^2 d\theta$。由 Fourier 系数，$L_H*\mu=C_H+d_H\ge0$。以下简记 $C=C_X,d=d_X$。

任取 $a\ge d$，令 $F=C1_{C>a}$，则 $X\int(C-F)^2=v$。由于 $|h|<a_1$ 时 $\widehat C(h)=0$，
$$v\ge X\sum_h w_{a_1}(h)|\widehat F(h)|^2=Xa_1\iint F(x)F(y)L_{a_1}(x-y)dxdy.$$
为了得到定量的短差界，用离散格保留对角：取任意 $z$，$c_j=C(z+j/(2X))$，$f_j=F(z+j/(2X))$，$0\le j<2X$。未归一 DFT 下 $\widehat c(h)=0$ 对 $|h|<a_1$。故 $\sum|c_j-f_j|^2\ge(2X)^{-1}\sum w_{a_1}(h)|\widehat f(h)|^2\ge a_1\sum f_j^2/(2X)$，最后用非负核及对角。对 z 平均得 $v\ge a_1P_X/(2X+a_1)\gg_\sigma1/Q$。

## 2. 一次积分界

在长 X 圆上用 Lebesgue 测度。令 $f(x)=C(x/X)$，$A=\{f>a\}$，$k(x)=L_X(x/X)$，$r(x)=\operatorname{dist}(x,X\mathbb Z)$。则
$$\sup_{0\le s\le1}|k'(x+s)|\ll(1+r(x)^2)^{-1}\ll\int_0^1 k(x+s)ds.$$
第一式靠近零点用频率模小于 1、系数非负且和为 1；远处求导 $\sin^2(\pi x)/(X\sin(\pi x/X))^2$，分母中的 $X|\sin(\pi x/X)|\ge2r(x)$。第二式用 $X|\sin(\pi(x+s)/X)|\le\pi(r(x)+1)$，分子单位积分 $1/2$。把 $\mu$ 推前到长 X 圆，正卷积给任意单位区间 J 上 $\sup_J |f'|\ll d+\int_J |f|$。

若 J 遇 A，则 $\int_J f^2\gg a^2$：要么 $\int_J |f|>a$，要么导数 $O(a)$，从见证点沿较长的一侧有固定长度保持 $f\ge a/2$。因此 A 的 1 邻域长 $O(a^{-2})$。A 非空时，它的补集每个长至少 1 的分量起点值为 a，首个单位区间同样给 $\int_J f^2\gg a^2$，此次全部计入 v。故长分量至多 $O(v/a^2)$ 个；短分量全在 1 邻域内。对 $1\le T\le X$，A 的 T 邻域满足 $a^2|A_T|\ll1+Tv$，空集亦然。

取 $T=1/v$，由 §1 最终 $1\le T\le X$。长圆上 f 的未归一卷积乘子为 $w_X(h)I(h)$，模至多 1。又 $\|f_-\|_2\le\sqrt v$，所以 $J(x)=\int_0^T f_+(x+t)dt$ 满足 $\|J\|_2\le\sqrt T+T\sqrt v$。Fubini 给 $T\int_A f\le\int_{A_T}J$，故
$$aX\int_{C>a} C\ll_\sigma\sqrt v.\tag{2}$$

## 3. 固定平方根阈值

这里需要 $\liminf V_X(1/\sqrt Q)>0$。给出与 [§21](../../shift_energy.md#L330) 相同的有限矩阵论证，直接用 (2)。若此下极限为零，沿子列取 $a=1/\sqrt Q$，$v=o(1)$，$p_n\to p$。则 $u=X\int F=o(\sqrt Q)$。

固定 $0<\beta<1/4$，$q=\lfloor\beta Q\rfloor$，U 遍历全部连续 q 个前缀点的块，$v_U(\theta)=(e(x\theta))_{x\in U}$，$H_U=X\int F v_Uv_U^*$，$J$ 为全 1 矩阵，P 为去均值投影。非对角把 F 换回 C 得 $w_X(x-y)$，与 1 差至多 $\beta$。每个非零差见于至多 q 块，Parseval 给替换误差平方和至多 $qXv$。对角为 u。因此
$$\mathbb E_U\|H_U-J\|_{\rm HS}^2/q^2\ll_\sigma \beta^2+v/\beta+(u-1)^2/q=O_\sigma(\beta^2)+o_\beta(1).\tag{3}$$

**小峰不能承载固定质量。** 用 §1 同一 $2X$ 格，记 $\theta_j=z+j/(2X)$，取 $H'_U=\tfrac12\sum f_j v_U(\theta_j)v_U(\theta_j)^*$。对 z 在 $[0,1/(2X))$ 均匀平均后，$\mathbb E_{z,U}\|H'_U-J\|_{\rm HS}^2/q^2=O_\sigma(\beta^2)+o_\beta(1)$。确实，用 c 替 f 在 $|x-y|<X$ 无折叠，非对角 DFT 误差在 $2X$ 个剩余类的平方和为 $(X/2)\sum|c_j-f_j|^2$。写 $u_z=\tfrac12\sum f_j$，由 $\sum c_j^2=2P_X$ 得 $0\le u_z\le1/a$，且 $\mathbb E_z u_z=u$。故对角项 $\mathbb E_z(u_z-1)^2/q\le(u/a+1)/q=o_\beta(1)$。这里只沿用 (3) 的最终渐近界。

写 $D_j=\mathbb E_U|\sum_{x\in U}e(x\theta_j)/q|^2$。展开 $\|PH'_UP\|_{\rm HS}^2/q^2$，保留同 j 项再对 U 作 Jensen，得下界 $\tfrac14\sum f_j^2(1-D_j)^2$。对每个 z 有 $\sum_j(D_j-1/q)^2\ll_\sigma 1/\beta$：非零有序差在所有块的重数至多 q，总重数为块数乘 $q(q-1)$，模 $2X$ 无折叠，直接 Parseval。故固定 $t>0$，$\sum_{c_j\le t} f_j^2D_j\ll_\sigma 1/q+t/\sqrt\beta$。配合 (3) 离散版、$(1-D_j)^2\ge1-2D_j$，平均得
$$\limsup V_X(t)\ll_\sigma \beta^2+t/\sqrt\beta.\tag{4}$$

**高峰也无法容纳全谱。** 取 $C(\theta)\ge t$。半径 $t/(8\pi X)$ 内有 $F\ge t/2$，因 $|C'|\le2\pi X$。以 $Pv_U(\theta)$ 的单位方向测试 (3) 的矩阵，零向量情形略去。除去块首相位，$v_U/\sqrt q$ 在此弧变化至多 $\beta t/4$，故 $\limsup\mathbb E_U\|Pv_U(\theta)\|^2/q\ll_{\sigma,t}\beta$。取 $Y=\lfloor\beta X/8\rfloor$，每个长度小于 Y 的正差秩距至多 $q/2$，两端 $O(q^2)$ 对除外均出现于至少 $q/2$ 块。每块两两余弦亏损之和为 $q\|Pv_U\|^2$，且 $q^2/Y=o(1)$，故
$$\limsup(C_Y(0)-C_Y(\theta))\ll_{\sigma,t}\beta.$$
取整数 $K>1/p$。若 $X\|j\theta\|\to\infty$ 对 $1\le j<K$ 均成立，$I\le1$ 给 $\sum_{i,j<K}C_Y((i-j)\theta)\le\sum_{i,j<K} L_Y((i-j)\theta)=K+o(1)$（指标从 0 开始）。另一面 $1-\cos(jx)\le j^2(1-\cos x)$ 给下极限至少 $K^2p-O_{K,\sigma,t}(\beta)$，令 $\beta\downarrow0$ 矛盾。于是全部高峰落入分母小于 K 的有理点半径 $R_t/X$ 的弧中，否则选最远点抽子列。

再抽取，固定哪些弧实际遇高峰。各活跃中心 $\alpha$ 也满足上式的余弦亏损界，常数另依赖 $R_t$，因为 $|C_Y'|\le2\pi Y$。以 r 为它们的分母最小公倍数（空集取 1），$1/r$ 模 1 是固定整数线性组合；相位三角不等式给 $1/r$ 处同一阶亏损。故 $h\le Y/2$ 中非 r 倍数的正差至多 $O(\beta Y)+o_\beta(Y)$。对 $r\nmid a_i$，考虑从 $i+1$ 起的长度 $1\le j\le\lfloor Y/(4n)\rfloor$ 各窗及加上 $a_i$ 的窗，末尾不足处舍去。每对至少一个是这种坏差，每个坏差至多计两次。先取上极限再令 $\beta\downarrow0$，得只有 $o(n)$ 个坏步。严格递增给 $rp\le\log 2$。

对每个活跃中心，$X^{-1}\sum_{|h|\le X} I(h)e(\alpha h)\delta_{h/X}$ 沿进一步子列弱收敛到 $g(x)dx$，其中 $|g|\le p$（总变差由 §1 无相位弱极限支配）。因此 $C_X(\alpha+t'/X)$ 逐点趋向 $(1-|x|)_+ g(x)$ 的 Fourier 变换；有界收敛和 Plancherel 给每弧平方质量上极限至多 $2p^2/3$。至多 r 个中心，故 $\liminf V_X(t)\ge2p(1-\log2)/3$。这里可从实现下极限的子列开始，t 固定后才取子列。与 (4) 先令 t 再令 $\beta$ 趋零矛盾。

## 4. 向较长尺度传递

令 $K_H(x)=H\int L_H(\theta)L_H(\theta+x)d\theta$，$T=\lfloor X/2\rfloor$。对任何整数 $Y\ge X$，有逐点估计
$$0\le K_X-K_Y\ll (Y/X)^2(K_T-K_X).\tag{5}$$
令 $y=\pi\|x\|$，对 $w_H^2$ 作二阶差分，所得 $2w_H(h)^2-w_H(h-1)^2-w_H(h+1)^2$ 为 $4/H$ 倍零点质量减 $2/H^2$ 倍 $[-H,H]$ 指示（两端半权）。故
$$K_H=\frac{1-\cot(y)\sin(2Hy)/(2H)}{H^2\sin^2 y}=\frac{y^2}{\sin^2 y}\left(\frac{1-y\cot y}{(Hy)^2}+(y\cot y)g(Hy)\right),\quad g(t)=\frac{1-\sin(2t)/(2t)}{t^2}.$$
两系数非负。$-t^3g'(t)=2+\cos z-3\sin z/z$，$z=2t$。右端乘 z 后在零点的零阶至二阶导数均为零，三阶导数为 $z\sin z$，所以 $0<z\le\pi$ 时严格正；$z\ge\pi$ 时右端至少 $1-3/\pi$。零点展开右端为 $z^4/60+O(z^6)$，故 $-g'(t)\asymp t/(1+t)^4$。比较 $[Ty,Xy]$ 与 $[Xy,Yy]$ 的积分，用 $(1+t)^{-4}$ 递减，得 (5)。另一项直接比较，$y=0$ 由连续性。

回到一般 $d\le a\le1/\sqrt Q$。把圆周等分为 $4X$ 格，将 $\mu$ 限制在质量大于 $10a$ 的格，得 $\nu$，记 $u=\nu(\mathbb T)$、$G_H=L_H*\nu$。同格内 $L_X\ge4/\pi^2$，故保留的每格 J 上 $C\ge(4/\pi^2-1/10)\mu(J)>a$。由 (2)，$u\ll_\sigma\sqrt v/a$。每个舍格质量至多 $10a$，核尾按格距平方倒数可和，所以 $|C-G_X|\ll a$。记 $N_H=H\int G_H^2=\iint K_H(x-y)d\nu(x)d\nu(y)$。丢掉低部、在高部用 $C^2-G_X^2\le2C|C-G_X|$ 和 (2)，得 $N_X\ge P_X-O_\sigma(\sqrt v)$。又 $0\le G_H\le C_H+d_H$，$H\int G_H=u$，故
$$0\le H\int|C_H-G_H|^2\le P_H-N_H+2d_Hu.$$
令 $\delta=\sqrt v+Q/n$，由 §1 和 $d_Tu\ll\sqrt v$ 可知 $N_T-N_X\ll_\sigma\delta$。对同一 $\nu\otimes\nu$ 积分 (5)，再用上式，得
$$Y\int|C_Y-G_Y|^2\ll_\sigma(Y/X)^2\delta.$$
若 (1) 失败，取比值趋零子列，则 $a^2Q\le1$ 迫使 $v,\delta\to0$。取固定小 $\eta>0$，$Y=\lfloor\eta X/\sqrt\delta\rfloor$，最终 $Y\ge X$ 且 $Y/n^2\le\eta\sqrt\delta\to0$。§3 与 $C_Y^2\le |C_Y-G_Y|^2+2|C_Y|G_Y$ 给
$$0<c_\sigma\le V_Y(\sqrt{n/Y})\ll_\sigma\eta^2+u\sqrt{n/Y}.$$
取小 $\eta$ 即 $v/a^2\gg_\sigma u^2\gg_\sigma Q/\sqrt\delta$，矛盾。若 $Q^{7/5}\le n$，则 $Q/n\le Q^{-2/5}\ll_\sigma(a^2Q)^{2/5}$，代入 (1) 即得所列幂界。
