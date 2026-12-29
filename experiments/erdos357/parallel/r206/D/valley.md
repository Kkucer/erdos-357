# §208 D｜整数侧点与低谷：开放 E 稿之前的独立证明

仅采用题设、`../../r201/diagonal.md`（下称短稿）与 `../../r201/A/review.md` §9–11 已审的面积估计。本文未读当批他稿，未构建。以下为独立候选，需他人复核。

## 1. 长圆、真实截取和反设

沿短稿的正密度合法上半段，$X=nQ$ 整数，$Q\to\infty$，$Q^4=o(n)$，$d=(m+1)/X\asymp_\sigma Q^{-1}$，$p_n=\sum 1/a_i$。长 X 圆取普通长度，$r(x)=\operatorname{dist}(x,X\mathbb Z)$。将 $|\sum_i e(S_i\theta)|^2d\theta$ 推前为 $\mu$，令

$$f(x)=C_X(x/X),\quad k(x)=L_X(x/X),\quad f+d=k*\mu,\quad A=\{f>d\},\quad v=\int_{A^c}f^2.$$

用短稿 §4 的 $4X$ 个长 $1/4$ 的半开格，保留 $\mu$ 质量 $>10d$ 的格，限制得 $\nu$，$u=\|\nu\|$，$\delta=du$，$\lambda=\mu-\nu$。保留格整个在 A 内，$\delta\ll d\int_A f\ll_\sigma\sqrt v$，$\|k*\lambda\|_\infty\ll d$（单位区间 $\lambda$ 质量 $O(d)$，$k\ll(1+r^2)^{-1}$）。目标 $\delta\ll_\sigma v^{6/11}$。若失败可取序列

$$v\to0,\qquad \delta/v^{6/11}\to\infty,\qquad J=\lfloor\delta^{-1/3}\rfloor\to\infty.$$

用 P14 有 $v\gg_\sigma Q^{-4/5}$，从而 $1/Q\ll_\sigma v^{5/4}$，$J/Q=o(\delta)$，$J\ll Q$。由 A 稿 (T5) 取其优化尺度，$d^2|A|\ll_\sigma(v\log(e/v))^{2/3}=o(\delta)$。记 $A_s$ 为 s 邻域。由短稿 §2，长至少 1 的补分量有 $O(v/d^2)$ 个。对长不足 1 的补分量，不能直接在短分量用整个单位区间的导数界，改用 A 稿 (T4)，得到短分量总长 $O(v\log^2(e/v)/d^2)$ 即足够。因此对任意固定 C 有

$$d^2 |A_{CJ}|\ll_C d^2|A|+v\log^2(e/v)+Jv=o(\delta),\qquad d\int_A f\le\delta+O(d^2|A|).\tag{1}$$

这里短分量只使用带对数的上界。后式用 $f\le k*\nu+O(d)$，$\int k=1$。

## 2. 多尺度对质量及重峰的分离

令 $G_H=L_H*\nu$（此处将测度拉回单位圆），$N_H=H\int G_H^2$，$P_H=H\int C_H^2$。短稿 §4 给

$$N_X\ge P_X-O(\delta),\qquad H\int|C_H-G_H|^2\le P_H-N_H+2d_Hu.\tag{2}$$

第一式由 (1)、$|f-k*\nu|\ll d$ 和低部代价 v 得。写 $K_H=H L_H*L_H$，$N_H=\iint K_H((x-y)/X)d\nu(x)d\nu(y)$。对 $T=\lfloor X/2\rfloor$ 及 $T=\lfloor X/(100J)\rfloor$，$P_T-P_X\ll_\sigma X/(TQ)+Q/n$，故

$$0\le N_T-N_X\ll_\sigma (X/T)\delta.$$

由短稿 (5) 及 (2)，对所有整数 $Y\ge X$，

$$Y\int |C_Y-G_Y|^2\ll_\sigma (Y/X)^2\delta.\tag{3}$$

这里 $Y/n^2\le(Y/X)^2Q/n$。特别取 $2X$，记 $\widehat\nu(h)=\int e(-hx/X)d\nu(x)$，则

$$X^{-1}\sum_{|h|<X}w_X(h)|I(h)-\widehat\nu(h)|^2\ll_\sigma\delta.\tag{4}$$

这一步用 $w_{2X}\ge1/2$，包含 $I(0)=0$。

以下在双积分内记 $r=r(x-y)$。所需三条界为

$$\iint_{r\le1} r^2d\nu d\nu\ll\delta,\quad \iint_{1/16\le r\le 20J}d\nu d\nu\ll J\delta,\quad \iint_{r> 4J}r^{-2}d\nu d\nu\ll\delta/J.\tag{5}$$

常数可依赖 $\sigma$。由短稿 §4 的核差公式，$y=\pi r/X$，$K_T-K_X$（自变量为 $r/X$）至少为常数倍的 $(y\cot y)\int_{Ty}^{Xy}t(1+t)^{-4}dt$，另有非负项 $\gg (1-y\cot y)((Ty)^{-2}-(Xy)^{-2})$。取半尺度，$r\le1$ 给 $\gg r^2$。取 $T=\lfloor X/(100J)\rfloor$，$1/16\le r\le20J$ 上积分有正的常数下界；$r>4J$ 上 $Ty\gtrsim1$，积分前一倍区间给 $\gg (Ty)^{-2}$，两项相加给 $\gg J^2/r^2$，也包括 $y=\pi/2$。由相应的 $N_T-N_X$ 界即得 (5)。此外 $\iint_{r\le1}d\nu d\nu\ll1$，由 $N_X\ll1$ 和 $K_X\gg1$ 在该范围成立。

**分离。** 固定大常数 K，令 E 为保留格内符合下列两式的中心 x：

$$\nu\{y:1/16\le r(x-y)\le20J\}\le KJd,\qquad \nu\{y:r(x-y)<1/16\}>2KJd.$$

第一式不成立者由 (5) 至多占 $O(1/K)$ 的 $\nu$ 质量比例。两式中仅第二式失败者，每点 J 邻域内质量至多 $3KJd$。把长圆均分成长度在 $[J/2,J]$ 的格，遇到这种点的格全在 $A_J$，故这部分质量 $\ll Kd |A_J|=o(u)$，用 (1)。先定 K 后取 n 大使 $\nu(E)\ge0.99u$。任意两 E 点距离要么 $<1/8$，要么 $>10J$，否则第二点的小邻域与第一点的环带上限矛盾。由三角不等式，距离 $<1/8$ 是 E 上的等价关系。各类直径 $<1/8$，类间距 $>10J$。记类质量为 b，则 $\sum b^2\ll1$。

## 3. 整数平移的双向计数

记 $\omega_j=(1-|j|/J)_+$，$j\in\mathbb Z$，$E_X=f+d$，$g=k*\nu$，

$$B_j=\int [2E_X(x+j)-g(x+j)]d\nu(x).$$

它是有序对测度 $\nu\otimes\nu+2\nu\otimes\lambda$ 对非负核的积分，特别 $B_j\ge0$。由 $I^2=I$，非零频率 $\widehat\mu(h)=I(h)$，并单独计 $h=0$，得

$$ B_j+B_{-j}=2f(j)+4\delta-\frac2X\sum_{|h|<X} w_X(h)|I(h)-\widehat\nu(h)|^2\cos(2\pi jh/X).\tag{6}$$

不需 $\nu$ 对称。$\sum_j\omega_j e(jh/X)\ge0$，故加权求和后余项非正；再由 (4) 扣去 $B_0=f(0)+2\delta-O(\delta)$。对 $0<|j|<J$，短稿 §1 的计数与分部求和给

$$f(j)=p_n\int_{-1}^1(1-|t|)e(jt)dt+O((1+|j|)(Q^{-1}+Q/n))=o(\delta)$$

一致，因非零整数处主项恰为零，$J/Q=o(\delta)$。所以

$$\sum_{j\ne0}\omega_j B_j\le (2+o(1))J\delta.\tag{7}$$

在对称平移和下，$\nu\otimes\nu$ 内含 E 端点者可由两种方向分别计数，再扣除两端均在 E 的重复项。$2\nu\otimes\lambda$ 足以支付 E 到 $\lambda$ 的两倍。这给

$$2\sum_{j\ne0}\omega_j\int_E E_X(x+j)d\nu(x)\le (2+o(1))J\delta+\sum_{j\ne0}\omega_j\iint_{E^2} k(x+j-y)d\nu(x)d\nu(y).$$

重复项为 $O(\delta)$：同类点 $k(x+j-y)\ll r^2/j^2$ 靠整数零点和 (5)，异类点距离 $>10J$，故核 $\ll r^{-2}$，由 (5) 乘 J。于是左侧去掉 2 后至多 $(1+o(1))Jdu$。若 $f(x+j)>d/2$，则 $E_X(x+j)>3d/2$。由非负性及 $\nu(E)\ge0.99u$，舍去 $|j|<J/20$ 后，仍有 $\gg Ju$ 的 $d\nu(x)$ 乘计数测度的点对满足

$$x\in E,\qquad J/20\le|j|<J,\qquad f(x+j)\le d/2.\tag{8}$$

不要求整数点的值趋于零；需要其低于阈值固定比例。仅按一个方向计入 E 端点，(7) 的系数 2 就不够。

## 4. 导数、谷宽及计费

记 $D(z)=\int(1+r(z-y)^2)^{-1}d\mu(y)$。由 $k$ 的正弦商求导（零点附近用频率支撑），$\sup_{|s|\le2}|f''(z+s)|\ll D(z)$。更直接，$k=|X^{-1}\sum_{i<X}e(ix/X)|^2$，括号内及一次导数都 $\ll(1+r(x))^{-1}$（远处由几何和求导），故 Cauchy 给

$$|f'(z+s)|\ll\sqrt{(f(z+s)+d)D(z)},\qquad |s|\le2.\tag{9}$$

按 $x\in E$ 及 $J/20\le|j|<J$ 求平均，有

$$\int_E\sum_j D(x+j)d\nu(x)\ll J\delta+J^{-1}.$$

确实 $\lambda$ 部分至多 $O(Jdu)$；$\nu$ 部分 $r\le1$ 每核 $O(J^{-2})$，近对质量有界；$1<r\le4J$ 对每对求 j 和为 $O(1)$，用 (5)；更远者付 $O(J/r^2)$。所以 (8) 中仍有 $\gg Ju$ 对满足 $D(x+j)\le C d J$，因为 $J\asymp\delta^{-1/3}$，$dJ\cdot Ju=J^2\delta\asymp J^{-1}$。由每点最多 $2J$ 个 j，存在一批 E 类，合计质量 $\gg u$，每类能选一个 x 有 $\gg J$ 个这样的 j。再舍去 $b>C'/u$ 的类仍余质量 $\gg u$，因为 $\sum b^2\ll1$。

**每类计费。** 若至少一半的可用 j 的 $[x+j-1,x+j+1]$ 内有 $f>d$ 的点，则由连续性从低点到高点必经过 $[d/2,d]$，且该带上由 (9) 有 $|f'|\ll d\sqrt J$。因此属于低部的平方积分每次至少 $\gg d^2/\sqrt J$，同类这些区间覆盖重数至多 3。总计 $\gg d^2\sqrt J$。若有一个可用 j 的整个区间均 $f\le d$，则它所在低分量长至少 2，从 x 往该点的路径上有该分量入口，$f(x)>d$。由短稿 §2 入口朝内的单位区间贡献 $\gg d^2$，落在距 x 至多 $J+2$ 内。且此情形必有 $b\ll J^2d$：在 $x+j+1/2$，同类任意 y 的 $k(x+j+1/2-y)\gg J^{-2}$，而 $E_X\le2d$。不同类计费区间不交。

若后一类占质量 $\gg u$，则 $v\gg d^2u/(J^2d)=\delta/J^2\gg\delta^{5/3}$；否则前一类合计质量 $\gg u$，每类 $b\le C'/u$，至少 $\gg u^2$ 类，故

$$v\gg d^2 u^2\sqrt J\gg\delta^{11/6}.$$

均与反设矛盾，证得 $du\ll_\sigma v^{6/11}$。由 (1) 的非渐近形式，$d\int_A f\ll_\sigma v^{6/11}$ 同样成立。此处没有假设每个整数移位都在峰肩，远离峰肩的长谷只收一次费用。

## 5. 放大与反演

取消反设后，(2)–(3) 的推导中用 $v^{6/11}$ 代替 $\delta$ 作上界（$Q^{-1}+Q/n\ll_\sigma v^{6/11}$），故对所有整数 $Y\ge X$，

$$Y\int|C_Y-G_Y|^2\ll_\sigma (Y/X)^2 v^{6/11}.$$

只需处理 $v\to0$。取 $Y=\lfloor\eta X v^{-3/11}\rfloor$，固定充分小 $\eta>0$。由 P14 的 $v\gg Q^{-4/5}$ 与 $Q^4=o(n)$，$Y/n\to\infty$、$Y/n^2\to0$。短稿 §3 的平方根阈值正下界和 $G_Y\ge0$ 给

$$c_\sigma\le V_Y(\sqrt{n/Y})\le O_\sigma(\eta^2)+2u\sqrt{n/Y}.$$

从而 $Q v^{-3/11}\ll_\sigma u^2\ll_\sigma Q^2v^{12/11}$，即 $v\gg_\sigma Q^{-11/15}$。以上只证明所给必要条件，不声称解决原问题。
