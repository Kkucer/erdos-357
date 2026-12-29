# §207 E｜对角下界独立盲推：整数平移处的低谷

本稿仅据所给命题及准用的 `r201/diagonal.md`（下称 D）、`r201/A/review.md`（下称 A），未读本批其他稿、共享进度。**候选证明，待非作者核对。** 推得题给三个界。关键在同一段平移上比较连续自相关与整数采样；远处重格贡献通过有序对的反向再计一次，省下因子 2。

## 0. 量词、归一化和反设

固定 $\sigma>0$，$m\ge\sigma n$，$n/2\le a_1<\cdots<a_m\le n$ 为整数，非空连续区间和全互异。整数 $X=nQ$，$Q\to\infty$，$Q^4=o(n)$，$d=(m+1)/X\asymp_\sigma Q^{-1}$，$v=V_X(d)\to0$。用 D 的 $I,C_H,d_H,L_H,K_H,\mu,\nu,G_H$，特别 $\nu$ 是真实前缀测度 $\mu$ 限制在质量严格超过 $10d$ 的 $4X$ 等分格上。隐常数可依赖 $\sigma$，固定的光滑函数和数值截点均取绝对常数。

在长 X 圆上用 Lebesgue 测度和未归一卷积，$r(t)=\operatorname{dist}(t,X\mathbb Z)$。仍以 $\mu,\nu$ 表示由 $\theta\mapsto X\theta$ 推前的测度（质量不变）。写

$$k(x)=L_X(x/X),\quad \xi=\mu-\nu,\quad g=k*\nu,\quad h=k*\xi,\quad f=C_X(\cdot/X)=g+h-d,$$
$$A_+=\{f>d\},\qquad u=\nu(\mathbb T_X),\quad z=du,\quad p=\sum_i1/a_i.$$

$\int k=1$，$k\ll W=(1+r^2)^{-1}$。每个长度 $1/4$ 的原格上 $\xi$ 质量至多 $10d$，故 $0\le h\ll d$。由 D §§1、2、4，

$$v\gg 1/Q,\qquad z\ll\sqrt v,\qquad \int_{A_+} f\ll\sqrt v/d.$$

设 $R=v^{-2/11},\ S=v^{-3/8},\ \epsilon=v^{6/11}=\sqrt{v/R}$。三者取实数；$1\ll R\ll S\ll Q^{3/8}\ll X$。先证明 $z\ll\epsilon$；反设有子列 $z/\epsilon\to\infty$，以下所有 $o(z)$ 对该子列。已知 $1/Q+Q/n\ll v=o(z)$。

## 1. 高值区长度与真实测度短程配对

**长度。** 取 $l=\log(e/v)$。由 A §11 (T5) 及其参数选择（仅用到推 (T6) 之前的集合长度），

$$d^2 |A_+|\ll(vl)^{2/3}=o(\epsilon).\tag{1}$$

由 A §10 (T4)，长 $\le1$ 的低分量总长 $\ll l^2v/d^2$。D §2 的单位导数界给长 $\ge1$ 的低分量至多 $O(v/d^2)$ 个：其首个单位段均在阈值内，端点值 d，$\sup|f'|\ll d$，故至少付常数倍 $d^2$。因此半径 $2S$ 的邻域满足

$$d^2 |(A_+)_{2S}|\ll(vl)^{2/3}+l^2v+Sv\ll Sv.\tag{2}$$

这里长低分量只计入两端各 $2S$，短低分量全计。也可直接在 A §11 的 (T5) 中取其原参数，不把本稿 R 代入。若 $A_+$ 空则 $u=0$，反设已排除。

**配对。** 记 $N_H=\iint K_H((x-y)/X)d\nu(x)d\nu(y)$。同 D §4，$|f-g|\ll d$，$\int_{A_+} f\le u+O(d|A_+|)$，故 $N_X\ge 2p/3-O(z)$；上界由 D 的平方误差式 $N_H\le P_H+2d_Hu$。于是

$$N_X=2p/3+O(z),\qquad 0\le N_{\lfloor X/B\rfloor}-N_X\ll Bz\quad(2\le B\le 100 S).\tag{3}$$

确实 $P_H=2p/3+O(n/H+H/n^2)$，$n/H\ll B/Q$，且 D (5) 的证明给核对所有整数 H 逐点单调。下文 $r=r(x-y)$，配对积分用 $d\nu^2=d\nu(x)d\nu(y)$。由 D (5) 的闭式及其导数界有

$$\iint_{r\le1} r^2d\nu^2+\iint_{r\ge1}r^{-2}d\nu^2\ll z,\qquad \iint_{1\le r\le B}d\nu^2\ll Bz\quad(2\le B\le 12S).\tag{4}$$

第一式取 $H=\lfloor X/2\rfloor$：令 $y_0=\pi r/X$。D §4 的 $g_{\rm D}(t)$ 满足 $-g_{\rm D}'(t)\asymp t/(1+t)^4$，在 $[Hy_0,Xy_0]$ 上积分给 $\gg r^2/(1+r)^4$。若 $y_0\cot y_0<1/2$，用闭式中另一个非负项 $1-y_0\cot y_0$ 代替，给 $\gg r^{-2}$。第二式取 $H=\lfloor X/(4B)\rfloor$，$1\le r\le B$ 时 $Hy_0\le\pi/4$，$Xy_0\ge\pi$，中间固定区间贡献 $\gg1$，且 $y_0\cot y_0\ge1/2$。同理 $K_X((x-y)/X)\ll r^{-2}$ 于 $r\ge1$，而在 $r\le1$ 与 $2/3$ 相差 $O(r^2+X^{-2})$（余弦展开）；该段核下界 $\gg1$，由闭式或重叠核积分得。因而

$$\iint_{r\le1} d\nu^2=p+O(z),\qquad \iint_{r\ge R/2}r^{-2}d\nu^2\ll z/R.\tag{5}$$

最后一式直接取 $H=\lfloor X/R\rfloor$：在 $r\ge R/2$ 的区域 $K_H\gg R^2/r^2$（$Hy_0\ge1$ 最终成立，闭式括号有固定正下界），$K_X\ll r^{-2}$，再用 (3)。

## 2. 舍去中等质量格，分离大格

称 $1/4$ 格质量 $t_J=\nu(J)\ge D_*=C_* d R^2$ 为大格，其中 $C_*$ 是充分大的固定绝对常数，下文取 $10^5$ 即可。其余格上的 $\nu$ 限制记 $\nu_s$，总量 $u_s$。有

$$d u_s\ll v^{9/16}=o(\epsilon).\tag{6}$$

证明：将长圆等分成 $\lfloor X/S\rfloor$ 块，每块长在 $[S,2S]$。每个支撑 $\nu_s$ 的块遇 $A_+$，因为每个被 $\nu$ 保留的原格全在 $A_+$ 内（D §4）。由 (2) 非空块数 $\ll v/d^2$。各块质量平方和最多为 $\nu_s^2$ 在 $r\le2S$ 上的质量。$r<1$ 时每点附近只涉及常数个原格，至多 $O(D_*u)$；其余由 (4) 至多 $O(S z)$。$D_*u\ll R^2z\ll S z$。Cauchy 给 $d^2u_s^2\ll v S z\ll v^{9/8}$，得 (6)。

令 $B_*$ 是所有位于大格的 x，且**没有**大格的点 y 满足 $2\le r(x-y)\le10R$。若此条件违背，则该 y 所在整格的质量至少 $D_*$，均落在 $1\le r\le11R$。由 (4)，被排除的 x 质量至多 $O(Rz/D_*)=O(u/R)$。结合 (6)，

$$\nu(B_*)=(1-o(1))u;\qquad x,y\in B_*\Longrightarrow r(x-y)<2\ \text{或}\ r(x-y)>10R.\tag{7}$$

另有

$$\|h-d\|_2^2=o(z).\tag{8}$$

在 $A_+$ 上由 $h\ll d$ 和 (1) 即得。在补集上 $h-d=f-g$，$\int_{A_+^c} f^2=v$，$0\le g\le2d$。其中 $\int_{A_+^c}g\le u_s+O(\sum_{J\text{ 大}}\sqrt{d t_J})$，因为单格卷积在此处同时至多 $2d$ 和 $O(t_J/(1+r(x-x_J)^2))$，$x_J$ 为格心。大格部分的和至多 $O(u/R)$。所以 $\int_{A_+^c}g^2\ll d u_s+z/R=o(z)$。

## 3. 光滑离零平均：扣除同一峰的必要贡献

固定偶、非负、光滑概率密度 $\rho$，支撑于 $1\le|x|\le2$；令 $P(t)=R^{-1}\rho(t/R)$ 作长圆周期化，$J=P*k*k$。在这一节 $\langle\cdot,\cdot\rangle$ 为长圆实积分。有

$$\langle f,P*f\rangle=pJ(0)+O(1/Q+Q/n+X^{-1})=pJ(0)+o(z).\tag{9}$$

这里须保留 $J(0)$ 的真实主项，而非粗略估成 $O(R^{-2})$。由 $I^2=I$，左边是 $X^{-1}\sum w_X(h')^2 I(h')\widehat\rho(Rh'/X)$，$J(0)$ 则把 I 换为 1。D §1 的累计计数差在 $[-X,X]$ 上为 $O(n+Q^2+1)$，测试函数总变差一致有界（$\widehat\rho'$ 可积），分部求和给 (9)。

记 $D_0=\{(x,y):R/2\le r(x-y)\le4R\}$。$J(0)\ll R^{-2}$，因为 $k*k(t)=K_X(t/X)\ll W(t)$ 且 P 离零。$J$ 偶且 $\|J''\|_\infty\ll R^{-3}$，故由 (4)(5)

$$\iint_{r\le1} J(x-y)d\nu^2=pJ(0)+O(z/R^2).$$

展开 $f=g+(h-d)$ 的自相关，$(h-d)$ 的自相关绝对值由 (8) 为 $o(z)$，交叉项为 $2\iint J(x-y)d\nu(x)d\xi(y)-2z$。其余 $\nu^2$ 项非负。因此

$$\iint_{D_0}J(x-y)d\nu^2+2\iint J(x-y)d\nu(x)d\xi(y)\le2z+o(z).\tag{10}$$

在 $D_0$ 上两点不可能都在 $B_*$。交换 x,y 后，$\nu^2$ 项至少为限制 $x\in B_*$ 的两倍。第二项直接限制 x，二者合并即得

$$\int_{B_*}\int_{D_0(x)}J(x-y)d\mu(y)d\nu(x)\le z+o(z).\tag{11}$$

若不先用 (7)，只保留一次有序对会得到常数 2，不能保证后面整数采样处落到 $f<d$。

## 4. 在整数平移处采样

取 $j\in\mathbb Z$，$p_j=\rho(j/R)/\sum_l\rho(l/R)$，于是 $\sum p_j=1$、$p_j\ll R^{-1}$。定义 $J_0(t)=\sum_j p_j k(t+j)$。则

$$\int_{B_*}\sum_j p_j(f(x+j)+d)d\nu(x)=\int_{B_*}\int J_0(x-y)d\mu(y)d\nu(x)\le z+o(z).\tag{12}$$

逐区核实如下。

* $r\le1$ 时，$k(t+j)\ll r^2/R^2$，因 j 为非零整数，分子 $\sin^2\pi t$，分母 $\gg R^2$。由 (4) 对 $\nu^2$ 的代价 $O(z/R^2)$，对 $\nu\otimes\xi$ 用 $\xi$ 每单位质量 $O(d)$ 亦可。
* $1<r<R/2$ 用 $J_0\ll R^{-2}$ 及 (4) 的 $O(Rz)$ 配对量；$r>4R$ 用 $J_0\ll r^{-2}$ 及 (5) 尾界。两段的 $\xi$ 项按单位质量求和，合计 $O(z/R)$。
* 在 $D_0$，$\|J-P\|_\infty\ll(1+\log R)/R^2$，因为 $\int k*k=1$，在 $r\le R$ 用 $\|P'\|_\infty\ll R^{-2}$ 和一阶截断矩 $O(1+\log R)$，在外用 $\|P\|_\infty\ll R^{-1}$ 和尾质量 $O(1/R)$。对 $J_0$ 有同样估计：整数 X 使 $\sum_{j\bmod X} k(t+j)=1$（频率 $|h'|<X$），$p_j=P(j)(1+O(1/R))$（按圆周余类，支撑不重叠）。以 $P(-t)=P(t)$ 为比较值，按 $r(t+j)$ 分段作同一截断矩估计。$D_0$ 的 $\nu\otimes\mu$ 质量为 $O(Rz)$，由 (4) 及 $\xi$ 单位质量得，故替换误差 $O(z(1+\log R)/R)=o(z)$。再用 (11)。

## 5. 低谷深度、宽度和数量

用 $d\nu(x)p_j$ 在 $x\in B_*$ 上计量样本 $(x,j)$。总量 $(1-o(1))u$。由 (12) 和 $f+d\ge0$，至少 $(1/3-o(1))u$ 的样本满足 $f(x+j)\le d/2$。还需要控制导数，不能用全局 $O(1)$ 粗界。设

$$B(x,j)=\int W(x+j-y)d\mu(y).$$

则 $\int_{B_*}\sum p_j B(x,j)d\nu(x)\ll R^{-2}+z\ll R^{-2}$。对 $r(x-y)\le1$ 用 (5) 和 $W(x+j-y)\ll R^{-2}$；其余同 §4，$D_0$ 上用 $\sum p_j W(t+j)\ll1/R$。$\xi$ 的贡献整体 $O(z)$。最后 $R^2z\ll v^{1/2-4/11}=o(1)$。故取充分大固定常数后，仍有 $\gg u$ 的样本同时满足

$$f(x+j)\le d/2,\qquad B(x,j)\ll 1/(uR^2).\tag{13}$$

取任意这样的样本。$x$ 所在大格 J 的每一点 y 满足 $|x-y|\le1/4$（取近代表），$\sin^2\pi(x+j+1/2-y)\ge1/2$，分母 $\le\pi^2(2R+1)^2$，故 $f(x+j+1/2)+d\gg t_J/R^2\ge3d$，末步由 $C_*=10^5$。另一方面，令 $b(t)=X^{-1}\sum_{l=0}^{X-1}e(lt/X)$，则 $k=|b|^2$，$|b'(t)|^2\ll W(t)$（远处求导几何级数，近零直接估计）。Cauchy 给

$$|f'(s)|\le 2\sqrt{f(s)+d}\left(\int |b'(s-y)|^2d\mu(y)\right)^{1/2}\ll\sqrt{(f(s)+d)B(x,j)}$$

对 $x+j\le s\le x+j+1/2$ 成立，因半单位平移下 W 可比。由 (13)，在 $d/2\le f\le d$ 的部分斜率至多 $O(\sqrt{d/u}/R)$。从首次达到 d 的点往回取上一个 $d/2$，之间完全在低峰带，长度至少 $cR\sqrt{du}=cR\sqrt z$。故该半单位区间给 v 的贡献至少 $c' d^2 R\sqrt z$。

按 x 对 (13) 的好样本比例积分，可取一集合 $B'\subset B_*$，$\nu(B')\gg u$，每个 x 有至少 $cR$ 个不同好整数 j（因 $p_j\ll1/R$）。取其中极大 2 分离集 $x_1,\ldots,x_N$。由 (7) 点距大于 $10R$，半径 2 邻域覆盖 $B'$，这些邻域互不交。各邻域质量平方和至多 $\iint_{r\le4}d\nu^2\ll1$，用 (4)(5)，故 $N\gg u^2$。所有选中半单位区间在同一 x 下因 j 不同而不交，在不同 x 下因间距而不交。于是

$$v\gg u^2 R\cdot d^2 R\sqrt z=R^2 z^{5/2}.$$

代 $R=v^{-2/11}$ 得 $z\ll(v/R^2)^{2/5}=v^{6/11}$，矛盾。这证明 $du\ll_\sigma v^{6/11}$。由 (1) 和 $|f-g|\ll d$ 即得

$$du+dX\int_{C_X>d} C_X\ll_\sigma v^{6/11}.\tag{14}$$

## 6. 传至 Y，再代入平方根阈值

以下不再反设。记 $\epsilon=v^{6/11}$。由 (14) 高部 $\int_{A_+}(f^2-g^2)\le O(d)\int_{A_+}f\ll\epsilon$，低部至多 v，故 $N_X\ge P_X-O(\epsilon)$。在 $T=\lfloor X/2\rfloor$ 处 $N_T\le P_T+2d_Tu$，所以 $N_T-N_X\ll\epsilon$，用到 $Q/n+1/Q\ll v$。对同一 $\nu\otimes\nu$ 积分 D (5) 得 $N_X-N_Y\ll(Y/X)^2\epsilon$。再用 $P_Y-P_X\ll1/Q+(Y/X)Q/n$，对全部整数 $Y\ge X$ 一致有

$$Y\int|C_Y-G_Y|^2\le P_Y-N_Y+2d_Yu\ll_\sigma(Y/X)^2v^{6/11}.\tag{15}$$

取固定小 $\eta>0$，$Y=\lfloor\eta Xv^{-3/11}\rfloor$。$Y\ge X$ 最终成立，$Y/n^2\ll_\sigma Q^{1+3/11}/n=o(1)$，由 D §3 的任意整数中间尺度结论，$V_Y(\sqrt{n/Y})\gg_\sigma1$。由非负 $G_Y$ 与 $Y\int G_Y=u$，

$$0<c_\sigma\le V_Y(\sqrt{n/Y})\ll_\sigma \eta^2+u\sqrt{n/Y}.$$

先固定足够小 $\eta=\eta(\sigma)$，得 $u^2\gg_\sigma Qv^{-3/11}$。又 (14) 给 $u^2\ll_\sigma Q^2 v^{12/11}$，合并即

$$\boxed{V_X(d)=v\gg_\sigma Q^{-11/15}.}$$

**审查重点与首缺。** 建议非作者先核 (10) 到 (12) 的反向配对系数、整数平移的近零贡献及 (13) 的局部斜率，再核 (2)(6) 排除小格的幂次。该稿仅为独推，未对照其他本批材料、未形式化或构建。若通过，所得仍是趋零下界；尚无从这一质量推出实际等和窗的论证。
