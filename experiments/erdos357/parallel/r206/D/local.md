# §208 D｜一般有界整表的局部双频率平均

独立稿。只用题设与历史 `../../../shift_energy.md` §196–200 的 (275)–(277) 及 §200 的对数平均方法。未读本批新主稿或共享记录，未构建。下列证明的新增步骤是 §3：横向频率有增长多个备选值，先对这些值一起使用对数平均，提取一个在正测度上共用的值。

## 0. 结论

设 $q\to\infty$ 为整数，$q^4=o(n),\ n\le q^A$，$X=nq$，$|f(h)|\le1$，$f$ 支撑在整数 $|h|\le CX$，且

$$\Delta=X^{-1}\sup_{\theta\in\mathbb T}\left|\sum_h f(h)e(h\theta)\right|=o(1),\qquad e(t)=\exp(2\pi it).$$

设 $\mathcal A\subset[n/2,n]\cap\mathbb Z$，$|\mathcal A|\asymp n/q$，不同点间距至少 q。对每个固定 $L>0$ 有

$$\boxed{\mathbb E_{a\in\mathcal A}\ \sup_{\gamma,\theta,J,T}\ q^{-3}\left|\sum_{l\in J,\ t\in T} f(la+t)e(l\gamma+t\theta)\right|=o(1),}$$

其中 J、T 分别为 $[-Lq,Lq]$、$[-Lq^2,Lq^2]$ 内的任意整区间。无需正性、合法性或 (F)。记号中的常数可依赖题设固定参数、基数下界及反设下界。

## 1. 去掉两个区间，扩为正测度，建立横向平方和预算

反设结论失败。由逐项有界，沿子列有 $\gg n/q$ 个 a，各有某组参数使归一化模 $\ge c>0$。固定 $0\le\phi\le1$ 光滑，支撑在 $[-L-1,L+1]$，在 $[-L,L]$ 为 1。对整数 a 在题定范围内，$f(la+t)\phi(t/q^2)$ 仅在 $|t|\le(L+1)q^2, |l|\le Kq$ 非零，其中 K 是充分大的固定整数，例如 $K>4(C+L+2)$。

先在全和中插入 $\phi(t/q^2)$，保留两个区间指示。取周期 $Hq,Hq^2$，H 为大于 $10(K+L+2)$ 的固定整数。分别将区间指示与长 $\lfloor\kappa q\rfloor,\lfloor\kappa q^2\rfloor$ 的均匀短盒在对应循环群上卷积，$0<\kappa<1$ 固定。每个指标的 $\ell^1$ 改动分别为 $O(\kappa q),O(\kappa q^2)$，在有效支撑内无周期副本，双和归一化误差 $O_{K,L}(\kappa)$。选 $\kappa$ 使误差 $<c/4$。各卷积指示的 Fourier 展开系数绝对和 $O_{H,\kappa}(1)$：在周期 N、短盒长 m 上，归一化 Fourier 系数的乘积由 Cauchy 和 Parseval 给上界 $\sqrt{|J_0|/N}\sqrt{N/m}$，$J_0$ 是相应区间。故可逐 a 选一对频移吸收到 $\gamma,\theta$，使

$$q^{-3}\left|\sum_{l,t\in\mathbb Z}f(la+t)\phi(t/q^2)e(l\gamma+t\theta)\right|\ge c_1>0.\tag{1}$$

取 $M=\lceil Dq^2\rceil$，固定 D 足够大，$\theta_j=j/M,\ 0\le j<M$。因 (1) 左侧关于 $\theta$ 的 Lipschitz 常数 $O_{K,L}(q^2)$，可取一个 $\theta_j$ 保留 $c_1/2$。定义

$$F_j(y)=q^{-2}\sum_h f(h)e(h\theta_j)\phi((h-ny)/q^2),\qquad A_j(x,\beta)=q^{-1}\sum_{l\in\mathbb Z}F_j(lx)e(-l\beta).$$

在 $x=a/n$ 取 $\beta=a\theta_j-\gamma$，则 $A_j$ 恰给 (1) 换频后的复和。**先把调制放到 h 中，才扩展 x**；扩展时固定 $\beta$，无需单独估计 $a\theta_j$ 的移动。$F_j$ 支撑 $|y|\le(C+1)q$，且一致有

$$\|F_j\|_\infty\ll1,\quad \|F_j'\|_\infty\ll n/q^2,\quad \sum_{j<M}|F_j(y)|^2\ll1\quad(\text{每个实 }y).\tag{2}$$

最后一式由模 M 正交：有贡献的 h 在长 $2(L+1)q^2<M$ 的同一段内，故和等于 $Mq^{-4}\sum_h|f(h)\phi((h-ny)/q^2)|^2=O(1)$。在 $1/2\le x\le1$，$|\partial_x A_j|\ll n/q$，$|\partial_\beta A_j|\ll q$。

向右扩展每个成功的 $a/n$ 为长 $\kappa_1 q/n$ 的半开格，$\kappa_1>0$ 固定足够小。至多删去一个超过右端的格，其余互不交，标记 $j,\beta$ 格内不变，故得不交可测集 $E_j\subset[1/2,1]$ 和其上的可测标记 $\beta(x)$，满足

$$\sum_j|E_j|\gg1,\qquad |A_j(x,\beta(x))|\ge c_2>0\quad(x\in E_j).\tag{3}$$

## 2. 所用对数平均估计

固定 $0<b<K$，实数 $\omega$ 任意。在实轴上定义

$$\mathcal M_\omega G(s)=q^{-1}\sum_{bq\le l\le Kq}e(-l\omega)G(s+\log(l/q)).$$

取 $\widehat G(\xi)=\int G(s)e^{-i\xi s}ds$，乘子为 $m_\omega(\xi)=q^{-1}\sum_{bq\le l\le Kq}e(-l\omega)(l/q)^{i\xi}$。对任意固定 B，历史 §200 的差分估计给

$$\|m_\omega\|_\infty\ll_K1,\qquad \lim_{H_0\to\infty}\limsup_{q\to\infty}\sup_{\omega,\ H_0\le|\xi|\le q^B}|m_\omega(\xi)|=0.\tag{4}$$

具体地，若 $|\xi|\to\infty$ 且 $|\xi|\le q^B$，取最小 $j\ge0$ 使 $U=|\xi|/q^j\le q^{3/2}$，j 有界，固定子列后 $U\to\infty$。做 j 次任意固定正整数步长差分，二阶导数模由 $\log x$ 的高阶导数同号及迭代积分公式得 $\asymp U/q^2$，线性调制对二阶导数无贡献。二阶导数判别除 q 后为 $O(\sqrt U/q+1/\sqrt U)$，逐次 van der Corput 差分倒推即得。这里及下文 (4) 都只用于固定幂范围。

## 3. 提取共同的横向频率

主张 (3) 迫使 $\max_j |E_j|\gg1$。这一步先忘掉 $\beta$，把强和变成非负平方和。取固定小 $b>0$，删 $|l|<bq$ 只付 $O(b+1/q)<c_2/2$。由 Cauchy，对每个 $x\in E_j$，

$$q^{-1}\sum_{bq\le l\le Kq}\left(|F_j(lx)|^2+|F_j(-lx)|^2\right)\gg1.$$

取非负光滑紧支撑 $\psi(s)$，在 $b/2\le e^s\le K$ 为 1。令 $D_j=\log E_j$，$G_j(s)=\psi(s)(|F_j(qe^s)|^2+|F_j(-qe^s)|^2)$。$D_j$ 互不交，$|D_j|\asymp|E_j|$，由 (2) 有

$$\sum_j\|G_j\|_1+\sum_j\|G_j\|_2^2\ll1,\qquad \sum_j\|G'_j\|_2^2\ll M(1+n/q)^2\ll q^{2A}+q^2.$$

于是

$$1\ll\sum_j\int_{D_j}\mathcal M_0G_j(s)ds.\tag{5}$$

在 $|\xi|\le H_0$，逐 j 反演的上确界至多 $O_K(H_0\|G_j\|_1)$，故 (5) 右侧低频贡献 $\ll H_0\max_j|D_j|$。其余频段用 $\sum_j|D_j|\le\log 2$ 和直和空间 Cauchy、Plancherel，贡献绝对值至多常数倍

$$\left(\sum_j\int_{|\xi|>H_0}|m_0(\xi)\widehat G_j(\xi)|^2d\xi\right)^{1/2}\ll \sup_{H_0<|\xi|\le q^B}|m_0(\xi)|+q^{-B}(q^A+q),$$

其中固定 $B>A+3$。由 (4) 先定足够大的 $H_0$ 再取 q 大，右侧小于 (5) 下界的一半。这就证明主张。**没有将逐个 j 的小量乘以 M**；平方和预算及不交性都在求极限前使用。

选这样的一个 j（可随 q 变化），简记 $F=F_j,\ A_F=A_j,\ E=E_j,\ \theta_*=\theta_j$。以下 $|E|\gg1$ 且同一 F 满足 (3)。

## 4. 纵向频率的同步与 (277)

只需历史 (275) 的单列版本。固定 $x\in E$，对 $p\le\sqrt q$ 的素数有

$$\sum_p\frac{|p A_F(px,p\beta(x))-A_F(x,\beta(x))|^2}{p-1}\ll1.$$

确实，单位根正交给复误差为 $\sum_{r=1}^{p-1} A_F(x,\beta(x)+r/p)$；这些点跨素数 $1/q$ 分离，$\int |A_F|^2\ll1/q$ 与 $\int|\partial_\beta A_F|^2\ll q$ 由 (2) 和紧支撑成立。逐小弧取样再在分母内 Cauchy 即为 (275)。直接在扩展后的 x 上检验，无须从整数 a 转移素数倍子列。失败阈值 $c_2/2$ 的素数倒数和一致有界。

如 §197–198，固定充分小 $\eta>0$，在 $q^\eta\le R\le q^{1/4}/2$ 的完整二进格中取一格，使 $[R,2R)$ 内 N 个素数在 E 上的成功对总测度 $\gg N$。这是因为该范围素数倒数和可由减小 $\eta$ 超过统一坏权的四倍，每格内权可比。固定 $s=px$，成功条件给 $|R A_F(s,p\beta(s/p))|\ge c_2/4$。在 $R/2\le s\le 2R$ 有效 l 个数 $O(q/R)$，故 $R A_F(s,\cdot)$ 的平方积分 $O(R/q)$，导数 $O(q/R)$，所有强值只用 $O(1)$ 条长 $R/q$ 的弧覆盖。按 $ds=p\,dx$，有测度 $\gg R$ 的 s 各至少 $\gg N$ 个成功素数；在同弧配对，扣去对角，再除以 $p\asymp R$，得

$$\sum_{p\ne p'\in[R,2R)\ \mathrm{prime}}|\{x\in E:px/p'\in E,\ \|p\beta(x)-p'\beta(px/p')\|\le C_1 R/q\}|\gg N^2.$$

这正是 (276)。取 $M_0=\lceil n/q\rceil$，则 $q\le M_0\le q^{A+1}$ 最终成立。在倒数坐标 $1/x$ 的任意长 $1/M_0$ 的格上，x 的变幅 $\le1/M_0\le q/n$，故至多遇常数个原扩展格，因为原点间距至少 $q/n$。格内各标记常值，满足 (277) 的容量要求。历史 §199 的刚性引理因此给出正测度下界的子集、$|U|\ll M_0/q\ll n/q^2$、有界分母 r，使 $\beta(x)=Ux+b(x)/r+O(1/q)$ 模 1。固定最满剩余类，将 $O(1/q)$ 误差用间隔 $c_3/q$ 的有限网格分类；由 $|\partial_\beta A_F|\ll q$，取固定小 $c_3$ 后有同一 $\omega$ 满足

$$|A_F(x,Ux+\omega)|\gg1\qquad\text{在测度 }\gg1\text{ 的 }x\in[1/2,1]\text{ 上}.\tag{6}$$

## 5. 整表的全局 Fourier 假设排除直线

再取小的固定 b，删 $|l|<bq$ 后 (6) 仍有固定下界。按 §3 取相应 $\psi$，对 $\epsilon=\pm1$ 令

$$H_\epsilon(s)=\psi(s) F(\epsilon q e^s)e(-U\epsilon q e^s).$$

在 $s=\log x$ 上，截断后的复和等于 $\sum_{\epsilon=\pm1}\mathcal M_{\epsilon\omega}H_\epsilon(s)$。由 (2) 和 U 的界，$\|H_\epsilon\|_2\ll1$，$\|H'_\epsilon\|_2\ll1+n/q$。如 §3，$|\xi|>H_0$ 的输出二范数先 q 后 $H_0$ 趋零。这里只须证明固定 $H_0$ 时 $\sup_{|\xi|\le H_0}|\widehat H_\epsilon(\xi)|=o(1)$，一致于 U 和 $\theta_*$。

换元 $y=\epsilon q e^s$，将 $ds$ 与截断、对数振荡写成 $q^{-1}W_{\epsilon,\xi}(y/q)dy$（负号支路交换积分端点）。其中 $W(t)=\psi(\log|t|)|t|^{-1-i\xi}$ 在指定符号半轴、另侧为零，远离零且一致光滑紧支撑。代入 F，再令 $r=(h-ny)/q^2$，得精确式

$$\widehat H_\epsilon(\xi)=\frac1X\int_{\mathbb R}\phi(r)e(Uq^2r/n)\sum_h f(h)e\big(h(\theta_*-U/n)\big) W_{\epsilon,\xi}\big(h/X-q^2r/X\big)dr.\tag{7}$$

平移不改变 W 的 Fourier 变换一次范数，后者对 $|\xi|\le H_0$ 一致有界（两次分部积分）。Fourier 反演把内和写成全局整表 Fourier 和的加权平均，模至多 $O_{b,K,H_0}(X\Delta)$。故 (7) 一致 $o(1)$；此处没有用离散系数的平滑性，也没有把随 n 变化的调制并入 W 的导数估计。于是两支输出的二范数均趋零，与 (6) 矛盾。

综上所给结论成立。依赖边界：乘法同步的深层输入为历史 (277)，没有引用新稿或 (278) 的合法段结论。本证明没有给出超多项式 n 的延伸，也未将 $o(1)$ 用于无界多个独立目标之和。
