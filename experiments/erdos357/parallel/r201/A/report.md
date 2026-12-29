# §201 A｜多簇共享的一次预算与分离中心的尺度下降

**候选自然语言证明。** 问题 M 原量词，以下均不加 (F) 或好尺度。对严格递增整数步在 $[n/2,n]$ 且非空区间和全互异的段，照 §1 记 $E_T=C_T+(m+1)/T$，$d=(m+1)/X\le 2/Q$，$X=nQ$ 二进。取 $u_j$ 如 LONG_RUN_GOAL §3，阈值 $\eta>0$。以下有限估计甚至不要求 $Q\ge n^{\epsilon_0}$ 或 $Q^4=o(n)$。没有证明 M 或原题。

## 1. 同尺度全部簇只付一份非对角预算

任取二进整数 $1\le L\le X$，$Y=X/L$。把 X 格按每 L 个连续格并为一簇，记簇中心 $\beta_b$，也允许全体平移整数格。存在绝对常数 $A$，使

$$\sum_b\left(\sum_{j\in b}\sqrt{u_j}-A Ld\right)_+^2\le A.\tag{A1}$$

**证明。** 令 $W_Y(x)=(1+Y^2\|x\|^2)^{-1}$。由 §83 的再生核 $2F_{2X}-F_X$（$F_s$ 是积分 1 的 Fejér 核），$E_X\ge0$，核绝对值 $\ll XW_X$，有

$$\sum_{j\in b}\sqrt{u_j}\le Ld+\sum_{j\in b}\sup_{I_j} E_X\ll Ld+X(W_Y*E_X)(\beta_b).$$

确实 $\sum_{j\in b}\sup_{x\in I_j}W_X(x-t)\ll W_Y(\beta_b-t)$：距离 $\|t-\beta_b\|\le 1/Y$ 时按全圆格距求和为 $O(1)$；否则每格距离至少中心距的一半，付 $O(L/(X^2\|t-\beta_b\|^2))$。常数项 $Xd\int W_Y\ll Ld$。令 $P=X W_Y*C_X$。差单射给 $|X\widehat C_X(h)|\le1$，故

$$Y\|P\|_2^2+Y^{-1}\|P'\|_2^2\le Y\|W_Y\|_2^2+Y^{-1}\|W_Y'\|_2^2\ll1.$$

导数按分段或弱导数计算，端点连续。各长 $1/Y$ 簇上用 $\sup_b |P|^2\le 2Y\int_b|P|^2+2Y^{-1}\int_b|P'|^2$ 后求和即得 (A1)。卷积乘子上界给全体中心的平方预算，未乘增长的簇数。

## 2. 降序尾和及 M 的等价缩减

令 $S$ 为任意 k 格（可事后取降序前 k 格），占 r 簇；每簇把选中 $u_j$ 降序写成 $v_{bi}$，不足补零。由 (A1) 及 $\sqrt{u_j}\le\eta$，对整数 $h\ge1$ 有

$$\begin{aligned}
\sum_{j\in S}u_j&\ll\min\{1,k\eta^2,\eta(\sqrt r+rL/Q)\},\\
\sum_b\sum_{i>h} v_{bi}&\ll (1+rL^2/Q^2)/h.\tag{A2}
\end{aligned}$$

第一式的 1 用 Parseval。第二式用 $\sqrt{v_{b,h+1}}\le(\sum_i\sqrt{v_{bi}})/(h+1)$。例如 $r\to\infty$ 而 $rL^2\le Q^2$ 时，$\eta\sqrt r=o(1)$ 已足够；$k\eta^2$ 可很大。每簇各取 $h_b\ge1$，总尾界为 $O(1/\min h_b+(L/Q)^2\sum_b1/h_b)$。

**等价缩减。** 设 $1\le k=o(Q^2)$，取最大二进 $L\le Q/\sqrt k$，则 $L\to\infty$。记 $D(k,L)$ 为至多 k 格、格号模 X 的两两循环距离至少 L 时的最大 $u_j$ 总和。对降序前 k 项有

$$\sum_{i\le k}u_{(i)}\le 2h D(k,L)+O(1/h).\tag{A3}$$

按簇序号奇偶及簇内名次 $i\le h$ 着色即可；$Y$ 最终是偶数。故 M 等价于只证 $D(k,L)=o(1)$（先固定 h 再放大）。若有固定正量，则在此间距下仍能抽出固定正量。§200 审计第 8 项的**条件性应用**：若 (F) 和该处好尺度给 $k\ll Q^2/L_n^2$ 且有正量，则抽得的子集间距至少 $\gg L_n/X$，仍在原选格内。不假设阈值层内各格等高。

## 3. 极分散时共用的半窗下降

沿 M 失败子列，在 (A3) 抽得的固定正量分离格中各取 $\alpha_j\in I_j$ 使 $|C_X(\alpha_j)|\le\eta$ 且 $|C_X(\alpha_j)|^2\ge u_j/2$（零项略）。因 $kd^2=o(1)$，可删负值，所得 $\sum_j E_X(\alpha_j)^2\gg1$，$\max_j E_X(\alpha_j)\le\eta+d$。实际间距至少 $(L-1)/X\ge1/(2Y)$。对 $T=X/2^a,\ 0\le a\le B=\log_2 L$ 有

$$\sum_j E_T(\alpha_j)^2\ll 1+k(Ld)^2\ll1.\tag{A4}$$

按中心取长 $1/(2T)$ 的不交弧，用同一采样估计及 $\|C_T'\|_2\le 2\pi T\|C_T\|_2,\ T\|C_T\|_2^2\le1$。写 $U_z(T,\alpha)=\sum_{S_i\in[z,z+T)}e(\alpha S_i)$，则

$$E_T-E_{2T}=(4T^2)^{-1}\sum_z|U_z(T,\alpha)-U_{z+T}(T,\alpha)|^2\ge0.$$

因此对整数 $1\le b\le B/4$，在 $B/4\le a\le3B/4$ 内存在**同一个**整数 a（B 充分大）使 $T=X/2^a$ 满足

$$\sum_j E_X(\alpha_j)\,[E_{T/2^b}(\alpha_j)-E_T(\alpha_j)]\ll b/B.\tag{A5}$$

按 a 求和，每级非负增量至多重复 b 次，再对 $\sum_j E_X E_Y$ 用 (A4) 和 Cauchy。于是可取 $b=\lfloor\sqrt B\rfloor$，删去 $E_X^2$ 权 $O((b/B)^{1/2})$ 后，其余各中心在这 b 级内的总增量至多 $(b/B)^{1/2}E_X$。这是相对下降量共享，不要求中心是预先固定的有理频率。可下降的层数只保证到 $B\asymp\log(Q/\sqrt k)$；继续下降时 (A4) 的对角项 $k(2^a d)^2$ 可能无界，且分离度不足。

## 4. 与 (278)、(128) 的区别和首缺

§83 (128) 借 (F) 的 $u_a$ 处理半径至少 $1/n$ 的弧；(A1)–(A3) 无需 (F)，在细于 $1/n$ 的簇上消掉同簇的长尾。(278) 对任意单个宽弧更强，但不能按 r 次累加。对其移端步骤还可把全部选格的小峰函数 $D=C_X1_{\cup_{j\in S} I_j,\ |C_X|\le\eta}$ 一起用：$g(h)=X\int D(\theta)e(h\theta)d\theta$ 满足 $\sum_{h\in\mathbb Z}|g(h)|^2\le X$。故 §200 的三角权在全平面换元 $0\le t\le Q$ 后，权差归一化代价 $O(\sqrt{t/Q})$，由 $\sum|W_{i+t,j}-W_{ij}|^2\ll tn$ 和移后有效正差单射得到（无效处置零）。这一部分可共享。

**首缺。** 极分散 $r\asymp k$ 时 (A2) 只给 $O(\eta\sqrt k)$，在 $\eta\asymp k^{-1/2}$ 可为常数。把 g 按格中心调制分解，每格包络模至多 $\sqrt{u_j}$，对 $y=h/n$ 的导数至多 $2\pi\sqrt{u_j}/Q$，所以按 §200 线性化总误差 $O(\sqrt k\,Q/n)$ 也可吸收。但移端平均之后，逐中心取模再找共同命中会付 $\sum_j\sqrt{u_j}\le\sqrt k$；归一化每格包络后只保证某个相关量 $\gg k^{-1/2}$，达不到 (275)–(277) 的固定正阈值。数值预算 $u_j\asymp1/k$、各中心 $E_T\asymp k^{-1/2}$ 且各层相等即与 (A1)–(A5) 的量级兼容（仅标量对照，非真实列）。下一步应在 (A5) 的共同尺度对不同中心的前缀窗交叉项作平方平均，检验能否得到与 $E_X^2$ 相对的统一节省。

复核方式：以上逐式纸笔推导，核对 §1 的滑窗恒等式、§83 的再生核、§200 的移端；无计算或 Lean 结论，未运行构建。
