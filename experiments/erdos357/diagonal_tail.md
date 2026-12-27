# 对角阈值与增长数量的频率峰

## 1. [已有严格数学证明] 频率区间并集上的一致质量界

沿用 [混合矩](mixed_spectrum.md) 的实际频率记号。令 $M=m+1$，$d=M/X$，$C=C_X$，$E=C+d\ge0$，X 为整数。正差唯一性给出对非零整数 h，$0\le\widehat E(h)=(1-|h|/X)_+I(h)/X\le 1/X$，$\widehat E(0)=d$。以下圆周测度归一化。

任取 J 个中心 $\theta_j$，无分离要求。令 U 为每个中心半径 $1/(32X)$ 的区间之并。则
$$X\int_U E\le 4(1+2^J d).\tag{1}$$
证明：令 $B(t)=|X^{-1}\sum_{k=0}^{X-1}e(kt)|^2$。以 $L_\theta f(t)=(2f(t)+f(t+\theta)+f(t-\theta))/4$ 定义 $P=L_{\theta_1}\cdots L_{\theta_J}B$。它非负，傅里叶系数也非负（乘子为 $\cos^2(\pi h\theta)$），次数小于 X，$\int P=1/X$，$P(0)\ge2^{-J}$。对每个 j，去掉该因子后记剩余函数为 Q，则 $4P(\theta_j)=2Q(\theta_j)+Q(0)+Q(2\theta_j)\ge2P(0)$，因为 Q 偶且非负。$K=P/P(0)$ 的傅里叶系数非负、和为 1，故 Lipschitz 常数至多 $2\pi X$，从而 $K\ge1/4$ 于 U。由正交性
$$X\int EK\le 1+M\int K\le1+2^Jd.$$
得到 (1)。若用半径 $A/X$，平移各中心同一偏移分批覆盖，每批仍有 J 个中心，右侧只乘 $O(1+A)$。

## 2. [已有严格数学证明] 对数阈值

设 $d\to0$，$J=\lfloor\log_2(1/d)\rfloor$。任意 J 个间距至少 $1/X$ 的中心均有
$$\sum_j E(\theta_j)\le C_0$$
其中 $C_0$ 绝对。事实上，取标准 Fejér 核 $F_N=N^{-1}|\sum_{k=0}^{N-1}e(kt)|^2$，用 $V=2F_{2X}-F_X$ 再生 E（$|h|<X$ 时乘子为 1）。$|V(t)|\ll X/(1+X^2\|t\|^2)$。将圆周按 $t\in[l/X,(l+1)/X)$ 划分，l 取以零为中心的 X 个连续整数。各 j 对应平移区间内部不交，且由 (1) 对同一偏移的 J 个中心分批应用，$X\sum_j\int_{l/X}^{(l+1)/X} E(\theta_j-t)dt\ll1$。乘 $O((1+l^2)^{-1})$ 并求和即得。

可取 $C_0=4096$：每个长 $1/X$ 的区间分 16 批，故每个 l 的缩放积分至多 128。对 $|l|\le1$ 用 $|V|\le5X$，其余用 $F_N(t)\le1/(4N\|t\|^2)$ 和 $X\|t\|\ge |l|-1$（取 $-\lfloor X/2\rfloor\le l<\lceil X/2\rceil$），给 $|V|\le X/(2(|l|-1)^2)$。求和至多 $128(15+2)<4096$。

因此 $\{E>2C_0/J\}$ 中至多能选 $J-1$ 个彼此间距至少 $1/X$ 的点。取极大分离组，其半径 $1/X$ 邻域覆盖该集合；再用 (1)，得 $X\int_{E>2C_0/J} E\ll1$。对固定 $\tau>0$，当 n 充分大时 $C\ge-d>-2C_0/J$，故
$$X\int_{2C_0/J\le |C|<\tau} |C|^2\ll\tau.$$
结合 [第 8 节](mixed_spectrum.md) 后半区间假想正密度合法段的好尺度子列结论，先取下极限再令 $\tau\downarrow0$，得到绝对常数 A 使
$$\boxed{\liminf X\int_{|C_X|< A/\log(X/M)} |C_X|^2\ge 2\kappa_p D/3>0.}$$
此处可取 $A=16384$（自然对数），$D$ 是有理频率剩余方差。前两段的有限估计只使用正差唯一性，正下界另用严格递增性与前文好尺度条件。阈值仍比 $M/X$ 大，不能交换为对角尺度。由 $|C|^2\le (A/\log(X/M))|C|$ 还得 $X\int |C|\gg_{p,D}\log(X/M)$，因 $\int C=0$，正负两部各有同阶下界。

## 3. [已发现反例] 对角阈值不能仅由非负性、均值与二阶矩推出

最简单的极端分布：均值 d，给定 $V>0$，取 $a\to0$ 且 $a/d\to\infty$，$b=V/(Xa)$。令 C 以概率 $b/(a+b)$ 取 a，否则取 $-b$。则 $\mathbb E C=0$，$X\mathbb E C^2=V$。在 $M\asymp n, n\ll X=o(n^2)$ 且 $X/n\to\infty$ 时 $b/d=V/(Ma)\to0$，故 $E=C+d\ge0$，对任意固定 $L>0$，$X\mathbb E[C^2 1_{|C|<Ld}]\le Xb^2=Vb/a\to0$。

**加入三角多项式次数、零频主峰及固定阈值小项限制。** 固定 $0<p<1$，令整数 $s\to\infty$，$X=s^8,M=s^6,d=s^{-2},R=s^2,N=X/R=s^6$。写 $B_h(t)=|h^{-1}\sum_{j=0}^{h-1}e(jt)|^2$，$a=\sqrt{p(1-p)}/s$，定义
$$P=p B_X(t),\quad Q=a B_N(Rt-1/2),\quad b=p/X+a/N,\quad C=P+Q-b,\quad E=d+C.$$
它们为偶实三角多项式，次数小于 X。$E\ge d-b>0$（充分大时），$\int E=d$，$E(0)=p+o(1)$；$C(t/X)$ 对每个固定 t 趋于 $p\operatorname{sinc}^2(\pi t)$（此处 $\operatorname{sinc}(x)=\sin x/x$）。由 $\int B_h^2=(2h^2+1)/(3h^3)$，$X\int PQ\le pa$ 及 $Xb^2=o(1)$，
$$X\int C^2\to 2p/3,\qquad X\int Q^2\to 2p(1-p)/3.$$
对任意固定 $\tau>0$，$|C|\ge\tau$ 最终只可能在 $P\ge\tau/2$，该处测度 $O_\tau(1/X)$，其 Q 平方积分乘 X 趋零。故固定阈值以下至少保留 $2p(1-p)/3$ 的缩放平方积分。但对任意固定 L，
$$X\int_{|C|<Ld} C^2\le LdX\int |C|\le2LdXb=O_L(1/s)\to0.$$
这甚至允许 $L=o(s)$。**不满足真实差值约束**：$\widehat C(R)=p(1-R/X)/X-a(1-1/N)/N<0$，而合法差值给非负系数。另有许多不满足零一占用的系数。它只反驳从所列松弛条件推出对角阈值正下界，不能作为原题反例。

**再加入傅里叶系数非负性。** 改用 $Q=a B_N(Rt)$，上面所有积分界和极限不变，且系数全部非负。但 $X\widehat C(R)=p(1-R/X)+aR(1-1/N)\to\infty$，违反 $1/X$ 上限。这个版本也说明只检查系数符号仍不够。它满足第 1 节的并集质量上界（对充分大 s 的所有 J）：长度 $1/(16X)$ 的每个区间中 Q 的缩放积分至多 $a/16$，P 的总缩放积分为 p，故 $X\int_U E\le p+J(a+d)/16$。当 $J\le s$ 时右边小于 4，更大的 J 直接用 $X\int E=M$ 和 $2^Jd\gg M$。因此仅用 (1) 也不足以推出对角结论。
## 4. [已有严格数学证明] 若对角上方承载方差，其频率集必须大幅扩张

取圆周开集 A，$0<|A|$，令 $B=A+A$（模 1），$K=|B|/|A|$，$W=X|A|$，$U=X\int_A E$。则
$$\boxed{U^2\le K(1+dW)(1+dWK).}\tag{2}$$
证明：在圆周上用核 $E(y-x)$ 作双线性型，因各傅里叶系数非负而半正定。对任意集合 F，其指示函数的自配对由 Parseval 和非零系数上限至多 $|F|/X+d|F|^2$。A 与 B 的交叉配对则至少为 $|A|\int_A E$，因为 $x\in A,t\in A$ 时 $x+t\in B$，其余被积函数非负。用 Cauchy 即得 (2)。

若 $A\subset\{C> Ld\}$，$L>0$，则 $dW\le U/L$。因 $K\ge1$，当 $K\le L/2$ 时，展开 (2) 给 $U^2\le K+(K+1)U/2+U^2/4\le K+KU+U^2/4$，故 $U\le 3K$（否则 $K<U/3$ 且 $U>3$，矛盾）。因此若 $A\subset\{Ld<C<t\}$ 且 $X\int_A C^2\ge\eta$，则
$$K\ge\min\{L/2,\eta/(3t)\}.$$
常数可保守放宽。特别地若每个固定 L 的 $|C|<Ld$ 缩放平方积分都沿同一子列趋零，则可对角化取 $L_n\to\infty$ 任意充分慢，令 $t_n=A_0/\log(X/M)$ 为第 2 节阈值，$\{L_nd<C<t_n\}$ 仍承载正常数平方积分（用 $2L_nd$ 处理端点）。它的加倍比必须趋于无穷。故等距网格的等宽邻域或有界加倍比的开集不能单独以这种方式承载余量。该推论要求整个所取 A 内都有幅度下界，不能仅用 A 包含于某个结构集合替代。尚未排除大加倍比情形。

## 5. 复核与限制

[计算实验支持] `python3 -B experiments/erdos357/diagonal_tail_check.py`（NumPy 2.0.2）对 $[1,12]$ 四项合法列、四种 X 和三类中心（含重合、近关系）作 3732 组浮点核检查，另在 $2X$ 点圆周网格上作 3590 组非空集加倍检查。对第 3 节非负系数例，$p=1/2$，用有理数计算 $s=1024$ 时缩放总平方积分约 0.333659，对角以下上界约 0.000978。$s=3,4,5,6$ 用 $8X$ 点采样，阈值以下约 0.035789、0.015099、0.004677、0.004676；带阈值的采样仅为实验。未构造实际正密度合法反例。

[已形式化验证] `lake env lean experiments/erdos357/DiagonalTail.lean`（Lean 4.33.0）验证 `translatedPeak`、`unionBound`（有限加权版）、`twoPoint`、`smallBound`、`doubling` 五条中间引理，公理仅 `propext, Classical.choice, Quot.sound`。傅里叶与渐近结论仍为自然语言证明。复查 [题面](https://www.erdosproblems.com/357)、[Snively 题录](https://aixiv.online/html/2610.02761v3) 与 [外部下界合并记录](https://github.com/1337isnot1337/solved-conjectures/pull/3087)，未依赖这些外部声明。
