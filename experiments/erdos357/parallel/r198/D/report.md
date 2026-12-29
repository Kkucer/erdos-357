# 第 198 轮 D｜凸 Sidon 前缀的局部余类分布

2026-12-28；独立候选，未交叉复核。只考虑严格递增整数 $1\le a_1<\cdots<a_m\le n$，$S_0=0, S_i=\sum_{j\le i}a_j$。区间与 $S_j-S_i$（$0\le i<j\le m$）一一对应，故合法等价于 $A=\{S_i:0\le i\le m\}$ 非零有向差单射，即 Sidon；严格递增等价于 A 的间距严格递增。读过 §191–197 含审计 39，本路线不使用 (F)、Walsh 或按窗长比较 $D_r$。

## [外部声明、题面复核] 来源与范围

- [题面](https://www.erdosproblems.com/357)及[讨论](https://www.erdosproblems.com/forum/discuss/357)明确包含单项，严格版问 $f(n)=o(n)$。所见 11 条评论最新为 2026-08-31 JPickhardt [#8653](https://www.erdosproblems.com/forum/thread/357#post-8653)，[所链摘要](https://paratelligent.com/research/papers/new-bounds-for-sequences-with-distinct-consecutive-sums-in-erds-1hwQTOM4)报 $(4/\sqrt3-o(1))\sqrt n$ 下界和 $n/2+O(n^{2/3})$ 上界；[proof claims](https://www.erdosproblems.com/forum/thread/357/proof-claims)仅见 Lenthall-Cleary 2026-07-27 的同阶同主项上界声明。题面链接文字仍写 $\sqrt{n\log n}$，但 [Davis 与 Codex 当前 README](https://raw.githubusercontent.com/1337isnot1337/solved-conjectures/main/results/erdos-357-distinct-consecutive-sums/README.md) 已报存在绝对 $c>0$，充分大 n 有 $f(n)\ge c n^{2/3}$，称未形式化该界。
- [Formal Conjectures 原文件](https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/357.lean) 中 `Erdos357.erdos_357.parts.i` 用 `StrictMono` 和 `HasDistinctSums`，`OrdConnected` 也可含空集，空和为零而非空和均正，故不改变这里的定义。
- [aiXiv 汇总](https://aixiv.online/problems/erdos-357)所见最新为 12 月 3 日等差族等受限结果。[Snively v3 摘要](https://aixiv.online/abs/2610.02761)报所有 $n\ge0$ 有 $f(n)\le(44273/90000)n+2\sqrt n+177792$，附 Lean 声明。以上按外部报告记录，未运行外部代码，未据其作证明前提。
- Bloom–Führer–Roche-Newton [arXiv:2509.01568v1](https://arxiv.org/html/2509.01568v1#S1) 的 convex 定义恰为间距严格递增。Thm 4 对每个有限凸实集 B 给最大 Sidon 子集大小 $\gg_\epsilon |B|^{77/150-\epsilon}$（任意 $\epsilon>0$）；Thm 5 是**存在**任意大的凸例子该量 $\ll |B|^{3/4}$。取 $B=A$ 时该量已为 $m+1$，存在量词不能换成任意；子集也未必保留凸性。一般凸差集的基数下界至多验证必要条件，这里 $|A-A|=m(m+1)+1$ 已精确。

## [文献定理代入] 组合大筛

查本地历史 `STATUS.md`、`joint.md`、`product_windows.md` 及历史 Markdown 中“大筛、large sieve、2606.17487、Croot、Shearer”。`joint.md` 研究 $S_i\bmod p$ 能否从 $i\bmod p$ 预测、秩同余而值不同余的冲突。此处研究值轴分区内前缀自身的模分布，不需秩同余或预测表；未见同样的局部平方预算。

Croot–Mao–Pohoata–Sheffer–Yip，[A combinatorial large sieve for Sidon sets, distances, and norm forms，v2](https://arxiv.org/html/2606.17487v2#S1.Thmtheorem1)，Thm 1.1：任意固定 $0<\alpha<1$，Sidon $B\subset[1,N]$ 若对每个素数 p 有 $|B\bmod p|\le\alpha p$，则每个 $0<\eta<1/4$ 有
$$|B|\ll_{\alpha,\eta}\sqrt N\exp\left[-(1/4-\eta)\log(1/\alpha)\log N/\log\log N\right].$$
取 $B=1+A$、$N=1+mn$，$m\ge1$；若上列余类假设成立，平方除 m 得 $m\ll_{\alpha,\eta}n\exp[-(1/2-2\eta)\log(1/\alpha)\log n/\log\log n]$（大 n）。首个问题是小素数也在假设内，甚至 $a_1$ 为奇数就占全模 2。以下沿该文 §2.1 的合数模数法，去掉全局和逐素数硬假设。

## [自然语言证明，待复核] 分段余类偏差的有限不等式

设 $n,m\ge1$ 且序列合法。取任意有限族两两不交的非空前缀下标集 I（可只取部分点），记 $k_I=|I|, w_I=\max_{i\in I}S_i-\min_{i\in I}S_i$，令 $P_{I,d}$ 为在 I 均匀取 i 后 $S_i\bmod d$ 的概率分布，$C_I(d)=d\sum_r P_{I,d}(r)^2$。对**同一个**正整数 q，任意正整数 h，均有
$$\boxed{\sum_I\frac{k_I^2 C_I(q)}{w_I+qh}\le1+\frac{m}{h}.}\tag{D1}$$

证明：将每个前缀加上 $0,q,\ldots,(h-1)q$，总重数函数记为 R。计算 $\sum_x R(x)^2$，两平移号相同贡献 $(m+1)h$；每对不同的有序平移号由差单射贡献至多 1，故总和至多 $h^2+mh$。在每个 I 和模 q 的每个余类 r 内，重数和 $h k_I P_{I,q}(r)$，可占的格点数至多 $\lfloor w_I/q\rfloor+h$。分别用 Cauchy；重数非负，忽略组间交项仍是下界，除以 $h^2$ 即得。没有使用删除项后区间是否合法。

设 $\mathcal P$ 为任意有限素数集，$q=\prod_{p\in\mathcal P}p$，空积为 1。每组有两种可替换下界：
$$ C_I(q)\ge 1+\sum_{p\in\mathcal P}(C_I(p)-1),\qquad C_I(q)\ge\exp\left(\sum_{p\in\mathcal P}D_I(p)\right),\quad D_I(p)=\log p-H(P_{I,p}).\tag{D2}$$
这里 $H(P)=-\sum P\log P$ 用自然对数，零项置零。第一式在模 q 的均匀概率空间对 $qP_{I,q}-1$ 作正交投影：各 p 的条件平均 $pP_{I,p}-1$ 由 CRT 两两正交，平方范数分别为 $C_I(p)-1$。第二式用 $H(P)\ge-\log\sum P^2$（Jensen），及 CRT 联合熵至多各边缘熵之和（联合分布相对于边缘乘积分布的相对熵非负）。无需假定观测余类独立。

**明确的 m,n 界。** 将全部 $m+1$ 个下标任意分成连续段，段长 $k_I\ge L\ge q$。令 $\mathbb E_I$ 按 $k_I/(m+1)$ 加权。因 $w_I\le nk_I$，取 $h=n$，以 $m\le n$、(D1)–(D2) 得
$$\boxed{(m+1)\exp\big(\sum_p\mathbb E_I D_I(p)\big)\le (m+1)\mathbb E_I C_I(q)\le 4n.}\tag{D3}$$
同样 $(m+1)(1+\sum_p\mathbb E_I(C_I(p)-1))\le4n$。若 $q=o(L)$，取 $h=\lceil n\sqrt{L/q}\rceil$，则 $4n$ 可换为 $n(1+O(\sqrt{q/L}))$。若对每个 p 在至少 $\rho$ 权重的段上占据至多 $\alpha p$ 个余类（$0<\rho\le1,0<\alpha<1$），则 $D_I(p)\ge\log(1/\alpha)$ 在相应段上成立，故
$$m+1\le4n\alpha^{\rho |\mathcal P|}.$$
不同 p 的坏段可完全不同，各段漏掉的余类也可不同。比如 $L=\lfloor n^{1/2}\rfloor$、前 $t=\lfloor(1/2-\epsilon)\log n/\log\log n\rfloor$ 个素数，固定 $0<\epsilon<1/2$，由素数定理 $\log q\le t\log p_t\le(1/2-\epsilon+o(1))\log n$。若 $m+1\ge L$ 可分成长 $[L,2L)$ 的段；满足上述条件就有 $m\le4n\alpha^{\rho t}=o(n)$，$m+1<L$ 时结论自动成立。特别地，正密度反例中，在任一允许的素数集里，平均熵亏至少固定 $d>0$ 的素数至多 $\log(4/\delta)/d$ 个（$m\ge\delta n$）。这是无 (F) 的必要条件。

## [受限模型，自然语言证明，待复核] 每段各自选二次值集，允许增长的系数与误差字典

固定 $C>0$。对任意 $L\to\infty$，$L\le m+1$，任意将下标分成 $k_I\ge L$ 的连续段。每段各选至多 $K=K(L)\ge1$ 个整数值集
$$\{s\in\mathbb Z:Ds=A_2 x^2+B x+C_0\text{ 对某个 }x\in\mathbb Z\},\qquad 1\le |D A_2|\le L^C,$$
系数均为整数，$B,C_0$ 任意；可随段、随集合、随 n 变化。**不要求 x 为秩，也不要求相邻命中。** 记 $M$ 为落入本段所选并集的前缀总数，$\lambda=\log L/\log\log L$。则一致有
$$\boxed{M^2\le 4n(m+1)K\exp[-(\log2-o_C(1))\lambda].}\tag{D4}$$
故若 $M\ge\rho(m+1)$、$\rho>0$ 固定，$K\le\exp[(\log2-\epsilon)\lambda]$、$\epsilon>0$ 固定，就有 $m+1\le4\rho^{-2}n\exp[-(\epsilon-o_C(1))\lambda]=o(n)$。例如每段一个分母 D 的二次式，允许 $DS_i$ 偏离右端任意 $K$ 种整数偏差，只需改常数项。相较 `product_windows.md` 依赖秩对整除且损失为素数倒数和，这里可用完全不同的自变量、增长的分母与偏差数；`crt_windows.md`、`shift_review.md` 对实系数逼近则另有优势，本式不覆盖一般实系数。

**证明。** 取 $Y=\log L\cdot\log\log L$，从 $[Y,2Y]$ 的素数中均匀不放回选 $t=\lfloor\log L/\log(2Y)\rfloor=(1+o(1))\lambda$ 个，乘积 $q\le L$。由素数定理池大小 $P\sim Y/\log Y\sim\log L$。对任一值集，最多 $b\le C\log L/\log Y$ 个池中素数整除 $D A_2$。其余素数奇且 $D A_2$ 可逆，配方可见像集至多 $(p+1)/2$ 个，模 q 所占比例至多 $2^{-t}(1+1/Y)^t2^Z$，Z 是选中坏素数的个数。逐次抽取时条件坏概率至多 $b/(P-t+1)=o_C(1)$，故 $\mathbb E 2^Z\le(1+b/(P-t+1))^t=\exp(o_C(t))$。令 $u_I(q)$ 为本段所选并集的模 q 占比，则逐集合取期望再求和给 $\mathbb E u_I(q)\le K\exp[-(\log2-o_C(1))\lambda]$。不必存在一个对每段每个系数都互素的 q。

记命中数 $M_I$。Cauchy 给 $M_I/k_I\le\sqrt{u_I(q) C_I(q)}$（只用落入对应余类这一必要条件）。再按 I 用 Cauchy，结合 (D3) 的第二个不等式，得 $M^2\le4n\sum_I k_I u_I(q)$，最后对**全体段公用**的随机 q 平均即得 (D4)。因此凸性本身还未被充分利用；仅用到了步长上界与 $m\le n$。

## [研究路线失败：首缺与松弛反例] 严格凸性和正密度不能迫使边缘熵亏发散

希望仅从严格递增与 $m\ge\delta n$ 导出某个分段、$\prod p\le L$ 时 (D3) 左侧指数趋于无穷。这一步为假。取任意偶数 $m\ge10$、$n=5m$、$j=m/2$，$u_i=\lfloor\sqrt2 i\rfloor$，$b=6j-12+u_{j+3}-u_j$，
$$S_i=bi+i^2+u_i\qquad(0\le i\le m).$$
相邻步 $b+2i-1+u_i-u_{i-1}$ 中末差为 1 或 2，故步严格递增且在 $[1,n]$。它有明确碰撞 $S_4=4b+21=S_{j+3}-S_j$，不构成原题反例。以下对**任意**长 $k\ge L$ 的连续下标段 I，以及任意 $\prod_{p\in\mathcal P}p\le L$，证明
$$\sum_{p\in\mathcal P} D_I(p)\le\sum_{p\in\mathcal P}(C_I(p)-1)=O(1).$$

1. 对任意模数 $d\le L^{2/5}$，固定 $i=r+dt$，二次与整线性部分模 d 恒定，$u_i\bmod d$ 只由 $\{\sqrt2 t+\sqrt2 r/d\}$ 所在的长 $1/d$ 半开格决定。连续 T 个旋转点对任意弧的计数误差 $O(\log(2+T))$，与起点无关。自足证明：令 $P_s+Q_s\sqrt2=(1+\sqrt2)^s$，$s\ge1$，则互素、$|\sqrt2-P_s/Q_s|<1/Q_s^2$，$Q_s=1,2,5,\ldots$ 且后项在前项的 2 到 3 倍间。每段 $Q_s$ 点冻结首点并换有理步后成等距网格，每点移动不到 $1/Q_s$，弧计数只差常数。按最大可用 $Q_s$ 贪心切 T，每尺度至多两段，得所需界。因此每个余类计数 $k/d+O(d\log(2k))$，一致有 $\max_r|dP_{I,d}(r)-1|\ll L^{-1/5}\log(2L)$（大 L）。小素数至多 $\log_2 L$ 个，$C_I(p)-1$ 是相对误差的均方，总和 $o(1)$。
2. 余下至多两个素数。对任意奇素数 $p\le L$，计 I 内前缀同余的有序对。下标差 $0<h<k$ 时 $u_{i+h}-u_i$ 只有两种可能值；若 $p\nmid h$，由 $2hi+h^2+bh+u_{i+h}-u_i\equiv0\pmod p$，起点 i 至多占两个余类，故至多 $2(k/p+1)$ 个。$p\mid h$ 时以 k 为界。加对角和反向至多 $k+4k(k/p+1)+2k^2/p\le11k^2/p$，所以 $C_I(p)\le11$。最后 $D_I(p)\le\log C_I(p)\le C_I(p)-1$。这只核对松弛例的模分布，不依赖有向差单射。

同例还说明小规模二次值集覆盖并非必然：上文第 1 步适用于合数。将 (D4) 证明的 t 换成 $\lfloor(2/5)\log L/\log(2Y)\rfloor$，则 $q\le L^{2/5}$，每段命中比例至多 $(1+o(1))u_I(q)$；对 q 取平均得 $M/(m+1)\le K\exp[-((2/5)\log2-o_C(1))\lambda]$。故即使 K 固定，严格递增且正密度也不能保证正比例命中。

### [自然语言证明，待复核] 补查合数：该障碍覆盖全部 $q\le L$

原先保留的合数多解问题可用互素条件消去。对上述松弛例，任意长 k 的连续段 I，**一致对 $1\le q\le k$**，有 $C_I(q)\le25+o(1)$（$k\to\infty$）。

令 $\theta=\sqrt2$，下标差 $0<h<k$，记 $d=\gcd(h,q)$。有解必有 $d\mid u_{i+h}-u_i$，故 $\|\theta h/d\|\le1/d$；这里双竖线是到整数的距离。将末差固定为两种可能取整值之一后，若线性同余有解，则其解构成模 $q/\gcd(2h,q)$ 的一类；真实起点是其子集。由 $\gcd(2h,q)\le2d$，两种共至多 $2(2dk/q+1)\le6dk/q$ 个起点。所需加权和满足
$$T=\sum_{d\mid q} d\,\#\{1\le t\le k/d:(t,q/d)=1,\ \|\theta t\|\le 1/d\}\le (2+o(1))k.$$

证明 T 界。用初等 $\tau(q)=k^{o(1)}$ 上界（对每个 $\epsilon>0$，充分大素数上 $e+1\le2^e\le p^{\epsilon e}$，其余有限个素数吸收常数）。由平方差分解，$\|\theta t\|\ge1/(4t)$ 对每个正整数 t 成立。故 $d>2\sqrt{k}$ 无贡献，$k^{1/10}<d\le2\sqrt k$ 时，所考察的旋转点间距至少 $d/(4k)$，个数 $O(1+k/d^2)$。乘 d 后对此范围求和是 $o(k)$。

现在 $d\le k^{1/10}$。记 $Q'=q/d$、$\ell_d=\min(1,2/d)$。对互素条件作 Möbius 反演。每个 $e\mid Q'$、$e\le k^{1/3}$ 的倍数子列中，符合弧条件的数量为
$$\ell_d\,k/(de)+O(e\log(2k)).$$
确实，在 $1\le v\le k/(de)$ 上，$\|\theta ev\|\le1/d$ 是基本旋转 $\{\theta v\}$ 落入至多 $e+1$ 段总长 $\ell_d$ 的条件，适用上面的等距网格证明。$e>k^{1/3}$ 时以 $O(k/(de))$ 估实际数与主项之差。乘 d 后总误差 $O(\tau(q)^2(k^{1/10+1/3}\log(2k)+k^{2/3}))=o(k)$。主项至多
$$k\sum_{d\mid q}\frac2d\frac{\varphi(q/d)}{q/d}=2k,$$
由 $\sum_{v\mid q}\varphi(v)=q$。这也解释了忽略 $(t,q/d)=1$ 会多付约数倒数和。加入对角和反向，$C_I(q)\le q/k+12T/k\le25+o(1)$，证毕。

故即使让每段在 $q\le L$ 中单独取最大值，也不能从凸性与正密度推出联合平方偏差无界。若把同例步长上限放宽为 $n=100m$（仍有固定正密度），则在 $L\to\infty$ 时甚至满足 (D3) 右端换为 n 的数值要求。这个例子不声称对任意非连续子集、h 都满足 (D1)。

**首缺与下一步。** (D3) 去掉余类偏差条件只剩线性量级；各段均匀分布时 (D2) 两个下界都等于 1。上述例子否定单靠凸性迫使边缘熵亏或联合平方偏差无界。下一步可保留 (D1) 中的任意非连续子集，检验该松弛例是否也能满足每个 q,h 的分组不等式；先将同余类内点按值排序，检查最优分组可否限制到各余类内的连续段。未得到原题一般次线性上界或正密度合法构造。

## [计算实验支持] 复现

在项目根运行 `python3 -B -W error experiments/erdos357/parallel/r198/D/check.py`，实际输出：

```text
legal, D1/D2 tests: (343, 18864)
quadratic tests: 160
m, b, equal sum: [(10, 22, 109), (100, 292, 1189), (1000, 2992, 11989), (10000, 29992, 119989)]
moduli tested, max C: (676, Fraction(173, 81))
```

仅核对 $n=10$ 全部非空合法列的指定分割与参数下 (D1)、(D2) 的平方形式，有限模二次像上界和不放回抽取的指数矩，松弛例的递增性与碰撞，以及 $b=292$、下标从 7 起、$k=16,60,180,420$ 时全部 $q\le k$ 的 $C_I(q)\le(q+12T)/k$（此估计允许任意整数 b）。不验证熵推导或渐近结论。本轮未做 Lean 形式化。文献可按上述链接与版本直接复查。
