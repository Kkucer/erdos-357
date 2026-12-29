# §209 E｜两段互斥对有限峰截取的反检

据 [local.md §§4–7](../local.md) 和 [r201 对角稿](../../r201/diagonal.md) 独立核对。**结论：只有单表的有限正峰截取和余项 Fourier 上确界小，不能相乘后保留正主项。** 对真实不交段，小余项乘积在零频必须有固定负量。若加一侧的均方逼近且总峰质量为 $o(Q)$，可由另一侧真测度直接排除；这恢复有外段的已知障碍。以下不依赖 P208e 的正确性，也不否定 P208f 的双因子均方替代。

## 1. 真实双段给出的等式

取同一合法上半段内两个**秩区间互不交**的连续步段 A、B，允许两者在前缀表示中共用一个切点。各有 $m_i\ge\sigma n$ 步，$i=A,B$。定义 $I_i$ 为该段非零有符号内部差指示，$I_i(0)=0$。全窗单射给每个整数 h 都有 $I_A(h)I_B(h)=0$，因为两非空窗在原列中必不同。令 $X=nQ$ 为整数，$Q\to\infty,Q/n\to0$，$N=4X+1$，在 $\mathbb Z/N$ 上用居中代表取

$$F_i(h)=w_X(h)I_i(h),\quad \widehat F_i(j)=\mathbb E_h F_i(h)e(-hj/N),\quad w_X(h)=(1-|h|/X)_+.$$

$F_i$ 实偶、有界且乘积恒零。记 $C_i=C_{i,X}$，$d_i=(m_i+1)/X$，$p_i=\sum_{a\in i}1/a$。滑窗平方 $C_i\ge-d_i$ 给

$$\widehat F_i(j)=\frac XN C_i(-j/N)\ge-\frac XN d_i,\qquad \widehat F_i(0)=\frac XN(p_i+O(1/Q+Q/n))\gg_\sigma1.$$

因此正是 `local.md` §4 的适用对象。取同一个足够慢降的 $\tau$，$\max_i d_i\,2^{\tau^{-2}}=o(1)$，写 $F_i=P_i+R_i$，其中 $\widehat P_i=\widehat F_i1_{\widehat F_i>\tau}$。则 $\widehat P_i\ge0$，$\|\widehat P_i\|_{\ell^1}\le3$，$\|\widehat R_i\|_\infty=o(1)$，$|R_i|\le4$。阈值趋零，故两个均值最终都保留。按频率计数测度求卷积，

$$0=\widehat{F_AF_B}=\widehat P_A*\widehat P_B+\widehat R_A*\widehat R_B+o_{\ell^\infty}(1),\tag{O1}$$

因为两个混合项的上确界分别最多 $3\|\widehat R_i\|_\infty$。特别

$$\mathbb E_h R_A(h)R_B(h)=-\sum_j\widehat P_A(j)\widehat P_B(-j)+o(1)\le-\widehat F_A(0)\widehat F_B(0)+o(1)\le-c_\sigma.\tag{O2}$$

对于假想真实双段，负相关是逐项互斥强迫的结论。小余项乘积的整个 Fourier 变换逼近某个非正函数，不能再作为小 Fourier 误差处理。$\ell^2$–$\ell^2$ 卷积至多给 $O(1)$，无 $o(1)$；$\ell^1$–$\ell^\infty$ 需要至少一个余项的谱一范数预算。由各 $\|R_i\|_2\le\|F_i\|_2\le1$，(O2) 甚至强迫两侧余项二范数都不趋零。原零频贡献按该归一化为 $p_Ap_B/16+o(1)$，不是 $p_Ap_B$。

**抵消所需的频率数。** 记 $r_i(j)=\widehat R_i(j)$。实偶性与 (O2) 给 $\sum_{r_A r_B<0}|r_A r_B|\ge c_\sigma$。负的一方模至多 $C/Q$。若正的一方超过 $K/Q$，该方向的贡献至多 $(C/Q)(Q/K)\sum_j r_i(j)^2\le C/K$，其中 i 指正的一方。固定 $K=K(\sigma)\ge C$ 足够大，两种方向合计仍留下

$$\sum_{\substack{r_A r_B<0\\ \max(|r_A|,|r_B|)\le K/Q}}|r_A r_B|\ge c_\sigma/2.$$

故至少 $\gg_\sigma Q^2$ 个频点在两侧异号且均为 $O_\sigma(1/Q)$，这些点上每侧的谱一范数至少 $\gg_\sigma Q$。没有得到逐点的下界；抵消还可能分散到更多更小的系数。此推论使用原阈值截取保留了负系数下界。

同理若先扣各自的非负系数模型 $M_i$ 再做额外截取，只要合并后的两个正模型有固定均值下界及统一谱一范数，余项 Fourier 一致趋零，(O1)–(O2) 仍成立。若有其他有限个重峰共同出现，只会加大要求抵消的量。由 $F_i$ 的近正定性不能推出在 $o(1)$ 阈值下所有负系数平方和消失。

## 2. 不依赖真实段是否存在的松弛反例

可同时保留两表零一互斥、实偶、短差空缺、三角权、正确量级的均值及 $\widehat F_i\ge-O(1/Q)$。令整数 $Q\to\infty$，$n=Q^5,X=nQ$，同上取 $N=4X+1$。给 $\lceil n/2\rceil\le h<X$ 各选独立等概率符号 $\epsilon_h$，负向偶延拓。两表分别在符号为 $+1,-1$ 的点取 1，其余取 0，得 $I_+,I_-$。置 $F_\pm=w_X I_\pm$，共同正模型 $P=w_X/2$，$R_\pm=F_\pm-P$。$\widehat P\ge0$ 由 Fejér 核，$\|\widehat P\|_1=P(0)=1/2$。若需严格有限截取，可再用 §1 的阈值版本。

对每个固定频率，未归一的随机误差是 $\sum_h\epsilon_h w_X(h)\cos(2\pi hj/N)$（差一个整体符号），各系数模至多 1。由 $\cosh t\le e^{t^2/2}$ 得尾概率 $\le2\exp(-T^2/(2X))$，取 $T=\sqrt{6X\log N}$ 对 N 个频率求并即得某组符号使所有误差同被 T 控制。确定性删短差与零项至多 $O(n)$。因此

$$\|\widehat R_\pm\|_\infty\ll Q^{-1}+\sqrt{\log X/X}=O(Q^{-1}),\quad \widehat F_\pm(0)=X/(2N)+o(1).$$

甚至可先在 $X^3$ 等分网格以 $T=\sqrt{10X\log X}$ 取并，再用归一三角和导数 $O(X)$ 填格，得到同阶连续 Fourier 上确界。两表点乘为零，而 $\mathbb E R_+R_-=-\mathbb E P^2+o(1)=-1/24+o(1)$，由 $\sum_h w_X^2=(2X+X^{-1})/3$。这是存在性证明，不是运行实验。它未给出真实前缀、(F) 或全尺度结构，仅用于否定从单表近正定截取直接推出乘积余项小。

## 3. 哪个更强输入确实足够

### 3.1 一侧均方与受控总质量即可

若在同一 $[-X,X]$ 内有 $S_A(h)=\int e(-h\theta)d\omega_A(\theta)$，$\omega_A\ge0$，$U_A=\omega_A(\mathbb T)=o(Q)$，且

$$\varepsilon_A=X^{-1}\sum_h w_X(h)^2|I_A(h)-S_A(h)|^2=o(1),$$

则 **$I_B$ 不需同样的模型**。令 $H_A=L_X*\omega_A$，真实段 $C_B+d_B\ge0$。Parseval 给 $X\int|C_A-H_A|^2=\varepsilon_A$，而 $X\int C_AC_B=0$。因 $C_i(0)\ge\sigma-o(1)$ 且 $|C'_i|\le2\pi X$，在零点半径 $c_\sigma/X$ 的弧 J 上两者均至少 $\sigma/2$。换 $C_A$ 为 $H_A$ 在全圆及 J 内的配对误差各 $O(\sqrt{\varepsilon_A})$。其余地方 $H_A C_B\ge-d_B H_A$，且 $X\int H_A=U_A$。故

$$0=X\int C_A C_B\ge c'_\sigma-O(\sqrt{\varepsilon_A})-d_B U_A,\tag{O3}$$

矛盾。零点邻域代替了人为要求 $\omega_A$ 在零频恰有原子。若两表都直接具备均方逼近，二因子 Cauchy 也给缩放乘积一次误差 $o(1)$；不需把各模型逐点当有界函数。

### 3.2 直接对角下界（有外段）

甚至不需 (O3) 的额外模型。取 $H_A=C_A1_{C_A>d_A}$，则 $X\int|C_A-H_A|^2=v_A=V_{A,X}(d_A)$，且在 J 上 $H_A=C_A$ 最终成立。以 [r201 对角稿 §2](../../r201/diagonal.md) 的一次估计 $d_A X\int H_A\ll_\sigma\sqrt{v_A}$，再用 $d_B/d_A\ll_\sigma1$、$X\int C_B^2\le1$，得

$$0\ge c'_\sigma-\sqrt{v_A}-d_B X\int H_A\ge c'_\sigma-O_\sigma(\sqrt{v_A}).$$

于是 $V_{A,X}(d_A)\gg_\sigma1$，交换 A、B 亦然。这是有外段情形的直接核对，未主张其新颖性。它不排除整段 (F)：$C_{\rm whole}$ 还含跨切口的差，截断和平方都不随分段相加。两个子段的小 Fourier 余项不能偷换成整段的均方小余项。

## 4. 与 `local.md` 的接口和首缺

* P208e 是单个**全局小 Fourier 表**到块矩形的转移；若直接取 $R_A R_B$，(O2) 已在零频违反前提。两张表分别转移后，同一输入 h 上的两行相同，P208d 的消去分组不适用。局部矩形上同样只有混合项可以用有界谱一范数付费，余项乘积无独立性。
* `local.md` §5 对 $I(bh)I(ch)$ 用的是更强的 **(207.2) 两个因子在同一范围的均方模型**，先乘出正系数项，再对整个有界差表做有限峰截取。把这个次序倒过来，只知每个余项 Fourier 小就无法使用 Cauchy 得小误差。对两个真实外段，(O3) 还说明，只要有一侧具有这样的均方模型及 $U_A=o(Q)$ 就已冲突。
* **精确首缺。** 若想从整段结构排除互斥，需独立推出某个正密度子段的上述逼近（或至少 $\sqrt{\varepsilon_A}+d_BU_A$ 充分小），或直接限制两个余谱相反符号的共同质量，使其小于 (O2) 所需抵消量。一般情形下 $\sum_{\widehat R_A\widehat R_B<0}|\widehat R_A\widehat R_B|$ 可以为常数；若某一方的负谱二范数小，仍需控制另一方负谱与该方正谱的交项。按真实段直接用 (O2) 反过来说明它们必须大，不能将此必要条件当作矛盾。未解决 #357。
