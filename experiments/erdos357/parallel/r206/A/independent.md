# A 独立盲推｜轻峰的块矩、分组权与首点同余

**结论。** 在所给两个黑盒下，第一式成立，单相位还可以乘任意固定非零整数。第二式的谱误差和轻峰部分均消失。重峰给出的自然主项是 $\rho 1_{r\mid k_U+C_* (b_U-P_0)}$，其中 $C_*=\sum_i c_i$，$b_U$ 是块中前缀的众数剩余类模 r。对固定切法，把它换成题给主项的充要条件见 (12)。若可选择切块起始秩，或 $r\mid C_*$，题给两式都成立。对指定从首个前缀开始的切法，一般系数下尚有首点缺口。以下不读本批主稿、他组稿件及共享进度。

## 1. 输入和一次降尺

M 的尺度为二进 $X=nQ$，$Q\ge n^{\epsilon_0}$，$Q^4=o(n)$。前缀含 $S_0=0$，步在 $[n/2,n]$ 内严格递增，$m\ge\sigma n$，非零有符号差每个至多出现一次。$I$ 为其指示，$I(0)=0$，$e(x)=\exp(2\pi i x)$。固定 $\beta>0$，$q=\lfloor\beta Q\rfloor$，按秩切不交 q 点块，块数 $B\asymp n/q$，故 $Bq^2\asymp X$。允许统一平移起始秩 $0\le h_0<q$，头尾不足一块者略；所有下文平均界对该平移一致。块内记 $P_i=S_{h_U+i}$，$0\le i<q$，$a_U=P_1-P_0$。好块指内部步值极差 $\le Dq$，D 固定，未入选计零。$\mathbb E_U$ 始终除以 B。好块上

$$P_i-P_0=i a_U+O_D(q^2),\qquad a_V-a_U\ge q\quad(V\text{ 在 U 之后}).\tag{1}$$

由 (F)、[(285)](../../../shift_energy.md#L3373)、[P203](../../r201/main.md#L105)，取同一模型：总峰数 $o(Q^2)$，非负权平方和 $p+o(1)$，总一次和 $o(Q)$，在某 $T_0=o(X)$ 上 $T_0$ 倍最小间距趋无穷，(285) 在 $[T_0,X]$ 成立。重峰 r 个，权 $p+o(1)$，中心 $j/r+o(1/X)$，$\rho=rp$；轻峰最大权趋零，记 $\lambda=\sum_{\rm light}A_j\delta_{\gamma_j}$，$\widehat\lambda(h)=\int e(-h\theta)d\lambda(\theta)$。由 [P11](../../r201/main.md#L220) 在 H=X 取任意足够大的固定倍数，$\delta=o(1)$ 的各项由上述界保证。剥离重峰时只在固定倍窗用相位误差 $o(1)$，得到对每个固定 M，

$$R(h)=I(h)-\rho1_{r\mid h}-\widehat\lambda(h),\qquad \sum_{|h|\le MX}|R(h)|^2=o_M(X).\tag{2}$$

特别 $\sum_{|h|\le MX}|\widehat\lambda(h)|^2=O_M(X)$，零频也包括。下文不取预先指定的增长倍数。

**临界弧。** 对每个固定 C，

$$\sup_\alpha\sum_{\|\gamma_j-\alpha\|\le C/q^2,\ j\text{ 轻}}A_j^2=o(1).\tag{3}$$

直接在 X 套 [(278)](../../../shift_energy.md#L3292) 会遇到 $JQ^2\asymp n$。改取二进 $Y=X/2^b\ge T_0$，$b\to\infty$ 充分慢使 $Q'=Y/n\ge n^{\epsilon_0/2}$。取 $J=(C+2)n/q^2$，则 $J\ge1$、$J(Q')^2=o(n)$。在 Y 以 $L_Y=Y^{-1}\sum w_Y(h)e(h\cdot)$ 记峰高 1 的核，模型分为重部 H 和轻部 L。$Y\int|C_Y-H-L|^2=o(1)$，由带宽或系数 Cauchy 上确界误差也 $o(1)$。分离和核尾给 $\|L\|_\infty=o(1)$（最近点取最大轻权，其他按离中心顺序求平方倒数和），且 $Y\int H=O(1)$。取 $\eta\to0$ 大于 $2\|C_Y-H\|_\infty$。在 $|C_Y|>\eta$ 有 $H>\eta/2$，可再要求 $\|L\|_\infty\le\eta$，故该处 $Y\int L^2=o(1)$。在 $|C_Y|\le\eta$ 有 $0\le L\le |C_Y|+|C_Y-H-L|$，由 (278) 得任意半径 $(C+2)/q^2$ 弧上 $Y\int L^2=o(1)$。半径 $C/q^2$ 弧内各轻中心的半径 $1/(2Y)$ 小弧互不交且落在放大弧内，$L\ge(4/\pi^2)A_j$，证毕。

## 2. 允许每块另选频弧的投影估计

令 c 为任意固定非零整数，等分圆周成 $q^2$ 个半开弧 J，中心 $\alpha_J$。写 $e_J=\sum_{\gamma_j\in J,\ j\text{ 轻}}A_j^2$，于是 $\sum_J e_J=O(1)$，$\max e_J=o(1)$。把 $\gamma_j-\alpha_J$ 取最短实代表，定义实变量函数

$$R_J(y)=\sum_{\gamma_j\in J,\ j\text{ 轻}} A_j e(-c y(\gamma_j-\alpha_J)).$$

要证

$$\mathbb E_U1_{\rm good}\max_J q^{-2}\sum_{x,y\in U}|R_J(x-y)|=o(1).\tag{4}$$

仅逐弧用 (3) 后才取最大值不够。以下用对数坐标把全部弧的大频率误差按平方加总。

对固定 $M$、$j=0,1,2$ 有

$$\int_{-MX}^{MX}|R_J^{(j)}(y)|^2dy\ll_{M,c} X q^{-4j} e_J,\qquad \sum_{|h|\le MX}|R_J(h)|^2\ll_{M,c}X e_J.\tag{5}$$

第一式用非负光滑大窗覆盖积分区间，再展开，核上界 $C X(1+X|c(\gamma-\gamma')|)^{-2}$ 的行和 $O(X)$，微分系数为 $O_c(q^{-2j})$；第二式在各整数处用不交单位窗 Sobolev 和第一式。对角 $x=y$ 在 (4) 的代价至多 $\lambda(\mathbb T)/q=o(1)$。对 $0<|i-j|<bq$，$0<b<1$ 固定，所有块的有序差互异，项数 $O(bBq^2)$。取最大弧的平方值不超过各弧平方和，由 (5) 及 Cauchy，此段归一贡献 $O(\sqrt b)$。

现取 $bq\le l=|i-j|<q$，因 $|R_J|$ 偶只看正差。置 $L_0=nq\asymp X$。对每块取区间 $I_U=[a_U/n,a_U/n+q/(2n)]$，由 (1) 互不交。对 $u\in I_U$ 的所有点，$P_{i+l}-P_i=L_0 u(l/q)+O_D(q^2)$。定义

$$H_J(t)=\sup_{|v|\le C_D q^2}|R_J(L_0t+v)|.$$

在任何固定有界 t 区间有 $\|H_J\|_2^2\ll e_J$，$\|H'_J\|_2^2\ll (L_0/q^2)^2 e_J$。确实对 $R_J,R'_J$ 分别用长 $\asymp q^2$ 窗的平方上确界估计 $\ll q^{-2}\int |R_J^{(j)}|^2+q^2\int|R_J^{(j+1)}|^2$，再按 t 积分用 (5)；上确界随平移局部 Lipschitz，导数绝对值几乎处处至多 $L_0\sup |R'_J|$。这一步吸收真实步长的二阶偏差，未把 $O_D(q^2)$ 当作相位小量。

取固定光滑紧支 $\psi_b$ 在 $[\log(b/2),\log 2]$ 为 1，$G_J(s)=\psi_b(s)H_J(e^s)$，非负。由 $B|I_U|\asymp1$，$u=e^s$，长秩差部分上界为常数倍

$$\int_{\log(1/2)}^{\log2}\max_J |T G_J(s)|ds,\qquad TG(s)=q^{-1}\sum_{bq\le l<q}G(s+\log(l/q)).$$

这里每个 l 最多有 q 对，且上界对 $I_U$ 全区间成立，故可先平均再允许逐点另选 J。乘子 $m(\xi)=q^{-1}\sum_{bq\le l<q}(l/q)^{i\xi}$ 满足对每个固定 A，

$$\lim_{H\to\infty}\limsup_n\sup_{H\le |\xi|\le q^A}|m(\xi)|=0.$$

这是 [§200 对数平均](../../../shift_energy.md#L3314) 的零附加线性相位情形：沿任意 $|\xi|\to\infty$ 取最小 $j\ge0$ 使 $U=|\xi|/q^j\le q^{3/2}$，则 j 有界、$U\to\infty$；固定 j 次固定正步差分后二阶导数模 $\asymp U/q^2$，二阶导数估计除 q 为 $O(\sqrt U/q+1/\sqrt U)$，有限次 van der Corput 倒推。常数可依赖 b 和固定差分步。

固定 H 的低频部分逐点最大值 $\ll_b\sqrt H\max_J\sqrt{e_J}=o(1)$。其余部分先用 $\max_J |\cdot|^2\le\sum_J |\cdot|^2$，再由 Plancherel 控制：中频代价平方 $\ll_b\sup_{H\le|\xi|\le q^A}|m|^2\sum e_J$，高频代价平方 $\ll_b q^{-2A}(L_0/q^2)^2\sum e_J=o(1)$，A 固定充分大，用到 $Q\ge n^{\epsilon_0}$。依次 n、H、$b\downarrow0$ 得 (4)。

## 3. 单相位矩和任意组内权

记 $S_{U,c,z}(\theta)=q^{-1}\sum_{x\in U}z(x)e(cx\theta)$，$|z|\le1$。由正性、展开和 (2)，

$$\mathbb E_U\sup_z\int|S_{U,c,z}|^2d\lambda\le\lambda(\mathbb T)/q+(Bq^2)^{-1}\sum_{U,x\ne y}|\widehat\lambda(c(x-y))|\ll_c1.\tag{6}$$

因为乘固定非零 c 仍保持有序差互异。由题给第一黑盒，$|S_{U,c,z}|>\tau$ 的集合在好块上至多遇 $O_{\tau,D,c}(1)$ 个 J（对 $\theta\mapsto c\theta$ 取原像）。每个 J 上的二次积分至多 (4) 中的该弧和，因负号及中心调制不影响绝对值。低部用 $\tau^{t-2}$ 乘 (6)。先 n 后 $\tau\downarrow0$，对任意固定 $t>2$ 得

$$\boxed{\mathbb E_U1_{\rm good}\sup_{|z|\le1}\int|S_{U,c,z}|^t d\lambda=o(1).}\tag{7}$$

对非空指标组 L，记 $G_L=\sum_{i\in L}c_i(x_i-P_0)$，$F_L(\theta)=\mathbb E_{x_L}z_L(x_L)e(-\theta G_L)$。取 $M_L=\sup_{|z_L|\le1}\int|F_L|^2d\lambda$。固定其余变量后用 Jensen 和 (6)，$\mathbb E_U M_L=O(1)$。若 $l=|L|\ge3$，考虑从组内概率 $L^2$ 到 $L^2(\lambda)$ 的上述变换。其与伴随的乘积核绝对值为

$$\prod_{i\in L}\left|q^{-1}\sum_{x\in U}e(c_i x(\theta-\phi))\right|.$$

Schur 行和界及 Hölder 给 $M_L\le\prod_{i\in L}(\sup_z\int |S_{U,c_i,z}|^l d\lambda)^{1/l}$，其中固定 $\phi$ 的相位由 z 吸收。再对块用 Hölder 和 (7)，$\mathbb E_U1_{\rm good} M_L=o(1)$。二分至少一侧有三项，故

$$\mathbb E_U1_{\rm good}\sup_{z_P,z_N}\int|F_P F_N|d\lambda=o(1).\tag{8}$$

此式允许两侧任意组内相关权，亦允许再乘任意模 1 的块移位相位。

## 4. 可变秩移位和 (2) 的换入

固定题给系数和 $s\ge8$，每个变量写 $x_i=P_{u_i}$，$\ell=\sum c_i u_i$。$k_U=k+j_Ua_U+t_U$，各大 O 常数固定，$k$ 全局共用。只在本节先限好块。由 (1)，

$$k_U+g=k+(\ell+j_U)a_U+O_{D,c}(q^2),\qquad |k_U+g|\ll X.$$

取 $0<\eta<1$ 固定，光滑 $0\le\chi\le1$，在 $[-1,1]$ 上等于 1，支撑于 $[-2,2]$。先把有界原表达式乘 $W=1-\chi((\ell+j_U)/(\eta q))$，误差 $O_c(\eta+1/q)$，固定其他秩后解一个非零系数即可。不能直接对可能无界的轻峰和作这种删项。令 $m_{U,\ell}(h)$ 计 $k_U+g=h$、秩和为 $\ell$ 的有序元组，$m(h)$ 合计好块上 $|\ell+j_U|\ge\eta q$ 的上述计数。

对给定 h 及 $L=\ell+j_U$，可行 $a_U$ 落在长 $O(q^2/|L|)=O_\eta(q)$ 的区间；由间隔至少 q，只有 $O_\eta(1)$ 块，每块唯一 $\ell$。共有 $O(q)$ 个 L，故对每个 h 的非零重叠数 $O_\eta(q)$。用题给固定秩和黑盒，

$$\sum_h m(h)^2\ll_\eta q\sum_{U,\ell}\sum_h m_{U,\ell}(h)^2\ll_\eta q\cdot Bq\cdot q^{2s-4},\qquad \sum_h\left(\frac{m(h)}{B q^s}\right)^2\ll_\eta X^{-1}.\tag{9}$$

因此由 (2) 及 Cauchy，带 W 时把 $I(k_U+g)$ 换成 $\rho1_{r\mid k_U+g}+\widehat\lambda(k_U+g)$，块平均绝对误差 $o_\eta(1)$，与组权、移位选择无关。用实线 Fourier 反演展开 $\chi$，积分系数总变差 $\|\widehat\chi\|_1$；$\ell$ 的调制因子分别吸收到两组权，$j_U$ 部分仅为块常相位。故 (8) 控制带 W 的轻峰项。撤去重峰项和原式中的 W 后令 $\eta\downarrow0$，得

$$\mathbb E_U1_{\rm good}\sup_{z_P,z_N}\left|\mathbb E_{x_i}(I(k_U+g)-\rho1_{r\mid k_U+g})z_P z_N\right|=o(1).\tag{10}$$

平移一致性是全局选一个 k、逐块选 $j_U,t_U$ 后的统一上界，允许取达到逐块上确界的选择。若第二式平均全部块，由严格递增，各块极差之和至多 n，坏块比例 $O_\sigma(1/D)$；在 (10) 的有界表达式中先固定 D 再令 D 增大即可。这里两项系数绝对值 1 的条件只在调用第二黑盒时保留。

## 5. 首点的精确缺口和可选切法

P203 给 $C_X(0)-C_X(1/r)=o(1)$。在任意固定 $M X$ 范围同样有 $o(X)$ 个非 r 倍数的真实有符号差：可直接对更大固定倍窗应用 P11 后的整模型，用系数 Cauchy 得上确界 $o(1)$ 误差；重峰移位 $o(1/X)$、权趋 p，轻部由分离和最大权趋零得上确界 $o(1)$。故该窗零点和 $1/r$ 的差为 $o(1)$，在内半窗三角权有正下界。$r=1$ 情形平凡。由块间有序差互异，$\mathbb E_U\mathbb P_{x,y\in U}(x\not\equiv y\bmod r)=o(1)$。令 $b_U$ 为块内出现最多的剩余类，$1-\max p_j\le1-\sum p_j^2$ 用于块内各类比例，得到

$$\mathbb E_U\mathbb P_{x\in U}(x\not\equiv b_U\bmod r)=o(1).$$

所以 (10) 的重峰项可换为

$$\boxed{\rho1_{r\mid k_U+C_*(b_U-P_0)},\qquad C_*=\sum_i c_i.}\tag{11}$$

对指定切法，题给第二式一致成立的**充要条件**是

$$\boxed{\mathbb E_U1_{r\nmid C_*(b_U-P_0)}=o(1).}\tag{12}$$

若只算好块，在 (12) 同乘好块指示。充分性由 (11)；必要性取 $k=j_U=t_U=0$ 且两组权恒 1，(11) 与题给主项绝对差的平均恰为 $\rho$ 乘 (12) 左边，$\rho>0$。特别 $r\mid C_*$ 时原命题成立。另一个无条件版本是把基点取为块内任一众数类前缀；若要求首点不变，不能仅说 $t_U$ 可调，因为调整同时改变了 I 的实参。

**若准许选一次起始秩。** 对所有可取 q 点的起点 i，合计从 $S_i$ 出发至后 $q-1$ 点的非 r 倍差，总数 $o(X)=o(nq)$。若首点不在众数类，其块内至少半数点与它异类。因此坏起点只有 $o(n)$ 个。对 $h_0=0,\ldots,q-1$ 平均，坏首点的块比例平均为 $o(1)$，可选一次 $h_0$，甚至除 $o(q)$ 个偏移外均可使该比例趋零。该选择不依赖组权及平移。因此允许略去不足 q 点的头段时，题给式成立。

**指定首点时的反检。** 只在剩余类层面，取 $r=2$，每个 $q$ 的倍数秩为 1 类，其他秩为 0 类，则非整除步仅 $O(n/q)$，秩距 $O(q)$ 内异类对仅 $O(n)$，但从秩 0 起每块首点皆例外，$C_*$ 奇时 (12) 完全失败。该例只反检从稀少坏步或稀少异类对推 (12) 的逻辑，不具备真实合法段和 (F) 的全部输入，不能宣称原命题已反驳。指定从秩 0 开始且只略尾时，首缺是对这一稀疏指定起点列证明 (12)；逐块平均的相位饱和本身未给出所需的额外 q 倍节省。

全程为独立纸笔推导，两项黑盒按题设使用，未运行构建。
