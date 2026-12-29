# §206 起主会话｜整数倍差的命中图

问题：在 (F) 反设下是否对每个稠密前缀子集、每个固定正整数 b，都有正比例的点对差 h 满足 $I(bh)=1$？若可，考察能否强迫同一组秩同时出现多个倍数见证，检查与严格递增、不同窗口和互异的相容性。对照 §19 的不交正交检验、§47–54 的加法平移及 (282)。真窗命中不等于发生碰撞。

## P206 候选：每个稠密子集中同时存在多种倍差图的近常密度子集

假设合法上半段 $m\ge\sigma n$，$X=nQ$ 为整数，$Q\to\infty,Q=o(n)$，$V_X(d)\to0$，$d=(m+1)/X$。固定非空有限正整数集 $\mathcal B$，$B=\max\mathcal B$。取 $0<\beta<1/(4B)$ 固定，$q=\lfloor\beta Q\rfloor$，将 $S_0,\ldots,S_m$ 按秩切成不交 q 点块 U，尾部不足略去。对 $x,y\in U$，考虑真窗指示矩阵
$$A_b(x,y)=I(b(x-y)),\qquad b\in\mathcal B.$$
对任意固定 $\epsilon,\alpha\in(0,1)$，若 $\beta$ 充分小（只依赖 $\mathcal B,\sigma,\epsilon,\alpha$），则除 $o(n/q)$ 个 U 外，对每个 $|W|\ge\alpha q$ 的 $W\subset U$，存在 $Z\subset W,|Z|\ge c q$，使所有 b 同时满足
$$\rho_b=|Z|^{-2}\sum_{Z^2}A_b\ge p_n-\epsilon,\qquad
\max_{R,T\subset Z}\left|\sum_{R\times T}(A_b-\rho_b)\right|\le\epsilon |Z|^2,\qquad p_n=\sum_i 1/a_i.$$
这里 $c>0$ 与 $\beta,n$ 无关；Z、密度可以依赖 U,W。下面证明并给出有界图推论。

### 1. 小算子范数误差以外的正性

由 (282)，$f=C_X1_{C_X>d}$ 有 $u=X\int f=o(Q)$，$X\int|C_X-f|^2=v=o(1)$。令 $H_b=X\int f(\theta)v_b(\theta)v_b(\theta)^*d\theta$，$v_b=(e(bx\theta))_{x\in U}$。替 f 为 C 后得 $w_X(b(x-y)) A_b$。对固定 b，所有块的非对角 $b(x-y)$ 互异；Parseval 给非对角误差总平方至多 $Xv$。块数乘 $q^2\gg_\sigma\beta X$，Markov 及有限并给在除 $o(n/q)$ 个块以外，所有 b 的非对角误差算子范数 $o_\beta(q)$（可取控制量 $(v/\beta)^{1/4}q$）。对角误差另付 $u=o_\beta(q)$。三角权逐项去掉的误差至多 $B\beta$，算子范数至多 $B\beta q$。

取固定 $R>1$，积分中只留 $\|\theta\|\le R/X$，它是半正定下界。由短差分布，对 $|t|\le R$，$C_X(t/X)=p_n(\sin(\pi t)/(\pi t))^2+o_R(1)$ 一致，且 $|C_X-f|\le d$。去掉各块首点的相位后，每个坐标与 1 相差至多 $2\pi B\beta R$。因此在所有保留块上，实对称矩阵满足
$$q^{-1}\big(A_b-p_n J\big)\succeq-\left(O(1/R+B\beta R)+o_{\beta,R}(1)\right)\operatorname{Id}.\tag{206.1}$$
J 是全一矩阵。先令 R 充分大，再取小 $\beta$，最终右端误差可小于任给固定 $\delta>0$。同一组好块对每个稠密子集同时有效。严格地说，误差未随固定 $\beta$ 消失；这里只让坏块比例消失。

### 2. 同时细分，避免不同 b 的误差抵消

在 U 内一块 $S$ 上用均匀概率，写 $D_b(S)=\mathbb E_{x,y\in S} A_b(x,y)$。若 $s=|S|/q$，则 (206.1) 给 $D_b(S)\ge p_n-\delta/s$；以概率二范数表示，核 $K_b=A_b+(\delta q)\operatorname{Id}$ 在 S 上半正定，算子范数至多 $1+\delta/s$。此处核矩阵的作用是除以 $|S|$ 后乘向量。

若某 b 有 R,T 使切矩形误差超过 $\epsilon |S|^2$，令 $g_R=1_R-|R|/|S|$、$g_T$ 类似。把误差写成 $\langle g_R,A_b 1_T\rangle+(|R|/|S|)\langle1,A_b g_T\rangle$（均用概率）。至少一项绝对值 $>\epsilon/2$。相应 $g=g_R$ 或 $g_T$，若 $\delta/s\le\epsilon/4$，则对某指示 h 有 $|\langle g,K_b h\rangle|>\epsilon/4$。半正定 Cauchy 给 $\langle g,K_b g\rangle\ge\epsilon^2/32$。在 $\delta/s\le\epsilon^2/64$ 时，$\langle g,A_b g\rangle\ge\epsilon^2/64$。写 $g=1_P-\lambda,\lambda=|P|/|S|$，由算子范数界 $\|A_b\|\le1$，得 $\lambda(1-\lambda)\ge\epsilon^2/64$。

把 S 拆成 P 与其相对补集 N，精确有
$$\lambda D_j(P)+(1-\lambda)D_j(N)-D_j(S)=\langle g,A_j g\rangle/[\lambda(1-\lambda)]\qquad(j\in\mathcal B).\tag{206.2}$$
见证色的增益至少 $\epsilon^2/16$，每个其他色至多损失 $\delta/s$。故 $\delta/s\le\epsilon^2/(64|\mathcal B|)$ 时，总密度在至少一侧增加 $\epsilon^2/32$，该侧大小至少 $\epsilon^2|S|/64$。从 W 出发取该侧，总密度至多 $|\mathcal B|$，至多 $L=\lceil32|\mathcal B|/\epsilon^2\rceil$ 次细分后停止。先定 $c=\alpha(\epsilon^2/64)^L$，再定 $\delta=c\epsilon^2/(64|\mathcal B|)$，步骤 1 可满足。停时 $Z=S$ 即得所述结论。与 §48 区别：不依赖 $A_b$ 本身接近全一，不要求缩放的频率权可写成共同的调制因子，允许用较小的正比例子集。

### 3. 先固定简单图规模，再选精度和块比例，可给边分别指定倍数

给有限简单图 H 的每条边 e 指定一个 $b_e\in\mathcal B$，固定 $h=|V(H)|\ge2$、$l=|E(H)|\ge1$。在 Z 上把各边依次替为 $\rho_{b_e}$，固定其余顶点后，剩余因子可分成被替边两端各一个 $[0,1]$ 权与一个常数；分层积分给每次误差至多 $\epsilon$。故所有顶点独立均匀落于 Z 的真命中概率至少 $(\sigma-\epsilon)^l-l\epsilon$。固定充分小的 $\epsilon$ 后，重合顶点至多损失 $\binom h2/|Z|$，得 $\gg q^h$ 个单射实现。还可将顶点限制在 Z 的 h 个按秩递增等分子集，各边替换总误差仍至多 $l\epsilon$（按整个 Z 归一），主项至少 $(2h)^{-h}(\sigma-\epsilon)^l$，按此先选 $\epsilon$ 即可。

**首缺。** 简单图没有同一对顶点的两种指定倍数。虽然每个命中都给唯一的真实窗口，它们没有被强迫共端点；不同输入差乘不同整数也未被强迫相等。若两个目标数相等，合法性只迫使对应窗口是同一个。此处没有推出 (F) 矛盾。下一步按真实前缀的固定移位图给边额外施加条件，尝试使稀少的同端点事件变为必选事件。

## P206a 候选：短块凸前缀的高阶能量无小幂损失

为考察在同一块中同时使用多个平移，需消除 [§25](../../shift_energy.md#L380) 三阶能量的 $q^\epsilon$ 损失。此处只要求**较高阶**，并要求步值极差 $O(q)$、整数、严格递增。独立推导如下，不引用 [Cushman–Demeter–Wu](https://arxiv.org/abs/2608.12316) 的三阶界。该论文给任意严格凸图像的 $q^{3+\epsilon}$ 三阶能量；本文目标量词不同。

设 $P_0,\dots,P_{q-1}$ 是整数，增量 $a_i=P_i-P_{i-1}$ 严格递增、$a_{q-1}-a_1\le Dq$，$D\ge1$。令
$$F(\theta,\gamma)=q^{-1}\sum_{i<q}e(\theta P_i+\gamma i),\qquad M(\theta)=\sup_\gamma|F(\theta,\gamma)|.$$
拟证 $|\{M>\tau\}|\ll_D q^{-2}\tau^{-C}$，某个绝对 C。直观上，一个短差定位到 $1/q$ 格，两个同格大相位用严格凸性迫使在 $1/q^2$ 分辨率分离。若成立，积分并用 $\int |F(\theta,\gamma)|^2d\gamma=1/q$ 得充分高次 $s$ 的 $\iint|F|^s\ll_{s,D}q^{-3}$。下一步核对短差大筛、相位排斥和实际差分布的拼接。

### 证明：可取 C=10

令 $0<\tau\le1$。若 $q\le10/\tau^2$，结论平凡。否则取 $H=\lceil4/\tau^2\rceil\le q$，$D_h(\theta)=q^{-1}\sum_{0\le i<q-h}e(\theta(P_{i+h}-P_i))$。将和零延拓，用长 H 盒卷积后对至多 $q+H-1$ 项作 Cauchy，展开得
$$M(\theta)^2\le 2/H+(4/H)\sum_{1\le h<H}|D_h(\theta)|.$$
故 $M>\tau$ 时 $H^{-1}\sum_{h<H,h>0}|D_h|^2\ge\tau^4/64$。固定 h 时所有 $P_{i+h}-P_i$ 是互异整数，极差至多 $Dqh$。任取 $1/q$ 分离点集 $\Lambda$，
$$\sum_{\theta\in\Lambda}|D_h(\theta)|^2\ll 1+Dh.$$
确实先调制去掉最小频率，长 $L=(q+\lceil Dqh\rceil)^{-1}$ 的不交弧上的点值平方和由 $2L^{-1}\|D_h\|_2^2+2L\|(D_h\text{ 调制后})'\|_2^2$ 控制，Parseval 即得。故过阈集至多有 $O_D(\tau^{-6})$ 个 $1/q$ 分离点，取极大集，以半径 $1/q$ 的弧覆盖。

在任一这样的粗弧内，取 $q^{-2}$ 分离的过阈点 $\theta_j$，共 N 个，各选见证 $\gamma_j$。令 $z_j=q^{-1/2}(e(\theta_jP_i+\gamma_j i))_{i<q}$。两点差的绝对值 $0<\Delta\le2/q$（取实提升）时，
$$|\langle z_j,z_k\rangle|\ll_D 1/(q\sqrt\Delta).\tag{206.3}$$
证明：必要时取共轭，相邻相位差 $\Delta a_i+\gamma$ 单调，跳幅至少 $\Delta$，全长至多 $2D$。删去距整数小于 $\sqrt\Delta$ 的差，总数 $O_D(1+\Delta^{-1/2})$。其余分成 $O_D(1)$ 个连续指标区间，每段差在同一 $[r+\sqrt\Delta,r+1-\sqrt\Delta]$ 内。对 $w_i=e(\Delta P_i+\gamma i)$ 用 $w_i=(w_i-w_{i-1})/(1-e(-\Delta a_i-\gamma))$ 分部求和，倒数为常实部加单调虚部，总变差及端值为 $O(\Delta^{-1/2})$；另付首项。得 (206.3)。

Gram 矩阵行绝对和至多 $1+C_D\sum_{j\le N}j^{-1/2}\ll_D\sqrt N$。以归一化常向量测试，$N\tau^2\le\sum_j|F(\theta_j,\gamma_j)|^2\ll_D\sqrt N$，故 $N\ll_D\tau^{-4}$。每粗弧取细极大集覆盖即证
$$|\{M>\tau\}|\ll_D q^{-2}\tau^{-10},\qquad \int M^s\ll_{s,D}q^{-2}\quad(s>10),\quad \iint |F|^t\ll_{t,D}q^{-3}\quad(t>12).\tag{206.4}$$
后两式由分层积分及 $\int|F|^2d\gamma=1/q$ 得。首个可取的偶数 t 为 14。这里要求步增量为互异整数且极差 $O(q)$；没有得到任意严格凸图像的临界三阶无损界。

## P206b 候选：同一块多端点的总重数，允许任意权

沿 P206 的真实 q 点块 U；暂不用 F 或正差唯一，只要求上半段严格递增、$q\le n$。取 $D\ge1$，只计步极差 $\le Dq$ 的块，丢掉的至多 $n/(Dq)$ 块。固定 $s\ge8$ 及非零整数 $c_1,\ldots,c_s$，$\sum c_j=0$。对同一块内的有序 s 元组（允许重复），置
$$g=\sum c_j P_{i_j},\qquad l=\sum c_j i_j,$$
$P_i$ 为该块第 i 个真实前缀，i 从 0 起，$l$ 是有符号秩和。记 $R_l(g)$ 为所有保留块合计的记录数。则
$$\left\|\sum_{l\ne0}R_l\right\|_{\ell^2(\mathbb Z)}\ll_{D,c}\sqrt{n q^{2s-3}},\qquad \sum_g R_0(g)\ll_c n q^{s-2}.\tag{206.5}$$

证明：固定块 U、固定 l。按 $\gamma$ 取 l 系数，所得 g 的生成多项式除以 $q^s$ 为
$$\int e(-l\gamma)\prod_{j=1}^s F(c_j\theta,c_j\gamma)d\gamma.$$
前两因子 Cauchy 后付 $1/q$，其余取 $M(c_j\theta)$。平方积分用 Hölder、乘非零整数保 Haar 测度及 $2(s-2)>10$，由 (206.4) 得 $\sum_g R_{U,l}(g)^2\ll q^{2s-4}$。对 $l\ne0$ 固定 $g,l$，由 $P_i=P_0+i a_1+O(Dq^2)$ 得 $|g-la_1|\ll_c Dq^2$。各块首步值至少相隔 q，故可能的块数 $O_{D,c}(1+q/|l|)$。总块数至多 $O(n/q)$，由逐 g 的 Cauchy，
$$\|R_l\|_2\ll_{D,c}(1+q/|l|)^{1/2}\sqrt{n q^{2s-5}}.$$
对 $0<|l|\le q\sum|c_j|$ 用三角不等式，根号因子之和 $O_c(q)$。$l=0$ 固定前 $s-1$ 项即决定最后一项，单独计数。此步避免对 $q/|l|$ 作调和求和。

**实际应用。** 在 P206 反设下，$Z(g)=X\int f(\theta)e(g\theta)d\theta$，$e_g=Z(g)-w_X(g)I(g)$ 满足 $\sum|e_g|^2=Xv$ 且 $|e_g|\le u+1=o_\beta(q)$。由 (206.5)，
$$\frac1{nq^{s-1}}\sum_{U,i_1,\ldots,i_s}|e_g|\ll_{D,c}\sqrt{Xv/(nq)}+(u+1)/q=o_{\beta,D,c}(1).\tag{206.6}$$
因此在所有端点的同一联合平均上，允许事后任选模至多 1 的复权，无需加入长移位集合。这一步尚未断言 $Z(g)$ 本身等于某常数，且不能直接对小于八个端点的指定关系套用。下一步以 $c=(1,-1,\ldots,1,-1)$ 检查块相位高次矩是否能决定 $I(g)$ 的密度。

## §207 P207 候选：同块多端点真窗的常密度与乘积测试

沿问题 M 的二进 X，$Q\ge n^{\epsilon_0},Q^4=o(n)$，正密度合法上半段，并假设 (F)。按 [P203](../r201/main.md#L105) 抽子列使 $p_n\to p$，重峰来自阶 r 的子群，$\rho=rp\le\log2$。取任意固定 $\beta>0$，$q=\lfloor\beta Q\rfloor$，把前缀按秩切为不交 q 点块 U，余端略去，$B\asymp_\sigma n/q$ 是块数。固定 $s\ge8$，非零整数 $c_1,\ldots,c_s$ 满足 $\sum c_j=0$ 且至少一个 $|c_j|=1$。$g=\sum c_j x_j$，$x_j\in U$。则任意固定 $L>0$，有
$$\boxed{\sup_{|k|\le LX}\frac1B\sum_U\ \sup_{|z_j|\le1}\left|\mathbb E_{x_1,\dots,x_s\in U}\big(I(k+g)-\rho 1_{r\mid k}\big)\prod_{j=1}^s z_j(x_j)\right|=o(1).}\tag{207.1}$$
每个 $z_j:U\to\mathbb C$ 可由该块、k 和真实占用表事后自选；k 是全部块共用的整数。特别 $k=0$ 无需对移位平均。下一步讨论同一组端点上的两次测试。

### 1. 无三角权的正测度模型与单弧

由 (285) 及其证明，取共同中心 $\gamma_j$ 和非负权 $A_j$，$X\min_{j\ne l}\|\gamma_j-\gamma_l\|\to\infty$，$\sum A_j^2=O(1)$，总权 $o(Q)$。重峰位置可移至 $G=\{j/r:0\le j<r\}$，权可改为 p（P203，中心偏移 $o(1/X)$，有限个），其余轻峰最大权 $o(1)$。令 $\lambda$ 为仅含轻峰的离散正测度，$u=\lambda(\mathbb T)=o(Q)$，$Z(h)=\int e(h\theta)d\lambda$。用 [P11](../r201/main.md#L220) 取固定大倍数，翻转频率符号可用 I 的偶性。对每个固定 $C>0$，
$$\sum_{|h|\le CX}|I(h)-\rho 1_{r\mid h}-Z(h)|^2=o_C(X).\tag{207.2}$$
故在 $|h|\le CX$ 内 $r\nmid h$ 的真差有 $o_C(X)$ 个：在 (P11) 的较大整数尺度 H 上用 (207.2) 及 Fejér 采样得 $C_H(1/r),C_H(0)\to p$（轻峰核和由间隔及最大权消失），相减即可。也可直接用 P203 及 §184 的子窗方法。

对任一半径 $o(q^{-2})$ 的弧 J，
$$\sum_{\gamma_j\in J,\ j\text{ 轻}} A_j^2=o(1).\tag{207.3}$$
确实把弧扩大 $1/X$ 后仍满足 (278) 的半径条件（取 $J_{278}=\max(1,n\cdot\text{扩大后半径})$）。轻峰模型 $T=\sum_{j\text{ 轻}} A_j L_X(\theta-\gamma_j)$ 有 $\|T\|_\infty=o(1)$，且与 $C_X-\sum_{G}p L_X(\theta-\alpha)$ 的 X 倍平方误差为 $o(1)$。在 G 的固定 $R/X$ 邻域内，T 的 X 倍平方质量为 $o_R(1)$；外部重峰尾平方质量 $O_r(R^{-3})$。用 P203 选择慢增 $R_n$ 使内部仍可略且外部 $|C_X|=o(1)$，故由 (278) ，扩大弧内 T 的 X 倍平方质量消失。每个被计中心周围 $1/(4X)$ 内有 $T\gg A_j$，这些弧不交，得证。

### 2. 各块上的秩一逼近

置 $v_U(\theta)=q^{-1/2}(e(x\theta))_{x\in U}$，$a_U=q^{-1/2}\mathbf1$，$m_U=\langle v_U,a_U\rangle$，$H_{U,b}=\int v_U(b\theta)v_U(b\theta)^*d\lambda$。对每个固定非零整数 b，式 (207.2) 及 $b(x-y)$ 的非对角全局单射给
$$\mathbb E_U\big\|H_{U,b}-q^{-1}(I(b(x-y))-\rho1_{r\mid b(x-y)})_{x,y\in U}\big\|_{\rm op}^2=o(1).$$
对角另付 $(u+1)/q$，算子范数不付 $u/\sqrt q$。特别
$$\mathbb E_U\|H_{U,1}-(1-\rho)a_Ua_U^*\|_{\rm op}^2=o(1),\qquad \mathbb E_U\|H_{U,b}\|_{\rm op}^2=O_b(1).\tag{207.4}$$
第一式用所有非对角真差均命中且非 r 倍数真差总共 $o(X)$。以下每次只需固定有限多个 b，可弃 $o(B)$ 个块使 (207.4) 的第一误差一致趋零、其余算子范数一致有界。另去掉步值极差大于 $Dq$ 的块，比例 $O_\sigma(1/D)$，D 先固定最后趋于无穷。下称其余为好块。

### 3. 任何加权大值对应的单位向量可由有界多个小球覆盖

对任意 $|z(x)|\le1$ 写 $m_{U,z}(\theta)=q^{-1}\sum_{x\in U} z(x)e(x\theta)$。给定 $\tau,\eta>0$，在好块上 $|m_{U,z}|\ge\tau$ 的所有 $v_U(\theta)$，忽略共同相位后有至多 $C(D,\tau,\eta)$ 个半径 $\eta$ 的球覆盖，中心可取自该集，常数不依赖 z、q、U。

确实 (206.4) 前的两次分离计数对加权情形照用：短差系数乘 $z_{i+h}\overline z_i$ 后平方和仍 $\le1/q$，细分离中的 Gram 矩阵仍用**无权**向量，只把测试常向量改为 $q^{-1/2}(\overline z_i)$。因此所涉 $\theta$ 可用 $O_{D,\tau}(1)$ 条长 $2/q^2$ 的弧覆盖。每弧再切至长 $c\min(\eta,\tau)/(Dq^2)$，c 为小绝对常数。以子弧左端 $\theta_0$ 冻结 $R_i=P_i-P_0-i a_1$ 上的相位，$0\le R_i\le Dq^2$。此时去共同相位后向量与 $q^{-1/2}(e(\theta_0R_i+\gamma i))$ 相差二范数至多 $\min(\eta,\tau)/8$，$\gamma=a_1\theta\bmod1$。冻结后 z 加权平均模至少 $\tau/2$；该平均关于 $\gamma$ 的导数 $O(q)$、平方积分至多 $1/q$，故过阈集被 $O_{\tau,\eta}(1)$ 个长 $c\min(\tau,\eta)/q$ 的区间覆盖（极大分离集及每点两侧积分）。同一区间内向量距离至多 $\eta$，得所述覆盖。不能只由 $\theta$ 的细分离得到向量覆盖，$a_1$ 可远大于 q。

### 4. 近饱和频率的定位

固定 D，在任一好块上，若 $|m_U(\theta)|\to1$ 则 $\theta$ 距某个分母 $\le 4D+4$ 的有理点为 $o(q^{-2})$。证明写成任意序列的形式，故对所有好块及趋零亏量一致。先由相邻相位相除得 $\|a_i\theta\|=o(1)$ 除了 $o(q)$ 个 i。由 $a_i$ 所在区间长 $Dq$，有两个好 i 的步值之差 $1\le r'\le4D+4$，故 $\theta=a/r'+t$，$t=o(1)$。取含正比例好步的单一余类，若 $q|t|\not\to0$，在这些步的全长区间上，距指定相位小于 $\xi=o(1)$ 的整数乘 t 最多 $O((1+q|t|)(1+\xi/|t|))=o(q)$（取 $q|t|$ 下界为正的子列），矛盾。

于是 $q|t|\to0$。由 $|m_U|\to1$，$e(r't(P_i-P_0))$ 的平均模趋 1。若 $q^2|t|\to\infty$ 则 (206.3) 给趋零，矛盾。剩下取子列 $q^2 t\to c$ 有界。上述平均模趋 1 又迫使 $q\|r'ta_1\|=O(1)$：抽掉线性相位后的权 $e(r'tR_i)$ 总变差 $O_D(1)$，可分部求和。取 $q(r'ta_1\bmod1)\to b$（取带符号最近代表），$R_i/q^2$ 按 $i/q$ 线性插值，末小段常值延拓，沿子列一致趋于 Lipschitz 函数 R。因相邻增量至少增加 1，$R(x)-x^2/2$ 凸（在格点上离散凸，插值后取极限）。故 $|\int_0^1 e(bx+r'c R(x))dx|=1$ 迫使相位实函数恒定，只能 $c=0$。证毕。

### 5. 轻峰上的高于二次的块矩消失

对任意固定 $t>2$，有
$$\mathbb E_U 1_{U\text{ 好}}\sup_{|z|\le1}\int |m_{U,z}(\theta)|^t d\lambda=o_D(1).\tag{207.5}$$
先去掉 $|m_{U,z}|<\tau$，代价 $O(\tau^{t-2})$ 由 (207.4)。其余用 §3 的小球覆盖。若 $1-|m_U|^2\ge\delta>0$，该点去均值后向量长至少 $\sqrt\delta$；每个球取这样的一个点作中心，半径至多变为 $2\eta$，取 $2\eta<\sqrt\delta/2$。沿中心去均值单位方向测试 (207.4)，得此球的 $\lambda$ 质量为 $o_{D,\tau,\delta}(1)$，对 z 一致。对固定 $\tau$ 慢降 $\delta$，其余频率由 §4 全落入有界多个共同的 $o(q^{-2})$ 弧并 J。用 $|m_U|^2\ge1/2$，有
$$\mathbb E_U\int_J |m_U|^2d\lambda\le u/q+O_{\sigma,\beta}\left(\left(\sum_{\gamma_j\in J,\ j\text{ 轻}} A_j^2\right)^{1/2}\right)=o(1).$$
非对角项由不交块差唯一和 Cauchy：$\sum_{|h|\le nq}|\widehat{\lambda|_J}(h)|^2\ll_\beta X\sum_{J}A_j^2$，将 (206.4) 的区间采样证明用于任意带宽 $\lceil nq\rceil$ 多项式，再取对偶即可。隐常数也依赖 $\beta$。用 (207.3) 后让 $\tau\downarrow0$。此处结论不能延至二次，因 $z=1$ 时由 (207.4) 积分趋于 $1-\rho>0$（在每个好块）。

### 6. 回到真占用

对 $k+g$ 用 (207.2)，误差在好块的全端点平均为 $o(1)$，由 (206.5)–(206.6) 平移误差数组，零秩和的损失仍 $O((u+1)/q)$。除 $o(Bq^2)$ 个有序同块对外均为 r 倍数差。由 $\sum c_j=0$，将各端点减去 $x_1$ 后，$1_{r\mid k+g}=1_{r\mid k}$ 在全部元组中仅有 $o(1)$ 比例例外。轻峰项的模至多
$$\int\prod_j |m_{U,z_j}(c_j\theta)|d\lambda.$$
用 s 因子 Hölder，每个 s 次矩由 (207.4)、模至多 1 给一致常数；$|c_j|=1$ 的一个因子在块平均下由 (207.5) 消失（负号可共轭权）。坏块直接对真占用付 $O_\sigma(1/D)+o(1)$，最后令 D 增长。这证明 (207.1)。

**边界。** 同一条边仅为两端点时 (207.1) 无效，例如 $k=0,c=(1,-1)$。正比例多端点组合确实有窗口表示，但输出窗口未被限制到与输入共端点；现有证明允许随机式常密度，这与 (F) 并无直接冲突。下一步缩小端点数，或改用可将不同项重叠到同一输入的测试。

## P207a 候选：任意二分组的联合权和逐块变动的平移

沿 P207。允许每块自选
$$k_U=k+j_U a_{U,1}+t_U,\quad |k|\le LX,\quad |j_U|\le Lq,\quad |t_U|\le Lq^2,$$
各参数为整数，$a_{U,1}$ 为本块首步。另给任意非空二分组 $[s]=P\sqcup N$，各组权可为组内所有端点的任意模至多 1 的函数 $z_P,z_N$。若某一组含一项 $|c_i|=1$ 且该组有至少两项，则 (207.1) 成立，改用 $k_U,\rho1_{r\mid k_U},z_Pz_N$。若有两项模 1 则每种非空二分都适用（$s\ge8$）。上确界对所有允许的逐块选择同时成立。若起始系数的和不为零，可在 g 中逐项用 $x_i-P_0$，$P_0$ 为块首前缀，此时必须按下面更正主项。

**§208 首点更正，适用于本段及后续 P208 全文。** [A 独立推导 §5](A/independent.md#L97) 指出按固定秩切块时，块首点不一定在众数类内。撤下任意系数和直接用 $\rho1_{r\mid k_U}$ 的主张。令 $b_U$ 为任一出现次数最多的前缀剩余类模 r，$C_*=\sum c_i$，在减去首点时主项统一写作
$$\rho 1_{r\mid k_U+C_*(b_U-P_0)}.\tag{207.7}$$
证明：若各类比例为 $p_j$，则 $1-\max p_j\le1-\sum p_j^2$，后者按块平均为 $o(1)$，因为对应的非倍数差总数为 $o(X)$。故在除 $o(1)$ 比例外的全部元组中每个 $x_i$ 同余于 $b_U$，给出 (207.7)。当 $r\mid C_*$，特别 $C_*=0$ 时仍是原主项。允许每块使用众数类内任一点作基点也可用原主项（基点与首点之差恰为允许的块平移类型）。任意系数与固定切法直接用旧主项等价于 $r\nmid C_*(b_U-P_0)$ 的块比例趋零，必要性取所有权恒 1、平移全零即可。仅按剩余类可让每块首点单独例外；未证明完整假设下有这种反例。

**平移后的重数。** 每块按 $l'=l+j_U$ 计，固定 $l'$ 即固定本块内 l。证明 (206.5) 时 $g+k_U$ 在 $k+l'a_{U,1}$ 的 $O_{D,c,L}(q^2)$ 内，各块首步相隔至少 q。仍有 $O_{D,c,L}(1+q/|l'|)$ 个可能块，零层按每块至多 $q^{s-1}$ 另付。其余证明不变。总位移 $O_{L,c,\beta}(X)$，(207.2) 可用。整除的例外见 (207.7)。

**二分组。** 对任一非空子集 P，令 $v_P(\theta)=\bigotimes_{j\in P}v_U(c_j\theta)$，$T_P=\int v_P v_P^*d\lambda$。每个因子向量长 1，故有半正定序
$$0\preceq T_P\preceq H_{U,c_i}\otimes\operatorname{Id}_{P\setminus\{i\}}\qquad(i\in P),$$
此处按需置换坐标。特别在好块上 $\|T_P\|\ll1$。若 $|c_i|=1$ 且 $j\in P$ 不同于 i，则实际有
$$\mathbb E_U1_{U\text{ 好}}\|T_P\|=o_D(1).\tag{207.6}$$
只需保留 i,j 两因子。i 坐标压缩至 $a_U^\perp$ 后范数由 (207.4) 为 $o(1)$。压缩至 $a_U$ 后，对 j 坐标的任意单位向量 b 测试，给
$$\int |m_U(\theta)|^2|\langle v_U(c_j\theta),b\rangle|^2d\lambda\le\left(\int|m_U|^4 d\lambda\right)^{1/2}\|H_{U,c_j}\|^{1/2},$$
这里用内积模至多 1。由 (207.5) 消失；两次压缩的范数之和控制全算子范数（半正定 Cauchy）。于是每块轻峰项 $\int e(k_U\theta)\langle v_P,b_P\rangle\langle v_N,b_N\rangle d\lambda$ 模至多 $\|T_P\|^{1/2}\|T_N\|^{1/2}$，两权向量由取共轭除以相应 $q^{|P|/2},q^{|N|/2}$ 得到，范数至多 1。减首点只变共同相位。证明完毕。实际上这里只用 (207.5) 的 $z=1,t=4$，无需一般加权覆盖。

**可重叠的多次真实命中。** 给有限多个独立均匀选自同一 U 的变量，固定有限张表，每表用至少八个不同变量、非零固定整系数、至少两项模为 1，减首点并允许上述逐块平移。若表可以排序，使每张表有一个变量不再出现在其后的表内，则联合命中率在 U 上的平均绝对误差为 $o(1)$，主项是各表 (207.7) 的乘积。逐表代换时固定所有表外变量，剩余因子全在该表去掉私有变量的一侧，故二分组适用。例：任意多张表可共用同七个端点，只需各另有一个私有端点。允许整批根变量再附加任意有界权，只要私有变量不在该附加权内。若各表完全共用同一组变量，条件不再满足。各项主值与实际命中均不超过 1，此处的误差为绝对误差。

## §208 P208 候选：去掉单位系数条件，并接入 D 的四端点界

沿 P207a，**所有固定非零整数系数**、任意非空二分皆可。初等的 P206b 版本仍取 $s\ge8$。若采用 [D207 §6](D/proof.md#L116) 的初等加强可取 $s\ge6$，采用含外部定理的版本可取 $s\ge4$。两条降阶都待独立复核；下述第一、二步独立于降阶。

### 一、倍频的高阶矩

对固定非零整数 b，(207.5) 可将被积项改为 $|m_{U,z}(b\theta)|^t$。关键是过阈点上**原始** $v_U(\theta)$ 仍有有限小球覆盖，故仍可用 (207.4) 的 $b=1$ 秩一压缩。的确，先将 §3 的 $O_{D,\tau}(1)$ 条细弧按 $\theta\mapsto b\theta$ 取原像。每条原像弧长 $2/(|b|q^2)$，切到 $c\min(\eta,\tau)/(|b|Dq^2)$ 后冻结 $R_i$。此时大值判据是
$$\left|q^{-1}\sum_i z_i e(b\theta_0R_i+b\gamma i)\right|\ge\tau/2,\qquad \gamma=a_1\theta\bmod1.$$
对 $\gamma$ 的平方积分仍为 $1/q$ **以下**，导数上界 $2\pi|b|q$。分离计数后用长 $c\min(\eta,\tau)/(|b|q)$ 的 $O_{b,\eta,\tau}(1)$ 个区间覆盖。原向量用的是 $\theta R_i+\gamma i$，故去共同相位后的直径仍 $\le\eta$。逐字用 §5，饱和判据仍为 $|m_U(\theta)|\to1$，没有把 (207.4) 对 b 的有界性当作秩一逼近。

### 二、对任意系数压缩第一坐标

给定 $b,c\ne0$，欲证 $\mathbb E_U1_{U\text{ 好}}\|T_{\{b,c\}}\|=o_D(1)$（下标按两个槽标记，允许 $b=c$）。据 (207.4) 在好块有 $H_{U,b}=J_b+o_{op}(1)$，$J_b$ 是该式中右边的归一有界项矩阵，实对称、逐项模 $\le1/q$、HS 范数 $\le1$。固定 $0<\delta<1$。保留 $J_b$ 的绝对特征值 $\ge\delta$ 的特征向量空间 V，维数 $\le\delta^{-2}$。每个保留的单位特征向量 e 有 $\|e\|_\infty\le1/(\delta\sqrt q)$，由特征方程逐行 Cauchy。故
$$\mathbb E_U1_{U\text{ 好}}\int |\langle v_U(b\theta),e\rangle|^4d\lambda=o_{D,\delta}(1),$$
任取逐块自选的保留基向量（没有时以零代），由第一步的权取 $\delta\sqrt q\overline e$ 即得。按 (207.6) 证明，用四次矩压缩每个 $e\otimes\mathbb C^q$，其算子范数在平均下趋零。$V^\perp\otimes\mathbb C^q$ 上的压缩由 $H_{U,b}\otimes\operatorname{Id}$ 控制为 $\le\delta+o(1)$。半正定形式在正交分解的全范数至多各压缩范数之和：若分量为 $x_j$，压缩范数为 $R_j$，则形式值至多 $(\sum\sqrt{R_j}\|x_j\|)^2\le\sum R_j\sum\|x_j\|^2$。先 n 后 $\delta\downarrow0$ 即得所需。二分中总有一组至少两项，忽略额外张量因子即可。此证明不要求 b 倍差本身在 U 内接近常密度。

### 三、平移后用 D207 的二进计数

对一个块，令 $l'=l+j_U$。固定 $l'$ 后，输出重数的值轴作整平移；沿用 D 的 (11)，只须把 $L\le |l|<2L$ 换为 $L\le|l+j_U|<2L$。沿 $\gamma$ 的 Hausdorff–Young 加 Cauchy 只计频率个数 $O(L)$，故结论不变，$c_i$ 不必和零（各项先减 $P_0$）。对固定 $g'=k_U+g,l'$，满足 $|g'-k-l'a_{U,1}|\ll_{D,c,L_0} q^2$ 的块至多 $O(q/L)$ 个，$L_0$ 指 P207a 中平移上界常数。带内 Cauchy 及二进求和同 D；$l'=0$ 按 P207a 单算。故 (207.2) 的实际替换仍然有效，给上述降阶。这里需要 D 的**任意平移频带版**，未从无平移总重数结论直接代入。

### 四、后果与缺口

特别四端点版本若成立，可在同一块选择任意有界个首选点作为平移的一部分：每个 $x-P_0=i a_{U,1}+O_D(q^2)$。对固定 $b,c\ne0$、任意允许的 $k_U$，得到
$$\mathbb E_U\mathbb E_{x,y\in U}\left|\mathbb E_{z,w\in U} I(k_U+b(x-y)+c(z-w))-\rho 1_{r\mid k_U}\right|=o(1).\tag{208.1}$$
取二分为两对，第一对的权为内层误差的符号即可。这不确定单个 $I(b(x-y))$ 的分布；给额外一对取 $z=w$ 的条件概率仅 $1/q$。特别在 $b=c=1,k_U=0$ 下，这些对角上的真占用实际趋于 1，与主项相差固定量。把此类例外硬指定为平均行为会得出错误矛盾。

## §208 P208b：秩与余项矩形上的一致 Fourier 界（候选）

沿 P207 的假设和子列，固定 $D,L\ge1$，$a_U$ 在本节仅记首步。置 $B(h)=I(h)-\rho 1_{r\mid h}$。对每个共同整数 $|k|\le LX$，每个块可自选两相位 $\gamma,\theta$ 和两个整区间 $J\subset[-Lq,Lq],T\subset[-Lq^2,Lq^2]$。则
$$\sup_k\mathbb E_U1_{U\text{ 好}}\sup_{J,T,\gamma,\theta}\frac1{q^3}\left|\sum_{l\in J,t\in T}B(k+la_U+t)e(l\gamma+t\theta)\right|=o_{D,L}(1).\tag{208.2}$$
这里好块可仅要求增量极差 $\le Dq$；(207.5) 中另去的 $o(B_{\rm blocks})$ 块可对 B 的原式直接平凡估计。无需 D207。该结论保留每个块整张占用表，尤其包含 $l=0$，但不按单行归一。

**一、可在整矩形使用轻峰模型。** 写误差 $e_h=B(h)-Z(h)$。对 $1\le H\ll_L q$ 二进带 $H\le |l|<2H$，在全部块计三元组 $(U,l,t)$，总数 $O_L((n/q)Hq^2)$。给定 h 和 l，因首步相隔至少 q，至多 $O_L(1+q/H)$ 个块，t 随之确定。因此给定 h 总重数 $O_L(q)$。由 (207.2)、Cauchy，除以块数乘 $q^3$ 后误差绝对平均 $o_L(1)\sqrt{H/q}$，这里小量由共同的 $X^{-1}\sum_{|h|\le C_L X}|e_h|^2$ 控制，可对所有带求和。$l=0$ 支付 $O_L((1+u)/q)=o(1)$。这是一次误差转移，不蕴含零层的二次误差趋零。

**二、局部两频率分离。** 对任意圆上中心对 $(\theta_0,\gamma_0)$ 设
$$J_U^*=\{\alpha:\|\alpha-\theta_0\|\le c_D/q^2,\ \|a_U\alpha-\gamma_0\|\le c_D/q\}.$$
记 $R_i=P_i-P_0-i a_U$，则 $0\le R_i\le Dq^2$。取 $z_i=e(-\theta_0 R_i-\gamma_0 i)$。在 $J_U^*$ 上有 $|m_{U,z}(\alpha)|\ge1/2$，只需 $2\pi c_D(D+1)<1/2$。由 (207.5) 的四次情形，$\mathbb E_U1_{U\text{ 好}}\sup_{\theta_0,\gamma_0}\lambda(J_U^*)=o_D(1)$。两个中心无需来自同一个真实频率。

**三、光滑及硬边界。** 先用固定紧支光滑 $w(l/q)v(t/q^2)$ 代替矩形，再按第一步换入 Z。交换求和积分，分部求和两次或 Poisson 公式给归一核模至多
$$C_{w,v}(1+q\|a_U\alpha+\gamma\|)^{-2}(1+q^2\|\alpha+\theta\|)^{-2}.$$
按第二步的双坐标格分割，核的格上确界之和 $O_{w,v,D}(1)$，故块平均为 $o(1)$。因 $|B|\le1$，回到原式后先取固定网格逼近两对区间端点，再以有限组光滑函数逼近，归一误差 $O_L(\epsilon+1/q)$；最后让网距和边界厚度 $\epsilon$ 趋零。不能对未截的 Z 直接按边界长度付费。

## §208 P208c：同一批变量、无私有端点的多表测试（候选）

固定 $m_0\times s$ 整矩阵 C，其列中有 K 组互不相交的 $\mathbb Q^{m_0}$ 基。沿 P207，任选同一 U 中 s 个独立均匀下标 $x_i$，对各行 j 置
$$h_j=k_{j,U}+\sum_i C_{ji}(P_{x_i}-P_0),\quad d_{j,U}=\rho1_{r\mid k_{j,U}+(\sum_i C_{ji})(b_U-P_0)}.$$
每行的 $k_{j,U}$ 均可独立按 P207a 选择，$b_U$ 为 (207.7) 的众数类。则
$$\mathbb E_U\sup_{|z_i|\le1}\left|\mathbb E_x\left(\prod_j I(h_j)-\prod_j d_{j,U}\right)\prod_i z_i(x_i)\right|=o(1).\tag{208.3}$$
上式对允许平移一致。仅用加权 P206a 可取 $K=7$；采用加权 D207 时初等版 $K=6$，含外部六阶输入版 $K=4$。后两界分别需 $t>10,t>6$，尚待独立复核。例：取四项之和 A 及另四项之和 B（每组两正两负），同时测 $I(A+B),I(A-B)$，四组基取自 A、B 各一列，八个端点完全共用。主项 $\rho^2$，可逐行用 $1-I$ 改测未命中。以前逐表剥离法不覆盖此例。

**加权输入。** 在任一好块，记 $F_i(\theta,\gamma)=q^{-1}\sum_{x<q}z_i(x)e(\theta R_x+\gamma x)$。P206a 加权版见 §207 第三步与 [D 对照](D/review.md)，给 $\iint |F_i|^t\ll_{D,t}q^{-3}$ 对 $t>12$。对 [D207](D/proof.md) 的加权扩展需说明：短差乘 $z_{x+h}\overline z_x$，(3) 用系数模界，对角 $1/q$ 改为 $\sum|z_x|^2/q^2\le1/q$，其余大值和导数界不变。§6 初等删短差同样适用。§3 (7) 已允许块内权，§4 分层仅用 (5) 和几何；§5 插入均值时只在原指标 i 上带入 $z_i$（此处按 D 原稿的局部下标），泰勒项的 $b_i=z_i x_i^j y_i^k$ 仍与样点 g 无关。辅助指标 l 上不添权。(6) 已允许任意系数。

**联合变换的可积性。** 固定块，$y_j=(\sum_i C_{ji}x_i,\sum_i C_{ji}R_{x_i})$，记这些坐标的联合推前复测度为 $\mu$，源权为 $q^{-s}\prod_i z_i$。对 $\xi_j=(\gamma_j,\theta_j)\in\mathbb T^2$，$|\widehat\mu(\xi)|=\prod_i|F_i(\sum_j C_{ji}\theta_j,\sum_j C_{ji}\gamma_j)|$（取正号）。选定 $1<p_*<2$ 使 $Kp_*$ 严格超过输入临界次数。略掉多余因子，对 K 组基用 Hölder。每组整数满秩变换将环面 Haar 概率推为自身（对非零整数特征，拉回仍非零），给
$$\int|\widehat\mu|^{p_*}\ll_{D,C,p_*}q^{-3m_0}.\tag{208.4}$$

**配对。** 逐行将 I 换成 $\rho1_{r\mid h_j}$。每项差为一个 B 与其余有界行函数之积。各函数按 $y_j=(l,t)$ 展开，在固定 $[-L'q,L'q]\times[-L'q^2,L'q^2]$ 以外置零，$L'$ 足够大以覆盖所有好块的支撑。其 Fourier 变换除以 $q^3$ 记为 $G_j$。各有 $\|G_j\|_\infty\ll1,\int |G_j|^2\ll q^{-3}$。B 行上确界记 $\eta_U$，由 (208.2) 有 $\mathbb E_U1_{U\text{ 好}}\eta_U=o(1)$，吸收 $k_{j,U}-k_j$ 仅平移矩形和改变共同相位。故 $p_*'=p_*/(p_*-1)>2$ 下，Fourier 反演与 Hölder 给单项误差
$$q^{3m_0}\|\widehat\mu\|_{p_*}\prod_j\|G_j\|_{p_*'}\ll_{D,C}\eta_U^{1-2/p_*'}.$$
对 U 平均后消失。各端点在众数类以外的总概率为 $o(1)$，故按 (207.7) 得 (208.3)；最后令 D 增长。若还要保留不命中，逐行取补或展开即可。

**边界。** 两行成比例时没有列基；此证法未给同一 h 的 $I(h)I(2h)$ 在单块内的主项。对依赖行还可把某行作为其他行的和，试用秩与余项坐标上的卷积；若出现四项等差数列，单个 Fourier 上确界一般不足。即便完全共用端点，(208.3) 给的是输出存在性，未强制输出窗口的起点或长度。

## §208 P208d：允许行之间的线性关系（候选）

令 $C$ 为 $d_0\times s$ 矩阵，列中有与 P208c 相同数量 K 的不交基。取 m 个非零整数行 $L_j\in\mathbb Z^{d_0}$。对每 j，若其余行可分两组（可空），每组的有理张成都不含 $L_j$，则 (208.3) 适用于实际系数矩阵 $LC$，允许不同的 j 用不同分组。原主项中的系数和也按 $LC$。这是通常的 Cauchy–Schwarz 复杂度至多一条件。例：给各顶点一个共享变量构成的线性式，取任意固定简单图的各边之差；各边允许独立平移。对边 uv，余边按是否遇 u 分组，一组没有 v，另一组没有 u。可要求每个顶点都使用同一批变量且每列在各行上的系数两两不同：例如 C 由 K 份同一个整数 Vandermonde 矩阵构成，各列为不同底数 $b\ge2$ 的 $(1,b,\ldots,b^{d_0-1})^t$，每份取相同的 $d_0$ 个底数。

**证明。** 逐行代换如 P208c，只需控制一个 B 行。采用有限环面 $G=\mathbb Z/M\times\mathbb Z/N$，M、N 为分别在充分大固定倍 $q,q^2$ 与该倍数的两倍之间的素数（Bertrand）。倍数先根据 D、矩阵及允许的平移常数固定，使 $y=C((x_i,R_{x_i}))$ 及 $L_jy$ 的代表均不回绕。每个行函数 $f_j(l,t)$ 取 P208c 配对时的有界截断，支撑选为足以覆盖 $L_jy$ 的固定倍矩形，B 行的归一 Fourier 上确界 $\eta=O(\eta_U)$。函数变换按均匀概率归一，记 $g(y)=\prod f_j(L_jy)$。

**一、均匀底空间。** 对 B 行 j 选固定整数列 $v,w$，使 v 消去第一组，w 消去第二组，且 $L_jv,L_jw$ 都非零（有理分离后清分母）。充分大的 M,N 下两数在 G 上都可逆。对任意字符 $\chi$，把 $\mathbb E_y\chi(y)g(y)$ 中的 y 平移 $v a+w b$，对 $a,b\in G$ 独立平均，y 仍均匀。固定原 y，两个组与字符贡献模至多 1 的分离权 $U_y(a)V_y(b)$。故内平均的模至多
$$\left|\mathbb E_{a,b}U_y(a)V_y(b)f_j(L_jy+(L_jv)a+(L_jw)b)\right|\le \eta.$$
最后用 Fourier 反演、两倍数可逆及 Parseval–Cauchy。于是 $\|\widehat g\|_\infty\le\eta$，且 $\sum|\widehat g|^2\le1$。

**二、带权曲线取样。** $\mu$ 仍记带权端点的推前，每个质量已含 $q^{-s}$，变换按质量求和。对任意固定 $t$ 严格高于临界值，$\sum_{\xi\in\widehat G}|F_i(\xi)|^t\ll1$。可对剪切后的 $F_i$ 在每个网点应用 (5) 前的格上大值计数，或如下直接传递积分：分别取次数界 $A=O_D(q),B=O_D(q^2)$，用两维 de la Vallée Poussin 核的乘积卷积还原，单维核是 $2\mathcal F_{2A}-\mathcal F_A$，$\mathcal F_A$ 为积分 1 的 Fejér 核。核一范数有界且绝对值 $\ll A(1+A\|x\|)^{-2}$，A、B 可取与 M、N 同阶。以绝对核用 Jensen 后在网点求和，给 $O(MN)$ 倍连续积分。每个列基在对偶群上均可逆（有限个固定非零行列式）。照 (208.4) 得 $\sum_{\xi\in\widehat G^{d_0}}|\widehat\mu|^{p_*}\ll1$。因 $p_*'>2$，配对误差 $\ll\eta^{1-2/p_*'}$。块平均与众数同前。此处仅使用原矩形上 B 的 Fourier 上确界，不需每一行同时小。

**限制。** 三行 $A,B,A+B$ 可用；若同一对上两倍数，则余行中总有一行单独张成目标，不能选 v,w。单凭 Fourier 上确界确实不能强制同向行独立：取同一非恒定的零一函数重复测试，平方仍为自身。此反检不涉及原题不同倍数的真实窗口。
