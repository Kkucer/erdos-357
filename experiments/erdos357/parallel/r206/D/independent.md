# §208 D｜盲推：同一子集上各倍数差的矩形计数和加权极大峰覆盖

本段在开放本批主稿前按给定命题独立推导。沿用本组 §207 的初等差分法，不用其外部六阶输入。下文 $e(u)=\exp(2\pi i u)$，圆上为概率测度。

## 1. 记号、结论和量词

给定 $\sigma>0$，$n/2\le a_1<\cdots<a_m\le n$ 为整数，$m\ge\sigma n$，前缀 $S_0=0,S_i=\sum_{j\le i}a_j$ 非零有向差互异。记 I 为非零差指示，$I(0)=0$，$p_n=\sum_i1/a_i\ge\sigma$。整数 $X=nQ$ 满足 $Q\to\infty,Q=o(n)$；$d=(m+1)/X$，$w(h)=(1-|h|/X)_+$，$C=X^{-1}\sum_hw(h)I(h)e(h\theta)$。令 $V(a)=X\int_{|C|\le a}C^2$，假设同一子列上对**每个固定** $L>0$ 都有 $V(Ld)\to0$，即 F。

固定有限正整数集 B、$0<\alpha\le1$、$\epsilon>0$。固定充分小的 $\beta>0$ 后取 $q=\lfloor\beta Q\rfloor$，按秩取不交的完整 q 点块 U（不足部分舍弃）。下面证明除 $o(n/q)$ 个块之外，块内每个 $|W|\ge\alpha q$ 的子集都包含 $|Z|\ge c q$ 的子集，使 $A_b(x,y)=I(b(x-y))$ 在 $Z^2$ 上的实际平均 $\rho_b\ge p_n-\epsilon$，并且所有子矩形与常密度的和差至多 $\epsilon|Z|^2$，同时适用于所有 $b\in B$。任给固定有限**简单图**及其次序和边标号，可把精度再压小以在同一 Z 中保证该图。图结论是保边嵌入，不宣称非边或同一边多个标号。若 $\alpha>1$ 断言空，B 空时无需抽取。

## 2. F 产生可在所有大子集上使用的正半定矩阵

由 F 慢取 $L_n\uparrow\infty$，使 $L_nd=o(1)$，$V(L_nd)=o(1)$。设 $f=C1_{C>L_nd}$，$u=X\int f$。因 $C+d$ 是前缀滑窗平方的和，$C\ge-d$，所以 $X\int|C-f|^2=V(L_nd)$，且 Parseval 给 $u\le1/(L_nd)=o(q)$，后一结论对每个固定 $\beta$ 成立。令

$$H_b(x,y)=X\int f(\theta)e(b(x-y)\theta)\,d\theta.$$

这是实对称正半定矩阵，对角为 u。换回 C 后非对角为 $w(b(x-y))A_b(x,y)$，距离 $A_b$ 至多 $b\beta$。每个 b 固定时，所有不交块中非零差经乘 b 仍单射，故

$$\sum_U\sum_{x\ne y\in U}|H_b(x,y)-w(b(x-y))A_b(x,y)|^2\le X V(L_nd).$$

块数 $\asymp_\sigma n/q$，故有同时对全部 b 的例外集 $o(n/q)$，余块非对角误差 Frobenius 范数 $o(q)$，对角只按算子范数计。若 $\mathcal B=\max B$，则所有余块同时满足

$$\|H_b-A_b\|_{\rm op}\le(\mathcal B\beta+o(1))q.\tag{1}$$

这里不能用对角的 Frobenius 范数代替算子范数，因为仅有 $u=o(q)$。

**零峰给共同下界。** 计数 $\sum_{1\le h\le y}I(h)=p_n y+O(n+(y/n)^2)$ 由第一步给上界、末步给下界（截断损失最多 $2y/n$ 项各丢 $2y/n$ 及取整）。分部求和给每个固定 R 上一致的

$$C(t/X)=p_n\left(\frac{\sin\pi t}{\pi t}\right)^2+o_R(1),\qquad |t|\le R.$$

此式不需 $p_n$ 有极限，$f-C$ 一致 $o(1)$。给定 $0<\eta<1$，由 sinc 平方的全实线积分为 1，先固定 R 大，再取 $\beta$ 充分小，使 $2\pi\mathcal B R\beta$ 足够小。任意非空 $Y\subset U$，$|t|\le R$，因 $\operatorname{diam}U\le\beta X$，$|\sum_{x\in Y}e(bxt/X)|\ge(1-2\pi\mathcal B R\beta)|Y|$。只积分零峰弧，外部正半定，可得

$$\frac{1}{|Y|^2}\mathbf1_Y^*H_b\mathbf1_Y\ge p_n-\eta.$$

因此 (1) 给 $\rho_b(Y)\ge p_n-\eta-(\mathcal B\beta+o(1))q/|Y|$。最后仅对 $|Y|\ge cq$ 用此式，c 在 $\beta$ 前固定。

## 3. 同一子集上的矩形均匀性：分割的平方增益

设 $0<\delta\le\min(\epsilon,1/2)$。对 $Y\subset U$ 设 $\Phi(Y)=\sum_{b\in B}\rho_b(Y)\in[0,|B|]$。写 $N=|Y|$，$P=1_{\rm op}-\mathbf1\mathbf1^*/N$，$A=A_b|_Y,H=H_b|_Y$。假如某矩形 $R\times T$ 有和差 $>\delta N^2$（取绝对值），则由

$$A-\rho_b(Y)\mathbf1\mathbf1^*=PA+(1_{\rm op}-P)AP$$

和对称性，存在 $S=R$ 或 T，$z=P\mathbf1_S$，及 $\|w\|_2\le\sqrt N$ 使 $|z^*Aw|>\delta N^2/2$。若 $\|H_b-A_b\|_{\rm op}\le\lambda N$ 对所有 b，$\lambda\le\delta/4$，则 $|z^*Hw|>\delta N^2/4$。由正半定 Cauchy，$w^*Hw\le(1+\lambda)N^2$，所以 $z^*Hz\ge\delta^2N^2/32$。令 $r=|S|/N$，由 $\|A\|_{\rm op}\le N$ 与 $\|z\|_2^2=Nr(1-r)$ 还知 $r(1-r)\ge\delta^2/4$。

对任意 b'，有精确式

$$r\rho_{b'}(S)+(1-r)\rho_{b'}(Y\setminus S)-\rho_{b'}(Y)=\frac{z^*A_{b'}z}{N^2 r(1-r)}.$$

把各 $A_{b'}$ 换成 $H_{b'}$，平均增益损失每项至多 $\lambda$；除上述见证外都非负。故 $\lambda\le\delta^2/(64|B|)$ 时，至少有一个子集使 $\Phi$ 上升 $\ge\delta^2/64$，保留比例至少 $\delta^2/4$。从 W 开始，至多 $J=\lceil64|B|/\delta^2\rceil+1$ 次必停。预定 $c=\alpha(\delta^2/4)^J$，取 $\eta=\delta/2$，再按 §2 选 R 和 $\beta$，并令 $\mathcal B\beta< c\delta^2/(128|B|)$。则所有 $|Y|\ge cq$ 上 (1) 给所需 $\lambda$，终止集 Z 满足全部矩形结论及 $\rho_b(Z)\ge p_n-\delta$。例外块完全在选择 W 之前确定。

## 4. 有序图实现

图有 h 个顶点、m' 条边，若无边直接取点。否则按前缀递增次序将 Z 切为 h 个顺次部分，每部分大小至少 $|Z|/(2h)$（q 最终大）。每个顶点只在对应部分取值。逐边把 $A_b$ 替换为实际常密度；每次固定其余顶点后，简单性保证剩余因子关于该边两端是两个 $[0,1]$ 值函数的乘积再乘常数。由层饼表示，误差每边至多 $\delta|Z|^h$。选 $\delta\le\sigma/2$ 且 $m'\delta<(\sigma/2)^{m'}/(2h)^h$，则主项严格大于误差，保序保边嵌入存在，实际有 $\gg_{\sigma,h}|Z|^h$ 种（取上式一半余量）。固定图的大小应在 $\beta$ 前给定；所有不超过指定顶点数的简单图及其边标号可共用该 Z。

## 5. P206a 的任意有界复权版本

给定 $D\ge1$，q 点整数图 $(i,P_i)$ 相邻增量严格递增、极差至多 $Dq$。任意固定权列 $|z_i|\le1$，写 $F=q^{-1}\sum z_i e(\theta P_i+\gamma i)$，$M(\theta)=\sup_\gamma|F|$。对 $0<\tau\le1$，可用 $O_D(\tau^{-11})$ 个长 $q^{-2}$ 弧覆盖 $\{M>\tau\}$，常数不依赖权列；权可随 q、图改变，但不能随 $(\theta,\gamma)$ 改变。

**独立证明。** 减去 $P_0+i(P_1-P_0)$ 不变 M，余纵坐标绝对值至多 $Dq^2$（$q=1$ 直接）。记

$$B_h(\theta)=q^{-1}\sum_{0\le i<q-h}z_{i+h}\overline{z_i}e(\theta(P_{i+h}-P_i)),\qquad 1\le h<q.$$

纵差相邻间隔至少 h，值域长 $\le Dhq$。给定两频率之和，h 差有至多 $1+Drq/h$ 种选择，r 差随之唯一。展开平方积分，逐项用系数模不超过 1，得 $\|B_hB_r\|_2\le q^{-1}\sqrt{1+Drq/h}$。取 $H=\lceil8\tau^{-2}\rceil$，$q<H$ 时整圆 $q^2\ll\tau^{-4}$ 格已够。否则在 $M>\tau$ 时，零延拓后用 H 个移位求和的 Cauchy 得 $|F|^2\le2/H+(4/H)\sum_{0<r<H}|B_r|$；直接展开得 $|F|^2\le1/q+(2/q)\sum_{0<h<q}|B_h|$。两平均的乘积 $\gg\tau^4$。$L^2$ 三角及 $q^{-1}\sum_{h<q}\sqrt{q/h}\le2$ 给 $|\{M>\tau\}|\ll_D q^{-2}\tau^{-10}$。

剪切后 $M$ 的 Lipschitz 常数至多 $2\pi Dq^2$（对每个 $\gamma$ 一致）。故每个遇 $M>\tau$ 的标准格中至少有 $\gg_D\tau q^{-2}$ 长度满足 $M>\tau/2$，以刚证测度界除之得到覆盖数。大于 1 时峰集空。若误读作允许每个 $\theta$ 另选 $z_i$，取 $z_i=e(-\theta P_i)$ 则 M 恒为 1，故一致性量词须按前述理解。
