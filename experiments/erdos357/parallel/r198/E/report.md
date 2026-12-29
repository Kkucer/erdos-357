# 第 198 轮 E｜§196–197 独立重推（候选，待交叉复核）

## 范围及进度

已读根目录 AGENTS、GOAL，项目 STATUS 顶部、PARALLEL_GOAL，`shift_energy.md` §§1、49–50 相关定义、§71、§§191–197（含审计 39），及 `mixed_spectrum.md` §§2、6 的好尺度条件。检索旧文的非零平移、互素分母和素数倍子列；§71 给局部一维上界，§193 给共同标记，§195 给低倍频分散。§196–197 已有自然语言推导，本报告独立核查，特别量化格内双侧保留、可取区间的数量及可测计数。尚未解决原题。

**[条件性必要条件，候选]** 原题为严格递增整数步长，所有前缀 $S_0=0,S_j=\sum_{t=1}^j a_t$ 的正差互异。若有正密度反例，截取连续二进段重标使 $n/2\le a_1<\dots<a_m\le n,\ m\asymp n$。在趋于无穷的子列上，取 $n^{1+\epsilon_0}\le X=2^k\le n^{2-\epsilon_0}$，$Q=X/n$，$d_*=(m+1)/X$。好尺度要求每个固定有理频率及每个固定层 $h=X/2^b$ 的半窗下降 $E_h-E_{2h}=o(1)$，取调和和及各固定有理峰极限。$C_X=E_X-d_*$，另假设整段满足 (F)：对每个固定 $L>0$，$X\int_{|C_X|\le Ld_*}C_X^2=o(1)$。依 §49–50 取 $G$ 为极限饱和子群、$p_0=\lim\sum_i1/a_i$，$D_*=C_X-(p_0/X)\sum_{\alpha'\in G}F_X(\cdot-\alpha')$，$F_X$ 为积分 1 的 Fejér 核。任取移动中心 $\alpha$，$1\le J=o(Q^{4/3}),\ JQ^2=o(n)$，再假设沿同一子列
$$X\int_{\|\theta-\alpha\|\le J/n}|D_*|^2\,d\theta\ge c>0.$$
这些附加条件不由正密度自动推出。以下常数可依赖 $c$、固定光滑截断和原列固定参数，不随 $n,\alpha,J$、起点或素数变化。不用 (267)，不调用 (273) 证 (275)–(276)。

**[有限估计，候选]** 记 $e(x)=\exp(2\pi i x)$，$\chi$ 如 §191，$f(y)=X\int\chi(n\xi/J)D_*(\alpha+\xi)e(ny\xi)\,d\xi$ 为同一个对偶函数，与原题极值函数 $f(n)$ 区分。对 $u\ge1/2$ 和 $\beta\in\mathbb T$ 置 $A(u,\beta)=Q^{-1}\sum_{l\in\mathbb Z} f(lu)e(-l\beta)$。§193 的输入为 $H=\lfloor\epsilon Q\rfloor$（$\epsilon>0$ 固定充分小），至少 $\delta n$ 个 $0\le i\le m-H$ 各有一个标记 $\beta_i$，使
$$|Z_i(\beta_i)|,\ |A(u_i,\beta_i)|\ge\delta,\quad u_i=a_{i+1}/n,\qquad Z_i(\beta)=H^{-1}\sum_{0\le t<H}e(-\alpha(S_{i+t}-S_i)-t\beta).$$
可缩小 $\delta$ 统一阈值。正号谱 $\sum_l f(lu)e(l\theta)$ 平移 $l-t$ 产生 $e(t\theta)$，故同取 $\beta_i=-\theta$。§193 的共同标记一旦给定，下游只需要此输入、步值单射及下述核界。

### 尾界与采样（通过）

$X D_*$ 的傅里叶系数模 $\le 1+p_0|G|$，支撑 $|h|\le X$，用到了正差单射。对 $j=0,1$ 及任意固定 $M>1$，光滑核给
$$|f^{(j)}(y)|/J^j\ll_M (J/n)\sum_{|h|\le X}(1+|ny+h|J/n)^{-M}\ll_M1.$$
这里 $J/n\le1$；$|y|\ge2Q$ 时右边可界为 $O_M(QJ(1+J|y|)^{-M})$。令 $V=Q/u$。一致于 $1/2\le u\le 2\sqrt Q$，$k=0,1,2$，$r=1,2$，有
$$\sum_{l\in\mathbb Z}|l|^k(|f(lu)|+J^{-1}|f'(lu)|)^r\ll V^{k+1}.$$
约定 $|0|^0=1$。$|l|\le2V$ 直接估计，其余按 $2^h V<|l|\le 2^{h+1} V$ 求和，单值 $\ll_M(QJ)^{1-M}2^{-hM}$，取 $M\ge5$。故可逐项微分，$\int|A|^2\ll V/Q^2$，$\int|\partial_\beta A|^2\ll V^3/Q^2$，$\|\partial_\beta A\|_\infty\ll V^2/Q$，$\|\partial_u A\|_\infty\ll JV^2/Q$。定义域可到无穷，但这些齐次估计仅用于上述范围，避免 $V<1$ 时漏 $l=0$。

### (275)（通过）

对任意固定 $u\in[1/2,1],\beta$，任意两两互素整数集 $\mathcal D\subset[2,\sqrt Q]$，令 $B=A(u,\cdot)$ 或 $Z_i$。单位根正交（A 绝对收敛）给
$$D_d(B)=\sum_{j=1}^{d-1}B(\beta+j/d)=\begin{cases}dA(du,d\beta)-A(u,\beta),\\(d/H)\sum_{0\le t<H,d\mid t}e(-\alpha(S_{i+t}-S_i)-t\beta)-Z_i(\beta).\end{cases}$$
同分母异点间距至少 $1/d$。异分母 $d,b$ 即使分子未约分，$jb-kd-zdb$ 对每个整数 $z$ 非零，否则 $d\mid jb$ 推出 $d\mid j$。故圆周间距至少 $1/(db)\ge1/Q$；必须去掉 $j=0$。对所有平移点 x 取中心长 $1/Q$ 的弧 I，内部不交。基本定理和 Cauchy 给 $|B(x)|^2\le2Q\int_I |B|^2+(2/Q)\int_I|B'|^2$。A 用上节界，Z 用 $\int|Z|^2=1/H,\ \int|Z'|^2\le4\pi^2H$，常数允许依赖 $\epsilon$。分母内 Cauchy 再对分母求和：
$$\sum_{d\in\mathcal D}\frac{|D_d(B)|^2}{d-1}\le\sum_{d,j\ne0}|B(\beta+j/d)|^2\le K_B=O_c(1).$$
此估计本身无需 (F)、好尺度和单弧假设。

### 单文件 Lean 4 核验（通过）

根目录复现：

```sh
lake env lean --version
lake env lean experiments/erdos357/parallel/r198/E/Audit198E.lean
```

实测 Lean 4.33.0，arm64-apple-darwin24.6.0，commit `d8b18978322de05a8f3dba51ef03cf5461676c17`，最终退出 0，无警告，输出：

```text
'Audit198E.numeratorGap' depends on axioms: [propext, Classical.choice, Quot.sound]
'Audit198E.circleGap' depends on axioms: [propext, Classical.choice, Quot.sound]
'Audit198E.badUnion' depends on axioms: [propext, Classical.choice, Quot.sound]
'Audit198E.sparseBlock' depends on axioms: [propext, Classical.choice, Quot.sound]
```

初编译 `field_simp` 已关目标、`div_le_div₀` 参数次序和未导入的 `sum_div` 报错；改为按实际签名调用及用乘逆元求和后通过，未采用错误编译的公理输出。`numeratorGap`、`circleGap` 覆盖异分母对任意整数平移的整数分子及实间距；`badUnion` 在给定平方预算和二选一超阈值时给倒数和界；`sparseBlock` 证明下文单二进区间的逆否换算。核对旧 `ShiftEnergy.lean` 行 1404、1760–1794：`equalFractionWindow` 处理等比和 Bézout，`groupedSquare` 等六条为实数有限代数与计数，未证明这里的整套分析。新文件同样没有形式化单位根投影、积分、素数分布、(275)–(276) 全证或原题。

## 从 §193 假设复查共同命中（通过；独立于粗段分散）

只借用 §49–50 的 $\|D_*\|_\infty=o(1)$ 和 $X\int |C_X-D_*|=p_0|G|$，不在此复证峰分类。单弧下界和 $0\le\chi\le1$、弧内等于 1 使 $c\le X\int\chi |D_*|^2$（自变量同 §191，局部实频差不重复覆盖）。把一个实因子换成 $C_X$ 误差 $\le p_0|G|\|D_*\|_\infty$；$f(-y)=\overline{f(y)}$。展开得
$$c\le(2/X)\Re\sum_{i<j}w_X(W)e(\alpha W)f(W/n)+o(1),\qquad W=S_j-S_i.$$
删 $W<bX$ 由单射付 $O(b+1/X)$。固定 $0<\epsilon<b/2$，$t<H$，在原域用 $W'=W-(S_{i+t}-S_i)$ 代替相位和 f 内的 W，仍有 $W'>0$。换元 $i\mapsto i+t$ 后缺首 $t$ 行 $O(tQ)$ 窗，边界差在长 $tn$ 的两条值域内各 $\le tn+1$ 窗，权差至多 $t/Q$，删末 H 行再付 $O(HQ)$ 窗。归一化代价 $O(\epsilon+Q/n+1/X)$，对 t 一致。写 $l=j-i\le2Q$，单调望远镜给 $\sum_i |W(i,l)-la_{i+1}|\le l^2 n$，对 t 也同。故把 $f(W'/n)$ 改为 $f((l-t)u_i)$ 付 $O(J\sum_{l\le2Q}(l^2+t^2)/X)=O(JQ^2/n)$。均匀平均 t 不乘 H。先取 b、再取 $\epsilon$、再使 n 充分大。去掉权及共同相位，Cauchy 用原窗数 $\le X$，平方后补全整数 l、Parseval 得
$$\frac1n\sum_{i=0}^{m-H}Q\int |Z_i(\beta)A(u_i,\beta)|^2\,d\beta\gg_c1.$$
各项 $O(1)$；故正比例 i 单项 $\gg_c1$。在 $|Z_i|<\delta$ 或 $|A|<\delta$ 的并上，单项积分（含 Q）至多 $O(\delta^2(1+Q/H))$，选更小固定 $\delta$ 即有同点命中。该点附近半径 $\gg_c1/Q$ 仍有半阈值（导数界），故正号谱在负标记附近也有常数质量。这个重推不需先用 (271)，也没有把固定滞后估计移到增长的 H。$J=o(Q^{4/3})$ 沿用 §193；上述共同命中实际只需要 $JQ^2=o(n)$ 和本节明确输入，较强的 J 限制在粗段分散等后续另有用途。

## 同一 s 版本及 (276)（候选，逐项通过）

**量词加强。** 对每个固定 $0<\tau\le1/2$，存在 $0<\eta<\tau$，使沿上述子列每个充分大 n 至少有 $\gg_{c,\tau}\log Q$ 个二进 $Q^\eta\le R\le Q^\tau/2$ 同时满足下述两结论，§197 取 $\tau=1/2$。E 和标记先固定，不随 R 改变；s 的好集及弧允许随 R 改变。对所有固定 $C\ge1$ 可取同一批 R 和每个 s 对应的宽至多 $R/Q$ 的弧。记 $\mathcal P_R$ 为 $[R,2R)$ 内素数、$N=|\mathcal P_R|$。

1. 在 $[R/2,2R]$ 的一个测度 $\gg_c R$ 的可测集上，每个 s 有 $\gg_c N$ 个 p 使 $s/p\in E$、所有 $p\beta(s/p)$ 同落一弧，两侧素数倍子列保留（下述复数误差）。
2. 有序异素数对满足
$$\sum_{p\ne q\in\mathcal P_R}\left|\{a\in E:pa/q\in E,\ \|p\beta(a)-q\beta(pa/q)\|\le CR/Q\}\right|\gg_c N^2.$$
甚至可要求各自保留且这两个 p、q 在该 s 被同一条选定弧计入。这里 $p\ne q\in\mathcal P_R$ 表示两者都属 $\mathcal P_R$ 且不等。

**同标记与例外（通过）。** 除去 $u_i=1$ 的至多一个起点，其余 $[u_i,u_i+1/n)$ 互不交、在 $[1/2,1]$ 内，并成 E，$m_E=|E|\ge\delta/2$ 对充分大 n 成立。取格内 $\beta(a)=\beta_i$，前缀仍指原起点 i。对每个 i 在原步值各自用 (275)，取 $\mathcal D$ 为所有 $p\le\sqrt Q$ 的素数。成功定义为两个 $D_p$ 在同一 $\beta_i$ 各自模 $\le\delta/4$；两复数不需彼此相等。每个起点的失败集合 $B_i$ 满足
$$\sum_{p\in B_i}1/p\le 16(K_A+K_Z)/\delta^2=:B_0.$$
可随 i 变化；没有在全体 i 上先取并。阈值收紧为 $\delta/4$ 给连续搬移留余量。原 §196 单用 $\delta/2$ 阈值时，格内仍可得 §197 证明所需 $\delta/3$ 的模，不能从没有余量的误差界直接推出格内复误差也 $\le\delta/2$。

**格内延拓（通过）。** 对成功或失败的任意 $p\le\sqrt Q$，固定格内的标记，
$$|\partial_a(pA(pa,p\beta_i))|\ll p^2 J(Q/(pa))^2/Q\ll QJ.$$
因此 $A(a,\beta_i)$、$pA(pa,p\beta_i)$ 各变动至多 $O(QJ/n)=o(1/Q)$，统一小于 $\delta/16$。对成功对 $(a,p)$，$|pA(pa,p\beta_i)-A(a,\beta_i)|\le3\delta/8$，$|pA(pa,p\beta_i)|\ge 11\delta/16$，前缀的 $p/H$ 归一化子和与原值相差至多 $\delta/4$，模至少 $3\delta/4$。这不保证未乘 p 的值有固定下界。§197 的 $\gamma$ 在此不必使用。

**二进区间（通过，并量化）。** 对各素数置 $u_p=|\{a\in E:(a,p)\text{ 成功}\}|$，对上述全部二进 R 取并的素数集记 $\mathcal U$。它包含 $[2Q^\eta,Q^\tau/2)$ 内的全部素数，因每个数所在区间的左端大于其一半、至多等于本身。用标准 Mertens 素数倒数和定理 $\sum_{p\le x}1/p=\log\log x+B+o(1)$，先固定 $\eta$ 使 $\log(\tau/\eta)>4B_0+2$，再取大 n，则 $W=\sum_{p\in\mathcal U}1/p>4B_0+1$。格上积分后 $\sum_{p\in\mathcal U}u_p/p\ge m_E(W-B_0)>3m_E W/4$。若某 R 的 $\sum_{p\in\mathcal P_R}u_p\le m_E N/4$，则其加权和 $\le m_E N/(4R)\le (m_E/2)\sum_{p\in\mathcal P_R}1/p$。其余区间至多用满 $m_E$ 倍权，故它们的倒数和至少 $W/2$。按标准素数定理 $\pi(x)\sim x/\log x$，每个区间 $N\asymp R/\log R\to\infty$，权重 $\le N/R\ll1/(\eta\log Q)$，故够用的 R 至少 $\gg_{c,\tau}\log Q$ 个。这里只引用这两个经典定理，均只需普通实变量趋无穷的渐近式；$R\ge Q^\eta\to\infty$ 后一致，无短区间假设。

**雅可比与同 s 容量（通过）。** 在任一够用区间，令 $M(s)=\#\{p\in\mathcal P_R:s/p\in E,\ (s/p,p)\text{ 成功}\}$。支撑在 $[R/2,2R]$，由 $ds=p\,da$，$\int M(s)ds=\sum p u_p\ge m_E RN/4$。因 $M\le N$，$M\ge m_E N/12$ 的集合 $S$ 测度至少 $m_E R/8$（低部至多 $m_E RN/8$）。对于 $T_s(\theta)=R A(s,\theta)$，用 $V\le 2Q/R$ 有
$$\|T_s'\|_\infty\le L Q/R,\qquad \int|T_s|^2\le K R/Q.$$
每个成功样值满足 $|T_s(p\beta(s/p))|\ge(R/p)(11\delta/16)\ge\delta/4$。取 $0<\lambda\le1$ 且 $L\lambda\le\delta/8$，固定切成 $\lceil Q/(\lambda R)\rceil$ 个半开等格，格长在 $[\lambda R/(2Q),R/Q]$。任一命中格全格模至少 $\delta/8$，故命中格数至多 $K_0=\max(1,\lceil128K/(\lambda\delta^2)\rceil)$。最满格取编号最小者，所有计数和选择可测（有限格、有限素数、分段常数标记），给 $\kappa N$ 个以上成功素数，$\kappa=m_E/(12K_0)$。该格的闭包即所需弧。不同 s 可以用不同的弧。

**删对角及换回 a（通过）。** 每个 $s\in S$ 至少 $\kappa^2 N^2-N\ge \kappa^2 N^2/2$ 个有序异素数对（$N\ge 2/\kappa^2$ 最终一致），删对角总损失至多 $3RN/2$。记这些对的 s 截面为 $S_{pq}$，$\sum_{p\ne q}|S_{pq}|\ge m_E\kappa^2 RN^2/16$。以 $a=s/p$ 换回，有 $s/q=pa/q$，$|S_{pq}/p|=|S_{pq}|/p\ge |S_{pq}|/(2R)$，故 (276) 左端至少 $m_E\kappa^2 N^2/32$。所有隐常数只使用 $m_E\ge\delta/2$ 等固定界；$\eta$、可用区间数及充分大门槛另依赖 $\tau$。不曾要求 $pa/q$ 恰为某个离散步值。

## 反检、首缺与下一步

- **[反例，仅针对过强读法]** 去掉互素假设时 $1/2=2/4$，联合分离失效；保留 $j=0$ 时所有分母共享同一点。即使单位相位也不能指定某个素数必成功：固定 p，令 $H$ 为 $2p$ 的倍数，$z_t=1$ 除 $z_{kp}=(-1)^k$，在 $\beta=0$ 全平均 $1-1/p$，乘 p 的倍数子和为零。这仅测试有限序列的推理。若指定某个增长的二进区间，其整段倒数和 $O(1/\log R)$，预算也允许它全部失败；不可把存在 R 改成任意 R。
- **[松弛对照]** 单独 (276)，甚至同 s 的相位聚集，容许很大斜率。例取二进 $Q\to\infty,n=Q^4,J=Q,E=[1/2,1)$，$\beta(a)=Q^2\lfloor na\rfloor/n\pmod1$。对 $s\in[R,5R/4]$、$5R/4<p<2R$，$s/p\in E$，$p\beta(s/p)$ 在 $Q^2s$ 左方长 $2R/Q^2$ 的弧内；这些 p 由素数定理有 $\gg N$ 个。任一步值区间 P 上以整数 $r\ge1$ 倍频，格点标记与连续线性相位 $rQ^2a$ 相差至多 $r/Q^2$。对 k 弧总长 w，扩大弧后按完整周期积分，命中测度 $\le |P|(w+2kr/Q^2)+O(1/(rQ^2))$。按步值格点计数另付每段 $O(1/n)$ 的边界误差。因此粗分段（$o(Q^{4/3})$ 段、$r=1$）和 (273) 的分段（至多 $Q^{1/100}$、$\max r=o(Q)$）都不能直接排除它。仅为标记模型；未提供 (275) 双侧保留、同一 f 的 (272)、真实前缀 (269) 或合法列。
- **[待补]** 在明确借用旧峰分类的前提下，未见 (275)、同 s 加强及 (276) 的致命漏洞。首个下游未证步骤是从耦合相位及共同函数的约束获得能与粗段分散或 (273) 冲突的结构，尤其须控制斜率；仅凭相位聚集缺此控制。下一步建议在给定大斜率 T 的情形，直接估计 $\int_{1/2}^1 |A(a,Ta)|^2da$，保留 $f$ 的加性频率支撑 $[-2J,2J]$ 与整数采样混叠，检验能否对 $|T|\gg Q^{4/3}$ 一致消失。即使排除本范围的非消失单弧，也还缺一般无外段 (F) 的排除及从对角质量推碰撞；没有证明或反驳 $f(n)=o(n)$。本组只做第 198 轮，结论待独立交叉复核。
