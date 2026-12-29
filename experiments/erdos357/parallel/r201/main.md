# §201 起主会话数学记录

研究问题：同一子列上，排除 (F) 实际只需哪一种小峰估计？起点为 §200 审计 40 第 8 项。区分好尺度、任意二进尺度及全序列命题。

## §201.1 [候选证明] M 等价于中间高度的全圆界

用 [规则 §3](../../LONG_RUN_GOAL.md#L27) 的合法段和 $C=C_X$，$\mu=X C^2 d\theta$，$Q=X/n\to\infty$。这里 X 只需为正整数。固定任意一个这样的序列及 $t=t_n\to0^+$。记 $T(k,t)$ 为截到 $|C|\le t$ 后最大的 k 格之和，$H(b,t)=\mu\{b/Q<|C|\le t\}$（空带记零）。令 $A=2+8\pi^2$。对任意 $b>0$ 有

$$ T(k,t)\le H(b,t)+kb^2/Q^2,\qquad H(b,t)\le T(\min(X,\lfloor AQ^2/b^2\rfloor),t).\tag{M1}$$

第一式在每格按阈值切开。第二式：单格内从均方以下一点积分导数，Cauchy 给 $\sup_I |C|^2\le2X\int_I |C|^2+2X^{-1}\int_I|C'|^2$，端点可用闭格。Parseval 及 $I(h)\in\{0,1\}$ 给 $\mu(\mathbb T)\le X^{-1}\sum_h w_X(h)=1$，故各格上确界平方和 $\le A$。只取真正遇到带的格即可。

因此对该 t，任意 $k=o(Q^2)$ 有 $T(k,t)\to0$ **等价**于任意 $b\to\infty$ 有 $H(b,t)\to0$：逆向取 $b=(Q^2/(k+1))^{1/4}$。再对所有 t 量化，等价于

$$\inf_{B>0,\,u>0}\limsup_n H(B,u)=0.\tag{M2}$$

这里 B,u 固定后取上极限；若下确界正，按 $B=j,u=1/j$ 依次挑严格递增的坏项，分段延拓即违反序列版本。正向由带的包含关系。$d\le(1+1/n)/Q$，故充分大 B 时只余正峰。没有用 (F)、好尺度、单弧或把格数乘无速率余项。若 $m=o(n)$，由逐起点最多 $2Q$ 个正窗得 $\mu(\mathbb T)=O(m/n)$，故有实质影响的反例可抽取正密度。

## §201.2 [复算] §200.8 中同一子列的正质量及最弱缺口

沿 §1 正密度、全有理好尺度、已取调和和极限 $p>0$ 的同一子列，暂设 F。§49 的 (77) 给群大小 r 及 $rp\le\log 2$；§50 的 $C_0\ge0,\delta=\|C-C_0\|_\infty=o(1), X\int C_0=rp$。§1 给 $\mu(\mathbb T)\to2p/3$；由 §50 在 $k=0$ 的模型系数 $X\int C_0^2\to2rp^2/3$。对 $t=\sqrt\delta+Q^{-1/2}$，在 $|C|>t$ 上 $C>0,C_0\ge C/2$，故 $X\int_{|C|>t}|C^2-C_0^2|\le3rp\delta$；其余处 $X\int C_0^2\le rp(t+\delta)$。因此 $V(t)\to m_*=2p(1-rp)/3>0$，t 可换成任何更大且趋零的列。

从 F 依次取 $L_n\uparrow\infty$ 足够慢，$L_n\le Q^{1/4}$，$V(6L_nd)=o(1)$。§83–84 记号 $a=L_nd,q=\lfloor Q\rfloor,u_a\le1/a$，把 t 加大到至少 $L_n^{-1/2}$ 即同时有 $u_a/(qt)=o(1)$；固定 b 后再取极限，或令 §84 的辅助块参数慢增。于是 $\mu\{6a<C\le t\}\to m_*$，由 M1 仅遇 $O_\sigma(Q^2/L_n^2)$ 格，$\sigma$ 为密度下界。§83 (128) 需半径参数之和 $o(q/u_a)$，无法从格数上界推出，(129) 也未给上界。

精确到此归约，只需在每条这样的假想 F 子列上找到一次进一步抽取，使 **该带** 的质量上极限严格小于 $m_*$；正的固定缺额即够。等价地，任取固定 $B$，F 给 $V(B/Q)=o(1)$，故对每个固定 $u>0$ 有 $\liminf H(B,u)\ge m_*$。只需找到一对固定 $B,u$ 使该下极限严格小于 $m_*$。M2 控制了更宽的对象且要求极限为零。反之，排除 F 仅由单调对角法给某固定 $L$ 的 $\liminf V(Ld)>0$，不蕴含 M2。§19 在有外段时已经给出这类下界，仍缺从该量或别的约束迫使不同区间等和。

## §201.3 [候选加强] F 的固定缺额检验无需好尺度，甚至无需二进 X

命题 P201。设任意整数 $X/n\to\infty,X/n^2\to0$，同一合法 $[n/2,n]$ 段 $m\ge\sigma n$，$\sum_i1/a_i\to p>0$，且 F 成立。则对**每个固定** $B,u>0$，

$$\liminf H(B,u)\ \ge\ \tfrac23 p(1-p\lfloor (\log 2)/p\rfloor)\ \ge\ \tfrac23p(1-\log 2)>0.\tag{P201}$$

故此范围上若得 M2 即排除 F。P201 不假定固定有理峰在 X 尺度有标准轮廓。沿用 [混合矩 §1](../../mixed_spectrum.md#L19) 的初等计数，$Y/n\to\infty,Y/n^2\to0$ 时 $Y^{-1}\sum I(h)\delta_{h/Y}\to p\,dx$ 在紧支撑连续测试下成立，因而 $C_Y(0)\to p,\ \mu(\mathbb T)\to2p/3$。

**一、任一高峰迫使较短窗相位饱和。** 固定 $\tau>0$，设 $C_X(\theta_n)\ge\tau$。取 $f=C_X1_{C_X>L_nd},L_n\to\infty$ 慢增使 $V(L_nd)=o(1), L_nd=o(1)$。固定 $0<\beta<1/4$，$q=\lfloor\beta Q\rfloor$，U 遍历所有连续 q 个前缀，$v_U=(e(x\theta))_{x\in U}$，P 为去均值投影。令 $H_U=X\int f v_Uv_U^*$。则
$$\mathbb E_U\|H_U-\mathbf1\mathbf1^*\|_{op}/q\ll_\sigma \beta+\sqrt{V(L_nd)/\beta}+(1+1/(L_nd))/q.$$
非对角用 C 替 f 后为 $w_X(x-y)$，与 1 相差至多 $\beta$；误差平方总和由每差至多 q 次及 Parseval 至多 $qXV(L_nd)$，块数 $\asymp_\sigma n$；对角标量单算。高峰半径 $\tau/(8\pi X)$ 内 $f\ge\tau/2$，因 $|C_X'|\le2\pi X$。沿 $Pv_U(\theta_n)$ 的单位方向测试，除去块首相位后 $v_U/\sqrt q$ 改变至多 $\beta\tau/4$；故 $\limsup_n\mathbb E_U\|Pv_U(\theta_n)\|^2/q\ll_{\sigma,\tau}\beta$。零投影块直接计零。

置 $Y=\lfloor\beta X/8\rfloor$。长小于 Y 的差秩距 $\le 2Y/n\le q/2$，除端部 $O(q^2)$ 对外均被至少 $q/2$ 块覆盖。每块内 $\sum_{x,y}(1-\cos(2\pi(x-y)\theta_n))=q\|Pv_U(\theta_n)\|^2$，所以
$$\limsup_n(C_Y(0)-C_Y(\theta_n))\ll_{\sigma,\tau}\beta.\tag{P1}$$
端部 $q^2/Y=o(1)$。以上仅复用 §47、49 的有限计费，未用好尺度下降。

**二、有限分母定位。** 取整数 $K>1/p$。若一条高峰子列上 $X\|j\theta_n\|\to\infty$ 对 $1\le j<K$ 全成立，则固定 $\beta$，由 $I\le1$ 比较
$$\sum_{i,j=0}^{K-1} C_Y((i-j)\theta_n)\le Y^{-1}\sum_h w_Y(h)\left|\sum_{j<K}e(jh\theta_n)\right|^2=K+o(1).$$
异指标 Fejér 项由 $Y\|(i-j)\theta_n\|\to\infty$ 消失。另一方面 $1-\cos(jx)\le j^2(1-\cos x)$ 与 P1 给左侧下极限至少 $K^2p-O_{K,\sigma,\tau}(\beta)$。令 $\beta\downarrow0$ 矛盾。因此 $C_X>u$ 必落在距分母 $<K$ 的有理数 $\le R/X$ 内，某固定 R 足够（否则取最远点子列）。因 $C_X\ge-d$，固定 u 下负峰无关。

**三、同时整除。** 在实现目标下极限的子列上，再固定哪些有理中心的上述邻域实际遇 $C_X>u$（有限种选择），每个选一点 $\theta_n$。对相应中心 $\alpha$，$|C_Y(\theta_n)-C_Y(\alpha)|\le 2\pi YR/X=O_R(\beta)$。令 r 为所有活跃中心的既约分母最小公倍数（空集取 1）。$1/r$ 模 1 是这些中心的固定整数线性组合；用 $|1-e(x+y)|\le|1-e(x)|+|1-e(y)|$ 和加权二范数三角不等式，得 $\limsup_n (C_Y(0)-C_Y(1/r))\ll_{K,R,u,\sigma}\beta$。若 $r>1$，非 r 倍数相位亏损有固定正下界，$|h|\le Y/2$ 内非 r 倍数正差数至多 $O(\beta Y)+o_\beta(Y)$。对 $r\nmid a_i$ 用两窗 $(i,i+j],(i-1,i+j]$，$1\le j\le T=\lfloor Y/(4n)\rfloor$，舍末 T 步。每对至少一个坏窗，均长至多 $Y/2$，每个坏差按唯一性至多付两次。故坏步比例上极限 $O(\beta)$，再令 $\beta\downarrow0$ 得 $o(n)$ 步。由严格递增得 $p\le(\log 2)/r$，r=1 时直接成立。

**四、每个活跃中心质量。** 对固定 $\alpha$，在 $[-1,1]$ 取 $X^{-1}\sum I(h)e(\alpha h)\delta_{h/X}$ 的弱极限，按总变差受第一段无相位测度支配，极限 $F_\alpha(x)dx$ 满足 $|F_\alpha|\le p$。有限中心可同时再抽取。于是 $C_X(\alpha+t/X)$ 逐点趋于 $wF_\alpha$ 的实线傅里叶变换（正号），$w(x)=(1-|x|)_+$。有界收敛及 Plancherel 给每个固定 R 邻域的质量上极限 $\le\int w^2p^2=2p^2/3$。活跃中心均属于阶 r 子群，至多 r 个。扣去高峰及 F 保证的 $V(B/Q)=o(1)$ 即 P201。未证明各中心极限能量相等，未把上述估计当作 M 的上界。

## §201.4 新命题 P202 的起点 [待证，留待自检]

尝试把 §21 (31) 的「存在充分大的 A」提升为**每个固定 $A>0$**，即 $\liminf V(A/\sqrt Q)>0$，任意整数中间尺度。反设 $V(a)\to0,a=A/\sqrt Q$。§201.3 一至四只用 $V(a)=o(1),a=o(1),1/a=o(Q)$ 即得趋零峰正质量；§82 (126) 对 $f_j=c_j1_{C>a}$、$u\ll1/a$ 应迫使其中正质量在 $[a,K_A a]$。若多数此高度位置沿任意固定 $T/X$ 平移不能过渡到 $<a/2$（否则中间带须交出小高度质量或付巨大导数平方），由 f 非负，自相关在每个固定 T 下均有同一正下界。而 $X\int C(\theta)C(\theta+T/X)d\theta\to p\int w^2 e(Tx)dx$ 随 T 衰减。此法要逐项核查阈值截断、连续平移、格参数和常数，尚未给对角尺度 $1/Q$。

### §201.5 [候选证明] 截平平方的平移界；无需 §82

记 $C_+=\max(C,0),\ G=\min(C_+,a)^2,\ a\ge d$。对任意实 T，$h=T/X$，有

$$a^2 X|\{C>a\}|\le X\int G\le X\int C(\theta)C(\theta+h)d\theta+(2+2\pi |T|)\sqrt{V(a)}.\tag{P2}$$

证明：$G$ 绝对连续，$\int |G'|\le2\sqrt{V(a)/X}\|C'\|_2\le4\pi\sqrt{V(a)}$。两平移积分相同，故 $X\int G=X\int\min(G,G_h)+(X/2)\int|G-G_h|$。前项 $\le X\int C_+ (C_+)_h$；因 $C\ge-d$，去负部的 $\sqrt X L^2$ 代价至多 $\sqrt{V(a)}$，Cauchy 两次付 $2\sqrt{V(a)}$，后项用 $|h|\int|G'|$。在任意整数中间尺度，$I^2=I$ 与差计数给第一项（P2 右侧带符号项）对固定 T 收敛到 $p\int_{-1}^1 w(x)^2 e(Tx)dx$，随 $T\to\infty$ 衰减。故 $V(a)=o(1)$ 推出 $a^2 X|\{C>a\}|=o(1)$，以及 $a X\int_{C>a} C=o(1)$。尤其对每个固定 $K>1$，$V(Ka)=o(1)$。这就是低阈值向任意大固定倍的传递，未作增长倍数断言。

**P202 候选。** 任意 $\sigma,A>0$、任意整数中间尺度、正密度 $m\ge\sigma n$ 的合法 $[n/2,n]$ 段均有 $\liminf V(A/\sqrt Q)>0$。否则抽出 $V(A/\sqrt Q)\to0$ 的子列并令调和和收敛。这已蕴含 F，P201 给任意固定 $t>0$ 的 $\liminf V(t)\ge\rho=2p(1-\log2)/3>0$。P2 同时给每个固定 $D>A$ 有 $W=V(D/\sqrt Q)\to0$。用 §21 (32)，取 $a=D/\sqrt Q$，$q=\lfloor\beta Q\rfloor$，$B=\lfloor(m+1)/q\rfloor$，格平移均值 $\mathbb E\delta^2=2W$，$\mathbb E v=2(V(t)-W)$（非恒定三角多项式等高集零测），$u\le4/a$。该有限式不需好尺度，且 $X/(Bq^2)\le4/(\sigma\beta)$ 最终成立。于是
$$2\rho\le 8\beta^2+16/(D^2\beta)+4t\sqrt{8/(\sigma\beta)}.$$
依次令 $t\downarrow0,D\to\infty,\beta\downarrow0$ 矛盾。全程不预留外段。较旧 (31) 增强了 A 的量词和 X 范围；不能令 $A=A_n\to0$，尚未排除 F。待独立复核。

### §201.6 [候选推论] 只检验一次 d 以及保留外段时的定量版

对 $a\ge d, K\ge1$，沿 $V(a)\to v\in[0,1]$ 的子列，任意整数中间尺度均有
$$\limsup V(Ka)\le 18K^2 v^{1/3}.\tag{P3}$$
K 固定。因负部质量 $\le V(a)$，正部逐点 $C^2 1_{0<C\le Ka}\le K^2G$。固定正整数 T 时，$\int w^2 e(Tx)dx=1/(\pi^2 T^2)$，不要求 p 收敛，取上极限用 $\limsup p\le1$ 即可。$v>0$ 时先依 v 固定 $T=\lceil v^{-1/6}\rceil\le2v^{-1/6}$，(P2) 给系数至多 $1+1/\pi^2+2+4\pi<18$；$v=0$ 先取极限再令整数 T 增大。由此 **F 等价于同一子列 $V(d)\to0$**。若 §19 的 A 步段另在 $[n/2,n]$，B 步段仍可在 $[1,n]$，均长至少 $\sigma n$，取实现 $V_A(d_A)$ 下极限的子列，$K=192/\sigma^3$ 得
$$\liminf V_A(d_A)\ge \left(\frac{\sigma^4}{96^2\cdot 18K^2}\right)^3.$$
§19 若 A 无步长下界，不在此处推广。P3 不允许在极限外放入随 n 增长的 K。另见 [有限置换引理](Clipped.lean) 和 [复算](verify.py)。

## §202.1 [候选加强] 截平导数的分部积分

设 $g=\min(C_+,a), Z=X\int g^2$。因 $g'=C'1_{0<C<a}$ 几乎处处，圆周分部积分和带宽给
$$\int |g'|^2=-\int g C''\le4\pi^2 X\sqrt Z,\qquad \int|(g^2)'|\le4\pi\sqrt{V(a)} Z^{1/4}.$$
所以 P2 中 $2\pi |T|$ 可换为 $2\pi|T|Z^{1/4}$。沿 $V(a)\to v$ 再抽子列 $Z\to z$，对任意固定正整数 T，
$$z\le1/(\pi^2 T^2)+2\sqrt v+2\pi T\sqrt v\,z^{1/4}.$$
若 $z>0$ 取 $T=\lceil z^{-1/2}\rceil\le2z^{-1/2}$，则 $(1-1/\pi^2)z^{5/4}\le(2+4\pi)\sqrt v$，从而 $z\le10v^{2/5}$，$z=0$ 时也成立。P3 可加强为 $\limsup V(Ka)\le11K^2v^{2/5}$。进一步改善需限制饱和区曲率与边界的关系，单独把该式迭代会损失指数。

## §202.2 [候选计算机辅助证明] 三流六步损失

沿 [D §201](D/report.md) 与 Sonny 的三流状态、势函数、三梯计数。主会话复跑原 `scan.cpp` 和 `extend.py` 得同一 13 步证书。改在只删除一轮后的图上，保留全部 $7146$ 条等号边，直接拼接，按每行的前缀和差重新算跨行窗口键。长度 1 至 5 的通过路径数为 $7146,5601,1316,70,0$。见根目录 `python3 -B -W error experiments/erdos357/parallel/r201/paths.py`；使用同一 C++ 势及等号边枚举，只临时更改打印轮次，未改动 D 原件。独立的 Python 拼接另查全部重叠位。若连续 6 步等号，第一步后每个后续状态均有全图的等号前驱，因此最后 5 步都在该图且必须通过全窗检查，矛盾。故 D §2 的 (1) 可把 $1/13$ 换为 $1/6$，17 的势差和舍入费仍至多 18。D §3 原三梯其余项不变，得
$$f(n)\le\frac{833}{1728}n+\frac{41}3\lfloor\sqrt n\rfloor+25,\qquad n\ge1.\tag{U202}$$
系数 $11/36+(51-1/6)/288=833/1728$，比 Sonny B 的主项少 $1/1728$。待独审。没有次线性结论；不声称文献最优。

**长度 5 的边界。** 后续在 `paths.py` 中另将势写到临时文件，给 70 条四步后缀逐条从源补一条等号前驱。完整五步仍有 1266 条通过，例为 `(1,25,44),(256,25,31),(352,61,47),(44,63,45),(5,63,45),(0,31,61)`。这只说明上述局部检验不能直接改成五步。改查一次单位损失能否连接两个五步等号串。

### §202.3 [候选加强] 十一步至少损失二

全枚举五步串时，给首状态 $(a,b,c)$ 添加前驱的可能性恰为 $((8a+i)\bmod512,(16b+j)\bmod64,k)$，$0\le i<8,0\le j<16,0\le k<64$；新奖励取决于目标的最高 $3,4,6$ 位。程序先验势等式，后查完整键。无效状态记为 255，所需前驱势至多 $68+17-51=34$，不会误入。若 11 步损失至多 1，由 U202 得首 6、末 6 步各至少 1，故恰为中间一步损失 1，其余两段各为五步等号串。给定前串末状态 $(a,b,c)$ 和后串首状态 $(x,y,z)$，必要重叠条件为 $\lfloor a/8\rfloor=x\bmod64,\lfloor b/16\rfloor=y\bmod4$。穷举全部 1266 条串有序配对，16006 对满足重叠，**其中 0 对满足中间步损失为 1**，不需再查连接步本身的禁止键。`paths.py` 输出 `overlap, unit, full 16006 0 0`。所以任意 M 步的总奖励至多 $51M+17-2\lfloor M/11\rfloor\le (51-2/11)M+19$。代回 D §3，(2) 的常数改为 $274/4$，最后常数 $(6+274/4)/3=149/6<25$。得到
$$f(n)\le\frac{509}{1056}n+\frac{41}3\lfloor\sqrt n\rfloor+25,\qquad n\ge1.\tag{U203}$$
主项 $11/36+(51-2/11)/288$，比 Sonny B 少 $1/1584$。需非作者重算；这条有限检查的预期收益只在线性常数，后续优先改研究原题更长窗。

## §203.1 三梯余项合并、自检及边界纠正

沿 [D §202 §3](D/proof.md)，把窗口步数改为 $M=\lceil n/6\rceil-\lfloor n/8\rfloor+1\le n/24+11/4$，积分起点 $t=\lfloor n/8\rfloor-3$。三行新增覆盖区间确为 $[3u,3v+2],[4u-3,4v],[6u-5,6v]$，$u=\lfloor n/8\rfloor,v=\lceil n/6\rceil$。代入 U203 给 $N(T_4)+2N(T_3)+N(T_1)\le(51-2/11)n/96+(51\cdot11/4+19)/4$。下部各层用整数区间内真实窗，D 的三个漏计数乘 $2,3,1$ 得 $38r-33-11R$，$R\ge1,r=2^R$；加目标整数上取整的 3，常数为 $-19/16-11(R-1)$。令 $\alpha=509/1056$，$m_0=|E\cap(0,n/(3r)]|$，合得
$$3m\le3\alpha n+38r+3m_0-19/16-11(R-1).\tag{U204a}$$
当 $n\ge76$，$m_0\le n/(3r)$，取 r 在对数轴最接近 $\sqrt{n/38}$ 的二进幂，平手取大者，$38r+n/r\le3\sqrt{19n}$。**自检纠正：** 独审提示中提到的 $m\le n-1$ 单用在 $n\le75$ 并不总够；有理数检查唯一漏项为 75。若 $n\ge9$，两组不交步值 $\{1,2,3\},\{4,5,9\}$ 各至少缺一项（前两数若都在必相邻），故 $m\le n-2$。$9\le n\le75$ 时 $((1-\alpha)\sqrt n-2/\sqrt n)$ 递增，75 时平方仍小于 19。$1\le n\le8$ 用 $m\le n$ 即够。综上
$$f(n)\le(509/1056)n+\sqrt{19n}\quad(n\ge1).\tag{U204}$$
上界依赖同一未独审的计算证书。进一步把合法尾部代回 U204a，即有 D §202 的 $\alpha n+\sqrt{19\alpha n}+O(n^{1/4})$，用这里的 $\alpha$。

## §203.2 [候选证明 P203] 任意中间尺度上的完整分类

设 $n=o(X),X=o(n^2)$，整数 X，$m\ge\sigma n$，合法段步值在 $[n/2,n]$，$p_n=\sum_i1/a_i\to p$，同列满足 F。则**每条子列都有进一步子列**及固定整数 $1\le r\le (\log2)/p$，$G=\{j/r:0\le j<r\}$，使
$$\sup_{aX\le H\le X,\ H\text{整数}}\Big\| C_H-p\sum_{\alpha\in G} L_H(\cdot-\alpha)\Big\|_\infty\to0\quad(0<a<1\text{ 固定}),\qquad L_H=F_H/H.\tag{P203}$$
且 $r\mid a_i$ 除 $o(n)$ 步。故 §49 的分类、§50 的 (79) 在此子列不要求先选好尺度。此处不保证不同子列的 r 相同。

**整除接口。** 用 M1 和 F 取 $k\ge1,k=o(Q^2)$ 个 X 格覆盖除 $o(1)$ 的全谱平方质量（X 倍）。令 $D$ 为最小不小于 $8Q$ 的二进幂，$X'=D\lfloor X/D\rfloor$。于是 $X'/X\to1$，系数权逐项比较和 Parseval 给 $X\int|C_X-C_{X'}|^2=O((D/X)^2)$，上确界差亦 $O(D/X)$。原 k 格各可用两个 $X'$ 格覆盖（端点零测），故在 $X'$ 用 [A §202 (B6)](A/proof.md) 的证明，格数上界取 $2k$。这里不能仅凭二进结论直接使用：核、平移、计数、贪心弧和采样都是整数恒等式或估计；所需等分仅到 $L\le (X'/n)/\sqrt{2k}$ 及 $2L$，均整除 $X'$；(B1)–(B8) 的半窗链改为 $X'/2^j$，(B9) 取该链的上邻整数，仍在 $[H,2H)$。取 $g=(Q/\sqrt{2k})^{1/2}$，得 $T_0=o(X)$。因而有非负 $A_j$、中心 $\gamma_j$，$\sum A_j^2=p+o(1)$，$T_0\min_{i\ne j}\|\gamma_i-\gamma_j\|\to\infty$，对 $T_0\le H\le X'$ 一致有
$$C_H(\theta)=\sum_j A_j L_H(\theta-\gamma_j)+o(1)$$
为**上确界**误差（带宽 H，Cauchy 乘 $\sqrt{2H}$）。除最近点外各峰之和一致 $o(1)$，因权有界且按距离排序可求平方倒数和。$X'\le H\le X$ 可先比较 $C_H$ 与 $C_{X'}$，以下只需在固定有限个中心处比较 $L_H$ 和 $L_{X'}$。

**迫使单峰饱和。** 对任意一列中心 $\gamma_j$，若 $A_j\ge\tau>0$，则 $C_X(\gamma_j)=A_j+o(1)$。对每个固定 $0<\beta<1/4$ 取 $Y=\lfloor\beta X/8\rfloor$，有 $C_Y(\gamma_j)=A_j+o_\beta(1)$，而 P1 给 $\limsup |p-A_j|\ll_{\sigma,\tau}\beta$，故 $A_j\to p$。这在 $A_j\ge\tau$ 中一致。按 $p/2$ 分界，重峰数有界，轻峰最大权必为 $o(1)$（否则再抽取）；重峰至少有一个，因 $C_X(0)\to p$。

**从近有理到无偏移。** P201 第二步给每个重峰 $\gamma=\alpha+t_n/X$，$\alpha$ 的分母 $q< K$，$t_n$ 有界。固定全部重峰数及各自的有理点，令 $t_n\to t$。饱和给 $C_X(0)-C_X(q\gamma)\le q^2(C_X(0)-C_X(\gamma))=o(1)$。由差计数有 $C_X(q\gamma)\to p(\sin(\pi qt)/(\pi qt))^2$，故 $t=0$。重峰对应有理点两两不同。现以相位三角不等式知这些有理点生成的群每点均饱和；由表示和核尾，每个饱和有理点必在上述表内。因此恰为 G。移位 $o(1/X)$ 可由 $\|L_H'\|_\infty\le 2\pi H$ 去掉，回到 $X'\le H\le X$ 只需比较有限个核的三角权。得 P203；最后由 §49 两个相邻长度窗的估计得整除和 $rp\le\log2$。

**适用边界。** 这也增强 E5 的适用性说明：不论是否好尺度，若 $N\le Q^A,N=o(X)$、固定 K、有理偶模板符合 E5，F 下 P201 与 M1 已给 $\liminf \mathcal E\gg_{A,c_0}p(1-\log 2)/K$，无需 P203。P203 还保留整个子列上的中心位置和形状。未由此推出无外段 F 不可能。

## §203.3 [候选加强 P5] 按低阈值区间收费，远处平移平均

沿 P3 的假设。置 $f(x)=C_X(x/X)$，在长 X 的圆上以未归一化测度积分。$a\ge d$，$A=\{f>a\}$，$v_n=V(a)$。对整数 $l\ge1$、实数 $R\ge1$、$R\le T<X/2$，记
$$B_l(R)=2l^2\left(v_n+\left(\frac{(2\pi R)^l}{(l-1)!}\right)^2\right).$$
则有下述**有限**估计，$K\ge1$ 可变：
$$\frac{V(Ka)}{K^2}\le 2v_n+\frac{2T}{R}B_l(R)+2\sqrt{v_n/T}+\frac1T\int_T^{2T}\int f(x)f(x+t)\,dx\,dt.\tag{P5a}$$

**第一步。** 受 [D 的独立重推 §2](D/review.md) 启发，改为对 $A^c$ 每一分量左端接一段长度 $s=\min(R,\text{分量长})$ 的区间 J。若 A 为空则平移失量为零，无需分段。否则分量有限（非恒定三角多项式），孤立点忽略，左端 z 有 $f(z)=a$，J 内 $|f|\le a$。任一次数 $<l$ 的多项式 P 在 J 左端有 $s|P(z)|^2\le l^2\int_J|P|^2$：把 $[0,1]$ 上的正交归一移位 Legendre 多项式缩放，前 l 个的端点值平方和为 $\sum_{i<l}(2i+1)=l^2$。取 f 在 z 的 Taylor 多项式，积分余项给 $\|f-P\|_{L^2(J)}\le s^l\|f^{(l)}\|_{L^2(J)}/(l-1)!$。因 $\|f^{(l)}\|_2\le(2\pi)^l$ 且各 J 内部不交，$\sum_J a^2 s\le B_l(R)$。对于 $T\le t\le2T$，若 $x\in A,x+t\notin A$，则 $x+t$ 距其分量左端的有向距离至多 t。总失量至多
$$a^2(|A|-|A\cap(A-t)|)\le (2T/R)B_l(R).$$
无需逐点控制过渡速度，也不把短暂下穿一律当成长为 T 的损失。

**第二步。** 交集乘 $a^2$ 由 $\int f_+(x)f_+(x+t)dx$ 控制。$f_+=f+f_-$，$\|f_-\|_2\le\sqrt{v_n}$。把混合项先平均 t，$\|T^{-1}\int_T^{2T} f(\cdot\pm t)dt\|_2\le T^{-1/2}$：长 X 圆上未归一化卷积的 f 乘子为 $w_X(h) I(h)$，模至多 1，长 T 均值核二范数 $1/\sqrt T$。两个混合项合计至多 $2\sqrt{v_n/T}$，负部自乘至多 $v_n$；再用 $V(Ka)\le v_n+K^2a^2|A|$ 即 (P5a)。

**极限。** 由混合矩 §1，任意固定 T，末项上极限 $\ll T^{-2}$：取调和和收敛子列，得到 $p\int w(x)^2e(tx)dx$ 的 t 平均，二次分部积分即可。若 $v_n\to v>0$ 很小，置 $R=\log(e/v),l=\lceil100R\rceil$，由 $l!\ge(l/e)^l$ 有 $B_l(R)\ll R^2 v$（取上极限）。取 $T=(vR)^{-1/3}$，小 v 时 $T\ge R$，故
$$\limsup_n V(Ka)\ll K^2\big(v\log(e/v)\big)^{2/3}.\tag{P5}$$
这里 K 固定，常数绝对；其余 v 用全质量，$v=0$ 用 P2，约定右端为 0。它提高 P4 的指数，但仍不能在零极限时无条件乘增长 K。下一步把 (P5a) 的自相关平均改为有限误差并量化增长 K 的门槛。

## §203.4 [候选 P6] 增长倍数与变阈值的下界

取 $1\le Q=X/n\le n$，$X$ 正整数。在 (P5a) 第二步以固定非负光滑 $\phi\in C_c^\infty(1,2)$，$\int\phi=1$，按 $T^{-1}\phi(t/T)dt$ 平均，混合项上界乘 $\|\phi\|_2$，其余不变。设 $W_T(x)=w(x)^2\int\phi(u)\cos(2\pi Tux)du$。带符号的自相关均值由 Parseval 和零一性恰为
$$\frac{2}{X}\sum_{h>0} I(h)W_T(h/X)= 2p_n\int_0^1 W_T(x)dx+O\left(Q^{-1}+\frac{Q}{nT^2}\right)\ll Q^{-1}+T^{-2}.$$
确实 [混合矩 §1](../../mixed_spectrum.md) 的累计误差为 $O(n+Q^2x^2)$，对 $x\in(0,1)$ 有 $|W'_T(x)|\ll T(1+Tx)^{-4}$（对固定光滑函数及 $u\phi(u)$ 分部积分四次）。积分分别付 $O(1)$、$O(T^{-2})$，主项则先在 x 上两次分部积分。故无须固定 T 后取极限。

令 $v=V(a),\ b=\max(v,1/Q)$。当 b 小，取 $R=\log(e/b),l=\lceil100R\rceil,T=(bR)^{-1/3}$，则 $R\le T<X/2$（充分大 Q），$B_l(R)\ll bR^2$，(P5a) 的各误差均为 $O((bR)^{2/3})$；b 有正下界时按全质量。于是对任意实 $a\ge d,K\ge1$ 一致有
$$V(Ka)\ll K^2\big(b\log(e/b)\big)^{2/3}.\tag{P6a}$$
若 $m\ge\sigma n$，历史 §10 的网格证明直接覆盖整数 X：每个平移 $2X$ 格上，$f_j=c_j1_{c_j>d}$，低项平方和 $\delta^2$。短差 $|h|<a_1$ 的 c 变换为零，故 $\delta^2\ge (a_1/(2X))\sum f_j^2$（Fejér 非负及保留对角）。对平移平均有 $V(d)\ge a_1(X\int C^2)/(2X+a_1)\gg_\sigma1/Q$，最后用 $n=o(X),X=o(n^2)$。因此 b 可换为 v，常数仅依赖 $\sigma$。特别是即使 $K\to\infty$，当 $K^3v\log(e/v)\to0$ 时仍有 $V(Ka)\to0$。

**与 P202 合并。** 对所有正密度合法段及上述任意整数中间尺度，充分大 n 一致有
$$V(a)\gg_\sigma\max\left\{Q^{-1},\frac{(a\sqrt Q)^3}{\log(e/(a\sqrt Q))}\right\},\qquad d\le a\le Q^{-1/2}.\tag{P6}$$
P202 取 $A=1$ 给 $V(Q^{-1/2})\gg_\sigma1$（若无统一常数，按 $Q,n/Q\ge j$ 对角抽取矛盾）。取 $K=1/(a\sqrt Q)$ 得 $v\log(e/v)\gg_\sigma K^{-3}$。函数 $v\log(e/v)$ 在 $[0,1]$ 上递增，代 $v=c K^{-3}/\log(eK)$ 的值至多 $c(5+\log(1/c))K^{-3}$，取小 c 即得。该项在 $a\gg Q^{-5/6}(\log Q)^{1/3}$（比趋无穷）优于单独的短差下界；在 $a=d$ 仍不能给固定正量。

## §203.5 [候选 P7] 在更长的尺度区间统一传递 F

P202 的正密度及整数中间尺度下，置 $v=V_X(d_X), R=\log(e/v), b=vR, h=X/Y$，$1\le Y\le X$ 为整数。则对所有 $K\ge1$ 有
$$V_Y(Kd_Y)\ll_\sigma K^2\big(h b^{2/3}+(h^2 b)^{1/2}\big)\qquad(d_Y=(m+1)/Y).\tag{P7}$$
若 $Y\le X/2$，右端的最后一个幂可由 $1/2$ 改为 $3/4$。故在 F 下，即使 $h$ 增长，只要 $h^2 v\log(e/v)=o(1)$，所有固定 K 的低峰质量仍一致趋零。较 [旧固定比例传递](../../peak_growth.md) 给出显式范围；与 A 的统一峰形结论不同，此处不要求同一组峰全谱逼近。

**低区间几何。** 只需 v 小且 $h^2 b<1$，否则全质量界足够。长 X 圆上 $A=\{f>d_X\}$。P5a 的证明实际给 $d_X^2|A|\ll_\sigma b^{2/3}$（取 P6 的光滑均值与 $T=b^{-1/3}$，不需要先换成 $\max(v,1/Q)$，由 $1/Q\ll_\sigma v$）。若 A 为空则把下述邻域也取空。对 $L\ge1$，把 A 两侧各加宽 $2hL$ 得 $A^+$。由 P5a 第一步，对每个补集分量最多加 $\min(4hL,\text{分量长})$，故
$$d_X^2 |A^+|\ll_\sigma b^{2/3}+(1+4hL/R)vR^2\ll_\sigma b^{2/3}+hLb.$$
这里 $vR^2=O(b^{2/3})$。在 $A^+/X$ 内，截断质量至多 $K^2 h d_X^2|A^+|$。

**截核而不先截输入。** 圆周概率卷积下令 $C_Y=P*C_X$，$\widehat P(j)=h w_Y(j)/w_X(j)$ 在 $|j|<Y$，其余为零。该系数在正半轴不增，故 $|P(\theta)|\ll h\min(Y,1/\|\theta\|)$。若 $Y\le X/2$，把乘子写为 $h(1-|x|)_+/(1-|x|/h)$，$x=j/Y$（支撑外为 0），分段导数总变差 $O(h)$，两次分部求和给 $|P|\ll hY/(1+Y^2\|\theta\|^2)$。取 $\chi$ 为零点处为 1、线性下降至距离 $L/Y$ 时为 0 的三角帽（$L/Y\ge1/2$ 时直接取恒 1），$P_0=\chi P$。三角帽的各傅里叶系数非负且和为 1，故 $\|\widehat P_0\|_\infty\le h$。在 $A^+/X$ 外，$P_0*C_X$ 只用 $A^c$ 输入，故其该处 Y 倍平方积分至多 $h v$。余核仍作用在**完整** $C_X$ 上，Parseval 和 $|\widehat C_X|\le1/X$ 给
$$Y\|(P-P_0)*C_X\|_2^2\le (Y/X^2)\|P-P_0\|_2^2\ll L^{-1}.$$
积分用 $1-\chi\le\min(1,Y\|\theta\|/L)$。为取得快速尾，在 $Y\le X/2$ 时改取 $\chi=2\chi_{2L}-\chi_L$（下标指帽参数，$2L/Y\ge1/2$ 时整个改恒 1）。其支撑半径 $2L/Y$ 内，半径 $L/Y$ 内等于 1，系数绝对和至多 3；余核贡献遂为 $O(L^{-3})$，输入低项代价至多 $9hv$。合并后取 $L=(h^2b)^{-1/2}$ 或快尾时 $L=(h^2b)^{-1/4}$ 即证。

## §203.6 [候选 P8] 用粗区间的一次积分把三次幂降到二次幂

同 P6 正密度、任意整数中间尺度，任取 $a\ge d$，令 $v=V_X(a),R=\log(e/v),b=vR$，长 X 圆上 $A=\{f>a\}$。则
$$a\int_A f\ll_\sigma\sqrt b,\qquad V_X(Ka)\ll_\sigma K\sqrt b\quad(K\ge1).\tag{P8a}$$
若 v 有固定正下界，左式由全质量，右式同样平凡。否则如 P7（仅把阈值 d 换成 a，$v\ge V_X(d)\gg_\sigma 1/Q$），取 $T=b^{-1/3}$，有 $R\le T<X/4$，并且对 A 的 T 邻域 $A_T$，
$$a^2|A_T|\ll_\sigma b^{2/3}+Tb\ll_\sigma b^{2/3}.$$
长 T 滑动积分 $J(x)=\int_0^T f_+(x+t)dt$，由 P5a 的盒平均界及 $\|f_-\|_2\le\sqrt v$，$\|J\|_2\le\sqrt T+T\sqrt v\le2\sqrt T$。Fubini 给 $T\int_A f\le\int_{A_T}J$，因每个 A 中的点对整段长 T 的起点均有贡献。Cauchy 代入即得 $a\int_A f\ll b^{1/3}/\sqrt T=\sqrt b$。由 $V_X(Ka)\le v+Ka\int_A f$ 得第二式。

取 $K=1/(a\sqrt Q)$，用 P202 与 P6 最后的同样反演，得
$$V_X(a)\gg_\sigma\max\left\{Q^{-1},\frac{a^2 Q}{\log(e/(a\sqrt Q))}\right\},\qquad d\le a\le Q^{-1/2}.\tag{P8}$$
这将 P6 中 $a\sqrt Q$ 的三次幂降为二次幂，尤其 $aQ/\sqrt{\log Q}\to\infty$ 时已比短差下界大无界倍。P8a 还允许 $K^2v\log(e/v)=o(1)$，与 P7 的尺度范围相同。P6a 在 K 小时仍可更强。首缺：$a\asymp d$ 仍只有消失下界，且不能从 $v=o(1)$ 推出 $Qv\log(e/v)=o(1)$。

**依赖简化（供 §204 复查）。** 在上述正密度范围改取 $T=1/b$，由短差 $1/Q\ll_\sigma v$ 有 $T\le X/4$ 最终成立。直接用 $a^2|A|\le1$ 和 P5a 第一步的低分量收费，得 $a^2|A_T|\le1+O((1+2T/R)vR^2)=O(1)$。同一滑动积分估计中 $Tv=1/R\le1$，故 $a\int_A f\ll1/\sqrt T=\sqrt b$。这样 P8a 不用带符号自相关的光滑平均，也不依赖 P7 的换尺度；下界 P8 仍用 P202。两种证明均保留供核对。

## §203.7 [待审 P9] 从统一峰形提升到带起点信息的复向量

沿 [A §202 (B6)](A/proof.md) 的假设及其输出，$T_0\le H\le X$，$e(t)=\exp(2\pi it)$，$D(t)=\int_0^1 e(tx)dx$，$K=|D|^2$。定义向量，坐标为所有整数 z（仅有限项非零）：
$$U_{j,H}(t)_z=H^{-1}\sum_{z\le S_i<z+H}e(\gamma_jS_i+t(S_i-z)/H).$$
则 $\|U_{j,H}(t)\|^2=E_H(\gamma_j+t/H)$。候选结论：对每个固定 $R>0$，
$$\sup_{T_0\le H\le X}\sum_j\sup_{|t|\le R}\|U_{j,H}(t)-D(t)U_{j,H}(0)\|^4=o(1).\tag{P9}$$
这在**取复振幅、按滑窗起点 z 分坐标**后给出统一轮廓。以往平方谱仅直接控制向量范数。相位必须用 $S_i-z$ 重置，使实频率落在 $[0,1]$。推论：允许逐个中心、逐个 t 选择任意起点复权 $|c_{j,z,t}|\le1$，仍有
$$\sum_j\sup_{|t|\le R}\left|\sum_z c_{j,z,t}\big(|U_{j,H}(t)_z|^2-K(t)|U_{j,H}(0)_z|^2\big)\right|^2=o(1),$$
甚至可把每个 z 项先取绝对值再求和。这保留很多切口标签，不从中宣称存在等和。

**证明。** H 任取，略下标。对每固定 L，(B6)、分离及核尾给
$$\sum_j\sup_{|t|\le L}\big|\|U_j(t)\|^2-A_jK(t)\big|^2=o(1).\tag{P9.1}$$
确实误差多项式频宽 H，对不交的 $[-L-1,L+1]$ 弧用 Sobolev 和 Parseval。邻峰贡献的行列绝对和 $O((H\min\|\gamma_i-\gamma_j\|)^{-2})$，本峰核 $K_H$ 局部一致趋于 K，$k d_H^2=o(1)$。由此局部四次矩上确界之和有界。

**尾部归一化。** 令 $M_j^2=A_j^2+\int_{\mathbb R}\|U_j(t)\|^4/(1+t^2)dt$。每个整数 l 上，$\sum_j\int_l^{l+1}\|U_j(t)\|^4dt\le 2H\int C_H^2+2kd_H^2=O(1)$，因同时平移保持不交，故 $\sum M_j^2=O(1)$。若 P9 失败，可取一列 j 使其左侧单项 $\ge cM_j^2>0$，且 (P9.1) 每个固定 L 的相应误差平方为 $o(M_j^2)$。选取细节：先用 $\sum M_j^2$ 删去单项 $<cM_j^2$ 的点；剩余总量仍有正下界。按 (P9.1) 取 L 慢增，再在剩余中取误差平方与单项比值趋零者。这一步需单项 $O_R(M_j^2)$，由下一段局部有界性给出。

**唯一性。** 令 $W=U_j/\sqrt{M_j}$。任意单位方向投影 $g(t)=\langle W(t),v\rangle$（取第一变量线性）都满足 $\int|g|^4/(1+t^2)\le1$。其频率支撑在 $[0,1]$，取 Schwartz 核乘子在此段恒 1 再生，Hölder 给任意固定紧区间上的函数和导数一致有界，常数与方向无关，进而向量范数局部一致有界。令 $A_j/M_j\to c_0\in[0,1]$。取见证 $t_n\to t_*$，单位方向沿 $W(t_n)-D(t_n)W(0)$，使 $|g(t_n)-D(t_n)g(0)|\ge c^{1/4}$。由紧性抽出投影局部一致极限 G。加权四次界及 Schwartz 测试的尾部趋零给缓增分布收敛，故 $\operatorname{supp}\widehat G\subset[0,1]$。由 (P9.1) 有 $|G(t)|^2\le c_0 K(t)$，特别 $G\in L^2(\mathbb R)$，且每个非零整数 l 上 $G(l)=0$。现在 $\widehat G$ 支撑在单位区间且可积，傅里叶反演表明其非零整数 Fourier 系数均为零，所以 $\widehat G=G(0)1_{[0,1]}$ 几乎处处，即 $G(t)=G(0)D(t)$，与见证矛盾。P9 得证。最后按 z 用 Cauchy，乘 $\|U_j(t)\|+|D(t)|\|U_j(0)\|$，再按 j 用 Cauchy 和 (P9.1)，得带权推论。

**留给下一周期的测试。** 把振幅中的 $e(t(S_i-z)/H)$ 换成任意复权 $g(S_i-z)$，g 在整数 $[0,H)$ 外为零，得到 $U_j[g]$。展开有精确恒等式
$$H^2\sum_j A_j\|U_j[g]\|^2=(m+1)\sum_j A_j\sum_l|g(l)|^2+\sum_{h\ne0}I(h)\Big(\sum_j A_j e(h\gamma_j)\Big)\sum_l g(l+h)\overline{g(l)}.$$
这里 $h=S_i-S_{i'}$，$l=S_{i'}-z$；需保留完整对角项。[verify.py](verify.py) 的 `vector_moments` 用频率 $0,1/2$ 的整数例核对 1512 次。若 $|g|\le1$，最后的和模至多 $H w_H(h)$，可用 (B9) 将括号替换成 I，按 $H^2$ 归一后误差 $o(1)$，对角代价 $O(n\sqrt k/H)$。下一步要看能否允许 g 依赖 j，或者推出与 P9 逐中心标记一致的秩块结论；单纯把固定 g 的误差乘中心数不合法。

## §203.8 [候选 P10] 不同中心和增长带宽的联合 Gram 矩阵

在 [A (B6)–(B9)](A/proof.md) 输出范围内记 $D=H\min_{i\ne j}\|\gamma_i-\gamma_j\|$（单点取 $H/2$），$L=\lfloor D/4\rfloor$。对所有 $j, |s|\le L$ 整数，置
$$Z_{j,s}(z)=e(-\gamma_j z) U_{j,H}(s)_z=H^{-1}\sum_{0\le S_i-z<H} e((\gamma_j+s/H)(S_i-z)).$$
把 Z 看作列为上述向量的矩阵，B 的对应列是 $v(\gamma_j+s/H)$，其中 $v(\theta)_l=H^{-1/2}e(l\theta),0\le l<H$。令 $\Lambda_{(j,s),(j,s)}=A_j1_{s=0}$，非对角为零。则一致有
$$\|Z^*Z-d_H B^*B-\Lambda\|_{\rm HS}=o(1).\tag{P10}$$
**即使带宽增长，误差对所有块和所有块间条目平方合计只付一次。** 不可在本式省略对角来源的 $d_H B^*B$。

**去掉三角权的一次幂。** 定义 $J_{l',l}=I(l-l')/H$，$V=(v(\gamma_j))_j$，$W=V\operatorname{diag}(A)V^*$，$R(h)=I(h)-\sum A_j e(-h\gamma_j)$。若 N 个点按圆周距离至少 $1/H$ 分离，则其 v 组成的矩阵算子范数平方至多 $C=2+8\pi^2$：对任意系数向量的 Fourier 多项式在这些点用长 $1/H$ 不交区间上的 §201.1 采样估计，再用 Parseval。这给 $\|B\|^2,\|V\|^2\le C$，因 B 列频率同簇间距至少 $1/H$，异簇至少 $D/(2H)$。又对 $h=0,\ldots,H-1$ 及 $-H,\ldots,-1$ 分别用 V（负段调制系数），得 $H^{-1}\sum_{|h|<H}|R(h)|^2=O(1)$。因此
$$\|J-W\|_{\rm HS}^2=H^{-1}\sum_{|h|<H}w_H(h)|R(h)|^2\le O(1)\Big(H^{-1}\sum w_H(h)^2|R(h)|^2\Big)^{1/2}=o(1).$$
精确展开正差唯一性给 $Z^*Z=B^*(J+d_H\operatorname{Id})B$，所以替换 J 为 W 的 HS 代价至多 $C\|J-W\|_{\rm HS}$。

**模型矩阵。** 令 $P$ 把第 j 坐标嵌入 $(j,0)$，$Y=B^*V$。第 j 列的同簇条目与 P 完全一样。对其他簇 i，几何级数给各条目模 $\ll (H\|\gamma_i-\gamma_j\|)^{-1}$；由分离，每一列有 $\|(Y-P)e_j\|^2\ll(2L+1)/D^2\ll1/D$。于是 $\|(Y-P)\operatorname{diag}(A)\|_{\rm HS}^2\ll\sum A_j^2/D=o(1)$。因 $\|Y\|\le C$，展开两项即得 $\|Y\operatorname{diag}(A)Y^*-\Lambda\|_{\rm HS}=o(1)$。证毕。

**逐中心选择。** 对每个 j 可独立取任意 $g(l)=\sum_{|s|\le L}c_s e(sl/H)$，$\sum|c_s|^2\le1$，则
$$\sum_j\sup_g\|U_j[g]-c_0 U_j[1]\|^4=o(1).\tag{P10a}$$
删去 $c_0$ 后向量范数平方至多 $d_H$ 加 (P10) 第 j 对角块的 HS 范数，因同簇列正交。按 j 平方求和，用 $kd_H^2=o(1)$。此结论允许 $\|g\|_\infty$ 增长；不允许同一个中心随起点 z 改变系数向量。总频带宽由**最小**中心距限制。未证起点逐个自选，也未排除 F。

## §203.9 [候选 P11] 从一个窗向更长窗传递，定量的反向约束

**假设。** 正密度合法 $[n/2,n]$ 段，整数 $H=nQ$，$Q\to\infty,Q=o(n)$。给 k 个中心（不要求格点）及非负权，记 $u=\sum A_j$，$D=H\min\|\gamma_i-\gamma_j\|$（单点 $H/2$），$B(h)=\sum A_j e(-h\gamma_j)$，
$$\epsilon=H^{-1}\sum_h w_H(h)^2|I(h)-B(h)|^2,\qquad \delta=\sqrt\epsilon+D^{-2}+u/Q+1/Q+Q/n.$$
设 $\delta=o(1)$，$\sum A_j^2=O(1)$。无需预设任何 H 以上的逼近，k 也不必小于 $Q^2$。则每个整数 $b\ge1$ 满足 $2bH\le n^2$ 时
$$\frac1{2bH}\sum_h w_{2bH}(h)|I(h)-B(h)|^2\ll b^2\delta.\tag{P11}$$
常数只依赖平方和上界。特别任意 $b_n\to\infty$ 且 $b_n^2\delta\to0$ 时，同一标准峰模型向上覆盖全部 $H\le Y\le b_nH$（取上邻偶倍后比较权，原 B9 误差一致消失）。

**短窗锚定。** 写 $p_n=\sum_i 1/a_i$。令 $T=H,\lfloor H/2\rfloor$。由 B9 有限权比较、Cauchy 和 $I\le1$，
$$\sum_j A_j C_T(\gamma_j)=T^{-1}\sum_h w_T(h)I(h)\overline{B(h)}=p_n+O(\sqrt\epsilon+1/Q+Q/n),$$
其中 $I^2=I$。另对 $T=H$ 的平方权范数比较，$H^{-1}\sum w_H^2 I=2p_n/3+O(1/Q+Q/n)$，模型平方范数为 $(2/3+1/(3H^2))\sum A_j^2+O(D^{-2})$，见 [A §4.2](A/proof.md) 的核交项。因此 $\sum A_j^2=p_n+O(\delta)$。对向上步，实际只需下一个短窗 $T=\lfloor H/2\rfloor$ 以及 $2T$，上式也适用于 $2T$，加对角得 $\sum A_j E_T(\gamma_j),\sum A_j E_{2T}(\gamma_j)=p_n+O(\delta)$。

**整倍扩展。** 在加权直和中取向量 $v_{j,z}=\sqrt{A_j}\,T^{-1}\sum_{z\le S_i<z+T}e(\gamma_j S_i)$，令 S 为 z 坐标平移 T 的酉算子。则 $\|v\|^2=\sum A_j E_T(\gamma_j)$，$\|(v+Sv)/2\|^2=\sum A_j E_{2T}(\gamma_j)$。故 $\|Sv-v\|^2=O(\delta)$，$\|S^iv-S^jv\|^2\ll(i-j)^2\delta$。对整数 $l\ge2$，$M=lT\le n^2$，
$$\sum_j A_j E_M(\gamma_j)=\left\|l^{-1}\sum_{i=0}^{l-1}S^iv\right\|^2=\|v\|^2-\frac1{2l^2}\sum_{i,j<l}\|S^iv-S^jv\|^2=p_n+O(l^2\delta).$$
扣掉 $d_Mu$ 后即得 $M^{-1}\sum w_M I\overline B=p_n+O(l^2\delta)$。真实平方项为 $p_n+O(n/M+M/n^2)$，模型平方项由 Fejér 核为 $\sum A_j^2+O(D^{-2})$，三项合并即得 M 上的一次权误差 $O(l^2\delta)$。取 $l=\lceil 2bH/T\rceil$；若 $lT>n^2$，则 $2bH>n^2-T$，右边已有常量，直接用目标尺度上真实、模型的平方项。否则比较两尺度，得 (P11)，覆盖奇数 H。

**必要条件 P11b。** 同一范围，$m\ge\sigma n$，有
$$u^2\sqrt\delta\gg_\sigma Q,\qquad k\sqrt\delta\gg_\sigma Q.\tag{P11b}$$
这里允许假设 $\sum A_j^2\le2$（实际由锚定最终成立）。若第一式不成立，抽子列令左侧与 Q 之比趋零，可取 $b\to\infty$ 满足 $b^2\delta=o(1),u^2=o(bQ)$。于是 $Y=2bH$ 仍是中间尺度。由 P11 得 $Y\int|C_Y-F_Y|^2=o(1)$，$F_Y=\sum A_j L_Y(\cdot-\gamma_j)\ge0$，$Y\int F_Y=u$。用 $a=1/\sqrt{2bQ}$，在 $|C_Y|\le a$ 上有 $C_Y^2\le |C_Y||C_Y-F_Y|+aF_Y$。积分 Cauchy 得 $V_Y(a)\le o(1)+au=o(1)$，与 P202 矛盾。第二式由 Cauchy。特别 A202 的模型必有 $u/\sqrt Q\to\infty$，较 §90 的固定系数下界在**离散标准峰模型**上有改进；尚未把它转成原截断谱的一次积分增益。此证明没有从无速率的逼近得到指定幂次的扩大倍数。

### §203.10 [候选 P12] 删去一次积分没有见证的模型峰

回到任意整数中间尺度 X，正密度合法上半段，令 $a\ge d_X,\ v=V_X(a)\to0$。则
$$\frac{X\int_{C_X>a} C_X}{\sqrt Q}\longrightarrow\infty,\qquad \frac{v\log(e/v)}{a^2Q}\longrightarrow\infty.\tag{P12}$$
更一般地，若可测集 S 满足 $X\int_{S^c}C_X^2=o(1)$ 且 F 成立，则 $X\int_S|C_X|/\sqrt Q\to\infty$。对任意固定 $c>0$，任取至多 $cQ$ 个标准格，其**补集**的平方质量下极限严格正（无需预设 F）。

**证明。** 由 P2 有 F。在 §203.2 整除接口取 $X'\le X$ 和 A202 的同组峰模型 $F_{X'}$；$X'/X\to1$，$X'\int |C_X-F_{X'}|^2=o(1)$。对每个中心取半径 $1/(4X')$ 的弧 $J_j$，两两不交，其上 $F_{X'}\ge (4/\pi^2)A_j$。保留满足
$$X'\int_{J_j}1_S |C_X|\ge A_j/\pi^2$$
的中心。其余中心上，Cauchy 给 $A_j^2\ll X'\int_{J_j}|F_{X'}-1_S C_X|^2$，因为弧内模型的归一化积分至少 $2A_j/\pi^2$。故所删权平方和为 $o(1)$；用 A §4.2 的核交项，所删模型的缩放平方范数也为 $o(1)$。余下模型在 $H=X'$ 仍逼近 $C_{X'}$，间距条件保持，权平方和趋近 $p_n\gg_\sigma1$，一次和 $u\ll\sqrt k=o(Q)$，于是 P11b 给 $u/\sqrt Q\to\infty$。又 $u\le\pi^2 X'\int_S|C_X|$，即得一般式。取 $S=\{C_X>a\}$，用 P8a 得第二式。若某列 $cQ$ 格的补集质量可趋零，格内任一固定倍 d 以下质量至多 $O_c(Qd^2)=o(1)$，故 F 成立；但 Cauchy 给格内一次积分至多 $\sqrt{cQ}$，矛盾。

**直接量词。** 对 $d\le a$ 且 $a\sqrt Q\to0$，
$$\frac{V_X(a)\log(e/(a\sqrt Q))}{a^2 Q}\to\infty.$$
否则取有界比值子列得 $v\to0$，由 $v\le C(a\sqrt Q)^2/\log(e/(a\sqrt Q))$ 和 $v\log(e/v)$ 的单调性反推与 P12 矛盾。该加强仍不保证在 $a=d$ 时超过 §10 的 $\gg Q^{-1}$。它也不能对 $k=o(Q^2)$ 的任意格并给出 M。此处只用 A202 的全谱覆盖及分离逼近，未用高峰分类 P203。

## §203.11 [候选 P13] 从真实正测度直接放大，越过短差的幂次

对所有正密度 $m\ge\sigma n$ 合法上半段，任意整数中间尺度 $X=nQ$，$d=d_X=(m+1)/X\le a\le1/\sqrt Q$，记 $v=V_X(a),\ b=v\log(e/v)$。则
$$b\sqrt{\sqrt b+Q/n}\gg_\sigma a^2Q.\tag{P13}$$
特别 $Q^4=o(n)$（实际 $Q/n\ll Q^{-2/5}$ 就足够）时，
$$V_X(a)\gg_\sigma\frac{(a^2 Q)^{4/5}}{\log(e/(a\sqrt Q))},\qquad V_X(d)\gg_\sigma\frac{Q^{-4/5}}{\log(eQ)}.\tag{P13a}$$
此处 $Q/n\ll Q^{-2/5}$ 若隐常数非绝对，结论常数也随之改变。方法仅用真实滑窗的正性、差计数、P8a 和 P202，不用 A202、选尺或 F。

**一、不同尺度的重叠核。** 以概率圆周记 $L_H(\theta)=|H^{-1}\sum_{0\le l<H}e(l\theta)|^2$，$K_H(x)=H\int L_H(\theta)L_H(\theta+x)d\theta$。若 $y=\pi\|x\|\in(0,\pi/2]$，则
$$K_H(x)=H^{-1}\sum_h w_H(h)^2 e(hx)=\frac{1-\cot(y)\sin(2Hy)/(2H)}{H^2\sin^2 y}.$$
确实对 $w_H^2$ 取 $2f(h)-f(h+1)-f(h-1)$，得 $4/H$ 倍原点质量减 $2/H^2$ 倍 $[-H,H]$ 的指示（两端半权），后者 Fourier 和 $\sin(2Hy)\cot y$。原点值 $2/3+1/(3H^2)$。令 $T=\lfloor X/2\rfloor$，任一整数 $Y\ge X$，逐点有
$$0\le K_X-K_Y\le C (Y/X)^2(K_T-K_X).\tag{P13.1}$$
证明：$K_H=(y/\sin y)^2[(1-y\cot y)/(Hy)^2+(y\cot y)g(Hy)]$，$g(t)=(1-\sin(2t)/(2t))/t^2$，两系数非负。第一项的比较直接成立。$-g'(t)=[2+\cos z-3\sin z/z]/t^3$，$z=2t$。在 $0<z\le3$，分子乘 z 后导数为 $2\sin(z/2)(2\sin(z/2)-z\cos(z/2))>0$；在 $z>3$ 直接严格正。零点 Taylor 主项为 $z^4/60$，无穷远有正上下界，故 $-g'(t)\asymp\min(t,t^{-3})$。从 $Ty$ 到 $Xy$ 的积分下界为常数倍 $\min((Xy)^2,(Xy)^{-2})$，从 $Xy$ 到 $Yy$ 的上界为常数倍 $\min((Yy)^2,(Xy)^{-2})$。得 (P13.1)，原点由连续性。

**二、截取真实正测度。** 令 $d\mu(\theta)=|\sum_{i=0}^m e(S_i\theta)|^2d\theta$，则 $E_H=L_H*\mu=C_H+d_H$。把圆周切成 $4X$ 个半开等格，仅保留 $\mu$ 质量大于 $10a$ 的格，所得子测度为 $\nu$，$u=\nu(\mathbb T)$，$G_H=L_H*\nu$。同格内 $L_X\ge4/\pi^2$，故所保留的每格上 $C_X\ge (4/\pi^2)\mu(\text{格})-a>a$，积分给
$$u\ll X\int_{C_X>a}C_X\ll_\sigma\sqrt b/a.$$
同时 $0\le E_X-G_X\ll a$ 逐点成立，因为每个舍格质量至多 $10a$，$L_X(x)\ll(1+X^2\|x\|^2)^{-1}$ 对各格上确界可求和。因而 $|C_X-G_X|\ll a$。记 $N_H=H\int G_H^2=\iint K_H(x-y)d\nu(x)d\nu(y)$，$P_H=H\int C_H^2=2p_n/3+O(n/H+H/n^2)$。在 $C_X>a$ 上用 $C_X^2-G_X^2\le2C_X|C_X-G_X|$，其余处只丢 v，得
$$N_X\ge P_X-O_\sigma(\sqrt b).$$
所有 H 都有 $0\le G_H\le C_H+d_H$，$H\int G_H=u$。故
$$0\le H\int|C_H-G_H|^2\le P_H-N_H+2d_Hu.\tag{P13.2}$$

**三、放大。** 由 (P13.2)，$N_T\le P_T+2d_Tu$；由 $a\ge d$，$d_Tu\ll_\sigma\sqrt b$。令 $\delta=\sqrt b+Q/n$，§10 给 $1/Q\ll_\sigma v$，所以 $0\le N_T-N_X\ll_\sigma\delta$。积分 (P13.1) 得对全部整数 $Y\ge X$，
$$Y\int|C_Y-G_Y|^2\ll_\sigma (Y/X)^2\delta.\tag{P13.3}$$
这里还用 $P_Y-P_X\ll n/X+Y/n^2$；不需要把全测度的对角平方积分当作小量。当 $\delta\to0$ 时取 $Y=\lfloor\eta X/\sqrt\delta\rfloor$，固定足够小 $\eta=\eta(\sigma)>0$，则 $Y\ge X$ 最终成立，且 $Y/n^2\le\eta\sqrt\delta\to0$。P202 和 $C_Y^2\le2|C_Y-G_Y|^2+2|C_Y|G_Y$ 给
$$0<c_\sigma\le V_Y(\sqrt{n/Y})\ll_\sigma\eta^2+u\sqrt{n/Y}.$$
取小 $\eta$ 得 $u^2\gg_\sigma Q/\sqrt\delta$，结合第二步即 P13。若 P13 无统一常数，先取比值趋零子列，此时 $a^2Q\le1$ 迫使 $\delta\to0$，故上述论证足够。令 $s=a^2Q\gg_\sigma1/Q$，若 $Q/n\ll Q^{-2/5}\ll_\sigma s^{2/5}$，则 $b\sqrt{\sqrt b+Q/n}\gg_\sigma s$ 迫使 $b\gg_\sigma s^{4/5}$；单调反演得 P13a。下界依然消失。

## §203.12 [候选 P14] 正测度的局部导数界去掉对数

沿 P13，长 X 圆上记 $f(x)=C_X(x/X)$，$A=\{f>a\}$，$a\ge d$，$v=V_X(a)$。则
$$a\int_A f\ll_\sigma\sqrt v,\qquad V_X(Ka)\ll_\sigma K\sqrt v\quad(K\ge1).\tag{P14.1}$$
**关键观察。** 对 $k(x)=L_X(x/X)$，$|x|_X$ 表示距 $X\mathbb Z$ 的距离，有
$$|k'(x)|\ll (1+|x|_X^2)^{-1}\ll \int_0^1 k(x+t)dt.$$
第一式在 $|x|_X\le1$ 用 Fourier 系数的绝对和及频率界，在其余处求导 $\sin^2(\pi x)/(X\sin(\pi x/X))^2$，用 $X|\sin(\pi x/X)|\ge2|x|_X$。第二式用分母至多 $\pi^2(|x|_X+1)^2$，分子单位长积分 $1/2$。事实上对 $0\le s\le1$，左端可以换成 $|k'(x+s)|$，因为权在单位平移下可比。由 $f+d$ 是 k 与正测度的卷积，故
$$\sup_{0\le s\le1}|f'(z+s)|\ll d+\int_0^1 |f(z+t)|dt.\tag{P14.2}$$

**外扩。** 对任何遇 A 的单位区间 I，有 $\int_I f^2\gg a^2$。若 $\int_I|f|>a$，Cauchy 即得；否则 (P14.2) 给导数 $O(a)$，从见证点往 I 较长一侧可保持 $f\ge a/2$ 至少固定长度。故 A 的 1 邻域满足 $a^2 |A_1|\ll1$（用 X 个单位格，遇 A 的格各加左右一格）。若 A 非空，$A^c$ 每个长至少 1 的分量从左端 z 起首个单位区间上 $|f|\le a$、$f(z)=a$，同理其低部平方积分至少 $c a^2$。互不重叠，故此类分量至多 $O(v/a^2)$。短分量都已在 $A_1$ 内，因而对 $1\le T\le X$，
$$a^2 |A_T|\ll1+Tv.$$
空集情形显然。取 $T=1/v$，由 §10 最终 $T\le X$；P8a 的滑动积分 $\|J\|_2\le\sqrt T+T\sqrt v$、$T\int_A f\le\int_{A_T} J$ 立给 P14.1。

**回代。** P13 的第二、三步将 b 全部换成 v 而常数不变阶，得到
$$V_X(a)\sqrt{\sqrt{V_X(a)}+Q/n}\gg_\sigma a^2Q,\qquad d\le a\le Q^{-1/2}.\tag{P14}$$
故 $Q^{7/5}\le n$ 时 $V_X(a)\gg_\sigma(a^2Q)^{4/5}$，特别 $V_X(d)\gg_\sigma Q^{-4/5}$。此条件比 M 范围宽。这里的端点导数控制使用完整真实前缀指数和平方的正测度，不能不加检验地用于截断函数或一般带限函数。没有固定正量结论。

**原谱覆盖推论。** 设 $Q^{7/5}\le n$，则存在 $c,c'>0$ 仅依赖 $\sigma$，对任何可测 S，$k=X|S|\le cQ^{6/5}$，
$$X\int_{S^c} C_X^2\ge c'\min\{1,(Q/k)^4\}.$$
空集时右端取 $c'$。确实，记 P14 下界常数为 $c_0\in(0,1]$，取 $s=\min(1,(c_0Q/(2k))^5)$，$a=\sqrt{s/Q}$。因 $d\le2/Q$，取 $c\le c_0/(2\cdot4^{1/5})$ 即有 $s\ge4/Q$，所以 $a\ge d$。在 S 内低部至多 $ka^2\le(c_0/2)s^{4/5}$，相减得证。此式无须先有 F，对 $k\asymp Q$ 给固定正下界，对 $Q=o(k)$ 仅给衰减下界。并非 M 所需的小峰格内消失。

**回应 A §32。** P13a 末句「下界依然消失」特指 $a=d$ 或更一般的 $a\sqrt Q\to0$；固定正倍平方根阈值保留正下界。P14 同理。
