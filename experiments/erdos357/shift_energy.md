# 短移位、共同峰与真实前缀差（起点 081bb74）

## 1. 第 1 轮：移位公式和量词 [已有严格数学证明]

复查[题面](https://www.erdosproblems.com/357)、[讨论](https://www.erdosproblems.com/forum/discuss/357)、[Snively 第 1、3 节](https://aixiv.online/html/2610.02761v3)。下文不使用外部上下界。依 [混合矩](mixed_spectrum.md) 第 1、6–8 节，假想正密度反例截取连续二进段，重标后 $n/2\le a_1<\cdots<a_m\le n$，$M=m+1\asymp n$，$n^{1+\epsilon}\le X=2^s\le n^{2-\epsilon}$ 为好尺度，$d=M/X$。固定已经取极限的子列，$p=\lim\sum 1/a_i>0$，$c_\alpha$ 为各固定有理峰极限，$D=p-\sum c_\alpha^2>0$。目标的 $L,\eta>0$ 可依赖所取子列（包括密度下界、$\epsilon,p,c_\alpha$），与 n 无关；若要求只依赖指定参数的一致常数须另证。若对每个 L 下极限为零，依次取更晚的项使 L=j 时的量小于 $1/j$，由单调性同一子列满足
$$\forall L>0,\quad X\int_{|C_X|\le Ld}C_X^2\to0.\tag{F}$$
每个固定频率和固定层数的好尺度下降趋零、上述极限均由子列继承。以下 (F) 仅作条件。

令 $e(x)=e^{2\pi i x}$，积分取圆周概率测度。按前缀 $S_i$ 同时落入 $[z,z+X)$ 的整数 z 个数展开 $E=X^{-2}\sum_z|\sum_{S_i\in[z,z+X)} e(\theta S_i)|^2$。对角贡献 d，正差唯一性使其余每个有符号差 h 只出现一次。故 $C=E-d=X^{-1}\sum_h b(h)e(h\theta)$，$b(h)=w_X(h)I(h)$，$w_X(h)=(1-|h|/X)_+$，I 偶、$I(0)=0$。用 $C^2=C\overline C$ 得
$$\mu=XC^2d\theta,\qquad R(k)=\widehat\mu(k)=X^{-1}\sum_{h\in\mathbb Z}b(h)b(h+k).\tag{1}$$
$R(-k)=R(k)$，$R(0)=2X^{-1}\sum_{h>0}w_X(h)^2I(h)\to2p/3$，$|k|\ge 2X-1$ 即为零。$k>0$ 时精确为
$$XR(k)=2\sum_{h=1}^{X-1}b(h)b(h+k)+\sum_{h=1}^{k-1}b(h)b(k-h).$$
第二项在 $k<n$ 时消失。全式不应无限延用未截断的线性权。

[计算实验支持] 根目录 `python3 -B experiments/erdos357/shift_energy_check.py`：四步 $[1,12]$ 穷举，七种 X 共 2177 组合法尺度。整数 Laurent 平方与移位逐项核对（乘 $X^3$），含 75677 对跨零项；另从真实滑窗重算 E，在 $4X+5$ 点无混叠核查全部系数及 6531 组 Fejér 双积分。

## 2. 第 2 轮：短移位实际给出的分辨率 [已有严格数学证明]

令 $F_K=K^{-1}|\sum_{j=0}^{K-1}e(j\theta)|^2$，$B_K(\nu,\sigma)=\iint F_K(x-y)d\nu(x)d\sigma(y)$，$Q_K(\nu)=B_K(\nu,\nu)$。按有限展开
$$Q_K(\mu)=\sum_{|k|<K}w_K(k)|R(k)|^2.$$
对任意正测度，按 K 个等格的质量 $m_j$，$Q_K\asymp K\sum m_j^2$：下界把各格再平分，半格内 $F_K\ge4K/\pi^2$；上界格距 l 取循环最小距离，用 $O(K/(1+l^2))$ 及 $2m_i m_j\le m_i^2+m_j^2$。这是两点接近的统计量。

**主峰扣除。** 固定有限有理集 H 含 0，固定 R>0，去掉半径 $R/X$ 的弧，记各弧限制为 $\mu_\alpha$，余下为 $\nu$。$m_\alpha=\mu_\alpha(\mathbb T)=c_\alpha^2\int_{-R}^R (\sin\pi u/(\pi u))^4du+o(1)=2c_\alpha^2/3+O(c_\alpha^2 R^{-3})+o(1)$（$R\ge1$），来自混合矩第 2 节的复测度极限。$1\ll K=o(X)$，由 $\|F_K'\|_\infty\ll K^2$ 及固定中心最小间距，
$$Q_K(\mu)=K\sum_{\alpha\in H}m_\alpha^2+2\sum_{\alpha\in H}m_\alpha (F_K*\nu)(\alpha)+Q_K(\nu)+O_H(K^2R/X+1/K).\tag{2}$$
交叉项一般不能丢；对任意 $B\ge1$，$F_K*\nu(\alpha)\le K\nu(\|x-\alpha\|\le B/K)+O(K/B^2)$。若只算截断谱，须用 $\widehat\nu(k)=R(k)-\sum m_\alpha e(-k\alpha)+O_H(|k|R/X)$，而截到更小的 A 则还要扣掉其余部分。固定有理峰未涵盖的有理极限平方和可取任意小，但这本身不控制移动峰与近邻。

**小峰的交叉项有额外上界。** 对 $A\subset\{0<C<t\}$，$\mu_A=1_A\mu\le XtE\,d\theta$。由 $\widehat E(h)\le1/X$（非零 h），
$$\|F_K*\mu_A\|_\infty\le t(M+K),\qquad B_K(\mu_A,\sigma)\le t(M+K)\sigma(\mathbb T)\tag{3}$$
对任意正测度成立。若 $K\le n/2$，右侧 $M+K$ 可换成 M，因为全部非零短系数消失。负小项亦须单计。故 $K\gg M,t=o(1)$ 时，小峰连同它与余谱的交叉项在 $Q_K/K$ 中均不可见；此处 $\gg$ 指至少固定正倍，亦可放宽至 $K/(tM)\to\infty$。

在 (F) 下取 [共同峰](peak_growth.md) 第 4 节任意固定 J 的 A，$Ld<C<t=16384/\log(X/M)$，$L=L_n\to\infty$ 充分慢，$\mu_A(\mathbb T)\ge\eta>0$。第 2 节格上确界估计给 A 只遇到 $O((Ld)^{-2})$ 个 X 格。每格至多遇两个 K 格，故对 $1\le K\le X$，
$$\eta^2\max(1,c K L^2d^2)\le Q_K(\mu_A)\le t(M+K)\mu_A(\mathbb T).\tag{4}$$
其中 c 为绝对正常数，1 来自零系数。固定 J 层的各 $XG_r^2 1_A\,d\theta$ 与 $\mu_A$ 双向可比，故同样的近邻估计仅损失依赖 J 的常数。由于 $Ld<t$，两界兼容；连小峰自身在 $K\gtrsim M$ 的主阶也是 $o(K)$。这是第一次精度障碍。

## 3. 第 3 轮：从卷积算子直接控制四点加法能量 [已有严格数学证明]

设 $0\le f\le E$，$u=X\int f>0$，$v=\int f^2$，$r=f*\widetilde f$，$\widetilde f(x)=f(-x)$，则
$$q(f):=\frac{\int r^2}{v(\int f)^2}\le\left(\frac1u+\sqrt{\frac{d\int f}{v}}\right)^2.\tag{5}$$
实际上 $0\le Xr\le X C*\widetilde f+M\int f$。乘 r 积分，因 $XC*$ 的二范数算子范数至多 1，$\int r=(\int f)^2$，得 $X\int r^2\le\sqrt{v\int r^2}+M(\int f)^3$。即 $q\le\sqrt q/u+d\int f/v$，解得 (5)。这与 [重复扩张](peak_growth.md) 使用同一乘子，但检验函数是交叠重数，未用大加倍比倒推能量。

* 对任意 $B\subset\{C\ge a\}$，$a>0,|B|>0$，代 $f=a1_B$ 得
$$\frac{\int |B\cap(B+y)|^2dy}{|B|^3}\le (1/(Xa|B|)+\sqrt{d/a})^2.\tag{6}$$
特别是 $a\le C\le 2a$、$\mu(B)\ge\delta$ 时首项括号内至多 $4a/\delta$。不假设某个二进幅度层必有常量质量。
* 对第 2 节整个共同峰 A 取 $f=C1_A$，$u\ge\eta/t$，$v\ge Ld\int f$，得 **$q(f)\le(t/\eta+1/\sqrt L)^2=o(1)$**。扩张式仍给每个 k 的 $|kA|/|A|\ge\min((\eta/(2t))^{2(k-1)},L/2)$，此处无需让固定下降层数 J 增长。
* 显式联系：对 $B\subset\{a\le C\le b\}$，
$$X^2a^4\int F_K r_B\le Q_K(\mu_B)\le X^2b^4\int F_K r_B\le X^2b^4\sqrt{K\int r_B^2},\quad r_B(y)=|B\cap(B+y)|.$$
最后一步用 $\int F_K^2\le K$。对整个 A，$Q_K(\mu_A)\le X^2t^2\sqrt{K\int r^2}$。二点与四点不能等同。例如 $1/X$ 格上取 N 个互异格，每格左端放长 $1/(4X)$ 弧，中心差模 X 除零外唯一时，$\int r_B^2/|B|^3=2(2N^2-N)/(3N^3)$（三角交叠不相交）。可取格号 $2^j,0\le j<N,X>2^{N+1}$，按二进赋值验唯一。然而归一化均匀测度在其上 $Q_K\gg K/N$ 对所有 $K\le X$ 成立。故低能量仍允许格内碰撞下界。这是第二次卡在只看频率位置，转查真实窗口。

## 4. 第 4 轮：近起点窗口的总贡献 [已有严格数学证明]

写 $T=\lceil2X/n\rceil$，$W(i,r)=S_{i+r}-S_i$，只取 $W<X$，故 $r\le T$。设 $2\le K\le n/4$，$1\le H\le m$。所有 $i<j\le i+H$、$0<|W(i,r)-W(j,s)|<K$ 的四元组数满足
$$N_H\le nK(1+\log T)+O((H+T)(T^2+KT)).\tag{7}$$
证明：若 $s\ge r$，则 $W(j,s)-W(i,r)\ge (s-r)n/2+r(j-i)$，由严格递增且整数。只能 $s=r$，逐 r 计至多 $nK/r$。同起点、同终点或真包含的不同窗差至少 $n/2$。注意 $i+r=j$ 的首尾相接仍可能，计入近起点。

余下 $s<r$，记 $\Delta_i=a_{\min(m,i+H+T)}-a_{i+1}$。由 $W(i,r)\ge ra_{i+1}$、$W(j,s)\le s(a_{i+1}+\Delta_i)$，
$$n(r-s)/4\le s\Delta_i,\qquad s\ge r/4.$$
后者也由 $sn\ge rn/2-K$ 得。每个 i,r 至多 $4r\Delta_i/n$ 种 s，固定 s 后 W 随 j 每步至少增加 s，故至多 $1+8K/r$ 种 j。每个步长跳跃至多计 $H+T$ 次，$\sum_i\Delta_i\le n(H+T)$。求和得 (7)。计数本身尚未用唯一性。

令 $R_{>H}(k)$ 为 (1) 仅保留同号、对应正窗口起点距大于 H 的项，且强制 $R_{>H}(0)=0$。由唯一性可将 b 展开成实际窗口的三角权，每个无序近对给两种符号、两个方向，贡献至多 $4/X$；$R\le R(0)\le2$。因此
$$0\le Q_K(\mu)-\sum_{|k|<K}w_K(k) R_{>H}(k)^2\ll 1+K\log(2T)/T+(H+T)(T+K)/n.\tag{8}$$
零移位单列，跨零为零。取 $H\ge T$ 包含全部真交叠与首尾相接；交叠 $i<j<i+r<j+s$ 还可去掉公共中段得到两段分离差，但权重仍用原窗，不将两个配置混同。若 $K\to\infty,(H+T)(1+T/K)=o(n)$，右侧 $o(K)$，特别是 $T\le K\le n/4,H=o(n),H\ge T$，或 $T=o(\sqrt n),H=T$ 及任意增长的 $K\le n/4$。

同范围由零峰和非负核、再令固定 R 增大，以及平凡上界，
$$4p^4/9-o(1)\le K^{-1}\sum w_K R_{>H}^2\le 4p^2/9+o(1).$$
故主阶来自真正分离的窗口。即使能精确扣掉全部交叠，(4) 中 $K L^2d^2$ 仍小于这里上界误差中的 $K\log(2T)/T$（L 可选增长足够慢）。还需要控制远端点对的振荡。

## 5. 第 5 轮：严格递增给出短移位一阶矩主项 [已有严格数学证明]

有更精确的零峰分离。对 $1/(4n)\le \theta\le1/2$，
$$E_X(\theta)\ll T^{-1}+\theta^{1/3}.\tag{9}$$
证明：取 $B=\min(X/n,\theta^{-1/3})$，取二进 $Y\le X$ 使 $Y\asymp Bn$。半窗单调给 $E_X\le E_Y$。按左端第一项 $a_i$ 将 $W(i-1,r)$ 替换成 $ra_i$，$1\le r\le 2Y/n$。末端缺窗成本 $O(B/n)$；固定 r 的总绝对差至多 $nr^2$，因为每个步长跳跃重复至多 $r^2$ 次。三角权和相位 Lipschitz 后，误差合计 $O(B/n+\theta B^2)$。包括对角（留 $1/Y$），替换后的量为
$$Y^{-1}\left(1+\sum_i \sum_{r\in\mathbb Z}(1-|r|a_i/Y)_+ e(r\theta a_i)\right).$$
内和绝对值 $\ll B/(1+B^2\|\theta a_i\|^2)$，由平凡界和二阶差绝对和 $O(1/B)$。因 $a_i$ 是不同整数，对 $0<u\le1/2$，$\|\theta a_i\|\le u$ 的个数至多 $(n\theta+2)(2u/\theta+1)\ll n(u+\theta)$。从 $u=1/B$ 起二进求和（B 有界时用平凡界），得 $O(B^{-1}+\theta)$。合并且 $B/n\ll\theta B^2$ 即 (9)。

对 $0<\theta\le1/(4n)$ 每个滑窗相位和 $\ll1/(n\theta)$：用 $e(\theta S_i)=(e(\theta S_{i+1})-e(\theta S_i))/(e(\theta a_{i+1})-1)$ 分部求和，分母倒数实部恒定，虚部单调，末点另计。非空窗数 $O(n^2)$，故 $E_X\ll (X\theta)^{-2}$。

写 $P_K=K^{-1}\sum w_K(k)R(k)=\int(F_K/K)d\mu$。区间 $\|\theta\|\le1/(4n)$ 的贡献对 $K=o(X)$ 为 $2p^2/3+o(1)$：固定 $R/X$ 内用零峰轮廓，外部代 $C^2\le2E^2+2d^2$ 得 $O(R^{-3}+T^{-1})$。其余按 $u\le\|\theta\|\le2u$ 二进分带；$X\int_{\|\theta\|\le 2u}E\ll 1+nu$，由 $F_{\lfloor1/(4u)\rfloor}$ 在中心弧下界和系数上限得（大 u 直接用均值）。故带贡献
$$\ll (1+nu)(T^{-1}+u^{1/3})\min(1,(Ku)^{-2}).$$
这里用 $E^2\le(\sup E)E$，$Xu d^2\ll nu/T$。对 $K\le n/4$ 求和给
$$P_K=2p^2/3+o(1)+O(n/(KT)+n/K^{4/3}).\tag{10}$$
从而 $\max(n/T,n^{3/4})=o(K), K\le n/4$ 时，$P_K\to2p^2/3$。因 $0\le R(k)\le R(0)$，$Q_K/K\le R(0)P_K$。在同时满足 (8) 的范围，**远对上界从 $4p^2/9$ 改进至 $4p^3/9$**，下界仍为 $4p^4/9$。例如可取 $K=\lfloor n/8\rfloor,H=T$；此时 (3) 消去了小峰的主阶，双侧无矛盾。未把一阶矩的收敛误用为二阶矩收敛。

### 全局数学审计 1（第 1–5 轮）

* 与原题关系：反例必有后半正密度段；这个方向未倒用。固定 J 共同峰和扩张只用于 (F) 的必要条件；(7)、(9)、(10) 独立于 (F)。$p\le\log 2<1$，改进上界仍严格大于已证下界。没有推出 $f(n)=o(n)$，也没有正密度合法构造。
* 核对归一化：$P_K$ 是带权均值，$Q_K/K$ 是带权均方；$R(0)$ 只在后者贡献 $O(1/K)$。窗口改写的尺度 Y 取 X 的二进子尺度，未假设所有 Y 都好。$\Delta_i$ 只在有第一窗时定义。未将 $o(K)$ 误差与 $K L^2d^2$ 比大小来反证。
* 首个缺口：需在去峰后识别小于主阶的额外质量；即便排除 (F)，还缺从对角下界导出碰撞的独立步骤。下一轮检验同一短移位统计量能否区分小幅度连续背景与稀疏峰，优先构造有系数上限的模型，并交叉核验有限引理。

## 6. 第 6 轮：同时保留短差空缺与系数上限的反例 [已发现反例，松弛模型]

问题：将 $I\in\{0,1\}$ 放宽到 $0\le I\le1$，保留短差空缺、非负 E、三角权、正的小峰方差、短移位主项，可否排除 (F)？答案是否定的。比较 [旧反例](diagonal_tail.md) §3，那里有系数超过上限或变负。查阅 [Jin 等，附录 A](https://arxiv.org/html/2509.03490v2) 中有限群余弦问题的讨论；下述构造只用 Singer 差集，附直接证明。

令 q 趋于无穷取素数，$N=q^2+q+1$。在 $\mathbb Z/N$ 中取大小 $q+1$、每个非零差一次的集合 P。确实 $\mathbb F_{q^3}^*/\mathbb F_q^*$ 循环，取二维子空间的射影点；非标量乘法不能固定该平面（生成整个域），故与任一非平凡平移交于单个射影点。于是 $|\sum_{j\in P} e(hj/N)|=\sqrt q$ 对 $N\nmid h$。同时 $|P\cap(-P)|\le2$，因为同和的无序对唯一（含重对）。

取二进 $X\asymp q^6$，$n=\lfloor X/q\rfloor,M=\lfloor n/2\rfloor,d=M/X$，$p_0=1/4,\ \gamma=1/8$。置
$$I(h)=1_{|h|\ge n/2}\left[p_0+\frac{\gamma}{\sqrt q}1_{N\nmid h}\sum_{j\in P}\cos(2\pi hj/N)\right].$$
令 C 仍按 (1) 前的公式，$E=C+d$。有 $0\le I\le3/8$。写 $B_X=F_X/X$。**未删短差**的 C（包括零系数）为
$$C^*=p_0B_X+\frac{\gamma}{2\sqrt q}\sum_{j\in P}(B_X(\cdot+j/N)+B_X(\cdot-j/N))-\frac{\gamma(q+1)}{N\sqrt q}\sum_{l=0}^{N-1} B_X(\cdot+l/N).$$
最后一组核之和至多 $1+O((N/X)^2)$，由最近格之外的平方尾估计。因此 $C\ge-O(q^{-3/2})-(3/8)(n+1)/X\ge-d$。$X\int|C^*|=O(\sqrt q)$，删短差多项式 $D_0=C^*-C$ 满足 $X\int D_0^2=O(n/X)$。在 $|C|\le Ld$ 上用 $C^2\le Ld|C^*|+|C D_0|$、Parseval 及 Cauchy，得 (F)，上界 $O((L+1)/\sqrt q)$。这里并未假设删短差后 $L^1$ 范数仍小。

为核对非平凡余量，记 $g(h)=I^*(h)-p_0$，星号表示未删短差的周期函数。g 在模 N 上的傅里叶系数为 $\gamma(1_P+1_{-P})/(2\sqrt q)-\gamma(q+1)/(N\sqrt q)$。均值 $O(q^{-1/2})$，均方 $\gamma^2/2+O(q^{-1})$；因 $|P\cap(P+k)|=1$、$|P\cap(-P+k)|\le2$ 对非零 k 成立，$N\nmid k$ 时 $\mathbb E_h g(h)g(h+k)=O(1/q)$。周期平均对三角乘积权的误差 $O(N/X)$（按整周期分组，权的总变差有界），删短差再损失 $O(n/X)$。于是
$$C(0)\to p_0,\quad R(0)\to\tfrac23(p_0^2+\gamma^2/2),\quad R(k)=2p_0^2/3+O(q^{-1/2}+|k|/X)\quad(N\nmid k).$$
故所有 $1\ll K\ll X$（两比值均趋于无穷）有 $P_K\to2p_0^2/3,Q_K/K\to4p_0^4/9$，例外 k 比例 $O(1/N+1/K)$。除 $p_0B_X$ 外一致 $O(q^{-1/2})$，故每个固定正阈值以下仍留至少 $\gamma^2/3$ 的缩放平方积分（固定超阈区包含于零点 $O(1/X)$ 邻域）。(5)–(6) 和扩张估计也适用。**缺失**：$R(0)$ 严格小于 $2p_0/3$，正是零一性丢失；未实现真实前缀、全尺度半窗单调或 (9)。因此它仅否定上述松弛推理。不能单靠对 $I$ 独立取整补齐，取整误差在系数侧的期望缩放平方范数恰趋于 $2(p_0-p_0^2-\gamma^2/2)/3>0$。

## 7. 第 7 轮：排列重数把对数阈值改成幂次阈值 [已有严格数学证明]

设 $d\to0$，$E=C+d\ge0$，$\widehat C(h)=X^{-1}w_X(h)I(h)$，$0\le I\le1,I(0)=0$，I 偶。对任意固定整数 $k\ge2$、$0<a=a_n\to0$ 满足 $d/a^{2k-1}\to0$，有
$$\boxed{\lim_{t\downarrow0}\limsup_n X\int_{a\le C<t}C^2\le (k!)^{-1/(k-1)}\le e/k.}\tag{11}$$
因此沿第 1 节的真实好尺度列，写 $\rho=2\kappa_pD/3>0$，取 $k>2e/\rho$，则
$$\boxed{\liminf X\int_{|C|<d^{1/(2k)}}C^2\ge\rho-e/k>\rho/2.}\tag{12}$$
这比 $16384/\log(1/d)$ 严格更小，指数仅依赖 $p,D$；仍未达到 $Ld$。甚至对任意 $a\to0$ 且 $\log(1/a)=o(\log(1/d))$，下界至少 $\rho$（先固定 k，再令 k 增大）。

**采样。** 在循环群 $\mathbb Z/X$ 上用计数测度，任取实 z，置 $c_j=C(z+j/X)$，$f_j=c_j1_{a\le c_j<t}$。未归一化卷积 $c*$ 的二范数算子范数至多 **1**：第 h 类特征值为 $\sum_{l\equiv h\bmod X}w_X(l)I(l)e(lz)$，两侧折叠权相加恰为 1（零类为 0）。这允许任意平移，且未对截断的 f 使用系数公式。作用于原点单位质量给 $v=\sum f_j^2\le\sum|c_j|^2\le1$，$u=\sum f_j\le v/a$。

**上界。** 置 $g_1=f,g_s=f*g_{s-1},B_s=\|g_s\|_2$。由 $0\le f\le c+d$ 和 $\sum g_s=u^s$，
$$B_s^2\le\langle g_s,c*g_{s-1}\rangle+d u^{2s-1}\le B_sB_{s-1}+d u^{2s-1}.$$
故 $B_s\le B_{s-1}+\sqrt{d/a^{2s-1}}$（$a\le1$）。对固定 $s\le k$ 一致 $B_s\le\sqrt v+k\sqrt{d/a^{2k-1}}$。未假设 c 非负，误差来自补回 d。

**下界。** 展开 $B_k^2$ 为两组 k 元组和相等的非负加权计数。第一组内部各异时，第二组可取任意排列，给 $k!$ 个不同有序解。第一组重复指标的总平方权至多 $\binom{k}{2}\sum f_j^4\,v^{k-2}\le\binom{k}{2}t^2$。故
$$k!\left(v^k-\binom{k}{2}t^2\right)\le B_k^2\le(\sqrt v+k\sqrt{d/a^{2k-1}})^2.\tag{13}$$
对任意 $t\downarrow0$ 和 $n\to\infty$，所有 z 的 v 极限点满足 $k!v^k\le v$。在 $[0,1/X)$ 对 z 作概率平均，v 平均恰为所需的 X 倍积分，得 (11)；$\log(k!)\ge\int_1^k\log x\,dx$ 给第二界。因 $C\ge-d>-a$ 最终成立，由 [混合矩 §8](mixed_spectrum.md) 每个固定 t 的下界扣去 (11)，得 (12)。

**边界。** 不需要 (F) 或零一性来证 (11)，用真实零一性和递增性的是 (12) 所引用的正余量。第 6 节 $q^{-1/2}\asymp\sqrt d$ 的峰小于这里的阈值。若直接令 $a=Ld$，(13) 的 $d/a^{2k-1}$ 对 $k\ge2$ 发散；不能借增长 k 解决。

### 有限复核

`python3 -B experiments/erdos357/shift_energy_check.py`（NumPy 2.0.2）另通过 29260 次 $k=2,3,4,5$ 的卷积矩上下界交叉检查（各异平方权由初等对称多项式求，X 格三种平移和未平移 2X 格，后者使用范数 2）；24948 组近对测试共 188513 对，含允许重差的 §4 计数；四个 Singer 周期 7、13、31、57。`lake env lean experiments/erdos357/ShiftEnergy.lean`（Lean 4.33.0）验证 `energyRoot, iterate, shorter, removeNear, permLower, factorialMoment`，其中最后两条从有限交换群上和的纤维定义证明各异项阶乘下界。六条 `#print axioms` 仅 `propext, Classical.choice, Quot.sound`。未形式化傅里叶采样、重复指标损失和渐近结论。

## 8. 第 8 轮：补回对角项的代价可以达到常量 [已发现反例，松弛模型]

检验 §7 的 $d u^3$ 是否总能按实际三重积改成 $o(1)$。用 §6 周期函数 $I^*$，本节只删 $h=0$，取 $X=Nq^4$（§7 的有限卷积并不要求二进），$M=\lceil X q^{-3/2}\rceil$，$d\sim q^{-3/2}$，可重标 $n=2M$，不保留短差空缺。$\sum_{l=0}^{N-1}B_X(\theta+l/N)=B_{X/N}(N\theta)\le1$，故 $C\ge-\gamma(q+1)/(N\sqrt q)-p_0/X\ge-d$。取未平移 X 格，子群 $H=\{jX/N:0\le j<N\}$。在 H 内
$$c_{jX/N}=p_01_{j=0}+\gamma(1_P(j)+1_{-P}(j))/(2\sqrt q)-b,\qquad b=\gamma(q+1)/(N\sqrt q)+p_0/X,$$
外面恒为 $-p_0/X$。取 $a=\gamma/(4\sqrt q),t=2\gamma/\sqrt q$，则 f 支撑为 H 中对应 $\pm P$ 去掉原点的点，$u\sim\gamma\sqrt q,v\to\gamma^2/2$。$d\asymp a^3$。

令 $g=f*f$。§7 第一步实际补偿损失（仅算负部）为
$$\langle g,c_-*f\rangle=b\left(u^3-\sum_{j\in\operatorname{supp} f\cup\{0\}}(g*f)(j)\right)\longrightarrow\gamma^4.$$
这里 f 偶，$c_-=\max(-c,0)$，卷积只用 H。核对扣项：§7 的递推给 $\|g\|_2=O(1)$，所以 $\|g*f\|_\infty\le\|g\|_2\sqrt v=O(1)$，扣项总和 $O(q)=o(u^3)$。故 **只靠系数上限和 $C\ge-d$，实际负部损失可与 $du^3$ 同阶**。这没有否定用其他方式估计 $B_2$，或利用真实零一性。若希望保留短差空缺，可沿用 §6 的删除，取 $n\sim 4Xq^{-3/2},M\sim n/2$；仍有 $E\ge0$ 及 (F)，但上述逐格负部计算只对未删短差的版本声明。

## 9. 第 9 轮：零一占用与截断后的高阶矩 [已有严格数学证明]

回到真实正密度段，假设 (F)。固定 $L\ge1$，在 $2X$ 格上令 $c_j=C(z+j/(2X))$，$f_j=c_j1_{c_j>Ld}$。z 在 $[0,1/(2X))$ 均匀。用计数卷积及未归一化 DFT，$\lambda=\widehat c,F=\widehat f$，h 在 2X 个剩余类上取概率均值。无折叠，故对 $-X\le h<X$，
$$\lambda(h)=2w_X(h)I(h)e(hz),\quad \mathbb E_h|\lambda|^{2k}=\frac{2^{2k}p}{2k+1}+o(1)$$
对任意固定正整数 k 成立，**各阶均使用 $I^{2k}=I$** 和 §1 所引差值密度。写 $\delta_z^2=\sum|c_j-f_j|^2=\mathbb E_h|F-\lambda|^2$，则 $\mathbb E_z\delta_z^2=2X\int_{|C|\le Ld}C^2=o(1)$。对任意 h 移位 l，$\mathbb E_h F(h+l)\overline{F(h)}$ 与 $\mathbb E_h\lambda(h+l)\overline{\lambda(h)}$ 之差一致 $O(\delta_z)$（Cauchy）；后者在 $0\le l<X$ 为 $2e(lz)R(l)+O(l/X)$，跨越代表边界的至多 l 项单计。故即使全部短移位都近似，以下爆发仍须发生。

取固定 $k\ge2$ 充分大使 $k!\rho^k>2^{2k}p/(2k+1)+3$，$\rho$ 如 §7。则存在常数 $b>0$，对所有充分大 n，至少 b 比例的 z 满足
$$\mathbb E_{|F|>3}^{\rm unnorm}|F|^{2k}\ge 1,\qquad \|f^{*(k+1)}\|_2^2\gg_k\delta_z^{-2/(k-1)}.\tag{14}$$
第一个期望表示带指示的全体 h 概率均值。确实取 t 足够小使 $k!\binom{k}{2}4^{k-1}t^2<1$，令 $v_z=\sum_{Ld<c_j<t}c_j^2$，则 $\mathbb E_z v_z\ge2\rho-o(1)$ 由 (F) 及混合矩 §8，且 $v_z\le\mathbb E_h|\lambda|^2\le4$。故 $v_z\ge\rho$ 且 $\delta_z=o(1)$ 可同时在固定正比例的 z 上成立（Markov 取阈值 $(\mathbb E_z\delta_z^2)^{1/4}$，零时直接取零）。对该子集由有序排列及 $f\ge0$，$\mathbb E_h|F|^{2k}=\|f^{*k}\|_2^2\ge k!(v_z^k-\binom{k}{2}4^{k-1}t^2)$。而 $|F|\le3$ 部分均值至多 $\mathbb E_h|\lambda|^{2k}+O_k(\delta_z)$，用幂函数在 $[0,3]$ 上 Lipschitz。尾部二阶矩至多 $9\delta_z^2$，因 $|\lambda|\le2$；用 Hölder 在二阶与 $2k+2$ 阶间插值即得 (14)。

因此 (F) 迫使截断频谱在相对测度趋零的差值指标上产生无界高阶矩；这与截断前的精确矩公式不冲突。不能用 $\ell^2$ 逼近交换高阶矩。首个缺口是对真实窗口控制这些极少的指标，尤其是它们是否可成批出现在短差空缺中。

## 10. 第 10 轮：对角阈值处的衰减下界 [已有严格数学证明]

先在 §9 任意平移的网格上，不假设 (F)。设最小步长 $m_0=a_1$，$L\ge1$。在 $|h|<m_0$ 上 $\lambda=0$。由于 f 非负，Fejér 核中所有非对角对贡献非负，
$$\delta_z^2\ge\frac1{2X}\sum_{|h|<m_0}w_{m_0}(h)|F(h)|^2\ge\frac{m_0}{2X}\sum f_j^2.$$
令 $V_L=X\int_{|C|\le Ld} C^2$，则平均得到 $V_L\ge m_0R(0)/(2X+m_0)$。但高阶矩并不由此受控：$h=0$ 一项即为 $u^{2k}/(2X)$，$u=\sum f_j$，在 (F) 下只知 $u\le4/(Ld)$；$T^{2k}\gg X$ 时这是不能忽略的上界。此处未声称真实指标均在零附近。

**用实际步长给另一个常数。** 两端连续频率区间已给
$$\boxed{V_1\ \ge\ (2-o(1))\frac{M^2}{a_m X}\ \gg d.}\tag{15}$$
取 $\epsilon=T^{-1/4}$，考察 $\epsilon/a_m\le |\theta|\le(1-\epsilon)/a_m$。每个滑窗内的相邻相位差（以周期为单位，取正频）递增且介于 $\epsilon/2$ 与 $1-\epsilon$。由 §5 分部求和，倒数虚部在整个 $(0,1)$ 单调，窗内复指数和 $O(1/\epsilon)$。故 $0\le E\ll T^{-2}\epsilon^{-2}=o(d)$，这些点均为 $-d\le C\le-(1-o(1))d$。用两段总长度 $2(1-2\epsilon)/a_m$ 得 (15)。这个下界不用好尺度。网格界约为 $a_1p_n/(3X)\le m/(3X)$，其中 $p_n=\sum 1/a_i$；若 $M/n$ 很小，单靠这个不等式不能比较两者，故一般取二者最大值。

**全局数学审计 2（第 6–10 轮）。**

1. §6 的系数满足区间限制但方差不饱和，§8 还放宽短差要求。均未给正密度合法反例。§7 的采样卷积在任意平移 X 格用两项权和；§9 使用 2X 格，乘子上界改为 2，截断后不再套用零一等式。§7 的阶乘只计第一组内部互异的元组，未重复计算。
2. 真正推进的是 (12)：任意假想正密度段的好尺度现在必须在固定幂次以下保留常数质量；(15) 在准确对角尺度只保留 $\gg d$。两项都与 (F) 兼容。§9 证明的高阶矩爆发不能由未截断矩有界排除。全阶段没有得到原题要求的零密度或固定正密度无限族。
3. 下一步：研究 $\theta=y/n$ 上当 y 越过首个整数共振后 $E_X/d$ 的局部均值；按 $a_i/n$ 的稠密程度估计更多低于对角的频带。要靠 (15) 的办法排除 (F)，总长度至少须达到 $X/M^2$，约为该两段长度的 T 倍。若此路受限，改查零一占用对应的卷积投影，不能再单独重复 §7 的递推。

## 11. 第 11 轮：跨越多个共振的低频带仍只有零峰主项 [已有严格数学证明]

对第 1 节的列，$T=\lceil2X/n\rceil$。不需要 (F) 或有理好尺度。对所有整数 $T^2=o(K), K=o(X)$，
$$\boxed{P_K\to 2p^2/3,\qquad\lim_{R\to\infty}\limsup_n X\int_{R/X<\|\theta\|\le1/(2K)} C^2=0.}\tag{16}$$
这在 $T=o(n^{3/8})$ 时给出 §5 未覆盖的更短范围；两条独立估计可取并。尤其 $T^3=o(n)$ 时，对于任意固定 $A,L>0$，
$$X\int_{\|\theta\|\le A X/M^2,\ |C|\le Ld}C^2\longrightarrow0.\tag{17}$$
所以即使把 (15) 用到的零频区间加宽至所需总长度的任意固定倍，该区间仍无法供给常量。取 $K=\lfloor M^2/(2AX)\rfloor$ 用 (16)，中心 $R/X$ 内的截断贡献至多 $2RL^2d^2$ 即得。

**第一步：真实窗口的平滑分布。** 实线上写 $J_K=1_{[0,K)}/K$，$w(y)=(1-|y|/X)_+$，$H_K=J_K*\sum_{h\in\mathbb Z} b(h)\delta_h$。直接计交长，$P_K=X^{-1}\int H_K^2$。由唯一性 $0\le H_K\le1$。将每个正差 $W(i-1,r)$ 替换成 $r(a_i+u)$，对 $0\le u<1$ 均匀平均，负差反射，同时权重随位置改变。补进所有 $i+r-1>m$ 的项；只须 $r\le T$。所得函数为 $J_K*(wD)$，其中
$$g(x)=\sum_i 1_{[a_i,a_i+1)}(x),\qquad D(y)=\sum_{r=1}^T g(|y|/r)/r.$$
不同整数步长给 $g\le1$，有效 r 介于 $|y|/(n+1)$ 和 $2|y|/n$，故 $D\ll1$。平移一项代价至多 $2|\Delta|/K+|\Delta|/X$（$L^1$），用 §5 的总位移估计加抹平误差，每个 r 位移之和 $O(nr^2)$；补窗 $O(T^2)$。于是
$$X^{-1}\|H_K-J_K*(wD)\|_1\ll T^2/K+T/n=o(1),$$
因两者有界，平方差积分除以 X 也趋零。

**第二步：乘法平均的一致平坦性。** 证明 $X^{-1}\int_0^X|D(y)-p|^2dy=o(1)$。固定 $0<b<1$，先限于 $bX\le y\le X$；小段最后用有界性处理。写 $S=X/n,\ Y=\log(y/X)$，$G(x)=g(ne^x)$，支撑在固定紧区间，$\|G\|_2\ll1,\ \operatorname{Var}G\le2n$。于是 D 是
$$\sum_{bS/2\le r\le 2S}r^{-1}G(Y-\log(r/S)).$$
用同区间的实变量积分代替和，因覆盖 G 的支撑，值为 $\int G=\sum_i\log(1+1/a_i)=p+o(1)$。在整条 Y 轴上对**和与积分之差**作 Plancherel，乘子为
$$m(\xi)=\sum_{bS/2\le r\le2S}r^{-1}(r/S)^{-i\xi}-\int_{bS/2}^{2S}u^{-1}(u/S)^{-i\xi}du.$$
它一致 $O_b(1)$，且 $\sup_{|\xi|\le n^3}|m(\xi)|\to0$。事实上有界频率直接黎曼和。若 $|\xi|\to\infty$，积分 $O(1/|\xi|)$；因 $S\ge n^\epsilon$，抽子列有固定整数 $j\ge0$ 使 $U=|\xi|/S^j\to\infty, U\le S^{3/2}$（取满足上界的最小 j，正 j 时 $U>S^{1/2}$）。相位 $-\xi\log(r/S)$ 作任意 j 个固定正步差分后，二阶导数绝对值 $\asymp_{b,j,\text{步长}}U/S^2$，由高阶导数的迭代积分式。van der Corput 二阶导数估计在任意子区间给和 $O(\sqrt U+S/\sqrt U)=o(S)$。逐次用差分不等式倒推（每次先固定移位上限，取上极限再放大上限），原相位的和亦一致 $o(S)$，分部求和消去 $1/r$。这对所有反例子列适用。高频尾由 $|\widehat G(\xi)|\ll n/|\xi|$ 有平方积分 $O(1/n)$。故误差在 Y 上趋零，换回 y 并令 $b\downarrow0$ 得证。

**第三步：回到频率。** Young 不等式和 $K=o(X)$ 给 $X^{-1}\|H_K-pw\|_2^2=o(1)$，从而 $P_K\to 2p^2/3$。而 $P_K=\int(F_K/K)d\mu$，固定中心 $R/X$ 内极限随 R 增大已趋于同一数；在 $\|\theta\|\le1/(2K)$ 核除以 K 至少 $4/\pi^2$，故有 (16)。此处控制了短移位**均值**和零峰余量，未估计远离零的全部共振或所有短移位的均方误差。

## 12. 第 12 轮：有理频带饱和迫使步长几乎全被整除 [已有严格数学证明]

仍设 $T^2=o(K),K=o(X)$，定义
$$P_K(\alpha)=K^{-1}\sum_k w_K(k)R(k)e(k\alpha)=K^{-1}(F_K*\mu)(\alpha)\le P_K(0).$$
固定既约 $a/r,r\ge2$。若 $P_K(0)-P_K(a/r)\to0$，则 $\#\{i:r\nmid a_i\}=o(n)$。这里允许 $K=o(n)$，不能直接比较相差一个步长的两窗。

**局部同余。** 对 $0\le l<r$，令
$$H_l(y)=K^{-1}\sum_{y-K<h\le y,\ h\equiv l\bmod r} b(h),\qquad H=\sum H_l.$$
由交长公式，$P_K(a/r)=X^{-1}\int |\sum_l e(al/r)H_l|^2$，且 $P_K(0)=X^{-1}\int H^2$。饱和使 $\int\sum_{l\ne j}H_l H_j=o(X)$。令 $B(y)$ 为占用最大的类（并列取最小），则 $(H-H_B)^2\le H^2-\sum H_l^2$，故 $\int (H-H_B)=o(X)$，因支撑长度 $O(X)$。这说明按三角权选窗再加 $u\in[0,K)$ 均匀抖动，除总权 $o(X)$ 都有 $W\equiv B(W+u)\pmod r$。在 $0<W\le(1-\delta)X$ 任意固定 $\delta>0$ 内可去权。

**拼窗。** 对每个 $i,t$ 使 $V=W(i,rt)\le(1-\delta)X$，写 $V=\sum_{j=0}^{r-1}W_j,W_j=W(i+jt,t)$。每个 j 固定时，$(i,t)\mapsto(i+jt,t)$ 单射。因此每个 $W_j$ 以共同 u 抖动后均符合所选 B，仅有总期望 $o(X)$ 个例外。还须证明 B 在近点稳定，不能仅凭两窗和相近。对固定 t，$\sum_i|W_j-W_0|\le jtn\cdot t$，由单调望远镜或移位求和；总量 $O_r(nT^3)=o(KX)$。故 $W_0+u$ 与 $W_j+u$ 所属的多数类可这样比较：将 $W_j+u$ 的正确性事件直接换成 $W_0+u$ 处 B 等于 $W_j\bmod r$，每对的错误概率至多增加 $|W_j-W_0|/K$（两均匀区间的全变差）。于是除 $o(X)$ 对以外，所有 $W_j$ 同余，$r\mid V$。

**从倍数长度回到全部。** 只保留长度被 r 整除的窗，定义同样的平滑总量 $H^{[r]}$（两种符号）。§11 的证明逐步适用：D 中只取 $r\mid t$，乘子和改取 $t=rs$，积分前加 $1/r$，长度参数 S 换成 $S/r$。故
$$X^{-1}\int|H^{[r]}-pw/r|^2=o(1).$$
固定 $0<\delta<1/4$，在 $[\delta X,(1-2\delta)X]$ 上，$H^{[r]}$ 中非零类积分 $o(X)$，且几乎处处（例外测度 $o(X)$）总量至少 $p\delta/r$。由 $\int(H-H_B)=o(X)$，可知 $B=0$ 除去 $o(X)$ 测度。再由 $H\le1$，所有非零类的积分为 $o(X)$。缩小区间以吸收抖动并用三角权下界，得固定内部范围内不被 r 整除的正差只有 $o(X)$ 个；让 $\delta\downarrow0$，两端各只有 $O(\delta X+1)$ 个整数。最后对每个坏步 $a_i$ 配 $1\le j\le\lfloor X/(2n)\rfloor$，两差 $S_{i+j}-S_i,S_{i+j}-S_{i-1}$ 至少一个坏，每个坏差至多计两次，末端 $O(T)$ 步舍去。得坏步 $o(n)$。

此结论从带宽 $1/K$ 的整个邻域推出整除，强于仅用单点 $E_X(a/r)\to p$；无须假设 B 在所有位置相同。它允许原序列为某固定整数的倍数，故还需归一化。

## 13. 第 13 轮：所有移动中心与严格均方缺口 [已有严格数学证明]

固定 §11 范围 $T^2=o(K),K=o(X)$。记 $P=2p^2/3, V=2p/3$。则
$$\boxed{\limsup Q_K(\mu)/K < PV=4p^3/9.}\tag{18}$$
不需要选取能整除所有步长的共同因子，也不删中间步。此处缺口可依赖序列。它仍与 (F) 兼容。

**移动中心。** 若 $P_K(\alpha_n)\to P$，则再抽子列存在固定有理数 $a/r$ 使 $K\|\alpha_n-a/r\|\to0$。事实上由 §12 的局部公式（直接把每个 h 乘 $e(\alpha_n h)$），在 $[X/4,X/2]$ 可选一个长 K 窗使其中带权总量至少 $pK/4$ 且相位均值模趋于 1。理由是 §11 给 H 的均方平坦，且非负的模平方亏损积分为 $o(X)$。所以该窗至少 $pK/8$ 个不同整数的相位在同一长度 $o(1)$ 弧内（平方距离均值趋零，权重至多 1）。相邻两命中之差中有某个 $r_0\le 16/p$，故抽子列 $\alpha_n=a/r+\beta_n$，$r\le r_0,\beta_n\to0$。若 $K|\beta_n|$ 有正下界，按模 r 分组，每组沿步长 $r|\beta_n|$ 在实轴上前进，命中长 $\epsilon_n=o(1)$ 的模一弧至多 $(K|\beta_n|+2)(1+\epsilon_n/(r|\beta_n|))=o(K)$ 次，矛盾。故偏移乘 K 必趋零。由 $\|F_K'\|_\infty\ll K^2$，该固定有理数也饱和。

**容量。** 沿实现上极限的子列再使分母至多 $\lceil16/p\rceil$ 的各固定中心 $P_K(\alpha)$ 收敛。设极限为 P 的中心集合为 G，含零。取其分母最小公倍数 R，§12 给 $R\mid a_i$ 除 $o(n)$ 步。严格递增使 $p\le(\log2)/R$，故 $|G|\le R\le(\log2)/p$。固定充分小 $b>0$，使 $F_K/K\ge c>\log2$ 在 $\|\theta\|\le b/K$ 上成立（如取 $b=1/10,c=0.9$）。G 的这些邻域并 U 满足
$$\mu(U)\le\sum_{\alpha\in G}P_K(\alpha)/c\le V(\log2)/c+o(1).$$
外面有 $\sup_{\alpha\notin U}P_K(\alpha)\le P-\epsilon$ 最终成立，某 $\epsilon>0$，否则移动中心结论矛盾。由 $Q_K/K=\int P_K(\alpha)d\mu(\alpha)$ 和 $P_K\le P_K(0)=P+o(1)$ 得 (18)。特别地 (8) 可用时远对均方有同一严格缺口。此处严格小于是对固定序列的上极限，不宣称已算出关于 p 的数值常数。

## 14. 第 14 轮：定量近饱和 [已有严格数学证明]

记 $D_K(\alpha)=P_K(0)-P_K(\alpha)\ge0$（与有理剩余 D 不同），仍在 §11 范围。下列 $\ll$ 常数绝对，$o(1)$ 可依赖固定 p 与 r。

**整除误差。** 固定既约 $a/r$，则
$$n^{-1}\#\{i:r\nmid a_i\}\ll r^4 D_K(a/r)/p+o(1).\tag{19}$$
在 $[0,3X/4]$，$H\ge p/8$ 除测度 $o(X)$ 外。由 $1-\cos(2\pi/r)\gg1/r^2$ 与 $H^2-\sum H_l^2\ge H(H-H_B)$，知该段 $\int(H-H_B)/X\ll r^2 D_K(a/r)/p+o(1)=:O(A)+o(1)$，其中 $A=r^2D_K(a/r)/p$。对每个 $0<W\le 2X/3$ 去权仅损失 3 倍。§12 拼窗的 r 个事件给 $V\le 2X/3$ 的倍数长度坏窗数 $O(rAX)+o(X)$。在 $[0,X/2]$，$H^{[r]}$ 的非零类积分也至多此量加 $O(K)$（零附近可能含负差）。在 $B\ne0$ 处其零类计入 $H-H_B$。而 $H=rH^{[r]}+o_{L^1}(X)$，这里指绝对误差积分为 $o(X)$。故 $B\ne0$ 处 H 积分 $O(r^2AX)+o(X)$。再加 $B=0$ 时的少数类，得 $W\le X/3$ 的所有坏窗数 $O(r^2AX)+o(X)$。§12 的步长配对改用 $j\le\lfloor X/(4n)\rfloor$ 得 (19)。

**移动中心的定量逼近。** 存在绝对 $c_0>0$，当 $D_K(\alpha)\le c_0 p^4$ 时，存在既约 $a/r$，$r\le\lceil 20/p\rceil$，使
$$K^2\|\alpha-a/r\|^2\ll D_K(\alpha)/P+o(1),\qquad D_K(a/r)\ll D_K(\alpha)+o(1).\tag{20}$$
由 (1) 非负，$\sqrt{D_K}$ 是带权相位差的二范数乘常数，故次可加，$D_K(j\alpha)\le j^2D_K(\alpha)$。设 $J=\lceil20/p\rceil$，则 $0\le j\le J$ 时 $P_K(j\alpha)\ge P/2$（取足够小的 $c_0$）。若这些中心两两距离至少 $1/K$，则任意点处 $\sum_j F_K(x-j\alpha)/K\le 4$：左右各侧按 $[l/K,(l+1)/K)$ 分箱，使用 $1,1/(4l^2)$。积分得 $(J+1)P/2\le4(V+o(1))$，不可能。因此某 $1\le s\le J$ 使 $K\|s\alpha\|<1$。

由 (16) 对 $|u|\le1$ **一致**有 $P_K(u/K)=P(\sin(\pi u)/(\pi u))^2+o(1)$。确实固定 $R/X$ 内由导数界，外至 $B/K$ 用 (16) 改取 $\lfloor K/(2B)\rfloor$，再外 $O(1/(B-1)^2)$；按顺序放大 R、B。利用 $1-\operatorname{sinc}^2(\pi u)\gg u^2$，得 $K^2\|s\alpha\|^2\ll s^2 D_K(\alpha)/P+o(1)$。除以 $s^2$ 后约分即第一式；第二式由次可加性和 $D_K(\beta)\ll P_K(0)K^2\|\beta\|^2$ 得出。此处 $\operatorname{sinc}(v)=\sin v/v$。

## 15. 第 15 轮：关于密度的统一幂次缺口 [已有严格数学证明]

对 §11 量词下所有序列，有绝对 $c>0$ 使
$$\boxed{4p^4/9\le\liminf Q_K/K\le\limsup Q_K/K\le4p^3/9-cp^7.}\tag{21}$$
令 $\tau=c_1p^6$，$c_1>0$ 足够小且绝对。对每个 $D_K(\alpha)\le\tau$ 用 (20)，所得 $a/r$ 距离 $\le1/(10K)$，且 $D_K(a/r)\le C\tau$（充分大的 n）。取全部这些分母形成有限集，含 1。以下操作可逐 n 进行；因 $p$ 固定，所有可能分母及其最小公倍数都只取有限个值，误差可统一。

从最大分母开始，逐次选不能整除当前最小公倍数的任一分母，直到全部覆盖或最小公倍数首次达到 $1/p$。记所选为 $r_1,\ldots,r_l$，当前最小公倍数为 R。每次至少翻倍。故 $\sum r_i^4\ll p^{-4}$：$l=1$ 用 $r_1\le\lceil20/p\rceil$，$l\ge2$ 时 $2^{l-2}r_1<1/p$，故 $l r_1^4\le l2^{-4(l-2)}p^{-4}$。用 (19) 及并界，$R\nmid a_i$ 的步数比例（除以 n）至多 $O(\tau/p^5)+o(1)$。坏步的调和和至多该比例的两倍，故选择 $c_1$ 足够小可使
$$p\le(\log2)/R+p/20+o(1).$$
因此 $R<0.75/p$ 最终成立，不能提前达到 $1/p$；全部分母都整除 R。取所有 $j/R$ 半径 $1/(10K)$ 的邻域并 U。由 §13 的核下界，$\mu(U)\le R(P+o(1))/0.9\le5V/6+o(1)$。外部 $D_K>\tau$，故 $Q_K/K\le PV-\tau V/6+o(1)$。下界由加权 Jensen 和 (16)。由 (8)，取 $H=T$ 且 $K\le n/4$ 时同界适用于仅计真正分离窗口的均方。

### 全局数学审计 3（第 11–15 轮）

1. §11 仅在 $X/n\ge n^\epsilon$ 时取固定差分层数，未对 $T$ 任意慢增长使用。比较 $W$ 与 $ra_i$ 的总绝对误差，归一后为 $O(T^2/K)$，所以新结果不得推至 $K\asymp T$。§12 的重窗去权只在内部进行；拼窗的共同抖动先积分后去掉，不从逐点邻近推出同余。§14 的倍数装箱用 $R(k)\ge0$，截断谱一般不能用。
2. §15 从大到小选第一个分母，后续只在最小公倍数增大时计费，因而常数与 p 无关。$p\le\log2$，(21) 两端之间仍有常量空间；特别是 (3) 在 $K\asymp n$ 允许全部共同小峰只贡献 $o(K)$。未否定 (F)，未发现实际正密度合法列。§11 排除了仅在零频附近累积 (15) 的路线。§7 的固定幂次阈值是目前接近对角方向的主要推进；§15 推进了另一侧真实窗口的主阶约束。
3. 首个未证步骤：去掉有理与移动大峰后，如何在 $K d^2$ 或更细尺度限制 §9 的异常指标。下一轮先精确检查 $I^2=I$ 给出的周期卷积恒等式，比较截断后的误差项与 $\delta_z$；不能用全谱均方的常数改进去代替这个步骤。即使有 $V_L\gg1$，从此到 $f(n)=o(n)$ 仍需独立证明。

## 16. 第 16 轮：零一投影的二次误差 [已有严格数学证明]

沿 §9 的平移 2X 格，令 $b_j=B_X(z+j/(2X))$，其中 $B_X=F_X/X$ 为归一化 Fejér 核（本节 b 不是 §1 的差值权）。令 $e=f-c$，$\|e\|_2=\delta_z$。则
$$c*c=b*c,\quad \|c*f-b*c\|_2\le2\delta_z,\qquad f*f-b*f=(2c-b)*e+e*e.\tag{22}$$
确实 $\widehat b=2w_X(h)e^{2\pi ihz}$，$\lambda=I\widehat b$，故 $\lambda^2=\widehat b\lambda$。更强的是 $|2\lambda-\widehat b|=|\widehat b|$，从而
$$\|(2c-b)*e\|_2=\|b*e\|_2\le 2\delta_z,\qquad\|e*e\|_\infty\le\delta_z^2.$$
同理对自相关用反射，或直接对 (22) 取实的序列卷积。由此对任意格点集合 S，
$$\|1_S(f*f-b*f)\|_2\le 2\delta_z+\sqrt{|S|}\,\delta_z^2.\tag{23}$$
所以若 (F) 下正比例平移的二次残差二范数有固定正下界，则至少需要 $\gg\delta_z^{-4}$ 个输出点才能承载同阶误差。若该二范数趋零，则截断后的四阶矩收敛到 $16p/5$：由 (22) 与 $\|b*e\|_2\le2\delta_z$ 有 $\|f*f-c*c\|_2=o(1)$。逆向在 $\delta_z\to0$ 时也成立，因 $\mathbb E_h|F|^4\to16p/5$ 和 $\mathbb E_h|F-\lambda|^2\to0$ 推出 $\mathbb E_h|F-\lambda|^4\to0$（$|F|\le3$ 时直接估计，余下用 §9 的有界段四阶矩与全矩之差）。§9 的高阶矩插值本身不能迫使四阶矩偏离；下节用新的路径截断处理。

[计算实验支持] `python3 -B experiments/erdos357/shift_energy_check.py` 另通过 1647 组剩余类滑动计数与直接移位的整数核对、549 个平移投影测试（取 $f=c_+$ 检查 (22) 的前两式及 Parseval）。初次比较失败为 Python 3.9.6 的 `Counter` 对显式零与缺键判异，例 $(5,7,9,11),X=11,K=3,r=2$ 两侧均为 $(464,0)$，已改成逐类比较。

## 17. 第 17 轮：逐层截断把任意高阶的障碍降到四阶 [已有严格数学证明]

**有限引理。** 有限交换群上用计数卷积。$f,b\ge0,\|f\|_2\le2,\|b\|_1\le2$，设 $R=\|(f*f-b*f)_+\|_2$。对任意固定 $v_0>0$，存在 $t_0,c>0$ 只依赖 $v_0$，使
$$\sum_{0<f_j<t_0} f_j^2\ge v_0\quad\Longrightarrow\quad R\ge c.\tag{24}$$
证明：$h=f1_{f<t_0}$，$G_1=h$，$G_s=\min(h*G_{s-1}, b^{*(s-1)}*f)$，逐点取小者。则 $\|G_s\|_2\le2^s$，而所删部分满足
$$0\le h*G_{s-1}-G_s\le b^{*(s-2)}*(f*f-b*f)_+,$$
因 $G_{s-1}\le b^{*(s-2)}*f$，约定零次幂为单位质量。故第 s 步所删的二范数至多 $2^{s-2}R$。

把 $G_s$ 写为有序路径 $(j_1,\ldots,j_s)$ 的非负权 $q_s$ 在和的各纤维上求和。先将上一步的权乘 $h(j_s)$，再在每个输出纤维上乘同一 $[0,1]$ 因子使总和为 $G_s$（空纤维取零）。原权 $p_s=\prod h(j_i)$，令 $D_s=\|p_s-q_s\|_{\ell^2(\text{路径})}$。每个纤维内被删路径的平方和至多被删总量的平方，故 $D_1=0,D_s\le2D_{s-1}+2^{s-2}R$，即 $D_k\le(k-1)2^{k-2}R$。

**截断后不要求排列等权。** 在各异路径上按排列轨道分组，每组恰有 $k!$ 条且和相同。忽略不同组的非负交叉项，$\|G_k\|_2$ 至少为这些组内 q 总量组成的向量的二范数。换回 p 的代价至多 $\sqrt{k!}D_k$（每组 Cauchy），而 p 在组内相等。故
$$2^k\ge\sqrt{k!}\left[\sqrt{(v_0^k-\tbinom{k}{2}4^{k-1}t_0^2)_+}-(k-1)2^{k-2}R\right].$$
先取 k 使 $\sqrt{k!v_0^k}> 2^{k+1}$，再取足够小 $t_0$，得 (24)。若不允许截断，直接从第 4 阶有界不能控制高阶；此处递推始终受 $b^{*(s-1)}*f$ 控制。

**真实推论。** 在 (F) 下用 §9 的 f、§16 的 b（非负且和为 2）。取 $v_0=\rho$，用 §9 的 z 选择，正比例平移有 (24) 且 $\delta_z=o(1)$。故 $\|e*e\|_2\ge c-o(1)$。由 Parseval，$\mathbb E|F-\lambda|^4\ge c^2-o(1)$，而 $|F|\le3$ 的贡献 $O(\delta_z^2)$。在 $|F|>3$ 用 $|F-\lambda|\le(5/3)|F|$，得
$$\mathbb E_h|F|^4\ge16p/5+c'>16p/5,\qquad \mathbb E_h|F|^6\gg_\rho \delta_z^{-2}.\tag{25}$$
第二式由尾部 Cauchy，$c'>0$ 只依赖 $\rho$。这是四阶**正缺口**，未声称四阶无界。下一步用 (24) 直接对增长阈值的截断，检验是否能改进 §7 的幂次。

## 18. 第 18 轮：真实前缀的立方根阈值 [已有严格数学证明]

**主结论。** 在 §1 的真实好尺度列上，存在只依赖 $\rho=2\kappa_pD/3>0$ 的固定 $A,\eta>0$，
$$\boxed{\liminf X\int_{|C|\le A d^{1/3}} C^2\ge\eta.}\tag{26}$$
该指数不再依赖密度。这一步需要 $I^2=I$，不要求 (F)。

**将截断代价只付一次。** 仍用 §16 的 2X 格，$a\ge d$，$f=c1_{c>a}$，$e=f-c$，$u=\sum f\le4/a$，$r=(f*f-b*f)_+$，$R=\|r\|_2$。由 $0\le f\le c+d$，
$$f*f-b*f\le(c-b)*f+du=(c-b)*e+du.$$
最后一步恰由 $c*c=b*c$。乘 r 求和，注意 $r\le f*f$，而 $\|(c-b)*e\|_2\le 2\delta_z$，得
$$R^2\le2\delta_z R+d u^3,\qquad R\le2\delta_z+8\sqrt{d/a^3}.\tag{27}$$
这里的 r 是残差正部，故无需控制负部或任何更高次卷积。§7 直接迭代的 $d/a^{2k-1}$ 在 (27) 中只出现 $k=2$，更长路径由 §17 的截断维持。

取 §17 的 $v_0=\rho$，相应常数记为 $t_0,c_*>0$。固定 A 使 $8A^{-3/2}\le c_*/2$，设 $a=Ad^{1/3}$。记 $W=X\int_{|C|\le a} C^2$。若 $W\ge\rho/4$ 已足够。其余情形由混合矩 §8，$\mathbb E_z\sum_{a<c_j<t_0}c_j^2\ge 2\rho-2W-o(1)\ge 3\rho/2-o(1)$。该和至多 4，故至少 $\rho/16$ 比例的 z 有此和不小于 $\rho$。对每个这样的 z，由 (24)、(27) 得 $\delta_z\ge c_*/4$。于是 $2W=\mathbb E_z\delta_z^2\ge \rho c_*^2/256$，可取 $\eta=\min(\rho/4,\rho c_*^2/512)$。

**独立边界检查。** $b$ 取同一平移，故 $\lambda^2=\widehat b\lambda$ 不会漏相位；$\sum b=2$，$\sum c_j^2\le4$，$d\le a$ 保证全部负项均在截断误差内。若把 $a$ 直接换成 $Ld$，(27) 的误差界仍为 $8L^{-3/2}/d$。§8 的反例不满足投影条件，不能据此认定真实立方根指数最优。由同一论证，若 (F) 成立则正比例 z 必有 $\sum_{c_j>Ld}c_j\gg_\rho d^{-1/3}$，可与 §9 的异常指标联系。

**复核记录。** `lake env lean experiments/erdos357/ShiftEnergy.lean` 新增 `fiberLoss, pathLoss, clipStep, residualBudget, cubeGap`，合计十一条引理均只依赖 `propext, Classical.choice, Quot.sound`。后五条分别为纤维内删除平方和、误差递推归纳、单步取小、(27) 的有限求和及末步常数。未将整个路径构造、采样和极限形式化。`python3 -B experiments/erdos357/shift_energy_check.py` 新增 1647 次 (27) 核验，48 组有限循环群上逐路径追踪至五步，其中 8 组出现反序路径权重不等，均通过排列下界检查。

## 19. 第 19 轮：留出另一段，达到真正的对角阈值 [已有严格数学证明]

设同一条合法列中有两段互不相交的连续**步长** A、B，允许在切口共用一个前缀。两段步长在 $[1,n]$，长度分别至少 $\sigma n$，$\sigma>0$ 固定。对 $X/n\to\infty, X/n^2\to0$ 的所有整数尺度，分别重置前缀，定义 $C_A,C_B,d_A,d_B$ 如 §1。则对所有充分大的 n，
$$\boxed{X\int_{|C_A|\le Ld_A}C_A^2\ge \sigma^4/96^2,\qquad L=192/\sigma^3.}\tag{28}$$
交换 A、B 也成立。特别是**任意假想正密度反例均可先截取二进段、再平分，任取一半作研究对象**。仍是正密度合法段，沿其任一好尺度列 (F) 不成立，甚至不必选择好尺度。此处有意保留另一半作为证据；没有直接排除不带外段的原整段上的 (F)。

**证明。** 用 $\langle f,g\rangle_X=X\int fg$。两段的内部正差集合完全不交，否则原序列有两个不同窗口和相等。因此
$$\langle C_A,C_B\rangle_X=0,\qquad \|C_A\|_X,\|C_B\|_X\le1,$$
后者由零一占用及 $\sum_h w_X(h)=X$。两段的零频值均至少 $\sigma/2$：每个长度 $1\le j\le X/n$ 有至少 $\sigma n-\lfloor X/n\rfloor$ 个窗口，权至少 $1-jn/X$，计两种符号得 $\sigma-o(1)$。在 $\|\theta\|\le1/(6X)$ 每项余弦至少 $1/2$，故正乘积的积分乘 X 至少 $\sigma^2/48$。由正交性，负乘积的绝对积分乘 X 也至少这么多。

设左端积分乘 X 为 W。域内由 Cauchy，负乘积贡献至多 $\sqrt W$；域外 $C_A>Ld_A$，因 $E_A\ge0$ 且 $L\ge1$。负乘积只可能来自 $-d_B\le C_B<0$，故至多 $d_B\|C_A\|_X^2/(Ld_A)\le2/(\sigma L)$。即
$$\sigma^2/48\le\sqrt W+2/(\sigma L).$$
代入即得。此处无需控制 §18 的 $du^3$，也没用差值独立。关键是**外段真实窗口**给一个负部受限、与 A 正交且共享零峰的检验函数。下面检查已固定整段缺少外段时能推出什么。

## 20. 第 20 轮：整段 (F) 强迫互补两段在峰外反向波动 [已有严格数学证明]

固定 §1 的整段并在内部切成相邻的 A、B，均长 $\asymp n$，再抽子列使各自调和和趋于 $p_A,p_B>0$。若整段满足 (F)，则对任意固定 $\epsilon>0$，
$$\boxed{\liminf X\int_{|C_A|\le(1+\epsilon)\max(d_A,d_B)}C_A^2\ge 2p_Ap_B/3.}\tag{29}$$
同样适用于 B。且存在同一实函数 g，$|g|\le\max(d_A,d_B)$，使 $C_A,C_B$ 在整段高峰外分别与 $g,-g$ 的 $\|\cdot\|_X$ 距离趋零，并且
$$\inf_t X\int g(\theta)g(\theta+t)d\theta\ge-o(1).\tag{30}$$

证明：只计跨越切口、两边至少各一步的窗口为误差 N，即 $C=C_A+C_B+N$。由长度 $\le T$，窗口数至多 $T^2$，故 $\|N\|_X^2\le2T^2/X=o(1)$。取 $L_n\to\infty$ 足够慢使 (F) 仍成立且 $L_nd\to0$。令 $S=\{C>L_nd\}$，有 $Xd^2|S|=o(1)$，$\|1_{S^c}(C_A+C_B)\|_X=o(1)$。在 S 内将 $C_A,C_B$ 的负部置零，代价皆为 $o(1)$；记保留的正部为 $f_A,f_B$（在外面为零）。在 $S^c$ 上将 $C_A$ 夹到 $[-d_A,d_B]$ 得 g，S 上令 g 为零。超出上界部分至多 $|C_A+C_B|$。于是
$$C_A=f_A+g+o_{L^2_X}(1),\qquad C_B=f_B-g+o_{L^2_X}(1).$$
任意平移仍有 $\langle C_A,C_B(\cdot+t)\rangle_X=0$，因为傅里叶支撑不交。混合项由 $\|g\|_\infty\sqrt{X|S|}=o(1)$ 一致消失，所以 g 的自相关等于 $\langle f_A,f_B(\cdot+t)\rangle_X+o(1)$，得 (30)。取 $t=0$，在固定 $[-R/X,R/X]$ 上由差值密度得 $C_A(y/X)\to p_A(\sin(\pi y)/(\pi y))^2$，B 同理；除极限零点外逐点落在 S。先取极限再令 R 增大，得 $\liminf\|g\|_X^2\ge 2p_Ap_B/3$。在 $S^c$ 上 $|C_A|>(1+\epsilon)\max(d_A,d_B)$ 的部分有 $|C_A|\le(1+1/\epsilon)|C_A-g|$，故其质量可忽略，得 (29)。

### 全局数学审计 4（第 16–20 轮）

1. §16–18 再核查：投影用 $2X$ 格不混叠，$\widehat b$ 含与 $\lambda$ 相同相位，$b\ge0$。§17 的删除量二范数在路径上至多纤维上二范数；只对原权用排列不变性。§18 正部 r 乘残差上界时只取 $r>0$ 处。仍未把整段的 $d^{1/3}$ 改成 d。
2. §19 的固定 $Ld$ 是对**预留外段**的正密度段无条件成立，独立于 §16–18 和 (F)。任意假想原题反例都可在选好尺度之前这样截取；若研究对象已固定为一整条不可扩充的序列，不能交换量词。§20 精确说明了为何两个子段的结论不能直接相加：在 (F) 下对角贡献必须反向抵消。没有把这种必要现象声称为已实现的反例。
3. 距原题的实质缺口：即使对选出的段有 (28)，还需证明这样的对角质量与窗口和互异不相容。仅用一对频谱正交时 (28) 本身正是互异的后果。下一步量化在大量互不相交段中，广泛的反向抵消需要多少频率空间，检验能否与短移位预算矛盾。先补充 §19–20 的有限计算和 Lean 证据。

**有限验证。** `lake env lean experiments/erdos357/ShiftEnergy.lean` 在 Lean 4.33.0 上通过 13 条引理，含 `exteriorPoint, exteriorDiagonal`，各自公理仅 `propext, Classical.choice, Quot.sound`。后者对任意非负加权有限和，从正交、平方范数至多 1、$A\ge-t,B\ge-mt$ 及正乘积质量至少 $2m$ 推出阈值 t 内 A 的质量至少 $m^2$；(28) 取 $t=Ld_A,m=\sigma^2/96$。尚未形式化正交来源和圆周积分。`python3 -B -W error experiments/erdos357/shift_energy_check.py` 通过 549 个切口的整数支撑、全格平移正交与跨界误差核验，3294 次双向阈值不等式检查。初版混合类型矩阵乘法产生运行时警告，改成直接逐列乘积求和后以警告为错误重跑通过。截断积分的离散检查只检查有限版，未假设截断后仍无混叠。

## 21. 第 21 轮：组内前缀矩阵给整段平方根阈值 [已有严格数学证明]

回到 §1 已经固定的**整段，不要求外段**。设 $M/n\ge\sigma>0$。存在仅依赖 $\sigma,\rho$ 的 $A,\eta>0$ 使
$$\boxed{\liminf X\int_{|C|\le A\sqrt d} C^2\ge\eta.}\tag{31}$$
关键是对每组相邻前缀，所有非对角差值处的 I 都是 1。截断频谱在这些点生成的矩阵，去掉常数向量后有两个独立的平方和估计。这一步不需要把前缀移到新位置。

**有限不等式。** 固定 $0<\beta<1/4$，$q=\lfloor\beta X/n\rfloor$，把 M 个前缀按秩依次分成 $B=\lfloor M/q\rfloor$ 个 q 点组 $U$，丢弃末尾不足 q 个。设 $q\ge2,B\ge1$，则组内直径 $\le\beta X$。用 §9 的 $2X$ 格，但改用实际频率 $\theta_j=z+j/(2X)$。记
$$c_j=C(\theta_j),\quad f_j=c_j1_{c_j>a},\quad u=\sum_j f_j,\quad \delta^2=\sum_j(c_j-f_j)^2,\quad a\ge d.$$
对任意 $t>0$，
$$\boxed{(1-2/q)\sum_{a<c_j<t}c_j^2\le 8\beta^2+\frac{4X\delta^2}{Bq^2}+\frac{(u-2)^2}{q}+4t\sqrt{\frac{2X}{Bq^2}}.}\tag{32}$$

**上界。** 构造 $K(h)=\sum_j f_j e(-h\theta_j)$，把 f 换回 c 得 $K_c$。对 $|h|<X$ 有 $K_c(h)=2w_X(h)I(h)$，因采样相位已经消去；$\sum_{-X\le h<X}|K(h)-K_c(h)|^2=2X\delta^2$。对每组构造矩阵 $H_U=(K(x-y))_{x,y\in U}$，$P=1_{\rm op}-\mathbf1\mathbf1^*/q$ 为去均值的正交投影。令 $\|H\|_F^2=\sum_{x,y}|H_{xy}|^2$。从 H 减去全 2 矩阵不改变 PHP。非对角项有 $|K_c(x-y)-2|\le2\beta$，且所有组中有序非对角差互异；对角项是 $u-2$。用 $|r+s|^2\le2|r|^2+2|s|^2$ 得
$$\frac1{Bq^2}\sum_U\|PH_UP\|_F^2\le8\beta^2+\frac{4X\delta^2}{Bq^2}+\frac{(u-2)^2}{q}.$$

**下界。** 令 $v_{Uj}=(e(-x\theta_j))_{x\in U},\ m_{Uj}=q^{-1}\sum_{x\in U} e(-x\theta_j)$。因 $H_U=\sum f_j v_{Uj}v_{Uj}^*$ 且 $f_j\ge0$，展开后的每项都是 $f_j f_l|v_{Uj}^*Pv_{Ul}|^2\ge0$。保留 $j=l$，得 $q^{-2}\|PH_UP\|_F^2\ge\sum f_j^2(1-|m_{Uj}|^2)^2$。平均令 $D_j=B^{-1}\sum_U |m_{Uj}|^2$，则
$$\sum_j(D_j-1/q)^2=\frac{2X Bq(q-1)}{B^2q^4}\le\frac{2X}{Bq^2}.$$
这是把组内全部有序非对角差作一次无混叠 Parseval，**不可漏掉 $1/q$ 的常数项**。因此对 $J=\{a<c_j<t\}$，$v=\sum_{j\in J} f_j^2\le4$，有 $\sum_{j\in J} f_j^2D_j\le v/q+2t\sqrt{2X/(Bq^2)}$。用 $(1-y)^2\ge1-2y$ 得 (32)。

**极限。** 在渐近应用中 $q\to\infty$。取 z 均值，令 $W=X\int_{|C|\le a}C^2$，则 $\mathbb E\delta^2=2W$，$\mathbb E v\ge2\rho-2W-o(1)$（固定 t，见混合矩 §8）。又 $X/(Bq^2)\le4/(\sigma\beta)$，$qd\ge\sigma\beta/2$ 最终成立。$u\le4/a$，故取 $a=A\sqrt d$ 时 $(u-2)^2/q\le32/(A^2\sigma\beta)+o(1)$。依次取 $\beta$ 小、t 小、A 大，使除 $\delta^2$ 外的上界三项总和小于 $\rho$，得 $\liminf W\ge\rho/(2+32/(\sigma\beta))$。原来的 $du^3$ 代价降成了 $O_{\beta,\sigma}(du^2)$，其来源为前缀矩阵对角线；尚不能直接令 $a=Ld$。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 直接构造复数矩阵、双向去均值，核对 D 的平方和以及上下界共 3321 组。有限检查也使用 $a=0$ 和直径比小于 1 的组；(32) 本身对 $a\ge0$、组内直径 $\le\beta X<X$ 均成立，只有用 $2W$ 表示截断误差时需要 $a\ge d$。

## 22. 第 22 轮：组内矩阵对角损失的局部反例 [已发现反例，非整段频谱]

检验能否仅用组内核值控制方差而去掉 $(u-2)^2/q$。令 $q=2^j\to\infty$，取实际严格递增步长 $a_i=q^2+i$，$1\le i<q$。同长窗严格递增，长度 t 的和在 $[tq^2,(t+1)q^2)$，故全部合法。$S_i\equiv i(i+1)/2\pmod q$，$0\le i<q$ 互异：若 $i>l$ 却相等，则 $2q\mid(i-l)(i+l+1)$，两因子奇偶相反且均在 $(0,2q)$，不可能。

在 $X=q^4$ 的未平移 $2X$ 格取**人为**非负频谱 $f=2\delta_0+q^{-1/2}\sum_{l=0}^{q-1}\delta_{l/q}$（指标按实际频率写）。则 $K(h)=2+\sqrt q\,1_{q\mid h}$。对这一组所有前缀，$H=2\mathbf1\mathbf1^*+\sqrt q\,1_{\rm op}$，非对角项恰为 2，与真实的 $2w_X$ 一致相差 $O(1/q)$。但
$$q^{-2}\|PHP\|_F^2=(q-1)/q=\sum_{0<f_j<1} f_j^2,\qquad (u-2)^2/q=1.$$
所以这一步的对角损失量级无法由组内非对角精度单独消去。此例中组并非正密度，f 也不是 c 的截断（在大量未占用 h 处 K 仍至少为 2）。**下一步必须检验组外的差值或频谱逼近误差**。查阅 [Yip，命题 1.11](https://arxiv.org/html/2610.01657) 的最小特征值递推，需阈值至少为负特征值绝对值的平方；本问题 $2X$ 格以 $X$ 放大后的负部上界为 M，$M^2\gg X$，仅此上界不能验证其适用条件。这里也未把三角权当成无权图。

## 23. 第 23 轮：分成增长多段时，几乎全部段内方差必须在整段高峰外 [已有严格数学证明]

设 §1 的 $T=\lceil 2X/n\rceil$，整段满足 (F)，并取 $T^2=o(n)$（可在挑选好尺度前指定这个子范围，但不能把已给的 (F) 自动搬到这个范围）。按秩把**前缀点**分为每组 H 个，末组可短，$T=o(H)$，$HT=O(n)$。令 $C_i,E_i,d_i$ 由第 i 组内部的点定义，$C_*=\sum_i C_i$，$S=\{C>L_nd\}$ 如 §20。则
$$\boxed{X\int_S\sum_i C_i^2=o(1),\qquad X\int_{S^c}\sum_i C_i^2\to 2p/3,\qquad X\int_{S^c} C_*^2=o(1).}\tag{33}$$
这里不是固定层数结论的交换极限。跨组窗口数 $O((n/H)T^2)$，正差唯一性给 $\|C-C_*\|_X^2=O(T/H)=o(1)$。各 $C_i$ 频率支撑两两不交，所以段内平方和总质量趋于 $2p/3$。又 $d_i$ 的和恰为 d，$|C_i|\le 2HT/X\ll H/n$，$\sum_i|C_i|\le\sum_i(E_i+d_i)=C_*+2d$。由 $X|S|=o(d^{-2})$ 和 $\|C_*\|_X\le1$，
$$X\int_S\sum_i C_i^2\ll (H/n)(\sqrt{X|S|}+2dX|S|)=o(HT/n).$$
这证明第一、二式；第三式用 (F) 与跨组误差。特别是每个组的对角高度虽只有 $O(H/X)$，也不能直接把所有组在 S 外的平方和换成和的平方。相反，S 内有序异组乘积总和的积分乘 X 趋于 $2p/3$，S 外趋于 $-2p/3$。这比 §20 只用共同零峰迫使的抵消更大。

## 24. 第 24 轮：峰外抵消必须遍及圆周 [已有严格数学证明]

延续 §23，记 $\nu=X\sum_i C_i^2\,d\theta$，$\omega=X\sum_{i\ne j}C_iC_j\,d\theta$（有序异组）。实际上不需 (F) 就有
$$\left\|F_K*\nu-\nu(\mathbb T)\right\|_\infty\ll K\log(2T)/T+(H+T)(T+K)/n\qquad(2\le K\le n/4).\tag{34}$$
因为非零短移位的系数全非负，且只计同组两窗，起点距离至多 H；跨零项消失，直接用 (7) 除以 X，再计方向和符号。若进一步 $HT=o(n)$，取 $K=o(T/\log(2T))$，则右侧趋零。特别是 $\nu$ 弱收敛到 $V\,d\theta$，$V=2p/3$，由每个固定非零系数趋零和三角多项式逼近即可。

**(F) 下的有符号极限。** 由 (33) 和 $\nu+\omega=XC_*^2d\theta$，在全变差范数下
$$1_{S^c}\omega=-\nu+o(1),\qquad 1_S\omega=\mu+o(1).\tag{35}$$
第二式还用 $\|C_*-C\|_X=o(1)$。故任意固定区间 J 上，S 外的异组贡献趋于 $-V|J|$，可取任意 $H/T\to\infty, HT=o(n)$，不需要 S 的边界正则性。不能把 (35) 的全变差 $o(1)$ 乘增长的 K 仍当作小量。

**空间代价。** 在 $S^c\cap\{|C_*|\le d\}$ 上 $\nu$ 的密度 $\ll X(H/n)d\ll H$。余下 $S^c$ 上 $\sum |C_i|\le C_*+2d\le3|C_*|$，故其 $\nu$ 质量为 $o(1)$；S 内亦为 $o(1)$。于是对任意固定正长 J，要承载 J 上至少一半的峰外抵消量，需要总长度 $\gg_p |J|/H$。这里用 $\omega\ge-\nu$，不把有符号质量当非负。另一方面整段峰集长 $o(T/n)$，在 $HT=o(n)$ 时远小于 $1/H$。两者位于不同集合，不构成矛盾。

## 25. 第 25 轮：严格凸前缀曲线使段内质量不能集中在多项式小集合 [引用外部定理的推论]

沿用 §23–24 的分组和 $\nu$，但先只要求 $T\le H=o(n)$，不要求 (F)。对每个 $\epsilon>0$，每个圆周可测集 U，
$$\boxed{\nu(U)\ll_\epsilon |U|^{1/3}\frac HT H^\epsilon (1+H^2/n)^{2/3}.}\tag{36}$$
外部输入是 [Cushman、Demeter、Wu，arXiv:2608.12316](https://arxiv.org/abs/2608.12316) 的严格凸曲线上三重和能量界（[v2 定理 1.1](https://arxiv.org/html/2608.12316v2)，v3 摘要亦列此结论）。已核对定理陈述及适用条件，未独立验证该论文的全证明。下面是本项目的降维与加权应用。

设第 i 组前缀数 $h_i\le H$，平移为 $s_0=0,s_1,\ldots,s_{h_i-1}$，内部步长极差 $\Delta_i$（不足两步取零）。取组内最小步长 $b_i$，单点组取 $n$。由严格递增，$(j,s_j)$ 在严格凸图像上：从 $s_j$ 减去 $j^2/4$ 后分段线性插值并按两端斜率延拓，再加回 $x^2/4$ 即可（单点直接用抛物线）。令 $r_i(l,y)$ 计有序三元组的秩和为 l、前缀值之和为 y。上述外部定理给 $\sum_{l,y}r_i(l,y)^2\ll_\epsilon H^{3+\epsilon}$。因 $0\le s_j-b_i j\le H\Delta_i$ 且 $b_i\ge n/2$，固定 y 时 l 只有 $\le1+6H\Delta_i/n$ 种可能。故普通的有序三重和能量满足
$$J_i=\sum_y\left(\sum_l r_i(l,y)\right)^2\ll_\epsilon H^{3+\epsilon}(1+H\Delta_i/n).$$
令 $Z_i=\sum_j e(s_j\theta)$，则 $\int |Z_i|^6=J_i$。因 $E_i=X^{-1}F_X*|Z_i|^2$，Fejér 核非负且积分为 1，$\int |C_i|^3\ll X^{-3}(J_i+h_i^3)\ll X^{-3}J_i$。由 Hölder，$\nu(U)\ll X^{-1}|U|^{1/3}\sum_i J_i^{2/3}$。最后用 $\sum\Delta_i\le n$ 及幂 $2/3$ 的凹性，组数 $\asymp n/H$，得 (36)。

**两项推论。** 取 $H=\lceil T\log T\rceil$。

1. 若 $T\le n^{1/2}$，则对每个固定 $b>0$，$|U|\le T^{-b}$ 都有 $\nu(U)=o(1)$（取 $\epsilon<b/3$）。当 $T\log T\cdot T=o(n)$ 且 (F) 成立时，§24 每个固定区间的负抵消量不能集中于任何这种 U。即使 (F) 不成立，$\omega\ge-\nu$ 也排除负部集中。这将 §24 的 $1/H$ 空间下界提高到任意固定负幂以上。
2. 若 $T\le n^{3/5-\xi}$，$\xi>0$ 固定，则 $|S|\ll T/n$ 给 $\nu(S)=o(1)$：当 $T>\sqrt n$，关键因子是 $(T^5/n^3)^{1/3}$，可吸收对数和足够小的 $H^\epsilon$。因此整段 (F) 下 (33)、(35) 的全变差结论也在这更宽的范围成立；(34) 在这段新增范围未必趋零，不能据此宣称弱极限均匀。

### 全局数学审计 5（第 21–25 轮）

* §21 重新以 $\sum_j D_j^2$ 检查对角项：先减去 $1/q$ 再作 Parseval，(32) 左侧须有 $1-2/q$。有限上界 $\beta^2$ 在 $\delta^2/\beta$ 之前选常数，未互换两个极限。§22 人为系数不满足完整投影，未反驳 (F) 的排除。§21 比 §18 对固定整段更强，仍差 $d^{-1/2}$ 的因子。
* §23 用前缀点分组，各组没有共用点；§19 用步长分段，允许共用切口端点。两种对角项计数不同。§24 的 $\omega$ 取有序对，负贡献与正贡献可在不同集合上抵消；(36) 只约束段内的非负和，不能将其套用到 $\mu$。对 (36) 检查两端：$\nu(\mathbb T)\to2p/3$ 与上界相容，$H^\epsilon$ 不允许舍去。第 1 项结论的 b 须先固定。
* 对原题的贡献是 §19 的可选段确有对角质量、§21 的整段改进及 §25 的频率空间约束。未证明整段 (F) 矛盾，也未从已得的子段下界推出碰撞。首个新缺口：不同组的平方和虽分散，其**和的平方**可否只在小集合上大？下一步估计 $\int_U C_iC_j$ 的组间和，保留 $i\ne j$ 的符号和两组步长斜率差；避开直接 Cauchy 带来的 $n/H$ 倍损失。

**复核记录。** `python3 -B -W error experiments/erdos357/shift_energy_check.py` 新增 756 组整数组内三重和与秩和计数、六次矩、Fejér 平滑、段内平方和及正交核验。`lake env lean experiments/erdos357/ShiftEnergy.lean`（4.33.0）通过 16 条引理，公理均仅 `propext, Classical.choice, Quot.sound`。新增 `projectedEnergy` 验证 (32) 下界中的平方展开（组间平均后可先对平方用 Jensen），`blockSquares` 验证 (33) 的逐点求和，`tripleRankWidth` 验证 (36) 的秩和宽度。未形式化外部定理及各渐近结论。

## 26. 第 26 轮：按步长斜率分组，隔离能产生短移位的异组对 [已有严格数学证明]

本节用另一种分组。设 $T=\lceil2X/n\rceil$, $T\le H=o(n)$，将 $[\lceil n/2\rceil,n]$ 切成长 H 的整数区间（末段可短），左端记 $b_i$。把前缀 $S_j$（$j\ge1$）分给 $a_j$ 所在的组，$S_0$ 独立为单点。严格递增保证每组连续且至多 H 个点，内部步长都在 $[b_i,b_i+H)$。保留空组，沿用 §23 的 $C_i,C_*,\nu,\omega$。切口至多 $O(n/H)$ 个，故仍有 $\|C-C_*\|_X^2\ll T/H$，且 $\sum_i|C_i|\le C_*+2d$、$\max |C_i|\le2HT/X$。

固定整数 $2\le K\le n/4$。令 $\mathcal R$ 包含对角及所有满足下式的有序组对（单点 $S_0$ 只计对角）：存在 $1\le r,s\le T$，$s/4\le r\le4s$，使
$$|rb_i-sb_j|\le K+(r+s)H.$$
记 $\omega_{\mathcal R}=X\sum_{(i,j)\in\mathcal R} C_iC_j\,d\theta$，故包括 $\nu$；其余为 $\omega_{\rm far}=XC_*^2d\theta-\omega_{\mathcal R}$。有
$$\boxed{\widehat\omega_{\rm far}(k)=0\quad(|k|<K),\qquad |\omega_{\mathcal R}|(U)\ll\frac{T^2H+TK}{n}\left(\sqrt{X|U|}+2dX|U|\right).}\tag{37}$$
这里 $|\omega_{\mathcal R}|$ 是全变差，U 任意可测。第一式是**未截断**时的精确消失。谱乘积中的两个非零有符号差若相加绝对值小于 K，必异号。其绝对值为长 r、s 两窗之和，各在 $[rn/2,rn]$、$[sn/2,sn]$，故 $r\le 2s+2K/n\le4s$，反向同理。与 $rb_i,sb_j$ 分别相差不超过 $rH,sH$，必在 $\mathcal R$。

固定 i 和 s，至多 $4s$ 种 r，每种要求 $b_j$ 在半径 $K/s+5H$ 的区间内，因左端等距只有 $\le 11+2K/(sH)$ 种 j。故含对角最大行度 $D\le 1+22T(T+1)+8TK/H$，可替代直接 Cauchy 的组数 $\asymp n/H$。逐点 $\sum_{\mathcal R}|C_i C_j|\le D\max |C_i|\sum_i|C_i|$，用 $\|C_*\|_X\le1$ 即得 (37)。也有 $|\omega_{\mathcal R}|(U)\le D\nu(U)$。估计覆盖全部可能贡献短移位的组对，未要求所有入选对都有实际命中。

特别取 $T^4=o(n)$、$T=o(H),\ T^3H=O(n)$、$K=\lfloor n/T^2\rfloor$。对任何 $|U|=o(T/n)$，(37) 给 $|\omega_{\mathcal R}|(U)=o(1)$。若整段 (F)，取 §20 的 S，则所有 $|k|<K$ 一致有
$$\widehat{1_S\omega_{\rm far}}(k)=R(k)+o(1),\qquad \widehat{1_{S^c}\omega_{\rm far}}(k)=-R(k)+o(1).\tag{38}$$
确实 $\|XC_*^2d\theta-\mu\|_{\rm TV}\ll\sqrt{T/H}$，且 $\mu(S^c)=o(1)$，再用第一式的精确消失。故**产生短移位的组对在峰内可忽略，峰内主质量反由全谱没有短移位的组对给出**。这澄清了截断与短移位不能交换的定量原因；两式相加为零是允许的。下一步检查带符号的峰外补偿是否必须在每个峰附近发生。

## 27. 第 27 轮：补偿的局部上下界 [已有严格数学证明]

取 §26 末参数，记 $P=XC_*^2$，$B=d\omega_{\mathcal R}/d\theta$，$G=P-B$，$G_\pm=\max(\pm G,0)$。写 $u=2DHT/X$（D 是 §26 的行度上界），$A=X(u^2/4+2ud)/K=O(T)$，因 $u\ll 1/T$ 而 $X/K\asymp T^3$。有逐点界
$$G_-\le AK,\qquad \left|B\right|\le Xu(C_*+2d).\tag{39}$$
第二式来自行度，第一式用 $uC_*-C_*^2\le u^2/4$。令 $I_r(\alpha)=\{\|\theta-\alpha\|\le r/K\}$，$m=\int_{I_{1/2}(\alpha)}G_+$。由 $F_K*G=0$，$F_K/K$ 在内圈至少 $4/\pi^2$，全局至多 1，在 $I_R$ 外至多 $1/(4K^2\|\theta-\alpha\|^2)$，故对每个中心及 $0\le b<R$ 有
$$\boxed{\int_{I_R(\alpha)\setminus I_b(\alpha)}G_-\ge 4m/\pi^2-2Ab-A/(2R).}\tag{40}$$
尾部用 (39) 对核直接积分，不付全圆组对数。若 (F) 成立，$\|1_SG-\mu/d\theta\|_1=o(1)$（(37) 及平方差界），因此右侧 m 可用 $\mu(I_{1/2})-o(1)$ 代换且左侧可限到 $S^c$，误差与中心一致。**更正**：初稿误写 $A=O(1)$，漏掉 $X/K$ 中的一个 T。因此 (40) 本身只给内外半径分别为小常数乘 $1/(TK)$ 和大常数乘 $T/K$ 的补偿环带，不能直接推出距离 $\asymp 1/K$。没有宣称对逐个趋零的小峰有相对误差控制。

即使不假设 (F)，在零频取 $|\theta|\le R_0/X$，固定 $R_0$，由 (37) 和零峰轮廓得到 $\liminf m\ge 2p^2/3$（再令 $R_0\to\infty$）。故这种局部负补偿本身与真实前缀一致。下一步用随峰数增长的非负检验函数，同时捕捉大量小峰的补偿，避免累加逐峰 $o(1)$。

## 28. 第 28 轮：所有小峰同时局部化 [已有严格数学证明]

在 §27 条件及 (F) 下，记 $U^{+a}$ 为圆周 a 邻域。存在绝对常数 c，对**所有**可测 $U\subset S$ 一致有
$$\boxed{\int_{S^c\cap U^{+c\log T/K}} G_-\ge\mu(U)-o(1).}\tag{41}$$
因此 §3 的共同小峰若含常量质量，它们迫使常量负补偿发生在总长 $O(T^4\log T/(nL_n^2))$ 内。若 $T\le n^{1/4-\xi}$，这是多项式小量；而 §25 排除了**全部异组乘积之和**的负部集中在这种集合。两者的差为 $B-\nu/d\theta$，不可忽略。

证明：§2 引用的上确界平方和给 S 至多遇到 $N\ll T^2/L_n^2$ 个 X 格。令 $l=\lceil 10\log T\rceil$，$q=\lfloor K/l\rfloor$，$J=(F_q/q)^l/\int(F_q/q)^l$。它非负、积分 1、次数 $l(q-1)<K$，故 $J*G=0$。在 $\|x\|\le1/(2q)$ 内底数至少 $4/\pi^2$，外尾 $\|x\|>2/q$ 则底数至多 $(2q\|x\|)^{-2}$。积分得尾质量 $\delta\le 4(\pi^2/64)^l/(2l-1)=O(T^{-10})$。令 $V=U^{+2/q}$，$\phi=J*1_V$，则 $0\le\phi\le1$ 且 U 上至少 $1-\delta$。于是
$$ (1-\delta)\int_U G_+\le\int\phi G_+=\int\phi G_-\le\int_{U^{+4/q}}G_-+AK|V|\delta.$$
最后一步按 V 内中心积分，用 (39)。$K|V|\ll N\log T$，所以即使用更正后的 $A=O(T)$ 仍有 $AK|V|\delta=o(1)$。$4/q\ll\log T/K$；§27 的全变差误差一次用于整个 U 即得 (41)。§25 的推导可用于这里的斜率组：每组至多 H 点，步长极差至多 H，组数 $O(n/H)$，取 $H=\lceil T\log T\rceil$（在 $T\le n^{1/4-\xi}$ 范围满足 §26）。

**精度障碍。** (39) 给可用空间上界乘密度 $O(TN\log T)$，而只需容纳常量。即使移去对数，N 也可以增长。两次局部化都无法排除补偿；按任务要求转回真实端点，研究可产生 $|k|<K$ 的组对在邻域上的正部，不能把 $G_-$ 当成 $\omega_-$。

## 29. 第 29 轮：真实窗长的最大公因数控制补偿量 [已有严格数学证明]

沿用 §26 末的 $T^4=o(n),\ T=o(H),\ T^3H=O(n),\ K=\lfloor n/T^2\rfloor$。以下常数可依赖 $T^3H/n$ 的上界。对每个中心 $\alpha$ 及 $1\le Z\le T/16$，
$$\boxed{\int_{\|\theta-\alpha\|\le 1/(2ZK)} |B|\,d\theta\ll \frac{1+\log Z}{Z}.}\tag{42}$$
这比用 (39) 估计 $G_-$ 节省 $T/(1+\log Z)$ 的因子。无需 (F)。

**长度比唯一。** 设 $L=\lfloor ZK\rfloor$。固定 $(i,j)\in\mathcal R$，取 §26 的见证 $r',s'$（对角用 $1,1$，空组和单点不产生窗）。对两组内任意两窗长 r,s，若正差 $h,h'$ 满足 $|h-h'|<L$，则 $|rb_i-sb_j|\le L+2TH$。故
$$ |rs'-r's|b_i\le T(L+K+4TH)<n/2\le b_i.$$
因为 $T^2 H=O(n/T)$。行列式为整数，只能是零。令 $g=\gcd(r,s)$，则 $(r',s')$ 是 $(r/g,s/g)$ 的正整数倍，所以
$$ |h-h'|\le \min(L,\ g(K+2TH)+2TH)\ll K\min(Z,g).\tag{43}$$
重点在于每对**实际窗长**只能借用同一个最简比，不能随意借用某个近似比。

**计数。** $s/4\le r\le4s$。固定第一窗起点、r,s，第二窗每移动一位至少增加 s，因此至多 $1+O(K\min(Z,g)/s)$ 种起点。对全部组求和时同一窗的组号唯一。又
$$\sum_{s\le T}\frac1s\sum_{r\le4s}\min(Z,\gcd(r,s))\le 4\sum_{s\le T}\sum_{j\mid s}\frac{\min(Z,j)}j\le4T\sum_{j\le T}\frac{\min(Z,j)}{j^2}\ll T(1+\log Z).$$
第一步把最大公因数自身换成所有公因数的和。总窗对数至多 $O(nT^2+nKT(1+\log Z))=O(XK(1+\log Z))$，含同窗和两种顺序。

**转为积分。** 逐点 $|B|\le W=X\sum_{\mathcal R}(E_i+d_i)(E_j+d_j)$，W 的傅里叶系数非负。$|k|<L$ 中，常数乘常数一共 $4X\sum_{\mathcal R}d_i d_j\le4DHd=O(K)$。单窗项和两同号窗项没有低频；异号两窗系数总和由上述计数乘 $2/X$ 控制。因此 $\sum_{|k|<L}\widehat W(k)\ll K(1+\log Z)$。$F_L/L$ 在所求区间至少 $4/\pi^2$，积分上界取中心零即得 (42)。这里只将未截断的非负上界 W 作低频展开。

**补回 §27 的缺失因子。** 因 $G_-\le|B|$，(42) 取 $Z=1$ 给每个长 $1/K$ 区间上 $G_-$ 积分 $O(1)$，核尾按等长区间求和为 $O(1/R)$。内圈取 $Z=1/(2b)$，故 $8/T\le b\le1/2, R\ge2$ 时
$$\int_{I_R(\alpha)\setminus I_b(\alpha)}G_-\ge 4m/\pi^2-O\big(b\log(2/b)+1/R\big).\tag{44}$$
现在固定正质量峰确实有常量补偿发生在距离 $\asymp 1/K$ 处；在 (F) 下可限到峰外。§28 容量亦可改为 $O(N\log T)$，仍有峰数损失。下一步检验 (43) 的适用上限及对数项是否可以去掉。

## 30. 第 30 轮：局部积分的对数因子不能省 [已有严格数学证明]

在 §29 条件下，若 $M\ge\sigma n$，则对 $1\le Z\le T/16$ 一致有
$$\boxed{\int_{\|\theta\|\le1/(2ZK)}|B|\,d\theta\asymp_{\sigma,\,\sup T^3H/n} \frac{1+\log Z}{Z}.}\tag{45}$$
上下界都只需步长严格递增，放弃正差唯一时按实际窗的重数定义每个 $C_i$。例如取 $[\lceil n/2\rceil,n]$ 全部整数即可实际达到此量级，未给原题反例。这里给出下界。

**不同公倍数的覆盖。** 对每个整数 $1\le g\le Z$，取窗长在 $[T/8,T/4]$ 内且为 g 的倍数的全部组内正窗。每个长度至少有 $M-O((n/H)T)\gg_\sigma n$ 个；长度数 $\gg T/g$。所有窗口和在 $(0,X)$，三角权至少 $1/3$（充分大 T）。按和的大小分成长度 $gK/4$ 的半开格。令 $\mathcal P_g$ 为同格有序窗对（允许同一窗）。平方和给
$$|\mathcal P_g|\gg_\sigma (X/g)^2/(X/(gK))=XK/g.$$
每对的两组属于 $\mathcal R$：直接取见证 $r/g,s/g$，偏差至多 $K/4+(r+s)H/g$。两窗之差小于 $ZK/4$。

不能把各 g 的窗对数直接相加。若 $g\le j\le Z$，令 $l=\operatorname{lcm}(g,j)$，交集中的两窗长都是 l 的倍数，差小于 $gK/4$。第二窗每步至少增 $T/8$，所以
$$|\mathcal P_g\cap\mathcal P_j|\ll n(T/l)^2(1+gK/T)\ll XK\,g/l^2.$$
写 $g=da,j=db,(a,b)=1$，则
$$\sum_{g\le j\le Z}g/\operatorname{lcm}(g,j)^2\le\sum_{d\le Z}d^{-1}\sum_{b\ge1}b^{-2}\sum_{a=1}^b a^{-1}\ll1+\log Z.$$
对每对窗被覆盖的重数用 Cauchy，得并集至少 $\gg_\sigma XK(1+\log Z)$ 对。B 的全部傅里叶系数非负，每对按第一窗取正、第二窗取负贡献至少 $1/(9X)$。在圆周上取帽函数 $\psi_R=(1-\|\theta\|/R)_+$，$R=1/(2ZK)$，其系数 $R\operatorname{sinc}^2(\pi kR)$（此处 $\operatorname{sinc}x=\sin x/x$）非负，在 $|k|\le ZK/4$ 至少 $4R/\pi^2$。故 $\int\psi_R B\gg_\sigma (1+\log Z)/Z$，推出 (45)。

**对真实合法列的进一步结论。** 对每个固定 $Z\ge1$，取足够小但与 Z 无关的 $\delta>0$。用 (42) 扣掉半径 $\delta R$ 的内圈，代价 $O(\delta(1+\log Z+\log(1/\delta))/Z)$。由 §11，$K\gg T^2$ 且 $T^2/K\to0$，故 $\int_{\delta R\le\|\theta\|\le R}P=o(1)$（先对 C 用 (16)，再用 $\|C-C_*\|_X=o(1)$）。因 $G_-\ge B-P$，得到
$$\liminf_n\int_{\delta/(2ZK)\le\|\theta\|\le1/(2ZK)}G_-\gg_\sigma (1+\log Z)/Z,\tag{46}$$
其中常数亦可依赖 $\sup T^3H/n$。这里先固定 Z，未把 (16) 的误差视为相对增长的 Z 一致。特别是零峰周围的补偿在每个固定缩放环带都存在，但二进 Z 求和仍收敛。

**长度比唯一性的边界实验与反例。** 偶数 $t\ge6$，取 $n=4t^6,T=2t,X=nt,K=t^4,H=2t^2,Q=3t^6$。步长依次为 $Q+j,Q+Q/t+t^2+j$ 两整块（各按 $0\le j\le t$ 递增）。若两个窗口和相等，设两块内所含步数之差为 $u,v$，则 $3t^5(tu+(t+1)v)$ 的绝对值至多 $(t+1)t^2+t(t+1)<3t^5$。故 $t\mid v$；$|v|=t$ 时 $|vt^2|>t(t+1)$ 仍不可能，只有 $u=v=0$，同长强制同起点。斜率组左端分别为 Q 和 $Q+Q/t$，见证为 $(t+1,t)$。两块各跳过首步，再取长 $t,t-1$ 的窗，和均小于 X，长度比不同，差的绝对值 $3t^5-(t-1)t^2+t\sim 3TK/2$。故 (43) 的行列式方法不能任意越过 $TK$ 量级。该合法例长度仅 $2(t+1)$，只检验有限步骤。

### 全局数学审计 6（第 26–30 轮）

* §26 矩阵含对角，$B$ 包含 $\nu$；$G$ 没有低频而 $G_-$ 可以有。§27 初稿的 $X/K$ 次数错误已经更正，保留原失效原因。§28 只需要多项式大小的 A。§29 依靠真实端点补回了足够的积分界；§30 独立给出同量级下界。
* (42)、(45) 都在按重数计数的稠密非合法序列上成立；(46) 才用 (16) 和合法列的跨组二范数。环带给的是可求和下界。§28 对任意 U 的结论仍有峰数损失，不能用零峰结论替代所有移动小峰。没有据此把 §21 的整段阈值改为 $Ld$。
* 下一步从零中心转到多中心：对相隔 $1/K$ 的频率，联合估计实际窗对相位 $e(\alpha(h-h'))$，检验是否能把 (42) 逐中心相加产生的线性损失降下来。原题仍缺从已有 §19 对角质量到窗口碰撞的独立论证。

**复核记录。** `python3 -B -W error experiments/erdos357/shift_energy_check.py` 全部通过，新增 24 组有非零 G 的格点核验（含低频与核卷积消失、逐点界），22209 个实际窗对行列式及 22209 个并集窗对核验，其中 16752 个重复覆盖，另有 30 组合法边界反例。格点斜率和覆盖测试允许非唯一，未用它们验证合法性推论。`lake env lean experiments/erdos357/ShiftEnergy.lean`（Lean 4.33.0）通过 20 条有限引理，全部公理仅 `propext, Classical.choice, Quot.sound`。本次新增 `localCap`、`slopeDetBound`、`slopeDetZero`、`coverSecondMoment`；整数绝对值先展开上下界后再用 `omega`。仅覆盖 (39) 配方、行列式估计与整性、有限平方和；未形式化窗口枚举、傅里叶分析、解析极限或原题。

## 31. 第 31 轮：固定移位的唯一配对给多中心平方和增益 [已有严格数学证明]

保留 §29 的参数，**现在需要正差唯一性**。记 $b_k=\widehat B(k)$，$\Lambda(w)=1+\log\log(e+w)$。对 $1\le Y\le T/32$，$w=\min(Y,T/Y)$，有
$$\boxed{\sum_{YK\le |k|<2YK}b_k^2\ll K/\Lambda(w).}\tag{47}$$
这是斜率分组后保留的组对的短移位平方和；没有把它误作全部 $R(k)$。在 $|k|<K$ 时二者只差跨组窗的影响，(47) 针对的是更外侧的频带。

**第一步：固定 k 与一整带的两种预算。** 因 $0\le b_k\le\widehat P(k)\le\int P\le1$，对任意窗长集合 $D\subset[1,T]$，只计第一窗长度 $r\in D$ 在单个 k 的贡献至多 $2n|D|/X\ll |D|/T$：给定有符号第一窗后第二窗的有符号差已知，只能有一个。另一方面 §29 给每对窗长 $r=ga,s=gb$，$g=\gcd(r,s)\ge cY$（c 固定），$a/4\le b\le4a$。在整带内，给定第一窗后第二窗有 $O(YK/s)$ 种可能，因 $K\gg T$。对 b 求和，用 $\sum_{a/4\le b\le4a}1/b\ll1$，故每个固定 $(g,a)$ 在整带对 $\sum b_k$ 的贡献至多
$$O\left(\frac{KY}{Tg}\right),\qquad 1\le a\le T/g.\tag{48}$$
将 g 从 $cY$ 求至 T 给 $O(K)$，只计 $g>Y\sqrt w$ 给 $O(K/\sqrt w)$。

**第二步：乘积长度的质因子。** 只需考虑 w 充分大。令 $U=\lfloor w^{1/4}\rfloor$，$\lambda=\sum_{p\le U,\ p\text{ prime}}1/p\gg\Lambda(w)$（将调和和上界为有限 Euler 乘积再取对数）。对这些素数的任一子集 $\mathcal P$，记 $v(m)=\sum_{p\in\mathcal P}1_{p\mid m}$，$l=\sum_{p\in\mathcal P}1/p$。每个整数 $N\ge U$ 上
$$\frac1N\sum_{m\le N}(v(m)-l)^2\le l+2lU/N\le3l.$$
直接展开：二阶非对角整除密度至多 $1/(pq)$，一阶均值至少 $l-U/N$。下文未标集合的 v 用全部这些素数。

例外长度 $v(r)>3\lambda/2$ 只有 $O(T/\lambda)$ 个，因而在每个 k 上的贡献 $O(1/\lambda)$。其余长度写作 $r=ga$。只需 $cY\le g\le Y\sqrt w$。若 $v(g)<7\lambda/8$，按二进区间计数，每个 $[D,2D)$ 中只有 $O(D/\lambda)$ 个这样的 g（对 $[1,\lfloor 2D\rfloor]$ 用方差）。故按 (48) 贡献 $O(K/\lambda)$。若 $7\lambda/8\le v(g)\le3\lambda/2$，则从素数集中删去整除 g 的素数，所删倒数和至多 $\sum_{j\le 2\lambda}1/j=o(\lambda)$。剩余集合的均值参数至少 $7\lambda/8$，而 a 在其中至多有 $3\lambda/2-7\lambda/8=5\lambda/8$ 个素因子。因 $T/g\ge\sqrt w$，方差界给每个这样的 g 至多 $O(T/(g\lambda))$ 种 a。再用 (48) 求和得 $O(K/\lambda)$。$v(g)>3\lambda/2$ 已被例外长度包含。

所以非例外部分的整带一范数 $O(K/\lambda)$，例外部分逐点 $O(1/\lambda)$，总一范数 $O(K)$ 且逐点至多 1。两部分分别乘总系数再相加即得 (47)。这是两种预算相结合的地方：只做整带计数会漏掉例外长度在逐点上的稀疏性。

**多中心推论。** 令 $1\le Z\le T/16$，$L=\lfloor ZK\rfloor$，$A_L=(F_L*B)/L$。对任意两两相距至少 $1/L$ 的 N 个中心 $\alpha_i$（特别是 $1/K$ 分离）有
$$\boxed{\sum_i |A_L(\alpha_i)|\ll \sqrt{\frac{N(1+\log Z)}{Z\Lambda(Z)}}.}\tag{49}$$
先将 (47) 按二进 Y 相加（最后不满的带可用 $Y=Z/2$ 覆盖，$|k|<2K$ 平凡处理）。$Z^{1/2}\le Y\le Z^{3/4}$ 以外也要计：仅 $Y<\exp(\sqrt{\log Z})$ 或 $T/Y<\exp(\sqrt{\log Z})$ 的 $O(1+\sqrt{\log Z})$ 个带用 $O(K)$，其余 $\Lambda(w)\gg\Lambda(Z)$，故 $\sum_{|k|<L} b_k^2\ll K(1+\log Z)/\Lambda(Z)$。在各中心取长 $1/L$ 的不交区间，用 §2 的上确界积分不等式、导数 Parseval，得 $\sum_i|A_L(\alpha_i)|^2\ll L\int|A_L|^2\le L^{-1}O(\sum_{|k|<L} b_k^2)$。Cauchy 即得 (49)。

**边界。** 单中心平凡上界 $O((1+\log Z)/Z)$ 来自 §29 对低频系数求和。若 $N\asymp Z/(1+\log Z)$ 且 $Z\to\infty$，直接相加只给 $O(1)$，现在 (49) 给 $o(1)$。这里先对 B 作带符号卷积再取绝对值，不能直接控制 $G_-$；而 (41) 也未限制所有峰只占这么少的中心。下一步考察 $G_-$ 与这种带符号检验间的误差，特别是峰外 B 的负部。

`lake env lean experiments/erdos357/ShiftEnergy.lean`（4.33.0）22 条有限引理通过，新增 `bandSquareBudget`（两部分逐点估计的求和）、`primeCountVariance`（由两阶原点矩到中心矩），公理仅 `propext, Classical.choice, Quot.sound`。`python3 -B -W error experiments/erdos357/shift_energy_check.py` 新增 1280 组素数子集有理矩、四个稀疏合法两块例上 1994 个移位系数（其中 $|k|\ge K$ 的 898 个），实验核对有限代数与配对预算，不验证渐近速率。

## 32. 第 32 轮：多中心上界传给绝对值及补偿量 [已有严格数学证明]

沿用 §31，$J_i=\{\|\theta-\alpha_i\|\le1/(2L)\}$。则
$$\boxed{\sum_i\int_{J_i} G_-\le\sum_i\int_{J_i}|B|\ll \frac NZ+\sqrt{\frac{N(1+\log Z)}{Z\Lambda(Z)}}.}\tag{50}$$
关键是 §29 逐项非负的上界 $W=X\sum_{\mathcal R}(E_i+d_i)(E_j+d_j)$。因为 $E_i+d_i=C_i+2d_i$，W 与 B 的差除常数外是各 $C_i$ 的线性组合。每个 $C_i$ 的所有频率绝对值至少 $n/2>L$，所以精确有
$$\frac{F_L*W}L=A_L+\frac{4X}L\sum_{\mathcal R} d_i d_j=A_L+O(1/Z).$$
在 $J_i$ 上核除以 L 至少 $4/\pi^2$，用 $G_-\le|B|\le W$、(49) 即得。对没有分离假设的任意 N 个长 $1/L$ 区间的**并集**亦成立：用等长 L 格覆盖，至多 $2N$ 个格（忽略端点），不同格中心自动分离。这里没有对截断函数套用其原频谱公式。

因此 $Z\to\infty$ 时承载固定正量的 $G_-$ 至少需要 $\gg Z\Lambda(Z)/(1+\log Z)$ 个这种格，较 (42) 逐格累加多了无界因子 $\Lambda(Z)$。这个改进仍不足以排除 (F)：即使只在零峰处，半径 $1/K$ 的环带也有 $\asymp Z$ 格可用；(41) 的邻域更宽。下一步检验能否把 (47) 在不同公因数尺度上的增益相加到 $O(K)$ 总平方和，或从允许的粗分布中辨认真实窗对的障碍。

## 33. 第 33 轮：同时给两个窗长加乘法权 [已有严格数学证明]

在 §31 的假设下可将 (47) 中的 $\Lambda(w)$ 提高为 $\log^{1/5}(ew)$：
$$\boxed{\sum_{YK\le |k|<2YK} b_k^2\ll K\log^{-1/5}(ew),\qquad \sum_{|k|<ZK} b_k^2\ll K\log^{4/5}(eZ).}\tag{51}$$
因 $\sum_{j\le m}(1+j)^{-1/5}\ll(1+m)^{4/5}$，第二式由第一式按二进区间求和（在 $Y=\sqrt T$ 两侧分别从较小端与较大端数，若 $Z>\sqrt T$ 则 $\log T\le2\log Z$）。于是 (50) 右侧可改为
$$\frac NZ+\sqrt{N/Z}\,\log^{2/5}(eZ).\tag{52}$$

**乘法均值。** 写 $U=\sqrt w$，$\Omega_U(m)$ 计不超过 U 的素因子个数，按重数。对固定 $0<z<2$，$f_z(m)=z^{\Omega_U(m)}$ 完全积性，且 $x\ge U\ge2$ 时
$$\sum_{m\le x} f_z(m)\ll_z x\log^{z-1}(eU).\tag{53}$$
给出细节。$\sum_{p^j\le y,j\ge1} f_z(p)^j\log p\ll_z y$：$j=1$ 用 Chebyshev 界 $\sum_{p\le y}\log p\ll y$（对 $\binom{2m}m$ 的大素因子分段求和可得）；$j\ge2$ 取 $\max(1/2,\log_2 z)<s<1$，用 $y^s\sum_p\sum_{j\ge2}(\max(z,1)/p^s)^j\log p\ll_z y^s$。展开 $\log m=\sum_{p^j\mid m}\log p$，得 $\sum_{m\le x}f_z(m)\log m\ll_z x\sum_{l\le x} f_z(l)/l$。此外 $\sum_{m\le x}f_z(m)\log(x/m)\le x\sum_{m\le x}f_z(m)/m$。两式相加后用 Euler 乘积，
$$\sum_{l\le x} f_z(l)/l\le\prod_{p\le x}(1-f_z(p)/p)^{-1}\ll_z\log(ex)\log^{z-1}(eU).$$
最后一步的 $\sum_{p\le y}1/p=\log\log(ey)+O(1)$ 下界见 §31；上界将 $1/p$ 换为 $p^{-1-1/\log y}$，总误差由 Chebyshev 界分部求和为 $O(1)$，再用 $\log\zeta(1+1/\log y)\le\log(1+\log y)$。除以 $\log x$ 得 (53)。

**两端的代价。** 取 $z=9/11$。在 $b_k$ 的每个窗对权重上再乘 $f_z(r)f_z(s)$ 得 $b_k^+$，乘其倒数得 $b_k^-$。则 $b_k^2\le b_k^+b_k^-$。用 $2uv\le u^2+v^2$ 和任一端固定后另一端唯一，
$$ b_k^-\ll T^{-1}\sum_{r\le T} f_{z^{-2}}(r)\ll \log^{z^{-2}-1}(eU).$$
这里 $z^{-2}<2$。整带估计 $b_k^+$ 时，先丢弃 $g>Y\sqrt w$ 的部分，代价 $O(K/\sqrt w)$（权至多 1）。其余按 $r=ga,s=gb$，用 (48) 求 b 之前的计数，整带贡献至多常数乘
$$\frac{KY}T\sum_{cY\le g\le Y\sqrt w}\frac{f_{z^2}(g)}g
\sum_{b\le T/g}\frac{f_z(b)}b\sum_{a\le\min(4b,T/g)}f_z(a).$$
令 $V=T/g\ge U$。内两重和 $\ll V\log^{2z-2}(eU)$：当 $b\ge U$ 两次用 (53)；当 $b<U$ 用 (53) 的同一证明把 U 换为 $4b$（若 $4b>U$ 则仍用 U），从而 $\sum_{a\le4b} f_z(a)\ll b\log^{z-1}(eb)$，再分二进段求和，每段 $b\asymp D$ 至多 $O(D\log^{2z-2}(eD))$。最后 $g\ge cY\ge U$（w 足够大），分二进段用 (53) 得 $\sum_{g\ge cY} f_{z^2}(g)/g^2\ll Y^{-1}\log^{z^2-1}(eU)$。合并指数
$$z^{-2}-1+2z-2+z^2-1=-1964/9801<-1/5.$$
所以 (51) 成立，有界 w 用 §31 的平凡界。此方法已利用两个端点长度，但总平方和离 $O(K)$ 仍有对数幂损失；下一步检验只保留每个移位上的唯一配对和每对窗长的整带上界是否可能消除它。

## 34. 第 34 轮：逐移位唯一配对与窗长预算不足以给总 $O(K)$ [松弛模型反例]

对足够大的 T，取偶数 n 使 $T^4=o(n)$，$X=nT/2$，$K=\lfloor n/T^2\rfloor$。标签 $(r,i)$ 表示长度、起点，$T/8\le r\le T/4$，$0\le i<\lfloor n/4\rfloor$。人为给各正移位 k 指派有序标签对，$\beta_k$ 为配对数量除以 X。施加下列条件，其中间隔 T 比此范围内由窗长直接得到的间隔更强：

* 每个 k 的两端分别都不重复，每对标签至多使用一次；负 k 可作反向。
* 每对长度 $r,s$ 只在 $k\le K\gcd(r,s)$ 出现。固定任一端标签和另一端长度，所有允许的 k 至少相隔 T，因此每个长 V 的区间至多 $1+V/T$ 个。固定 k 和两长度时，起点配对保序。

即使如此仍可有
$$\boxed{\sum_{K\le k<TK/16}\beta_k^2\gg K\log\log T.}\tag{54}$$
该模型没有同时实现 $k=W(j,s)-W(i,r)$ 的步长列。以下给出构造。

取二进 $Y_0\le Y\le T^{1/3}$，$Y_0$ 为充分大固定常数。以长度为顶点，连接 $r<s$ 且 $4Y\le\gcd(r,s)<8Y$ 的边。边数 $\asymp T^2/Y$：对各 g 写 $r=ga,s=gb$，$a,b$ 位于长 $T/(8g)$ 的区间，互素有序对占正比例。直接扣掉同时被 $d\ge2$ 整除的对，主项至多 $\sum_{d\ge2}d^{-2}<1$ 倍，误差 $O((T/g)\log(T/g))$；再除以 2。记度数为 $d_r$，则
$$\sum_r d_r^2\ll(T/Y)^2\sum_{4Y\le g,h<8Y} T/\operatorname{lcm}(g,h)\ll T^3\log(eY)/Y^2.$$
最后用 $\gcd(g,h)\le\sum_{l\mid g,h}l$。删除所有接触度数大于 $C(T/Y)\log(eY)$ 的顶点的边，C 足够大则还剩 $E\gg T^2/Y$ 条，最大度 $D\le C(T/Y)\log(eY)$。

贪心给边着至多 $2D$ 种颜色（相邻边不同色）。取 $Y_0$ 大使 $2D\le T$，颜色编号 $0\le c<T$。令 $J=\lfloor YK/T\rfloor$，每条颜色 c 的边 $r<s$ 在 $k=YK+c+tT$，$0\le t<J$ 上，指派全部 $(r,i)\to(s,i+t)$，$0\le i<\lfloor n/8\rfloor$。$J=o(n)$，各 k 位于 $[YK,2YK)$。不同 Y 不重用长度对，前述条件直接满足。每带 $\sum\beta_k\gg EJ/T\gg K$，但支撑至多 $2DJ\ll K\log(eY)$，故平方和至少 $\gg K/\log(eY)$。按二进 Y 相加得到 (54)。若每对另乘任意 $[1/9,1]$ 的权重，结论仍成立。

这排除了仅从 §31–33 使用的逐移位匹配与两长度预算得到总 $O(K)$ 的可能。下一步利用同一个起点、不同长度窗口的增量必须来自同一串严格递增步长，直接检验此例的短等差移位。

## 35. 第 35 轮：同起点不同窗长的增量排除整个等差指派 [已有严格数学证明]

沿用 §34 单个 Y 的任意长度边集（$E>0$ 条，最大度 D），但现在用**真实** $W(i,r)=S_{i+r}-S_i$。对每条边 $e=(r,s)$ 任意给定 $A_e\subset[YK,2YK)\cap\mathbb Z$，$|A_e|\le J=\lfloor YK/T\rfloor$。令 N 为满足 $W(j,s)-W(i,r)\in A_e$ 的全部 $(e,i,j)$ 数，不限制 i,j 间的关系。对任意整数 $V\ge1$，令
$$\mathcal D_V=\bigcup_e\big((A_e-A_e)\cap[1,VT]\big).$$
则仅凭整数步长严格递增，
$$\boxed{\frac{N}{nEJ}\ll J^{-1}+V^{-1}+\frac{D}E V|\mathcal D_V|.}\tag{55}$$
这里仅取**同一条边内部**的差再并集。各边的 A 可以有完全不同的初相，所有合法起点均允许；正差唯一性尚未用到。

固定 e,i，把命中的 j 递增排列，移位随之严格递增。在每列中，末项及与下一项移位差超过 $VT$ 的项至多 $1+YK/(VT)$，总共 $O(nE(1+J/V))$。余下项和下一项的 j 相距 $u\ge1$，故
$$us\le W(j+u,s)-W(j,s)=W(j+s,u)-W(j,u)\in\mathcal D_V.$$
由于 $s\ge T/8$，$u\le8V$。对固定 j,u，右侧增量随 s 每步至少增加 u。因此每个 j 至多有 $8V|\mathcal D_V|$ 种可能的 s，每种至多 D 条边，每条边至多 J 个 i（给定 k 后 $W(i,r)$ 唯一确定起点）。求和即得 (55)。同一证明允许每列只取部分窗口，或要求窗各自在 §26 的斜率组内。

**应用。** 对 §34 每条边指派的等差移位集，即使允许重新挑选所有 i,j，仍有 $|\mathcal D_V|\le V$。取 $V=\lceil(E/D)^{1/3}\rceil$ 得
$$N/(nEJ)\ll J^{-1}+(D/E)^{1/3}\ll J^{-1}+(\log(eY)/T)^{1/3}=o(1).\tag{56}$$
这对 §34 的所有 Y 一致。每个 k 的真实窗对数除以 X 至多 1（此步用正差唯一性）。因此在**各边各自指派的移位内**，归一化系数的平方和至多其一范数，至多 $O(K(J^{-1}+(\log(eY)/T)^{1/3}))$，所有二进 Y 相加为 $o(K)$。模型给的则是 $\gg K\log\log T$。不能将此处“各边各自指派”放宽成所有边均可用所有颜色；混色时 $\mathcal D_V$ 可能很大。

### 全局数学审计 7（第 31–35 轮）

1. §31、§33 固定移位一端唯一配对，分别用例外集合和完全积性权，二者独立。检查 (53) 的素数幂收敛需 $z^{-2}<2$，$9/11$ 满足，合并指数小于 $-1/5$。对 $|k|\ge K$ 控制的是筛选后的 $b_k$，不能套给全部 $R(k)$。§32 用的是 $W-B$ 的频率间隙，未给 $|B|$ 本身假设该间隙。
2. §34 的标签刻意不带共享前缀和，未给原题反例。§35 对固定 e,i 按第二起点排序，再换成固定 j,u 计不同 s，避免误认为不同长度的滑动增量独立。重选起点不能修复该模型。另一方面，对无结构的 $A_e$，(55) 的 $V|\mathcal D_V|$ 项可能大于 E/D，故仍未得到全带的 $O(K)$。本轮得到的是可检验的真实端点障碍。
3. 整段 (F) 仍未排除；即便 $O(K)$ 成立，(52) 中格数达到 Z 时仍可有常量补偿。§19 已得到的可选段对角下界仍未与合法性矛盾。下步把 (55) 的差集大小改为按差重数、度数及起点加权的计数，检查大量颜色混用时是否仍可排除平方和集中。保留同时寻找正密度合法构造的目标。

**复核记录。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（Lean 4.33.0，提交 `d8b18978322de05a8f3dba51ef03cf5461676c17`）25 条有限引理全部通过。新增 `weightExponent`（§33 的有理指数）、`incrementExchange`（窗增量交换）、`incrementSeparation`（给定相隔 u 的步长差至少 u，推得长度相差 h 的两个增量至少相差 hu）。`#print axioms` 中 `incrementExchange` 仅 `propext`，其余 24 条为 `propext, Classical.choice, Quot.sound`。未形式化完整的加权求和、估计 (55) 的计数、极限或原题。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 通过；在之前的 24 组格点上新增 W 的非负上界及低频常数核验，1994 个合法移位系数新增有理乘法权与 Cauchy 核验。另有 3066 条松弛图边着色核验，72 组真实递增步长端点检验（允许窗口和重复），其中近邻 13204 项、末项或大间隔 56054 项。有限核验不涉及渐近常数。

## 36. 第 36 轮：在移位小区间内计所有命中对，允许任意混色 [已有严格数学证明]

仍令 $W(i,r)=S_{i+r}-S_i$。取任意 E 个有序长度对 $e=(r,s)$，只要求 $s\ge R\ge1$；可有 $r=s$。对每条边任给移位集 $A_e$，记 $A=\bigcup_e A_e$。可进一步任意删去部分命中。对长 $VR$ 的半开区间 I，$V\ge1$，记 $N_I$ 为其中保留的真实命中 $k=W(j,s)-W(i,r)\in I\cap A_e$ 的数量。对任意合法列有
$$\boxed{N_I\le nE+n\sqrt{EV}\,|A\cap I|.}\tag{57}$$
这里没有对每条边的移位数或不同边的交叠作限制。关键是把 §35 的相邻命中换成**同一行所有命中对**，并利用正差唯一性把另一端的度数也去掉。

具体地，行标为 $(e,i)$，一行内固定 k 最多一个 j。给各命中非负权 $q_{e,i,j}$，记各行权和为 $z_{e,i}$。对第二窗起点 j、步数 u、长度 s 写 $d_{j,u,s}=W(j+u,s)-W(j,s)$。对 $k<l$ 定义 $m_{j,u}(k,l)$ 为满足 $d_{j,u,s}=l-k$、$W(i,r)=W(j,s)-k$ 且两个命中均保留的 $q_{e,i,j}q_{e,i,j+u}$ 之和。则
$$\sum_{e,i} z_{e,i}^2=\sum q_{e,i,j}^2+2\sum_{k<l\in A\cap I}\sum_{j,\,1\le u\le V} m_{j,u}(k,l).\tag{58}$$
因 $us\le l-k<VR$，上述 u 范围足够。对固定 $j,u,k,l$，§35 的增量严格递增给至多一个 s；这时 $W(j,s)-k$ 也固定，**正差唯一性在所有长度之间**给至多一个 $(i,r)$。所以 m 至多含一项，不再付度数 D。特别地，若 $q_{e,i,j}\le f(k)$，(58) 的非对角部分至多 $2nV\sum_{k<l}f(k)f(l)$。它也可按 $l-k$ 分组为带真实端点指示的差重数。只有严格递增而不要求正差唯一时，这一步未必成立。

取权全为 1，$m_I=|A\cap I|$。行数至多 $nE$，故 $N_I^2\le nE(N_I+nV m_I(m_I-1))$。解二次不等式即得 (57)。若移位带长 L，切成 $\lceil L/(VR)\rceil$ 个区间（末个可短），得
$$\boxed{N\le nE\left\lceil\frac L{VR}\right\rceil+n\sqrt{EV}\,|A|.}\tag{59}$$
有限检查：步长 $180,\ldots,195$ 的 136 个正差互异，取 $2\le s\le8,1\le r\le9,1\le u\le3$，22680 个 $(j,u,k,l)$ 全互异。改成 $30,\ldots,45$ 有 6 个重复正差，22680 项只得 21630 个键，最大重数 2。下一步将 (59) 用于所有大系数所在的移位集。

## 37. 第 37 轮：筛选后所有移位带平方和降到 $O(K)$ [已有严格数学证明]

沿用 §26、29 的 $T^4=o(n)$、$T=o(H)$、$T^3H=O(n)$、$K=\lfloor n/T^2\rfloor$，$b_k=\widehat B(k)$。对 $1\le Y\le T/16$ 写 $\mathcal I_Y=[YK,2YK)\cap[0,TK/16)$。则
$$\boxed{\sum_{k\in\mathcal I_Y} b_k^2\ll K/\sqrt Y,\qquad \sum_{|k|<TK/16} b_k^2\ll K.}\tag{60}$$
实际上对任意 $A\subset\mathcal I_Y$ 同时成立
$$\sum_{k\in A} b_k\ll \frac K V+\sqrt{V/Y}\,|A|\qquad(1\le V\le Y).\tag{61}$$
这里 $A$ 可由系数自身决定。未要求不同窗长用不同移位，也不限制颜色。

证明：在这个范围，谱中两窗必异号，按正差较大的窗口作为第二窗。两种符号放置和三角权至多给每对 $2/X$。按 $R\le s<2R$（$R=1,2,4,\ldots\le T$）分第二窗长，§29 的行列式给 $r\le4s$、$\gcd(r,s)\ge cY$，c 为正常数。所需有序长度对数
$$ E_R\le\sum_{g\ge cY}\lfloor8R/g\rfloor\lfloor2R/g\rfloor\ll R^2/Y.$$
不把斜率组编号计入边数：组由实际窗口唯一确定，不满足组对限制的命中可删除。用 (59)，因 $YK/(VR)\ge K/T\to\infty$，该层贡献
$$\ll\frac nX\left(\frac{R^2}{Y}\frac{YK}{VR}+\frac R{\sqrt Y}\sqrt V\,|A|\right)\ll\frac RT\left(\frac K V+\sqrt{V/Y}\,|A|\right).$$
几何求和得 (61)。另由每行在带内至多 $1+YK/R$ 个命中，求和得 $\sum_{\mathcal I_Y} b_k\ll K$。正差唯一性给 $0\le b_k\le1$。

取 $A=\{k\in\mathcal I_Y:b_k>t\}$，$0<t\le1$。令 (61) 隐常数为 $C\ge1$。若 $t\ge2C/\sqrt Y$，取实数 $V=Yt^2/(4C^2)$，后项至多 $t|A|/2$。故尾质量 $\sum_{b_k>t}b_k\ll K/(Yt^2)$，较小 t 用总质量 $O(K)$。于是
$$\sum_{\mathcal I_Y} b_k^2=\int_0^1\sum_{k\in\mathcal I_Y,\ b_k>t}b_k\,dt\ll K\int_0^1\min(1,1/(Yt^2))\,dt\ll K/\sqrt Y.$$
按二进 Y 求和，负移位对称，$|k|<K$ 用逐点界，得 (60)。这也表明 §34 的 $\gg K\log\log T$ 无法在真实窗口上靠任意混色恢复。§33 的对数幂方法不再需要。

**限制。** 若去掉斜率筛选，外带没有 $\gcd(r,s)\ge cY$，从而缺失 $E_R$ 中的 $1/Y$。因此 (60) 没有推给全谱的 $R(k)$。下一步检验 (60) 对局部补偿的含义，及是否能比 $1/K$ 尺度的常量空间再强。

## 38. 第 38 轮：多中心积分达到与零峰相同的量级 [已有严格数学证明]

令 $1\le Z\le T/16$，$L=\lfloor ZK\rfloor$，$U$ 为任意 N 个长 $1/L$ 的区间之并。写 $a=N/Z\le1$。在 §37 条件下，
$$\boxed{\int_U G_-\le\int_U |B|\ll a\log(e/a).}\tag{62}$$
尤其当 $Z\to\infty$ 时，即使任意选择 $o(Z)$ 个格，也承载不了常量负补偿。这比 (52) 多去掉最后的对数幂。总长度的量级不能继续提高：§27、29 已在零峰周围 $O(1/K)$ 长的环带给出常量下界。

证明：令 $U'$ 为 U 的 $1/(2L)$ 邻域，$|U'|\le2N/L\ll a/K$。用 §29 的非负上界 W 和 §32 的低频常数项，
$$\int_U |B|\ll\int_{U'} F_L*W\le O(K|U'|)+\int_{U'}|F_L*B|.$$
首步由任意 $x\in U$ 时 $\int_{U'}F_L(y-x)dy\ge4/\pi^2$。将 $F_L*B$ 按 $|k|<K$ 和 §37 的二进带分开。低频部分上确界 $O(K)$。每个 Y 带的上确界 $O(K)$（一范数），二范数 $O(\sqrt K Y^{-1/4})$（(60) 和 Parseval），故在 $U'$ 上绝对积分至多
$$O\left(\min\{a,\sqrt a\,Y^{-1/4}\}\right).$$
在 $Y\le a^{-2}$ 采用第一项，其后按几何级数求和即得。未把全部频谱绝对值与其低频投影作逐点比较。

**独立下界。** 取 N 个相邻格在零点附近共长 $N/L\ge a/K$，其中包含半径 $a/(2K)$ 的中心弧。§30 的 (45) 取 $Z'=1/a\le T/16$，给 $\int_U |B|\gg a\log(e/a)$。若固定 a 再取极限，(46) 对 $G_-$ 也给此量级。因此 (62) 对任意格并的统一量级已饱和。需要另查分散峰的补偿，不能再仅用覆盖总长度。

## 39. 第 39 轮：分散中心处的平方和与常数背景 [已有严格数学证明]

同 §38，但中心 $\alpha_i$ 两两圆周距离至少 $1/K$，不限制 N。记 $A_L=(F_L*B)/L$，$c_W=4X\sum_{\mathcal R}d_i d_j\ll K$。则
$$\boxed{\sum_i|A_L(\alpha_i)|^2\ll Z^{-3/2},\qquad \sum_i\int_{\|\theta-\alpha_i\|\le1/(2L)}|B|\ll N/Z+\sqrt N/Z^{3/4}.}\tag{63}$$
当 $N\ge\sqrt Z$ 时绝对值积分上界为 $O(N/Z)$，不再有 §38 的对数。若 $N/\sqrt Z\to\infty$，则所有中心的有符号平均绝对值之和 $o(N/Z)$，在 $N\asymp Z$ 时仍趋零。更准确地，对非负上界 W 的同一平均，所有点到常数 $c_W/L$ 的误差绝对值之和为 $O(\sqrt N/Z^{3/4})$。

证明：同 §38 切频带。记 $P_Y$ 为 $F_L*B$ 的第 Y 带。中心间距至少 $1/K$，可在各点取长 $1/(2YK)$ 的不交区间。用 §31 的采样界，但按每一带的实际次数 $\le2YK$，得
$$\sum_i |P_Y(\alpha_i)|^2\ll YK\int |P_Y|^2\ll K^2\sqrt Y.$$
$|k|<K$ 部分给 $O(K^2)$。对采样向量的二范数用三角不等式，$\sum_{Y\le Z,\ Y\text{ 二进}}Y^{1/4}\ll Z^{1/4}$，再除以 L 即得第一式。第二式用 §32 的精确背景、核下界及 Cauchy。这里中心分离比 §31、32 的 $1/L$ 强，不能对相邻格直接套用。

**新的精度障碍。** 即便 $N\asymp Z$ 时 $A_L$ 可忽略，非负上界 W 仍付 $Nc_W/L$。需要核查这个常数到底有多大，能否通过改用负部实际来源消去。还要区分 (41) 需要的 $1/K$ 乃至更宽的邻域与此处 $1/(ZK)$ 的窄格。

## 40. 第 40 轮：非负上界的背景项确实达到 K 阶 [已有严格数学证明]

若 $M\ge\sigma n$，保留 §37 的尺度和分组，则
$$\boxed{c_W=4X\sum_{(i,j)\in\mathcal R} d_i d_j\asymp K.}\tag{64}$$
下界常数可依赖 $\sigma$，上界常数亦可依赖 $\sup T^3H/n$。这里不需正差唯一，只数实际窗口。即使将 $\mathcal R$ 缩小到只含真正有 $|h-h'|<K$ 的组对，下界仍成立。

用 §30 的 $g=1$ 格子，得 $\gg_\sigma XK$ 个长 $r,s\in[T/8,T/4]$ 的组内有序窗对，$|h-h'|<K/4$。其中 $\gcd(r,s)>D_0$ 的窗对至多
$$\ll n\sum_{g>D_0}(T/g)^2(1+K/T)\ll XK/D_0.$$
故取大固定 $D_0$ 后仍有 $\gg_\sigma XK$ 对。对于固定两组，§29 的行列式使所有这些窗长对的最简比相同，最大公因数不超过 $D_0$ 则只有至多 $D_0$ 种长度对。若两组分别有 $h_i,h_j$ 个前缀，每种长度对至多有 $h_i h_j$ 种起点选择。所以 $\sum_{\mathcal R}h_i h_j\gg_\sigma XK$，由 $d_i=h_i/X$ 即得。上界见 §29。

**只控制补偿时。** 因 $G_-\le B_+$，逐项改用 $W'=X\sum_{\mathcal R}(E_i E_j+d_i d_j)\ge B_+$ 可使背景常数减半，仍有 $F_L*W'=F_L*B+c_W/2$。当 $N\asymp Z\to\infty$，§39 给出 $\sum_i(F_L*W')(\alpha_i)/L=Nc_W/(2L)+o(1)\asymp1$。这是这些上界函数的严格障碍，**没有给 $G_-$ 本身任何这样的下界**。

### 全局数学审计 8（第 36–40 轮）

1. (58) 的键含两个实际移位，只有 $l-k$ 不够。固定 $j,u$ 后先求 s，再用 $W(j,s)-k$ 求第一窗。核对行数为 $nE$ 以内（非空窗起点至多 n），u 的选择至多 V；若不给跨长度唯一性，多解的有限例已见 §36。按行同时数全部命中而非相邻命中，是消除 §35 的度数损失所必需的步骤。
2. (60) 不需要各带不相交之外的相位独立；$Y=1$ 用总质量，$Y$ 大时用任意移位集合得到尾质量，低于 $2C/\sqrt Y$ 用 $O(K)$。长度层是按第二窗长分，$E_R$ 计有序长度对，三角权只作上界。实数阈值和取整只影响绝对常数。筛选后 $O(K)$ 的量级由 $|k|<K$ 的共同零峰也给下界：$F_K*B=F_K*P$，在零点至少 $\gg K$（§27 局部质量），故 Cauchy 给 $\sum_{|k|<K} b_k^2\gg K$。
3. (62) 达到允许任意中心时的零峰下界。分散中心 (63) 只在间距 $1/K$ 以上有效，(64) 表明正上界函数的背景不能算作误差。没有将带符号平均的绝对值当成绝对值的平均，也没有把窄格当成整个补偿邻域。所有新结论只用 $T^4=o(n)$ 这段尺度时，未把给定 (F) 偷换到另一子列。
4. 推进原题的部分是 §36–37 的真实窗对抗集中估计；§34 的松弛反例现在即使允许任意混色，也无法保持其平方和。当前首个未证步骤是如何从这些**筛选后**的估计排除 (F)；§19 可选段下界到碰撞仍缺独立证明。下一步改查去均值后的实际负部，例如相邻斜率组上 $E_i/d_i$ 的加权离散度，检验能否在分散窄格上控制 $B_+$ 与 $B$ 的差。避免再次只改进同一个 W 的绝对常数。

**复核记录。** `python3 -B -W error experiments/erdos357/shift_energy_check.py` 全部通过，新增 2268 组混合移位行、21320 个非空移位区间和 223275 个加权命中对，逐对反查第二窗长与完整第一窗口，检查 (58) 和行平方和上界。另复现 §36 的合法与非唯一对照。`lake env lean experiments/erdos357/ShiftEnergy.lean`（4.33.0）29 条引理通过，全部 `#print axioms` 为 `propext, Classical.choice, Quot.sound` 的子集。新增 `windowStepGap`（有界前缀内的整数步长差）、`rowKeyUnique`（由增量单调、正差唯一和两次移位，证明两个候选的 i,r,s 相同）、`rowCount`（已给非对角平方和预算时的行计数）、`bandTail`（由大系数集合估计吸收一半质量）。仍未形式化从单射到有限重数求和的全链条、频谱构造、解析极限或原题。

## 41. 第 41 轮：用区间交长的增量分解实际 B [已有严格数学证明]

沿用 §37 条件，$T\to\infty$，$TH/K$ 有界。略去 $S_0$（其 $C_i=0$）。这里直接处理 $B_+-B=B_-$，无需先用 (64) 的 W 支配全部边。设 $x_{ir}=rb_i/K$，$a_r=1/2+rH/K$，$J_{ir}(v)=[x_{ir}-a_r-v,x_{ir}+a_r+v]$，$0\le v\le1$。令
$$Q_{l,v}(\theta)=X\int_{\mathbb R}\Big(\sum_{i,\ 1\le r\le T,\ l\mid r} C_i(\theta)1_{J_{ir}(v)}(y)\Big)^2dy.$$
这对每个 $\theta$ 非负。对 $0<\delta\le1$，定义
$$B^\delta=\sum_{l\le T}\mu_{\rm ar}(l)\frac{Q_{l,\delta}-Q_{l,0}}{2\delta},\qquad Q_v=\sum_{l\le T} Q_{l,v},\tag{65}$$
其中 $\mu_{\rm ar}$ 为整数 Möbius 函数。则 $|B^\delta|\le (Q_0+Q_\delta)/(2\delta)$，且
$$B^\delta-B=X\sum_{ij}e_{ij}C_iC_j,\quad 0\le e_{ij}\le1,$$
仅在有互素 $1\le r,s\le T$ 满足
$$ K+(r+s)H<|rb_i-sb_j|\le K+(r+s)H+2\delta K\tag{66}$$
时 $e_{ij}$ 才可能非零。

证明：两区间交长为 $\max(0,\min(2a_r,2a_s,a_r+a_s-|x_{ir}-x_{js}|)+2v)$。从 0 增至 $\delta$ 的交长增量除以 $2\delta$，在闭条件 $|rb_i-sb_j|\le K+(r+s)H$ 内恰为 1，外侧线性降为 0。按 l 求和给 $\sum_{l\mid r,s}\mu_{\rm ar}(l)=1_{(r,s)=1}$。任何满足放宽条件的长度比自动在 $[1/4,4]$ 内；同一组对的两个见证满足 $|rs'-r's|b_i\ll TK=o(n)$，故最简比唯一。原见证约分后仍满足原条件。因此差只在 (66)，包括等号的原边没有遗漏。全程在平方内使用去均值 $C_i$，没有加入 $d_i$。

**需支付的代价。** $Q_v$ 计入同一最简比的所有倍数，另有公因子重数。即使只取 $T/2\le r,s\le T$，对角比 $1:1$ 也出现 $\lfloor T/2\rfloor+1$ 次（偶数 T）。不能将 (63) 直接用于它。下一步分别估计 (66) 的实际加权边数及 $Q_v$ 的采样。

## 42. 第 42 轮：格点边界的加权误差 [已有严格数学证明]

沿用 §41，取 §39 的 N 个中心、间距至少 $1/K$，$L=\lfloor ZK\rfloor$，$1\le Z\le T/16$，U 为各中心半径 $1/(2L)$ 的弧之并。则一致有
$$\boxed{\int_U |B^\delta-B|\ll (\delta+1/T)N/Z+\sqrt N/Z^{3/4}.}\tag{67}$$

证明：设每组前缀数为 $h_i\le H$。不能对每个 i 只按 j 方向舍入，因为 $TH/K$ 可为常量。改用 $b_i=b_0+iH$。固定互素 r,s，(66) 使整数 $ri-sj$ 落在两个总长 $4\delta K/H$ 的区间；每个整数解所在直线沿 $(s,r)$ 平移，至多 $1+O(n/(H\max(r,s)))\ll n/(H\max(r,s))$ 个格点。故
$$4X\sum e_{ij}d_i d_j\ll \frac{H^2}X\sum_{m\le T}m(1+\delta K/H)\frac n{Hm}\ll H+\delta K\ll K(1/T+\delta).$$
对误差单独用 §32 的非负上界 $X\sum e_{ij}(E_i+d_i)(E_j+d_j)$。低频除上式常数外是 $B^\delta-B$ 的系数。它们满足与 (60) 相同的分带界：权至多 1，(66) 给偏差 $O(K)$；实际窗长与见证的行列式仍为零，因为 $T(L+O(K))\le n/16+o(n)$。于是 $|k|\ll K\gcd(\text{两实际窗长})$，§37 的命中允许任意删减。应用 (63) 的分带采样与核下界即得 (67)。此处只对边界条带付背景项；主体仍须单独处理。

## 43. 第 43 轮：重复倍数的采样界，消去分散窄格上的常数障碍 [已有严格数学证明]

在 §42 条件下，令 $J_T=T^{1/4}\log^2(eT)$。对 $0<\delta\le1$，
$$\boxed{\int_U|B|\ll (\delta+1/T)\frac NZ+\frac{\sqrt N}{Z^{3/4}}+\frac{J_T\sqrt N}{Z\sqrt\delta}.}\tag{68}$$
特别地，$\sqrt T\log^4(eT)=o(Z)$ 且 $N=O(Z)$ 时，$\int_U (B_+-B)$、$\int_U G_-$ 甚至 $\int_U |B|$ 均为 $o(1)$。这是在 (64) 仍成立时对实际函数的改进。以下所有隐常数允许依赖 $\sup TH/K$。

**重复计数。** 把 $Q_v$ 展开。每对见证 r,s 带权 $\tau(\gcd(r,s))|J_{ir}(v)\cap J_{js}(v)|$，其中 $\tau$ 为约数个数。也考虑把各区间改为 $J_{ir}(\delta)\setminus J_{ir}(0)$ 的平方和 $Q_{\rm rim}$。统一记为 Q，交长上界为 $O(w)$，普通情形 $w=1$，外层情形 $w=\delta$。目标是
$$\bigg(\sum_i |(F_L*Q)(\alpha_i)|^2\bigg)^{1/2}\ll wKJ_T.\tag{69}$$
对 $|k|<L$，实际两窗长度记为 $u,v'$，窗和分别为 h,h'。仍然异号且由行列式知 $(u,v')=g(a,b)$、$(r,s)=d'(a,b)$，$(a,b)=1$。按二进 $A\le g<2A$，$D\le d'<2D$ 分层。每对实际窗在该 D 层的总权至多 $O(wD\log(eD))$（交换整除求和）。另有
$$u,v'\ll T\min(1,A/D),\qquad |h-h'|\ll (A/D)K.$$
后式用 $|rb_i-sb_j|\ll K$ 和 $(u+v')H\le(g/d')(r+s)H$，不是给每个见证额外加一个与比例无关的误差。

**未乘重数的估计。** 按 $|k|<K$ 和 $YK\le|k|<2YK$（二进 $Y\ge1$，再截到 $|k|<L$）分带，首带也标 $Y=1$。记 $\lambda=\min(1,A/D)$。令 $c_k$ 为满足上述长度范围、g 层及移位条件的有序实际窗对数除以 X，每对只计一次。对该带的任意集合 S 及 $1\le V\le A$，有
$$\sum_{k\in S}c_k\ll\lambda\left(\frac{YK}{AV}+\sqrt{V/A}\,|S|\right),\quad \sum_{\rm 带}c_k\ll\lambda YK/A,\quad c_k\ll\lambda.$$
第一式按第二窗长 $R\le v'<2R$ 用 (59)，有 $E_R\ll R^2/A$ 且 $YK/(VR)\gg K/T^2\to\infty$，对 $R\ll\lambda T$ 作几何求和。第二式直接用行间距。第三式固定第二窗应用正差唯一，只需数 $O(n\lambda T)$ 个第二窗。令 $b=c/\lambda$，照 §37 对 $b>t$ 取 $V\asymp At^2$（常数足够小；不足 1 时改用总质量），积分得
$$\sum_{\rm 带} c_k^2\ll\lambda^2YK/A^{3/2}.$$
这一步含 $k=0$，没有将同窗项删除。

**采样。** 由非负系数逐项控制、Parseval 及 §39 采样，固定 Y,A,D 对 (69) 左侧的贡献至多
$$\ll wD\log(eD)\sqrt{YK}\,\lambda\sqrt{YK}/A^{3/4}.$$
首带对 D 求和用 $\sum_{D\le T}\min(D,A)\log(eD)\ll A\log^2(eT)$，再对 A 求和给 $O(wKJ_T)$。外带有 $D\ll A/Y$；固定 A,Y 时求和至多 $O(wK A^{1/4}\log(eT))$。Y 有 $O(\log(eT))$ 层，对 A 几何求和，得 (69)。上述 A,D,Y 求和皆为二进。由 Q 非负和核下界，$\int_U Q\ll wJ_T\sqrt N/Z$。

**取交长差。** 在 $(l,y)$ 的平方和中记扩大前后的向量为 $f_0,f_\delta$（含 $\sqrt X$）。其差的范数平方恰为 $Q_{\rm rim}$。因 $|\mu_{\rm ar}|\le1$，
$$2\delta |B^\delta|\le \sqrt{Q_{\rm rim}}(\sqrt{Q_0}+\sqrt{Q_\delta}).$$
在 U 上再用 Cauchy 即得 (68) 最后一项，结合 (67) 完成。所述极限可先固定 $\delta$ 再令其趋零。未使用 (F)。不能据此处理 (41) 的整片邻域；还要检验放宽中心间距后能得到什么。

## 44. 第 44 轮：同长度窗和的两种频率采样 [引用外部定理的推论]

沿用 §41 且如 §1 有 $T\ge n^{\epsilon_0}$（固定 $\epsilon_0>0$；亦可把指数缩小）。以下 $\epsilon>0$ 任意，隐常数可依赖 $\epsilon,\epsilon_0,\sup TH/K$。重新核对 [Cushman、Demeter、Wu v3 摘要](https://arxiv.org/abs/2608.12316) 的严格凸图像三重和界，外部输入同 §25，未独立验证其证明。

取 $1\le R,U_0\le T$，$P_0=K/R\gg T$，取所有左端 $b_i$ 落在某个长 $P_0$ 斜率区间内的组。它们至多含 $O(P_0)$ 个点，内部步长总跨度 $O(P_0)$，因为 $H\ll K/T$。对 $U_0\le u<2U_0,\ u\le T$，记
$$D_u(\theta)=\max_{\mathcal I}\Big|\sum_{i\in\mathcal I}\sum_{j:\ S_j,S_{j+u}\text{ 同属组 }i}e(\theta W(j,u))\Big|,\qquad D(\theta)=\frac{\sum_u D_u(\theta)^2}{U_0P_0^2},$$
最大值取上述组的任意连续子区间。若 $\alpha_j$ 两两间距至少 $1/K$，则
$$\boxed{\sum_j D(\alpha_j)^4\ll_\epsilon T^\epsilon(1+R/U_0).}\tag{70}$$
每个窗再乘 $w_X(W(j,u))$ 时亦成立，由非负 Fejér 平均、Jensen 和全部中心共同平移得到。下面证明无权版。

**近距离。** 在任意长 $1/U_0^2$ 的弧内，$\sum_j D(\alpha_j)\ll \log^3(2n)(1+R/U_0)$（仅和弧内中心）。固定 u，所有窗和间距至少 u，且在长 $O(U_0P_0)$ 的区间内。对其中任一连续的 m 项指数和 f，去掉公共整数频率，使频率为 $O(U_0P_0)$。在稍加宽至 $O(1/U_0^2)$ 的弧上，
$$\int |f|^2\ll m(U_0^{-2}+\log(2n)/U_0),$$
因为相距 h 项的交叉积分绝对值 $\ll1/(hU_0)$；导数平方积分多乘 $O((U_0P_0)^2)$。在各中心用长 $c/(K+U_0P_0)$ 的不交小区间作 §2 的上确界估计，得平方采样和 $\ll (K+U_0P_0)m\log(2n)/U_0$。任意连续子串可拆成每层至多两个二进块，平方时 Cauchy 付 $O(\log(2n))$，各层 m 总和 $O(P_0)$，共 $O(\log(2n))$ 层。组区间给出的窗序列确为一个子串。除以 $P_0^2$ 再平均 u 即得。

**远距离。** 在任意 $1/U_0^2$ 分离的中心集上，$\sum_j D(\alpha_j)^3\ll_\epsilon T^\epsilon$。只看有足够多点的组（$>U_0$ 个点），各组按秩切成 $U_0$ 点块，末块可短。只需考虑同组、块编号相差 0、1、2 的有序块对。共 $O(P_0/U_0)$ 对。对块 A 记 $Z_A(\theta,\beta)=\sum_{j\in A}e(S_j\theta+j\beta)$，$M_A(\theta)=\sup_\beta |Z_A(\theta,\beta)|$。固定块对 A,B 的窗和指数和是 $\overline Z_A Z_B$ 的第 u 个 $\beta$ 系数；对 u 的平方和至多 $U_0 M_A^2$。即使最大组区间随 u 变，先对块对用 Cauchy 再对 u 求和，得
$$D(\theta)\ll (U_0/P_0)\sum_A (M_A(\theta)/U_0)^2.$$
每块减去首点和整数线性斜率（可吸收入 $\beta$）后，频率跨度为 $O(U_0\Delta_A)$ 与 $O(U_0)$，$\Delta_A$ 为块内步长极差。对 $Z_A^3$ 先在 $\beta$ 用系数 Cauchy，再在 $\theta$ 用 §31 的采样界，得
$$\sum_j M_A(\alpha_j)^6\ll U_0(U_0^2+U_0\Delta_A)\iint |Z_A|^6\ll_\epsilon U_0^{6+\epsilon}(1+\Delta_A/U_0).$$
最后一步是严格凸曲线定理，双变量同时记录秩和与前缀和。因 $\sum_A\Delta_A\ll P_0$，立方 Jensen 给远距离结论。

**合并。** 将圆周分成 $U_0^2$ 个等格（这里 $U_0$ 取整数），每格取 D 最大的一个中心；分成至多三类使同类中心 $1/U_0^2$ 分离。每格四次和至多该格最大值三次方乘格内一次和。两界相乘并吸收对数即得 (70)。该结论允许共同平移，不需要假设各长度的相位独立。下一步将它作用于 (65) 中相同实际窗长、相同见证长度的项。

## 45. 第 45 轮：允许 K 格内聚集，实际负部的衰减 [引用外部定理的推论]

仍用 §44 的条件，$1\le Z\le T/16$，$L=\lfloor ZK\rfloor$。令 U 为至多 $C_0 Z$ 个长 $1/L$ 的弧之并，$U'$ 为其 $1/(2L)$ 邻域。将圆周切成 K 个等格 I，记 $p_I=K|U'\cap I|$，$t=\max_I p_I$。有 $\sum p_I\ll_{C_0}1$。对任意 $\epsilon>0$，
$$\boxed{\int_U G_-\le\int_U |B|\ll_{\epsilon,C_0} T^\epsilon t^{1/8}.}\tag{71}$$
这也控制 $\int_U(B_+-B)$。例如若每个 K 格只遇到 $O(ZT^{-\gamma})$ 个所选弧，$\gamma>0$ 固定，则 $t\ll T^{-\gamma}$，右侧趋零；特别是 $1/K$ 分离且 $Z\ge T^\gamma$ 的情形，去掉了 §43 对 $\gamma$ 的 $1/2$ 门槛。反过来，常量补偿需要至少一格的相对占用 $t\ge T^{-o(1)}$。这不是常量比例的结论。

**平方和的四次采样。** 对 (65) 的 $Q_v$，任意间距 $1/K$ 的中心满足
$$\boxed{\|( (F_L*Q_v)(\alpha_j))_j\|_{\ell^4}\ll_\epsilon KT^\epsilon.}\tag{72}$$
固定 l,y，按见证 r 和实际窗长 u 展开平方内的和，正频率部分写成 $X^{-1}\sum_{l\mid r,u\ge1} f_{r,u}$，此处仅要求 $l\mid r$，$1\le r,u\le T$。$f_{r,u}$ 计 $y\in J_{ir}(v)$ 的全部组内 u 窗指数和（带三角权）。负频率为共轭。与 $F_L$ 卷积后，同号频率乘积消失；异号项只能有 $u/r=u'/r'$，由 §42 的行列式论证（两区间均含 y）。所以在卷积内可按相等比值分别取模平方再求和。固定 $(r,u)$ 的同类数至多 $T\gcd(r,u)/\max(r,u)$。每类用 Cauchy，再对 l 求和，得到
$$F_L*Q_v\le \frac2X\sum_{r,u\le T}\tau(r)\frac{T\gcd(r,u)}{\max(r,u)}\,F_L*\int_{\mathbb R}|f_{r,u}(\cdot,y)|^2dy.$$

按二进 $r\asymp R,u\asymp U_0$，用 §44 的 $P_0=K/R$ 将斜率左端切成固定等格 B'。固定 r,y 的活动组是连续区间，长度 $O(P_0)$（这里指斜率跨度），只遇到 $O(1)$ 格；每格对固定 r 的有效 y 总长 $O(1)$。由此
$$\int |f_{r,u}(\theta,y)|^2dy\ll\sum_{B'}D_{B',u}(\theta)^2,$$
其中 D 带权、按格取最大，右侧已与 r 无关。用 $\sum_{r\asymp R}\gcd(r,u)\ll R\tau(u)$（按公因子求和），以及 $\tau(m)\ll_\epsilon m^\epsilon$（大素数用 $a+1\le2^a\le p^{a\epsilon}$，有限小素数各付一个常数）。再用 (70) 和卷积公共平移的 Minkowski 不等式，该层对 (72) 左侧贡献至多
$$\ll_\epsilon \frac{T^{1+\epsilon}R}{X\max(R,U_0)}\cdot\frac n{P_0}\cdot U_0 P_0^2(1+R/U_0)^{1/4}\ll_\epsilon KT^\epsilon.$$
这里 $U_0/\max(R,U_0)$ 吸收近距离采样损失。二进求和前缩小 $\epsilon$，即得 (72)。无须假定不同 y 的最优组区间相同。

**回到实际积分。** 对非负 Q，$\int_U Q\ll\int_{U'}F_L*Q$。各 K 格取卷积上确界点，分成至多三类使用 (72)，再用 $\|p\|_{4/3}\ll t^{1/4}$，得 $\int_U Q_v\ll_\epsilon T^\epsilon t^{1/4}$，所以 $\int_U|B^\delta|\ll_\epsilon \delta^{-1}T^\epsilon t^{1/4}$。

对 (67) 的误差上界同样在 $U'$ 积分，常数项付 $O(\delta+1/T)$。带符号卷积按 §39 分带，每带 $P_Y$ 的积分 $\int_{U'}|P_Y|\ll\min(Y^{-1/4},t^{1/2}Y^{1/4})$，首带标作 1。第一项用 $|U'|\ll1/K$ 和 Parseval，第二项用 $\|p\|_2\ll\sqrt t$ 及 K 格上确界采样。按 $Y=1/t$ 分界求和给 $O(t^{1/4})$。非空时 $t\gg 1/Z$，取 $\delta=t^{1/8}$ 即得 (71)，空集直接成立。

### 全局数学审计 9（第 41–45 轮）

1. (65) 的交长增量同时移动两个半径；一段包含另一段时交长也增加 $2\delta$。互素见证按整除反演选出，正好在边界的原边权为 1。对 (66) 用二维斜率格，若逐行四舍五入会多付 $TH/K$，本阶段未假设该量趋零。
2. (68) 不依赖凸曲线外部定理。检查最危险的 $r=s$：见证有 T 个，故不能直接用 (63)；(69) 按真实窗长与见证各自的公因数分层，并保留小窗比例 $\lambda$。$K/T^2\to\infty$ 保证 (59) 的分段取整可吸收。没有把同窗的零移位贡献误删。
3. (70)–(72) 用到外部严格凸图像三重和定理。近频只用等长窗间距，远频同时保留秩和与前缀和；先取最大组区间再估计，不把逐个长度成立的界拼成同一最优区间。等比消交叉仅在 $F_L$ 卷积后成立；(72) 是卷积后的四次采样，不是 $Q_v$ 本身的四次矩。式 (71) 的 $T^\epsilon$ 对数级的 t 不给消失。
4. **对原题的检验。** (71) 确实消除了 (64) 在多项式分散窄格上的常量项。反向测试：相邻 $\asymp Z$ 格填满一个 K 格时 $t\asymp1$，§30 的零峰环带 (46) 仍有常量实际补偿。对 (41) 中 $c\log T/K$ 的邻域，一处中心已允许填满多个 K 格，且总长度也未必为 $O(1/K)$。因此没有排除 (F)，亦未从 §19 推出碰撞。首个缺口是能否把峰外负补偿限制在这些分散窄格内。下一步改查 $1/K$ 宽度上不同中心的**实际补偿质量序列**，比较 (72) 的四次和与 (41) 所需的一次和；先检验给定峰质量分布是否连所需的幂次都达不到。未获得正密度合法构造。

**复核记录。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（Lean 4.33.0，`d8b18978322de05a8f3dba51ef03cf5461676c17`）通过 34 条有限引理。新增 `overlapExpand`、`overlapClosed`、`overlapOutside` 核验区间交长的增量（两半径均非负），`clusterFourth`、`cellFourth` 核验格内四次和与总权至多 1 时的加权四次方界。新增五条 `#print axioms` 均为 `propext, Classical.choice, Quot.sound`，全部 34 条只用其子集。未形式化 Möbius 求和、外部三重和定理、傅里叶采样、极限或原题。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 通过。用整数端点扫描与直接最简比求和对照 60 次（120 个相切、200 个过渡权、146730 次低频比值、18690 个重复见证）；36 组分块实验含 2412 个块对、3492 次中心采样，逐个对照秩频率 FFT 与实际前缀配对，检查最大区间及两条四次方不等式。首跑复数矩阵乘出现运行时警告，改用显式 `einsum` 并加直接配对复核后以警告为错误重跑通过。扫描使用人为有符号权，块实验只测试局部恒等式及不等式，不验证渐近界。

## 46. 第 46 轮：整数比较的精确展开，整格实际补偿的四次和 [引用外部定理的推论]

沿用 §44–45。对 $K\le L\le TK/16$ 的整数 L，在 K 个等格上有
$$\boxed{\Big(\sum_I\sup_{\theta\in I}\big|(F_L*|B|)(\theta)/K\big|^4\Big)^{1/4}\ll_\epsilon T^\epsilon.}\tag{73}$$
注意绝对值现在在卷积**里面**。因此
$$\boxed{\sum_I\Big(\int_I G_-\Big)^4\le\sum_I\Big(\int_I |B|\Big)^4\ll_\epsilon T^\epsilon,\qquad \int_U |B|\ll_{\epsilon,C_0}T^\epsilon t^{1/4}.}\tag{74}$$
第一式在 (73) 取 $L=K$ 并用核下界，重命名任意小指数；第二式沿用 §45 的 U、$U'$、t，以 (73) 和 Hölder 直接估计 $\int_{U'} F_L*|B|$。以下证明甚至不需要正差唯一（重复窗按重数），但仍依赖 §25 的外部定理。

**整数比较。** 取 $W=K+2TH\asymp K$，将整数 $x=rb_i$ 按 $\lfloor x/W\rfloor$ 分箱。对 $x'=sb_j$ 只需同箱或相邻箱。令 $b=K+(r+s)H$，这时 $|x-x'|<2W$，
$$1_{|x-x'|\le b}=H_q(b+x-x')+H_q(b-x+x')-1,\qquad q=8W,$$
其中 $H_q$ 是模 q 剩余在 $[0,q/2)$ 的指示。两个整数自变量绝对值均小于 $q/2$。有限 Fourier 展开 $H_q(z)=\sum_{h=0}^{q-1}c_h e(hz/q)$，几何级数给 $|c_h|\ll 1/(1+\min(h,q-h))$，故 $\sum|c_h|\ll\log(2n)$。每项分成常数相位和分别只依赖 $(i,r),(j,s)$ 的相位，包含等号。照 §41 用 $\sum_{l\mid r,s}\mu_{\rm ar}(l)$ 只留最简比。

记任意固定 $|z_{ir}|\le1$ 的箱内平方和
$$Q[z]=X\sum_{l\le T}\sum_{m\in\mathbb Z}\left|\sum_{i,r:\ l\mid r,\ \lfloor rb_i/W\rfloor=m} z_{ir} C_i\right|^2,\qquad 1\le r\le T.$$
上述展开对每个 h、符号、箱差至多 1 的两端使用 $2|ab|\le |a|^2+|b|^2$，平移箱号再求和。得到逐点 $|B|\le\sum_j a_j Q[z_j]$，其中 $a_j\ge0,\sum a_j\ll\log(2n)$，所有权与频率中心无关。没有对端点相位逐组取绝对值。只需证 (72) 对所有 $Q[z]$ 一致。

**调制后重新核查 (70)。** §45 的等比论证仍适用：同箱使 $|rb_i-sb_j|<W$，分别处理两种符号即可。固定二进 R、$U_0$，格 $B'$ 如 §45。每个 r 的每箱对应一个连续组区间，跨 $O(1)$ 个格，每个格也仅遇 $O(1)$ 个箱。以 $D_{r,u}$ 表示 §44 中该格内的最大值，但每组乘 $z_{ir}$。模平方按箱求和可用 $O(\sum_{B'}D_{r,u}^2)$ 控制。不能先用 $\sum_r\gcd(r,u)$ 消去 r，因为相位也依赖 r。令
$$\lambda_{ru}=\frac{\gcd(r,u)}{2R\tau(u)},\qquad D^*=\frac{1}{U_0P_0^2}\sum_{u\asymp U_0}\sum_{R\le r<2R,\ r\le T}\lambda_{ru}D_{r,u}^2.$$
每个 u 有 $\sum_r\lambda_{ru}\le1$。近距离证明对每个 r,u 和固定的模至多 1 的组权逐字成立（积分交叉项取绝对值），再按 $\lambda$ 平均。远距离证明中，**先**对块对用 Cauchy；此时组权模至多 1 可去掉，右侧只有各块对第 u 个系数的模平方，已与 r 无关。故可按 $\lambda$ 求和后再作秩变量 Parseval。两者合并给 $\sum_j D^*(\alpha_j)^4\ll_\epsilon T^\epsilon(1+R/U_0)$。带三角权同样用共同平移。将 $\gcd(r,u)=2R\tau(u)\lambda_{ru}$ 代回 §45，用 $\tau(r)\tau(u)\ll_\epsilon T^\epsilon$，每层归一化与 (72) 完全相同。最后吸收有限 Fourier 展开的对数，在各格取上确界、三着色，证得 (73)。

**一次和检验。** 即使把 (74) 改为右端绝对常数，N 个格质量各为 $1/N$ 时四次和也只有 $N^{-3}$，总质量却为 1。更一般地，对 (41) 所需的峰质量 $m_i\ge0$，只要 $\sum m_i\le1$，分配 $g_i=m_i$ 就自动有 $\sum g_i^4\le1$。这仅是数值预算的反例，不声称有窗口实现。因而 (74) 在整格上的新结论仍不排除 (F)。下一步应保留各格内的相位与峰位置，检验不同峰之间是否能共用同一批斜率组；单独再求质量幂次无效。

**复核记录。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（Lean 4.33.0）36 条有限引理通过；新增 `boxCompare`（有符号闭区间比较）和 `boxRange`（防止模周期折回的范围），两条 `#print axioms` 均为 `propext, Classical.choice, Quot.sound`，全部 36 条为其子集。`python3 -B -W error experiments/erdos357/shift_energy_check.py` 全部通过，新增 24 组两端独立调制的有限 Fourier 比较，检查 2150 对同箱或邻箱项及 456 个最简命中；在 §45 的 36 组块实验中增加组相位和 $\lambda_{ru}$ 加权检查。有限核验没有覆盖 (73)–(74) 的完整解析推导。`git diff --check` 通过，未跟踪的三个研究文件另查行尾空白。

## 47. 第 47 轮：同一批前缀在全部峰上的相位预算 [已有严格数学证明]

在 §1 的整段上，取 $S=\{C>Ld\},\ L\ge1$，$f=C1_S$，$V=X\int(C-f)^2$，$u=X\int f\le1/(Ld)$。取固定 $0<\beta<1/4$，$q=\lfloor\beta X/n\rfloor$，如 §21 切成 q 点前缀块 U，舍弃不足 q 个的尾块，$\mathbb E_U$ 对完整块均匀平均。也可先按 §26 的斜率组切，再各自切 q 点块，$T=o(H)$ 时总损失 $O(nq/H)=o(n)$。设 $v_U(\theta)=(e(x\theta))_{x\in U}$，$P=1_{\rm op}-\mathbf1\mathbf1^*/q$，
$$H_U[\phi]=X\int f(\theta)\phi(\theta)v_U(\theta)v_U(\theta)^*d\theta,\quad J=\mathbf1\mathbf1^*,\quad \xi=\beta+\sqrt{V/\beta}+(u+1)/q.$$
下式常数仅依赖密度下界。对每个 U 设 $a_U=\|H_U[1]-J\|_{\rm op}/q$。则
$$\boxed{\mathbb E_U a_U\ll\xi,\qquad \sup_{|\phi|\le1}\frac{\|H_U[\phi]-m_U[\phi]J\|_{\rm op}}q\le 2\sqrt{a_U(1+a_U)},\quad m_U[\phi]=\mathbf1^*H_U[\phi]\mathbf1/q^2.}\tag{75}$$
该上确界允许每块分别选择可测复权；$m_U$ 是正测度，质量与 1 之差至多 $a_U$。这给出一次和：对于任意两单位向量 z,w，$z\perp\mathbf1$，任意可测不交峰片 $A_j$，
$$\sum_j |z^*H_U[1_{A_j}]w|/q\le\sqrt{a_U(1+a_U)}.$$
z,w 可依赖整个峰族和该块，但此式要求所有峰共用 z,w。另有 $\sum_j z^*H_U[1_{A_j}]z/q\le a_U$。

证明：把 f 换回 C 后，非对角条目是 $w_X(x-y)$，与 1 差至多 $\beta$。恢复 f 的非对角误差在所有块上 Frobenius 范数平方和至多 $XV$（正差唯一及 Parseval）。块数乘 $q^2\gg_\sigma\beta X$，取均值得第一式；对角只付 $|u-1|/q$ 的算子范数代价，不是 (32) 的平方和代价。由 f 非负，
$$|z^*H_U[\phi]w|^2\le(z^*H_U[1]z)(w^*H_U[1]w).$$
当 z 正交于常数时两因子分别至多 $qa_U,q(1+a_U)$。先按各片选单位复相位即得一次和；再用 $H-(1-P)H(1-P)=PH+(1-P)HP$ 即得 (75)。

在 (F) 下先取 $L=L_n\to\infty$ 足够慢，使 $V=o(1)$；固定 $\beta$ 时 $u/q=o(1)$，故 $\lim_{\beta\downarrow0}\limsup_n\mathbb E_U a_U=0$。这里没有借用 §44 的外部定理，也没有 $T^4=o(n)$ 限制。下一步把共享测试方向的一次和变成实际移位矩阵的限制。

## 48. 第 48 轮：实际移位的零一矩阵和四角计数 [已有严格数学证明]

令 $A_{U,k}=(I(x-y+k))_{x,y\in U}$，$s_{U,k}=q^{-2}\sum_{x,y} A_{U,k}(x,y)$，$b=w_X I$。对所有整数 k 有
$$\boxed{\sup_k\mathbb E_U\left(\|A_{U,k}-s_{U,k}J\|_{\rm op}/q\right)^2 w_X(k)^2\ll \xi+\xi^2.}\tag{76}$$
特别是在 (F) 下，对任意固定 $0<c<1$，$|k|\le cX$ 时右侧在先 n 后 $\beta\downarrow0$ 的意义下趋零，包含全部短移位。上确界在平均外。块间的密度不必相等。

证明：§47 第一式的证明平方后仍给 $\mathbb E_U a_U^2\ll\xi^2$。在 (75) 取 $\phi=e(k\theta)$。换回 C 后得到 $b(x-y+k)$，与 $w_X(k)A_{U,k}$ 逐项误差至多 $\beta$。换回 C 的代价在非对角处平方和仍至多 $XV$，因统一加 k 保持所有有序非零差之间的单射性，包含平移后变零的情况。对角项的差至多 $u+1$，只付一次算子范数。于是 $w_X(k)A_{U,k}$ 距 $m_U[\phi]J$ 的归一化算子范数均方 $\ll\xi+\xi^2$。均值之差受同一范数约束，换成块内均值至多多付因子 2。

记 $t_4(A)=q^{-4}\sum_{x,x',y,y'}A_{xy}A_{x'y}A_{xy'}A_{x'y'}$（含重复指标）。逐边替换为 s，其余两个顶点固定后，被替换边两端各剩一个取值 $[0,1]$ 的函数，故 $|t_4(A)-s^4|\le4\|A-sJ\|_{\rm op}/q$。由两次 Cauchy 还得 $t_4(A)\ge s^4$。于是
$$\sup_{|k|\le cX}\mathbb E_U(t_4(A_{U,k})-s_{U,k}^4)\ll_c\sqrt{\xi+\xi^2}.$$
这是四个真实窗口移位命中的限制。即使 $s$ 远离 0,1，独立零一矩阵的期望四角差仍为 $O(1/q)$（不重复的顶点贡献恰为参数四次方，均值四次方用 Jensen）。只知移位总量不能强迫四角超额；这些独立矩阵不是合法窗口构造。下一步直接检验一个有高度下界的移动峰能否通过 (75)。

## 49. 第 49 轮：(F) 下全部不消失的峰只有一种来源 [已有严格数学证明]

沿 §1 对所有固定有理频率选好的尺度，假设 (F)。则存在固定正整数 r，$rp\le\log2$，令 $G=\{j/r:0\le j<r\}$，有
$$\boxed{c_\alpha=p1_G(\alpha)\quad(\alpha\in\mathbb Q/\mathbb Z),\qquad \lim_{R\to\infty}\limsup_n\sup_{X\operatorname{dist}(\theta,G)>R}|C_X(\theta)|=0.}\tag{77}$$
各中心的轮廓为 $p(\sin(\pi t)/(\pi t))^2$，且 $r\mid a_i$ 除去 $o(n)$ 步。这加强了只限制移动峰总量的 [混合矩 §7](mixed_spectrum.md)。对原来的目标，它也给出充分条件：若已有固定有理峰极限严格在 $(0,p)$ 内，或有与所有固定有理数在 X 尺度分离的移动峰高度有正下界，则可直接排除该列上 (F) 及一切子列上的 (F)。

**从一点到全体短窗。** 设 $C_X(\alpha_n)\ge\tau>0$。由 $|C_X'|\le2\pi X$，在半径 $\tau/(8\pi X)$ 内 $f\ge\tau/2$（取 §47 的慢增 L 且 $Ld\to0$），$X\int_{\rm 弧} f\gg\tau^2$。令 $D_U=\|Pv_U(\alpha_n)\|^2/q=1-|q^{-1}\sum_{x\in U}e(x\alpha_n)|^2$。选单位向量 z 沿 $Pv_U(\alpha_n)$（若为零无需证明）。弧内相位除去共同因子后变动至多 $\beta\tau/4$，故
$$a_U\ge z^*H_U[1]z/q\gg\tau^2(\sqrt{D_U}-\beta\tau/4)_+^2,\qquad \mathbb E_U D_U\ll_\tau\xi+\beta^2.$$
此处用所有连续 q 点块 U 均匀平均，不限 §47 的固定切法：一种有序非零差至多被 q 块覆盖，Parseval 总误差由 $XV$ 变成 $qXV$，块数变为 $M-q+1$，归一化仍是同一界。

取固定二进 $\beta=2^{-b}<1/4$，$Y=\beta X/8$。每个差小于 Y 的正窗秩长至多 $2Y/n\le q/2$，除靠近首尾 q 个点的 $O(q^2)$ 对外至少被 $q/2$ 块覆盖。$q^2D_U=\sum_{x,y\in U}(1-\cos(2\pi(x-y)\alpha_n))$，故
$$0\le C_Y(0)-C_Y(\alpha_n)\ll (Mq/Y)\mathbb E_U D_U+q^2/Y\ll_\tau\xi+\beta^2+o(1).\tag{78}$$
固定 $\beta$ 先令 n 增大，再令 $\beta\downarrow0$，右端消失。不能仅把相邻步的误差沿增长长度累加。

**分类。** 固定有理 $\alpha$ 若 $c_\alpha>0$，由好尺度定义 $C_Y(\alpha)\to c_\alpha$，故 (78) 给 $c_\alpha=p$。这些有理数形成有限子群（[混合矩 §6](mixed_spectrum.md) 的相位三角不等式和系数总和界），故为某个 G。饱和给 $[1,X/2]$ 中非 r 倍数的占用为 $o(X)$，相邻长度两窗作差给 $r\mid a_i$ 除 $o(n)$ 步，严格递增遂给 $p\le(\log 2)/r$。

若 $X\|\alpha_n-a/b\|\to\infty$ 对所有固定有理数成立，则对每个固定 $\beta$ 也有 Y 尺度分离。此时 [混合矩 §7](mixed_spectrum.md) 对 $0,\alpha_n,\ldots,\lceil2/p\rceil\alpha_n$ 的总和与倍数论证给 $\limsup C_Y(\alpha_n)\le(1-\kappa_p)p$，其中 $\kappa_p>0$ 不依赖 $\beta$，与 (78) 矛盾。余下情形取子列 $X(\alpha_n-\alpha)\to t$，$\alpha$ 固定有理；由混合矩 §2 的复测度极限，峰高趋于 $c_\alpha(\sin(\pi t)/(\pi t))^2$，故 $\alpha\in G$。结合 $C_X\ge-d$ 及反证抽取即得 (77)。下一步把这一分类代入实际短移位均方，保留峰间交叉项。

## 50. 第 50 轮：任意平移带的实际相关性，精确周期主项 [已有严格数学证明]

在 (77) 的条件下写 $C_0=(p/X)\sum_{\alpha\in G}F_X(\cdot-\alpha)$，$D_*=C-C_0$，$\delta=\|D_*\|_\infty$。则 $\delta=o(1)$：固定 R 的各弧上由轮廓和统一导数界得一致收敛，弧外再用 (77) 及有限个核的平方尾。令 $w(t)=(1-|t|)_+$，$\psi(s)=\int_{\mathbb R}w(t)w(t+s)dt$。任意整数 $K\ge1$，有
$$\boxed{\sup_{l\in\mathbb Z}\frac1K\sum_{|k-l|<K}w_K(k-l)\left|R(k)-rp^2 1_{r\mid k}\psi(k/X)\right|^2\ll \delta(1+M/K)+\delta^2+X^{-2}.}\tag{79}$$
特别地，对 $K\gtrsim n$ 或 $K/(n\delta)\to\infty$ 右侧消失。取 $K=o(X)$、$K\to\infty$ 同时满足上述消失条件，则
$$\boxed{Q_K(\mu)/K\to 4rp^4/9.}\tag{80}$$
这给出 §13 上下界之间的条件精确值。在 $K=\lfloor n/8\rfloor$ 时 (8) 取 $H=T$，故 (80) 对去掉近起点对后的实际计数仍成立。由 (8) 的非负差，同样在零中心带内有 (79) 左侧趋零的远对版本（此处不宣称原速率）。

**证明。** $C_0$ 的系数为 $rp\,w_X(h)1_{r\mid h}/X$，于是 $XC_0^2$ 的第 k 个系数在 $r\nmid k$ 时为零，否则是步长 $r/X$ 的黎曼和乘 $rp^2$；总变差一致有界，误差 $O_r(X^{-1})$。这一计算包括所有中心交叉项。$2XC_0D_*$ 各系数绝对值至多 $2rp\delta$。余项 $\nu_*=XD_*^2d\theta$ 非负且质量 $O(1)$。由 $|D_*|\le E+d+C_0$ 和非零系数上界，
$$\|F_K*\nu_*\|_\infty\le\delta(2M+K+rp K).$$
将 (2) 前面的双积分用于移位带，多出的因子 $e(-l(x-y))$ 模为 1，故带内加权平方和至多 $\nu_*(\mathbb T)\|F_K*\nu_*\|_\infty$，即得 (79)。零中心用 $\psi(0)=2/3$ 和 $K^{-1}\sum w_K(k)1_{r\mid k}\to1/r$ 得 (80)。若 $K\ll n\delta$，这个证明未给消失；尤其不能代入 §46 的 $K=\lfloor n/T^2\rfloor$。

### 全局数学审计 10（第 46–50 轮）

1. (73) 的整数阈值包含等号；$|rb_i-sb_j|\le K+(r+s)H$ 对本尺度自动给 $s/4\le r\le4s$，约分后仍合法。带调制权的最大连续区间须在每个 $(r,u)$ 分别取，不能将权移出最大值。此结论依赖外部三重和定理；(75)–(80) 不用它，也不依赖 (73)。
2. (75)–(76) 中只有未调制的 f 矩阵半正定。移位后可能非对称，用的是算子范数。对角 $u/q$ 在固定 $\beta$ 后才消失。若只付这项就试图控制 Frobenius 范数，§22 已有反例。四角测试仍允许与零一占用相同密度的随机矩阵，未把块依赖的 k 移出平均。
3. 独立核查 (78)：连续块数 $\asymp n$，一条有序差覆盖数上限 q，长度小于 Y 的内窗覆盖下限 $q/2$，端部误差 $q^2/Y=O_\beta(X/n^2)=o(1)$。固定有理数由好尺度向下传递；移动频率只用所有 Y 都适用的倍数缺口。若原先只对模 2、3 选好尺度，必须先保证 §1 的全有理好尺度条件，不能对任给尺度擅加。结论不排除子群仅为 $\{0\}$。
4. 在 (79) 令 $k=0$ 单独核对：真实值趋于 $2p/3$，主项为 $2rp^2/3$，差至少 $2p(1-\log2)/3$。单点权 $1/K$ 正好允许此差。$X\int D_*^2\to2p(1-rp)/3$ 由混合项一致界得出，所以余量确实非零。$r=1$ 时 (80) 达到 §4 零峰下界；一般 $rp\le\log2$，与 §13 的严格缺口兼容。未找到正密度合法构造。
5. **对原题的进展和缺口。** 已排除含非饱和固定有理峰或分离常量移动峰的 (F)，将剩余情形的短移位二阶主项确定下来。尚未证明真实区间计数违反 (79)，也没有从 §19 的对角质量推出碰撞。下一步在 (76) 内保留块均值的变化，分离 $G$ 和余峰对 $m_U[e(k\cdot)]$ 的贡献，检验 $k\asymp n$ 时每个块是否均被迫达到同一密度。若仍只有相容的均值，再转查不同 k 共享窗口端点的计数。

## 51. 第 51 轮：移位矩阵的共同密度 [已有严格数学证明]

仍在 §49 的 (F) 假设下。取 $K=\lfloor n/4\rfloor$，允许 §47 的分块或 §49 的全部滑动块，记 $\mathcal A_l g=K^{-1}\sum_k w_K(k-l)g(k)$。有
$$\boxed{\lim_{\beta\downarrow0}\limsup_n\sup_l\mathcal A_l\mathbb E_U\big[w_X(k)^2\|A_{U,k}-rp1_{r\mid k}J\|_{\rm op}^2/q^2\big]=0.}\tag{81}$$
这里 $\beta$ 可取二进序列。与 (76) 不同，参照密度对所有块相同；为此要对 k 作带平均。在 $|k|\le cX$ 可去权，任意长 $\asymp n$ 的区间可由固定个半带覆盖。

写 $B_U=|q^{-1}\sum_{x\in U}e(x\theta)|^2$，$m_U(k)=X\int e(k\theta) f B_U$，以 $C_0$ 替 f 得 $m_U^0(k)$。注意 $F_K*B_U\equiv1/q$，因为前缀间距至少 $n/2$。实测度 $\lambda=X(f-C_0)B_U\,d\theta$ 有
$$\|\lambda\|_{\rm TV}\le1+a_U+rp,\qquad \|F_K*|\lambda|\|_\infty\le X(\delta+Ld)/q.$$
前者用 (75) 和 $B_U\le1$，后者因 $|f-C|\le Ld$。照 §50 的带双积分取绝对值，
$$\sup_l\mathcal A_l |m_U(k)-m_U^0(k)|^2\le (1+a_U+rp) X(\delta+Ld)/(Kq).$$
固定 $\beta$ 时平均后趋零，因 $X/(Kq)=O(1/\beta)$。这个步骤在卷积前保留了同一块的相位。

由 §50 的系数公式，$m_U^0(k)$ 是 $rp\, w_X(x-y+k)1_{r\mid x-y+k}$ 在块内的均值。与 $rp\,w_X(k)1_{r\mid k}$ 相差至多 $rp(\beta+b_U)$，其中 $b_U$ 为 $r\nmid x-y$ 的有序对比例。§49 已给全列 $|x-y|\le X/2$ 里这样的对仅 $o(X)$ 个，利用每对的覆盖上界得固定 $\beta$ 下 $\mathbb E_U b_U=o(1)$。代入 (76) 证明中换成块均值**之前**的估计即得 (81)。

故在任何正比例大小的步长子集和块内任意两组正比例前缀之间，也不能系统地偏离这一密度（步长指用作移位 k 的步长，非 r 倍数需单计）。但某个 k 可以依赖于块，且对相同 k 的不同块不能直接把误差相乘消去。下一步用 $k=a_j$ 检验命中后能否和相邻前缀共端点，明确 (81) 允许的例外数。

**复核记录（§47–51）。** `lake env lean experiments/erdos357/ShiftEnergy.lean` 在 Lean 4.33.0（`d8b18978322de05a8f3dba51ef03cf5461676c17`）通过 41 条有限引理。新增 `phasePieces`（实数列 Cauchy）、`cornerEdge`（四角逐边替换）、`slidingCover`（滑动覆盖起点及单射恢复）、`phaseLoss`（相位误差吸收）、`residualBand`（加权误差平方和分拆），五条 `#print axioms` 均为 `propext, Classical.choice, Quot.sound`，全部 41 条只用其子集。未形式化矩阵算子、频率分类、极限和原题。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 全部通过。`phase_blocks` 取 108 组合法列、块长和候选周期组合，直接复数相位求和与频域系数相互核查，含 4320 个移位矩阵及 316332 个平移带中心；另核查覆盖重数、四角界、$F_K*B_U$、余项和周期卷积。候选周期不要求为真实饱和子群，截断在离散格上进行；只核验有限步骤，不检验 (F) 或渐近结论。`git diff --check` 通过，另查三个未跟踪研究文件无行尾空白。

## 52. 第 52 轮：指定两窗及一步的位置，去权的有向计数 [已有严格数学证明]

仍假设 §49 的 (F)。将整列步长切成至多 $J_n=o(n/T)$ 段，$T=\lceil2X/n\rceil$。A、B 各取任意若干段，可相交。$I_A$ 只计完整落在 A 的某一段内的窗口，仍偶延拓且零处为零。写 $p_A=\sum_{i\in A}1/a_i$（随 n 变），B 同理。固定区间 $D,D'\subset[0,1]$，定义真实正向计数
$$N_{AB}(k)=\sum_{h/X\in D,\ (h+k)/X\in D'} I_A(h)I_B(h+k).$$
则一致于切法、A、B，有
$$\boxed{\sup_{l\in\mathbb Z}\frac1n\sum_{l\le k<l+n}\left|\frac{N_{AB}(k)}X-rp_Ap_B1_{r\mid k}\,|D\cap(D'-k/X)|\right|^2=o(1).}\tag{82}$$
特别地，令 $D=D'=[0,1]$。对任意步长指标集 Z（可依赖切法），
$$\boxed{\sum_{j\in Z}N_{AB}(a_j)=rp_Ap_B\,X|Z|+o(nX).}\tag{83}$$
这里用了 $a_j$ 不重复、$a_j/X=o(1)$、§49 的整除性和 Cauchy。取 A、B、Z 为三个相互隔开的正密度段，强迫 $\asymp nX$ 个真正分离的三窗等式 $W_A+a_j=W_B$，没有共端点。反向检验：合法步长 $(7,8,9,10,11,12)$ 已有 $7+12=9+10$，三窗两两隔开。它没有给两个连续区间和相等；不能把 A 窗和第 j 步拼成一窗。

**各段的谱逼近。** 令 $C_A=X^{-1}\sum_h w_X(h)I_A(h)e(h\theta)$，$C_A^0=(p_A/X)\sum_{\alpha\in G} F_X(\cdot-\alpha)$。先证明 $\|C_A-C_A^0\|_\infty=o(1)$ 一致成立。在各段分别计前缀（切点可重复）给 $C_A\ge-(M+J_n)/X$。跨切口的窗至多 $O(J_n T^2)=o(X)$，故 $C_A\le C+o(1)$。于是 G 的 $R/X$ 弧外可用 (77)。弧内注意 $r\nmid h, |h|<X$ 的全列占用总数是 $o(X)$：饱和先给三角权下此结论，删去末端 $\epsilon X$ 再令 $\epsilon\downarrow0$。又一致于 $0\le y\le X$，
$$\sum_{0<h\le y}I_A(h)=p_A y+O(n+J_n T^2).$$
上界按第一步，取 $\lfloor y/a_i\rfloor$；下界按末步，每段前 T 步共损失至多 $T^2$，全部向下取整损失至多 n。由分部求和，对有界 t，$C_A(\alpha+t/X)=p_A(\sin(\pi t)/(\pi t))^2+o(1)$，$\alpha\in G$。故一致逼近成立。

**有向去权。** 先将 $1_D,1_{D'}$ 换为支撑在 $(0,1)$、取值 $[0,1]$ 的固定光滑函数 g、g'（此处撇号指第二个函数）。将 $C_A,C_A^0$ 的权 $w_X(h)$ 换成 $g(h/X)$ 得 $U_A,U_A^0$，B 同理。这个乘子是固定光滑紧支撑函数 $g/w$ 在 $h/X$ 处的值；由二阶差分其卷积核 $\ll_g X/(1+X^2\|\theta\|^2)$。所以 $D_A=U_A-U_A^0$ 仍一致趋零，并且对 $K=2n$，
$$\|F_K*|D_A|\|_\infty\ll_g (M+J_n+K)/X,$$
因为原先 $|C_A-C_A^0|\le (C_A+d_A)+d_A+C_A^0$，$d_A$ 是重复计切点的实际对角量，两个非负谱的非零系数均 $O(1/X)$。由 Parseval $X\int|U_B|^2=O(1)$，故 $\lambda=XD_A\overline{U_B}\,d\theta$ 满足
$$\frac1K\iint F_K(x-y)d|\lambda|(x)d|\lambda|(y)\le\frac{X^2}K\|F_K*|D_A|^2\|_\infty\int|U_B|^2=o(1).$$
这里把 $|D_A(x)U_B(y)|$ 与 $|D_A(y)U_B(x)|$ 用平方和控制。对 $XU_A^0\overline{D_B}$ 同理。双积分控制任意平移带（取系数 $-k$），长 n 的区间内权至少 $1/2$。剩下的模型乘积系数是步长 $r/X$ 的黎曼和，给 $rp_Ap_B1_{r\mid k}\int g(t)g'(t+k/X)dt+o(1)$。最后各光滑函数除总长 $O(\epsilon)$ 的有限个边界区间外与指示相同，计数除以 X 和模型积分的误差均 $O(\epsilon+1/X)$，即得 (82)。

**首个缺口。** (82) 中切段数不能达到 $n/T$；三者隔开恰好失去拼接。若要求 j 紧邻 A 窗，每窗最多两种 j，总共 $O(X)$，落在 (83) 的误差内。下一步要保留共享端点的 k 依赖性，检验由前后两步增量同时产生的相关性，不能把固定集合 Z 的结论用到随窗而变的 Z。

## 53. 第 53 轮：任意输入窗权与随窗选择的移位 [已有严格数学证明]

(82) 的证明实际给出一个矩阵算子估计。固定 §52 的输出段族 B、区间 $D'\subset[0,1]$，定义
$$b(y)=1_{y/X\in D'}(I_B(y)-rp_B1_{r\mid y}),\quad H_l(h,k)=b(h+k),\qquad h\in\mathbb Z,\quad l\le k<l+n.$$
则在相同假设下
$$\boxed{\sup_l\|H_l\|_{\ell^2\to\ell^2}=o(\sqrt{nX}).}\tag{84}$$
这允许用**所有**实或复输入权，甚至只挑一个起点所发出的窗；稀疏时需注意归一化。证明：先以固定光滑 g 替换区间权。§52 双积分的不等式将另一侧换为 $U=X^{-1}\sum_h z_h e(h\theta)$，唯一用到它的是 $X\int|U|^2\le1$，恰等价于 $\sum|z_h|^2\le X$。所得第 $-k$ 个系数是 $X^{-1}\sum z_h b(h+k)$，误差一致于 z。回到硬截断时，每列仅 $O(\epsilon X+1)$ 处变化，Frobenius 范数 $O(\sqrt{n(\epsilon X+1)})$。先 n 后 $\epsilon\downarrow0$ 即得。无须对任意输入子集假设频谱非负。

**依赖于端点的选择。** 对每个 h 任取整数阈值 $t_h$，任取 $|z_h|,|v_k|\le1$，则一致有
$$\boxed{\sum_{h,k} z_h v_k 1_{k\le t_h}H_l(h,k)=o(nX).}\tag{85}$$
各列可能非零行之并至多 $X+n+1$。将 n 列等分成固定 L 段，阈值向下舍入到段边界，残差至多 $(X+n+1)\lceil n/L\rceil$。完整列段与选它的行组成矩形，逐个用 (84)，先 n 后 L 得证。两阈值之差也成立。因 $a_j$ 严格递增，取 $v_k=1_{k\in\{a_j\}}$，每个输入窗都可按其真实左右端点选择不同的 j 区间。可同样先按 h 作任意有界筛选。故例如 $j$ 严格在输入窗左侧、在右侧这两种选择均有主项，分别用相应步数乘 $rp_B$（非 r 倍数的步和输入窗共造成 $o(nX)$ 误差，另保留 $D'$ 截断）。

**反向测试。** $t_h$ 改为只选前一步或后一步时，可以逐项写成两次 (85) 的差，但两项的 $o(nX)$ 都允许全部 $O(X)$ 例外。下一步在这些例外上直接数矩阵中由相邻延拓保证的 1，比较所需与可得的算子范数量级。

## 54. 第 54 轮：相邻延拓的精确矩阵和量级障碍 [已有严格数学证明]

在 (84) 取整列、$D'=[0,1]$、$l=1$，简写 H。定义零一矩阵 E：每个 $h=S_j-S_i>0$ 在 $k=a_i$（若 $i\ge1$）、$k=a_{j+1}$（若 $j<m$）两列置 1，只保留 $h+k\le X$。正差唯一和严格递增使每行至多两项，每列至多 $2T$ 项（固定追加步，原窗在左或右，长度至多 T）。因而
$$\|E\|_{\rm op}\le2\sqrt T,\qquad \sum_h E(h,y-h)1_{1\le y-h\le n}=2\,1_{1\le y\le X}(I(y)-1_{y\in\{a_j\}}) .\tag{86}$$
第一式由逐行 Cauchy 后按列求和。第二式在每个已占用的非单步输出窗上分别删去首步、末步，反向恢复唯一；严格递增保证两步不同。越界的矩阵项延拓为零。于是 $\|E\|_F^2\sim2pX$，且在 §49 条件下
$$\langle E,H\rangle_F\sim 2p(1-rp)X,\qquad \|H\|_{\rm op}\ge \sqrt{(p(1-rp)+o(1))X}.$$
后式仅用一列的平方和。若改用 E 的内积除以核范数 $\|E\|_*$，得到的下界只有 $\asymp\sqrt T$：$\|E\|_F^2/\|E\|_{\rm op}\le\|E\|_*\le\sqrt n\|E\|_F$。把 E 沿每条 $h+k=y$ 平均可以保留内积，但 (86) 说明所得矩阵就是截去单步的占用矩阵乘 $2/n$，没有独立的低秩描述。故单看一次延拓的命中率甚至不及单列下界。下一步换成同时使用左右两种延拓，按二者增量差统计，不再对 E 的线性内积作优化。

## 55. 第 55 轮：同时延拓的真实增量差与远窗重用 [已有严格数学证明]

回到假想正密度合法段，不需要 (F)、好尺度或外部定理，只需 $X/n\to\infty, X/n^2\to0$ 和调和和趋于 $p>0$。令 $Q=\lfloor X/(4n)\rfloor\asymp T$，把步长值按长度 Q 的整数格切分。令 $\mathcal P$ 为同格的 $i<j$、$j-i\ge2$，$k_{ij}=a_j-a_i$。每对给出一个非空中窗 $h=S_{j-1}-S_i$，两向延拓 $h+a_i,h+a_j$ 都至多 $Qn\le X/4$，差恰为 $k_{ij}$。定义 $R^{ij}_{\rm out}(k)$ 如 (1)，只计同号且两实际正窗与步长段 $[i,j]$ 三者两两分离、无共用前缀端点的项。则
$$\boxed{|\mathcal P|\asymp nT,\qquad |\mathcal P|^{-1}\sum_{(i,j)\in\mathcal P} R^{ij}_{\rm out}(k_{ij})\ge 2p^2/3-o(1).}\tag{87}$$
特别地，存在 $\gg_p T$ 种不同的真实延拓差，各自有 $\gg_p X$ 对远窗重用该差。若需一条给定差对应的生成对，取该差下使 $R^{ij}_{\rm out}$ 最大的那对。

**证明。** 格大小 $m_b\le Q$，$\sum m_b^2\asymp nQ$ 由 Cauchy 及格数 $O(n/Q)$，去对角与相邻下标只损失 $O(n)$。由 (1)，
$$\sum_b\sum_{i,j\in b}R(a_j-a_i)=\int\sum_b\left|\sum_{i\in b}e(a_i\theta)\right|^2d\mu(\theta).$$
固定 $R_0$，在 $\|\theta\|\le R_0/X$ 每一格的模平方为 $(1+o(1))m_b^2$，一致性来自 $Q/X=o(1)$。其质量先 n 后 $R_0\to\infty$ 为 $2p^2/3$，由差值密度即可。对称折半给未限制的下界。每个正 k 至多有 n 个生成对。用 (7) 而非仅用 (8) 的平方和，在 $K=Q,H=T$ 时近起点的 R 总量为
$$O\left(\frac{nQ\log(2T)+T(T^2+QT)}X\right)=O(\log(2T)+T^2/n)=o(T).$$
正 k 无跨零、同起点、同终点或真包含贡献。乘 n 再除 $|\mathcal P|$ 仍为 $o(1)$。最后，固定生成对，与 $[i,j]$ 相接或相交的任一窗起点只有 $O(T)$ 个选择，长度也只有 $O(T)$ 个选择；给定该窗、符号和方向，另一正窗由正差唯一决定。故额外删去的 R 至多 $O(T^2/X)=o(1)$，证得 (87)。由 $R\le1$ 和生成重数上限 n 得种数及远窗数。

**为什么仍未矛盾。** 延拓本身对每个 k 贡献至多 $2n/X=O(1/T)$，而 (87) 的远端贡献平均有正下界。远窗重用的是两个和之差，不是同一正差 $S_b-S_a$ 的两种实现。若写成 $W_2+a_i=W_1+a_j$，三个区域已隔开，不能直接拼接。这也说明用唯一性断言同一延拓差的所有其他实现都靠近原位置会给出错误方向。

### 全局数学审计 11（第 51–55 轮）

1. §51 卷积前的 $B_U$ 为相位均值的模平方，$F_K*B_U$ 为 $1/q$，并非零。$X/(Kq)$ 对固定 $\beta$ 有界；需先取 n 极限。§52 中任意切法的错误由 $J_n T^2/X$ 控制，阶数不可换成 $J_n=\Theta(n/T)$。§53 是对任意输入的算子估计，不允许每个 k 独立选输入向量。逐窗阈值用固定数矩形逼近后再送矩形数趋于无穷。
2. §54 中每个非单步**输出**恰有两种来源，单个输入的延拓数可以是零、一或二；二者的差异不影响 (86)。若忽略 E 的核范数而只用 Frobenius 大小，会把可得的算子下界高估。§55 去对角前使用非负模平方，删近起点时使用正 k 才可略过零移位，删第三段邻域时用到跨长度正差唯一。
3. (81)–(85) 将 (F) 的限制从全局有权相关推进到局部有向计数，但 (86) 精确指出拼接事件缺少的精度。(87) 独立于 (F)，表明真实延拓差必与大量远窗重合，仍非原题的碰撞。反向查小例：$(7,8,9,10,11,12)$ 的 21 个正差全异，上述分离等式确实成立。未发现正密度合法无限族。固定子群外仅有小峰的 (F) 和由 §19 推到碰撞仍是两处缺口。
4. 下一步改查 **相同输出的四个前缀角**：若 $W_2-W_1=a_j-a_i$，用两窗各自的首末步删减，判断何种秩差和步长差能强迫另一个命中；先检验同长度情形在 (87) 中占多少，再讨论异长度。不能再次用单次延拓的矩阵内积作为矛盾。

## 56. 第 56 轮：异长且相隔正比例的远窗，删一步不再命中 [已有严格数学证明]

在 §55 条件下，存在仅依赖 p 的 $c>0$ 和有限 G，使至少 $cT$ 种延拓差 k 各有一个生成对及至少 $cX$ 个实现 $W_2-W_1=k$，同时满足
$$\boxed{\min(r,s,|r-s|)\ge cT,\quad \gcd(r,s)\le G,\quad [i,j],W_1,W_2\ \text{两两相距至少 } cn\ \text{个步长下标}.}\tag{88}$$
这里 $r,s$ 为两远窗的长度。特别地，两窗各自删去任意一个首步或末步后，新的差绝对值至少 $cn-Q$；原短移位完全丢失。

**逐项排除。** 单算同长，长度 r 的窗口每移动一个起点增量至少 r，所以 $0<|W_2-W_1|<Q$ 的同长对至多 $O(nQ\log(2T))$，贡献到 (87) 的平均为 $O_p(\log(2T)/T)$。要把距离增至正比例，在 §55 的 (7) 改取 $H=\lceil 2\eta n\rceil$；与生成段靠近的窗有 $O((\eta n+T)T)$ 种。于是相距不足 $\eta n$ 的全部损失为 $O_p(\eta)+o(1)$，这里固定 $\eta>0$ 再令 n 增大。每个 k 中长度不足 $\eta T$ 的任一端也只损失 $O(\eta)$，因选定该端后另一端由正差唯一决定。

余下两窗中，记先出现者长 u，后出现者长 v，先者最大步长为 a。后者步长至少 $a+\eta n$。故 $(u-v)a\ge v\eta n-Q$，从而最终 $u-v\ge\eta^2T/2$。若 $\gcd(r,s)>G$，候选长度对至多 $\sum_{d>G}\lfloor T/d\rfloor^2\le T^2/G$。固定长度对和第一窗起点，第二窗起点因间距至少 $\eta T$，只有 $O(1/\eta)$ 种能落在宽 $2Q$ 的范围。这一项对 (87) 的平均贡献为 $O_p(1/(\eta G))$（先乘生成重数上界 n，再除以 $X|\mathcal P|$）。先取 $\eta$ 充分小再取 G 大，保留正下界，照 §55 选择差及实现即可。最后删步时两步的差绝对值至少 $\eta n$，故任何端点选择都离开原来的短移位带。

**方向修正。** 直接同步删首末步会退出小移位范围。若各窗保持长度并向右平移一步，差的改变量反为两个端点增量之差。下一步检验这种平移能否多次留在 $O(T)$ 带内，尤其是附加同一生成对或相邻生成对时的限制。尚不能由 (88) 推出碰撞。

**复核记录（§52–56）。** `lake env lean experiments/erdos357/ShiftEnergy.lean` 在 Lean 4.33.0（`d8b18978322de05a8f3dba51ef03cf5461676c17`）通过 46 条有限引理。新增 `kernelCross`（带双积分的交叉乘积界）、`extendBoth`、`extensionGap`（延拓公式及整数步差下界）、`lengthGap`、`deleteEnds`（秩长差与删步估计）。`#print axioms` 对 `kernelCross`、`lengthGap` 为 `propext, Classical.choice, Quot.sound`，对其余三条为 `propext, Quot.sound`，全部 46 条仅用前三者的子集。未形式化完整算子估计、渐近计数或原题。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 全部通过。`extension_tests` 用从 $n/2$ 起贪心接受每个保持正差唯一的步长所得的 4 条有限列，$n=64,128,256,512$ 时长度分别为 19、27、41、61，各取 4 个尺度。核查有向复输入相关系数、21208 次一步延拓、474 个生成对、19221 次分离远窗匹配（其中 8584 次同长）、76884 次删端点不等式。远窗数按生成对计重，有限实验不保证正比例秩距或 (88) 的渐近种数；这些长度也没有给出固定正密度的无限族。

## 57. 第 57 轮：增长步数的保长同步平移 [已有严格数学证明]

沿用 §55 的正密度假设，不用 (F)。仍取 $Q=\lfloor X/(4n)\rfloor\asymp T$。存在仅依赖 p 的 $c>0,C<\infty$，使对每个整数
$$1\le L\le c\min(\sqrt T,n/T),$$
至少 $cXT/L$ 个不同的有序正窗对 $W_1=W(b,r),W_2=W(d,s)$ 有实际生成对 $i<j$，满足
$$\begin{gathered}
k_0=W_2-W_1=a_j-a_i,\quad j-i\ge2,\qquad
\boxed{0<k_0<Q/2,\quad 0<|k_t|<Q\quad(0\le t\le L),}\tag{89}\\
k_t=W(d+t,s)-W(b+t,r),\quad r,s\asymp T,\quad |r-s|\ge cT/L,\quad \gcd(r,s)\le CL.
\end{gathered}$$
三段在平移过程中两两相距至少 $cn/L$ 个下标。还可使 $a_i,a_j$ 在 §55 的同一格。$k_0$ 至少有 $\gg_p T/L$ 种，每种各有 $\gg_p X/L$ 对（从总数删去低重数项后）。不声称所有 (88) 的窗对都有这一性质；当 L 增长，分离度和重数下界减小。

**先筛真实端点。** 取 $T/8\le r\le T/4$，起点 $0\le b\le m-r-L$。这些窗有 $\gg_p X$ 个，在平移中和均小于 X。记 $D(b,r)=a_{b+r+1}-a_{b+1}$，这是保长右移一步的增量。可用末下标 $\le m$ 的范围内，$\sum_u(a_{u+h}-a_u)\le hn$。故固定充分大的 $A=A(p)$，每个长度删去 $D(b,r)>AT$ 的窗及两端 $v=b+1,b+r+1$ 任一处 $a_{v+L-1}-a_v>AL$ 的窗，只损失 $O(n/A)$ 个。保留窗满足
$$|W(b+t,r)-W(b,r)-tD(b,r)|\le AtL\quad(0\le t\le L).$$
将 D 以宽 $Q/(8L)$ 分箱，共 $O_p(L)$ 箱。同箱两窗的 $|k_t-k_0|\le Q/8+2AL^2\le Q/4$（缩小 c）。这一步尚未假设 $k_t$ 不为零。

**同时找小差和相近增量。** 将 §55 的每个 Q 格再平分为两格。对每个保留窗和每个步长 $a_i$，按三项 $(W+a_i,\ a_i\text{ 的半格},\ D\text{ 的箱})$ 分类。$\gg_p Xn$ 个对象落在 $O_p(X(n/T)L)$ 类，Cauchy 给 $\gg_p XnT/L$ 个有序相等键对。固定一步下标与一窗后，若另一步下标相同或相邻，另一窗由正差唯一性确定，故可删 $O(Xn)$ 项。其余交换次序后正好给 $W_1+a_j=W_2+a_i$，$i<j$，且 $k_0<Q/2$（半格按实长度分割）。

**恢复几何分离。** 记 $H=\lceil\eta n/L\rceil$。对每个生成对，与 $[i,j]$ 距离不足 $2H$ 的一窗至多 $O((H+T)T)$ 种，另一窗唯一，生成对至多 $nQ$ 个。两窗起点距离不足 $3H$ 的，(7) 给 $O(nT\log(2T)+(H+T)T^2)$ 对，每对至多 n 个生成对。故总损失相对于 $XnT/L$ 为 $O(\eta+LT/n+L\log(2T)/T)$。先选 $\eta$ 小，再缩小 c，保证 $H\ge 4T$ 并保留正比例。仿 §56，公因数大于 $CL$ 的长度对数至多 $T^2/(CL)$，每个第一窗起点仅 $O(1)$ 个第二起点，故再损失 $O(n^2T^2/(CL))$。选择 C 足够大。先后两窗步长差至少 H，§56 的长度比较给长度差 $\gg_p T/L$。每对窗去掉至多 n 重的生成标记后还有 $\gg_p XT/L$ 对。平移后两窗仍分离，合法性使 $k_t\ne0$；每个 $k_0$ 的实现数至多 X，故有上述种数。

**首个缺口。** (89) 确认能在增长步数中持续短移位。它未保证符号不变，亦无离散介值性质。下一步要求轨迹逼近零时也保留同一估计，检验微小初差的成本和端点曲率的影响。

## 58. 第 58 轮：初差与速度差的联合尺度，离散越零反例 [已有严格数学证明、已发现反例]

在 §57 的长度范围内，可把初差和增量差独立指定上限。取 $1\le U\le Q/2,\ 1\le V\le T$，记 $B=UV/T$。对于只依赖 p 的充分大常数 $B_0$，若
$$B\ge B_0\max(1,T^2/n),\qquad 1\le L\le\sqrt T,$$
则至少 $\gg_p XB$ 个不同窗对满足
$$\boxed{0<k_0=a_j-a_i<U,\quad |D(d,s)-D(b,r)|<V,\quad |k_t-k_0|\le tV+2AtL\quad(0\le t\le L).}\tag{90}$$
三段距离 $\gg_p nB/T$，$|r-s|\gg_p B$，$\gcd(r,s)\ll_p T/B$。这里 $D$ 是一步实际增量。若 $T^2=O(n)$，取 $L\le c\sqrt T$，$V=Q/(8L)$，$U=C_p L$（常数另依赖 $T^2/n$ 上界），则有 $\gg_p X$ 对从 $O_p(L)$ 的小差出发，连续 L 步留在 Q 带。若要求全程落在半径 R 的更窄带，取 $U=R/4,V=R/(4L)$，则 $C_p\max(\sqrt{LT},L^2)\le R\le Q$ 足够（同样要求 $T^2=O(n)$）。

**计数复核。** §57 筛窗不变。每个 Q 格细分为 $\lceil Q/U\rceil$ 格，增量箱宽 V。相等键的有序对至少 $\gg_p XnB$，删相同和相邻下标损失 $O(Xn)$。取 $H=\lceil\eta nB/T\rceil$，先定 $\eta$ 小再定 $B_0$ 大，保证 $H\ge4T$。与生成段过近的损失至多 $O(nU(H+T)T)$；远窗之间起点过近的损失至多 $O(n(nT+(H+T)T^2))$。后一个界来自 (7) 的证明：长度在 $[T/8,T/4]$，因此同长只需 $O(nT)$，无需对数。除以 $XnB$ 后总共 $O(\eta+1/B_0)$。剔除公因数大于 $CT/B$ 的长度对再损失 $O(n^2TB/C)$。其余照 §57，线性化误差本身不要求 $L^2\ll Q$，只有应用于 Q 带时另加此条件。

**最小越零。** 步长 $(7,8,9,11,12,13,14)$ 的 28 个正差互异。取 $W(0,3)=24,W(4,2)=25$，右移一步变成 $28,27$，有 $k_0=1,k_1=-1$。这是真实合法列上从最小正差跳到最小负差的例子。它只否定离散介值推理，未满足 (88) 的渐近量词。计数方法也有显式障碍：在 $U=O(1)$ 时要让 $UV/T$ 大于固定常数，V 必须与 T 同阶。下一步检验更强的要求：两窗在多步内的每个增量是否都能严格相同，以及这种现象是否有独立碰撞代价。

## 59. 第 59 轮：互素异长窗连续平移，差恒为 2 的合法无限例族 [已发现反例，密度趋零]

对每个充分大的整数 h，令 $r=3h+1,s=2h+1,L=\lfloor h/2\rfloor$。$\gcd(r,s)=1$。构造三段步长，以下段内编号都从 0 开始：
$$C,C+1,C+2;\qquad A+4i\ (0\le i<r+3L);\qquad B+4\lfloor ri/s\rfloor\ (0\le i<s+2L).$$
取 $P=4\sum_{i=0}^{r-1}(L+i)-4\sum_{i=0}^{s-1}\lfloor ri/s\rfloor$，选择 $10000s^4\le A<10000s^4+s$ 使 $rA+P+2$ 被 s 整除（互素）。令 $B=(rA+P+2)/s$，$C=A-\lfloor A/(10s)\rfloor$，n 取最大步。严格递增且都在 $[n/2,n]$，因 $C/A\to1,B/A\to3/2$ 且段内波动 $O(s)$。

取 $b=3+L,d=3+r+3L$，则
$$\boxed{W(d+t,s)-W(b+t,r)=2=a_3-a_1\qquad(0\le t\le L).}\tag{91}$$
初值由 P 的选择，两个一步增量分别是 $4(\lfloor r(i+s)/s\rfloor-\lfloor ri/s\rfloor)=4r$ 和 $4r$。三段始终分离，两个长段内部相邻步的差至多 8。若取 $X=8sn$，则 $T=16s$，初差来自真实生成对。要求原点为零的同格条件时取偶数 h：此时 $P\equiv-1\pmod s$（用 $\sum_{i<s}\lfloor ri/s\rfloor=(r-1)(s-1)/2$ 及 $2r\equiv-1,\ 4L\equiv-1\pmod s$），所以 $A=10000s^4+2$，$C\equiv 2\pmod{2s}$，前三步同格。

**查全部窗口。** 若两个非空窗口的和相等，令它们在三段内所用步数的差为 $w,u,v$。每窗实际和与三段内分别使用基值 $A(1-1/(10s)),A,rA/s$ 计算的和相差 $O(s^2)$，因为 $B-rA/s=O(s)$。故
$$\left|\frac{A}{10s}\big((10s-1)w+10su+10rv\big)\right|=O(s^2).$$
$A/(10s)\gg s^3$，括号内整数只能为零。模 10 得 $10\mid w$，而 $|w|\le3$，故 $w=0$，$(u,v)=m(r,-s)$。由 $s+2L<2s$ 得 $|m|\le1$。若有一窗只在首段内，另一窗首段用量相同，若还含后段则多至少 A，首段内部差别至多 3，不可能；若两窗都在首段内，同长严格单调。其余情况两窗首段部分均为空或同一个后缀。模 4 比较原和得 $0\equiv m(rA-sB)\equiv -2m\pmod4$，所以 $m=0$。两个窗口总长度相同，从而起点相同。此证明也检查了跨段长窗。

**限度。** 此族 $m_{\rm steps}=\Theta(s)$、$n=\Theta(s^4)$，密度趋零；未实现 (88) 的正比例秩距、每个 k 的大重数或 (89) 的全局对数。即便增量完全相等、时间与窗长同阶、初差来自第三段，也不能单凭一对轨迹强迫碰撞。下一步检查高重数时能否排除所有增量相等的情形。

## 60. 第 60 轮：许多窗与同一条轨迹同步时，重叠起点强迫正的二阶差分 [已有严格数学证明]

令 $P(t)=W(b+t,r)$，$0\le t\le L\le m$，取 $L\ge4$。设有 N 个不同的 $(d,s)$，$s\ge\alpha T$，对每个都允许自己的常数 $z_{d,s}$，且
$$|W(d+t,s)-P(t)-z_{d,s}|\le E\quad(0\le t\le L),\qquad |W(d,s)-P(0)|\le Q.$$
令 $H=\lfloor L/2\rfloor$，$\Delta_u P(t)=P(t+u)-P(t)$，
$$B_P=\max_{0\le h\le H,\ 0\le t\le L-H-h}\Delta_h\Delta_H P(t).$$
则
$$\boxed{N\ll_\alpha (1+n/L)\left(1+\frac{B_P+4E}{L}\right).}\tag{92}$$
更具体地，若两个伙伴起点为 $d,d+h$，$1\le h\le H$，长度分别为 $s_1>s_2$，则每个 $0\le t\le L-H-h$ 都有
$$\boxed{\Delta_h\Delta_H P(t)\ge H(s_1-s_2)-4E.}\tag{93}$$
这里只用整数步长严格递增和 $Q=o(n)$，不依赖合法性。对始终留在 Q 带的轨迹取 $E=Q,z=0$；对差恒定的轨迹可取 $E=0$。

**证明。** 在第一条轨迹时刻 $t+h$ 与第二条时刻 t，两窗起点相同。各再移动 H，长度较长者的和增量至少多 $H(s_1-s_2)$，因为每次移动其新加入的步至少多 $s_1-s_2$，移除的步相同（亦即 `incrementSeparation`）。换成 P 产生四项误差，常数偏移均抵消，得 (93)。把起点切成至多 $1+n/H$ 个宽 H 的格。初始和在一个长 $2Q<n/2$ 的区间内，故同起点不能有两种长度，且起点增加时长度不增。每格的最长、最短窗应用 (93)，至多有 $1+(B_P+4E)/H$ 种长度。每种长度的起点至多 $1+2Q/(\alpha T)$ 个，证毕。

**对 (88) 的限制。** (88) 共有 $\gg_p XT$ 个不同窗对，第一窗至多 X 种。若正比例的这些窗对保持常差 L 步，且 $L\gg n/T$（此处要求 $LT/n\to\infty$），则有 $\gg_p X$ 个第一窗各有 $\gg_p T$ 个伙伴。每个这样的 P 必有 $B_P\gg_p L^2T/n$；若只要求不出 Q 带，另需 $L/\sqrt n\to\infty$。尤其，§59 的**线性**轨迹在 $LT/n\to\infty$ 时不能解释这些高重数的恒差匹配。该结果尚未排除曲率恰为 $\asymp T/n$ 的 P。§57 保证的时间和重数都达不到上述同时条件，不存在尺度矛盾。

### 全局数学审计 12（第 56–60 轮）

1. (88) 的最大公因数筛选先对全部正移位求和，不能对每个 k 单独节省 $1/G$。§57–58 使用的是新的相等键计数，并未要求在每个旧命中上实现同步平移。生成重数上界 n 在删近秩和去掉标记时分别使用；$H\gg T$ 的条件需要控制 $LT/n$ 或 $T^2/(nB)$。
2. §57 的端点变化只控制至 L，逐步误差累加为 $O(L^2)$。§58 的 $1,-1$ 真例排除离散介值论证。§59 复核了跨段窗、首段后缀和模 4 余数；例族只说明单对长时间恒差不足，密度与所需重数均不足。§60 在两个伙伴之间错开 h 个时刻比较同起点窗口，常数误差可消去，普通带误差则须付四次。
3. **回到原题。** 这五轮的进展是实际异长窗口的同步平移下界、单对推理的反例和高重数轨迹的二阶差分限制。它们没有利用 (F)，也没有从 §19 的对角质量推出碰撞。特别是 (89) 只给 $\gg_p XT/L$ 对，(92) 允许每窗 $O(n/L)$ 个线性伙伴，$n/T\to\infty$ 时仍有余量。没有证明或反驳 $f(n)=o(n)$。
4. 下一步不再追求单轨迹的更长寿命。检验 (93) 对**众多不同的 h** 同时成立时能否强迫局部指数轮廓；先看每个固定 h 能否由相隔 h 的伙伴给出互相冲突的长度差。保留整段 (F) 的独立缺口。

**复核记录（§57–60）。** `lake env lean experiments/erdos357/ShiftEnergy.lean` 在 Lean 4.33.0（`d8b18978322de05a8f3dba51ef03cf5461676c17`）通过 52 条有限引理和 52 项 `#print axioms`。新增 `windowAdvance` 只用 `propext`，`constantGap` 用 `propext, Quot.sound`，`driftSum`、`endpointDrift`、`countResidues`、`partnerCurvature` 用 `propext, Classical.choice, Quot.sound`。首次 `countResidues` 中 `omega` 未展开绝对值，补 `rw [abs_le]` 后重跑通过。只验证有限步骤，未形式化渐近计数、整个例族或原题。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 全部通过。35 组 §59 构造共枚举 1249300 个正差并检查 458 个平移时刻；§58 的 28 个正差及越零单独精确检查。另 18 组轨迹（包括未要求唯一性的连续步长对照）检查 4686 对正初差异长窗，其中 1152 对跳过零、62 对差恒定，另查 286 次 (93) 的逐伙伴误差版本。这里的 18 组允许邻近和重叠，不能用这些比例推断 (88) 的渐近频率。

## 61. 第 61 轮：相同长度差的两对伙伴给出平移求和恒等式 [已有严格数学证明]

在 §60 取 $E=0$。写 $D(t)=P(t+1)-P(t)$（$0\le t<L$），$A(x)=a_{x+1}$。每个伙伴 $(d,s)$ 都满足
$$D(t)=A(d+s+t)-A(d+t).$$
因此按 d 排序时右端点 $d+s$ 也严格递增。取一对 $(d,s),(d+h,s-u)$，$u>0$，则 $w=h-u>0$。记第二窗右端点 $e=d+h+s-u$。将第一窗向右移 h 后比较，有
$$F(t):=\Delta_h D(t)=A(e+u+t)-A(e+t)\ge u\qquad(0\le t<L-h).$$
同一对伙伴还满足 $\Delta_w D(t+s)=\Delta_h D(t)$：展开左边，用第一窗表示 $D(t+s)$、用第二窗表示 $D(t+s+w)$ 时起点并不相同；直接用 $D(t)=\Delta_s A(d+t)=\Delta_{s-u} A(d+h+t)$，可得
$$\Delta_{s-u}D(t+h)=\Delta_s D(t)$$
（两边都是 $\Delta_s\Delta_{s-u}A(d+t+h)$），移项即得，范围 $t+s+w<L$。

若另有一对同样长度差 u、起点差 g、第二窗右端点 $e+v$，$v>0$，则 $\Delta_gD(t)=F(t+v)$。令 $S_jF(t)=\sum_{0\le i<j} F(t+i)$。利用 $S_i\Delta_j=S_j\Delta_i$ 得
$$\boxed{S_h F(t+v)=S_g F(t),\qquad S_w F(t+s)=S_h F(t).}\tag{94}$$
第一式将 $S_h$ 作用于另一对的等式，第二式将 $S_h$ 作用于 $\Delta_wD(t+s)=\Delta_hD(t)$。只在所用 D 的下标均小于 L 时使用，例如 $h,g,v\le J$ 时，第一式对 $0\le t<L-3J$、第二式对 $0\le t<L-s-2J$ 有效。

**同 h 时立即矛盾。** 若 $g=h$，则 $F(t+v)=F(t)$，在 $0\le t<L-h-v$ 成立。若 $L\ge s+4J$，把 (94) 第二式对 $t=0,\dots,v-1$ 求和，得到 $w S_v F(0)=h S_v F(0)$，与 $w<h$ 及 $F\ge u$ 矛盾。这个排除不限于线性轨迹，且不使用正差唯一性。下一步用第一式处理 $g\ne h$，再计算多伙伴时必需的长度差重复。

## 62. 第 62 轮：正性与两次滑动求和排除不同间距，得到恒差总数节省 [已有严格数学证明]

保留 §61 两对及符号，$h,g,v\le J,\ s\ge 2J,\ L\ge s+8J$。则
$$\boxed{g>h,\qquad \left\lfloor\frac{s-2h}{v}\right\rfloor(g-h)\le\frac{hu}{h-u}\le u(u+1).}\tag{95}$$
特别地，若 $T/\sqrt n\to\infty$，每条固定轨迹 P 与 $\alpha T\le s\le T$、初差至多 Q、**恒差** $L\ge T+8\lceil\sqrt n\rceil$ 步的伙伴数一致满足
$$\boxed{N\ll_\alpha \sqrt n+n^{1/4}\sqrt T=o(T).}\tag{96}$$
对 §56 的所有窗对，能在此时间内始终保持初差的至多 $O_p(X n^{1/4}\sqrt T)=o(XT)$ 对。这里对越出序列边界的对不作延拓，初差允许依伙伴任意变化。这比 (92) 多排除了具有任意曲率的高重数恒差轨迹。

**证明 (95)。** 令 $B=S_v S_h F>0$。因 $\Delta_1 S_v=\Delta_v$，由 (94)
$$B(t+1)-B(t)=S_gF(t)-S_hF(t).$$
故 B 的单调方向只由 $g-h$ 决定。求和算子彼此可交换，并与平移交换，故 (94) 两式对 B 仍成立。以下只用 $0\le t\le s$ 的第一式和 $t=0$ 的第二式；额外求和最多平移 $2J$，单调性用到 $s+2J$，均在所给 L 范围内。若 $g\le h$，B 不增，$S_wB(s)\le S_wB(0)<S_hB(0)$，矛盾。故 B 递增，令 $Y=S_h B$，有
$$Y(t+v)=S_gB(t)\ge(g/h)Y(t),\qquad w B(s)\le S_wB(s)=Y(0)\le h B(h).$$
令 $k=\lfloor(s-2h)/v\rfloor$，则 $h+kv+h\le s$。从 h 起迭代得
$$h B(h)(1+k(g-h)/h)\le (g/h)^kY(h)\le Y(h+kv)\le hB(s).$$
约去正量即得 (95)，末步用 $h/(h-u)=1+u/(h-u)\le 1+u$。此处完全没有假设真实步长差本身单调。

**证明 (96)。** 固定长度起点数至多 $1+2Q/(\alpha T)=O_\alpha(1)$，故每种长度只保留一个。按起点增加排序，长度严格下降、右端点严格增加。将起点分为 $O(n/J)$ 个宽 $J=\lceil\sqrt n\rceil$ 的格。格内相邻下降量记 u，所有格的下降量总和至多 T。任意两次等量下降按发生次序排列，第二右端点之差 v 为正且不超过起点差，故 $v\le J$。由 (95)，重复出现的 u 必有 $u(u+1)\ge\lfloor(\alpha T-2J)/J\rfloor$。取 $U=\lfloor c_\alpha\sqrt{T/J}\rfloor$，$c_\alpha$ 充分小，则每格至多 U 次 $u\le U$ 的下降，其余总共至多 $T/U$ 次。加上每格首窗，得 $N\ll_\alpha(n/J)(1+U)+T/U$，即 (96)。若只统计存在完整 L 步轨迹的窗，此上界仍成立。

**首个未证步骤。** (96) 能排除大量长时间**精确**恒差。§57 给出的是 $L\ll\min(\sqrt T,n/T)$ 步内差值留在一个带中，两者没有矛盾。下一步检验 (94) 在允许逐时刻误差时的稳定性，尤其是两次求和能否消去取相邻差时的误差。

## 63. 第 63 轮：允许增长误差的同步上界 [已有严格数学证明]

令 $T/\sqrt n\to\infty,\ T=o(n)$，固定 $\alpha>0$。计所有 $\alpha T\le r,s\le T$ 的真实有序窗对，要求两窗都可右移 $4T$ 步，$k_t=W(d+t,s)-W(b+t,r)$。若 $E=o(T^2/n)$，则
$$\boxed{\#\{((b,r),(d,s)): |k_0|\le Q,\ \max_{0\le t\le4T}|k_t-k_0|\le E\}=o(XT).}\tag{97}$$
只需 $n/2\le a_1<\dots<a_m\le n$ 为整数，甚至不需正差唯一性。对 (88) 的推论：其中至少常数比例的窗对在 $4T$ 步内的差值变动至少 $c_p T^2/n$。末端不能平移的第一窗或第二窗至多 $O(T^2)$ 种，每种至多 $O_p(T)$ 个伙伴，故损失 $o(XT)$；若没有固定的变动下界，可沿子列逐次把系数取为 $1/j$，违反 (97)。

**剔除稀疏例外。** 写 $H=n/T\to\infty$，$H=o(T)$。若有 $\gg XT$ 对，则固定充分大常数 C，把伙伴窗 $(d,s)$ 限于
$$A(d+4T)-A(d)\le CT,\qquad A(x)=a_{x+1}.$$
这在 $s\ge1$ 且可平移 $4T$ 时有定义。因总变差至多 n，坏 d 至多 $4n/C$，坏窗至多 $4nT/C$，每窗每种第一长度有 $O_\alpha(1)$ 个初始近窗，故仍有 $\gg XT$ 对。固定一个 $P(t)=W(b+t,r)$，有 $\gg T$ 个好伙伴，按每长度只保留一个，仍有 $\gg T$ 个。按起点排序时长度严格下降。若两起点差 $h\le T$、长度下降 u，则 $h\gg_C uH$：此时第一伙伴右移 h，窗和增加至多 $hCT$，又至少 $un/2-2Q$，可取 $h\ge uH/(3C)$。所以在任意宽度 T 的区间内，同一族伙伴的起点和右端点分别有间距 $\gg_C H$（对右端点这里只指起点同在该区间的伙伴）。

**选出两对。** 全部相邻起点差之和至多 n，长度下降总和至多 T。故有 $\gg T$ 对相邻伙伴的起点差 $\le C_1H$、下降量 $\le C_1$，其中 $C_1$ 固定；选出 $\gg T$ 对具有同一个 u。固定小常数 $0<\lambda<1/8$，按每对的第二起点切宽 $\lambda T$ 的格，某格至少有 $\gg\lambda T/H$ 对。取该格最前与最后两对，按 §61 写起点差 h,g 和第二右端点间距 v。上述间距下界和右端点的顺序给
$$h,g\le C_1H,\qquad c\lambda T\le v\le\lambda T,$$
其中 c 不依赖 $\lambda$。这里全取同一固定 u 的目的是让两条端点差可以直接平移比较。

**消去误差。** 这次改用 $D(t)=(P(t+T)-P(t))/T$ 和 $\bar A(x)=T^{-1}\sum_{i<T} A(x+i)$，从每个伙伴得到
$$D(t)=\Delta_s\bar A(d+t)+O(E/T)\quad(0\le t\le3T).$$
取 $F=\Delta_hD$。照 §61 相减得 $F(t)=\Delta_u\bar A(e+t)+O(E/T)$，且 $\Delta_gD(t)=F(t+v)+O(E/T)$，$\Delta_wD(t+s)=F(t)+O(E/T)$。只在涉及的 D 下标不超过 $3T$ 时使用。下文用到的 F 下标最多 $s+v+2C_1H<3T/2$，故 $e+t+u+T\le d+4T$（充分大 n），由第一伙伴的好条件与严格递增，
$$u/2\le F(t)\le 2Cu.$$
上界用 $T\Delta_u\bar A(x)=\sum_{i<u}(A(x+T+i)-A(x+i))$。对两个近似恒等式作用 $S_h$，(94) 两式的加性误差均为 $O(hE/T)=o(1)$。将第一式减去 $S_hF(t)$ 后对 $0\le t<s$ 求和，左侧望远镜为 $S_v\Delta_s S_h F(0)$。用第二式代入，并用 $h=w+u$，得
$$\boxed{\sum_{t<s}(S_g-S_h)F(t)=\sum_{t<v}S_uF(t+s+w)+o(T).}\tag{98}$$
若 $g\le h$，左侧非正，右侧至少 $vu^2/2+o(T)$，不可能。若 $g>h$，左侧至少 $su/2$，右侧至多 $2Cvu^2+o(T)$。先选 $\lambda<\alpha/(8CC_1)$ 再取极限，同样不可能。证明完毕。

**边界。** (97) 的误差尺度相对 Q 只有 $O(T/n)$，且时间长于 §57。由此不能断言离开 Q 带，不能断言漂移方向，更不能断言越零或碰撞。下一步用接近指数的前缀检验 $T^2/n$ 是否已经是仅靠严格递增可得的最优尺度。

## 64. 第 64 轮：指数前缀达到漂移下界的数量级 [已发现反例，未要求正差唯一]

沿用 [指数短窗](exponential_short.md) 的 $n=12D,m=\lfloor D/10\rfloor, F(x)=10D^2(e^{x/D}-1), S_i=\lfloor F(i)+1/2\rfloor$，故步长严格递增、在 $[n/2,n]$ 内，且 $m\asymp n$。令 $X=nT/2$，取任意 $\sqrt n=o(T),T=o(n)$ 的整数 T。存在 $\gg XT$ 对实际整数窗，$r,s,|r-s|\asymp T$，起点相距 $\asymp n$，满足
$$\boxed{0<k_t<Q/2\quad(0\le t\le4T),\qquad k_0\asymp T,\quad \max_{t\le4T}|k_t-k_0|\asymp T^2/n.}\tag{99}$$
所以 (97) 的小 o 不能任意改成大 O，亦不能由 (97) 所用条件迫使大多数近窗对离开 Q 带。

**证明。** 取 $T/2000\le s\le T/1500,\ 1.02s\le r\le1.03s,\ 0\le b\le D/50$。令 $U_r(b)=F(b+r)-F(b)$，取 [精确回归](exp_return.md) 中的 $R=D\log((e^{r/D}-1)/(e^{s/D}-1))$，$j=\lceil R\rceil+1,d=b+j$。因 $R/D=\log(r/s)+o(1)$，最终 $0.01D<j<0.04D$，两窗在全部所需时刻均有效。实初差为
$$k^*=U_s(d)-U_r(b)=U_r(b)(e^{(j-R)/D}-1),\qquad 1\le j-R<2,$$
故 $10r\le k^*\le 25r$（用 $10D\le F'\le100D/9$）。同时平移后实差精确为 $e^{t/D}k^*$，整数差与实差相距至多 2。于是 (99) 成立，漂移下界取 $t=4T$，用 $T^2/n\to\infty$ 吸收舍入误差。每个 $(b,r,s)$ 都产生不同的窗对，选取数为 $\gg nT^2$。还可像 §56 删去大公因数的长度对。未要求 k 来自指定第三段，更没有验证全列正差唯一；原有指数构造只保证有限长度范围的唯一性。下一步检验 (97) 能否在更短平移时间内仍给出随时间成比例的下界，或需借助正差唯一性。

## 65. 第 65 轮：用平滑步长差和振荡积分缩短同步时间 [已有严格数学证明]

设 $H=n/T\to\infty$，整数 $H^2=o(L),\ L\le T$（故 $n^{2/3}=o(T)$）。在 (97) 的计数中只要求两窗可平移 L 步，仍只假设步长在 $[n/2,n]$ 内为严格递增的整数。固定 $\alpha>0$。则
$$\boxed{E=o(L/H)\quad\Longrightarrow\quad
\#\{((b,r),(d,s)): \alpha T\le r,s\le T,\ |k_0|\le Q,\ \max_{0\le t\le L}|k_t-k_0|\le E\}=o(XT).}\tag{100}$$
与 §63 的适用范围互有区别：(100) 允许 $L=o(T)$，(97) 只需 $T\gg\sqrt n$ 且比值趋于无穷。由 (88) 得到的正比例漂移下界相应为 $c_p L/H$，末端损失仍为 $o(XT)$。在 (99) 中把 $4T$ 换成 L，实差变动恰为 $\asymp L/H\to\infty$，所以对仅严格递增的模型此阶不能提高。

**1. 许多短窗对。** 反设沿一条子列有 $\gg XT$ 对，称第一窗为基窗，第二窗为伙伴。仍记 $A(i)=a_{i+1}$，$b_i=A(i+1)-A(i)\ge1$。对固定充分大的 C，要求每个伙伴 $(d,s)$ 的 $e=d+s$ 满足
$$A(\min(m-1,d+2T))-A(d)\le CT,\qquad
\sum_{i=x}^{\min(m-2,x+2L)} b_i\le CL\quad (x=d,e).$$
可另删 $e+2L\ge m$ 的伙伴，只损失 $O(LT)=o(X)$ 个伙伴窗。总变差至多 n，故另有 $O(n/C)$ 个坏 d 或 e，各影响 $O(T)$ 个窗，每窗初始至多 $O_\alpha(T)$ 个基窗。于是有 $\gg X$ 个基窗各有 $\gg T$ 个好伙伴。照 §63 按每长度保留一个，取起点差 $h\le C_1H$、长度下降 $1\le u\le C_1$ 的相邻伙伴，每个基窗有 $\gg T$ 对，且 $h\ge uH/(3C)$。记 $w=h-u$，则 $w\asymp H$。第二个伙伴为 $(d+h,s-u)$，两伙伴相减得
$$Z(t)=W(e+t,w)-W(d+t,h),\quad |Z(0)|\le2Q,\quad |Z(t)-Z(0)|\le 2E\ (0\le t\le L).\tag{101}$$
同一 $(d,e,h,u)$ 至多来自 $O_\alpha(T)$ 个基窗。固定某个 u（必要时抽子列），有 $\gg nT$ 个不同的 $(d,e,h)$。

**2. 中点与平滑。** 固定非负、积分为 1、支撑在 $(1/4,3/4)$ 内的光滑函数 $\phi$。在实数 z 处置
$$G(z)=L^{-1}\sum_{i=0}^{m-2} b_i\phi((i-z)/L),\qquad x=d+(h-1)/2,\quad y=e+(w-1)/2.$$
在 $[d,d+h]$ 和 $[e,e+w]$ 内有 $1/2\le G\ll_C1,\ |G''|\ll_C L^{-2}$：下界用 $b_i\ge1$ 和平移黎曼和，上界用好条件。将 $Z(t+1)-Z(t)$ 乘 $\phi(t/L)/L$ 求和，分部求和与 (101) 给绝对值 $O(E/L)$。直接展开则是 $\sum_{j<w}G(e+j)-\sum_{j<h}G(d+j)$。分别在中点展开，一阶项相消，故
$$|wG(y)-hG(x)|\ll_C E/L+H^3/L^2=o(1/H).$$
记 $z_x=H\log G(x)$，$z_y=H\log G(y)$，则
$$q=z_y-z_x=H\log(h/(h-u))+o(1/H)\in[c_0,C_0],\qquad
\left\|\frac{uH}{q}+\frac u2\right\|_{\mathbb R/\mathbb Z}=o(1).\tag{102}$$
这里 $0<c_0<C_0$ 固定，末式用 $u/(1-e^{-q/H})=uH/q+u/2+O(1/H)$；所有误差对各条边一致。

**3. 两端的分布。** 对固定半整数中点 x,y，h 至多有 $O_\alpha(1)$ 种：可行 h 同奇偶，增加 2 时两个窗都在首尾各添一步，后窗新增步的下标比前窗对应步分别大 $e-d$ 和 $e-d-u$，所以 $Z(0)$ 增加至少 $2\alpha T-u$。中间各长度的窗口也在边界内。由 (101) 即得。按 x 分成宽 T 的格，某格中有 $\gg T^2$ 条不同的 $(x,y)$ 边，且两端各至多 $O(T)$ 个可能顶点（$y-x=s-u/2$）。反复删掉度数低于 $c_1 T$ 的顶点，$c_1$ 固定充分小，余图仍有 $\gg T^2$ 条边且两端最小度均至少 $c_1T$。

固定任一端顶点，另一端的 z 值落在任意长 $1/H$ 的区间的邻居至多 $O(T/H)$ 个。确实，(102) 中 $H\log(h/(h-u))$ 在相邻整数 h 之间间距 $\gg1/H$，所以只有 $O(1)$ 种 h；给定 h，一端固定后另一短窗的起点每移一步其和至少增加 $\min(h,w)\gg H$，应用 (101)。对给定区间内的顶点按另一端统计边，再除以最小度，故两侧分别每个长 $1/H$ 的区间至多有 $O(T/H)$ 个顶点，按顶点计重，允许多个顶点有同一 z。

**4. 曲相位检验。** 令 $\mu,\nu$ 是余图两端各自在 z 上的均匀概率分布。上一步给每个长 $1/H$ 的区间质量 $O(1/H)$。任取光滑紧支撑于正半轴、在 $[c_0,C_0]$ 上等于 1 的非负截断 $\chi$。对每个固定非零整数 l，
$$\iint \chi(y'-x')e\!\left(\frac{luH}{y'-x'}\right)d\mu(x')d\nu(y')=o(1).\tag{103}$$
证明：各分布与宽 $\delta/H$ 的均匀概率密度卷积，$0<\delta<1$ 固定。核的导数为 $O_l(H)$，替换代价 $O_l(\delta)$；卷积后的两个密度各有 $L^\infty$ 范数 $O(1/\delta)$ 和 $L^2$ 范数 $O(1/\sqrt\delta)$。核的实线傅里叶变换一致为 $O_l(H^{-1/2})$，因相位 $luH/q-\xi q$ 在支撑区间的二阶导数绝对值 $\gg_l H$（亦可删一阶导数绝对值小于 $\sqrt H$ 的长 $O_l(1/\sqrt H)$ 的区间，余下分部积分）。由 Plancherel，平滑后积分为 $O_l(1/(\delta\sqrt H))$。先取 n 极限再让 $\delta\downarrow0$。

用均值 $1/J$、在零点取 1 的归一化 Fejér 核 $J^{-2}|\sum_{j<J}e(jt)|^2$ 检验 (102) 的相位。对固定 J，余图每条边的核值为 $1-o(1)$，所以乘 $\chi$ 后的全体顶点对平均有与 J 无关的正下界。由 (103) 展开，该平均至多 $\|\chi\|_\infty/J+o_J(1)$，取充分大的固定 J 矛盾。全程没有对增长的频率数要求一致性。

### 全局数学审计 13（第 61–65 轮）

1. §61 比较的是第二伙伴的右端点 e，§65 的 e 则为第一伙伴右端点。两式分别为 $\Delta_hD=\Delta_u A(e+\cdot)$ 和 $Z=W(e+\cdot,h-u)-W(d+\cdot,h)$，将符号混用会使下标错 u。§62 检验 $B>0$、$w>0$ 与迭代终点，§63 的 $o(1)$ 误差在 s 次求和后只剩 $o(T)$，故必须取 $v\gg T$；先固定 $\lambda$ 后取极限。
2. §64 是带取整的严格递增模型，未给正差唯一性。§65 的中点一阶消去使误差为 $H^3/L^2$，达到 $o(1/H)$ 必须有 $H^2=o(L)$。削去低度顶点后才能把邻居分布上界转为两边边际的上界。振荡积分检验的是所有顶点对的非负核，不能把 (103) 直接限制到图的边上。
3. **与原题的距离。** 相比 §60，本组已对任意曲率的同步给出排除与最优漂移量级，但所有上界只用了严格递增。即便 (88) 与 (100) 同时成立，$L/H=o(T)$，故仍允许始终不出 Q 带，且漂移符号任意。§57 保证的时间至多 $O(H)$，与 (100) 不重叠。没有由此排除 (F)，未给出正密度合法反例，未证明 $f(n)=o(n)$。
4. 下一步改用正差唯一性检查 (101) 的短窗和差值在同一对中点层上的重数。特别是 $L\asymp H$ 时 (102) 的平滑误差过大，不得把 §65 直接外推到 §57。若仅有相容的计数，需转回整段 (F) 的小峰余量。

**复核记录（§61–65）。** `lake env lean experiments/erdos357/ShiftEnergy.lean` 在 Lean 4.33.0（`d8b18978322de05a8f3dba51ef03cf5461676c17`）通过 59 条有限引理及对应 `#print axioms`。新增 `slideSplit`、`slideExchange`、`slideDelta`、`smoothDirection`、`twoSlideError` 用 `propext, Classical.choice, Quot.sound`；`shortPair` 只用 `propext`，`centerGrowth` 用 `propext, Quot.sound`。`twoSlideError` 从两条误差至多 E 的有限求和关系推出 (98) 的误差至多 $(s+v)E$。`centerGrowth` 首次检查中归一化后的下标含 $1+1$ 与 2，显式改写后通过。未形式化渐近计数、平滑估计、振荡积分或原题。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 全部通过。`slide_tests` 用 3 条实际步长列（含不要求唯一的对照），288 组两对伙伴、3600 次带误差求和关系、15072 次固定中点增长检查，均用整数算术。`exp_drift_tests` 用 65 位 Decimal，$D=10^9,10^{11},10^{13},\ T=D/1000$，36 对窗、216 个平移时刻；这些是数值抽检，固定比例的样本不验证 $T=o(n)$ 的渐近量词。`git diff --check` 通过，另查三个未跟踪研究文件无行尾空白和禁用占位符。

## 66. 第 66 轮：两个短周期迫使固定长度块和出现长等差段 [已有严格数学证明]

沿用 $A(i)=a_{i+1}$，$D_h(i)=A(i+h)-A(i)$。称 $(d,h)$ 为好对，如果 $D_h(d+t)$ 在 $0\le t<L$ 上有一个正周期 $p\le B$（仅比较两下标均在范围内的项），并要求所有下标有效。设 $B$ 固定、$L\to\infty$。对任意合法列、任意整数长度区间 $\mathcal H\subset[1,m]$，$|\mathcal H|\to\infty$，有
$$\boxed{\#\{(d,h):h\in\mathcal H,\ (d,h)\text{ 好}\}=o(n|\mathcal H|).}\tag{104}$$
这里只用全体正差唯一及 $1\le a_i\le n$。证明中 B 不能直接改成增长量。

**证明。** 若有 $\gg n|\mathcal H|$ 对，在每个 d 的好长度中依次比较相邻两项，全部相邻距离之和至多 $n|\mathcal H|$。故至少 $\gg n|\mathcal H|$ 个 $(d,h)$ 同时有 $h,h+k$ 两个好长度，其中 k 取某个固定正整数（抽子列）。统一取 $P=B!$，则
$$D_k(d+h+t)=D_{h+k}(d+t)-D_h(d+t)$$
在同一时间段有周期 P。取固定 $r=kP$。令 $x=d+h$，$D_r(x+t)=\sum_{j<P}D_k(x+t+jk)$ 在 $0\le t<L-r$ 有周期 P，故有周期 r。于是
$$W(x+t+r,r)-W(x+t,r)=\sum_{j<r}D_r(x+t+j)$$
在 $0\le t<L-2r$ 的右侧为同一个常数。特别是 $W(x+jr,r)$ 对 $0\le j<\lfloor L/r\rfloor-1$ 成等差列。每个 x 至多来自 $|\mathcal H|$ 个 $(d,h)$，故有 $\gg n$ 个不同 x。取每个等差列同一中间位置，得到 $\gg n$ 个不同的固定长 r 块，其居中奇数倍窗对所有奇素数 $p\le\lfloor L/(2r)\rfloor$ 都是 p 倍块和。这与 [奇窗商筛](odd_centers.md) 矛盾：若两个中心的块和除以各自选定的素数后商相同，交叉相乘即重复真实窗口；筛余量先用固定素数截断后取极限为 $o(n)$。

**与 (101) 的联系。** 对同一 $(d,h)$，若有两个近邻右窗起点 e 和 $e+p$、同一右窗长度 w，且 $W(e+t,w)-W(d+t,h)$ 及用 $e+p$ 替 e 的差都在 $0\le t\le L$ 保持各自初值，则一步差给 $D_h(d+t)=D_w(e+t)=D_w(e+p+t)$，故 $(d,h)$ 好。下一步数能避开这种近邻重复的行，并将结果拉回所有基窗。

## 67. 第 67 轮：任意增长时间的恒差排除 [已有严格数学证明]

设全列合法、严格递增、步长在 $[n/2,n]$，$T=o(n)$ 且 $T/\sqrt n\to\infty$，$H=n/T$。固定 $0<\alpha\le1$ 和 $C>0$。令 $L\to\infty$ 任意，所有计入的窗均可右移 L 步。则
$$\boxed{\#\{((b,r),(d,s)):\alpha T\le r,s\le T,\ |k_0|\le CT,\ k_t=k_0\ (0\le t\le L)\}=o(nT^2).}\tag{105}$$
这里 $k_t=W(d+t,s)-W(b+t,r)$。特别允许 $L=\lfloor cH\rfloor$、$L=o(H)$。相比 (96) 这是全体窗对总数的上界，不是一致逐窗伙伴数上界；相比 (100) 则只排除精确恒差，在 $L=O(H)$ 时 $o(L/H)$ 由整数性恰好要求恒差。

**重数计算。** 若有 $\gg nT^2$ 对，照 §65 第 1 步，仅保留 $A(\min(m-1,d+2T))-A(d)\ll T$ 条件，不需要长度 L 的局部筛选。每个伙伴对应 $O_{\alpha,C}(T)$ 个基窗（逐长度间距 $\ge\alpha T$），反向同理。删坏伙伴、按同一基窗每个长度只留一个、再选相邻伙伴，仍有 $\gg nT^2$ 个带基窗的相邻对满足 $h\asymp H,1\le u=O(1)$。具体地，一行有 $\gg T$ 个伙伴，全部相邻 h 之和至多 n、下降量 u 之和至多 T；筛到 $h\ll H,u\ll1$ 后 $h\ge c u H$ 由 §63 的初差比较，因 $CT=o(n)$。去掉基窗重数 $O(T)$，固定一个 u，得 $\gg nT$ 个不同的 $(d,e,h)$ 满足 (101)，其中 $|Z(0)|\le 2CT$，$Z(t)=Z(0)$。短窗可移动至 L，因为其两个端点均来自长窗的已有端点。

现固定 $d,h$，可用 e 都在长 $O(T/H)$ 的区间内，因 $W(e,h-u)$ 每移动一步增加至少 $h-u\gg H$。对任意固定整数 $B\ge1$，若没有两个 e 相距至多 B，此行至多 $1+O(T/(BH))$ 项；有则由 §66 该行是好对，仍至多 $O(1+T/H)$ 项。故全体计数至多
$$O(nH+nT/B)+o_B(nH)(1+T/H)=O(nT/B)+o_B(nT).$$
这里用 $H=o(T)$，以及 (104) 对包含所有所选 h 的整数区间（可截至 m，反设下 $m\gg n$）。先固定 B 取 n 极限，再令 B 大即矛盾。这一节明确用到了跨窗长的唯一性：它在 (104) 的奇窗商筛中排除了不同素数放大后碰撞。

**适用边界。** (105) 对 $L\asymp H$ 给出了首次精确恒差排除，但 (89) 仅保证 $\gg XT/L$ 对留在带内，即使全部恒差也可能落在 $o(XT)$ 中。下一步保留变化次数而非只要求全程不变，检验 (88) 的满数量级窗对必须改变差值多少次。

## 68. 第 68 轮：相对于任意逐基窗指定的增量序列，必须有正比例的偏离 [已有严格数学证明]

沿用 §67 条件，取 $\epsilon_n\to0$。每个基窗 $B=(b,r)$ 可任意指定一个序列 $f_B(0),\ldots,f_B(L-1)$，允许依赖全列。则一致地
$$\boxed{\#\{(B,(d,s)): |k_0|\le CT,\ \#\{0\le t<L:k_{t+1}-k_t\ne f_B(t)\}\le\epsilon_n L\}=o(nT^2).}\tag{106}$$
窗长范围与可移步数同 (105)。固定多个序列也可取并。取 $f_B=0$，结合 (88) 可知：若 $L\to\infty,L=o(n)$，则有 $\gg_p XT$ 对来自 (88) 的远窗在前 L 步至少改变差值 $c_p L$ 次，且总变差至少 $c_p L$（整数性）。因边界窗至多 $O(LT)$ 种，各影响 $O_p(T)$ 对；变化次数常数由否定后沿子列对 $1/j$ 取对角线得到。不要求变化时差仍在 Q 带。

**证明。** 反设有 $\gg nT^2$ 对，选定各自的基窗。只用初差作 §67 的全部几何筛选。同一基窗下任两伙伴的增量之差在至多 $2\epsilon_n L$ 个时刻非零，因指定序列抵消。去掉基窗仍有 $\gg nT$ 个不同的 $(d,e,h)$，对其各自的 $Z$ 有至多 $2\epsilon_n L$ 个变化时刻。取整数 $R\to\infty$ 足够慢，使 $R\le L/2, R\epsilon_n=o(1)$。每个三元组在 $0\le a\le L-R$ 中只有至多 $2R\epsilon_n L=o(L)$ 个平移 a 会在 $a\le t<a+R$ 内遇到变化。故有**同一个** a 使 $\gg nT$ 个三元组在这个子区间恒差。

在每个 $d,h$ 行上用的仍是**时刻零**的 $|Z(0)|\le2CT$，故 e 区间长度上界没有变。若行内有两个 e 相距至多固定 B，则 $(d+a,h)$ 满足 (104) 的周期条件（以 R 替 L）。映射 $(d,h)\mapsto(d+a,h)$ 单射，行数仍为 $o_B(nH)$。照 §67 计数即矛盾。不能假设 $Z(a)$ 很小，也不需要把变化时刻按伙伴统一预选。

**下一步。** 这个结论排除稀少变化，却允许不断在少数非零值间跳跃。要处理 (89) 的 $XT/L$ 数量，需定量追踪周期界、近邻间距与奇窗筛的损失；先直接估计 (104) 的坏行比例。

## 69. 第 69 轮：利用整段中所有中心和所有奇数商的定量筛 [已有严格数学证明]

对合法严格递增列，给定整数 $1\le r\le\sqrt L$。设 $N_r(L)$ 为满足下述条件的起点 x 数：$W(x+jr,r)$ 对 $0\le j<\lfloor L/r\rfloor-1$ 均有效且成等差列。对充分大的 L，绝对常数一致给出
$$\boxed{N_r(L)\ll \frac{nr^2\log(2L)}{L}.}\tag{107}$$
与 [奇窗商筛](odd_centers.md) 相比，这里要求整段等差，此外用到了严格递增控制总变差，换得随 L 的幂次节省及增长的 r 范围。

**证明。** 令 $M=\lfloor L/(16r)\rfloor\to\infty$，$B_i=W(i,r)$，$D_x=B_{x+r}-B_x>0$。递增性与 $B_i\le rn$ 给 $\sum_x D_x\le nr^2$（对所有有效 x）。故 $D_x>M^3$ 的起点至多 $nr^2/M^3\ll nr/M$，用 $r\le\sqrt L$。

对余下每个 x，区间 $[M,2M)$ 内有 $\gg M/\log(2M)$ 个与 $2D_x$ 互素的整数 q。确实若 $2D_x$ 有 k 种素因子，容斥下界为 $M\prod_{p\mid 2D_x}(1-1/p)-2^k$，按素因子递增排序乘积至少 $1/(k+1)$，$k\ll\log(2M)$。又 $2^k\ll (2D_x)^{1/6}\ll\sqrt M$，因为大于等于 64 的素数每个均可支付因子 2，其余仅有绝对有限个。这里 q 可为合数。

每个这样的 q 是奇数，且存在 $2M\le j<4M$ 使 $q\mid B_{x+jr}$，因为连续 q 个等差项模 q 完备。取一个 j，记录中心 $i=x+jr$ 及 q。每个中心对**所有** $[M,2M)$ 内的奇数 b 都有完整居中 br 窗，和为 $bB_i$（左右各至多 M 块）。若两条记录商 $B_i/q=B_{i'}/q'$ 相等，则 $q'B_i=qB_{i'}$；正差唯一强制两实际窗长度相同，故 $q=q'$，随后 $i=i'$。同一 $(i,q)$ 至多有 $2M$ 个 x 产生，商为正整数且至多 $rn/M$。因此总记录数至多 $2rn$，除以每个 x 的下界并加回大公差例外即得 (107)。

**推论。** 设 $\mathcal H$ 长度为 J，$B,K\ge1$ 为整数且 $BK\le\sqrt L$。则 (104) 的好对数 $N$ 满足
$$\boxed{\frac{N}{nJ}\ll \frac B J+\frac B K+\frac{B^3K^3\log(2L)}{L}.}\tag{108}$$
每个好对选一个周期 p，按 $(d,p)$ 分行，比较该行相邻的 h，去掉每行末项和间距 $k>K$ 者，至多损失 $nB(1+J/K)$ 项。其余两个长度有**相同**的 p，故 §66 直接取 $r=kp$，无需阶乘。对每个 $(k,p)$，起点 $x=d+h$ 至多重复 J 次，由 (107) 给至多 $O(Jn k^2p^2\log(2L)/L)$ 个好对，求和即得。下一步把此界代回 (105) 保留全部密度损失，并审计是否达到 (89) 的规模。

## 70. 第 70 轮：带增长参数的轨迹重数上界 [已有严格数学证明]

沿用 §67。设整数 $R\ge2$ 满足
$$R^4\le H,\qquad R^3H\le T,\qquad R^{20}\log(2L)\le L.$$
每个基窗 B 任意指定一个增量序列 $f_B$，记 $N(f)$ 为初差 $\le CT$（绝对值）、$\alpha T\le r,s\le T$ 且 $k_{t+1}-k_t=f_B(t)$ 对所有 $0\le t<L$ 成立的有序窗对数。则
$$\boxed{\sup_f N(f)\ll_{\alpha,C} nT^2\frac{\log(2R)}R.}\tag{109}$$
特别在 $L\asymp H,\ H^2=O(T)$ 时可取 $R\asymp (L/\log(2L))^{1/20}$。这允许每个基窗指定 $o(R/\log(2R))$ 种不同的增量序列，仍只能覆盖 $o(XT)$ 对。

**核算。** 若 $m< RH$，初始所有伙伴数至多 $mT$、每伙伴至多 $O_{\alpha,C}(T)$ 个基窗，$RH/n=R/T\le1/R$，已经足够。其余情形把 $A(\min(m-1,d+2T))-A(d)>RT$ 的伙伴删去，损失 $O_{\alpha,C}(nT^2/R)$。每基窗每伙伴长度保留一个（付固定常数因子），按起点排序，去末项及相邻间距 $h>RH$ 或长度下降 $u>R$ 的项，每基窗至多 $1+n/(RH)+T/R\ll T/R$ 项。其余 $un/2-2CT\le hRT$，故 $h\ge uH/(3R)$，$w=h-u\gg h$，且 $h\le T$。同基窗两伙伴作差消去 f 后，得到 (101) 中的恒差短窗对。每条带 u 的短窗记录 $(d,e,h,u)$ 至多来自 $O_{\alpha,C}(T)$ 个基窗。

按 $J\le h<2J$ 二进分带，$H/(6R)\le J\le RH$，共 $O(\log(2R))$ 带；末带也可用完整区间计数，超出 m 的 h 视作没有有效行。取 $B_0=R^2, K=R^4$。由 (108)，每带有周期 $\le B_0$ 的 $(d,h)$ 行数占 $nJ$ 的比例至多
$$O\left(\frac{R^2}J+\frac{R^2}{R^4}+\frac{R^{18}\log(2L)}L\right).$$
固定 u、固定行，所有 e 相距范围为 $O_C(T/J)$，无上述周期时至多 $1+O_C(T/(JB_0))$ 个 e。故汇总 $u\le R$ 后，每带的短窗记录数除以 $nT$ 至多
$$O_C\left(R\left[\frac JT+\frac1{R^2}+\frac{R^2}J+\frac{R^{18}\log(2L)}L\right]\right).$$
此处 $R^3/J$ 逐带最多 $O(R^4/H)$；如果只用 $R^4\le H$ 它还不够。利用 $u\le3Rh/H\le6RJ/H$，仅在 $R^2/J$ 这一项把最外 R 换成 $6RJ/H$，得到 $O(R^3/H)=O(1/R)$。其余各项逐带均为 $O(1/R)$。乘回基窗重数、加回删项，即得 (109)。

### 全局数学审计 14（第 66–70 轮）

1. **正差唯一性用在何处。** §66、§69 比较商相等时把两个块和分别乘以对方的奇数。只有沿同一等差段的居中奇窗才保证有实际区间实现，交叉长度不同才给禁碰撞。§69 的商按 $(i,q)$ 唯一，不能按起始等差段 x 唯一；已计至多 $2M$ 重。$D_x$ 的总和只在固定 r 下用，$r=kp$ 之前未假设增长周期一致零密度。
2. **尺度复查。** §67 行内可选起点数为 $O(1+T/H)$，当 $T=O(\sqrt n)$ 时常数 1 无法丢掉。§68 先统一一段无变化时间再平移行，行内 e 的范围仍用初差控制。§70 的 $B_0 K=R^6\le\sqrt L$，小 h 时必须保留 u 的上限，直接把每带 u 种数替换为 R 会多付一次 R。
3. **主动反检。** §59 的恒差例族密度趋零、仅一对长轨迹，不违反 (105)。§64 的指数模型不保证正差唯一，取整误差也允许频繁跳动。即使连续 $cL$ 次改变差值，整数列仍可只在 1 和 2 之间来回变化；这是逻辑反例，未声称存在这样的合法无限列。§58 越零例仍排除介值推理。
4. **与原题的距离。** 对合法列已将精确恒差和稀少变化的排除延至 $L\asymp H$ 及更短增长时间，使用了 §65 所缺的正差唯一性。相同时间下，(89) 只给 $\gg XT/L$ 对留在 Q 带，(109) 的上界仍大得多且要求指定增量；二者不矛盾。尚未排除子群外均为小峰的 (F)，尚未证明或反驳 $f(n)=o(n)$。下一步转回整段小峰：检查对前缀差占用的**指定频率调制**能否在比 n 短的移位带上排除剩余周期误差，不再把精确恒差排除当作离带证据。

**复核记录（§66–70）。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（Lean 4.33.0）通过 65 条有限引理及逐条公理检查。新增 `twinMatches, periodSubtract, periodTile, blockSecond, oddQuotient` 仅用 `propext, Quot.sound`，`oddExpansion` 另用 `Classical.choice`。第一次编译有一处多余战术组合提示，简化后无警告。验证范围为两次匹配产生周期、周期相减和拼接、等差块二阶关系、居中奇窗展开及交叉商单射；未形式化容斥估计、重数渐近界及原题。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 通过。`periodic_rows` 共 12 组，24348 次匹配、23952 次近邻重复、363536 次周期拼接、19983 个至少三块的等差段。`quotient_tests` 的 9 组合法样本共 2793 个起点、7127 条记录，含 1878 条合数记录，无商冲突；非唯一对照 353 个起点、1412 条记录、784 次与首个持有者不同的冲突。未把抽检当作渐近证明。

## 71. 第 71 轮：任意调制下，短弧上相隔的两个频率需要匹配同一步长 [已有严格数学证明]

记 $S=X/n,\ T=\lceil2S\rceil$。先给出无需 (F) 的有限估计。对固定 $D\ge1$，取 $J\ge1$，$JT^2\le Dn$，任意中心 $\alpha$。取至多 T 个连续前缀点，首点平移到零，写成 $y_l=la+b_l$，其中 $a\in[n/2,n]$ 为整数，$0\le l<q\le T$，$|b_l|\le DT^2$。令
$$g(x)=T^{-2}\left|\sum_{l<q}c_l e(y_l x/X)\right|^2,\quad |c_l|\le1,\quad |x|\le JS.$$
特别允许 $c_l=e(\alpha y_l)$。若 $P=X/a$，按 $x\bmod P$ 把 $[0,P)$ 切成 $\lceil P\rceil$ 个等格 $B_i$，记 $G_i=\sup_{x\bmod P\in B_i,\ |x|\le JS}g(x)$，空集取零。则
$$\boxed{\sum_i G_i\ll_D1.}\tag{110}$$
这里取的是所有周期上的共同上确界。仅在单个周期求和再按周期相加会多付 J。

**证明。** 展开 $e(b_l x/X)$，将 $b_l/(DT^2)$ 的 j 次幂吸收入系数，得周期多项式 $p_j(x)=T^{-1}\sum_{l<q}c_l(b_l/(DT^2))^j e(lx/P)$。则 $\sqrt g\le\sum_{j\ge0}(2\pi D^2)^j|p_j|/j!$。因 $P\asymp T$，Parseval 给 $\int_0^P(|p_j|^2+|p_j'|^2)\ll1$。每格长在 $[1/2,1]$ 内，格上模平方上确界至多格上该积分的绝对常数倍（从均方以下的一点作积分再用 Cauchy）。取各格上确界的二范数再用三角不等式，得 (110)。

对非负可积测试函数 F，支撑在 $|x|\le JS$。同一格两点必有 $\|(x-y)a/X\|_{\mathbb R/\mathbb Z}\le1/P\le1/S$。故
$$\left(\int Fg\right)^2\ll_D\iint F(x)F(y)1_{\|a(x-y)/X\|\le1/S}\,dx\,dy.\tag{111}$$
确实先以 $\sum_i G_i$ 乘最大的格积分，再用最大格积分的平方不超过各格积分平方之和。设有许多这样的 g，赋非负权 $\lambda$，总权 $O(1)$，每个 a 总权 $O(1/n)$。对 $|x-y|>2$，零整数匹配不可能；若命中非零整数则 $|x-y|\ge S-1$，整数候选数 $O(|x-y|/S)$，各给长度 $2n/|x-y|$ 的 a 区间。因此
$$\boxed{\sum\lambda\left(\int Fg\right)^2\ll_D \|F\|_\infty\|F\|_1+(1/T+J/n)\|F\|_1^2.}\tag{112}$$
更精确地，首项可换成 $\|F\|_1\sup_x\int_{x-2}^{x+2}F$。这项来自近点；其余用 $1/T+J/n$，含整数取整代价。下一步对真实 X 滑窗处理斜率跨度例外，取 F 为短弧内的实际能量。

## 72. 第 72 轮：近点保留原能量，得到与衰减速度无关的短弧界 [已有严格数学证明]

直接用 (112) 仍会遇到 $J\|F\|_\infty$。令 $G=\sum\lambda g$，沿用 §71，设 $A=\int FG$。则有更强的
$$\boxed{A^2\ll_D A\sup_x\int_{x-2}^{x+2}F+(1/T+J/n)\|F\|_1^2.}\tag{113}$$
事实上若 $U_i$ 是第 i 格在测试区间的全部原像，Cauchy 给
$$\left(\int Fg\right)^2\le\left(\sum G_i\right)\sum_{G_i>0}\frac{(\int_{U_i}Fg)^2}{G_i}\ll_D\sum_i\left(\int_{U_i}Fg\right)\left(\int_{U_i}F\right).$$
在右式的双积分中，$|x-y|\le2$ 时保留 $g(x)$，其余才用 $g(x)\le1$ 及 §71 的整数计数。按权加总，在左端再用 Cauchy 即得。即使各 g 很小也不需要给它下界。

**真实窗口。** 取 §1 的严格递增合法列，$J\ge1,\ JT^2\le D_0n$，$D_0$ 固定。任取可测 $U\subset\{|x|\le JS\}$，令 $F(x)=1_U(x) E_X(\alpha+x/X)$，假设 $\|F\|_\infty\le\eta$。任意固定 $D\ge\max(1,D_0)$，则
$$\boxed{\int F^2\le C_D(\eta+J\sqrt{1/T+J/n})+O(1/D+J/T+T/n).}\tag{114}$$
其中 O 常数绝对，先取 n 极限再取 D 大。以下详列各项的来源。

每个非空整数滑窗 $[z,z+X)$ 含 $q\le\lceil2X/n\rceil=T$ 个前缀点。以 $S_i$ 为首点时，除 $i=m$ 外记 $a=a_{i+1}$；每 i 至多 n 个 z（$i=0$ 有 X 个，另列为例外）。删首尾 $i=0,m$，并删去 $a_{\min(i+T,m)}-a_{i+1}>DT$ 的 i；由望远镜，后者至多 $n/D$ 个。保留窗内 $|y_l-la|\le DT^2$。每窗取 $\lambda=T^2/X^2\ll1/n^2$，由严格递增每个 a 总权 $O(1/n)$，总权 $O(1)$。故保留的 E 就是 (113) 的 G。

删去的窗贡献为 $d_b+C_b$，$0\le d_b\le d$。其非对角系数是 $X^{-1}$ 乘以区间 $[0,1]$ 内的数（正差唯一，每对点至多出现 X 次）。故
$$X\int_{\mathbb T} C_b^2\le X^{-2}\sum_{z\text{ 删}}q_z(q_z-1)\ll 1/D+T/n.$$
又 $\int_U d_b^2\ll J/T$。这里圆周坐标换成 x 后测试弧长 $2J/n=o(1)$；$T/n\ll J/T$ 的常数可依赖 $D_0$，若需绝对常数则保留 $O(T/n)$。另一方面，$\|F\|_1\ll J$：用 $O(J)$ 个半径 $1/n$ 的弧覆盖，分别以 $F_{\lfloor n/4\rfloor}/\lfloor n/4\rfloor$ 的平移作常数倍上界；因最小正差至少 $n/2$，每弧 E 的积分乘 X 至多 $O(Xd/n)=O(1)$。于是 (113) 给 $A\ll_D\eta+J\sqrt{1/T+J/n}$。由 $F^2\le 2FG+1_U(d_b+C_b)^2$ 得 (114)（保留 $O(T/n)$ 时绝对常数）。

**后果。** $J=o(\sqrt T),\ JT^2=O(n)$ 时，任意长 $2J/n$ 的单弧内，$E=o(1)$ 部分都只有 $o(1)$ 的 $X\int E^2$。无需 (F)，也无需给出 $o(1)$ 的速度。下一步结合 (77)–(79)，对所有平移带统一消掉已知周期主项之外的均方贡献。

## 73. 第 73 轮：周期相关性的无速度短带版本 [已有严格数学证明]

沿用 §49 的全有理好尺度及 (F)，写 $C_0,D_*,\nu_*=XD_*^2d\theta$ 如 §50。若整数 $K\le n$ 满足 $T^2=O(K),\ n/\sqrt T=o(K)$，则有
$$\boxed{\sup_{\alpha}\nu_*(\{\|\theta-\alpha\|\le 1/K\})=o(1),\qquad
\sup_l\frac1K\sum_{|k-l|<K}w_K(k-l)|R(k)-rp^2 1_{r\mid k}\psi(k/X)|^2=o(1).}\tag{115}$$
并有 $Q_K(\mu)/K\to4rp^4/9$。比 (79) 增加的是允许 $K=o(n)$ 且无需 $n\delta=o(K)$。例如 $T\asymp n^{2/5}$，可取 $K=\lceil n^{4/5}\log n\rceil$。这里 $r,p$ 的定义和所有三角权不变。

**证明。** 取 $J=n/K$。先删 G 周围半径 $R_0/X$ 的弧，固定 $R_0$ 时删掉的 $\nu_*$ 质量至多 $2rR_0\delta^2=o(1)$。外部 $\|E\|_\infty\le d+\delta+O_r(R_0^{-2})$，$X\int_{\rm 外} C_0^2\ll_r R_0^{-3}$。在每个待检验的弧上用 (114)，$J\sqrt{1/T+J/n}\to0$，而对角项 $X\int_{\rm 弧} d^2\ll J/T=o(1)$。依次让 n、$R_0$、D 增大，得第一式。由核界 $F_K/K\ll(1+K^2\|\theta\|^2)^{-1}$ 和等距分格得 $\|F_K*\nu_*\|_\infty/K=o(1)$。于是沿 §50 双积分，$\nu_*$ 在每个平移带上的归一化傅里叶平方和为 $o(1)$；混合项系数至多 $2rp\delta$，主项黎曼和误差 $O_r(1/X)$，得第二式。$l=0$ 时加权 Cauchy 给所述极限，且 (8) 取 $H=T$ 后除以 K 的误差为 $O(1/K+\log(2T)/T+T^2/(nK)+T/n)=o(1)$，故完全分离的同号窗对有同一极限。

**缺口。** 在 §26 的 $K=\lfloor n/T^2\rfloor$ 上需要 $J\asymp T^2$，(114) 的远点项和对角项都过大。下一步在 (113) 中只测试满足高度下界的谱片，使用平方质量控制其一次积分，并尽量去掉对角项。

## 74. 第 74 轮：在 $K\asymp T^2$ 上限制谱片的有效支撑 [已有严格数学证明]

无需 (F)。令 $J=n/K\ge1$，仅要求 $T^2\le D_0K$。任意中心 $\alpha$、任意可测集 $U\subset\{\|\theta-\alpha\|\le1/K,\ C>0\}$，记 $m=X\int_U C^2,\ u=X\int_U C$。对每个固定 $D\ge\max(1,D_0)$，有
$$\boxed{m\le C_{D}(\sup_U C+u/\sqrt T)+O(1/D+T/n).}\tag{116}$$
故若 $\sup_U C=o(1)$ 且 $m\ge c>0$，必有 $u\gg_{c,D_0}\sqrt T$、$X|U|\gg_{c,D_0} T$。更强地，存在 $A=A(c,D_0)$ 使 U 上至少 $c/2$ 的质量在 $C\le A/\sqrt T$。在 §26 的 $T^4=o(n), K=\lfloor n/T^2\rfloor$ 下同样适用。与 §21 整圆的 (31) 不同，这给的是**逐个可测集的条件结论**，不要求有理好尺度，也没有声称这种短弧实际存在。

**证明。** 在 x 坐标取 $F=1_U C$（U 随坐标拉回），$\int F=u$。在 U 上 $C=G+C_b-(d-d_b)\le G+C_b$，故 $F^2\le 2FG+1_U C_b^2$；这里没有引入 $J/T$。应用 (113)，$J/n=1/K\ll_{D_0}T^{-2}$，解 A 的二次不等式，得 (116)。先选 D 大使绝对误差小于 $c/8$，再取 n 大可得 u 下界；Cauchy 及 $m\le2$ 给支撑下界。在 U 内 $C>A/\sqrt T$ 的部分有 $u_{\rm 高}\le2\sqrt T/A$，单独用 (116)，取 A 大即得。进一步低部自身仍须有 $\gg T$ 的缩放长度。

**(F) 下的边界。** 若 §49 假设成立，但有 $\nu_*$ 质量 $\ge c$ 的这样一条短弧，可去掉半径 $R_n/X$ 的 G 邻域，取 $R_n\to\infty$ 足够慢使 $R_n\delta^2=o(1)$，外部 $C_0$ 平方质量为 $o(1)$。再用 (F) 去掉 $|C|\le L_nd$（慢增 $L_n$），因 $C\ge-d$，留下 $\sup C=o(1)$ 的正值部分且质量 $\ge c-o(1)$。故至少固定正量在
$$L_nd<C\le A/\sqrt T,\qquad T\ll X|U_{\rm 中}|\ll T^2/L_n^2,$$
上界由总平方质量得。这个区间仍非空；不能把 (116) 当作全部短带均方估计。下一步把已证的 (115) 传给有向选段和任意输入窗权，并核查相邻延拓所需的误差。

## 75. 第 75 轮：短移位带内有向窗口的算子估计 [已有严格数学证明]

保留 (115) 的假设和 §52 的切法，段数 $J_n=o(n/T)$，与 §71 的 $J=n/K$ 不同。区间 $D,D'\subset[0,1]$ 固定。按 §53 定义 $b(y)=1_{y/X\in D'}(I_B(y)-rp_B1_{r\mid y})$，令 $H_{l,K}(h,k)=b(h+k)$，$h\in\mathbb Z,\ l\le k<l+K$。则一致于切法和所选段，
$$\boxed{\sup_l\|H_{l,K}\|_{\ell^2\to\ell^2}=o(\sqrt{KX}).}\tag{117}$$
特别地，§52 的 (82) 中平均长度 n 可换成 K，§53 的 (85) 可在任一长度 K 的移位带上将误差换成 $o(KX)$。这允许每个输入窗另选带内区间，整条带的起点 l 仍须共用。

**从整列到所选段。** 先保留偶对称三角权。用 §52 记号，$C=C_B+C_{B^c}+C_{\rm cut}$，最后一项只收跨切口窗。正差唯一性给 $X\int C_{\rm cut}^2\ll J_nT^2/X=o(1)$。由各段的滑窗非负性，$C_B,C_{B^c}\ge-(M+J_n)/X$。故在任一长 $2/K$ 的弧上
$$|C_B|\le |C|+|C_{\rm cut}|+(M+J_n)/X,$$
最后常数的局部平方质量为 $O(n/(KT))=o(1)$。删去 G 的固定 $R_0/X$ 邻域，在外部用 (115) 及模型平方尾；在内部用 §52 的一致轮廓。依次令 n、$R_0$ 增大，得 $X|C_B-C_B^0|^2d\theta$ 在所有这种弧上的质量均为 $o(1)$。单靠 §52 的一致上确界不足以在增长的 $n/K$ 上作这一步。

**转移。** 令 $U=X^{-1}\sum_y b(y)e(y\theta)$。先把 $D'$ 的指示换成固定内部光滑权。由 §52 的 $g/w$ 卷积核有界一范数，Minkowski 和短弧中心任意，$X|U|^2d\theta$ 继承同一短弧上界。恢复硬边界的全圆平方质量误差为 $O(\epsilon+1/X)$（这里说的是差函数的平方积分乘 X，按边界整数个数用 Parseval），故原 b 也成立。对任意单位列向量 v，设 $V=\sum_{l\le k<l+K}v_k e(-k\theta)$。去掉公共调制后频次绝对值小于 K；将圆周切 K 等格，逐格用 §71 的上确界不等式缩放得
$$\sum_I\sup_I |V|^2\ll K\int |V|^2+K^{-1}\int |(e(l\theta)V)'|^2\ll K.$$
Parseval 给 $\|H_{l,K}v\|_2^2=X^2\int|U|^2|V|^2=o(KX)$。取输入 $z_h=1_{h/X\in D}I_A(h)$（范数 $O(\sqrt X)$）即可计数；模型侧 $r\nmid h$ 的输入只有 $o(X)$ 个，其余由 §52 部分和公式求交区间，得 (82) 的短带版本。逐行区间用 §53 固定份数分割，余项至多 $O(X\lceil K/L\rceil)$，先取 n 极限再取份数 L 大。

### 全局数学审计 15（第 71–75 轮）

1. **独立核对尺度。** $x=X(\theta-\alpha)$ 后积分为 $X\,d\theta$，周期 $P=X/a$，同格的匹配误差为 $1/P$。$|x-y|>2$ 排除零整数；非零整数在 $|x-y|<S-1$ 时无解，不能在零附近直接按区间长度除 n。(110) 的上确界在所有周期上共用，依赖固定 $JT^2/n$ 上界和斜率截断 D，二者不能随 n 任意增长。
2. **对角和极限次序。** 首前缀 0 可出现于 X 个滑窗，已单列；删窗代价 $X^{-2}\sum q_z(q_z-1)$ 只管非对角。§72 对角代价 $J/T$，§74 靠正测试和 $d_b\le d$ 消除。§73 先取 n 极限再增大 $R_0$ 和 D，不能以 $C_D/D$ 作小量。(115) 与 (117) 不引用 §44 的外部定理。
3. **反例检验。** 仅保留一个斜率的松弛模型可令 $g=T^{-2}|\sum_{l<T}e(lx/P)|^2$，在每个周期都重现同一峰；若对一个 a 赋全权，则 (112) 的远点匹配计数失效。另取 $v_k$ 为常相位序列测试 (117)，得到填充量在多数长度 K 的滑动区间内服从周期平均，单个异常区间或相邻拼接仍可存在。没有从均方推出逐个 k 的一致收敛。
4. **与原题的距离。** (115) 首次给出不依赖 $\delta$ 速度的短于 n 的幂次带宽周期主项，(117) 允许任意输入及逐窗区间；但同一带中的相邻延拓每列至多 $2T$ 项，共 $O(KT)$，与允许的 $o(KX)$ 相容。§26 的 $K=n/T^2$ 不满足 (115)，§74 仍容许中等高度小峰承载全部余量。未排除整段 (F)，无正密度合法反例，也未从 §19 的对角下界推出碰撞。下一步核查 (113) 的远点项在 $J\asymp\sqrt T$ 是否真可饱和：应追踪同一步长在三个不同周期的命中，先检验只用周期和斜率密度的松弛模型。

**复核记录（§71–75）。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（Lean 4.33.0，`d8b18978322de05a8f3dba51ef03cf5461676c17`）通过 70 条有限引理及 70 项公理报告。新增 `foldedPair, foldedCells, matchNonzero, discardedWindow, localMass` 只用 `propext, Classical.choice, Quot.sound`；分别覆盖 (113) 的格对与总和不等式、非零匹配的分离、删窗和二次式。未形式化周期多项式的分析、短带极限或原题。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 初次新增实验在混合类型矩阵乘法处报除零警告。改用 `einsum` 明写求和，在相同警告设置下全套通过。`folded_arcs` 对 36 组短弧、1806 个合并后的保留窗口、68442 个有远点匹配的有序格点对、5418 次格上不等式作有限核对（整数同余、浮点相位）；`short_operators` 对 54 个不同带起点及参数的矩阵直接核验复调制 Parseval 和分格界。没有在有限样本上假定 (F)。

## 76. 第 76 轮：临界集中所需的离散等差命中 [已有严格数学证明]

复查[题面](https://www.erdosproblems.com/357)、[讨论](https://www.erdosproblems.com/forum/discuss/357)及 [Katz–Tao 的部分和差集摘要](https://arxiv.org/abs/math/9906097)。后者固定投影的定理不能直接用于下面随参数变化的周期位置，以下独立论证。令 $N=\sqrt T$，$J=N^{1+o(1)}$，$JT^2=O(n)$。反设在半径 $J/n$ 的某移动弧上，有 $U\subset\{0<C\le\eta_n\},\ \eta_n\to0$，满足 $X\int_U C^2\ge c>0$。则在 x 坐标内存在整数集 $B\subset[-O(JT),O(JT)]$，满足
$$\boxed{\sup_{|I|=T}|I\cap B|\ll J,\quad \#\mathcal P\ge N^{2-o(1)},\quad
\forall P\in\mathcal P:\ \#\{j\in\mathbb Z:|j|\ll J,\ \operatorname{dist}(b_P+jP,B)\le2\}\gg N.}\tag{118}$$
这里 $\mathcal P\subset[S,2S]$ 中实周期两两相距至少 10，每个可另选 $0\le b_P<P$。

**证明。** 由 (116) 降到 $C\le A/N$ 的一部分，保留质量 $\ge c/2$，用 §74 的 F。选择固定 D 足够大，$\int FG\gg_c1$，因 $\int F^2\le2\int FG+O(1/D+T/n)$。对每个窗，(110) 给 $\int Fg\ll_D J/N$：每格在测试区间有 $O(J)$ 段，每段长至多 1。总权有界，故有总权 $\gg N/J$ 的窗满足 $\int Fg\gg1$。在每个这样的窗选一个格，其全部原像的 F 积分 $\gg1$。其中单段积分 $<\epsilon/J$ 的部分合计 $O(\epsilon)$，故取固定小 $\epsilon$ 后，至少 $\gg N$ 个不同周期的段有积分 $\ge\epsilon/J$。用整点单位格覆盖每段，选一个积分 $\ge\epsilon/(2J)$ 的单位格左端，所有过此阈值的左端组成 B。局部 $\int_I F\ll1$ 来自 §72 对 E 的长 $O(1/n)$ 弧估计，得第一条。取所选余数格左端为 $b_P$ 即得命中。最后长 20 的周期区间对应 $O(n/T+1)$ 个 a，每个 a 权 $O(1/n)$，贪心取分离子集得 $\gg TN/J=N^{2-o(1)}$ 个。此步未使用 (F)。下一步从每个周期的命中时间中选出同一短间距的三次出现。

## 77. 第 77 轮：六个命中点给出四个可变投影 [已有严格数学证明]

假设 (118)。则存在正整数 $u<v<w\le N^{o(1)}$ 和整数二部图 $\Gamma\subset A\times B'$，两侧大小至多 $N^{1+o(1)}$，满足
$$\boxed{|\Gamma|\ge N^{2-o(1)},\qquad (x,y)\mapsto y-x\text{ 在边上单射},\qquad
|\{y+r_t x:(x,y)\in\Gamma\}|\le N^{1+o(1)}\quad(t=v,w,u+v,u+w),}\tag{119}$$
其中 $r_t=(u-t)/t$。允许两种 t 一致，下文只需 $v\ne w$ 和 $u<v$。

**六点选择。** 每个周期的命中时刻在长 $O(J)$ 的区间内，至少 $c_1 N$ 个。切成整数长 $H=\lceil C(1+J/N)^3\rceil=N^{o(1)}$ 的块，C 为充分大固定数。若先取所有等距对再筛间隔，可能损失 u 倍。这里仅取相邻命中。

对每个周期，把相邻命中按时间顺序比较，全部间距之和 $O(J)$。故有 $\gg N$ 个相邻对的间距 $u\le D=\lceil C_1(1+J/N)\rceil$，其中 $C_1$ 固定足够大。按起点所在 H 块和 u 分组，每组按起点顺序每五对取一组，每组尾部至多浪费四对，全部浪费 $O(D(1+J/H))$。先选 $C_1$ 再选 C，因 $D J/H\ll C_1N/C$ 且 $D=N^{o(1)}$，可使五对组仍有 $\gg N$ 个。每组取第 1、3、5 对。相邻对间起点距至少 u（同为原始有序命中的相邻对），故六个时刻可写成
$$j+\{0,u,v,v+u,w,w+u\},\qquad u<v<w\le H.$$
实际有 $v\ge2u,w-v\ge2u$，所以六个时刻互异。

**投影。** 每个命中固定选一个距离至多 2 的 B 中整数。按 $(u,v,w)$ 和首整数 x 所在的固定长 T 格分组，组数 $O(H^3(J+1))=N^{1+o(1)}$。总计 $\gg N|\mathcal P|$ 组见证，故某组有 $\ge N^{2-o(1)}$ 个。固定周期在同一首格只有 $O(1)$ 个起点（$P\ge S$ 且各 j 不同），每个周期保留一组。令 y 为第二个整数，则 $|y-x-uP|\le4$，由 10 分离知 $y-x$ 单射。全部命中整数都在首格向两端扩大 $O(HT)$ 的区间，故总候选数 $O(HJ)=N^{1+o(1)}$。第 t 个偏移所选整数 $z_t$ 满足
$$|(u-t)x+ty-uz_t|\le 2(|u-t|+t+u)=O(H).$$
左侧内部为整数，每个 $z_t$ 只带来 $O(H)$ 种取值，除以 t 得 (119)。下一步把边上的四个投影同时转成两个子集之间的完整和集。

## 78. 第 78 轮：把所有边投影同时扩大到完整直积 [已有严格数学证明]

若 (119) 成立，则有 $A_0\subset A,B_0\subset B'$，使
$$\boxed{|\Gamma\cap(A_0\times B_0)|\ge N^{2-o(1)},\qquad |B_0+r_t A_0|\le N^{1+o(1)}\quad(\text{全部四个 }t).}\tag{120}$$
其中 $rA$ 表示标量乘法。下面给出依赖随机选择与三步路径的完整证明，规模指数中的小量不要求事先有速度。

**共同邻居。** 取 $\epsilon=o(1),\epsilon\ge1/\sqrt{\log N}$ 使两个顶点集大小均 $\le N^{1+\epsilon}$，边数 $\ge N^{2-\epsilon}$。删去左侧度数 $< N^{1-3\epsilon}$ 的点，边损失至多 $N^{2-2\epsilon}$。保留左侧至少 $N^{1-3\epsilon}$ 个点。独立有放回取 $k=\lceil\epsilon^{-1/2}\rceil$ 个右点。共同左邻域的期望大小至少 $N^{1-3\epsilon-4k\epsilon}=N^{1-o(1)}$。称一对左点坏，若其共同右邻居少于 $|B'|N^{-4/k}$。共同左邻域内的坏对期望至多 $N^{2+2\epsilon}N^{-4}$。取使大小减坏对数至少为期望的一次结果，每个坏对去掉一个点，得 $|A_0|=N^{1+o(1)}$，任两不同点有 $\ge N^{1-o(1)}$ 个共同右邻居。

**路径。** $A_0$ 发出的边数 $E\ge N^{2-o(1)}$。取 $B_0$ 为有至少 $E/(2|B'|)$ 个 $A_0$ 邻居的点，保留至少 $E/2$ 条边。任取 $x\in A_0,y\in B_0$，先取邻接 y 的 $x'\in A_0\setminus\{x\}$，再取 x 和 $x'$ 的公共右邻居 $y'\in B'$，共有 $\ge N^{2-o(1)}$ 条路径。对每个非零 $r=r_t$，
$$y+rx=(y'+rx)-(y'+rx')+(y+rx').$$
给定端点，右侧三元组可由第一、三项恢复 $y',x'$。每个完整和集元素固定一对端点，不同和使用不相交的三元组；总共至多 $N^{3+o(1)}$ 个三元组，故 (120)。注意中间点 $y'$ 不必在 $B_0$ 内。下一步检验这四个系数的比能否通过有界次加减乘除恢复系数本身。

## 79. 第 79 轮：四个可变系数之比恢复差值投影 [已有严格数学证明]

写 $A=A_0,B=B_0$。称非零实数（允许随 N 变）r 可用，若 $|A-rA|\le N^{1+o(1)}$。以下仅做绝对有界次运算。对任意非空有限实集，
$$|U-W|\,|V|\le |U-V|\,|V-W|,$$
因为每个差固定一个表示 $u-w$，再记 $(u-v,v-w)$ 即可恢复差和 v。因此 (120) 给出任何两个投影系数的比都可用（中间集取 $-B$），包括 1。可用数对求逆及乘法封闭，分别用缩放和中间集 $rA$。

**加法。** 若 $r,s$ 可用，令 $D=(-A)\cup(-rA)\cup(-sA)$。取非空 $Y\subset A$ 使 $K=|Y+D|/|Y|$ 最小，$K\le |A+D|/|A|=N^{o(1)}$。对任意有限集 C 有 $|Y+D+C|\le K|Y+C|$：依次加入 $c\in C$，令 $Y_c$ 为其平移落入此前 $Y+C_{\rm 旧}$ 的那些 y。此时 $Y_c+D+c$ 已在旧的三重和中，新增至多 $|Y+D|-|Y_c+D|\le K(|Y|-|Y_c|)$ 个，逐次求和即可。故 $|Y+D+D|\le K^2|Y|$。由上面的差集不等式
$$|A-(r+s)A|\le |A-Y|\,|Y-(r+s)A|/|Y|\le K^3|Y|,$$
因 $|A-Y|=|Y-A|\le K|Y|$ 且 $-(r+s)A\subset D+D$。故非零和可用。另外 $-1$ 可用：取 $D=-A$ 同样得 $|Y-A-A|\le K^2|Y|$，固定其中一个 y 就有 $|A+A|\le K^2|Y|$。这也给出非零差封闭。

**恢复系数。** 令 $a=r_v,b=r_w,c=r_{u+v},d'=r_{u+w},h=a/b$。由 $0<u<v<w$，它们非零且 $h\ne1$。直接算得
$$\boxed{a/c=1-(u/v)^2=-a^2-2a,\qquad a/c-h^2 b/d'=2(h-1)a.}\tag{121}$$
因此用可用数 $h,a/c,b/d'$ 和 1 经固定次运算得到 a，可用性不依赖 v 或 w 的大小。中间集用 $-aA$，有
$$|B-A|\le |B+aA|\,|A+aA|/|A|\le N^{1+o(1)},$$
与 (120) 保留的 $N^{2-o(1)}$ 条边上差值单射矛盾。这独立排除了 (119)，因而也排除 (118)。若仅知道两个投影系数比可用，不能把需要随 N 增长次操作的整数运算当作固定次封闭。下一步将这一临界排除写成统一的带宽幂次改进，并审计量词。

## 80. 第 80 轮：越过平方根带宽的显式幂次 [已有严格数学证明]

令 $\gamma=10^{-12}$。在 §1 的合法严格递增列上，无需 (F)，对任意 $J\ge1$ 满足
$$JT^2=O(n),\qquad J\le (\sqrt T)^{1+\gamma},$$
以及任何 $\eta_n\to0$，有
$$\boxed{\sup_\alpha X\int_{\|\theta-\alpha\|\le J/n,\ |C|\le\eta_n} C^2\to0.}\tag{122}$$
所以在 §49 的假设下，(115)、(117) 及其有向选段推论均在下述范围成立：
$$\boxed{T^2=O(K),\qquad n/T^{(1+\gamma)/2}\le K\le n.}\tag{123}$$
改进虽小，但包含此前缺失的 $K\asymp n/\sqrt T$（仍需 $T^2=O(K)$）。(122) 的可用集中阈值为任意趋零的上界；只有单弧结论，不能把整个圆周的弧数视作常数。

**逐项追踪指数。** 反设 (122) 不成立，抽子列使质量有固定正下界。负部至多 $O(J/T)=o(1)$。若再抽得到 $J=o(N)$，用 (114) 即矛盾，故可设 $J\gg N=\sqrt T$。§76 中所有常数先依赖固定质量下界和 $JT^2/n$ 上界选定，(116) 没有使用 $J=N^{1+o(1)}$。依同一证明得 $\gg N^{2-\gamma}$ 个分离周期，每周期 $\gg N$ 个命中，局部基数 $O(N^{1+\gamma})$。

§77 取 $D\ll N^\gamma,H\ll N^{3\gamma}$，仍有 $\gg N$ 个五对组。首格及三间距共有 $O(N^{1+10\gamma})$ 种，故图有 $\gg N^{2-11\gamma}$ 条边，两侧各 $O(N^{1+4\gamma})$ 点，四个投影各 $O(N^{1+7\gamma})$ 个值。对充分大的 N 可统一以 $\epsilon=10^{-10}$ 为指数误差，即边数至少 $N^{2-\epsilon}$，顶点和投影各至多 $N^{1+\epsilon}$。

§78 此时取固定 $k=10^5$，$3\epsilon+4k\epsilon<0.00005,\ 4/k=0.00004$。坏对期望仍小于 1，故 $|A_0|\ge N^{1-0.00006}$，共同邻居至少 $N^{1-0.00006}$（$|B'|\ge N^{1-2\epsilon}$）。$E/2\ge N^{2-0.00008}$，每个 $B_0$ 点在 $A_0$ 至少有 $N^{1-0.00009}$ 个邻居。故每对端点路径数至少 $N^{2-0.0002}$，投影三元组至多 $N^{3+3\epsilon}$。写 $\tau=0.001$，完整投影各至多 $N^{1+\tau}$，两侧至少 $N^{1-\tau}$ 个点，边数至少 $N^{2-\tau}$。

§79 记 r 的代价至多 b 表示 $|A-rA|/|A|\le N^{b\tau}$。四投影的任意比（含 1）代价至多 4。求逆不变，乘法至多相加，$-1$ 至多 8。两个代价至多 b 的数相加（$b\ge4$，结果非零），代价至多 $3b+1$，因为 $K\le 3N^{b\tau}$，$27\le N^\tau$ 最终成立。于是 $h^2b/d'$（这里 b 指 §79 的系数）代价至多 12，其相反数至多 20，(121) 左侧差至多 61；$h-1$ 至多 25，2 至多 13。相除得 a 至多 $61+25+13=99$，$-a$ 至多 107。遂 $|B-A|\le N^{1+108\tau}<N^{2-\tau}$，矛盾。应用 (122) 时在 G 固定倍数邻域之外可直接取慢增 $R_n$ 使 $R_n\delta^2\to0$，由 (77) 得 $|C|=o(1)$，模型尾消失。§75 只另需 $J/T\to0$，故 (123) 成立。

### 全局数学审计 16（第 76–80 轮）

1. **局部化。** (116) 先把 $C>A/N$ 的质量降到固定小常数，$A$ 先选定，再为正剩余质量选择 D。一个格的不同周期只有 $O(J)$ 个段；每段积分至多 $A/N$。多个窗口可以来自同一周期，按 a 的权重而非窗口数选择分离周期。命中位置允许实误差 2，$y-x$ 误差至多 4，所需分离为严格大于 8。
2. **投影。** 五对组取第 1、3、5 对防止重用端点。投影先乘 t 再用整数值计数；实数近似本身没有有限基数上界。路径中间点不要求都在缩小后的右侧。若去掉投影条件，$A=\{0,\ldots,m-1\},B=mA$ 的完整二部图即有 $m^2$ 个互异差。若只留一个缩放为 $m$ 的投影，$B+mA$ 仍只有 $2m-1$ 个值；故必须解释如何恢复差值系数。该图只是投影推理的对照。
3. **量词。** §78 渐近论证的 k 可增长，是因坏对期望直接用 $N^{-4}$；§80 另给固定 k 和全部代价，未从 $o(1)$ 自行推定幂次。所有谱常数可以很大，只要求先固定再令 N 充分大。未用 Katz–Tao 的特定投影界、§44 的外部定理或随机独立差值假设。
4. **与原题的距离。** (122) 排除单条更宽短弧上任意趋零小峰的常数质量，并把真实窗口周期主项延至 (123)。但 $J=T^2$ 仍远超此界；即便在 (123) 内均方完全符合模型，小峰余量也能分散到增长条数的弧上。原题的两个方向均未闭合。下一步将 §76 的单弧选取改为同时追踪若干大质量弧在同一滑窗中的命中，先检验跨弧的调制相位是否能消去；不能直接累加逐弧 $o(1)$。

**复核记录（§76–80）。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（Lean 4.33.0，`d8b18978322de05a8f3dba51ef03cf5461676c17`）通过 76 条有限引理，逐名核对 76 项 `#print axioms`，无缺项。新增 `hitSeparation, hitProjection, pathProjection, triangleCard, projectionRatio, recoverScale` 均仅用 `propext, Classical.choice, Quot.sound`，覆盖周期间距、误差投影、路径恒等式、差集三角不等式的计数单射、(121) 中的两步多项式恒等式。未形式化整个图抽取、增长估计、(122) 或 `Erdos357.erdos_357.parts.i`。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 全部通过。`six_hits` 枚举 $1\le u<v<w\le41$，10660 次有理系数恢复，127920 次带取整及扰动的投影界，18840 条三步路径编码。`sumset_tests` 对 $\{0,\ldots,6\}$ 的 2 至 6 元子集枚举最小扩张子集，共 476 组和集检查。另以有理数重算 §80：分子、分母、a、$-a$ 的代价依次为 61、38、99、107，最终指数 $277/250<1999/1000$。`git diff --check` 通过；三个未跟踪研究文件另查占位符和行尾空白。所有有限检查均未验证无限量词。

## 81. 第 81 轮：多弧共用一个前缀块，先扣掉矩阵对角 [已有严格数学证明]

沿 §1，$T=\lceil2X/n\rceil$。用 §21 的平移 $2X$ 格，$\theta_j=z+j/(2X)$，但改为 $c_j=C(\theta_j)/2$，这样非对角矩阵条目恢复 $w_X$ 而非 $2w_X$。取任意实向量 f，记 $u=\sum f_j,\ \Delta=\|f-c\|_2$。取 $q=\lfloor X/n\rfloor$，按秩切 B 个完整 q 点前缀块 U，$Bq^2\asymp X$。每块再按秩等分为 b 个非空小块（大小差至多 1），$1\le b\le q$。P 是各小块分别去均值的正交投影。置
$$v_j=(e(x\theta_j))_{x\in U},\ H_U[g]=\sum_j g_jv_jv_j^*,\quad
K_{jl}=\mathbb E_U |v_j^*Pv_l/q|^2,\quad D_j=\mathbb E_U\|(1-P)v_j\|^2/q.$$
K 在这里是矩阵，与前文带宽无关。它保留同一块上不同调制相位的内积。对任意实 g 有
$$\boxed{\left|\sum_{j,l} f_jg_l K_{jl}-\frac{u-1}q\sum_l g_l(1-D_l)\right|
\ll(\Delta+1/b)\left(\|g\|_2+\sqrt b\,|\sum g_l|/q\right).}\tag{124}$$
常数只依赖密度下界。允许 g 在每条弧上各选符号，弧数没有出现在右端。这里用的是同一块的两个相位，不能把 K 换成两个分别平均的相位能量之积。

**证明。** 对任意实向量 h，$H_U[h]-(\sum h_j)I$ 对角为零，全部块的非对角位置给出模 $2X$ 互异的差（直径小于 X、正差唯一），故
$$\mathbb E_U\|H_U[h]-(\sum h_j)I\|_F^2/q^2\le 2X\|h\|_2^2/(Bq^2).$$
设 $W_{xy}=w_X(x-y)$。则 $H_U[c]=W-I$，每一小块直径至多 $2X/b$，以各小块首点代替原点得到的分块常数矩阵被 P 消去，逐项误差至多 $4/b$。因此 $R_U=P(H_U[f]-(u-1)I)P$ 满足 $(\mathbb E\|R_U\|_F^2/q^2)^{1/2}\ll\Delta+1/b$。左端为 $|\mathbb E\operatorname{tr}(R_U H_U[g])/q^2|$。用上式处理非对角。对角须另算 W 的迹：$\operatorname{tr}(PWP)=\sum_{U'\subset U} |U'|^{-1}\sum_{x,y\in U'}(1-w_X(x-y))\le 2q/b$（仅对 b 个小块求和）。剩下 $Z=H_U[f]-(u-1)I-W$ 对角为零，故 $\operatorname{tr}(PZP)=\operatorname{tr}((P-I)Z)$ 的均方根至多 $O(q\sqrt b\,\Delta)$。合并即得 (124)。

**极端对照。** §22 的三角数模 $q=2^j$ 取遍所有余数，取单块、$b=1$、q 个等距相位，各权 $1/\sqrt q$。则 $K_{jl}=1_{j=l\ne0}$，$\sum f_j f_l(K_{jl}-1/q)$ 的同指标部分为 $1-2/q$，异指标部分为 $-1+1/q$。直接计算 $q=8,16,32,64$ 与此相符。可见扣掉对角后的交叉项确能抵消；此 f 为人工权重。下一步对 K 的主对角做统一下界，提取随 u 调整的高度限制。

## 82. 第 82 轮：逐窗自选相位组的平方超额 [已有严格数学证明]

取 §81 的 $f\ge0$。每个 U **分别**选任意不交指标组 $A$，各组选任意单位向量 $w_A\in\mathbb C^q$，不要求正交。则
$$\boxed{\mathbb E_U\sum_A\left(\sum_{j\in A}f_j |w_A^*Pv_j|^2/q-u/q\right)_+^2\ll \Delta^2+b^{-2}.}\tag{125}$$
事实上令 L 第 j 列为 $\sqrt{f_j/q}\,Pv_j$。对组 A 取 $L^*w_A$ 在 A 上的限制归一化为 $z_A$（零项略去）。这些 z 正交，且 $\|Lz_A\|^2\ge|w_A^*Lz_A|^2=\sum_{j\in A}f_j|w_A^*Pv_j|^2/q$。在 $L^*L$ 的特征基用凸函数 $(x-u/q)_+^2$ 的 Jensen 不等式，再用每列系数平方和至多 1。所得迹与 $LL^*$ 的对应迹相同，因为函数在零为零。$LL^*=(u-1)P/q+R_U/q$，在 P 的像上逐特征值比较得迹至多 $\|R_U\|_F^2/q^2$，由 §81 得证。这一步无需把每组的测试方向换成共同方向。

取单元素组，$w_j$ 沿 $Pv_j$，有 $\mathbb E_U\sum_j(f_j(1-D_{Uj})-u/q)_+^2\ll\Delta^2+b^{-2}$，其中 $D_{Uj}=\|(1-P)v_j\|^2/q$。又
$$\sum_j(D_j-b/q)^2=\frac{2X(b-\sum_{U'\subset U}1/|U'|)}{Bq^2}\le\frac{2Xb}{Bq^2}.$$
这是把 $1-P$ 的非对角元作无混叠 Parseval：每个小块大小 s 贡献 $1-1/s$，各 U 的大小列表相同。因此任意 $0\le h_j\le f_j,\ \|h\|_2\le2,\ \|h\|_\infty\le t$ 有
$$\boxed{\sum_j (h_j-u/q)_+^2\ll\Delta^2+b^{-2}+b/q+t\sqrt b.}\tag{126}$$
确实正部之差至多 $h_j D_{Uj}$，而 $\sum h_j^2D_j\le4b/q+O(t\sqrt b)$。下一步统一处理格平移与截断的一次质量，避免将随机 $u(z)$ 当成常数。

## 83. 第 83 轮：全圆自适应高度与多弧一次质量 [已有严格数学证明]

设 $a\ge d,\ V(a)=X\int_{|C|\le a} C^2,\ u_a=X\int_{C>a} C$。以下先不假设 (F)。令 $q=\lfloor X/n\rfloor$，$1\le b\le q$，任意可测 $A\subset\{6a<C\le t\}$，则
$$\boxed{X\int_A C^2\ll V(6a)+b^{-2}+b/q+t\sqrt b+\frac{u_a}q X\int_A C.}\tag{127}$$
更精确地，对任意固定 $\epsilon>0$，$A$ 再限于 $C\ge(12+\epsilon)u_a/q$，右端可去掉最后一项（常数可依赖 $\epsilon$）。这条估计对所有弧的并只付一次前四项。

**格平移。** 取 $f_j=c_j1_{C(\theta_j)>6a}$。核 $L=2F_{2X}-F_X$ 的乘子在 $|h|<X$ 恰为 1，且 $|L|\le L_+=2F_{2X}+F_X$。令 $F=C1_{C>a}$，$|C-F|\le a$，故 $C\le L_+*F+3a$，在 $C>6a$ 时 $C\le2 L_+*F$。因 $L_+$ 次数小于 $2X$，每个 z 都有 $u(z)\le\sum_j(L_+*F)(\theta_j)=6u_a$。取 $h_j=c_j1_A(\theta_j)$，$\|h\|_2\le1$ 由无混叠 Parseval 和 $\sum w_X^2\le X$。用 $h^2\le(h-u/q)_+^2+2hu/q$，(126) 对 z 平均给 (127)：$\mathbb E_z\Delta^2=V(6a)/2$，$\mathbb E_z\sum h_j^2=X\int_A C^2/2$。更精确的版本用 $h-u/q\ge\epsilon h/(12+\epsilon)$（仅对非零 h）。

**应用。** (F) 下可任选 $a\ge d$ 满足 $V(6a)=o(1)$，任选 $t=o(1)$。若 $X\int_A C^2\ge c>0$，先固定 b 充分大再令 n 大，得 $X\int_A C\gg_c q/u_a$。特别 $u_a\gg_c\sqrt q$。任意一族半径 $J_i/n$ 的弧，$J_i\ge1$，由 §72 的最小正差估计在并集上 $X\int_A C\ll\sum_i J_i$。所以
$$\boxed{\sum_i J_i=o(q/u_a)\quad\Longrightarrow\quad X\int_{\bigcup_i I_i,\ |C|\le t} C^2=o(1).}\tag{128}$$
也可取固定充分小的 $c_0$，若 $\sum_i J_i\le c_0 q/u_a$ 则质量上极限为 $O(c_0)$。这里没有 $J_iT^2=O(n)$ 的限制；$a=L_nd$ 慢增时 $u_a\le1/a=o(q)$。若谱的一次质量很大，$q/u_a$ 也可能增长得任意慢。下一步利用 (124) 确定多弧间必须产生的有符号差额及其量级。

## 84. 第 84 轮：远弧之间必须承担一次量级的相位抵消 [已有严格数学证明]

在 §49 的 (F) 与好尺度下取 §83 的 $a=L_nd$，$L_n\to\infty$ 足够慢使 $V(6a)=o(1)$。取 $t\downarrow0$ 足够慢使 $u_a/(qt)=o(1)$ 及 $X\int_{6a<C\le t} C^2\to m_*=2p(1-rp)/3$（§49–50）。记 $s_j=c_j1_{6a<C(\theta_j)\le t}$，$f_j=c_j1_{C(\theta_j)>6a}$。选 $b\to\infty$ 充分慢，令 $J\ge1,\ Ju_a=o(q)$。定义
$$B_l=\sum_{j:\|\theta_j-\theta_l\|>J/n}s_j(1/q-K_{jl}).$$
则有统一的逐点亏量估计
$$\boxed{\mathbb E_z\sum_l s_l(s_l-B_l)_+=o(1),\qquad
\mathbb E_z\sum_l s_l B_l\ge m_*/2-o(1).}\tag{129}$$
从而对任意可测小峰子集都能取同一误差。尤其把圆周分成长度 $\le J/n$ 的弧时，(129) 中所有配对都跨弧。这里比较的是投影后内积模平方相对 $1/q$ 的亏量；没有把该基准当成独立随机模型。

**证明。** 对每 l，近邻的一次和 $\sum_{\|\theta_j-\theta_l\|\le J/n} f_j\ll J$。确实 $f_j\le E(\theta_j)/2$，用 §72 的 $F_{\lfloor n/4\rfloor}/\lfloor n/4\rfloor$ 覆盖，乘 E 后次数仍小于 $2X$，所以采样均值等于积分。高于 t 的部分一次和 $\le2\sum c_j^2/t\ll1/t$。令 $Z_l=\sum_j f_j(K_{jl}-1/q)$，对任意 $0\le g\le s$ 由 (124) 有
$$\sum_l g_l Z_l\le O((\Delta+1/b)(1+\sqrt b\,u_a/q)).$$
因为 $(u-1)(1-D_l)\le u$。在 $s_l>0$ 处单留 $j=l$，$K_{ll}\ge1-2D_l$；其余近项和高项只用 $K_{jl}\ge0$，故
$$s_l-B_l\le Z_l+2s_lD_l+O((J+1/t)/q).$$
取 $g_l=s_l1_{s_l>B_l}$，用 §82 的 $\sum s_l^2D_l\ll b/q+t\sqrt b$ 和 $\mathbb E_z\Delta^2=o(1)$。先让 b 增长慢至 $\sqrt b(u_a/q+t)=o(1)$，即得第一式。第二式因 $\mathbb E_z\sum s_l^2\to m_*/2$。这需要大量真正不同中心的配对：仅 $K_{jl}<1/q$ 的远对就须有期望权 $\sum s_js_l\gg_p q$。下一步检验 §22 那类单块正交对照能否同时满足长列的所有连续块要求。

## 85. 第 85 轮：任意移位集合的例外总数及等距多弧 [已有严格数学证明]

延用 §84 的 (F)、好尺度、$q=\lfloor X/n\rfloor$ 与 $a=L_nd$，记 $\lambda=u_a/q=o(1)$。设 $D(k)=R(k)-rp^2 1_{r\mid k}\psi(k/X)$。则对所有有限非空整数集 $\Lambda$，$H=|\Lambda|$，一致有
$$\boxed{\frac1H\sum_{k\in\Lambda}|D(k)|^2\ll\lambda(1+n/H)+o(1),\quad
\#\{k\in\mathbb Z:|D(k)|\ge\epsilon\}\ll_{\epsilon} n\lambda\qquad(\epsilon>0\text{ 固定}).}\tag{130}$$
没有对 $\Lambda$ 的直径、相邻间距或是否经过零的限制。特别任意 $l\in\mathbb Z,m\ge1$，在 $H\gg1, n\lambda=o(H)$ 时，$l+mj$（$1\le j\le H$）上的均方误差一致趋零。不用 $T^2=O(H)$。这是按一次质量给出的范围，与 (123) 取并；若已知 §50 的 $\delta$ 更小，也可用下面的任意集合证明将 $\lambda$ 换为 $\delta$。没有证明 $\lambda$ 总比 $\delta$ 小。

**从多弧到任意移位。** 由 §50 取慢增 $R_n$ 使 $R_n\delta^2=o(1)$，G 的 $R_n/X$ 邻域内 $\nu_*$ 质量 $o(1)$，外部 $|C|\le t_n=o(1)$ 且 $X\int_{\rm 外}C_0^2=o(1)$。故 $\nu_*$ 与外部 $XC^2 d\theta$ 相差全变差 $o(1)$。用 (127) 精确版及 $V(6a)=o(1)$，再删 $C\le6a$ 和 $C\ge13\lambda$，剩下正测度 $\nu$ 满足
$$\|\nu-\nu_*\|_{\rm TV}=o(1),\qquad \nu\le 13\lambda XE\,d\theta.$$
这里 $C\ge-d$，负部也已删除。§50 的混合项系数一致 $o(1)$，故 $D(k)=\widehat\nu(k)+o(1)$ 一致。任意 $\sum_{k\in\Lambda}|z_k|^2=1$，令 $P(\theta)=\sum_{k\in\Lambda}z_ke(k\theta)$。则
$$\left|\int P\,d\nu\right|^2\le \nu(\mathbb T)\int |P|^2d\nu\ll\lambda\left(M+\sum_{k\ne l}|z_kz_l|\right)\le\lambda(M+H)\cdot O(1),$$
因 $X\widehat E(0)=M$ 而非零项至多 1。取上确界再除 H 即得；固定 $\epsilon$ 后吸收 $o(1)+O(\lambda)$ 得例外总数（$|k|\ge2X$ 两项均零）。若用 $\delta$，直接用 $\nu_*\le\delta X(E+d+C_0)d\theta$。仅区间均方不能直接推出这种例外总数。

**等距多弧。** 同一个正测度给出任意整数 $m,H\ge1$ 的
$$\boxed{\sup_\alpha\nu_*(\{\theta:\|m\theta-\alpha\|\le1/(2H)\})\ll\lambda(1+n/H)+o(1).}\tag{131}$$
取 $|P|^2=F_H(m\theta-\alpha)$，在所求 m 条弧上至少 $4H/\pi^2$。这里 $m$ 可任意增长；若单弧半径 $1/(2mH)<1/n$，分开使用 §72 需要付 m 次常数。另一个简单的检验是任意平移的 m 等分点上 $\sum_{j<m}E(\alpha+j/m)\le md+2$（仅余 m 的倍数）。于是 $m\asymp q$ 时不可能在这些点上由真实 E 承担 §22 的 $\asymp\sqrt q$ 一次和，无须由某一块的正交性猜测整列。

### 全局数学审计 17（第 81–85 轮）

1. **归一化和矩阵。** 2X 格取 C 的一半，$H[c]=W-I$。§81 对角的 W 迹由小块直径独立控制，只有余项 Z 使用零对角；没有对整个 $H[f]-(u-1)I$ 使用零迹。§82 各组选出的右向量正交来自不交支撑，左向量不需正交。$D_j$ 先按块平均再作 Parseval，不能把各块的平方平均当成这一结果。
2. **反例与端点。** §22 例子在一块允许 (129) 型抵消，整段等距权则违反上面的采样界。还有纯秩障碍：若 $M/n\ge\sigma>0$，前 $\lfloor\sigma n/4\rfloor$ 步至多 $(1-\sigma/2)n$（充分大 n）。可改取 $q'=\lfloor X/((1-\sigma/2)n)\rfloor$ 在这段切块，仍有 $B'(q')^2\asymp_\sigma X$。若在某平移格 f 只支撑于 $q+O(1)$ 点且 $u\gtrsim\sqrt q$，则每块在 P 像内至少 $q'-b-q-O(1)$ 维被 $H[f]$ 消去。故 $\|R_U\|_F^2/(q')^2\gg_\sigma1$（$b=o(q)$），排除 $\Delta=o(1)$。这一点允许任意位置，但未排除 $\gg q$ 个分散相位。
3. **一致性。** (127) 的格平移上界是正核给的确定性界；(129) 是对平移平均的加权正部结论，不能推出每一平移或每一 l 成立。先让 $L_n$ 慢增，后选 t 慢降，再选 b 慢增。§85 的全变差误差对单个系数一致，最后取的是均方平均，未累加 H 次误差当成 $o(1)$。全程未用 §44 外部定理。
4. **首个缺口。** (129) 的远弧亏量有下界，尚无严格更小的上界。$\lambda$ 可以慢降，(130) 仍允许 $O(n\lambda)$ 个异常移位，也允许绝大多数移位吻合主项而由高重数远窗承担（零移位仍有固定偏差）。§19 对角下界没有导出碰撞。下一步直接展开 $K_{jl}$ 中的 $P=I-(1-P)$，比较未投影项（差频）与两个小块均值项，检验能否用真实窗的差频计数限制亏量；不可把 $1/q$ 基准替换成未证的独立性。原题仍未解决。

**复核记录（§81–85）。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（4.33.0，`d8b18978322de05a8f3dba51ef03cf5461676c17`）首轮发现一处乘法单调性引理名不存在，改用 `mul_le_mul_of_nonneg_right` 后通过 83 条引理及逐条公理检查。新增 `excessTangent, spectralExcess, modeLoss, sampledCap, adaptiveMass, farDeficit, exceptionalCard` 仅依赖 `propext, Classical.choice, Quot.sound`。其中 `spectralExcess` 从行和 1、列和至多 1 的非负权重推出正部平方和比较；未形式化谱分解、调制积分或 (124)–(131) 的渐近量词。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 初次等距点计算漏了一个求和指标，修正后加上按整除性独立重算，全套通过。`multi_arc_blocks` 检验 729 次复矩阵迹、2433 个分组最大特征方向、25403418 次带重复参数的远对计入；`sparse_shifts` 检验 128 次格截断、64 组移位测试、160 次等距和；`orthogonal_control` 检验 4 个三角数对照。使用浮点复相位，低截断也用于检验矩阵恒等式；这些检验不验证 (F)。`git diff --check` 通过，另查三个未跟踪研究文件行尾空白与证明占位符，逐名比对 `theorems 83 reports 83 mismatch set()`。

## 86. 第 86 轮：跨弧投影展开后各项的总量 [已有严格数学证明]

沿 §84 的 s，$Q=I-P,\ \rho=rp,\ \tau=1-\rho$，$w_2=\mathbb E_U\|W\|_F^2/q^2$（随 n 变）。$K^L_{jl}=\mathbb E_U|v_j^*Lv_l/q|^2$，$L=I,P,Q$。设 $v=\sum s_j$，$b\to\infty$ 慢至 $\sqrt b\,u_a/q=o(1)$。则下列三个等式误差在 z 的 $L^1$ 中趋零：
$$\boxed{\sum s_js_l K^I_{jl}=v^2/q+\tau^2 w_2+o(1),\quad
\sum s_js_l K^Q_{jl}=\tau^2 w_2+o(1),\quad
\sum s_js_l K^P_{jl}=v^2/q+o(1).}\tag{132}$$
故第一项减后两项（即两种相位内积的实部交叉项之和）为 $o(1)$，这个结论只管全体指标求和。

**证明。** $\mathbb E_z\|s-(C-C_0)(\theta_j)/2\|_2^2=o(1)$，括号表示采样向量：§85 的慢增半径外取 t 慢降覆盖全部小峰，内部 $X\int s(\theta)^2\ll R_nt^2=o(1)$，可先选 t 再减慢 $R_n$，使外部模型尾的高度 $O(R_n^{-2})=o(t)$（例如 $R_n=t^{-1}$，$\delta=o(t)$）。此处 $s(\theta)=C1_{6a<C\le t}/2$。由 §81 的非对角 Parseval，$H[s]-vI$ 的非对角元可在平均归一化 Frobenius 平方误差 $o(1)$ 下换成 $w_X(x-y)(1-\rho 1_{r\mid x-y})$。§49 给 $[1,X/2]$ 非 r 倍数的占用为 $o(X)$，同样对 $[1,X)$ 成立：由 $C_X(0)-C_X(1/r)=o(1)$ 先去尾长 $\epsilon X$ 再令 $\epsilon\downarrow0$，$r=1$ 时直接成立。故可再换成 $\tau(W-I)$。

原式各和等于 $\mathbb E_U\|LH[s]L\|_F^2/q^2$。L 为 I 时对角分离严格正交。L 为 Q 时 $\|vQ\|_F/q=\sqrt b\,v/q=o(1)$，$QWQ$ 逐项距 W 至多 $4/b$。L 为 P 时先看非对角原矩阵 $A=H[s]-vI$，$\mathbb E\|PAP\|_F^2/q^2=o(1)$，而交叉项用 $|\operatorname{tr}PAP|=|\operatorname{tr}QA|\le\sqrt b\|A\|_F$ 控制；$v^2(q-b)/q^2=v^2/q+o(1)$。不能直接把可能无界的 $v/\sqrt q$ 与未知 $o(1)$ 相乘。下一步精确计算靠近 G 的差频项，在远处再分离上述三项。

## 87. 第 87 轮：小峰对的差频自相关轮廓 [已有严格数学证明]

用 §86 的 s，记格指标 $k\bmod 2X$，$A_z(k)=\sum_j s_js_{j+k}$。写 $w(y)=(1-|y|)_+$，$F(v)=\int_{-1}^1 w(y)^2e(vy/2)dy$。则对任意固定 $R>0$，在 $k=2X\alpha+v\bmod 2X,\ \alpha\in G,\ |v|\le R$ 上一致有
$$\boxed{A_z(k)=\tfrac12 p\tau F(v)+o_{L^1_z}(1),\qquad
\lim_{R\to\infty}\limsup_n\mathbb E_z\sup_{2X\operatorname{dist}(k/(2X),G)>R} A_z(k)=0.}\tag{133}$$
这里第一式的误差也可在期望内取上确界。$v$ 不必整数；r 不一定整除 $2X$。

**证明。** 由 §86 的二范数逼近和 Cauchy，全部 k 共用 $o_{L^1_z}(1)$ 误差把 s 换成 $D_*/2$ 的采样。无混叠 Parseval 消掉平移相位，所得恰为
$$\frac1{2X}\sum_{|h|<X}w_X(h)^2(I(h)-\rho 1_{r\mid h})^2 e(hk/(2X)).$$
除 $o(X)$ 项外，括号平方为 $(1-2\rho)I(h)+\rho^2 1_{r\mid h}$。第一项的加权谱 $X^{-1}\sum w_X^2 I e(h\theta)=F_X*C$，由 §50 一致等于 $F_X*C_0+O(\delta)$，其系数为 $\rho w_X^2 1_{r\mid h}/X$。故上式一致等于
$$\frac{\rho\tau}{2X}\sum_{r\mid h}w_X(h)^2e(hk/(2X))+o(1).$$
在近处用步长 $r/X$ 的黎曼和，远处用有限几何和及分部求和，得 (133)。这个自相关是两个高度的乘积之和，与 §50 的平方质量的傅里叶系数不同。下一步用真实块的相位能量对 k 加权，不能将逐点误差乘格数。

## 88. 第 88 轮：真实相位加权的近弧对总量 [已有严格数学证明]

固定 $J\ge1$，称 $\operatorname{dist}(\theta_j-\theta_l,G)\le J/n$ 的指标对为近对。则
$$\boxed{\sum_{\rm 近}s_js_lK^I_{jl}=\rho\tau w_2+o_{L^1_z}(1).}\tag{134}$$
这里要计入 G 全体平移，若仅在零附近求和，主项除以 r。

**有限采样界。** 对任意块 U、单位向量 z，$L\ll_J q$ 个连续 k 及任意中心 $\beta$ 有
$$\sum_k |z^*v_U(\beta+k/(2X))|^2/q\ll_J 1.$$
按长 $\lfloor q/4\rfloor$ 的区间分割，每段以中心整数为原点，上界用常数倍 $w_{\lfloor q/2\rfloor}(k)$。展开后每个矩阵行的绝对和为 $O(q)$：核对角 $O(q)$，秩距 h 非对角因 $hn/2\le |x-y|<X$，由 Fejér 界至多 $O(q/h^2)$。用 $2|z_xz_y|\le |z_x|^2+|z_y|^2$ 即得。特别 $K^I_{jl}=k_U(l-j)$ 作 U 平均，其中 $k_U(k)=|\sum_{x\in U}e(xk/(2X))/q|^2$，故近处全部 k 的平均权重之和 $O_{r,J}(1)$。

**计算。** 用 (133) 可先限于距各中心 $|v|\le R$，舍去误差随 R 增大消失。对每个这样的 k，$\mathbb E_U k_U(k)=\mathbb E_U|q^{-1}\sum_{x\in U}e(xv/(2X))|^2+o(1)$，因为非 r 倍数差在全部块的 $Bq^2$ 对中占 $o(1)$。最后用
$$\sum_{v\in\mathbb Z+\zeta}F(v)e(yv/2)=2w(y)^2\quad(|y|<1).$$
这是将 $w(t)^2e(\zeta t/2)$ 在 $[-1,1]$ 作周期 2 展开后代入 $-y$，再乘 $2e(\zeta y/2)$；两次分部积分（在零处分段）给 $|F(v)|\ll(1+|v|)^{-2}$，尾部一致。取 $\zeta=-2X\alpha\bmod 1$，$y=(x-y')/X$，每个中心贡献 $p\tau w_2$，得 (134)。下一步对 Q 的近对使用同一采样界，但不以全部小峰一次和作代价。

## 89. 第 89 轮：远弧亏量精确到常数，原相位有一次变号 [已有严格数学证明]

令 $\mathcal F$ 为 §88 近对的补集。除 §86 条件外取 $bt\to0$。则在 $L^1_z$ 中
$$\boxed{\begin{aligned}
\sum_{\mathcal F}s_js_l(1/q-K^P_{jl})&=\rho\tau w_2+o(1),\\
\sum_{\mathcal F}s_js_l(1/q-K^I_{jl})&=\tau(2\rho-1)w_2+o(1),\\
\sum_{\mathcal F}s_js_l K^Q_{jl}&=\tau^2 w_2+o(1).
\end{aligned}}\tag{135}$$
特别原相位的有符号亏量在 $rp<1/2$ 时是负的。若去均值后直接丢掉小块均值项，会把第一行的严格正量算成第二行，甚至变号。$w_2\ge1/2$，因秩距 h 的权至少 $1-h/q$，求平方和有 $q^{-2}(q+2\sum_{h=1}^{q-1}(q-h)^3/q^2)=(1+q^{-2})/2$。

**证明。** 记 $d_{Uj}=\|Qv_j\|^2/q$，$K^Q_{jl}\le\mathbb E_U d_{Uj}d_{Ul}$。固定 U,l，用 §88 采样界在 Q 的 b 个单位基向量求和得 $\sum_{j:\rm 近} s_jd_{Uj}\ll_{r,J}tb$。另一方面 $\sum s_ld_{Ul}=\operatorname{tr}(QH[s])/q$，对 U,z 的均值 $O(1)$，因为 $QH[s]Q$ 的 Frobenius 估计本身不足以消去迹中的 $\sqrt b$，这里另取 b 增长足够慢：§86 的 $A-\tau(W-I)$ 归一化 Frobenius 均方根乘 $\sqrt b$ 趋零，$bv/q=o(1)$，而 $0\le\operatorname{tr}(QW)\le q$。b 不参与 s 的定义。故近 Q 项为 $o_{L^1_z}(1)$，近处由 Cauchy 及 (134) 得近 P 项与近 I 项差 $o_{L^1_z}(1)$。近处基准 $\sum s_js_l/q\ll_{r,J}u_a/q=o(1)$ 来自 §84 的格上局部一次和界。由 (132) 相减即得。上述结论还允许 J 沿对角线充分慢增大，没有指定幂次速度。

**失败记录。** 把 (129) 的左端改为排除 G 所有平移后的远对，仍有正亏量，且可精算。但它恰由近处的自相关及块内差值决定，独立给上界须使用别的约束。下一步保留每个真实前缀块的起点与步长，考察是否可将 (135) 局部化并据此提高一次质量下界。

## 90. 第 90 轮：逐起点局部化与显式一次质量下界 [已有严格数学证明]

令 $a_i$ 仍为步长，取任意固定 $1/2\le c\le1$，$q_c=\lfloor X/(cn)\rfloor$。按每个起点 i 取连续 $q_c$ 个前缀，要求该块内部的步长都至多 cn，组成 $\mathcal U_c$，假设 $|\mathcal U_c|\gg n$。令 $u_s=X\int_{6a<C\le t} C$，a,t 如 §86。则 (135) 三行均可把 $K^L_{jl}$ 换成单个块 U 的 $|v_j^*Lv_l/q_c|^2$，$1/q$ 换成 $1/q_c$，$w_2$ 换成 $\|W_U\|_F^2/q_c^2$，误差在 **U,z 联合 $L^1$** 中消失。因此
$$\boxed{\liminf\frac{u_s}{\sqrt{X/n}}\ge\sqrt{\frac{rp(1-rp)}{2c}}.}\tag{136}$$
例如 $M/n\ge\sigma>0$ 时可让 $c\downarrow1-\sigma$，先固定 $c>1-\sigma$ 取极限。不同于 (127)，这里给出固定系数，且下界完全由小峰贡献。

**证明。** §86 的非对角 Parseval 和非倍数差删除以每个有序正差至多被 $q_c$ 块覆盖代替不重复性；平均分母 $|\mathcal U_c|q_c^2\gg Xq_c$，故仍成立。特别 $\|A-\tau(W_U-I)\|_F/q_c$ 在联合均方下趋零。§86 的平方和比较、迹估计逐块取绝对值再平均均有效。§87 与块无关，§88 的有限采样逐块一致，替换 $k_U(k)$ 的绝对误差至多两倍非倍数差在该块中的比例，平均趋零。故 (134) 同样是逐块联合 $L^1$ 结论。§89 的 Q 项非负，交叉项在取绝对值后作 Cauchy，给所述局部化。这里对每个固定 c 可另选慢增 b，左侧 $u_s$ 不依赖 b。

第一行远对和逐块至多 $v(z)^2/q_c$，故 $\mathbb E_z(\rho\tau/2-v(z)^2/q_c)_+=o(1)$。由 $v\ge0$，$\mathbb E_z v=u_s$，用 $(\sqrt A-x)_+^2\le(A-x^2)_+$ 得 (136)。对 $c>1-\sigma$，至少 $(\sigma+c-1)n-O(1)$ 步不超过 cn，严格递增使它们连续，去掉尾部 $q_c=o(n)$ 即可。没有要求每一个起点都符合极限。

### 全局数学审计 18（第 86–90 轮）

1. **独立核对 (133)–(134)。** $k=0$ 时 $F(0)=2/3$，故自相关值为 $p\tau/3$，与 §84 的 $m_*/2$ 一致。移位类若 $2X\alpha$ 非整数，要对 $\mathbb Z-2X\alpha$ 展开，不能把最近格点当成精确中心。§88 中 $k_U$ 取块内原始相位，$K^I$ 为其平均；$r$ 个中心每个给 $p\tau w_2$。全程未调用 §44 外部定理。
2. **迹与极限。** $v^2/q$ 允许无界。若直接用 Frobenius 范数相乘，(132) 对 P 的展开未必有小误差，必须先去对角再算迹。§89 的结论选 b 足够慢，同时满足 $bt\to0,b u_a/q\to0$ 与截断误差乘 $\sqrt b$ 消失；仅 $bt\to0$ 不保证后两项。$J$ 先固定。对 (136) 由概率下界到一次均值下界只使用非负性。
3. **反例检查。** 取人工有序对权全部放在同一个 q 阶正交系上，§81 的同指标与异指标几乎抵消，但真实谱在所有固定 k 的邻格还须有 (133) 的非零轮廓，不能由只有等距点的人工权实现。事实上 $F(0)=2/3$，$v\ne0$ 时两次分部积分得 $F(v)=4(\pi v-\sin(\pi v))/(\pi v)^3>0$。反向也不能把有正近对贡献当作碰撞：(132) 中有 $v^2/q$ 的对角预算，(136) 正是它足够大的必要条件。$rp<1/2$ 时原相位的净远对亏量为负，亦未违反非负性。
4. **与原题的距离。** 连续两次尝试由跨弧亏量求矛盾，得到 (135)–(136) 而无排除。$u_s$ 仍可在 $\sqrt q$ 与 $o(q)$ 之间。下一步改查真实端点：对两相邻但不交的整块，原相位内积差频核改成两块各自的指数和相乘，内部差与跨块差的非零支撑严格不交。须核查跨块直径和格折叠，先问对应远对能否同时抵消。仍无由 §19 到碰撞的证明或正密度合法族，未形式化原题。

**复核记录（§86–90）。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（Lean 4.33.0，`d8b18978322de05a8f3dba51ef03cf5461676c17`）通过 89 条有限引理及 89 项同名 `#print axioms`，新增 `centeredTrace, subgroupSquare, farSign, cubeSum, triangularMass, lowerMeanLoss` 均为 `[propext, Classical.choice, Quot.sound]`，其余为这三个公理的子集。范围仅含标量展开、子群系数的零一恒等式、符号、立方和及正部不等式。尚未在 Lean 中证明傅里叶极限、矩阵分析或 `Erdos357.erdos_357.parts.i`。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 全套通过。`local_phase_tests` 在 $r=1,3,5$，$X=rnq+1$ 上核对 270 次自相关、576 个带参数的连续起点与 1728 次投影核展开；其中残差系数取人工 $\rho=0.38$，比较有限恒等式。`shifted_series` 对六个不同平移共 246 点核验 (134) 的级数展开，截断到 $|k|\le2048$，使用 $3/2048$ 的绝对尾界。浮点实验不假设 (F)，亦未验证 (135) 的渐近常数。`git diff --check` 通过，三个未跟踪文件另查行尾空白及占位符。

## 91. 第 91 轮：相邻块的交叉测试与格折叠 [已有严格数学证明]

沿用 §86 的好尺度及 (F)，改用连续非负权 $s=C1_{6a<C\le t}$（不除以 2），$d\xi=Xs\,d\theta$，$u=\xi(\mathbb T)=u_s=o(q)$。允许对 s 作任何改动，只需 $s\ge0,\ \|s\|_\infty=o(1),\ X\int|s-D_*|^2=o(1),\ u=o(q)$；原选择由 §86 满足。写 $v_U(\theta)=(e(x\theta))_{x\in U}$，$H_{UV}=\int v_Uv_V^*d\xi$，$W_{UV}=(w_X(x-y))_{x\in U,y\in V}$。

**实际折叠反例。** `greedy_steps(32)` 取相邻的两组前缀 $(51,70,90,111),(133,156,182,209)$，$q=4,X=128$。跨块差 $209-51=158$ 与 $209-111=98$ 在整数上不同，但 $158\equiv-98\pmod{256}$，在旧格上会把应为零的权换成非零。对 $n=64,X=256$ 同样有 $277+235=512$。下文所有差都在整数上计算。

**全列同时比较。** 令 $\mathcal P$ 为全部前缀。则
$$\boxed{H_{\mathcal P\mathcal P}=uI+\tau(W_{\mathcal P\mathcal P}-I)+Z,\quad Z_{xx}=0,\quad \sum_{x,y\in\mathcal P}|Z_{xy}|^2=o(X).}\tag{137}$$
事实上 $X\widehat D_*(h)=w_X(h)(I(h)-\rho1_{r\mid h})$。Parseval 给 $\sum_{h\in\mathbb Z}|\widehat\xi(h)-X\widehat D_*(h)|^2=o(X)$，包括 $|h|\ge X$。所有非对角位置的有符号差互异，且 $|h|<X$ 时其中非 r 倍数仅 $o(X)$ 个（§86），即得。对角必须单算。这也说明内部差和跨块差支撑不交的用途：任意多不交块之间的所有矩形只分摊这一次总误差。

例如取任意 $\asymp n$ 个起点，各取相邻两块 U,V，每块 q 点，$D_U(\theta)=\sum_{x\in U}e(x\theta)$。则在起点的 $L^1$ 下
$$q^{-2}\iint D_U(\phi-\theta)\overline{D_V(\phi-\theta)}d\xi(\theta)d\xi(\phi)
=q^{-2}\|H_{UV}\|_F^2=\tau^2 q^{-2}\|W_{UV}\|_F^2+o(1).$$
因为每个差至多使用 q 次，归一化分母 $\asymp nq^2$。这里完全没有 $u^2/q$ 对角项，但被积函数可以变号。下一步需计算这个交叉测试在 G 邻域内的值，检验远处的负交叉项是否相容。

## 92. 第 92 轮：连续交叉核与相邻多块的同时抵消 [已有严格数学证明]

固定 $m\ge2$，对 $\asymp n$ 个起点各取 m 个相邻 q 点块 $U_i$。设 $L=I,P,Q$ 如 §89，$B_i^L=v_{U_i}(\theta)^*L v_{U_i}(\phi)$，$A_{ij}=q^{-2}\|W_{U_iU_j}\|_F^2$，$\mathcal F$ 如 §89（连续频率，固定 $J\ge1$）。在起点的 $L^1$ 下，逐项有
$$\boxed{q^{-2}\iint_{\mathcal F} B_i^P\overline{B_j^P}\,d\xi d\xi
=1_{i=j}u^2/q-\rho\tau A_{ij}+o(1).}\tag{138}$$
尤其相邻异块必须在远处提供严格负的实交叉项（两个临界端点各取 $\lfloor q/4\rfloor$ 点，$w_X\ge1/2$）。这里没有声称每个频率对都为负。

**全积分。** 等于 $q^{-2}\|P H_{U_iU_j}P\|_F^2$。由 (137) 和每位置至多 q 次覆盖，误差矩阵除 q 后均方趋零。$PW_{U_iU_j}P$ 的逐项分块常数近似误差在投影前至多 $4/b$，因三角权延拓为零后仍为 $1/X$-Lipschitz。异块即得 $o(1)$；同块用 §86 的零对角迹估计，得 $u^2/q+o(1)$，其中 b 慢增使 $bu/q=o(1)$，且归一化误差均方根乘 $\sqrt b$ 仍趋零。

**近积分。** 连续版 (133) 为 $X\int s(\theta)s(\theta+\delta)d\theta=\rho\tau X^{-1}\sum_{r\mid h}w_X(h)^2e(h\delta)+o(1)$，在全圆一致，直接把 §87 的采样 Parseval 改为积分。右侧主项在距 G 为 D 处为 $O_r((1+XD)^{-2})$，用二次差分求和即可。任意长 $O_J(1/n)$ 的区间 T 和任意复向量 z 有
$$\int_T|z^*v_U(\delta)|^2d\delta\ll_J\|z\|^2/n.$$
将 T 分段后用平移的 $F_{\lfloor n/4\rfloor}/\lfloor n/4\rfloor$ 控制；步长下界使非对角系数恰为零。故在近处用 $B^I$ 时误差为 $o(1)Xq/(nq^2)=o(1)$；将主项扩至全圆的尾误差至多 $O(X\int_{D>J/n}(XD)^{-2}d\delta)=o(1)$。正交积分给 $\rho\tau A_{ij}$，少计的非 r 倍数差用 §91 的覆盖界消去。这里不要求两块总直径小于 X。

将 I 换为 P：固定 $\theta$ 对 $\phi$ 用上述区间估计，得近处 $|B_i^Q|^2$ 积分除 $q^2$ 至多 $O(\|s\|_\infty X/(nq^2))\operatorname{tr}(QH_{U_iU_i})$。迹的起点均值为 $O(q)$，由 (137)、$\operatorname{tr}(QW)\le q$ 与 b 的选法。故近 Q 平方为 $o(1)$，其余混合误差用 Cauchy。相减给 (138)。下一步检查整个远处 Gram 矩阵的半正定性对 u 的要求。

## 93. 第 93 轮：多块同时测试提高常数及其上限 [已有严格数学证明]

沿 §90 步长上限 cn 的正密度段，对满足 §91 条件的任意 s 有
$$\boxed{\liminf\frac{u^2}{X/n}\ \ge\ \frac{2\rho\tau}{3c}.}\tag{139}$$
即 (136) 的平方下界提高 $4/3$ 倍。特别 $M/n\ge\sigma$ 时可取极限 $c\downarrow1-\sigma$。

把 (138) 的块长换成 $l=q_c$，所有归一化 q 同换为 l，证明不变（$l\asymp q$，m 固定）。段内删去 $ml=o(n)$ 个尾起点。远处 Gram 矩阵半正定，取全一向量并除 m，对起点平均得
$$u^2/l\ge\frac{\rho\tau}{ml^2}\sum_{h=1-ml}^{ml-1}(ml-|h|)(1-|h|/l)_+^2+o(1)
=\rho\tau(2/3-1/(6m))+o(1).$$
这里每个秩距 h 的物理距离至多 $cn|h|$。先取下极限再让 m 增大，得 (139)。

**定量障碍。** 单独要求 (138) 右侧半正定，不管块数多大都无法给出 $u/\sqrt q\to\infty$。对任意不交等长 l 点块，由物理距离至少为秩距乘 $n/2$，每行 $\sum_j A_{ij}\le l^{-1}\sum_{h\in\mathbb Z}(1-|h|n/(2X))_+^2\le(4X/(3n)+1)/l$。用 $2|z_i z_j|\le |z_i|^2+|z_j|^2$，当 $u^2\ge\rho\tau(4X/(3n)+1)$，主项矩阵对全部这些测试同时半正定。此为必要条件的局限，未构造真实频谱。等间隔模型（违反严格递增）中步长 $X/l$ 的无限行和恰为 $2/3+1/(3l^2)$，有限 m 全一测试趋近此值。下一步不再增加相同的块对测试，改为保留频率对的一端，检查小峰每个高度层的约束。

## 94. 第 94 轮：保留一端的全段测试与小峰高度 [已有严格数学证明]

沿 §91，令 A 为一段 $N\asymp n$ 个连续前缀，$p_A$ 为其内部步长倒数和（随 n 变），$d\xi_g=Xg\,d\theta,\ u_g=X\int g$。对所有可测 $0\le g\le s$ 一致有
$$\boxed{r p_A X\int gs\ \le\ N u u_g/X+o(1),\qquad
X\int (s-h)_+^2=o(1),\quad h=\frac{Nu}{r p_A X}.}\tag{140}$$
第二式取 $g=(s-h)_+$。若内部步长至多 cn，可将 h 放大为 $h_c=\frac{N}{N-1}\frac{cnu}{rX}$。相比 (127) 用的是 s 自己的一次质量，且高度系数包含步长与子群阶数。下面的证明独立于 (138) 的多块极限。

**差频在 G 附近的集中。** 令 $D_A(\delta)=\sum_{x\in A}e(x\delta),\ L_Y=F_Y/Y$。对 $Y=X,X/2$ 和每个 $\alpha\in G$，
$$\int |D_A(\delta)|^2 L_Y(\delta-\alpha)d\delta=p_A+o(1).$$
展开为 $Y^{-1}\sum_{x,y\in A}w_Y(x-y)e((x-y)\alpha)$，非 r 倍数差只占 $o(X)$，故可去相位。对正秩距 $j\le2Y/n$ 用左端步长乘 j 代替实际和，三角权误差对起点求和至多 $j^2 n/Y$（步长单调，极差至多 n），再除 Y 并对 j 求和是 $O(Y/n^2)$；补齐尾端起点同阶。对每步 a，$2\sum_{j\ge1}w_Y(ja)=Y/a+O(1)$，连同对角误差为 $O(n/Y)$。

两尺度相减，$L_X(y)=L_{X/2}(y)\cos^2(\pi Xy/2)$，故对每个固定 $\epsilon>0$，上式中 $L_X$ 的质量集中在 $\|\delta-\alpha\|\le\epsilon/X$：在 $\epsilon\le X\|y\|\le R$ 远离偶整数时用差控制，非零偶整数的足够小邻域内 $L_X$ 一致小，而 $\int_{\|y\|\le1/n}|D_A(\alpha+y)|^2dy=O(1)$ 由 §92。区间 $R/X\le\|y\|\le1/n$ 用 $L_X\ll R^{-2}$，更远按 $1/n$ 区间分割求和为 $O(q^{-2})$。所以每个微弧上未加权的 $|D_A|^2$ 积分至少 $p_A-o(1)$。

**一端自由选择。** 对 $\delta=\alpha+y,\ |y|\le\epsilon/X$ 有 $X\int g(\theta)s(\theta+\delta)d\theta=X\int gs+O(\epsilon)+o(1)$，因 s 可在 $\sqrt X L^2$ 范数下换成 $D_*$，其非 r 倍数系数的相应平方和为 $o(1)$，次数小于 X。对 r 条微弧用上段及非负性，先固定 $\epsilon$ 再令其趋零，得到
$$X^{-1}\iint_{\rm 微弧}|v_A(\theta)^*v_A(\phi)|^2d\xi_g(\theta)d\xi(\phi)\ \ge\ r p_A X\int gs-O(\epsilon)-o(1).$$
微弧指 $\phi-\theta$ 的限制。此处上界也是 $O(1)$，由 Cauchy 与 §92。

**全段投影。** 把 A 等分为 $k=\lceil Nb/q\rceil$ 个非空小块，$Q$ 各块取均值，$P=I-Q$，$b\to\infty$ 充分慢使 $bu/q=o(1),\ \sqrt b\|Z\|_F/\sqrt X=o(1)$。记 $H=H_{AA}$，由 (137) 得 $\operatorname{tr}(QH)\le ku+\tau N+\sqrt k\|Z\|_F=O(n)$。故微弧内 Q 的平方积分除 X 由 §92 至多 $O(\|s\|_\infty/n)\int\|Qv_A\|^2d\xi_g=o(1)$。改成 P 仍保留下界。

记 $R=P(H-uI)P$。以每块首点代换两端所得分块常数矩阵被 P 消去，逐项误差 $O(1/b)$，且只有 $O(Nq)=O(X)$ 个位置可能非零（秩距 $O(q)$）。故 $\|R\|_F=o(\sqrt X)$，且 $|\operatorname{tr}R|=|\operatorname{tr}(Q(H-uI))|=O(n)$。令 $H_g=\int v_Av_A^*d\xi_g$，非对角由正差唯一性给 $\|H_g-u_gI\|_F^2\le X^2\int g^2=O(X)$。于是投影后全积分为
$$\operatorname{tr}(PHP H_g)\le u\operatorname{tr}H_g+u_g|\operatorname{tr}R|+\|R\|_F\|H_g-u_gI\|_F\le Nuu_g+o(X).$$
这里使用 $H_g\ge0$，误差与 g 无关。比较微弧得 (140)。下一步检验若 (139) 接近等号，高度限制是否与 §87 非平坦的邻移轮廓矛盾。

## 95. 第 95 轮：三个相邻频率点排除一次质量的近等号 [已有严格数学证明]

沿 §91、§94，仍用 $F(v)=\int_{-1}^1(1-|y|)^2 e(vy/2)dy$，置
$$\kappa=2F(2/3)-F(4/3)=\frac{63}{4\pi^2}-\frac{459\sqrt3}{32\pi^3}>0.794.$$
最后一个不等式只需 $3.1415<\pi<3.1416,\ \sqrt3<1.7321$。则对 §90 的 c，
$$\boxed{\liminf\frac{u^2}{X/n}\ge\kappa\frac{\rho\tau}{c}.}\tag{141}$$
特别可取 $c\downarrow1-\sigma$。这将 (139) 的 $2/3$ 进一步提高；没有优化常数。

**证明。** 令 $f=\min(s,h)$，其中 h 如 (140)。由 (140) 与 Cauchy，$A_f(y)=X\int f(\theta) f(\theta+y)d\theta$ 与 $A_s(y)$ 一致相差 $o(1)$。由 §92 连续版自相关对每个固定实数 v 有 $A_f(v/(2X))=p\tau F(v)+o(1)$。对 $0\le x,y,z\le h$ 有
$$xy+yz-xz\le hy.$$
若 $x+z\le h$ 直接成立，否则用 $y\le h$ 及 $(h-x)(h-z)\ge0$。将三点取为 $f(\theta-d'),f(\theta),f(\theta+d')$，积分得
$$2A_f(d')-A_f(2d')\le h X\int f\le hu=Nu^2/(rp_A X).$$
取 $d'=1/(3X)$，并用 $p_A\ge(N-1)/(cn)$ 即得。特别无需把二范数截断误差当成一次误差。取 $d'=0$ 只恢复 (139)。

### 全局数学审计 19（第 91–95 轮）

1. **支撑与归一化。** (137) 用连续整数系数，全列非对角只有一次 $o(X)$ 误差，不能在 $2X$ 格上对跨块矩形照搬。连续 s 相对 §86 的格权去掉 $1/2$，自相关在零点的极限为 $2p\tau/3$。(138) 的非对角等于两块相位内积之积的积分，未取绝对值；仅合并成 Gram 二次型后才非负。近 Q 估计只需一个 $\|s\|_\infty$。各次投影先令 b 足够慢，m 固定，未将逐项误差对增长 m 求和。
2. **独立复算。** (140) 取 $g=s$，代入 $X\int s^2\to2p\tau/3$，独立恢复 (139)。对 $Y=X/2$ 非倍数差由大尺度继承。长段 A 中投影秩损失为 $O(nb/q)$ 而非 b；迹误差项 $\sqrt{nb/q}\,o(\sqrt X)$ 只有慢选 b 后才能记为 $o(n)$。§95 截断后自相关仍有相同极限，积分 $X\int f$ 只用上界 u。全程未使用 §44 的外部定理。
3. **反例与推理上限。** §91 展示实际合法列的折叠反例，§93 给半正定测试的行和上限。再单验 (140) 与平移轮廓：取 $r=1,n=q^4,X=q^5$（q 为二的幂），$K=3q$，$b_i=(4K^2i+i^2)/(16K^3)$，$0\le i<K$。人工函数 $s=\sqrt{p\tau/K}\sum_i L_X(\theta-b_i)$ 有 $u=\sqrt{p\tau K}$，且 $\sup s\le(1+o(1))\sqrt{p\tau/K}$，因最近点外每项 $O((K/X)^2)$。故 $s\le u/(2q)\le h$ 对所有 §94 的 A 成立。其自相关也满足 §92 所给全圆轮廓：对角项恰为 $p\tau X^{-1}\sum_h w_X(h)^2e(h\delta)$；非零有序中心差互异（先恢复指标差，再恢复指标和），圆周间距至少 $1/(16K^3)$。每个差对应的自相关核为 $O((1+X\|\delta-(b_j-b_i)\|)^{-2})$ 乘 $p\tau/K$，按距离排序求和为 $O(1/K)$。此例可做对称化：取中心 $\pm(1/8+b_i/2)$，K 换为 $2K$ 作归一化；非零差重数至多常数，因和也按指标和及平方和恢复无序对。未给出真实零一差值系数或 (137)，不能反驳原题。
4. **原题及下一步。** (141) 仍容许 $\sqrt q\lesssim u=o(q)$，也没有从 §19 导出碰撞。高度与自相关两项可同时成立，继续只优化常数不足以排除 (F)。下一步改查 (137) 之外的系数：在全部未占用差及已占用差上，$\widehat\xi(h)$ 分别逼近 $-\rho w_X(h)$（r 倍数）和 $\tau w_X(h)$；用这两类一起检验人工峰族及其平移组合。仍须另证固定对角质量怎样迫使实际窗口冲突。

**复核记录（§91–95）。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（Lean 4.33.0，`d8b18978322de05a8f3dba51ef03cf5461676c17`）通过 95 条有限引理及 95 项逐名 `#print axioms`，新增 `differenceBudget, gramRow, halfKernelLoss, heightExcess, threeHeights, threeCorrelation` 均为 `[propext, Classical.choice, Quot.sound]`，旧引理只用其中的子集。`threeCorrelation` 证明有限集合上保持集合的置换的三点自相关不等式；未形式化连续谱、渐近极限或原题。`git diff --check` 通过，另查未跟踪研究文件无行尾空白和证明占位符。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 全套通过。`adjacent_grams` 验证 255 个起点、2095 个交叉矩形、144 次两尺度积分；`folding_examples` 重现 $(158,-98),(277,-235)$；`clipped_correlations` 精确检查 24576 个有限移位以及有理下界 0.79444705。`artificial_pulses` 初次误用 $6/K$ 作有限误差上界，$q=4$ 时非对称模型实际误差约 $0.551>0.5$（此测试归一化 $p\tau=1$）。修正：若分母为 D、非零差重数至多 B，二阶差分总变差至多 $8/X$，故自相关核至多 $\min(1,1/(8X^2\|y\|^2))$，除最近点外第 j 个不同差距至少 $j/(2D)$。有限上界用 $B(1+(D/X)^2)/K$，K 为实际点数。另增 $X\ge D$ 的检查。$q=4,8$ 时原尺度两模型误差为 $(0.550907,0.580367),(0.132253,0.247515)$，增大尺度后为 $(0.057100,0.061735),(0.028600,0.031067)$。这些为浮点有限恒等式及界的检验，未验证 (F)。

## 96. 第 96 轮：整数移位组合排除审计 19 的人工谱 [已有严格数学证明]

对 §91 的 s 记 $d\nu_s=Xs^2d\theta$，$m_*=2p\tau/3$。取整数 $z_i,k_i$，$r\mid k_i$，$\sum z_i=1$，令 $L=\sum|z_i|,\ H=\max|k_i|\le X$，$P(\theta)=\sum z_i e(k_i\theta)$。则
$$\boxed{\int |P|^2d\nu_s\ge m_*-O_r(L^2 H/X)-o(1)(1+\|P\|_\infty^2).}\tag{142}$$
误差中的趋零量与组合无关。特别对 $\nu_s$ 或 $\nu_*=XD_*^2d\theta$，L 有界、$H=o(X)$ 时右端均为 $m_*-o(1)$。

**证明。** 置 $J(h)=I(h)1_{r\mid h}$，$g(h)=1_{r\mid h}$。由 §86、§91，$D_*$ 和 s 都与 $X^{-1}\sum_h w_X(h)(J(h)-\rho g(h)) e(h\theta)$ 在 $\sqrt X L^2$ 范数下相差 $o(1)$，故平方测度的替换误差为 $o(1)\|P\|_\infty^2$。乘 P 后将 $w_X(h-k_i)$ 换成 $w_X(h)$，系数去掉 $1/X$ 后误差至多 $LH/X$，仅 $|h|\le2X$ 可能出现；平方和除 X 代价 $O(L^2H/X)$。令 $B_h=\sum z_i J(h-k_i)$。对 r 倍数 h，$B_h$ 是整数，故
$$ (B_h-\rho)^2\ge(1-2\rho)B_h+\rho^2.$$
其余 h 全零。对线性项再次平移权，$X^{-1}\sum w_X(h)^2 B_h=X^{-1}\sum w_X(h)^2 J(h)+O(LH/X)=2p/3+o(1)+O(LH/X)$；常数项由黎曼和趋于 $2\rho^2/(3r)$。合并给 (142)。只有两值系数及其密度进入，未用窗口相互独立。

**排除实例。** 取 $r=1,P=1-e(\theta)+e(2\theta)$，则 $|P|^2-1=-4\cos(2\pi\theta)(1-\cos(2\pi\theta))$。§95 的对称模型中，$\nu_s$ 在弱极限下为 $m_*$ 乘两个等权区间 $\pm[1/8,1/4]$ 上的均匀概率测度。确实非对角交乘积分为 $o(1)$（审计 19 的自相关在零点），对角 $XL_X^2$ 为质量趋于 $2/3$ 的近似恒等核，中心的经验分布由黎曼和得出。故上式积分严格为负，与 (142) 矛盾。未对称模型的 $[0,1/4]$ 同样违反。这个反例只针对高度与轮廓两条件。下一步检验能否把人工中心扩散至全圆，同时满足所有固定长度的整数移位测试；特别要区分固定移位与增长移位。

## 97. 第 97 轮：扩散中心可通过所有短整数测试 [松弛模型反例]

在审计 19 的 $r=1,n=q^4,X=q^5$ 下，取 $K=6q$ 个中心，为 $K/2$ 个独立圆周均匀点及其负点。仍令 $s=\sqrt{p\tau/K}\sum_i L_X(\theta-b_i)$。存在确定选择，同时满足 (140)、§92 的自相关轮廓，以及
$$\boxed{\int |P|^2d\nu_s\ge m_*-o(1)\qquad\bigg(\sum|z_i|=o(\sqrt{K/\log X})\bigg)}\tag{143}$$
对 §96 的整数组合无移位范围限制。这里 $\sum z_i=1$ 仍保留。

**分离与均匀。** 以概率 $1-o(1)$，所有形式不同的中心差（含零）圆周间距至少 $q^{1/2}/X$：至多 $K^4$ 次比较，每个非零整数线性形式模 1 均匀。非零差的形式重数至多 2。另以概率 $1-o(1)$ 对 $1\le|k|<2X$ 同时有 $|K^{-1}\sum_i e(k b_i)|\ll\sqrt{\log X/K}$。事实上对独立的 $K/2$ 个余弦，凸性给每项指数矩至多 $\cosh t\le\exp(t^2/2)$，用指数 Markov 和并集界。故可兼取。由 §95 的核排序估计，$\sup s\le(1+o(1))\sqrt{p\tau/K}$，自相关的异指标总贡献一致 $O(1/K)$。这也控制 $\nu_s$ 异指标部分的总质量（取零移位）。同指标部分是 $XL_X^2$ 的 K 个等权平移乘 $p\tau$，故 $\widehat\nu_s(0)=m_*+o(1)$ 且所有非零系数一致 $O(\sqrt{\log X/K})$。先合并重复移位，记剩余系数为整数 $z'_i$。因 $\sum|z'_i|\le\sum |z'_i|^2$，展开积分得下界 $(m_*-o(1))\sum|z'_i|^2$，给出 (143)。

**局限。** 短整数测试仍只看二阶相关。下一步直接在差值 h 上用非负 s 的三、四阶矩检验两值性。§17 已有某些平移格上的四阶缺口，需要查连续小峰以及局部差值分布，不能再用二范数近似直接换四阶矩。

## 98. 第 98 轮：负三阶矩迫使局部四阶矩发散 [已有严格数学证明]

沿 §91，可先将 s 换成偶部，保留全部条件与 u。下文 s 偶。置 $Z_j=\widehat\xi(rj)\in\mathbb R,\ w_j=w_X(rj),\ \lambda_j=w_j(I(rj)-\rho)$。固定 $0<\beta\le1$，$Y=\lfloor\beta X/r\rfloor$，令 $\mathbb E_Y$ 为 j 上概率权 $w_Y(j)/Y$，$e_Y^2=\mathbb E_Y|Z-\lambda|^2=o(1)$（§91 的全整数 Parseval）。若 $\rho>1/2$，则
$$\boxed{\mathbb E_Y |Z|^4\gg_{\rho,\beta} e_Y^{-2}.}\tag{144}$$
这在该参数区将 §17 的四阶固定缺口提升为发散，所用对象为连续小峰本身，在每个固定比例的短差段上成立。

**证明。** 写 $V=\rho(1-\rho)$。差值密度与 §86 非倍数删除给
$$\mathbb E_Y\lambda^3\to V(1-2\rho)\int_{-1}^1(1-|t|)(1-\beta|t|)^3dt.$$
具体地，对任意固定 $0<a\le1$，$[1,aX]$ 的占用数为 $apX+o(X)$，其中非 r 倍数为 $o(X)$，故在 j 上的占用弱密度为 $rp$；将零一函数的立方按两值分别计即可。另一方面 $\mathbb E_Y Z^3=\iiint L_Y(r(\theta+\phi+\psi))d\xi^3\ge0$。因 $|\lambda|\le1$，三次方差的绝对期望至多 $2e_Y(1+(\mathbb E_Y Z^4)^{1/2})$。极限严格负时得到 (144)。$\rho\le1/2$ 时符号不再矛盾，下一步用非负平滑与 §17 的路径引理将四阶缺口转到全部局部差值段。

## 99. 第 99 轮：任意小峰近似的局部六阶矩必须发散 [已有严格数学证明]

用 §98 的偶 s，允许所有 $0<\rho<1$。对每个固定 $0<\beta\le1$，以及下述允许缩小的 Y，均有
$$\boxed{\mathbb E_Y|Z-\lambda|^4\gg_\rho1,\qquad \mathbb E_Y |Z|^6\gg_\rho e_Y^{-2}.}\tag{145}$$
精确范围：$Y\to\infty,\ rY\le X,\ X\|s\|_\infty=o(Y),\ e_Y=o(1)$。固定比例时自动满足；例如只要 $Y$ 大于 $X\|s\|_\infty+\sum_{j\in\mathbb Z}|Z_j-\lambda_j|^2$ 一个趋于无穷的倍数且 $rY\le X$ 即可。这里以零为中心，未断言可任意平移。

**把非负性与两值条件同时搬到有限群。** 令 $l=\lfloor Y/2\rfloor$，$\mu$ 为 $\xi$ 经 $\theta\mapsto r\theta$ 的推前。循环群 $\mathbb Z/(2l)$ 上取
$$a_i=(F_l*\mu)(i/(2l))/(2l),\quad b_i=(F_l*F_{X/r})(i/(2l))/(2l),\quad f=a+\rho b.$$
实数阶 $F_T$ 表示乘子 $(1-|j|/T)_+$，是相邻整数阶 Fejér 核的凸组合（按 $1/T$ 插值）。星号此处为圆周卷积，三向量全非负。$\sum b_i=1$，$\|a\|_\infty\le X\|s\|_\infty/(2l)=o(1)$，因为整数倍映射保持圆周均匀测度。无折叠 DFT 给 $\widehat a_j=w_l(j)Z_j,\ \widehat b_j=w_l(j)w_j$。记 $d_j=w_l(j)w_j I(rj)$，$E_j=\widehat f_j-d_j=w_l(j)(Z_j-\lambda_j)$。以下 $\mathbb E$ 是 $-l\le j<l$ 的均匀均值，$\mathbb E|E|^2\ll e_Y^2$。

于是 $\|f\|_2\le1+o(1)$，而 $\|a\|_2^2=\mathbb E w_l^2\lambda^2+o(1)\gg_\rho1$。后者只需 $|j|\le l/2$ 上 $|I(rj)-\rho|\ge\min(\rho,1-\rho)$，甚至不需要局部密度。因此对固定小 $t_0>0$，$f\ge t_0$ 所在处 $b\ge t_0/(2\rho)$，点数有界，至多损失 $o(1)$ 的 a 平方和。应用 §17 式 (24)，在计数卷积下 $\|f*f-b*f\|_2\gg_\rho1$。而 $d^2=\widehat b d$，$|2d-\widehat b|\le1$，故
$$\|f*f-b*f\|_2\le(\mathbb E |E|^2)^{1/2}+(\mathbb E |E|^4)^{1/2}.$$
在 $|j|<l$ 上 $w_Y\ge1/2$，故第一结论成立。由 $\mathbb E_Y|Z-\lambda|^4\le e_Y(\mathbb E_Y|Z-\lambda|^6)^{1/2}$ 及 $|\lambda|\le1$ 得第二式。

**范围再核对。** 证明没有用 $[1,rY]$ 的非倍数条件，也没有用 $n=o(Y)$；故 (145) 只需 $Y\to\infty,\ rY\le X,\ X\|s\|_\infty=o(Y),\ e_Y=o(1)$。与 §17 不同，结论对每个这样的连续近似均成立，无需选正比例格平移。下一步换算成中心六元组，检验 §97 的随机峰。

## 100. 第 100 轮：折叠小峰的三重和能量与随机中心障碍 [已有严格数学证明]

在 §99 范围，令 $a_i=\mu([i/Y,(i+1)/Y))$，$i\in\mathbb Z/Y$，用计数卷积。则
$$\boxed{\sum_i(a*a*a)_i^2\asymp\mathbb E_Y |Z|^6\gg_\rho e_Y^{-2}.}\tag{146}$$
这是对正权重三重和的要求。只用一次分格；没有假设平移后的小峰仍有与全谱相同的系数。

**证明。** 令 $\gamma=\mu*\mu*\mu$ 为圆上的正测度，$c_i$ 为同样格的 $\gamma$ 质量。§2 的 Fejér 双积分给 $\sum c_i^2\asymp Q_Y(\gamma)/Y=\mathbb E_Y |Z|^6$。写 $b=a*a*a$，按三个小数部分相加的进位将 $b_i$ 分到 $c_i,c_{i+1},c_{i+2}$。于是 $c_i\le b_i+b_{i-1}+b_{i-2}$，$b_i\le c_i+c_{i+1}+c_{i+2}$。平方求和两方向各损失至多 9。结合 (145) 即得。

**排除一批通过 (143) 的模型。** 取 §97 的独立对称中心，$Y=X$。此时 $Z_j=w_X(j)\sqrt{p\tau/K}\sum_{i=1}^K e(-jb_i)$。任意 $j\ne0$ 的六阶矩对随机中心取期望为 $O(1)$：展开后每个独立指标的带符号重数必须为零，故至多三个独立指标，至多 $O(K^3)$ 个有序选择。零项的加权贡献为 $(p\tau K)^3/X=o(1)$。所以 $\mathbb E_Y|Z|^6$ 对中心的期望有绝对上界，Markov 给至少一半选择使它有界，能同时满足 §97 两个高概率事件。于是可取一族满足 (140)、(143) 和邻移轮廓的对称人工谱，六阶矩一致有界。对该族，任何零一 I 的 $\mathbb E_X|Z-\lambda|^2$ 都有正下限，否则沿反证子列用 §99 的有限群证明矛盾（只用 $X\|s\|_\infty=o(X)$、两值性和均方逼近）。无须假设 I 已来自合法列。

### 全局数学审计 20（第 96–100 轮）

1. **两个自相关。** (142) 用的是平方谱的傅里叶系数，而 §92 用小峰函数与其平移的乘积积分。§97 的随机族让前者非零项一致趋零，后者仍有固定非零轮廓。形式不同的差由整数线性形式定义，$b_i-(-b_j)=b_j-(-b_i)$ 仅算一个形式；未声称对称族为有序差单射。短整数测试的结论使用合并后的整数系数，若允许任意实系数便不能用 $\ell^1\le\ell^2{}^2$。
2. **高阶矩独立复算。** (144) 用连续非负权在圆上的三重卷积与 $L_Y\ge0$，取偶部使 Z 为实。极限为 $\rho(1-\rho)(1-2\rho)$ 乘三角权积分；$\rho=1/2$ 时不能推出四阶发散。(145) 只由 $2l$ 格非负平滑后的有限 (24) 推出，未把 $o(1)$ 二阶误差直接提升至高阶。格上 $1/(2l)$ 同时用于 a、b，DFT 不再乘 2。复查 (24) 的路径删减只需非负输入、$\|b\|_1\le2$、$\|f\|_2\le2$，不需原 §9 的随机格平移。以上均未调用 §44 外部定理。
3. **主动检查零项。** (146) 的随机中心对照采用 $K^3=o(X)$，不能直接推广到所有尺度。实际 $j=0$ 本身贡献 $u^6/Y$，可能足以提供整个下界；等价地均匀格质量即有 $\sum b_i^2\ge u^6/Y$。$u^6 e_Y^2=o(Y)$ 是 (146) 给出超出均匀部分的发散量的充分条件。特别取 $q^6=o(X)$ 和固定比例 Y，由 $u=o(q)$ 可排除零项独占，但没有其余差值的足够上界。
4. **首个缺口。** 尚无真实窗口对三重和能量的反向界。§17、§99 均允许罕见差值提供大矩；下一步改查这些差值能在哪些位置出现，利用 $a_1\ge n/2$ 的空缺及真实步长的唯一性，先尝试把 (146) 的大矩移出整个 $|rj|<n/2$，而非只去掉零。仍未排除整段 (F)，也没有 §19 到碰撞的证明、正密度无限构造或原题 Lean 证明。

**复核记录（§96–100）。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（Lean 4.33.0，`d8b18978322de05a8f3dba51ef03cf5461676c17`）退出码 0，`theorems 101 reports 101 mismatch set()`。新增 `integerShiftCost, signedShiftFilter, binarySkew, smoothedResidual, fourthToSixth, tripleCarry` 的 `#print axioms` 均为 `[propext, Classical.choice, Quot.sound]`，其余用这三者的子集。`fourthToSixth` 验证任意非负有限权的四阶矩平方不超过二阶与六阶矩乘积。没有形式化傅里叶分析、随机选择、全部路径引理、(142)–(146) 的渐近陈述及原命题 `Erdos357.erdos_357.parts.i`。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 全套通过，新增输出 `integer filters 10752 folded triples, residuals (131072, 96) balanced sextuples [400, 5120, 50560, 446720]`。分别为有理数测试、分格进位与直接 Fejér 积分对照、平滑后的卷积残差、$K=4,8,16,32$ 的独立符号重数平衡六元组计数。模拟采用有限原子，未用实验代替三重和能量的渐近下界。`git diff --check` 通过，另查三个未跟踪研究文件的行尾空白和证明占位符。

## 101. 第 101 轮：短差空缺内的精确平方和预算 [已有严格数学证明]

取 §91 的原截断，或任意 $0\le s\le E$，$d\xi=Xs\,d\theta,\ u=\xi(\mathbb T)$。写 $Z_j=\widehat\xi(rj)$。对任意有限整数集 B，若 $I(r(j-k))=0$ 对所有 $j,k\in B$ 成立，则
$$\sum_{j\in B}|Z_j|^2\le Mu.\tag{147}$$
事实上在 $XE\,d\theta$ 下，$e(rj\theta)/\sqrt M$ 构成正交规范系；$s/E$（零处取零）平方范数至多 u，故由 Bessel 即得。只要 $r\operatorname{diam} B<a_1$ 就适用，包括不从零开始的短带。取 $B=\{j:0\le rj<a_1\}$ 并反射，扣掉重复零点，对 $k\ge1$ 得
$$\sum_{|rj|<a_1}|Z_j|^{2k}\le (2Mu-u^2)u^{2k-2}.\tag{148}$$
还可将 $Mu$ 换成 $X M\int s^2/E$。此处 $I(0)=0$，对角来自 M；未将 (147) 用到仅有二范数逼近而不受 E 支配的一般 s。

因此 $Y\asymp X$ 时空缺内的加权六阶矩为 $O(u^5/q)$，四阶矩为 $O(u^3/q)$。若前者为 $o(e_Y^{-2})$ 即可用 (145) 扣除；但 (141) 允许甚至要求 $u\gg\sqrt q$，而 $e_Y$ 无已证的相应速度。下一步检查 (148) 的幂次能否在 $s\le E$ 下达到，且扣除 $j=0$ 后仍成立。

## 102. 第 102 轮：在真实 E 下，非零空缺项可达到 (148) 的量级 [已有严格数学证明、条件性障碍]

在 §1 的尺度上，固定 r，取正整数 $m\to\infty,\ m=o(q)$（本节 m 为辅助参数），$l=\lfloor n/(8rm)\rfloor$。定义偶权
$$g(\theta)=L_l(rm\theta)=F_l(rm\theta)/l,\quad b=Eg,\qquad 0\le b\le E.$$
记 $B_j=X\widehat b(rj)$。因 $rm(l-1)<n/8$，乘积展开在 $|rj|<3n/8$ 内看不到非对角，故
$$B_j=\frac M l 1_{m\mid j}w_l(j/m),\qquad U=B_0=M/l\asymp_r m.\tag{149}$$
于是对 $Y\asymp X$、固定整数 $k\ge1$，仅取 $j=mh,\ 1\le h\le l/2$ 就有 $\mathbb E_Y 1_{0<|rj|<n/2}|B_j|^{2k}\gg U^{2k-1}/q$，与 (148) 同阶。外部 $|rj|\ge n/2$ 则 $|B_j|\le1$，因为非对角系数上界 1，g 的系数非负且和为 1。这里未要求 (F)。

**保持 §91 的所有近似要求。** 若 (F) 成立，取原截断 s，选 $u=o(m),\ m=o(q)$。用 $g_t=(L_l(rm\theta-t)+L_l(rm\theta+t))/2$ 代替 g，(149) 多乘 $\cos(2\pi ht)$。对均匀 t，$X\int C^2 g_t^2$ 的期望至多 $1/l$。同时 $1\le h\le l/2$ 中 $|\cos(2\pi ht)|\ge1/2$ 的个数期望为 $2\lfloor l/2\rfloor/3$，故可以同时保证至少三分之一命中且 $X\int C^2g_t^2\le 4/l$（Markov）。取 $b=Eg_t$，则 $X\int b^2\ll Xd^2/l+1/l\ll m/q=o(1)$。令
$$s'=\max(s,\min(b,m^{-1/2})).$$
它受 E 支配、偶、上确界趋零，与 s 的 $\sqrt X L^2$ 距离趋零。又 $X\int|s'-b|\le u+\sqrt m\, X\int b^2=o(m)$。故 $u'\sim U$，命中的 j 上 $|X\widehat{s'}(rj)|\ge U/4-o(m)$，非零空缺的矩达到 (148) 量级。特别 $m\gg\sqrt q$ 时，仅这些项就给 $e_Y'^2\gg m/q$（目标有界），六阶矩乘 $e_Y'^2\gg m^6/q^2\to\infty$，其中 $e_Y'$ 是 §98 对 $s'$ 的误差。故即使保留 §91 的逼近和 $s'\le E$，也不能对所有近似直接扣去该区间。没有证明特定阈值截断也有此现象，亦未排除外部独立发散。下一步换用真实前缀的多组平移，把 (147) 的正交性同已占用差的矩阵关系合用。

## 103. 第 103 轮：任意稀疏移位列的有向选段算子 [已有严格数学证明]

在 §49、§91 的假设下取原截断 s，令 $\omega=u/q=o(1)$，由 (141) 有 $1/q\ll\omega$。用 §52 的任意 $J_n=o(n/T)$ 段划分和选择 B。固定 $D'\subset[0,1]$ 为区间，$b(y)=1_{y/X\in D'}(I_B(y)-rp_B1_{r\mid y})$。对任意有限整数集 $\Lambda$，$H=|\Lambda|>0$，定义 $A_\Lambda(h,k)=b(h+k)$，$h\in\mathbb Z,k\in\Lambda$。则
$$\boxed{n\omega=o(H)\quad\Longrightarrow\quad \|A_\Lambda\|_{2\to2}=o(\sqrt{HX}).}\tag{150}$$
与 (117) 的短带结果取并。这里没有带宽、直径或 $T^2=O(H)$ 限制，但需 (F) 和上述一次质量范围。对每个固定 $\epsilon>0$，可取 $C_\epsilon$ 使 $H\ge C_\epsilon n\omega$ 时范数至多 $\epsilon\sqrt{HX}$（充分大的 n）。

**真实差支撑与算子。** 记 $P=\sum_{k\in\Lambda}v_k e(k\theta),\ \sum|v_k|^2=1$。同 (147) 的展开，允许平移差为占用值时，用正差唯一性得 $X\int E|P|^2\le M+H$。置 $s_0=\min(s,2\omega)$，由 (140) 取全段且步长至多 n，$X\int|D_*-s_0|^2=o(1)$。故
$$X\int |D_* P|^2\ll\omega(n+H)+o(H),$$
因为 $s_0^2\le2\omega E$，且 $|P|^2\le H$。对 $D_B=C_B-C_B^0$ 同样成立：G 的固定 $R/X$ 邻域内由 §52 一致轮廓，平方积分乘 X 为 $o_R(1)$；外部 $|C_B|\le |C|+|C_{\rm cut}|+(M+J_n)/X$（§75）。跨切口项总平方积分乘 X 为 $o(1)$，两个模型尾为 $O_r(R^{-3})$，常数背景代价为 $O(n/q)$，先令 n 后令 R 趋于无穷。注意此处常数背景按 $\int|P|^2=1$ 付费。

用 §52 的光滑内部近似，乘子 $g/w$ 的核有一致有界一范数，平移 P 只改变系数相位，故 Minkowski 保留上界（常数可依赖 g）。恢复硬区间边界厚度 $\delta X$ 只付 $O((\delta X+1)H)$ 的矩阵 Frobenius 平方。Parseval 如 §75，先固定 $\delta$ 再选 H，给出 (150) 和定量版本。进而 (82) 可在任意这样的 $\Lambda$ 上取均方；固定误差以上的移位个数 $O_\epsilon(n\omega)$，因取这些移位作列，以输入 $1_D(h/X)I_A(h)$ 测试，模型交区间由 §52 一致计数。此处对输入的二范数只需 $O(\sqrt X)$。这是对 §85 全列三角权短移位结果的有向、选段、任意输入扩展。

**局限。** 不能把每个起点自己的移位集合代入同一个算子。下一步改用许多真实块的平移矩阵，考察异常移位能否在不同块重复出现。

## 104. 第 104 轮：各块独立平移，重复计数由零平移控制 [已有严格数学证明]

取不交的真实前缀点组 U，各组大小相同为 l，组数 B，$N=Bl$。只需全部有符号非零差互异。任意有限整数集 $\Lambda$ 大小 H，每组自选整数 $t_U$。对整数 y 记
$$R_t(y)=\#\{(U,x,z,k):x,z\in U,\ k\in\Lambda,\ y=x-z+t_U+k\}.$$
则有有限估计
$$\boxed{\|R_t\|_{\ell^2}\le\|R_0\|_{\ell^2}\le H\sqrt{Bl(l-1)}+N\sqrt H.}\tag{151}$$
第一步由 Parseval：$R_t$ 的三角多项式是 $\sum_{k\in\Lambda} e(k\theta)$ 乘 $\sum_U e(t_U\theta)|\sum_{x\in U}e(x\theta)|^2$，后因子取模不超过零平移。第二步将 $R_0$ 分成 H 个平移的零一非对角差表与 $N1_\Lambda$。被计数的点组可以完全分离，差值表在整数上，不模 X。若只留非对角或每组每列再任意删点，仍由正性受同一上界控制；不能先删对角就照搬第一步。

**更一般的端点。** 每组另给 l 点组 $V_U$，其组内有符号非零差在所有组上单射，不要求与原差表互异。改取 $x\in U,z\in V_U$ 也满足 (151) 最右上界：第二因子由 Cauchy 受两套零平移平方和的几何平均控制，积分再用 Cauchy。故允许将整批真实块用任意置换重配。对 $l\asymp q,\ N\asymp n$，$H\gtrsim n/q$，任何 $\sum_y |e_y|^2=o(X)$ 的误差表都满足
$$\sum_{U,x,z,k}|e_{x-z+t_U+k}|=o(XH),\tag{152}$$
由 Cauchy 直接得到。这里 $e_y$ 为误差数组，区别于 §98 的标量。若计入对角，第二项量级不可直接删去，例如 $t_U=0$ 时对角自身就有此范数。下一步将 (152) 用在可依赖块的移位矩阵上，需要同时控制相位测试项。

## 105. 第 105 轮：可重配端点、逐块自选移位原点的矩阵估计 [已有严格数学证明]

假设 §49 的 (F)，取 §103 的 $\omega=u/q$。令 $l\asymp q,\ Bl\asymp n$，两套整数点组 $U_i,V_i$（$1\le i\le B$），每组 l 点。每一套内的所有组内有符号非零差全局互异；两套之间不要求互异。特别可用真实前缀的两种任意分组和任意重配。令整数 $t_i$ 任意，$\Lambda$ 为任意 H 元整数集，$n\omega=o(H)$。记
$$b(y)=w_X(y)(I(y)-\rho1_{r\mid y}),\quad A_{ik}=(b(x-z+t_i+k))_{x\in U_i,z\in V_i}.$$
则一致有
$$\boxed{\frac1{BH}\sum_{i=1}^B\sum_{k\in\Lambda}\frac{\|A_{ik}\|_{\rm op}}{l}=o(1).}\tag{153}$$
可将 $w_X(y)$ 换成任意固定区间 $D\subset[-1,1]$ 的指示 $1_D(y/X)$。范数平方均值也趋零（归一化后至多 1）。相对 (81)，移位原点可随组变化、两端可来自不同组、不要求块是短连续段；相对 (150)，允许每组每个移位独立选择左右测试向量。

**一、先控制同组未移位矩阵。** 取 $d\zeta=Xs_0\,d\theta$ 如 §103，$Z(y)=\widehat\zeta(y)$，则 $0\le s_0\le 2\omega,\ Z(0)\le u=o(l),\ \sum|Z-b|^2=o(X)$。对每组 U 令 $G_U=(Z(x-x'))/l$，$D_U=(b(x-x'))/l$。前者半正定。由组内单射及 $Bl^2\asymp X$，$\mathbb E_i\|G_U-D_U\|_{\rm op}^2=o(1)$（对角只付 $(u+1)^2/l^2$），V 同理。舍去 $o(B)$ 组，使两误差均一致 $o(1)$，此时 $\|G_U\|_{\rm op}\le 2$。舍去的组对 (153) 用 b 的平凡界。

固定 $0<\delta<1$。保留 $D_U$ 的特征值绝对值至少 $\delta$ 的空间，投影为 $Q_U$。因 $\|D_U\|_F\le1$，维数至多 $\delta^{-2}$，每个保留的单位特征向量 a 满足 $\|a\|_\infty\le1/(\delta\sqrt l)$（逐行 Cauchy）。相应的 $G_U$ 在补空间压缩的算子范数至多 $\delta+o(1)$。令 $T_{ik}=(Z(x-z+t_i+k))/l$。用非负测度 $\zeta$ 下的 Cauchy，
$$|a^*T_{ik}c|\le(a^*G_Ua)^{1/2}(c^*G_Vc)^{1/2}.$$
所以 $\|T_{ik}-Q_UT_{ik}Q_V\|_{\rm op}\ll\sqrt\delta+o(1)$，所有 i（保留者）、k 一致。

**二、对保留方向作独立相位测试。** 每个保留组任选一对保留特征向量 $a_i,c_i$，在缺少该方向时用零。令 $P_i=\sum_{k\in\Lambda}\epsilon_{ik} e(-(t_i+k)\theta)$，$|\epsilon_{ik}|\le1$，选相位把 $a_i^*T_{ik}c_i$ 的模相加。写 $C_i(\theta)=\sum_{z\in V_i}c_i(z)e(z\theta)$。再用 Cauchy 给
$$\left(\mathbb E_i\sum_k |a_i^*T_{ik}c_i|\right)^2\le\frac{4X\omega}{l}\,\mathbb E_i\int |C_iP_i|^2\ll_\delta\frac{X\omega}{l}\left(H+\frac{H^2}{Bl}\right).\tag{154}$$
最后一步：$k=k'$ 给至多 H；每个有序 $k\ne k'$，等式 $z-z'=k-k'$ 在全部 V 组上至多一解，权至多 $1/(\delta^2 l)$。由于 $t_i$ 在同组内相消，右端与它无关。除以 $H^2$ 得 $O_\delta(n\omega/H+\omega)=o(1)$。对至多 $\delta^{-4}$ 对方向分别相加，再让 $\delta\downarrow0$。

**三、恢复占用矩阵。** (152) 只控制绝对一次和。不能把它当成 Frobenius 平方和。先测试任意左右向量 $|v_x|,|w_z|\le 1/\sqrt l$，则归一化双线性型的替换误差至多 $l^{-2}\sum_{x,z}|Z-b|(x-z+t_i+k)$，平均为 $o(1)$。所以对 $A_{ik}/l$ 的这类测试取上确界后平均仍趋零。若其算子范数为 $\sigma>0$，相应一对单位奇异向量由行列范数界均不超过 $1/(\sigma\sqrt l)$，各乘 $\sigma$ 即得允许的测试值 $\sigma^3$。故 (153) 成立。对区间版本，用紧支撑在 $(-1,1)$ 的光滑近似 g；$g/w$ 的可积逆变换把矩阵写成原矩阵左右各乘对角酉矩阵及公共相位后的积分，故保持结论。边界误差表的平方和 $O(\epsilon X+1)$，用 (151) 给平均绝对误差 $O(\sqrt\epsilon)+o(1)$，依次取极限并用同一奇异向量论证。

### 全局数学审计 21（第 101–105 轮）

1. **空缺与反例。** (147) 只对受 E 支配的权成立。§102 重算：$g_t$ 的非零频率为 $rmh$，系数 $w_l(h)\cos(2\pi ht)/l$，零次为 $1/l$；$X\int E g_t=M/l$。命中项远离零指标且在 $n/2$ 内。修改后的权不是硬截断，故反驳的是从支配、逼近和 (145) 单独推出空缺贡献可忽略，未排除原截断的更强界。实际 $I(h)$ 在空缺内仍为零。
2. **方向与误差。** (150) 有向选段，(153) 输出为整列占用，不能合并为任意输出段的 (153)。两式均要求 $H/(nu/q)\to\infty$，不是只要 $H\to\infty$。在 (154) 展开时必须在每组先将 k 求和再平方，若 $t_i$ 还依赖 k，差值 $k-k'$ 的单射计费失效。$\delta$ 固定后才令 n 大。未调用 §44 的外部定理。
3. **删除对角的反例。** 合法严格递增步长 $(1,2,4)$ 产生前缀 $(0,1,3,7)$。分为连续两对，取 $\Lambda=\{0\}$。两组偏移从 $(0,0)$ 改成 $(0,-3)$，只计非对角时平方和从 4 升至 6；全计时从 20 降至 14。故 (151) 的第一步确实需要保留对角。此例只检验有限命题，未要求二进段密度。
4. **距原题的缺口。** (153) 仍容许每块只有一个异常 k：取 $U_i=V_i,t_i=0,0\in\Lambda$，块为连续 $\lfloor q/4\rfloor$ 点。零移位的非对角项至少 $3(1-\rho)/4$，平均只付 $O(1/H)$。同样，要求每个起点选唯一的相邻延拓仍太稀疏。下一步检验能否用两套重配、以真实相邻步为移位，并保留足够多列，使异常占据正比例；先查 $t_i$ 与端点重合能否制造这种密度。尚无原截断在空缺外的矩下界、真实三重和能量上界、排除整段 (F) 的证明或解决原题的构造。§19 的外段论证仍未导出碰撞。

**审计补查：四种共端点均不足。** 取 U、V 为真实前缀子集。对 $h=t_i+k\ne0$，若 $x-z+h=b-a\ne0$ 是真实有符号差，且 $\{a,b\}\cap\{x,z\}\ne\emptyset$，这样的 $(x,z)$ 至多 $6l$ 对。若 $b=x$ 则 $z-a=h$，若 $a=z$ 则 $b-x=h$，各由唯一性给至多 l 对。若 $a=x$ 则 $b+z=2x+h$，若 $b=z$ 则 $x+a=2z-h$，各至多 $2l$ 对，因为每个和只有一种无序表示（两种不同表示相减会重复非零有符号差，允许重复加数）。每组至多一个 h 为零，故共端点在整个表中至多占 $6/l+1/H$，对用真实步长做移位也一样。不能由共端点直接违反 (153)。后续应检验不共端点的多次命中是否同时相容。

**复核记录（§101–105）。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（4.33.0，`d8b18978322de05a8f3dba51ef03cf5461676c17`）初次 `gapComb` 的 `omega` 未识别乘积结合律和绝对值界，显式给出后 `exit 0 theorems 107 requests 107 reports 107`，从实际输出逐名比较，公理合集为 `propext, Classical.choice, Quot.sound`。新增 `gapMoment, gapComb, capTest, shiftEnvelope, shiftedTransfer, boundedSingularTest` 验证有限矩上界、频率范围、截断乘积、实虚两分量和的界、误差转移及奇异向量缩放代数。未形式化谱分解、积分、极限、(147)–(154) 的完整证明或原题 `Erdos357.erdos_357.parts.i`。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 首次在实矩阵乘复向量时触发 NumPy 的 `matmul` 除零警告；改用显式 `einsum` 并保留 FFT 对照，同一命令全套通过。输出 `gap bands, moments (384, 288) regroupings, singular tests, phase sums (144, 5100, 1020) diagonal control [(4, 6), (20, 14)]`。短差卷积按整数系数，重配的重复次数直接枚举，另查非零偏移的共端点界；矩阵与相位用浮点。实验仅检验有限步骤。

## 106. 第 106 轮：相同步长同时命中四个彼此远离的输出窗 [已有严格数学证明]

假设 §49 的 (F)。取 $l=\lfloor q/4\rfloor$，将真实前缀按秩连续分成 $B=\lfloor M/(2l)\rfloor$ 个 $2l$ 点块，丢弃尾部。每块前半为 V，后半为 U。取 $\Lambda$ 为实际步长的任意 H 元子集，$nu/q=o(H)$，且均为 r 倍数（§49 可取 $H\asymp n$）。选 $x_1\ne x_2\in U_i,z_1\ne z_2\in V_i,k\in\Lambda$，均按有序计。要求四个正数
$$y_{ab}=x_a-z_b+k\quad(1\le a,b\le2)$$
均为真实窗口和。设 $R\ge 2q+3$，$Rq=o(H)$。加上以下限制后，命中数仍为
$$\boxed{(\rho^4+o(1))BHl^4.}\tag{155}$$
四个输出窗的起点秩两两相距大于 R，且各与输入块、步长 k 的左右端点相距大于 R；步长端点距输入块也大于 R。特别取 $H\asymp n,\ q^2=o(n)$ 时可令 $R/q\to\infty$。这里的 R 是前缀下标距离；物理距离至少是其 $n/2$ 倍。没有上述小量条件时只断言未加距离限制的主项。

**主项。** $0<y_{ab}\le(2l+1)n<X$，用 (153) 的区间版本、$t_i=0$。在每块 $r\nmid x-z$ 的位置总计 $o(X)$，因为全体非倍数正差占用为 $o(X)$ 且此处单射。故模型可在平均中换成常数 $\rho$（矩阵标准化 Frobenius 均方为 $o(1)$）。如 §48 逐边替换：固定另两个顶点，其余三边之积是两个有界向量的外积乘标量。每次归一化误差至多 $\|A\|_{\rm op}/l$，重复行列占 $O(1/l)$。这一步无需 R。

**距离的代价。** 一个输出窗秩长至多 $2q+2$。步长端点靠近输入块，每组只有 $O(R)$ 个 k。给定组内四点，输出起点靠近输入块，每边只有 $O(Rq)$ 个输出窗，各确定唯一 k；输出靠近 k 时反向固定 k，有 $O(Rq)$ 个候选输出窗，各确定全局唯一输入对 $(x,z)$，剩余两点有 $l^2$ 种选择。这三种情形占比依次为 $O(R/H),O(Rq/H),O(R/n)$。

两个输出起点相距至多 R 时，按秩计候选输出窗对至多 $O(nRq^2)$。两输出值不同，因为输入正差互异。固定输出值对并相减消去 k：若同一行，$z_2-z_1$ 唯一恢复列和块，余下两行至多 $l^2$ 种，k 由一角恢复；同一列同理。所得占比为 $O(Rq/H)$。对角两角时，**直接计数失败**：在每个块至多 $l^2$ 种行对，给出列差后列对唯一，因此直接界为 $Bl^2$，多了不可忽略的 B。

**用行内重复控制对角。** 固定 $(i,k)$，将输出起点秩分成每 $\lceil R\rceil$ 个一格。第 x 行落入格 j 的命中数为 $c_{xj}$，列和 $c_j=\sum_x c_{xj}$。任意两角的输出近对数至多
$$\sum_j c_j(c_{j-1}+c_j+c_{j+1})\le 3\sum_j c_j^2\le 3l\sum_{x,j}c_{xj}^2.$$
计数包含重复边。最后平方和对全部 $(i,k)$ 求和，重复边至多 $BHl^2$；同一行不同边的输出起点相距至多 R，按上一段只选一行，故至多 $O(nRq^2l)$。乘 $3l$ 再除 $BHl^4$，得 $O(1/l+Rq/H)=o(1)$。对角两角决定完整四点，已足够。由此补上 (155) 中四个输出的全部距离要求。该法没有将不同位置的命中当作独立事件。

**边界。** 这些窗口给 $y_{11}+y_{22}=y_{12}+y_{21}$，四个输出互相远离使两边都无法直接拼成一个连续窗口。下一步检验输出同时满足行差与列差均为真实短窗时，是否还有由严格递增给出的禁形。未得到矛盾。

**有限复核。** `rowCellPairs` 用 `gramRow` 及 `coverSecondMoment` 证明对称非负、每行和至多 3 的邻接权下的分格平方和界。Lean 4.33.0 实测 `exit 0 theorems 108 requests 108 reports 108`，包括该引理在内的公理均为 `propext, Classical.choice, Quot.sound` 的子集。并未形式化 (155)。Python 全套通过，`distant_corners()` 独立检查下节实例的 96141 个窗口和及 1752 次行分格。

## 107. 第 107 轮：严格递增仍容许孤立的四角配置，间隔可任意增长 [稀疏合法构造]

`greedy_steps(16384)` 有 438 步，前缀 P 从 $P_0=0$ 编号。`distant_corners()` 核查所有步长严格递增且在 $[8192,16384]$，全部 $438\cdot439/2=96141$ 个正差互异。取行 $P_{15},P_{17}$，列 $P_{12},P_{14}$，$k=P_{301}-P_{300}=8683$，按行列次序
$$\begin{pmatrix}33298&16889\\49713&33304\end{pmatrix}
=\begin{pmatrix}P_{135}-P_{131}&P_{240}-P_{238}\\P_{97}-P_{91}&P_{393}-P_{390}\end{pmatrix}.\tag{156}$$
这是 $x-z+k$ 的四个命中。输入段、四个输出段和单步在秩上最小间隔为 34。行差 16415 和列差 16409 也分别为原列的两个正差。

**插入引理。** 对任意合法严格递增列，可在若干原相邻步的间隙任意插入共 m 个新步，同时把旧步放大同一个整数 D。令 $A=2m^2+1$，$D>m(A+m)$，第 j 个插入步取 $Da_i+A+j$，其中 $a_i$ 为该间隙左侧旧步，$1\le j\le m$ 按全局次序。不越过右侧旧步，严格递增。任一连续和模 D 的余数就是其中插入步的 $A+j$ 之和，不回绕。所含插入步构成连续子段；余数先决定长度（扰动总和不超过 $m^2<A$），非空时再由严格递增决定起点。因此两个等和区间所含插入步完全相同。减掉其实际贡献后，所含旧步也是原列中连续段，两段同时为空或由合法性完全相同。因此原区间相同。所有未被插入步打断的旧窗口和只放大 D 倍。

**用于 (156)。** 取二幂 $l\ge16$，在第 1 步后插入 $l-15$ 步，在第 $17,97,135,240,301$ 步后各插入 $l^2$ 步。令 D 为大于 $m(A+m)$ 的最小二幂，$n=16384D,\ q=4l,\ X=nq$。旧前缀 15 现在是第 l 个（从零编号），故两行与两列分别在第一个 $2l$ 点块后半和前半。没有一个指定窗口被打断，原六段的间隔均至少 $l^2$；将输入段扩大到整个 $2l$ 点块后仍至少 $l^2-l$。于是即使 $q\to\infty$、间隔与 q 之比趋于无穷，单个这种配置也不违反合法性。这里 $n\asymp l^6$，步数 $\asymp l^2$，不具正密度；既未实现 (155) 的主项，也未检验好尺度或 (F)。下一步应改查大量配置共用的同一输出窗，而非只禁止单个四角。

## 108. 第 108 轮：固定输出窗后的重复与分散 [已有严格数学证明]

在 (155) 全部条件下，称其计数的有序配置为记录，固定第一角 $y=y_{11}$。有 $\gg X$ 个不同 y，各自至少有 $cHl^2$ 条记录，c 为固定正数。确实每个 k 唯一确定 $x_1-z_1=y-k$，因此确定两个端点与组，余下两点至多 $l^2$ 种；y 在 $[1,X]$，且 $Bl^2\asymp X$，用 (155) 即得。每个这样的 y 因而至少有 $cH$ 种 k。

给定这样的 y 和任意长度 $O(R)$ 的秩区间 J，以下四类事件的记录数总共至多
$$O(R q l^2):\quad \text{输入块、单步、第二角、第三角之一遇 J。}\tag{157}$$
遇 J 包括相交，输出只需把 J 扩大 $O(q)$ 检查起点。对单步只有 $O(R)$ 种 k；对输入块只有 $O(R)$ 种 $z_1$，每个 $z_1$ 下 $x_1$ 必须落在 $[z_1+y-n,z_1+y-n/2]$，由步长下界至多两个候选。对 $y_{12}$ 至多有 $O(Rq)$ 种值，$y_{12}-y=z_1-z_2$ 为非零有符号差，唯一决定两列及组，余下两行至多 $l^2$ 种，k 也由 y 恢复。$y_{21}$ 同理。此处允许 J 在固定 y 后再任意选取。因此仅看这四段，可为每个 y 贪心保留 $\gg H/(Rq)$ 条记录，使来自不同记录的这四段也彼此相距至少 $R/2$（已选段长度 $O(q)$，每步只删常数个 J 对应的记录）。记录内可加严为距离至少 $R/2$，只需在 (155) 中先使用 $2R$，渐近条件不变。

**剩下的一角。** $y_{22}-y$ 是两个端点差之差，不能据此唯一恢复任一端点对。下一步用 §106 同行重复计数对每个 $(i,k)$ 的最重输出格作控制，再去掉重格异常组。

## 109. 第 109 轮：每个固定第一角的输出位置平方和 [已有严格数学证明]

按 §106 用 $\lceil R\rceil$ 个秩一格，记 $c_{ikj}$ 为矩阵 $(i,k)$ 的所有命中落入位置格 j 的数目。对 §108 的记录，记 $d_{yj}$ 为第一角等于 y 且第四角输出起点在格 j 的记录数。则
$$\boxed{\sum_y\sum_j d_{yj}^2\ll X(Hl^2)^2\left(\frac1l+\frac{Rq}H\right).}\tag{158}$$
事实上对给定 y，每个 k 至多有一个第一角输入对，记这些 $(i,k)$ 的集合为 $L_y$。给定第一角和 $(i,k)$ 后，每个第四角位置 $(x_2,z_2)$ 至多形成一条记录。所以 $d_{yj}\le\sum_{(i,k)\in L_y}c_{ikj}$，由 $|L_y|\le H$ 及每个 $(i,k)$ 至多属于 $l^2$ 个 $L_y$，
$$\sum_{y,j}d_{yj}^2\le H l^2 \sum_{i,k,j}c_{ikj}^2\ll H l^2 BHl^4(1/l+Rq/H).$$
最后一步用 §106 行内重复的证明，代入 $Bl^2\asymp X$ 得 (158)。由 Markov，§108 的 y 中仍有 $\gg X$ 个分别满足去掉右边 X 的平方和界。与先估最大格再贪心相比，保留平方和可用于估计两条记录间的全部冲突。下一步检查交叉类型的冲突及独立集规模。

## 110. 第 110 轮：同一个真实输出窗被增长多组互相分离的四角共用 [已有严格数学证明]

沿 §106，$nu/q=o(H),\ R\ge 2q+3,\ Rq=o(H)$。则存在 $\gg X$ 个 y，各自是一个真实正差，各自可取
$$\boxed{\gg\min\{q,H/(Rq)\}}\tag{159}$$
条以 y 为第一角的记录。除共同的第一角外，所有这些记录的五段（输入块、单步、另三个输出窗）**全体两两**相距大于 R，且都距第一角大于 R。不同 y 选出的族之间不要求相离。特别 $H\asymp n, R=4q, q^2=o(n)$ 时数量 $\gg\min(q,n/q^2)\to\infty$。

**证明。** §106 先取 $3R$，因每段秩长至多 $2q+2$，保证同一记录已满足距离要求。用 §108–109，固定满足两项要求的 y，总记录数 $N_y\asymp Hl^2$，记 $a=1/l+Rq/H=o(1)$。每条记录除共同窗外的五段按左端点落格。前三个非对角类型和输入块（即 §108 的四类）各自每格数至多 $O(Rql^2)$，总数 $N_y$，故每类平方和 $O(aN_y^2)$。第四角亦然，由 (158) 的 y 筛选。五类格数相加为 $f_j$，由 Cauchy 得 $\sum f_j^2\ll aN_y^2$。若两段距离不超过 R，其左端点相距至多 $2R$，格号相差至多 3。故包括交叉类型在内的有序冲突对至多 $\sum_{|j-j'|\le3}f_j f_{j'}\le 7\sum f_j^2$，此计数也包括每条记录与自身。将记录均匀随机排列，保留排在所有冲突邻居之前的记录，它们互不冲突，个数期望为 $\sum_v(1+\deg v)^{-1}\ge N_y^2/\sum_v(1+\deg v)\gg1/a$，即得 (159)。选出的单步必然不同。没有对增长多组逐项套用固定图的极限。

### 全局数学审计 22（第 106–110 轮）

1. **重新核对主项及分离损失。** (153) 对整个矩阵给平均算子范数，逐边替换只用四次；$k\in\Lambda$ 为 r 倍数是模型化为 $\rho$ 的条件。距输入块近的 k 用严格递增，输出恢复输入对用全列正差唯一。同行近对数至多 $O(nRq^2l)$，乘一次 l 恰为 $O(nRq^2l^2)$，除 $BHl^4\asymp nHl^3$ 得 $O(Rq/H)$。对角直接数多出 B 的错误没有沿用。$3R$ 先于筛选 y 使用；$R\ge 2q+3$ 保证起点分离转为整窗分离。
2. **复核 (158) 的重数。** 每个 y 至多 H 个组列位置，每个位置至多 $l^2$ 种 y；二者不能颠倒。右端 $H l^2 BHl^4=BH^2l^6\asymp X(Hl^2)^2$。对 y 先用 (155) 和每值最大 $Hl^2$ 得正比例，再以足够大固定倍数筛去平方和超标者。混合类型冲突用格数之和，包含自冲突后可用倒数均值，毋须最大度有界。
3. **反向检查。** §107 是一个孤立配置的稀疏无限例，不能说明有 (159) 要求的大量共用，更不能反驳 (F)。插入步的模 D 余数只用于区分所含新步段，不对原有各步取不同余数。放大后的序列密度趋零。有限见证由程序穷查全部正差；一般插入引理是自然语言证明。
4. **距原题的缺口。** (159) 多次出现同一 y，但它总由同一个真实连续窗表示；其他表示 $x_1-z_1+k$ 都含一个与输入窗分离的单步。记录间彼此远离也排除了直接拼接。尚无证明这些分离等式的总数或相容性违反严格递增。下一步对固定 y 追踪不同记录所给两条相邻边差，先检验能否构造任意多个共用一个 y 的稀疏例族，区别于 (156) 的单个实例。若也可实现，须用 $\gg X$ 个 y 的同时重用。§19 的对角质量到碰撞、整段 (F) 及原命题仍未完成，本组未引用 §44 的外部定理。

**复核记录（§106–110）。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（4.33.0，`d8b18978322de05a8f3dba51ef03cf5461676c17`）实际输出逐名比对 `exit 0 theorems 110 requests 110 reports 110`。`insertedLength` 的公理为 `[propext, Quot.sound]`，`rowCellPairs, incidenceSquare` 为 `[propext, Classical.choice, Quot.sound]`，其余仅用三者的子集。后者在任意行和至多 H、列和至多 L 的零一矩阵上验证平方算子界 HL，覆盖 (158) 的有限转移。未形式化完整插入引理、(155)–(159) 的渐近证明和 `Erdos357.erdos_357.parts.i`。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 全套退出码 0，新增 `corner witness: unique windows, separation, row tests (96141, 34, 1752)`、`inserted steps, differences (1719, 1478340) reuse groups, records, conflicts (1914, 3960, 12366)`。$l=16$ 插入实例枚举全部正差，未截去长窗。重复测试保留未分离的命中并按三种格宽重复统计，冲突数含自身；仅核验有限不等式，未从样本外推密度。`git diff --check` 通过，另查未跟踪文件的行尾空白及证明占位符。

## 111. 第 111 轮：同一长窗可合法共用任意多次 [稀疏合法构造]

给定任意整数 $s\ge2,t\ge1,R\ge 32s+3$，令 $l=4s,q=16s$。存在严格递增的正整数合法列，步在 $[n/2,n]$，同一个长 $3s+1$ 的真实窗 y 有 t 条 §110 那样的记录，除 y 外的所有五段两两且与 y 相距大于 R。所有四角的窗长均为 $\asymp q$，各记录单步不同。这里只实现局部配置，不要求 $H\asymp n$ 或 (F)。

**安排。** 先用有理步长，均在 $(8,16)$。取 t 个输入包，每包 $5s$ 步，按出现顺序给每步独立变量，令 $A_i,B_i,C_i$ 依次为前 $3s$、前 $2s$、末 $2s$ 步的和。列的局部前缀编号取 $0,2s$，行取 $3s,5s$。另有公共包总和 y，自由变量。令单步 $k_i=y-A_i$。另三包的总和及步数规定为
$$ (y-B_i,s+1),\quad(y+C_i,5s+1),\quad(y+C_i-B_i,3s).\tag{160}$$
公共包和三类输出包内均以前 $d-1$ 步为自由变量，末步由总和决定。四个输出正是 $x_a-z_b+k_i$。

**严格次序有开集。** 在输入步均取 10、$y=30s+14$ 的参考点，按输入、第三角、公共窗、第二角、第四角、单步的次序，各类均值为
$$10,
\quad 10+4/(5s+1),\quad10+4/(3s+1),\quad10+4/(s+1),\quad10+14/(3s),\quad14.$$
严格递增。使全部输入步严格递增且足够接近 10，避开不同 i 间 $C_i-B_i=C_j-B_j$ 的有限个真超平面。其余各类内的均值已互异。每类按均值排序，每包围绕均值取足够窄的严格递增等差列。各包之间插入任意多独立自由步，保证严格递增；再在最前和最后补步。可使各输入包从某个 $2l$ 点块的局部前缀 s 开始（两列为 $s,3s$，两行为 $4s,6s$），整块也达到距离要求。这样在上述自由变量空间内有非空开集满足所有严格不等式。

**排除强制碰撞。** 两个不同区间若等和，删去交集得到两个非空不交等和区间。若任一含补步或间隔步，其独立变量仅出现一次。否则各区间只能在单包内。公共包或三类输出包若取非空真子段，其某个自由步的系数非零，别包无此变量；同包两个不交非空段之差的系数向量也不可能常值，限制到固定总和后仍非零。剩下可能的线性式只有输入子段和，以及
$$y,\quad y-A_i,\quad y-B_i,\quad y+C_i,\quad y+C_i-B_i.$$
各输入子段的独立变量支集不同，后五类均含 y，减去 y 后的有符号支集又两两不同（第一类只一次）。故每个候选碰撞都是一个真超平面。有限并不能盖住非空开集，可取有理点并同乘公分母 D，令 $n=16D$。还可令 D 任意大使步数与 n 之比趋零。这个构造证明单个 y 的重用数无只依赖 q 的上界。下一步检查 (159) 中有多少 y 可同时重用，特别是能否覆盖几乎全部内部输出。

## 112. 第 112 轮：朝外延长两端时，两个指定输出值的重数有一致上界 [已有严格数学证明]

取任意合法列，步在 $[n/2,n]$。四角记录改取 $z_2<z_1<x_1<x_2$，即**两端都向外延长**，输入最外窗秩长至多整数 L，单步 k 任意。暂不要求各角真命中，不限位置块；只计端点与 k，不重复计所属块。固定 $y=x_1-z_1+k$。对给定整数 v 有
$$\#\{y_{12}=v\},\ \#\{y_{21}=v\}\le 2L,\qquad \#\{y_{22}=v\}\le 2L^2.\tag{161}$$
前两项中 $v-y$ 唯一决定列对或行对，固定 $z_1$ 时 $x_1\in[z_1+y-n,z_1+y-n/2]$ 至多两个，反向亦然。k 随之确定，剩下一个端点至多 L 种。

对角时 $v-y=(x_2-x_1)+(z_1-z_2)$ 是最外窗中两段共 d 步的和，$2\le d\le L$。固定 d 后，任何两个解的最外步区间必须相交：若前后不交，严格递增使后 d 项的和更大。因此所有解的 $z_1$ 秩均在长度 $2L$ 的范围内；更精确地，固定一个公共步（有限两两相交区间有公共点），$z_1$ 秩至多 $2L-1$ 种。为得到所列常数，直接按最外窗左端 $z_2$ 分：其秩至多 L 种，固定 $z_2$ 后外窗右端 $x_2$ 由 $v-k$ 的长度 $n/2$ 取值范围至多两种，k 确定，$y-k$ 唯一恢复内窗。求和即得。若容许一端向内缩，则 $v-y$ 为有符号和，不能沿用这一步。

特别地，若 $L\asymp q$，固定 y 后任意长 $O(R)$ 的秩区间中，第三、第二、第四角各自的输出窗相交记录数分别至多 $O(Rq^2),O(Rq^2),O(Rq^3)$，因为候选输出数 $O(Rq)$。第四角界对每个 y 一致，后续可避免 (158) 中的 $1/l$ 损失。下一步用 (150)、(153) 证明向外记录覆盖几乎全部内部 y。

## 113. 第 113 轮：指定第一角后的逐窗补全公式 [已有严格数学证明]

沿 §106 的 (F)、真实 r 倍数步集 $\Lambda$ 和 $n\omega=o(H)$。固定 $0<\epsilon<1/2$，$D=[\epsilon,1-\epsilon]$，$b=\lfloor\epsilon q/32\rfloor$。将前缀秩从零起分为 b 点块 $P_i$，尾部不足 b 点丢弃。对 $y\in XD\cap r\mathbb Z$ 与 $k\in\Lambda$，若 $h=y-k$ 为正差，唯一恢复 $z_1\in P_i,x_1\in P_j$；要求 $z_2\in P_{i-2},x_2\in P_{j+2}$，并令 $N(y,k)$ 计其余三角 $x_a-z_c+k$ 都为真实窗的选择数。若缺块或无输入则记零。此处可先不要求 y 命中。则
$$\sum_{y\in XD\cap r\mathbb Z}\sum_{k\in\Lambda}\left|N(y,k)/b^2-\rho^3 I(y-k)\right|=o(XH).\tag{162}$$
因此除了 $o(X)$ 个 y 外一致有
$$\sum_k I(y-k)=(\rho+o(1))H,\qquad \sum_k N(y,k)=(\rho^4+o(1))Hb^2.\tag{163}$$
第一式由 (150) 对 $-\Lambda$、全列及 $[0,1]$ 取全一向量，平方误差总和 $o(XH^2)$；第二式用 (162)。由 §52，$XD$ 内的真实 y 除 $o(X)$ 个外都是 r 倍数，故 (163) 对几乎全部内部真实正差成立。这里例外集可依赖于 $\Lambda$。

**补全证明。** 缺块仅损失两端 $O(q^2)$ 种 h，$q=o(n)$。$j-i$ 为正且只有 $O_\epsilon(1)$ 种可能，因为 $h\ge\epsilon X-n$、秩长至多 $2q+2$。对每一固定块偏移，以 i 遍历所有合法块号；对能产生目标 y 的块对，四个矩形所有条目的移位值都在 $(0,X)$，因为相对一个锚点的改变量不超过 $6bn$。三张非锚点矩阵 M 由 (153) 得 $\|M-\rho\mathbf1\mathbf1^t\|_{\rm op}/b$ 的平均为 $o(1)$（只对可用的 $(i,k)$ 求和，分母仍用全部块列数）。确实对每种固定偏移，矩形里的原始差在全体 i 上单射，非 r 倍数仅 $o(X)$ 个，故可替换周期模型。

记 $d_{12}(x_1),d_{21}(z_1)$ 为两张邻接矩阵在固定坐标的平均，均以 b 归一化。逐锚点有
$$|N(y,k)/b^2-\rho d_{12}(x_1)d_{21}(z_1)|\le \|M_{22}-\rho J\|_{\rm op}/b.$$
这是用两条邻接向量夹第四角矩阵。每张邻接矩阵的平均绝对度偏差 $\mathbb E|d-\rho|\le\|M-\rho J\|_{\rm op}/b$。故先对该矩形的所有锚点求绝对误差和，再求和于块列即可；每个 $(y,k)$ 只需一个锚点。该证明没有把同一输出 y 的不同记录作独立抽样。

**可选输入区域。** 若另限 $y-k$ 来自 §52 的任意选段 A，定义 $N_A=N I_A(y-k)$。在 (162) 右侧主项换成 $\rho^3 I_A(y-k)$，绝对误差不增加；(163) 的两个常数变为 $rp_A,\rho^3rp_A$，由选段版 (150) 得到。首个缺口是还需让同一记录内的输出窗彼此分开，才能使用 (161) 跨记录抽取。

## 114. 第 114 轮：几乎逐窗的联合分离，去掉 q 的上限 [已有严格数学证明]

沿 §113，再取 $R\ge2q+3, Rq=o(H)$，选段时要求 $p_A\ge c_0>0$。一条记录的六段为第一角真实窗、完整输入秩区间（从 $P_{i-2}$ 首点至 $P_{j+2}$ 末点）、单步和其余三个真实窗。要求段间秩距离大于 R。则 (163) 的补全数主项对 $XD$ 内除 $o(X)$ 个外的**每个真实窗 y** 在加上该限制后仍成立。存在只依赖固定参数的 $c>0$，对这些 y 中任意两两相距大于 R 的不同窗集合，各自指定正整数 $m_y$，只要
$$\boxed{\sum_y m_y\le c H/(Rq),}\tag{164}$$
就可为每个 y 同时选 $m_y$ 条记录，使除本身指定的共用窗外所有段两两距离大于 R。取单个 y，$H\asymp n, R=4q, q^3=o(n)$ 时得到 $\gg n/q^2\gg q$（此处比值趋无穷）条，突破 (159) 的 q 上限。分块方式已改为 §113 的四个小块。

**记录内部。** 只需在全部 $O(XHq^2)$ 条潜在记录中删除 $o(XHq^2)$ 条，再按 y 使用 Markov。步长端点靠近输入，每个块偏移与起块仅 $O(R)$ 个 k。某个输出靠近输入，每个输入四元组仅 $O(Rq)$ 个候选该输出窗，各确定 k。输出靠近单步，固定 k 有 $O(Rq)$ 个输出窗，由输入差唯一决定相应两点，另两点 $O(q^2)$ 种。相对损失分别 $O(R/H),O(Rq/H),O(R/n)$。这里各段长度 $O(q)$，固定端点所属块后其他块只有 $O_\epsilon(1)$ 种。

同一行或同一列的两个输出靠近，至多 $O(nRq^2)$ 种有序输出窗对，差值恢复一对输入端点，另两点至多 $O_\epsilon(q^2)$ 种，k 随之确定。$y_{11},y_{22}$ 可用 (161)，$y_{12},y_{21}$ 不能直接套用 (161)，因方向相反，改用 §106 的行内平方和。具体地，每组矩阵把两行块并成 $2b$ 行、两列块并成 $2b$ 列，在起点秩轴上取 $\lceil3R\rceil$ 个秩一格。每种固定块偏移和每对输出，同行不同边只需再选一行，至多 $O_\epsilon(q)$ 种；加上重复边后，乘 $6b$ 得全部近对至多 $O_\epsilon(q(nRq^3+XH))$。对角决定四元组，故损失 $O_\epsilon(Rq/H+1/q)=o(1)$。

**记录之间。** 固定 y，任意一个长 $O(R)$ 的禁区所排除的记录至多 $O_\epsilon(Rq^3)$。对三输出用 (161)；对输入，$z_1$ 仅 $O(R)$ 种，$x_1$ 至多两种，另两点 $O(q^2)$ 种；对单步仅 $O(R)$ 种 k。先禁用所有指定第一角的 R 邻域（只检查五个非共用段），每选一条再禁用五段的 R 邻域。每条需求始终有 $\gg Hq^2$ 条内部合法的候选，所有禁区合计移除 $O_\epsilon(c Hq^2)$ 条，取 c 充分小即可。这里没有对增长多个 y 作概率并集估计。

**下一步。** (164) 对预先给定的窗很强，但总量仍小于长度装箱上限 $O(n/R)$。检查能否利用全体 y 的输出端点总预算，联合分配时恢复这一个 q 因子。

## 115. 第 115 轮：在任意正比例窗集中抽取总量达间距上限阶的记录 [已有严格数学证明]

沿 §114，固定 $\eta>0$，令 Y 为 $XD$ 内任意至少 $\eta X$ 个真实正差。存在常数 $c_1,c_2>0$，使对任意整数
$$1\le m\le c_1 H/(Rq),$$
都可从 Y 中选出至少
$$\boxed{\left\lfloor c_2 H/(Rm)\right\rfloor\text{ 个不同窗，各自共用 m 次。}}\tag{165}$$
所有指定窗及每条记录的其余五段全体两两相距大于 R。常数可依赖 $\eta,\epsilon,p,r$ 及选段下界 $c_0$。当 $H\asymp n$，总记录数达到 $\asymp n/R$，因为仅单步就给 $O(n/R)$ 上界。这里由证明选择根窗，不能指定每个根窗。

**证明。** 由 (163)–(164) 的内部计数，Y 中至少 $\eta X/2$ 个 y 各有 $\ge aHq^2$ 条内部已分离的记录，固定 $a>0$。任一长 $O(R)$ 的禁区，若计入第一角，全部根合计损失至多
$$O(RHq^3+RXq^2)=O(RXq^2).\tag{166}$$
确实对四个输出中任一个，$O(Rq)$ 个输出选择和 H 个 k 确定该角的两个端点，余下两点 $O(q^2)$ 种。输入遇禁区，选 $z_1$ 有 $O(R)$ 种，其他三点 $O(q^3)$ 种。单步遇禁区，k 只有 $O(R)$ 种，初始输入差 $O(X)$ 种，剩下两点 $O(q^2)$ 种。系数不依赖禁区位置或选择方式。

每完成一组，把其 $1+5m$ 个区间的 R 邻域都列为禁区。未满目标组数时，由 (166) 这些区间合计移除 $O(c_2 XHq^2)$ 条记录。先取 $c_2$ 小，仍有一个根有至少 $aHq^2/2$ 条可用记录，它必与已选根不同且远离已选各段。在该根内每取一条，只禁它的另外五段，按 (161) 每次损失 $O(Rq^3)$；再取 $c_1$ 足够小即可取满 m 条。由于 $H/(Rm)\gg q\to\infty$，取整不影响总量。

### 全局数学审计 23（第 111–115 轮）

1. **构造检验。** (160) 的三个变动总和均由同一个 y 决定。若强行令各输入步始终相等，不同包的第四角会碰撞，故先在参考点检查不同类的严格间隔，再作包间扰动；类内的均值间隔只对给定的有限参数为正，不要求一致下界。任意跨包窗口含独立间隔步，删除交叠后仍需对剩下的两个区间重新分类。未给正密度。
2. **重数独立复核。** (161) 固定 d 后也可只取最靠右的外窗左端，其余左端在往左 L 个秩内，否则 d 个新增项逐项更小。固定外窗左端给至多两个右端，不对所有 d 一起使用相交性。$y_{12},y_{21}$ 没有这种包含关系，按行分格；整窗相近时起点差可能大于 R，分格取 $3R$ 即可。同行差是非零有符号差；不同角对应不同输入正差。重复边对全部块列只付 $O(XH)$。
3. **主项和例外。** (162) 的 $\rho^3$ 只计三条补边；(163) 的第四个因子来自反向 $I(y-k)$，固定的 y 不再乘一次 $\rho$。选段只限初始窗，不能给其余三输出各自附加一个位置条件。固定 $\epsilon$ 后 $b\asymp_\epsilon q$，块偏移数有界；尾部 $q^2=o(X)$。同一组 $\Lambda,A$ 的例外 y 共 $o(X)$，可与任意 Y 相交，不能对依 y 改变的 $\Lambda,A$ 同时断言。无外部凸曲线定理输入。
4. **装箱反向检验。** $m\asymp H/(Rq)$ 时 (165) 给 $\asymp q$ 个根；$m=1$ 时给 $\asymp H/R$ 个。各根之间的选择依赖先前删去的段；(166) 是对任意位置的确定性上界，不使用条件独立。若只用 (166) 对固定根会损失 X 因子，所以不能由 (165) 声称每个 y 均达到 $H/R$。
5. **到原题的距离。** 共用的 y 仍只有一个连续实现。即使记录填满间距上限的常数比例，禁区也只占可控的常数比例，没有得到等和的两个连续窗。§111、§115 已分别说明局部禁形和纯间距预算的局限。下一步转向严格递增的定量信息：固定根 y 时把外角按新增步数 d 和单步所在秩分层，检验端点在有序步值轴上的分布能否与 (162) 的逐窗主项相容。整段 (F)、§19 下界到碰撞和原题均未解决。

**复核记录（§111–115）。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（Lean 4.33.0，`d8b18978322de05a8f3dba51ef03cf5461676c17`）实测 `exit 0 theorems 114 requests 114 reports 114`，逐名核对。新增 `sharedCorner, outerStartRange, completionError, survivingRoot` 的 `#print axioms` 均为 `[propext, Classical.choice, Quot.sound]`，其余只用这三者的子集。覆盖四角恒等式、等长新增项和的起点限制、归一化补全误差拆分和禁区计数后的存在性。未形式化避开超平面的构造、(161)–(166) 的全部组合及渐近推理或 `Erdos357.erdos_357.parts.i`。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 全套通过。`shared_witness` 取 $(s,t)=(2,2),(3,4)$，输出 `(记录数, 步数, 不同正差数, 最小间距)` 分别为 `(2,1009,509545,81)`、`(4,2832,4011528,119)`，均枚举全部正差并先验证前缀不溢出。`outward_counts` 穷举 59577 组，边角和外角最大重数 6、4；`completion_tests` 枚举 3991 个矩阵、23019 个锚点、688 条四角记录，对照整数矩阵乘积，浮点检查范数误差，另查输出起点计数。这里的小块与测试密度独立指定，只检查有限不等式。`git diff --check` 和三个未跟踪研究文件的空白与占位符检查通过。

## 116. 第 116 轮：固定新增步数后保留秩与值的两重相关 [已有严格数学证明]

取任意严格递增整数步列，$n/2\le a_i\le n$，暂不需正差唯一或 (F)。令 $P$ 为一段前缀秩，$N=|P|$，$D_{ij}=(j-i,S_j-S_i)$。取 H 个真实单步值组成的集合 $\Lambda$，可限于任意单步秩区间。记 $U_d(y,v)$ 为所有
$$i'<i<j<j'\text{ 在 P 内},\quad k\in\Lambda,\quad y=S_j-S_i+k,\quad v=S_{j'}-S_{i'}+k,\quad d=j'-i'-(j-i)$$
的计数。允许另外任意筛选记录。令 $C_P(t,u)$ 是两对 P 内有序秩（允许反向、重复）满足 $D_{ij}-D_{ab}=(t,u)$ 的计数，$B_\Lambda(u)$ 是 $k'-k=u$ 的有序对数。则
$$\boxed{\sum_{d,y,v} U_d(y,v)^2\le\sum_{t,u}B_\Lambda(u) C_P(t,u)^2.}\tag{167}$$
证明：平方展开后，两条记录的内窗向量之差为 $(t,k'-k)$，外窗向量之差**完全相同**，因为 d 一样。固定 $k,k',t$，删去内外窗位置约束，每边有 $C_P(t,k'-k)$ 种；这些数据已确定记录对。此处保留真实单步差的重数，不能将其视为均匀。

**步值分层的初查。** P 内最小步为 a、极差为 $\Delta$，则 $|u-at|\le 2N\Delta$。若单步值带宽 $K<n/2$ 且 $K+2N\Delta<n/2$，只需 $t=0$。一般块上不能如此删项。初试 $(6,7,8,9,10,11,12)$ 仅 26 个不同正差，排除。实际合法反例为 `greedy_steps(32)`，11 步、66 个正差。两条 $(i',i,j,j',k)$ 记录 $(0,1,7,10,16),(2,4,9,11,21)$ 均给 $(y,v,d)=(133,225,4)$，而 $t=1$。这里只检验 (167) 的输入，不要求 y、v 命中。粗略按 t 的种数计费会多出 $1+N\Delta/n$，典型 $N\asymp q,\Delta\asymp q$ 在 $q\gg\sqrt n$ 时不可忽略。

## 117. 第 117 轮：直接用单步差核压缩二重相关 [已有严格数学证明；最后一项引用外部定理]

令 $F(s,\theta)=\sum_{i\in P} e(is+S_i\theta)$，$K(\theta)=\sum_{k\in\Lambda}e(k\theta)$，$J_P=\iint |F|^6$ 是同时计秩与值的三重和能量。则有
$$\boxed{\sum_{t,u} B_\Lambda(u) C_P(t,u)^2\le (NH+2)J_P\ll_\delta H N^{4+\delta}\quad(\delta>0,\ N,H\ge1).}\tag{168}$$
第一步为有限不等式。因 $C_P(t,u)$ 是 $|F|^4$ 的系数，左端等于
$$\iiint |K(\theta-\phi)|^2 |F(s,\theta)|^4 |F(s,\phi)|^4\,ds\,d\theta\,d\phi.$$
注意 s 是两因子**共有**的秩变量。交换 $\theta,\phi$，用 $2a^2b^2\le a^3 b+ab^3$，其中 $a=|F(s,\theta)|^2,b=|F(s,\phi)|^2$，只需将两指数 4、4 换成 6、2。对 $\phi$ 积分，
$$\int |K(\theta-\phi)|^2 |F(s,\phi)|^2 d\phi \le NH+2.$$
对角给 NH；非零项要求 $|S_i-S_j|=|k-k'|$，前者至少 $n/2$，后者至多 $n/2$。只有偶 n、最小步 $n/2$ 和单步对 $n/2,n$ 同时出现才有两种方向，各至多一次。单步带宽严格小于 $n/2$ 时可去掉 2。没有对 $N^2/n$ 作任何假设。

最后一步引用 [Cushman、Demeter、Wu，arXiv:2608.12316v3](https://arxiv.org/abs/2608.12316) 的 $J_3(\gamma(X))\ll_\delta |X|^{3+\delta}$（本轮复查 v3 摘要，§25 已核对定理陈述，未独立审定外部证明）。$\gamma(i)=(i,S_i)$ 由 §25 的严格凸插值满足条件。不投影回一维，故无局部斜率变化引起的额外因子。下一步把 (167)–(168) 用于所有块，须防止对同一 $(d,y,v)$ 在多个块的重计。

## 118. 第 118 轮：全列两输出的平方和接近最优阶 [引用外部定理的推论]

设有 m 步，$1\le L\le m$，只计 (167) 中外窗秩长至多 L 的记录，每条记录至多计一次。全列计数为 $U_d(y,v)$，$U(y,v)=\sum_d U_d(y,v)$。仍不要求 y、v 占用，不需 (F) 或正差唯一。任意 $\delta>0$ 有
$$\boxed{\sum_{d,y,v}U_d(y,v)^2\ll_\delta mH L^{3+\delta},\qquad \sum_{y,v}U(y,v)^2\ll_\delta mH L^{4+\delta}.}\tag{169}$$
固定 $(d,y,v)$，两条记录的新增 d 步之和都为 $v-y$。由 §112 严格递增使外窗步区间相交，故外窗左端秩之差小于 L。按 $\lfloor i'/L\rfloor$ 将记录分组，每个三元组最多出现在两个组中，平方和代价至多 2。每组完全包含在 $[aL,(a+2)L]$ 的至多 $2L+1$ 个前缀点中；(167)–(168) 给每组 $O_\delta(HL^{4+\delta})$，共有 $O(m/L)$ 组。再按 d 用 Cauchy 得第二式。若只留 $D_0$ 种新增步数，则第二式的最后一个 L 可换为 $D_0$。这里可同时筛单步秩、局部步值、输出位置，且无需最小带宽。

**量级反查。** 不要求合法性、只需严格递增的本引理中，取 $m,H\asymp n$，$8\le L\le m/2$，不筛记录。任选秩片内的四点计数得 $\asymp mHL^3$ 条，$y,v\le (L+1)n$。Cauchy 给第二项下界 $\gg H^2 L^4\asymp mHL^4$，第一项再除 L。故无额外信息时不能在 (169) 的指数上得到固定幂节省。此下界对满足相同规模的假想合法列亦成立，不宣称其存在。

**与窗口位置的联系。** 回到 §113 的 $m\asymp n,L=\lceil 3q\rceil$，若 $J_y$ 是每个 y 自行指定的至多 W 个候选 v，则
$$\sum_{1\le y\le X}\sum_{v\in J_y}U(y,v)\ll_\delta XHq^2\sqrt{\frac{Wq^\delta}{Hq}}.\tag{170}$$
这是对至多 XW 项用 Cauchy。特别当 v 是与按 y 选定的 R 秩区间相交的真实短窗，$W=O(Rq)$，总损失至多 $O_\delta(\sqrt{Rq^\delta/H})$ 倍的 $XHq^2$。下一步逐项复核 §114 中还依赖 $Rq=o(H)$ 的删除步骤，尤其是非包含的那条对角线。

## 119. 第 119 轮：一条记录内分离只需 $R=o(H)$ [已有严格数学证明]

回到 §113 的分块和合法列，$R\ge2q+3$。不论 (F)，满足四角命中但六段中有两段秩距离至多 R 的记录至多
$$\boxed{O_\epsilon\big(XHq^2(R/H+1/q)\big).}\tag{171}$$
以下三处保留单步值宽度 $\le n/2$，用到任一闭区间长 $n/2$ 至多含两个前缀点。无须 (168) 的外部定理。

1. 步与输入块近，每个固定输入四元组只损失 $O_\epsilon(R)$ 个 k。某一输出与输入近，固定输入四元组及该输出起点（$O_\epsilon(R)$ 种），输出值为已知输入差加 k，故终点至多两个，k 唯一恢复。输入四元组至多 $O_\epsilon(nq^3)$ 个。若输出与单步近，沿用 §114 固定 k 后 $O(Rq)$ 个输出、每个 $O_\epsilon(q^2)$ 种其余端点。合计损失比例 $O_\epsilon(R/H+R/n)$。
2. 同行两输出靠近，至多 $O(nRq^2)$ 个有序输出窗对。两值相减恢复两列，固定一角的值与该列后，其行至多两种，k 确定。另一行至多 $O_\epsilon(q)$ 种，合计 $O_\epsilon(nRq^3)$。同列对称。
3. 两条对角线均按 §114 每块取合并矩阵和 $\lceil3R\rceil$ 个起点一格。全体矩阵中同行不同边、同格的有序对总计 $O_\epsilon(nRq^2)$：上一步无需再选另一行。固定行列后，原块号与偏移只有有界种可能。重复边至多 $O_\epsilon(XH)$。按 §106 行平方和不等式乘 $6b$，得到对角近对总数 $O_\epsilon(q(nRq^2+XH))$。两条对角线均决定各自完整四元组，不用假定 $y_{12}$ 与 $y_{21}$ 满足包含关系。此处可只对能出现目标 y 的块列计数，保证合并矩阵中所有值均在 $(0,X)$。

因此在 (F)、$n\omega=o(H)$、$R=o(H)$ 下，(163) 的真实内部 y 补全数在要求六段彼此相距大于 R 后仍为 $(\rho^4+o(1))Hb^2$，仅例外 $o(X)$ 个 y，选段版同样。特别 $H\asymp n$ 时，对每个好尺度 $q=o(n)$ 均可取 $q=o(R)$，不再需要 $q^2=o(n)$。由 (166) 对 $m=1$ 的抽取也只需此条件。尚需处理多条共用一个 y 的记录之间的第四角冲突，下一步结合 (169) 与逐窗筛选。

## 120. 第 120 轮：几乎每个根窗可共用接近间距上限次数 [引用外部定理的条件性推论]

取 §113 的 (F)、$n\omega=o(H)$、固定内部区间和选段下界，$2q+3\le R=o(H)$。固定任意 $\delta>0$。除去 $o(X)$ 个真实内部 y 后，其余任意两两相隔大于 R 的指定根窗，以及各自指定的正整数次数 $m_y$，只要
$$\boxed{\sum_y m_y\le c_\delta\frac{H}{R q^\delta},}\tag{172}$$
都能如 (164) 同时选取，每条的五个非共用段与所有其他段两两相距大于 R。对同一批非例外根，分别计每个根的可用记录，其不同第四角输出值至少 $\gg_\delta Hq^{1-\delta}$ 种。若 (172) 右侧小于 1，只保留 (171) 的内部计数和第四角种数结论。对任意 $\eta X$ 个内部真实根的集合，(165) 的可选重数范围亦放宽到 $1\le m\le c_\delta H/(R q^\delta)$，总记录数仍可达 $\asymp H/R$。

**证明。** (169) 用 $\delta/2$，$L=\lceil3q\rceil$，对固定 y 记 $E_y=\sum_v U(y,v)^2$，可取全部潜在记录（包括不命中者）。除 $O_\delta(Xq^{-\delta/2})$ 个 y 外
$$E_y\le H q^{3+\delta}.$$
与 (171) 及 (163) 筛出的根取交，每个至少有 $aHq^2$ 条内部合格记录，$a>0$ 固定。Cauchy 立即给第四角的不同值数下界。对任意 T 个长 $O(R)$ 的禁区，给定 y，若第四角与这些禁区相交，最多 $O(TRq)$ 种 v，故损失至多
$$O_\epsilon\left(\sqrt{TRq E_y}\right)\le O_\epsilon\left(Hq^2\sqrt{TR q^\delta/H}\right).\tag{173}$$
必须合并禁区再作一次 Cauchy。其余四类（另两输出、输入、单步）由 (161) 与 §114 至多损失 $O_\epsilon(TR q^2)$。先将指定根的 R 邻域列入禁区，再逐次加入所选记录的五个其他段的 R 邻域，始终有 $T\le6\sum m_y$，取 $c_\delta$ 小即可。自选根时，按 (166) 先保留一个有 $\ge aHq^2/2$ 条仍可用记录的根，(173) 只用于本根新增的禁区；以前其他根的禁区已在 (166) 中扣除，不能再计入 T。这样得到所说的 (165) 改进。

**所有多项式中间尺度。** 若 $H\asymp n$、$q\le n^{1-\alpha}$，$0<\alpha<1$ 固定，取 $\delta=\alpha/4$、$R=\lceil q n^{\alpha/4}\rceil$，则 $R/q\to\infty$，(172) 允许每个非例外根单独抽取 $\gg n^{\alpha/2}$ 条彼此分离的记录。该例包括 $q\ge\sqrt n$ 的可用范围。δ 固定后才令 n 趋大。

### 全局数学审计 24（第 116–120 轮）

1. **系数和尺度。** (167) 的 t 可以非零，§116 的合法 11 步例检验这一点。两个输出相等且新增步数相等才给相同的 t；若直接丢弃 d，秩坐标不能共用。(168) 三个圆周变量均取概率测度，积分后两个秩差相反，交换两对端点使系数相同；真实单步差重数为偶函数。$n/2$ 边界可能贡献两项，不能将正交性延伸到闭区间。能量引理 $\le (NH+2)J_P$ 是有限证明，$J_P\ll_\delta N^{3+\delta}$ 依赖外部定理；(171) 独立于这部分。
2. **跨块和冲突。** (169) 先在相同 d 层内按最外窗左端分块，再付一次 L 合并 d，不能反过来。$mH q^{4+\delta}/X\asymp H q^{3+\delta}$；(173) 用每个根的平方和，未假设 y 与禁区独立。同行两值相减决定列对，先前 §114 多付的一行可以用单步带宽消掉；相反方向的对角仍走行内平方和。选段只限制初始差，允许筛选，不增加上界。
3. **反向量级检验。** 未筛选的 (169) 有 §118 的同阶下界；当 $H\asymp n$ 时，第四角的 $\gg X/q^\delta$ 种真实值仍在 $O(X)$ 容量内，(172) 的次数仍低于单步给出的 $O(n/R)$。没有获得导致矛盾的常数。外部定理的 $\delta$ 损失不能随 n 任意消掉。根集合例外随步长集合及所选段改变，不能给每个根分别设置步集。
4. **首个未证步骤。** 所有分离等式仍把一个真窗表示成另一个真窗与远端单步之和。数量和位置的上界与 (163) 主项相容；还缺一个能将同一位置上的多个条件联系起来的估计。下一步从 (167) 被删去的内外窗嵌套关系出发，区分同一单步和不同单步的两份记录，检验非对角重数是否已由 (163) 强迫达到未筛选的能量阶。整段 (F)、§19 对角下界到碰撞、原题均未解决。

## 121. 第 121 轮：同一对真实输出的非对角重用及斜率分离 [条件性推论]

沿 §119 的 (F) 和内部合格记录，$H\asymp n$，取 $q\le n^{1-\alpha}$，$0<\alpha<1$ 固定。记 $A_d(y,v)$ 为只保留这些记录的 (169) 计数，$A(y,v)=\sum_d A_d(y,v)$。由 (163)、(171)，$\sum A\gg XHq^2$，$1\le y,v\le X$。固定 $(y,v,k)$ 唯一决定内外两窗，因而
$$\boxed{\sum_{y,v}A(y,v)(A(y,v)-1)\gg H^2 q^4.}\tag{174}$$
这是不同单步的有序记录对数，保留了嵌套与全部四角真实命中。确实由 Cauchy 得平方和 $\gg H^2 q^4$，而对角总量 $O(XHq^2)=o(H^2 q^4)$。截至此步无需外部定理，也没有保证两个单步秩距离大。

**按新增步数分离。** 取 $0<\beta<1/2$ 满足 $q^{1+2\beta}=o(n)$。对每个 y,v，用 $2ab\le a^2+b^2$，再用 (169) 的 $\delta=\beta/2$ 得
$$\sum_{y,v}\sum_{|d-e|\le q^{1-\beta}} A_d(y,v)A_e(y,v)\ll q^{1-\beta} nH q^{3+\beta/2}=o(H^2 q^4).\tag{175}$$
故 (174) 的量级保留在 $|d-e|>q^{1-\beta}$ 上。两条记录的新增步均值分别为 $(v-y)/d,(v-y)/e$，因 $d,e\le3q$ 且步均值至少 $n/2$，二者相差大于 $n/(6q^\beta)$。这里实际分开的量是新增两段的平均步值。

**转成秩间隔。** 令 $W=\lfloor n/q^{2\beta}\rfloor\gg q$。丢弃外窗左端秩 i 满足从 i 开始、向右 $3W$ 步（截到列尾）的步值极差至少 $n/(6q^\beta)$ 的记录。每个步值跳跃被计至多 $3W$ 次，故这样的 i 至多 $18Wq^\beta=o(n)$，每个 i 至多 $O(Hq^3)$ 条。先在**一次总数**中删除，再重作 (174)、(175)，仍有 $\gg H^2q^4$ 对。若两外窗左端相距至多 $2W$，全部新增步都落在较早者的 $3W$ 段中，矛盾。故两输入窗之间的距离也大于 W。该步与 (175) 的小量结论引用了 (169) 的外部输入。没有把删除一次和误当成二次和误差。

**反向检验。** `greedy_steps(64)` 有 $y=105,v=206$，两条 $(i',i,j,j',k)$ 为 $(0,2,4,5,36),(14,15,16,17,54)$，新增步数为 3 与 2，均为四角命中。未要求六段距离。表明两种不同新增步数本身无矛盾。下一步检查固定 $(y,v)$ 下，所选 k 能否集中到短步值带，特别是 $(v-y)/d$ 与内窗平均步值的有理逼近条件。尚未得到两个相同连续和的不同实现。

## 122. 第 122 轮：固定两输出时的单步短带筛 [条件性推论]

在 §121 中记内窗秩长为 h，新增步数 d，$\Delta=v-y$。按 §113 有 $h,d\asymp_\epsilon q$、$\Delta\asymp_\epsilon nq$。固定 $0<\eta<\gamma/3$，$0<\gamma<1$，假设 $q^{2+\eta+\gamma}=o(n)$。在全部 $\gg XHq^2$ 条合格记录中删去以下三类，损失 $o(XHq^2)$：

* 外窗步值极差大于 $q^{1+\eta}$。总跳跃至多 n，每个跳跃只影响 $O(q)$ 个外窗起点，坏起点 $O(n/q^\eta)$，每个至多 $O(Hq^3)$ 条。
* $\gcd(h,d)>q^\eta$。坏长对数 $\le\sum_{g>q^\eta}^{3q}\lfloor3q/g\rfloor^2\ll q^{2-\eta}$；固定 h,d，左侧新增长度 $O(q)$ 种，内窗起点和单步至多 $O(nH)$ 种。
* $A_d(y,v)>q^\eta$。由 (169) 取 $\delta=\eta/2$，删去的记录数 $O(nH q^{3-\eta/2})$。这一步引用外部定理。

对保留记录，给定 $(y,v)$ 及任意长 $n/q^\gamma$ 的步值带，带内记录数至多
$$\boxed{O_\epsilon(q^{1-\gamma+2\eta}).}\tag{176}$$
确实，内窗与新增步的均值均在同一外窗的步值范围内，故
$$|y-k-h\Delta/d|\le h q^{1+\eta}\le3 q^{2+\eta}.$$
所以 $h/d$ 位于长 $O_\epsilon(q^{-1-\gamma})$ 的区间。不同有理数间隔至少 $1/(9q^2)$，最多 $O_\epsilon(q^{1-\gamma})$ 种。每个最简比至多对应 $q^\eta$ 种 d，每个 d 又至多 $q^\eta$ 条。这个筛允许逐 $(y,v)$ 自选带，无需把 (150) 的例外集对带取并集。若直接忽略公因数，单个最简比可有 $\asymp q$ 种长度，不能得到该结论。

**结果。** 保留的 $\gg XHq^2\asymp X^2 q$ 条记录中，属于大小小于 $c q$ 的 $(y,v)$ 类的至多 $c X^2 q$ 条，取 c 足够小。又由 (169) 的第二式及 Cauchy，大小至少 $c q$ 的类有 $\gg_\delta X^2/q^\delta$ 个（每个固定 $\delta>0$）。每个这样的类的 k 至少占据 $\gg q^{\gamma-2\eta}$ 个宽 $n/q^\gamma$ 的等长格。下一步检查能否在同一类内同时分离单步、输入窗与两侧角的秩。

## 123. 第 123 轮：一对固定输出下，两侧角的短秩区间筛 [条件性推论]

沿 §122，再设 $q^{7+2\eta}=o(n)$，$V=n/q^{6+\eta}$，$W=\lfloor V/q^\eta\rfloor$，故 $q=o(W)$。取 (171) 的内部分离距离 $R=4W$。以下从一次总量中另删 $o(X^2q)$ 条记录。记 a 为左侧新增步数，右侧为 $d-a$。两侧角的值分别为 $y+$ 相应新增步之和。对任意一个侧角，令 $f=a/d$ 或 $(d-a)/d$，输出窗秩长为 s，第一步值为 b。由 §122 的输入极差限制及输出极差至多 V 时，有
$$|y+f\Delta-sb|\le 3q(q^{1+\eta}+V)\le 6qV.\tag{177}$$

**筛选。** 先要求 $\gcd(a,d)\le q^\eta$；坏 $(a,d)$ 有 $O(q^{2-\eta})$ 种，其余 h、起点和 k 至多 $O(qnH)$ 种。对两侧角各要求输出起点向右 $10W$ 步的极差至多 V（截尾），坏秩数 $O(nW/V)=O(n/q^\eta)$。每个坏起点至多 $O(q)$ 种输出值，每个值和 k 恢复该角的输入端点，两点未定，故损失 $O(nHq^{3-\eta})$。同样删除输入外窗左端与单步左端为坏秩的记录，分别每秩至多 $O(Hq^3)$ 与 $O(nq^3)$ 条。

再排除满足下式的 $(y,v)$ 类，其中常数 $C_\epsilon$ 足够大：
$$\exists\,1\le m\le 27q^3:\quad \|m y/\Delta\|_{\mathbb R/\mathbb Z}\le C_\epsilon q^3V/n.\tag{178}$$
固定 $\Delta\asymp_\epsilon X,m$，符合的 y 落在 $O_\epsilon(m)$ 个区间，总长 $O_\epsilon(X q^3V/n)$。连同端点舍入，坏类数为 $O_\epsilon(X^2 q^6 V/n+X q^6)=O_\epsilon(X^2 q^{-\eta})$。由 (169) 取 $\delta=\eta/2$ 后 Cauchy，损失 $O_\epsilon(X^2q^{1-\eta/4})$ 条。这里 $\Delta$ 取整数遍历，未把真实输出当作均匀随机变量。

**侧角结论。** 固定保留的 $(y,v)$。任意两条记录各任选一个侧角，若起点秩差至多 $5W$，则 $|b-b'|\le V$。由 (177) 消去 b，
$$|(s'-s)y+(s'f-sf')\Delta|\ll q^2 V.$$
若 $s\ne s'$，乘 $dd'/\Delta$，则 $m=|s'-s|dd'\le27q^3$ 满足 (178)，矛盾。故 $s=s'$；再由 (177) 直接相减，$|f-f'|\ll_\epsilon V/n<1/(9q^2)$，故 $f=f'$。固定 f 至多 $q^\eta$ 种 d，每 d 至多 $q^\eta$ 条记录。因此任一长 $5W$ 的秩区间中，至少一个侧角起点落入其中的记录至多 $2q^{2\eta}$ 条。该结论只用于通过全部筛选的记录，不限制一般合法列的每个 $(y,v)$。

## 124. 第 124 轮：两窗同时共用，另外四段跨记录全部分离 [引用外部定理的条件性推论]

沿 §123，取 $0<\eta<1/6$、§122 的 $\gamma=1/2$，$q^{7+2\eta}=o(n)$，$H\asymp n$。在 (F) 下，每个固定 $\delta>0$，有
$$\boxed{\gg_\delta X^2/q^\delta\text{ 对真实输出 }(y,v)，\quad\text{每对可共用 }\gg q^{1-2\eta}\text{ 次。}}\tag{179}$$
对每一对单独抽取，除共同的这两窗外，所有记录的输入块、单步和两个侧角窗全体两两相隔大于 $W=\lfloor n/q^{6+2\eta}\rfloor$，也与两根窗相隔大于 W。不同记录可同时要求 d 互异、$h/d$ 互异、两侧的新增比例在不同记录之间互不重合。这里 $W/q\to\infty$。

**证明。** §122 末的类数证明在 §123 的额外删除后仍成立。固定至少有 $cq$ 条记录的类。任一长度 $5W$ 的起点秩区间，输入块落入者至多 $q^\eta$ 条：其外窗左端与块首相差 $O_\epsilon(q)=o(W)$，全部新增步在较早外窗左端以后的 $10W$ 步内，均值之差至多 V，故 d 相同（不同 d 的均值至少相差 $n/(6q)$）。单步起点落入者至多 $q^{2\eta}$ 条：步值相差至多 V，由 §122 的近似，两个 $h/d$ 相差至多 $(V+6q^{2+\eta})/\Delta<1/(9q^2)$，故两比相同。两侧角合计至多 $2q^{2\eta}$ 条，由 §123。

选定一条后，与它四个非共用段任一相距至多 W 的记录，起点必落在相应段首左右 $2W$ 的某一个区间内，因为段长 $O_\epsilon(q)=o(W)$。故每次选取删去 $O(q^{2\eta})$ 条，涵盖不同段类型的交叉冲突。即使附加上述比例互异限制，每个指定比例也至多删除 $O(q^{2\eta})$ 条。两共同窗的全部距离由 (171) 取 $4W$ 已保障，贪心即得。没有要求不同根对之间同时分离。

**局限。** 这些分离记录有相同的 $y,v,\Delta$，每条将 $\Delta$ 表示为两段的和。若其中一段的值也相同，则其前缀端点由唯一性固定，另一段同理；这会大幅限制重用。下一步核查第三角重合的精确后果，以及两个可变侧角能否通过不同记录的配对重合。

## 125. 第 125 轮：固定两根后侧角组成匹配，分离重数至多线性 [已有严格数学证明]

任取正差唯一的前缀列。记 $u<i<j<t$，$y=S_j-S_i+k$，$v=S_t-S_u+k$，两侧角为 $y+A,y+B$，其中 $A=S_i-S_u,B=S_t-S_j$。给定 $y,v$ 和任意一个侧角 z，**不必指明左右**，至多有一条记录。确实 $z-y,v-z$ 就是无序的 $A,B$，由正差唯一性恢复两个不同真窗，按先后排序即恢复 $u,i,j,t$，再恢复 k。因此各记录的无序侧角对组成匹配；若要求四角命中，记 $D_+$ 为真实正差集，便有
$$2A(y,v)\le \#\{z\in D_+:y<z<v,\ y+v-z,z-y,v-z\in D_+\}.\tag{180}$$
另一方向，外窗秩长至多 L 且不同记录的外窗步区间两两不交时，若列严格递增，则 d 随外窗向右移动严格递减。否则后一个窗的新增步至少同样多且逐项更大，而新增和固定为 $v-y$。所以最多 $L-2$ 条（$2\le d\le L-1,L\ge3$）。此处不需命中或 (F)。不分离时即使固定 d 也有重复：`greedy_steps(64)` 上 $L=8$ 的 14098 条未筛记录，固定两根最大重数 4，固定两根与 d 最大重数 3，再固定一个无向侧角最大重数 1。

### 全局数学审计 25（第 121–125 轮）

1. **非对角项。** $H\asymp n$ 时 $XHq^2\asymp X^2q$，按 $X^2$ 个值对平方，得到 $X^2q^2\asymp H^2q^4$。固定 k 和两根唯一确定两输入窗，因此相同 k 项恰为一次总数。§121 的秩分离只对输入窗，不能套到单步或侧角。示例两条的四个输出分别为 $(105,170,141,206)$ 与 $(105,154,157,206)$，实际各有连续实现。
2. **算术筛。** §122 先删大公因数与大 $A_d$，两个 $q^\eta$ 因子来自不同来源。§123 消去局部步值时，$q^2V$ 乘 $dd'/\Delta$ 才得到 $O_\epsilon(q^3 V/n)$，再对 $O(q^3)$ 种 m 求和。整数区间端点误差 $O(Xq^6)$ 在 $q^{7+2\eta}=o(n)$ 下可吸收。只对总数用 Cauchy，保留的 $(y,v)$ 类无需逐个均匀。
3. **冲突及适用范围。** (179) 的四种非共用段交叉冲突统一按起点删去；同一个根对可自选各条记录，不同根对间没有分离保证。此证明使用 (F)、§113 的分块和 §118 的外部定理；不保证给定的好尺度满足 $q^{7+2\eta}=o(n)$。$\eta,\delta$ 必须先固定。§125 的 $L-2$ 与 (179) 还相容，(180) 右侧的平凡上界为 X，远大于 q。
4. **首个缺口。** 匹配中任意第三角恰好无法由两条记录共用；仍需证明合法性迫使匹配比 (179) 所需的更小，或利用很多不同根对之间的约束。下一步反向构造：使 d 依次递减、两新增段总和固定，检验单个根对能否达到 $\asymp q$ 次分离。整段 (F)、§19 到碰撞及 $f(n)=o(n)$ 均未解决。

**复核记录（§116–120）。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（4.33.0，`d8b18978322de05a8f3dba51ef03cf5461676c17`）已实测 `exit 0 theorems 119 requests 119 reports 119`，新增 `sameRankShift, stepBoundary, shortShiftKernel, twoBlockLoss, rootZoneLoss` 的 `#print axioms` 均为 `[propext, Classical.choice, Quot.sound]`。仅验证有限代数与有限和引理，未形式化外部凸曲线定理、完整计数、极限或原题。`python3 -B -W error experiments/erdos357/shift_energy_check.py` 全套通过；`rank_examples` 得 `(96,18,229641,73)`，依次为核测试组数、边界组数、不同分层键数之和、有非零秩差的组数；`nested_energy` 合计 `(59577,916,834)` 条嵌套记录、四角命中和自适应禁区测试。

## 126. 第 126 轮：相同新增总和、局部极差线性的输入包 [已有严格数学证明]

要反查 (179)，直接放大有理构造会丢失 §122 的整数极差 $\le q^{1+\eta}$。以下先处理输入，不放大包内步差。取大整数 b，$q=72b$，$\Delta=3bn$，$n\gg b^4$。对每个 $4b<d\le 4b+b/3$ 的奇素数设
$$a=(d-1)/2,\quad c=(d+1)/2,\quad h=11d+1,\quad C=32b,\quad G_d=13b+d.$$
构造长 $d+h$ 的严格递增整数包 $w_0,\ldots,w_{12d}$，使所有这些包的**包内非空连续和合在一起仍互异**，同时每包有
$$\boxed{w_{j+d}=w_j+C,\qquad w_d-w_a=G_d,\qquad \sum_{j<a}w_j+\sum_{j=a+h}^{d+h-1}w_j=\Delta.}\tag{181}$$
每包步值为 $\Delta/d+O(b)$，极差 $12C$。这是局部结论，尚未拼接包间窗口。

**构造。** 首 d 步先设为 $B+z_j$，其中 $z_j=3j$（$j<a$），$z_j=C-G_d+3(j-a)$（$a\le j<d$）。按第一式延伸。右侧 c 步较初始后 c 步向右移了 $11d+1$，故要求首 d 步之和为 $T_d=\Delta-11cC-G_d$。将 $T_d-\sum z_j$ 写成 $dB+r$，余数范围 $-1\le r\le d-2$。对 $0,a$ 以外的前 $|r|$ 个位置各加 $\operatorname{sgn}(r)$，再按周期延伸。调整不改变 $w_d-w_a$，两段内部间隔至少 2，分界和周期接头的余量均大于 2。由 $T_d/d=\Delta/d+O(b)$ 得步值结论。

**排除碰撞。** 同包或异包中长度为 l 的和均为 $l\Delta/d+O(b^2)$。不同 $l/d$ 的主项相距 $\gg n/b$，所以等和必有相同的长度比。同一包由严格递增即可。不同素数 d,e 只可能是 $l=td,l'=te$，$1\le t\le12$。从位置 s 起的长 td 和恰为
$$tT_d+C\big(st+d\tbinom t2\big).\tag{182}$$
由 (181) 每移一步增加 $tC$，故上式成立。等和时两式相减再除 t；因 d,e 均为奇数，$(d-e)(t-1)/2$ 是整数，故 $G_d\equiv G_e\pmod C$，不可能。素数个数 $\asymp b/\log b$ 仅在计规模时引用经典素数定理，有限构造和互异证明只用两两互素。

**失败对照。** 直接设 $w_j=(\Delta-1)/d-12d-11+2j$（令 $\Delta\equiv1\pmod d$）虽可保持同一新增和，但从 $s=(10d+12)/2$ 起的 $2d$ 步和恒为 $2(\Delta-1)$。改变周期增量使长 td 和按 (182) 落入不同余类，才消除这个冲突。下一步安排两根、单步、侧角及全部跨包窗口，同时核查 §113 的块偏移。

## 127. 第 127 轮：单对真实根可共用 $\gg q/\log q$ 次 [稀疏合法构造]

令 $\epsilon=4/9$，$q=72b$，$X=nq$，则 §113 的块长恰为 b。对每个充分大的 b 及任意预先给定的整数距离 R，所有充分大的 n（依赖 b,R）均有步在 $[n/2,n]$ 的合法列和两个内部真实窗 $y,v$，使 §126 每个 d 各对应一条 §113 向外四角记录。除了两个共同窗外，其余各段彼此及与两根相距大于 R。因而
$$\boxed{\text{单个根对的分离次数可达 }\gg q/\log q,\qquad \operatorname{osc}(\text{输入外窗})=384b.}\tag{183}$$
不同记录的 $d,h/d,a/d,c/d$ 各自互异，左右比例亦不交，且 $\gcd(h,d)=\gcd(a,d)=1$。对任意固定 $\eta>0$ 输入极差最终小于 $q^{1+\eta}$。这里只用素数定理计 d 的数目。

**包排序。** 设 $y=11\Delta+\lfloor1.34n\rfloor$，$v=y+\Delta$。设 (181) 的左、中、右三段和为 $A_d,I_d,B_d$。增加单步包 $k_d=y-I_d$，以及总和为 $y,v,y+A_d,y+B_d$ 的输出包（两根各一次），全部输出包均长 $39b$。直接有 $32bn<y<v<40bn$，四角均在 $XD$ 中，$D=[4/9,5/9]$。固定 b，令 n 增大，
$$k_d/n\to1.34-3b/d,\quad w_j/n\to3b/d,\qquad (A_d,B_d)/n\to 3b(a/d,c/d).$$
单步极限在 $[0.59,0.65]$，输入步极限在 $[0.69,0.75]$，输出步均值归一化极限在 $(0.84,0.97)$。每类内各包的极限均值不同，故可按均值排列，输入包按 d 递减。每两个包之间及首尾插入至少 $R+10b+10$ 个自由步，再调节每个输入包前的间隔步数，使外窗起点 u 有所需的模 b 余数。具体地 $i=u+a,j=i+h$，需 $i\bmod b\ge a-2b$ 且 $j\bmod b<b-(c-2b)$，共排除至多 $d-4b<b$ 种余数。这恰给出 §113 的 $-2,+2$ 偏移，并留有完整边块。取距离时可将输入扩到包含这些块的最小整块区间。

**整数规避。** 先在归一化极限中给每个输出包安排以该均值为中心的严格递增等差步，振幅小于最小包间隙的四分之一；在包间安排严格递增补步。每个输出包除末步外各步、所有补步分别在参考值附近的独立整数区间内选取，末步由总和确定。区间长度可取 $c(b,R)n$，$c(b,R)>0$ 足够小，舍入和总和的 $o(n)$ 偏差不影响严格不等式。取消交集后若两个不交非空窗等和，包含补步时系数非零；涉及输出包时，仅当每个输出包的系数向量为常向量才可能不含自由变量。这种情况下该包若出现必被整个取走。没有补步时两窗各自仅在一个包内；固定和只可能是整输出包、一个 $k_d$ 或输入子窗。整输出和两两不同且大于单步，单步互异且小于所有输入步。为排除整输出与输入子窗的碰撞，还要检验下面的算术条件。

**最后的固定和。** 整输出和除以 n 的极限为 $33b+67/50$、$36b+67/50$ 或 $33b+67/50+3b f$，其中 $f=a/d,c/d$。输入子窗极限为 $3bl/e$。所有 d,e 均是奇数，$3bl/e-3bf$（根窗可取 $f=0,1$）的分母为奇数，不能等于 $33b+67/50$。固定 b 只有有限种需要比较，故充分大 n 一致无等号。纯输入子窗已由 (182) 排除。于是每个剩余碰撞至少有一个独立变量系数非零，在上述整数盒子中比例至多 $O_{b,R}(1/n)$。对固定步数的全部窗口对取并，存在全列合法选择。没有在最后对全部步同乘放大因子。

**边界。** 可令 $R=R(b)$ 先任意增长，再取 n 使密度趋零。不保证 $R=\lfloor n/q^{6+2\eta}\rfloor$，也不保证 §123 的 (178) 排除、正比例根对、$H\asymp n$ 或 (F)。这个例子排除的是仅靠单对共用次数、输入极差和预定间距就能推出固定幂节省的路线。下一步检查构造可否同时安排多个不同根对，并查出无法外推到稠密列的定量原因。

**整数复核。** `double_root_witness(10,(41,43),100)` 在 $n=10^{15}$ 给 `(2,4583,10504236,111)`，枚举全列 10504236 个正差且全部不同，两根被两条记录共用，包含输入整块的最小距离 111。首次生成输出包时自由扰动全取非负，末步补差破坏递增，已改为零附近扰动并逐步检查。脚本只留保证本实例间距所需的补步。`side_matching` 同时核查三组未筛记录及 (180)。

## 128. 第 128 轮：同一组对数多个短平移及连续单步图样 [已有严格数学证明]

现在保留稠密列中单步的全部近邻。设 $H\asymp n$，$q\to\infty, q=o(n)$，给定任意一批至少 $c n^2q^3$ 条 §113 的命中记录（固定 $c>0$），每条只计一次。可由 (F) 下的 (163)、(171) 得到这样的批次，也允许先作 §122–123 的筛选。令 $0<\lambda<1$ 固定，$L=\lfloor\lambda\log_3 q\rfloor$。存在一对**共同的**整数集 $0\in S\subset P\subset[0,L)$，$|S|\gg_c L$，及
$$\boxed{\gg_c n^2 q^{3-\lambda}/L\text{ 条基记录}}\tag{184}$$
使每一条的单步 k 满足：从 k 到 $k+\max S$ 之间的全部真实步值恰为 $k+P$（取 $\max P=\max S$）；对每个 $s\in S$，保持输入四端点不变、把 k 换成 $k+s$ 仍在给定批次中。因此两根和两侧角全部同时平移 s。特别这些单步所在秩的相对位置也相同。

**证明。** 以固定输入四端点及长 L 的单步值格分行，行数 $O_\epsilon(nq^3\lceil n/L\rceil)$。删去记录数少于 $c' L$ 的行，取 $c'$ 足够小，仍有至少半数记录。每行至多 L 条，取首条为基记录。从首步到末步逐个整数标记为缺步、真实步但未入该行、该行有记录三种，尾部补缺至 L。至多 $3^L\le q^\lambda$ 种，故有共同图样如 (184)。尾部补缺不用于断言实际缺步。这一步不用独立性、外部凸曲线定理或对增长多个测试集应用 (150)。下步需防止同一角的短平移反复使用相邻输出窗。

## 129. 第 129 轮：短平移后的角若靠近，必须有相同的步数比 [已有严格数学证明]

沿 §123 的尺度 $q^{7+2\eta}=o(n),V=n/q^{6+\eta},W=\lfloor V/q^\eta\rfloor$。设基根为 $y,v$，$\Delta=v-y\asymp_\epsilon X$，不满足 (178) 的近有理条件。考虑同一根对下多条基记录及 $0\le s<L=O(\log q)$ 的实际平移。每个角标以
$$f=0,1,a/d,(d-a)/d$$
之一，假设输入极差至多 $q^{1+\eta}$，每个所用输出起点向右 $10W$ 步（截尾）的极差至多 V。对任意两个所用角，包括来自不同记录及不同平移者，有
$$\boxed{\text{起点秩差}\le5W\quad\Longrightarrow\quad \text{输出秩长相同且 }f=f'.}\tag{185}$$
证明与 (177) 的比较有两处变化。输出长度记为 l，首步值为 B。根角也写成 $y+f\Delta$ 的形式，平移 s 后四种角都满足 $|lB-y-f\Delta|\le6qV+L\le7qV$。因此近对满足 $|(l'-l)y+(l'f-lf')\Delta|\ll q^2V$，约分前可沿用原记录的分母 d，包括 $f=0,1$。如 §123 取足够大的固定 $C_\epsilon$，(178) 的排除给 $l=l'$，再用有理数间距得 $f=f'$。

若是同一基角的两个不同平移，则实际值相差小于 L；同长 l 窗移动一步至少增加 l，因为相隔 l 的两步之差至少是 l。这里 $l\gg_\epsilon q>L$，故这两个输出起点也不可能靠近。不同记录若共同使用同一根及同一平移，当然是同一真窗。只要剔除 $2a=d$、并让不同记录的两侧比例互不相等，就只剩这种指定重合，其他全部输出彼此远离。

**可用性。** §123 已筛侧角起点；对两根同样可先筛，每个坏起点至多 $O(q)$ 个真值，每值与 k 决定一对端点，另两点至多 $O_\epsilon(q^2)$ 种。$2a=d$ 在 $\gcd(a,d)\le q^\eta,\ d\asymp_\epsilon q$ 下自动排除。因 (184) 每个所用平移都属于筛后的批次，不需将 $o(1)$ 乘以 L。下一步计共同图样下仍有多少不同基根对及同时可用的记录。

## 130. 第 130 轮：大量根对共用同一组短平移和同一段步值图样 [引用外部定理的条件性推论]

取 §124 的 (F)、$H\asymp n$、$0<\eta<1/6$ 固定且 $q^{7+2\eta}=o(n)$。存在同一组 $0\in S\subset P\subset[0,C_\eta\log q]$，$\max P=\max S,\ |S|\gg_\eta\log q$，使
$$\boxed{\gg_\eta X^2/q^\eta\text{ 对基根 }(y,v)\text{ 各自有 }\gg_\eta q^{1-3\eta}\text{ 条基记录，全部允许 S 中的每个平移。}}\tag{186}$$
具体说，每条基记录保持四个输入端点，使用连续一段真实步值 $k+P$，对每个 $s\in S$ 以 $k+s$ 命中四角。每个基根对的全部记录共用 $2|S|$ 个根窗，其值为 $y+S,v+S$。每条基记录另有一个输入块、一个连续单步段和 $2|S|$ 个侧角窗。按此列举的所有区间两两秩距大于 $W=\lfloor n/q^{6+2\eta}\rfloor$。不同基根对之间不要求联合分离。

**证明。** (171) 先取 $R=4W$ 并作 §122–123、§129 的全部筛选，保留 $\gg n^2q^3$ 条记录。以 $\lambda=\eta/4$ 取 (184)。每个基根对记基记录数为 M；$\sum M\gg X^2 q^{1-\lambda}/L$。丢掉 $M<c q^{1-\lambda}/L$ 的类，取 c 足够小，仍有该阶下界。由 (169) 取 $\delta=\eta/4$，$\sum M^2\ll X^2 q^{2+\delta}$，故保留的类数 $\gg X^2 q^{-2\lambda-\delta}/L^2\gg X^2/q^\eta$。

在每一类内独立选择。单条基记录的输入块与单步段对每个输出都已分离：对应平移有 (171)，整个单步段秩长至多 L。该条内部所有输出间用 (185) 及其后同基角的论证。任意长 $5W$ 的起点区间中，输入块或单步段起点在其中的记录至多 $O(q^{2\eta})$ 条，由 §124 对基记录的估计。任意一个平移侧角起点在其中的也至多 $O(q^{2\eta})$ 条，因为 (185) 强制同一比例，所对应的 d 至多 $q^\eta$ 种，每 d 在**基根对**上至多 $q^\eta$ 条；不对 s 逐个求和。每选一条，用其 $2+2|S|$ 个非共用段周围的禁区删去至多 $O(Lq^{2\eta})$ 条，同时删去比例重合者（如 §124）。每个基根对最后至少选出
$$\gg q^{1-\lambda-2\eta}/L^2\gg q^{1-3\eta}$$
条。整个证明只用了固定参数的 (169) 及一次 (171)，没有对增长的平移数套用独立性。

### 全局数学审计 26（第 126–130 轮）

1. **独立核对输入包。** (181) 按零起点，删去最初的后 c 步再加回平移 $11d+1$ 的 c 步，增量为 $11cC+w_d-w_a$。式 (182) 中 $t$ 可偶，除 t 后靠 $d-e$ 为偶保证模 C 比较。等差包反例中 $s=5d+6$，$s+2d\le12d+1$。周期包的步值极差恰为 $12C$，不靠放大取得互异。所有包内不同长度的冲突与跨包的自由变量规避是两步不同的论证。
2. **构造的量词。** 固定 b,R 后才令 n 足够大，输出包总和固定，不能将末步也当成独立变量。§127 的有理常数使根比接近小分母有理数，未通过 (178) 的筛；间距不能依赖 n 任意增长。素数定理只用于规模下界。未构造正密度反例。
3. **主项与删除。** (184) 一行保留一条基记录，损失 L 和 $3^L$，未声称所有单步平移都命中。先筛所有坏位置再提取共同图样。每个被选平移的输入均相同，单步段只计一次；不同平移的根实际窗不同，不能把同一基根重复当作额外分离的真窗。$|S|\to\infty$ 的损失已经计入贪心，(185) 的 $O(\log q)$ 误差被 $qV$ 吸收。外部依赖仍为 (169) 中的严格凸曲线三重和界。
4. **反向容量及缺口。** 每个基根对所选各段占用的间距预算为 $O(q^{1-3\eta}W\log q)=o(n)$（取结论保证的条数）；不能按所有基根对同时收费。一个连续步段的窗口和可写成 $t k+\sum_{p\in J}p$，J 为 P 中连续的 t 项。不同记录的 k 不同，平移共用本身不强迫这些和相等。下步利用真实连续步段在多种 t 下的正差唯一，检验共同图样的出现次数能否与 (184) 同阶，尤其保留随基根对变化的 $k=y-I$。整段 (F) 未排除，§19 对角质量到实际碰撞仍缺证明，原题未解决。

**形式化复核（§121–130）。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（Lean 4.33.0，`d8b18978322de05a8f3dba51ef03cf5461676c17`）实测 `exit 0 theorems 124 requests 124 reports 124`，逐名一致。新增 `recoverWings, packetSeries, packetResidue` 的 `#print axioms` 为 `[propext, Classical.choice, Quot.sound]`，`packetParity, shortTranslate` 为 `[propext, Quot.sound]`。分别验证无向第三角恢复、等差求和、余类排斥、奇偶分母和同长短移位排斥。未形式化完整稀疏构造、(174)–(186) 渐近结论或原题。

## 131. 第 131 轮：同一基根对的短步段与输入子窗自动避碰 [已有严格数学证明]

复查 §130 的预期冲突，发现 (178) 的排除本身挡住了这条路线。固定一个基根对及 §130 的所选记录，仍要求各记录 $h/d$ 互异。**不假设整列正差唯一**，只保留各段步值严格递增、范围、局部极差、等式、比例及近有理筛。记 $J$ 为某条记录的 $k+P$ 中长 t 的非空连续子窗，$T$ 为任意记录的输入外窗内长 l 的非空子窗。则对所有充分大 q，
$$\boxed{\text{所有 J 的和互异，且任一 J 与任一 T 的和不同。}}\tag{187}$$
确实，以 $\Sigma$ 表示和，$t\le L=O(\log q),l\le3q$，由 §122
$$\Sigma J=t y-t(h/d)\Delta+O(tq^{2+\eta}),\qquad \Sigma T=(l/e)\Delta+O(q^{2+\eta}),$$
其中 e 为 T 所属记录的新增步数。第一式用了所有偏移均小于 L；第二式用该输入包中每一步与新增均值之差至多 $q^{1+\eta}$。若 J 与另一 J 或 T 等和，将两式之差乘 $de/\Delta$，记对方 y 的系数为 $t'$（T 取零）。若 $t\ne t'$，则 $m=|t-t'|de\le 27q^3$ 且
$$\|m y/\Delta\|\ll_\epsilon Lq^{3+\eta}/n=o(q^3 V/n),$$
与 (178) 的排除矛盾，因 $V\gg q^{1+\eta}$。若 $t=t'$，只剩另一个 J，两个 $h/d$ 相差至多 $O_\epsilon(q^{2+\eta}/\Delta)=o(q^{-2})$，必相等。因此在同一记录中，同长严格单调即可。此处并未声称 T 与 T 之间也自动避碰。下一步检查输出真窗的真子窗，因约分时还要付输出秩长这一分母。

**实验复核。** `python3 -B -W error experiments/erdos357/shift_energy_check.py` 更新至 §130 的全套回归实测通过。`side_matching` 给 `(3234,2,2,1),(14098,4,3,1),(32130,4,3,1)`，顺序为总数、两根最大重数、再定 d、再以无向第三角替代 d；`double_root_witness` 得 `(2,4583,10504236,111)`。`translated_rows` 的 12 组测试合计 `(3761,52,62,264)`，即非空行、各组图样种数之和、含多个命中的行及逐角短平移比较。`packet_control` 复现等差输入的重复和 `352600000000`。这些实验未验证 (F) 或渐近存在性。

## 132. 第 132 轮：输出子窗与另两类子窗的碰撞也可预先排除 [条件性推论]

§130 可保持原尺度和数量级，再要求所有输出窗的**窗内**极差至多 $q^{1+\eta}$，并排除
$$\exists\ 1\le m\le C L q^3:\qquad \|m y/\Delta\|\le C_\epsilon Lq^{4+\eta}/n.\tag{188}$$
这里及下节均取足够大的固定常数。极差筛每个输出位置仅向右看 $3q$ 步，按 §123 的总跳跃和坏秩损失计费。按 (178) 的逐整数 $\Delta$ 计数，坏根对比例至多
$$O_\epsilon(L^2q^{7+\eta}/n+L^2q^6/X)=o(q^{-\eta/2}).$$
由 (169) 取 $\delta=\eta/4$ 后 Cauchy，删去 $o(X^2 q)$ 条。仍然先筛再用 (184)，无需对 S 一致的额外估计。

每个带比例 $f=a_*/e$、秩长 l 的输出窗内，任一长 u 的非空子窗 O 满足
$$\Sigma O=(u/l)(y+f\Delta)+O_\epsilon(q^{2+\eta}).\tag{189}$$
因为整窗近似见 (177) 之前的输入极差估计，平移 $<L$，窗内每一步与均值之差至多 $q^{1+\eta}$。与 §131 的 J 或 T 比较等和，令 d 为所比较记录的新增步数，乘 $led/\Delta$。y 的系数乘 $led$ 后为 $(u-tl)ed$（T 取 $t=0$），绝对值至多 $O(Lq^3)$；所有 $\Delta$ 项化为整数，误差 $O_\epsilon(Lq^{4+\eta}/n)$。由 (188) 排除，必有 $u=tl$。T 不可能；J 必有 $t=1,u=l$，而整输出窗值 $\gg_\epsilon X$ 大于任何单步。故这些碰撞在局部条件下自动不发生。只剩同类的输入与输入、输出与输出，以及跨越所指定段的长窗。

## 133. 第 133 轮：输出之间只剩同一基角的相同比例子窗 [条件性推论]

再限 $q^{9+2\eta}=o(n)$。先从基根对中排除
$$\exists\ 1\le m\le C q^4:\qquad \|m y/\Delta\|\le C_\epsilon q^{5+\eta}/n.\tag{190}$$
坏类比例 $O_\epsilon(q^{9+\eta}/n+q^8/X)=o(q^{-\eta})$，与 §132 相同顺序筛选。给两个输出子窗套用 (189)，若等和，乘 $ll'ee'/\Delta$，(190) 强制 $(ul'-u'l)ee'=0$。于是 $u/l=u'/l'$，再得
$$|f-f'|\ll_\epsilon q^{3+\eta}/\Delta=o(q^{-2}),$$
故 $f=f'$。在 (186) 的比例互异选择下，这两个输出必来自同一基角。相同平移时为同一窗内同长，必重合。不同平移时不能都为整窗，故只可能是**相同真分数**的两个子窗，分数的分母整除 $\gcd(l,l')$。这些推论本身不用所有连续和互异。

**反向设计。** 对同一基角的每个平移分别指定不同素数为输出长度，则共同分数只能为 1，且整窗和不同。从而 (187)–(190) 已排除除输入包之间以外的所有单包内冲突。输入包由 (181) 提供。这解释了为什么引入更强的近有理排除在碰撞方向可能适得其反。下一步同时实现连续的短平移、窄输出极差和多个共同根对，避免靠无限放大局部间隔解决整数问题。

## 134. 第 134 轮：任意预定多对根、共同连续平移和窄整数包 [稀疏合法构造]

固定 $0<\eta<1/6$，沿 §127 的 $b,q,\Delta,\epsilon$。对每个充分大的 b，令 $\mathcal D$ 为 §126 的素数集，$p_0,\ldots,p_{M-1}$ 为 $[39b,40b]$ 的全部素数。对任意预先给定的正整数 B,R，所有充分大的 n（依赖 $b,B,R$）存在合法列，具有
$$\boxed{B\text{ 对基根，共用同一组 }|\mathcal D|\asymp q/\log q\text{ 个输入包，且 }S=P=[0,M)\cap\mathbb Z,\quad M\asymp q/\log q.}\tag{191}$$
各根对有相同差 $\Delta$，每对每个 d 都能使用全部平移。除明确共用的包外，所有指定包彼此距离大于 R。输入和输出包极差均为 $O(q)$。可要求各基根对通过 (178)、(188)、(190) 的排除，后两式中的 L 可用 M。这里只用经典素数定理计规模。未要求 §123 的长 $10W$ 局部控制、依 n 增长的 W 或 (F)。

**选根。** 在 $(1.33,1.34)$ 取 $\theta_1,\ldots,\theta_B$，使它们与 1 在有理数上线性无关，且 $11+\theta_j/(3b)$ 到 (178) 的坏集有正距离。确实对固定 m，坏参数长度 $O_\epsilon((1+b/m)q^{-3-\eta})$，求和至 $27q^3$ 为 $o(1)$；去掉有限个闭区间后仍有开区间，依次避开可数个参数。令 $y_j=11\Delta+\lfloor\theta_j n\rfloor$，$v_j=y_j+\Delta$。固定 b 时 (188)、(190) 右端趋零，左端对每个有限候选 m 有非零极限。这一选择只在实数中区分有限个归一化极限，最后所有步皆为整数。

**实作。** 保留 §126 的每个输入包一次。对每个 j,d 插入一个 M 步包 $k_{jd}+[0,M)$，$k_{jd}=y_j-I_d$。对每个 j，每个基角（两根各一次及各 d 的左右角），每个 $0\le s<M$ 插入一个长度 $p_s$、总和为基角值加 s 的输出包。总和 $Z=p_s D+r,0\le r<p_s$ 时，取第 $0\le i<p_s$ 步为
$$D+2i-(p_s-1)+1_{i\ge p_s-r}.$$
严格递增、总和 Z、极差小于 $2p_s$。归一化包均值的三个范围分别为输入 $3b/d$、短步 $\theta_j-3b/d$、输出 $(33b+\theta_j+3bf)/p_s$。分别位于 $[0.69,0.75]$、$(0.57,0.65)$、$(0.82,0.97)$（充分大 b）。同类内由参数独立、$f=0,1,a/d,c/d$ 互异及各 $p_s$ 互异，均值极限也两两不同，可以按序排列并如 §127 对齐输入块。

**全窗核查。** 固定 b,B,R，若两个非空包内窗的和除以 n 后极限不同，充分大 n 时不能相等。极限为各包上述极限均值乘以窗长。纯输入冲突已由 (182) 排除。其他碰撞由 $\theta_j$ 系数可知必须使用同一个 j；短步包的系数为正整数 t，输出为 $u/p_s\in(0,1]$。二者相同只能为 1，此时一边为单步，另一边为整输出，不可能。两个短步包的 t 相同还需 d 相同，同一包同长即唯一。两个输出必须有相同的 $u/p_s$ 和 f，属于同一基角；若 s 不同，则互素性强制两个整窗，实际总和相差非零的 $s-s'$。其余为同一包同长。包间依 §127 插入独立整数补步，每个等和事件在消去公共段后若仍涉及补步，其概率 $O_{b,B,R}(1/n)$；否则已核查。故全列可合法，且没有放大任何包内的步差。

**边界。** (191) 允许 B 任意大但先于 n，不能取 B 为 $X^2/q^\eta$；所有基根对同差，且每个指定输出另建一个包。下一步定量核查 (186) 若也逐对另建包，至少要重复使用多少输出端点。

## 135. 第 135 轮：固定总和的两侧都必须大量重用，环上出现乘积约束 [条件性推论]

取 §130 的假设，$\lambda=\eta/4$，从 (184) 的基记录出发。可事先要求 $|d-2a|\ge c_0 q$：不满足的 $(a,d)$ 只有 $O(c_0 q^2+q)$ 种，各有 $O(nHq)$ 条，取固定 $c_0>0$ 足够小仍保留正比例。对每个 $N=y+v$ 建二部图，左顶点是无序根对，右顶点为无序侧角对，边是一条基记录。两边都按值对标记，均为和 N 的互异真窗对；由 (180) 是简单图。对同一 N 的每个顶点定义 $D$ 为该对中大数减小数，不同同侧顶点的 D 互异。

**两侧最低度。** 保持 (184) 同一个 $P,S$，至少 $\gg_\eta X/q^\eta$ 种 N 各有非空子图满足
$$\boxed{\text{两侧最小度}\ \gg_\eta q^{1-\lambda}/L,\qquad L=\lfloor\lambda\log_3 q\rfloor.}\tag{192}$$
在所有图中反复删去当前度低于 $c q^{1-\lambda}/L$ 的点，因顶点总数至多 $2X^2$，选 c 小仍有 $\gg X^2 q^{1-\lambda}/L$ 条边。若只剩 Z 种总和，左顶点至多 ZX 个，由 (169) 取 $\delta=\eta/4$，边数平方至多 $O_\eta(ZX\cdot X^2 q^{2+\delta})$。于是 $Z\gg X q^{-2\lambda-\delta}/L^2\gg X/q^\eta$。此处尚未在每个左顶点内作 (186) 最后的贪心；不能把 (192) 的全部边同时当成分离记录。

**环上有理数。** 每条边从左到右有 $D_L=\Delta$，$D_R=|A-B|$（两新增和差），故
$$D_R/D_L=r_e+O_\epsilon(q^{1+\eta}/n),\qquad r_e=|d-2a|/d\gg_{c_0}1.$$
在任意固定长度 $2t$ 的简单环上，两种交替边的实际比值乘积相同。对应的 $r_e$ 乘积相差 $O_{t,\epsilon}(q^{1+\eta}/n)$，不同则相差至少 $(3q)^{-2t}$。因此
$$\boxed{q^{2t+1+\eta}=o(n)\quad\Longrightarrow\quad\prod_{j=1}^t r_{e_{2j-1}}=\prod_{j=1}^t r_{e_{2j}}.}\tag{193}$$
这并不先验禁止该环。最低度至少 2 确实迫使有环，但由广度优先搜索至多保证长度 $2(\lfloor\log(2X)/\log(D_{\min}-1)\rfloor+1)$（若无这么短的环，到该深度的最短路树有超过 $2X$ 个点）。这比 (193) 可保证的尺度长；也不能对增长 t 直接套固定 t 的误差。

### 全局数学审计 27（第 131–135 轮）

1. **误差及分母。** (187) 乘 $de/\Delta$，(188) 乘 $led/\Delta$，(190) 乘 $ll'ee'/\Delta$，分别付出二、三、四个秩长。后两处必须先将输出自身极差压回 $q^{1+\eta}$；$10W$ 步的 V 界不足。筛选在 (184) 之前完成。§133 需要更小的 q，(192) 并不需要该加强。
2. **反向检查。** (191) 的输出按每个平移 s 选素数长度，允许不同基角使用同一长度，因为它们的归一化极限有不同系数。$S=P$ 连续并不意味着输入或输出的实际位置连续；各个 k 段自身严格递增。包数可以随 b 增长，但要在取 n 前固定，未给密度。§134 的每个根对的侧角都单独建包，无法直接实现 (192) 的双侧最低度。
3. **全局缺口。** 对固定总和的图，(192) 在 (F) 下强迫右侧同样高重用，已超出单独加大共享一对根的次数。真实秩结构对右侧的两个输入窗是交叉的，不能用 §112 的外窗相交性。下一步保留有符号长度差 $d-2a$ 和输入的局部极差，检验能否从右侧也恢复 (169) 的分层能量或单个标签的重数限制，继而约束 (193) 的相容性。整段 (F)、固定对角下界到碰撞及原题仍无完整证明；未得到正密度反例。

**整数实例。** `translated_witness()` 取 $n=10^{14},b=10,d=41,43$，两个基根对、两个输入包、$P=S=\{0,1\}$。输出长度为互素的 391 与 397（391 为合数），共 8 条实际四角记录。单独测试与 `python3 -B -W error experiments/erdos357/shift_energy_check.py` 全套均得 `(2,2,2,8,11735,68860980,31)`。核查了块偏移、每个角的指定实现、步长与间距，全列 11735 步，按差值大小分带排序、计数，68860980 个正差均不同。有限例直接选整数，未要求渐近近有理筛或 (F)。

## 136. 第 136 轮：交叉两角的有符号分层能量 [引用外部定理的推论]

设 m 步严格递增，$n/2\le a_i\le n$，$1\le Q\le m$，外窗长至多 Q，极差至多 $KQ$，$K\ge1$。沿 §125 记 $x=S_j-S_u+k,z=S_t-S_i+k$，$e=(j-u)-(t-i)=2a-d$。对 $|e|\ge cQ$ 的记录，$c>0$ 固定，记给定 $(e,x,z)$ 的重数为 $B_e(x,z)$。允许任意删去部分记录，k 取自任意 H 元真实步集。任意固定 $\delta>0$，
$$\boxed{\sum_{e,x,z} B_e(x,z)^2\ll_\delta(1+K/c)mH Q^{3+\delta}.}\tag{194}$$
没有用 (F) 或正差唯一。关键是换掉 §118 的相交论证。给定 $(e,x,z)$，外窗首步 w 满足
$$|(x-z)-e w|\le d KQ\le KQ^2,$$
因为中间 h 步相消。故任意两个候选首步值相差至多 $2KQ/c$，首步秩差也至多此数。按 $\lfloor u/Q\rfloor$ 分组，每个键至多跨 $2+2K/c$ 组。各组前缀点数至多 $2Q+1$，平方展开时两条记录的两个交叉窗分别产生相同的秩差与相同的值差 $k'-k$。与 (167) 相同，去掉位置限制后由 (168) 每组至多 $O_\delta(HQ^{4+\delta})$。跨组 Cauchy 即得 (194)。即使 $e\ne0$ 也不能直接断言外窗相交：`greedy_steps(64)` 的 $(u,i,j,t,k)=(0,2,3,6,32),(6,7,8,10,54)$ 同给 $(x,z,e)=(131,174,-1)$，外窗步区间不交。这里只检查输入，不要求输出命中。

**用于 (192)。** 取 $Q=3q$，固定充分大的 K，预先删去极差超过 $KQ$ 者，按总跳跃至多损失 $O(nHq^3/K)$ 条。再令 $\gcd(a,d)\le G$，取固定充分大的 G，§123 的首项筛损失 $O(nHq^3/G)$。仍保留正比例。取 $|e|\ge c_0 q$ 如 §135，(194) 用 $\delta=\eta/2$ 删掉 $B_e(x,z)>q^\eta$ 的全部记录，损失 $O(nH q^{3-\eta/2})$。由 (169) 对左侧也作相同筛选。以上均在 (184) 之前，故 (192) 仍成立。每个有理标签 $r=|e|/d$ 在一个左顶点或右顶点上的重数均为 $O_G(q^\eta)$：$\gcd(e,d)\le2G$，给定约分比则 $d,|e|$ 至多 $2G$ 种，右侧另计交换方向。于是两侧每点都至少出现 $\gg q^{1-5\eta/4}/\log q$ 个不同标签。下一步检查大量互异标签能否迫使短环有非平凡乘积差，注意同一标签在不同顶点仍可重复。未排除 (F)。

**复核记录（§131–136）。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（4.33.0，`d8b18978322de05a8f3dba51ef03cf5461676c17`）去掉未用假设后无警告，实测 `exit 0 theorems 130 requests 130 reports 130`。`roundedTail, roundedPacket, equalFractionWindow, squareCycle, signedLocalization` 的 `#print axioms` 为 `[propext, Classical.choice, Quot.sound]`，`roundedStrict` 为 `[propext, Quot.sound]`。只覆盖平衡整数包求和与单调、互素分母、四环实际比值及有符号定位代数，未形式化完整图估计、极限、外部定理或原题。`python3 -B -W error experiments/erdos357/shift_energy_check.py` 全套通过，`signed_layers` 得 `(2464,2337,0),(10944,9994,66),(25056,22863,364)`，分别计非零有符号差记录、不同键和有不交见证的键。

## 137. 第 137 轮：两侧标签无重复且所有环满足乘积式仍可有线性度 [松弛模型反例]

检验 (193) 能否只凭最低度和标签多样性导出矛盾。令 $q=72b$，$n/b^3\to\infty$。以下没有真实前缀。对 $70bn\le N\le71bn$ 中每个偶整数，造总和 N 的整数对图，左右各 $\asymp X$ 个顶点，最低度 $\gg q$，每点所有标签互异，每个环均精确满足 (193)。甚至可要求作为两侧差值的整数 $D_i,E_j$ 满足
$$\boxed{0<(i/j)D_i-E_j=200b^2+O(1),\qquad r_{ij}=i/j.}\tag{195}$$
此处固定 i 时各边的 $d=j$ 互异，固定 j 时各边的 $e=i$ 互异。偏差方向与左新增步均值较小一致，量级也与严格递增相容。

**构造。** 取奇整数 $0.50b\le i\le0.53b,\ 4b\le j\le4.1b$，从完全二部图删掉 $\gcd(i,j)>G$ 的边。由 $\sum_{g>G}\lfloor5b/g\rfloor^2\ll b^2/G$，固定 G 足够大仍有 $\gg b^2$ 条边。删低度顶点得到最低度 $\gg b$ 的非空子图。令 $0\le t\le\lfloor n/10^5\rfloor$，每个 t 复制一份，取
$$T=1.5b^2n+20bt,\qquad D_i=2\lfloor T/(2i)\rfloor,\qquad E_j=2\lfloor T/(2j)\rfloor-200b^2.$$
将左右顶点分别标成 $(N\pm D_i)/2$ 及 $(N\pm E_j)/2$ 的无序值对，全部在 $[32bn,40bn]$。同一索引相邻 t 使未舍入差值增加至少 $20/4.1>4$；不同索引间距至少 2，$T$ 的总变化至多 $0.0002bn$，小于索引增加 2 在固定差值下所需的变化（至少 $0.7bn$），故两侧各自无重复。两侧差值范围也不交。直接得 (195)。沿环交替相乘，每个顶点的索引各出现一次，故乘积恒同。所有 N 合计 $\asymp X^2 q$ 条边。

令 $a=(j+i)/2,c=(j-i)/2,A=(D_i+E_j)/2,B=(D_i-E_j)/2$，则 $A+B=D_i$ 且
$$B/c-A/a=\frac{j}{2ac}\big((i/j)D_i-E_j\big)\asymp b>0.$$
例如 $b=1000,n=10^{18},t=0$ 时取上述两区间的素数，直接整数比较 60 对全部满足 $80b<B/c-A/a<120b$。这一步只核算均值。尚无同一合法步列中的真实 A,B、内窗和与单步 k、全部输出的连续实现，也没有稠密反例。故若继续图路线，必须再加真实等式 $N=(2h+d)D_i/d+2k+O(q^2)$（输入极差 $O(q)$ 时）或不同边之间的端点约束；只求更多短环无法排除该模型。

## 138. 第 138 轮：跨总和的同一差值对只能在一个短区间中出现 [已有严格数学证明]

将 §135 的各图合并，忘掉总和 N，只记录两侧顶点各自的正差 $D=v-y,E=|x-z|$，其中 $x,z$ 为侧角。令 $\mathcal N(D,E)$ 为出现过这条边的所有 N。对任意合法步列和固定真实单步集 $\Lambda$，若该集合非空，则存在**唯一**输入四元组和内窗和 I，使
$$\boxed{\mathcal N(D,E)\subset D+2I+2\Lambda,\qquad |\mathcal N(D,E)|\le H,\quad \operatorname{diam}\mathcal N(D,E)\le n.}\tag{196}$$
事实上 $\{A,B\}=\{(D+E)/2,(D-E)/2\}$。恢复两个正差的前缀端点，按秩排序得到输入左右新增段，中间开口给唯一 I；$N=D+2I+2k$。同一 N 也至多一条记录。因此若外窗极差至多 $Kq$，从 $|I-hD/d|\le hKq$ 得 $|N-(2h+d)D/d-2k|\le2hKq$，而且 h,d 均已固定，不能随 N 重选。

**两种量级。** 一般有 $O(nq^3)$ 种 $(D,E)$，因为外窗左端有至多 n 种，其他三个端点各 $O(q)$ 种。在 (F)、$H\asymp n$ 下，(163)、(171) 给 $\gg n^2 q^3$ 条记录，所以 $\gg nq^3$ 种不同 $(D,E)$ 各有 $\gg n$ 个 N。这里取筛选图样之前的一次总量，未引用外部定理。即使只用 (192) 修剪后留下的边，也需 $\gg nq^{3-\lambda}/L$ 种 $(D,E)$。反查 (195)，全部 N 合计只有 $O(nq^2)$ 种 $(D_i,E_j)$，每一条都横跨长 $\asymp nq$ 的 N 区间。任何真实合法子族至多保留 $O(n^2q^2)$ 条，只占 $O(1/q)$。这是对 §137 **特定模型**的排除，不是对 (F) 的排除。下一步检验在固定更细的差值信息时，真实内窗位置还能提供哪些同时约束。

## 139. 第 139 轮：忘去总和后按两个新增长度的联合能量 [引用外部定理的推论]

固定 $K\ge1,\sigma>0$，外窗长至多 Q、极差至多 $KQ$，左右新增段各长 a,c，$|a-c|\ge\sigma Q$。只计输入四元组，不再把同一组端点的不同 k 重计。记 $F_{a,c}^{\pm}(w)$ 为 $A\pm B=w$ 的重数，允许任意筛选。则
$$\boxed{\sum_{a,c,w} F_{a,c}^{\pm}(w)^2\ll_\delta(1+K/\sigma)m Q^{3+\delta}.}\tag{197}$$
加号无须长度差限制，且可去掉 $K/\sigma$ 项及极差限制。证明：加号用 §118 的相交性，减号用 §136 的首步定位。分组后在同一组的 P 内，两个相同 a 窗的值差为 u，两个相同 c 窗的值差必为 $\mp u$。故该组全部键的平方和至多 $\sum_u C_P(0,u)^2$（反转两解次序使符号相同）。§117 的 (168) 取单步集合并不能直接给这个量，因为只剩 $u=0$；这里改取秩方向正交。

具体地，$C_P(0,u)$ 是 $g(\theta)=\int |F(s,\theta)|^4 ds$ 的第 u 个系数。由 Parseval 与 Cauchy，
$$\sum_u C_P(0,u)^2=\int g^2\le\int\left(\int |F|^2ds\right)\left(\int |F|^6ds\right)d\theta=|P|J_P.$$
因各前缀秩不同，第一个括号恒等于 $|P|$。再引 §25 的严格凸曲线定理、乘组数 $O(m/Q)$ 及跨组损失得 (197)。此处对任意 q 有效，不需 $q^2=o(n)$。也可独立检查：$C_P(0,u)$ 的零秩差条件决定第四点的秩，故每个 u 按第四点 Cauchy，平方和计成至多 $|P|$ 倍的两组三点等秩等值（将负项移到另一边）。

**投影图。** 在 §138 的 $\gg nq^3$ 个各自支持 $\gg n$ 种 N 的差值对上，先如 §136 筛极差、长度差与 $\gcd(a,d)\le G$，可在按 N 分出高重数类之前完成。以 D,E 为顶点有 $O(X)$ 个点和 $\gg Xq^2$ 条不同边。对任意固定 $0<\xi<1$，(197) 取 $\delta=\xi/2$，删去任一侧 $F_{a,c}^\pm>q^\xi$ 的边，损失 $O(nq^{3-\xi/2})$。再删低度点，得到
$$\boxed{\text{两侧最低度}\gg q^2,\qquad\text{每点有}\gg_\xi q^{2-\xi}\text{ 种不同的 } |a-c|/(a+c).}\tag{198}$$
因比值与 $\gcd(a,c)\le G$ 确定有序长度对至多 $O(G)$ 种，E 侧另计正负。这里的顶点是**差值**，非 §135 中总和固定的一对输出；每条边均保留自己的许多 N，邻边并不保证有公共 N。下一步独立核查该图短环的可用长度和单标签多重度，检查能否产生尺度矛盾。

## 140. 第 140 轮：同时保留总和公式、单边有序实现及平方级度数的模型 [松弛模型反例]

取 $q=72b,n/b^3\to\infty$。如下整数模型同时有 (196) 的精确总和公式、(198) 的度数、每点每个有理标签有界重数、(193) 适用范围内的全部环乘积式。每条边还能单独配一段严格递增的输入步。**模型不要求不同边在同一列中实现。**

**整数参数。** 取 §137 筛过大公因数的奇数对 i,j，每种最简比只取一个代表，仍有 $\gg b^2$ 种（每比至多 G 个原像）。令 $a=(j+i)/2,c=(j-i)/2,r=i/j$。对每个整数 $2.90bn\le D\le2.96bn$ 与每个比，取
$$A=\lfloor(1+r)D/2\rfloor-100b^2,\quad B=D-A,\quad E=2A-D,\quad w=D/j.$$
于是 $rD-E\in[200b^2,200b^2+2)$，固定 D 不同比值给不同 E，因为比值间距 $\gg b^{-2}$ 且 $D/b^2\to\infty$。固定 E 和比值只可能有 $O(1)$ 个 D，因为 $r\gg1$。故在 $O(X)$ 个顶点上共有 $\gg Xq^2$ 条不同边，删低度点得 (198)，甚至每点有 $\gg q^2$ 种不同标签。所有短环自动满足 (193)，因为每条边的实际比值误差 $O(q/n)$。

令 $N_0=70bn+(i+j-4.5b)n$，取 h 为 $(N_0-D)/(2w)$ 的最近整数，I 为 $hw$ 的最近整数。每条边附加**所有**整数 $n/2\le k\le n$，令
$$\boxed{N=D+2I+2k,\qquad (y,v)=(I+k,I+k+D),\quad(x,z)=(y+A,y+B).}\tag{199}$$
有 $|N-N_0|\le3n$（充分大 n），四角均为内部整数。固定 N,D,j 后 i 只有 $O(1)$ 种；固定 N,E,i 后 j 同样，随后 D 只有 $O(1)$ 种。每个 N 图的两侧度数至多 $O(q)$，顶点至多 $O(X)$ 个。全部 N 合计 $\gg X^2q$ 条边，故 $\gg X$ 种 N 各有 $\gg Xq$ 条边，各自删低度点给最低度 $\gg q$。这个结论与投影图的修剪分别使用原图；若先修剪投影图，再按剩余边附加全部 k，也保持总数。没有假设这些图共同携带 (184) 的命中图样。

**单边输入。** $0.70n<w<0.75n,\ 40b<h<51b$。左右均值 $A/a$ 与 $B/c$ 分别比 w 小 $\ge42b$、大 $\ge50b$，中段均值 $I/h=w+O(1/h)$。给长 l 总和 Z 的段写 $Z-l(l-1)/2=lU+v_0,0\le v_0<l$，取第 t 步 $U+t+1_{t\ge l-v_0}$，$0\le t<l$。每步距均值至多 $(l+1)/2$。于是三段 $A,I,B$ 可连成极差 $O(q)$ 的严格递增整数段，所有步都在 $[n/2,n]$。固定单边时，§113 的两个块偏移也能安排：左边 $a>2b$，右边 $c<2b$，内窗起点模 b 及内窗终点模 b 分别排除 $a-2b,2b-c$ 个余数，总和 $i<b$。这里没有核验这条段内跨长度的正差唯一性，更未把 k 作为同列的实际步插入。

**又一项真实约束。** 任一真实列中固定新增和 A 后，其步数 a 唯一。上述模型若只规定每个 A 一个 $a(A)$，便至多剩 $O(Xq)$ 条投影边：A 只有 $O(X)$ 种，固定 a 后 $i+j=2a$ 给 $O(q)$ 种标签，每种标签的取整公式只许 $O(1)$ 种 D。故仍只保留 $O(1/q)$ 比例。这个上界用到了模型中 A 对 D 的特殊取整公式，**不能**当作一般真实列的度数上界。真实列固定 A 和 c 后，右段起点仍可变动 $O(q)$ 种。这是下步必须保留的自由度。

### 全局数学审计 28（第 136–140 轮）

1. **能量。** (194) 需要 $|e|\ge cQ$ 与输入极差控制，未把交叉窗当作嵌套窗。(197) 不含单步重数，直接对 $C_P(0,u)$ 求平方和；(168) 中只取一个 k 会遗漏非零 u。两处指数均依赖 §25 的外部定理，未独立证明该定理。
2. **不同图的量词。** (192) 固定总和 N，(198) 忘去 N，顶点从整数对变为单个差值。相同差值对唯一恢复输入四端点，允许跨总和使用多个 k。反向核算度数分别为 q 与 $q^2$ 量级，因 N 可取 $O(X)$ 种而一条差值边只许 $O(n)$ 种。投影图上用广度优先搜索至多保证环长 $2(\lfloor\log(2X)/\log(D_{\min}-1)\rfloor+1)$；即使 $D_{\min}\asymp q^2$，其主尺度为 $\log_q n+1$，(193) 还要求 $2t+1+\eta$ 严格落在 $\log_q n$ 以下。模型 (199) 表明即使找到更多短环，乘积恒等本身仍相容。
3. **反例边界。** (195) 漏掉同一差值对跨 N 的唯一性；(199) 已补这一点，但漏掉同一 A 的跨边唯一性。两种反例均没有同一真实列；(191) 有真实列但无正密度。不得据此认定 (F) 成立或不成立。
4. **首个缺口与转换。** 连续两种图模型都允许局部均值与短环约束，下一步转查 $A,B$ 各自唯一的真实端点。固定 A 及右段长度 c，保留右段起点移动，研究 $B=W(j,c), I=S_j-S_i$ 在同一轨迹上的增量及它对 (196) 的限制。整段 (F)、§19 对角质量到碰撞、原命题及其 Lean 验证均未完成。

**复核记录（§137–140）。** `lake env lean experiments/erdos357/ShiftEnergy.lean`（Lean 4.33.0，`d8b18978322de05a8f3dba51ef03cf5461676c17`）无警告通过，逐名比对 `exit 0 theorems 134 requests 134 reports 134`。新增 `gapPair, totalDiameter, jointRankEnergy, rampTotal` 的 `#print axioms` 均为 `[propext, Classical.choice, Quot.sound]`。分别核对无序新增和恢复、总和直径、有限 Cauchy 求和、递增整数段总和。未形式化 (197) 的全部组合计数、外部定理、(198) 的渐近结论或原题 `Erdos357.erdos_357.parts.i`。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 全套通过。`difference_projection(n,8)` 在 $n=32,64,128$ 分别得到 `(294,386,682),(742,994,2528),(1190,1522,4550)`，依次为不同差值键数、固定 a,c 的加号与减号能量（未筛交叉长度差）；另对局部块精确验证 $\sum_u C_P(0,u)^2\le |P|J_P$。`relaxed_graph()` 得 `(60,720,2160,64)`，其中 (199) 的 720 种比值各取三个 D，逐项检查端点、步值范围及 N 的上下界；强制同一个 A 时得到 64 种不同步数。`git diff --check` 及三个未跟踪研究文件的空白、占位符检查通过。

## 141. 第 141 轮：固定真实新增窗和另一侧步数的总和区间互斥 [已有严格数学证明]

固定左新增和 $A=S_i-S_u$，由正差唯一恢复 $u<i$。固定右新增步数 c，允许右段起点 j 移动，$i<j<j+c\le m$。记 $B_j=S_{j+c}-S_j,I_j=S_j-S_i$。则
$$N_j(k)=A+B_j+2I_j+2k,\qquad N_{j+1}(k)-N_j(k)=a_{j+1}+a_{j+c+1}>n.$$
最后一步用 $c>0$、两步严格递增且均至少 $n/2$。因 $2k$ 带宽至多 n，固定 $(A,c,N)$ 至多一条记录。对称地固定 $(B,a,N)$ 也至多一条，a 是左新增步数。于是无需 (F)，对外窗长至多 Q 的任意筛选有
$$\boxed{\#\{\text{记录}:A,N\text{ 固定}\}\le Q,\qquad \#\{\text{记录}:B,N\text{ 固定}\}\le Q.}\tag{200}$$
这里不同 N 可沿同一 j 对应不同 k。(196) 只锁定一组给定 A,B 的输入；(200) 可在 B 未知时使用。

由 (163)、(171)，在 (F)、$H\asymp n$ 下不需外部定理，$\gg X^2$ 个 $(A,N)$ 各有 $\gg q$ 个不同 c 的命中：全部 $\gg X^2q$ 条，键数 $O(X^2)$，每键 $O(q)$。将每个 N 的真实 A,B 作为二部图，边由 (196) 唯一，按 §135 删低度点，仍有 $\gg X$ 个 N 各保留 $\gg Xq$ 条边且两侧最低度 $\gg q$。该图与 §135 的根对图顶点不同。下一步在这个图中按左右段的端点秩和分块。

## 142. 第 142 轮：固定两个秩和与总和时存在稠密的凸序列差表 [条件性推论，无外部定理]

设 (F)、$H\asymp n,q^2=O(n)$。设 $p=u+i,r'=j+t$（$u<i<j<t$ 为输入秩，$r'$ 与周期 r 无关），$L_p(i)=S_i+S_{p-i},R_{r'}(t)=S_t+S_{r'-t}$。在固定 $(p,r',N)$ 时
$$\boxed{2k=N+L_p(i)-R_{r'}(t).}\tag{201}$$
对每行、每列只用值较大的那个秩参数，两个一维序列都严格递增且严格凸，例如 $L_p(i+1)-L_p(i)=a_{i+1}-a_{p-i}$，随 i 增加至少 2。两序列的各自有效秩数为 $O(q)$。有 $\gg n^2q$ 个三元组，每个至少 $\gg q^2$ 对 $(i,t)$ 给出真实单步和四角命中，且同一三元组的全部这些 k 均落在长 $O(q^2)$ 的整数区间中。

**证明。** 如 §136 对外窗极差作固定 $Kq$ 截断，保留 $\gg n^2q^3$ 条。秩和对只有 $O(nq)$ 种，因 $0<r'-p=O(q)$。固定 p 的左段同中心，长者包含短者，故对所有参与的 i，$L_p(i)$ 极差 $O(q^2)$：上述增量求和至多 $O(q)$ 项，每项在最长所用段内至多 $Kq$；右侧同理。由 (201) 得 k 带宽和可用 N 的个数 $O(n+q^2)=O(n)$。一个三元组每个格点至多一项，总容量 $O(q^2)$；按总量删除稀疏三元组即得。并未声称整个表都是命中，或者每格用不同 k。事实上 `greedy_steps(64)` 在外窗长至多 8 时，$(p,r',N,k)=(3,11,344,32)$ 在未筛表中有两条。下一步检验不同格点对同一 k 的集中程度。

## 143. 第 143 轮：两端中心固定时短带内单步的重数平方和 [引用外部定理的推论]

对 m 步严格递增列，外窗长至多 $1\le Q\le m$，k 取自 H 元整数集，$U(p,r',N,k)$ 计 §142 给定四个参数的格点。这里不用步值上下限、极差、命中、正差唯一或 (F)，可任意筛选。则
$$\boxed{\sum_{p,r',N,k}U(p,r',N,k)^2\ll_\delta mH Q^{3+\delta}.}\tag{202}$$
**证明。** 以 $\lfloor p/(2Q)\rfloor$ 分组，每个键在唯一一组，四端点均在距 $p/2$ 至多 Q 处，每组可取至多 $3Q+1$ 个前缀点 P。固定 k，平方展开的两项满足 $L_p(i)-L_p(i')=R_{r'}(t)-R_{r'}(t')$。对左边所有 p，一对同秩和的前缀对、值和相差 w 的有序选择至多 $C_P(0,w)$ 种，因为 $C_P(0,w)$ 也计两个正号前缀减两个负号前缀、秩和相等的四元组。右边同理；选好两对就确定 N。因此每组每 k 至多 $\sum_w C_P(0,w)^2\le |P|J_P$。由 §25 外部定理及组数得 (202)。没有按 N 再付次数。

回到 §142。任意固定 $\xi>0$，用 $\delta=\xi/2$，除 $O_\xi(n^2 q^{1-\xi/2})$ 个三元组外，其余各有 $\sum_k U^2\le q^{2+\xi}$。故 §142 中仍有 $\gg n^2q$ 张表各至少使用 $\gg q^{2-\xi}$ 种不同真实单步，全部在同一长 $O(q^2)$ 的值带，因严格递增也在长 $O(q^2)$ 的秩区间。下步检查是否可将这些表限制在靠近所需真实位置的步值带；(150) 直接测试每个带要付出 $n\omega$ 的尺度。

## 144. 第 144 轮：逐个左新增窗、逐个单步的共同邻点 [条件性推论，无外部定理]

沿 §113 的 (F)，$n\omega=o(H)$。为避免边界，取 $b=\lfloor q/32\rfloor$，对每个可用块号 s 取四个 b 点前缀秩块
$$u\in P_{s-2},\quad i\in P_s,\quad j\in P_{s+6},\quad t\in P_{s+8}.$$
所有角加 k 后均在 $(0,X)$，且与两端相距 $\gg X$。对每个 $A=S_i-S_u$（唯一决定 s,u,i）和 $k\in\Lambda$，记 $J(A,k),T(A,k)$ 为两个右块中使 $S_z-S_i+k,S_z-S_u+k$ **同时**命中的秩 z。则除 $o(XH)$ 个 $(A,k)$ 外一致有
$$\boxed{|J(A,k)|,\ |T(A,k)|=(\rho^2+o(1))b,\qquad \#\text{四角记录}=|J|\,|T|.}\tag{203}$$
适用于每个右块内任意预选子集（可依赖 s,k，不能依赖 A），此时主项为 $\rho^2$ 乘子集大小，误差为 $o(b)$。证明：对一个右块，记两张 0/1 命中矩阵为 M、P，行分别为 i、u，公共列为 z，子集指示对角阵为 W。以全一矩阵乘 $\rho$ 记 C。由 (153) 及 §113 的非倍数删除，$\|M-C\|_{op}+\|P-C\|_{op}$ 的块、列平均为 $o(b)$。而
$$\|MWP^t-CWC^t\|_F\le b(\|M-C\|_{op}+\|P-C\|_{op}),$$
因两因子 Frobenius 范数均至多 b。逐组用条目绝对和至多 b 倍 Frobenius 范数，再用 Markov 得结论。两个右秩的选择互不限制，故为笛卡尔积。该证明对左右互换同样成立。

**允许任意细分步值带。** 每个 A 独立地把 $\Lambda$ 划分成若干非空集。除 $o(X)$ 个 A 外，所有含例外 k 比例超过 $o(1)$ 的组加起来只有 $o(H)$ 个步值（两个趋零阈值由 Markov 依次选定）。这是先逐 k 控制再分组，允许分组依赖已知命中信息。不能据此要求 A 旁边某个预定 $o(H)$ 宽的组一定好；例如把每个 A 的 $k=a_i$ 单独放在例外集，仍合乎总误差。下一步将 (203) 沿同一秩中心求和，在各个有足够单步的短带内同时恢复 (201) 与 (202)。

## 145. 第 145 轮：宽 q 到平方尺度的每个稠密短带内同时有大量差表 [条件性推论]

取 §144 的块。固定 $K\ge1$，只用从 $P_{s-2}$ 首至 $P_{s+8}$ 末的输入步极差至多 $Kq$ 的 s。总跳跃至多 n，每步跳跃至多计 11 次，故舍去 $O(n/(Kq))$ 个块，K 固定足够大即保留 $\asymp n/q$ 个。每块取所有有至少 $b/2$ 种 $(u,i)$ 的中心 $p=u+i$，共 $\asymp n$ 个 p，且 p 唯一确定 s。

设 (F)、$n\omega=o(H)$。固定 $\alpha,\xi>0$。除 $o(n)$ 个 p 外，各存在 $\Lambda_p\subset\Lambda, |\Lambda\setminus\Lambda_p|=o(H)$，使对**每个**长 $q\le W\le q^2$ 的值区间及其中任意 $\mathcal K\subset\Lambda_p,|\mathcal K|\ge\alpha W$，均有
$$\boxed{\gg q\text{ 个 }r'\text{，每个有 }\gg q^2\text{ 个 }N\text{，各表含 }\gg W\text{ 个命中格点，使用 }\gg W/q^\xi\text{ 个不同的 }k\in\mathcal K.}\tag{204}$$
常数可依赖固定参数。仅最后的不同 k 数用 §25 的外部定理。与 §142 相比不要求 $q^2=O(n)$，但 W 要能容纳所需步数。

**先统一删点。** 对 (202) 取 $Q=12b,\delta=\xi/2$，删去 $U>q^\xi$ 的记录，至多 $O_\xi(nHq^{3-\xi/2})$ 条。每个 $(p,k)$ 容量 $O(q^3)$。由 (203)，除 $o(nH)$ 对外，各有至少 $\gg q$ 个好左窗，每个给 $\gg q^2$ 条记录；再以 Markov 舍去被重数筛删除过多的对，仍有 $\gg q^3$ 条。按 p 再用一次 Markov 得所需 $\Lambda_p$。若不要求不同 k 数，略去重数筛。

**表的逐项上界。** 固定这样的 p 和任意上述 $\mathcal K$，至少 $\gg Wq^3$ 条。固定 $r'=j+t$ 后至多 $O(Wq^2)$ 条，因给定 k 后只选 i,t。故 $\gg q$ 个 $r'$ 各有 $\gg Wq^2$ 条。对其中每个，(201) 与极差界使 N 只有 $O_K(q^2+W)=O_K(q^2)$ 种。固定 N 和 i，$R_{r'}(t)$ 落在长 $2W$ 的区间，其相邻增量 $a_{t+1}-a_{r'-t}\ge b$，故 t 至多 $1+2W/b$ 种。每格唯一恢复 k，整表至多 $O(q+W)=O(W)$ 条。再删稀疏表得到 (204)。这里不对增长多个区间分别应用 (153)，且同一表内允许 $\mathcal K$ 有空隙。

### 全局数学审计 29（第 141–145 轮）

1. **反向复算。** (200) 的间隔严格大于 n 要用两步不等；(201) 的两个中心分别取端点秩和，不能以某个窗长代替。对同中心的 Kq 极差，最长窗含所有中间窗。式 (202) 对每个 k 的平方和仅付一次 H；固定两中心与 k 仍有重复，例 $(3,11,344,32)$ 中 $(i,t)=(3,7),(2,6)$ 的 u,j 分别为 $(0,4),(1,5)$。因此不同 k 数不能按格点数直接计算。
2. **量词与量级。** (203) 分离两组右端点；只保证几乎每个左窗，不能由矩阵范数直接固定两端中心。(204) 的 $q\cdot q^2\cdot W$ 与固定 p 的总量同阶。$W<q$ 时同一行仍允许一个 t，逐表上界只得 $O(q)$；当 $W\ge q$ 则无此损失。重数估计依赖外部严格凸曲线定理，其余证明不依赖。§144 采用新的固定块偏移，不将这些记录自动当作 §113 指定区间的子集。
3. **仍缺相邻位置。** 若 $H\asymp n$ 且 $q^2=o(n)$，对每个 p 从 $\Lambda_p$ 再删去距输入块步值范围 $q^2$ 以内的所有 k 仍然完全符合 (204)，因为只删 $O_K(q^2)=o(H)$ 项。这给出该结论不能迫使局部相邻延拓的直接量词障碍。下一步不再缩小步值带，转查每张表在 $i+t$ 或 $i-t$ 固定时四角值的同步变化，特别检查用同一输出窗的重数。整段 (F)、从 §19 下界推出碰撞及原题均未解决。

## 146. 第 146 轮：同一张表的所有角互异，且有线性间距 [已有严格数学证明]

沿 §145 的块与极差限制，另取 $q^2=o(n)$。固定 $(p,r',N)$。允许所有整数 k，保留满足 (201) 的格点，不要求四角命中或全列正差唯一。记 $A_i=S_i-S_{p-i}, B_t=S_t-S_{r'-t}$。每格四个角正是
$$\frac{N+\sigma A_i+\tau B_t}2,\qquad \sigma,\tau\in\{-1,1\}.$$
则任意两个不同的带角标格点给出的角值满足
$$\boxed{|Y-Y'|\ge b.}\tag{205}$$
**按带符号长度分开。** 写 $a=2i-p,c=2t-r'$，均在 $[b+1,3b-1]$。令 w 为块内最小步。$\sigma A_i+\tau B_t=(\sigma a+\tau c)w+O_K(q^2)$，不同整数系数给间距 $\gg n$。同一系数时，两同号之和、两负号之和、异号之差三类的系数范围互不相交。

**同系数。** 若角标相同，必有 $|i-i'|=|t-t'|=s$。非同格时 $s\ge1$，两边各相差一组 $2s$ 步的和。所有右新增段的步都比任一左新增段的步大至少 $5b$，故角差至少 $5bs$。若角标不同，只剩 $(+,-)$ 与 $(-,+)$；这时 $a+a'=c+c'$，两边分别把两个左段相加与两个右段相加，重复步按重数计，仍有至少 $5b(a+a')/2$ 的角差。由此还知固定同号角标沿 $i+t$ 不变的直线、固定异号角标沿 $i-t$ 不变的直线，变化为每格 $[5b,Kq]$ 内的绝对步幅，方向固定。

**后果。** (204) 每张表需要 $\gg W$ 个不同真实输出窗，即使 k 本身有重复；这里不需外部定理。反向检查：输入极差 $O(q)$ 时每种带符号长度的角值只占长 $O(q^2)$ 的一带，间距下限 $\asymp q$ 正好允许 $O(q)$ 个，全部 $O(q)$ 带仍允许平方级总量。下一步检验这些角的实际输出起点能否集中在同一小段。单独应用 (171) 只分开同一格的四个输出。

## 147. 第 147 轮：使每表成为严格有序匹配，全部角的输入长度互异 [条件性推论，无外部定理]

仍取 §145 的保留块。下面把 (204) 用在宽度为小常数乘 q 的区间，**不需** $q^2=o(n)$。在 $P_s$ 内取一个连续 $3l$ 点子块，其中 $l=\lfloor b/(3M_0)\rfloor$，$M_0$ 为充分大的固定整数，取 $M_0$ 个不交候选中内部步极差最小的一个。因 $Kq/M_0\le b/8$（取 $M_0>512K$），所选子块内部步极差至多 $b/8$。取 u,i 分别来自首、末 l 点，j,t 分别来自 $P_{s+6},P_{s+8}$ 的首 l 点。四个点组仍均长 $l\asymp_K q$，在各类点组内不同 s 不交，(153) 直接适用；所有角均为内部正值。中心 p 要求至少 $l/2$ 种表示。

令 $W_0=\lfloor l/8\rfloor$，在 (F)、$n\omega=o(H)$ 下，(204) 的表数及命中数结论对 $W=W_0$ 仍成立（不要求不同 k 数）。确实 (203) 与 §145 证明改用 l 点块，$R_{r'}$ 的相邻增量至少 b，$O(q+W_0)=O_K(W_0)$。故每个可用的 $\mathcal K$ 仍给 $\gg q$ 种 $r'$ 各 $\gg q^2$ 个 N，每表 $\gg q$ 条记录。每张表内有以下确定性结论：
$$\boxed{i<i'\ \Longrightarrow\ 0<t'-t<(i'-i)/4;\qquad \text{全部角对应的输入窗秩长互异。}}\tag{206}$$
事实上 $l\le\Delta L_p\le b/8$，$\Delta R_{r'}\ge b$。两格的 $L$ 差与 R 差之差至多 $2W_0\le l/4$，故 i 相同必为同格，i 增则 t 增，且 $b(t'-t)\le b(i'-i)/8+l/4<b(i'-i)/4$。每角的输入长度为 $(r'-p+\sigma a+\tau c)/2$。$l+1\le a\le3l-1,\ 2b-l+1\le c\le2b+l-1$，故四种符号的长度范围两两不交。同一符号时 $i'-i>t'-t$ 使长度严格单调。

**值间距。** 同一符号时 A 增量至少 $n(i'-i)$，B 增量至多 $2n(t'-t)$，故角值相差至少 $n(i'-i)/4$。同一 $\tau$ 但相反 $\sigma$ 时，$A_i+A_{i'}\ge n(l+1)$ 而 $|B_t-B_{t'}|\le 2n|t-t'|<nl/2$。相反 $\tau$ 时 B 之和至少 $n(2b-l+1)$，两 A 之和至多 $6nl$。故全部角值两两相距至少 $n/4$。这利用了筛后表中两个变量的变化速度不同，不需要把输入极差误差 $O(q^2)$ 吸收到 n 中。下一步把不同输入长度与真实输出起点联系起来，避免对每个格点对分别筛选。

## 148. 第 148 轮：同一短带和同一输入块给出整表远隔的真实输出 [条件性推论，无外部定理]

假设 (F)、$H\asymp n$，取任意整数 $q=o(R),\ q^3R=o(n)$，即仅需 $q^4=o(n)$ 即可选择。沿 §147 的结论，仍允许每个保留中心 p 事后选择任意含 $\ge\alpha W_0$ 个保留单步的宽 $W_0$ 区间及子集。对所得每张表，可同时要求
$$\boxed{\gg q\text{ 条记录的全部输出窗两两秩距 }>R,\quad\text{且距共同输入块及整个所用单步段均 }>R.}\tag{207}$$
整个单步段指首末所用步之间的连续段，秩长至多 $W_0+1$。不要求同一输出窗在其他表中消失，也不要求各格 k 互异。

**统一筛选。** 取 $R=o(V),\ q^3V=o(n)$，如 $V=\sqrt{Rn/q^3}$。起点向右 $10R$ 步的极差超过 V 的坏秩至多 $O(nR/V)=o(n)$。逐输出起点至多 $O(q)$ 种窗口，再选 k 恢复输入两端点，另两点 $O(q^2)$ 种，删去 $o(nHq^3)$ 条。再删去输出距完整输入块或本格单步 $\le4R$ 的记录，代价 $O(nRq^3)$：前者每个输入四元组有 $O(R)$ 种起点，按单步带宽至多两种终点；后者固定 k 有 $O(Rq)$ 种输出，另两输入端点 $O(q^2)$ 种。单步与输入近也可同代价排除。输入两端点确定所属块 s，至多常数重数。

记 w 为 s 对应整个输入块的最小步。整块先删去满足下式的 k：
$$\exists\,1\le d\le3q:\quad \|dk/w\|_{\mathbb R/\mathbb Z}\le C_K q^2V/n.\tag{208}$$
固定 d 时 k 位于 $O(d)$ 个区间，总长 $O_K(q^2V)$，故每块删去 $O_K(q^3V+q^2)=o(n)$ 个 k。可先取足够大常数 $C_K$。全部这些筛选都在 §145 的逐 $(p,k)$ Markov 之前，因而 (206) 的数量结论保留。

**跨格比较。** 若同表两个输出起点相距至多 $3R$，记两角输入长度 h、$h'$，输出长度 s₁、s₂（均至多 $3q$），较早起点的首步为 z。输入极差至多 $Kq$，两个 k 相差至多 $W_0$，故用其中一个 k 同时得到
$$|s_1 z-hw-k|,\ |s_2 z-h'w-k|\ll_K qV.$$
若 $s_1\ne s_2$，交叉相乘消去 z 再除 w 即得 (208)，矛盾。否则 $|h-h'|w\ll_K qV=o(n)$，迫使 $h=h'$，与 (206) 矛盾。因各窗及整个单步段长 $O(q)=o(R)$，得到 (207)。这里的近有理筛只看一个步值与输入最小步的比，不需 (169)、(178) 或外部定理。下步检验同一批真实输入能否对多个不同短带的整表联合选择；不能直接把不同带的 k 误差仍当作 $O(q)$。

## 149. 第 149 轮：固定输入格点，跨总和联合分离到间距上限阶 [条件性推论，无外部定理]

沿 §148 的假设。对 $\gg n$ 个 p，各有 $\gg q$ 个 $r'$，可在固定两个中心后选出一个二部图：左侧为 $\asymp q$ 个固定输入四元组（格点 g），右侧为 $\asymp n/(qR)$ 个不同总和 $N_0+2s$。存在整数 $k_g$，$\max k_g-\min k_g\le W_0$，使
$$\boxed{\begin{gathered}\text{两侧每点均邻接对侧的正比例；边 }(g,s)\text{ 使用单步 } k_g+s;\\ \text{全部边的全部输出窗、每列一个单步段及一个共用输入块，彼此秩距 }>R.\end{gathered}}\tag{209}$$
每个格点的四角值也随 s 整体平移。共 $\asymp n/R$ 条记录，仅计算输出起点的间距便知量级不可提高。不同 $(p,r')$ 的选择不保证联合分离。

**先固定输入格点。** §148 的统一筛选后，对上述数量的 $(p,r')$ 各有 $\gg nq^2$ 条记录：每个好 p 有 $\gg nq^3$ 条，每个 $r'$ 至多 $O(nq^2)$ 条。将格点按 $Z_g=R_{r'}(t)-L_p(i)$ 的奇偶及宽 $2W_0$ 的整数区间分组。极差 $O_K(q^2)$，仅 $O_K(q)$ 组。每组取同奇偶的一个基准 $N_0$，置 $k_g=(N_0-Z_g)/2$（此时可以不是实际单步）。由 (206) 的确定性证明，每组至多 l 个格点，且全组输入长度互异。故有 $\gg q$ 组各有 $\gg nq$ 条记录；任选一组。相同总和内的任意两条保留记录都满足 §148 的比较条件，不必事先选定真实单步区间。

**逐列选取。** 每一长 $O(R)$ 的秩禁区，若禁止单步或输出窗相交，至多损失 $O(qR)$ 条：每格至多 $O(R)$ 种 k 的秩落入，或固定任一输出起点后终点至多两种，恢复 k，故恢复 s。每次选一列，保留其中所有尚可用的边，并禁用其输出及单步段的 $4R$ 邻域。共 $O(q)$ 个禁区，每次至多损失 $O(q^2R)$ 条，已选列也被移除。单步段内未取用的步无妨，因全段秩长至多 $W_0+1=o(R)$。故取足够小的固定 c，在选满 $\lfloor cn/(qR)\rfloor$ 列前始终尚有 $\gg nq$ 条；列数至多 $O(n)$，每次可选 $\gg q$ 条的一列。§148 处理同列内部。最后所得图有 $\gg n/R$ 条边，反复删除度低于对侧原规模小常数倍的点，仍剩该量级，得到 (209)。下一步核查能否把不同格点所用的单步秩也区分开，并定量检查增加相同输入格点的重用次数是否足以产生碰撞。

## 150. 第 150 轮：禁止任何两条记录重用同一单步，仍达到总间距上限阶 [引用外部定理的条件性推论]

设 §148 的假设成立，固定 $0<\xi<1$。对 §149 中相同数量级的中心对，各有 $\gg q$ 个候选组。每个组及任意整数 $1\le D\le q^{1-\xi}$ 可分别得到 (209) 的如下变体：
$$\boxed{\asymp D\text{ 个格点},\qquad \asymp n/(DR)\text{ 列},\qquad \asymp n/R\text{ 条记录使用互异的真实单步。}}\tag{210}$$
两侧仍有正比例最低度，且全部输出窗与各列的单步段、共同输入块按 (209) 联合分离。同列单步落在同一短段，彼此只要求不同。所选格点可以在 D 给定后再选。

**重数的正确位置。** (202) 取 $H=1,k=0$，计全体输入格点，故 $M(p,r',Z)=\#\{g: Z_g=Z\}$ 满足 $\sum M^2\ll_\delta n q^{3+\delta}$。取 $\delta=\xi/4$，在 §148 的统一筛选前删去 $M>q^{\xi/2}$ 的格点，至多 $O_\xi(nq^{3-\xi/4})$ 个，每格至多 H 条记录。故 §149 的好组数量不变。每组 $\gg nq$ 条，先只保留有 $\gg n$ 个可用单步的格点，仍有 $\gg q$ 个。每个 $k_g$ 至多对应 $q^{\xi/2}$ 个格点，于是 $\gg q^{1-\xi/2}$ 个不同值，充分大 q 时可选 D 个不同值各一个格点。这里必须先按格点而非按一列的命中数去重，才能确保每个保留格点仍支持 $\gg n$ 个平移。

**重新分配列数。** 现在 $\gg nD$ 条，单禁区损失 $O(DR)$，一列至多 D 条，故每次至多损失 $O(D^2R)$ 条。按 §149 选 $\asymp n/(DR)$ 列各 $\gg D$ 条再修剪。同列因 $k_g$ 互异不重复，异列由单步段分离也不重复。这避免了先选满原列数再去重造成的 $q^\xi$ 总量损失。固定 D 为常数时，不需外部定理即可取 $D=1$；此处未证明无损地取 $D\asymp q$ 仍能去重。

### 全局数学审计 30（第 146–150 轮）

1. **独立核对符号。** 固定 $(p,r',N)$ 时 $2Y=N\pm A_i\pm B_t$，对应 $2h=r'-p\pm a\pm c$。§146 以 $q^2=o(n)$ 分离不同 h，同 h 使用两新增段严格有序。§147 改用短左段，先从 $|\Delta L-\Delta R|\le2W_0$ 推出 $4\Delta t<\Delta i$，再得 h 互异和值间隔；没有把近似线性误差套到大 q。两处均允许 k 重复。
2. **删类及量词。** (208) 的 d 是两输出秩长之差，不是新增步数；筛选每块花 $O(q^3V+q^2)$，不能只用 $q^2=o(n)$。k 的共同步值带只用于同一列。不同列用逐个实际起点的至多两种终点计数，列数随选定格点数成反比。(209) 不用外部定理；(210) 的增长 D 用了严格凸曲线三重和的外部估计。每一中心对、每一组单独成立，不允许跨组相加间距。
3. **反向容量检查。** 单个格点本来就可有 $\asymp n$ 个不同 k，(210) 只用了 $O(n/(DR))$ 个。不同列的单步段总长 $O(nq/(DR))=o(n)$，全部输出虽有 $\asymp n/R$ 个，实际所占步数仍为 $O(nq/R)=o(n)$。每列仍可有只含单个格点的极端情形（D 为 1）。因此仅靠间距和不重用没有超额，不能据此宣称产生两个相等的连续和。
4. **首个缺口与下一步。** (209) 的输入和矩阵固定，边上的四角与单步均按同一列参数平移。还没有利用不同列中四个输出起点随列参数变化的约束。下一步先考察两个固定格点在多列中的同长输出重合模式，保留同一平移差的多次真实表示；用反例检查把输出之差视为连续窗的条件。整段 (F)、从 §19 对角下界得到碰撞及原题仍未解决。

**复核记录（§141–150）。** Lean 4.33.0（`d8b18978322de05a8f3dba51ef03cf5461676c17`），`lake env lean experiments/erdos357/ShiftEnergy.lean`。首次 `orderedTable` 的 `linarith only` 遗漏绝对误差及 L 下界，补齐两项并删除冗余假设后无警告通过，实测 `exit 0 theorems 141 requests 141 reports 141`。`totalStep` 的 `#print axioms` 为 `[propext, Quot.sound]`，`centerTable, orderedTable, fourLengths, tableGap, tableEliminate, alignedColumns` 均为 `[propext, Classical.choice, Quot.sound]`。覆盖总和单调、四角公式、两变量有序、长度次序、角值间距、两输出消元与共同平移的有限代数步骤，未形式化 (203)–(210) 全部计数、极限或原题。

`python3 -B -W error experiments/erdos357/shift_energy_check.py` 全套通过。`center_tables(n,8)` 对 $n=32,64,128$ 分别得 `(3234,2,495,32),(14098,2,2907,309),(32130,2,8775,483)`，依次为输入记录数、同中心总和及 k 最大重数、共同邻点测试数、实际命中数。`angle_tables()` 得 `(61264,18656,8224,503,5)`；先查 (205) 的 61264 个带标角，再用等差步、$b=4096,l=160$ 直接满足局部斜率条件，18656 组有 8224 对同组格点，其中 503 对 Z 相等，最大组含 5 格。这里检验 (206) 的确定性部分，未要求实际输出命中。`git diff --check` 及未跟踪研究文件空白与占位符检查通过。

## 151. 第 151 轮：固定整个右新增窗，放宽单步带后无损去重 [条件性推论，无外部定理]

仍取 §148 的假设。在 (210) 的结论中允许每列单步值带宽为 $O(qD)$。则可将范围扩为所有 $1\le D\le q$，不需要外部定理，并可要求
$$\boxed{\text{右新增窗 }(j,t]\text{ 全图相同；同列各单步值间距 }\gg q.}\tag{211}$$
仍有 $\asymp D$ 个格点、$\asymp n/(DR)$ 列、两侧正比例最低度，$\asymp n/R$ 条边的所有输出窗、每列一个单步段及一个输入块彼此秩距大于 R。这里单步段可长于 R；不能直接沿用 §149 把它按一个 R 邻域计费。

**固定右端点。** 取 §147 的块，先按 §148 筛选。另令 $P_0=\lceil100(K+1)(q^2+R)\rceil$，把单步与输入、单步与各输出的排斥距离加至 $10P_0$，如 §148 至多再损失 $O(nP_0 q^3)=o(n^2q^3)$ 条。故对 $\gg n$ 个 p，各有 $\gg q$ 个 $r'$，每对中心有 $\gg nq^2$ 条记录。固定一对，至少 $\gg q$ 个 t 各有 $\gg nq$ 条；任取一个，$j=r'-t$ 也固定。至少 $\gg q$ 个 i 各有 $\gg n$ 个可用 k，选同一 $Z_g$ 奇偶类中的较大者。把 i 区间分为 D 点小段，某段有 $\asymp D$ 个这样的 i，含 $D>l$ 时常数可依赖 $l/q$。以 §149 公式定 $N_0,k_g$。因 $l\le\Delta L_p\le b/8$，故 $k_g$ 互异，间距至少 $l/2$，总宽至多 $bD/16$。四符号长度范围仍不交，固定 t 后同符号长度严格单调。同列所有输出的比较仍可用 §148：$|k-k'|\le bD/16=O(q^2)=o(qV)$，故 (208) 的误差足够。

**先分开单步段和所有输出。** 对秩轴长 $P_0$ 的各格独立等概率着红蓝两色。只留单步所在格及左右邻格均红，四输出起点所在格和固定输入块首格均蓝的记录。对单条记录两类格不交，故保留概率至少 $2^{-8}$，取一种着色仍有 $\gg nD$ 条。任一列所用步的全部秩长至多 $bD/16+1$，从其中任一单步到任何保留输出起点或输入块首点相距至少 $P_0$，故整段与全部输出及输入秩距大于 R。此处只用期望的线性性，各条事件无须独立。

**同类间距。** 择一列后，对新记录只须禁用其 $O(D)$ 个输出窗的 $4R$ 邻域（只查输出），及其单步段的 $4R$ 邻域（只查单步）。前者代价 $O(D^2R)$；后者每格点只损失 $O(R+qD)$ 种 k，总计 $O(DR+qD^2)=O(D^2R)$。若新列的各步分居旧段两侧，整段仍可能横跨旧段；为防止这点，将单步禁区两端再各加 $qD+2$，代价同阶。按 §150 选列并修剪即得。特别地，每个格点随各列得到多对相距 R 以上、值差恰为同一个 B 的输出窗。下一步检查这种共同 B 的真实实现能否含大量同长度对；只有重叠时才可直接消去公共段。

## 152. 第 152 轮：从真实相邻延拓直接强迫任意稠密窗族的短移位命中 [引用三角形移除引理，无需 (F)]

复查[原题](https://www.erdosproblems.com/357)及[讨论](https://www.erdosproblems.com/forum/discuss/357)，下文只处理严格递增、所有非空连续和互异的情形。这里换掉 §151 的谱输入。固定 $\alpha>0$，$n/2\le a_1<\cdots<a_m\le n$，取任意整数 $q\ge1$。给定任意一族 $\mathcal F$，含至少 $\alpha nq$ 个非空输入窗 $(i,j]$，其中 $1\le i<j\le m$，$h=S_j-S_i\le nq$。对每窗取向左相邻的一步 $k=a_i$ 和延拓值 $y=S_j-S_{i-1}=h+k$。按 $v=\lfloor h/n\rfloor$ 分带，$H_v,K_v,Y_v$ 为这一带内来自 $\mathcal F$ 的 h,k,y 值集。存在只依赖 $\alpha$ 的 $c>0$，使
$$\boxed{\sum_v\#\{(h,k,y)\in H_v\times K_v\times Y_v:h+k=y\}\ge c n^2q.}\tag{212}$$
三个位置各取自同一带内的实际相邻延拓，可来自不同输入窗。即使 F 是看过全列后任意筛出的窗族也适用。没有假设好尺度、(F)、有理峰或 $q\to\infty$。

**证明与所引定理。** 至多 $q+1\le2q$ 个带，每带至多 n 个 h，故至少 $\alpha q/2$ 个带各有 $\ge\alpha n/4$ 个输入窗。固定这样的带，h 与 y 分别单射，后者因为 $(i,j)\mapsto(i-1,j)$ 为单射。每个 k 确定 i，在宽 n 的半开区间中 $S_j-S_i$ 最多取两个值。故至少 $\alpha n/8$ 个原始等式可选得三列各自无重复。

将 h,y 同减 vn，嵌入 $G=\mathbb Z/(4n)\mathbb Z$。调整后 $0\le h<n,0<k\le n,0\le y<2n$，模等式就是原等式。取三份 G，分别连 $(x,x+h),(x',x'+k),(x,x+y)$ 三类边（依次第一至第二、第二至第三、第一至第三）。每个等式给 $4n$ 个三角形，且每个三角形唯一如此。所选等式的三角形全部边不交：一条边决定所在列的标号，它又决定所选号及该三角形的平移。故至少要删 $\alpha n^2/2$ 条边才能无三角形。引用标准三角形移除引理，以图顶点数 $12n$ 及参数 $\alpha/300$ 得至少 $\delta(\alpha/300)(12n)^3$ 个三角形，除 $4n$ 再求和即得 (212)。可取 $c=216\alpha\delta(\alpha/300)$。引理见本地 Mathlib `Combinatorics/SimpleGraph/Triangle/Removal.lean` 第 137–138 行 `SimpleGraph.FarFromTriangleFree.le_card_cliqueFinset`，$\delta=$ `SimpleGraph.triangleRemovalBound`；群上转化可对照 [Král’, Serra, Vena, arXiv:0804.4847](https://arxiv.org/abs/0804.4847) 定理 1、2。这里直接给出三部图转化，不依赖增长阶数的群方程组估计。

**距离限制。** 假设 $q=o(n),q\le R=o(n)$。三条实际区间（输入 h、步骤 k、输出 y）中任两相距至多 R 的解总计 $O(nqR)$。固定 h，k 靠近输入只有 $O(R)$ 种；y 靠近输入有 $O(R)$ 种起点，因输出长度至多 $2q+2$，且 y 在 $h+[n/2,n]$，每起点至多两种终点。固定 k，y 靠近 k 有 $O(Rq)$ 种，h 唯一。故 (212) 在要求三者分离后仍有同阶下界。相邻等式本身只占 $O(nq)$，其作用是给移除引理提供边不交三角形。下一步将此结果转成对实际单步的逐项相关性下界和不依赖 (F) 的四角记录下界。

## 153. 第 153 轮：实际单步的相关性下尾及相邻延拓三列的同时下界 [引用移除引理，无需 (F)]

在 §152 任意窗族中，对每个原始延拓 $(h,k,y)$ 记 $d_H(h),d_K(v,k),d_Y(v,y)$ 为该带内 (212) 的解固定相应一项时的个数。允许只数三段秩距 $>R$ 的解，$q\le R=o(n)$。任给固定 $\eta>0$，有 $c_\eta>0$，充分大 n 时，除少于 $\eta nq$ 个原始延拓外，**三者均至少 $c_\eta n$**。若有 $\eta nq/3$ 个在同一列低于阈值，把这些原始窗单独作为 §152 的窗族。该列出现的不同键数至多 $nq$（原始窗总量至多 $nq$），每个键在原族中的解数小于 $c_\eta n$；限制三列只会减少解数，与 (212) 矛盾。这里常数随 $\eta$ 变化，不声称单个指定窗有此下界。

取 §1 的 $q=\lfloor X/n\rfloor\to\infty,q=o(n)$，无需好尺度。对左端可延拓的每个输入起点 i，取 $1\le j-i\le\lfloor q/4\rfloor$。记 $R_X^{\rm sep}(a_i)$ 只在 (1) 中计正 h 且 h、$a_i$、$h+a_i$ 的真实窗两两秩距大于 R 的项，保留三角权。则
$$\boxed{\forall\epsilon>0\ \exists c_\epsilon>0:\quad \#\{i:R_X^{\rm sep}(a_i)<c_\epsilon\}<\epsilon n\quad(n\text{ 充分大}).}\tag{213}$$
事实上除末尾 $O(q)$ 步外每个 i 至少有 $q/5$ 个原始延拓。取 $\eta<\epsilon/30$，除 $10\eta n$ 个 i 外至少 $q/10$ 个延拓在 K 列达到上述阈值；每带同 k 重数至多 2，故至少 $q/20$ 个不同 v 各贡献 $c_\eta n$ 个解。各带 h 不交且 $h,h+k\le X/2$，得 $R_X^{\rm sep}\ge c_\eta nq/(80X)\ge c_\eta/160$。减小常数即可。对 $m\asymp n$ 还给出 $Q_{2n}(\mu)\gg n$，但 (2) 中零峰本身已有同阶，故未给小峰额外下界。这里用正向子和，不将 (1) 的另一方向及跨零项重复计入。下步检查是否可把同一任意窗族条件保持到四角和跨列选择。

## 154. 第 154 轮：任意指定稠密窗族内的四角下界 [引用移除引理，无需 (F)]

在 (212) 中再设 $q\to\infty, q=o(n)$。给每个 h 指定唯一带 $v(h)=\lfloor h/n\rfloor$。考虑 $u<i<j<t$ 与同一个实际单步 k，对 $z\in\{u,i\}, x\in\{j,t\}$ 要求 $h=S_x-S_z$ 满足
$$ (z,x]\in\mathcal F,\qquad k\in K_{v(h)},\qquad h+k\in Y_{v(h)}.$$
即四个输入均属指定族，各个输出都是该族同带中某个窗的真实左延拓。存在只依赖 $\alpha$ 的 $\gamma>0,K<\infty$，使
$$\boxed{\#\text{记录}\gg_\alpha n^2q^3,\quad a=i-u,\ c=t-j,\ j-i,\ |a-c|\ge\gamma q,\quad a_t-a_{u+1}\le Kq.}\tag{214}$$
式中四个下界分别指 $a,c,j-i,|a-c|$。允许先要求每条命中边的三段各自相距 $>R$，$q\le R=o(n)$；暂不要求不同输出相隔。

**二次 Cauchy。** 按 k 和左端秩块 $[dq,(d+1)q)$ 建 0/1 矩阵。行是块中 z，列是 $[dq,(d+3)q)$ 内的 x，因为 $x-z\le2q$；越界和不满足命中的位置填零。每条 (212) 解恰入一个矩阵，故 $O(n^2/q)$ 张 $q\times3q$ 矩阵的总和 $\gg_\alpha n^2q$。稠密矩阵至少 $\gg_\alpha n^2/q$ 张，每张有 $\gg_\alpha q^4$ 个有序四角（行对共同邻点数平方和，先对行对再对列度用 Cauchy）。重复行列损失 $O(q^3)$；排好序，四个位置均为正窗，自动有 $u<i<j<t$。任一短间距或 $|a-c|<\gamma q$ 每矩阵损失 $O((\gamma q+1)q^3)$。取 $\gamma$ 足够小。最后整段 $[dq,(d+3)q)$ 步极差大于 $Kq$ 的块至多 $O(n/(Kq))$，每块至多 $O(nq^4)$ 条，故可取 K 足够大。由此可将 (214) 的极差控制加强到这整个秩块。证明不要求不同格子的 v 一致，也不要求各位置命中独立。

**逐步版本。** 若取全族 $1\le i<j\le m,\ j-i\le q/4$，则给定 $\epsilon>0$，除 $<\epsilon n$ 个 k（实际步值）外，每个 k 有 $\gg_\epsilon nq^3$ 条这样的记录（$\gamma,K$ 可依赖 $\epsilon$）。由 §153 证明中 K 列的同带解数下界，对该 k 单独作上面的矩阵计数与极差筛选。这里没有断言与 (155) 相同的精确主项。下步固定两中心与右窗，检查如何使 (211) 完全摆脱 (F)。

## 155. 第 155 轮：固定右窗的共同平移与完全分离不需要谱假设 [引用移除引理]

取 §152 中任意 $|\mathcal F|\ge\alpha nq$，$q\to\infty, q=o(R), q^3R=o(n)$。**不假设 (F)，不要求好尺度。** 对 $\gg_\alpha nq^2$ 个不同 $(p,j,t)$，每个整数 $1\le D\le q$ 分别存在如下选择：固定 $u+i=p$ 和右新增窗 $(j,t]$，选 $\asymp_\alpha D$ 个输入四元组 g 与 $\asymp_\alpha n/(DR)$ 个不同整数平移 s，各取为二部图的一侧，使
$$\boxed{\begin{gathered}\text{每点度数至少为对侧大小的固定正比例，全部边均满足 §154 的四个同族条件；}\\ \text{每边用 } k_g+s,\quad N=N_0+2s,\quad |k_g-k_{g'}|\gg_\alpha q\ (g\ne g'),\quad \operatorname{diam}\{k_g\}\ll_\alpha qD;\\ \text{所有边的全部输出窗、每列一个单步段及一个共用输入块两两秩距 }>R.\end{gathered}}\tag{215}$$
因而有 $\asymp_\alpha n/R$ 条真实记录，单步两两不同；所有边均给两对值差为 $B=S_t-S_j$ 的实际输出窗。每个中心及右窗的分离选择均单独作出。常数只依赖 $\alpha$，包括移除引理带来的很小常数。

**从 (214) 到共同输入。** 沿用其 $3q$ 点整块。令 $P_0=\lceil100(K+1)(q^2+R)\rceil$，按 §148、151 删去单步与输入或某输出距 $\le10P_0$、输出与输入距 $\le4R$、输出起点向右 $10R$ 步极差大于 V、或 k 满足 (208) 的记录，其中 $V=\sqrt{Rn/q^3}$，w 为整块最小步。总删除 $o(n^2q^3)$：每个输入四元组至多 $O(P_0)$ 个近步或输出靠输入的选择；固定 k 及一角实际输出恢复两端点，另两端点 $O(q^2)$ 种，故输出靠单步或坏起点的损失至多 $O(nP_0q^3+n^2q^3R/V)$。每个块的 (208) 损失仍为 $o(n)$ 个 k，常数取决于 K。输出长度不超过 $2q+2\le3q$。

固定块号、$p=u+i$ 和 j,t 的键共 $O(nq^2)$ 种，每键至多 $nq$ 条，故 $\gg_\alpha nq^2$ 种各保留 $\gg_\alpha nq$ 条。给定 p 时块号至多两种。选每键中有 $\gg_\alpha n$ 个 k 的 $\gg_\alpha q$ 个 i。按 $a-c$ 正负、$Z_g$ 奇偶和长 $\lfloor\gamma q/8\rfloor$ 的 i 区间先选最大类，仍有 $\gg_\alpha q$ 个。再选一段 D 点区间保留 $\asymp_\alpha D$ 个。左段同中心，$\Delta L_p$ 介于 $\gamma q$ 与 $Kq$（只需在入选 i 之间），故 $k_g$ 具有所述间距和宽度。

**核查 (206) 在此处的替代条件。** 四角的双倍输入长度仍为 $j+t-p\pm a\pm c$。两个格点的 a 值之差小于 $\gamma q/4<2c$。若两符号中只有右号变，需 a 差为 $\pm2c$，不可能；只有左号变需 a 与负的 a 相等；两号都变需两 a 之和为 $2c$，与它们在 c 同一侧且不等于 c 矛盾。相同符号则 a 唯一确定 i。该论证也排除了单格内部的重复。每列的 k 极差 $O_K(qD)=o(qV)$，故 (208) 的消元仍保证全部输出起点两两相距大于 $3R$。最后逐字应用 §151 的着色与同类禁区选择（单步禁区两侧再加 $\lceil KqD\rceil+2$，常数可依赖 K），即得 (215)。

### 全局数学审计 31（第 151–155 轮）

1. **移除引理与真实端点。** 在宽 n 的半开带内，相同 k 的三个候选 h 会跨越至少 n，故至多两个。调整后的模数 $4n$ 不产生回绕。三份顶点分开，边不交仅对选出的原始等式及它们各自的全部平移成立。完整三角形数是解数的 $4n$ 倍。引用 Mathlib 已有的图定理；从窗族到图的整个推导此时仍为自然语言证明。
2. **尺度及对照。** (213) 对每个固定 $\epsilon$ 给不同的正下界；(214) 用 $q\to\infty$ 扣除重复行列，(215) 另需 $q^3R=o(n)$。三者都没有假定某个共同频谱峰以外的能量很小。原始相邻延拓稀少，(212) 的大量解通过三列重配产生，并不强迫 k 仍与 h 在实际秩上相邻。若按每个 i 单独分色，单色族规模至多 $O(q)$，没有固定的 $\alpha$；不能把移除引理的常数对增长色数作一致使用。
3. **检查分离与失效方向。** (215) 的每个 B 由唯一的输入窗给出，输出对值差也为 B，但两输出均离开该窗且彼此分离。对两段不交的前缀窗，窗和之差并不是由删除公共部分得到的连续和。相邻三步 $(7,8,9)$ 已有 $7+8=15$ 与 $8$ 差 7 的重叠示例；另如合法步列 $(7,8,9,10,11,12)$ 中 $9+10-12=7$ 来自不交窗，不能因此推断存在两个和为 7 的窗。对 (215) 还须利用大量重用才可能导出矛盾。
4. **到主命题的距离。** 正密度合法列本身已迫使多项先前从 (F) 推出的数量下界。故仅增加这类配置的分离次数，不足以区分 (F) 和一般稠密情形；(203) 的精确主项和 (204) 的同时短带结论尚未由移除方法替代。首个缺口是如何把强迫的重配命中与真正邻接约束同时保留。下一步用可增长的分带检查 (212) 的密度损失，优先寻找不依赖微小移除常数的邻接限制。整段 (F)、§19 下界到碰撞及原题均未解决。

## 156. 第 156 轮：等长相邻窗把移除引理局部化到宽 $q^2$ [引用移除引理，无需 (F)]

在 §152 的合法段上令 $q\to\infty,q=o(n)$。取任意 $\ge\alpha nq$ 个 $(i,l)$，$q\le l<2q,0\le i\le m-2l$，组成族 A。每项给出
$$h=W(i,l),\qquad k=W(i+l,l),\qquad y=W(i,2l)=h+k.$$
对任意整数 $q^2\le B\le nq$，按 $v=\lfloor h/B\rfloor$ 分带。存在只依赖 $\alpha$ 的常数 $C,c>0$，可在 A 中只保留 $l^2\le k-h\le Cq^2$ 的项，仍得
$$\boxed{\#\{(a,b,d)\in A^3:v_a=v_b=v_d,\quad h_a+k_b=y_d\}\ge c nqB.}\tag{216}$$
这里和下文下标指保留项。带数可以增长到 $\asymp n/q$，每带应用移除引理的相对密度仍只依赖 $\alpha$。若 $B=q^2=o(n)$，则每个解中参与相加的两个真窗值相差 $O_\alpha(q^2)=o(n)$。

**证明。** 每一列分别单射，包括 k（从中恢复长度再左移）。严格递增给 $k-h\ge l^2$。固定 l 时，$k-h$ 是 $W(i,l)$ 跨 l 个起点的增量，对 i 求和最多 $l^2 n$。故删去 $k-h>Cq^2$ 至多损失 $4nq/C$ 项。取 $C\ge 8/\alpha$ 的整数。至多 $3nq/B$ 带，每带至多 B 项；小于 $\alpha B/12$ 项的带合计损失至多 $\alpha nq/4$。其余至少 $\alpha nq/(4B)$ 带。每带将三列减去 $vB,vB,2vB$，各自非负，前两列的任意和小于 $(C+2)B$。模 $2(C+2)B$ 做 §152 的三部图，每带有 $\gg_\alpha B^2$ 个解。求和即得；反向上界为每个 a 至多 B 个 b，每对唯一 d。无需另把 $l$ 或 i 染成增长多种颜色。这里的 k 是第二个长窗，不能用来替代 (213) 的单步。下步检验能否同时分离三个原始双窗及其长度，并把结论转成带内的有向相关性。

## 157. 第 157 轮：有序的三列重配引理 [有限傅里叶证明，不引用移除引理]

设模 N 循环群中有 $|A|\ge\delta N$ 行 $(h_a,k_a,y_a)$，$h_a+k_a=y_a$，三列各自单射。任给行集上的全序 $\prec$，则 N 充分大时
$$\boxed{\#\{(a,b):a\prec b,\quad h_a+k_b\in Y\}\ge c_\delta N^2,\qquad Y=\{y_a:a\in A\}.}\tag{217}$$
阈值与常数仅依赖 $0<\delta\le1$。可反转全序、或把三列写为 $y-k=h$、$y-h=k$，分别对任意指定两列加一个方向要求。单纯的无序计数不能把解数对半分，因两列可能不同。以下把有限傅里叶能量分层和行次序一起处理。

**归一与尺度选择。** 傅里叶系数和卷积均用群平均。记 $f=1_Y$，$\lambda=\delta^6/1000$。取 $t_1=1$，在第 j 层令 $\Gamma=\{|\widehat f|\ge t_j\}$，基数至多 $t_j^{-2}$。取 $r=\lambda t_j/20$，$P=\{x:\|\xi x/N\|\le r\ (\xi\in\Gamma)\}$，$\beta=1_P/\mathbb E1_P,\ \psi=\beta*\widetilde\beta$。按各相位切 $\lceil1/r\rceil$ 格，最大格内的点减去其中一个点落入 P，故
$$\psi\ge0,\quad\mathbb E\psi=1,\quad 0\le\widehat\psi\le1,\quad\sum_\xi\widehat\psi(\xi)=\psi(0)\le L_j:=\lceil1/r\rceil^{\lceil t_j^{-2}\rceil}.$$
在 $\Gamma$ 上 $|1-\widehat\psi|\le4\pi r$，且在 $\psi(x)>0$ 时 $|1-e(\xi x/N)|\le4\pi r$。令 $J_j=\lceil 10L_j/\lambda\rceil$，$t_{j+1}=\lambda/(10J_j^2 L_j)$。这些数只依赖于 $\delta,j$。在前 $\lceil2/\lambda^2\rceil$ 层中由 Parseval 选一层使 $t_{j+1}\le|\widehat f|<t_j$ 的平方和至多 $\lambda^2$。下用该层，简写 $J,L$。

**主项。** 令 $g=f*\psi$，则 $0\le g\le1$，且 $\sum_{a\in A}g(y_a)/N=\langle f,g\rangle\ge\delta^2$。令 $A'=\{a:g(y_a)\ge\delta^2/2\}$，有 $|A'|\ge\delta^2 N/2$。由 k 单射和 $\widehat\psi\ge0$，$N^{-2}\sum_{a,b\in A'}\psi(k_b-k_a)\ge\delta^4/4$。去掉对角最多损失 $L/N$，再用偶性得对 N 充分大，
$$N^{-2}\sum_{a\prec b\in A'}\psi(k_b-k_a)g(y_a)\ge\delta^6/32.$$

**替换。** 在这个和中把 $g(y_a)$ 换成 $f(h_a+k_b)$。将 f 按上述三层频率拆为大、中、小部分。大部傅里叶一范数至多 $1/t_j$；由 $h_a+k_b=y_a+(k_b-k_a)$，在权非零处两值差至多 $8\pi r/t_j<2\lambda$，总权除 $N^2$ 至多 1。中部贡献至多 $2\lambda$：对 f 一侧固定 a 后用 k 单射，令 $x=k_b-k_a$，再用 y 单射对 a 求和，得到 $\mathbb E_x\psi(x)\mathbb E_z|f_{\rm mid}(z+x)|\le\lambda$；卷积一侧同理。小部在 g 一侧上确界至多 $Lt_{j+1}$。在 f 一侧把 $A'$ 按序分成 J 个大小至多 $\lceil N/J\rceil$ 的连续组，同组贡献的估计须注意小部未必有界：**先在原式直接丢弃同组对**，主项损失至多 $2L/J$，f 非负，故只需比较异组。对有序异组矩形展开 $\psi$，每个调制因子可分成行、列两因子。由 h、k 分别单射及 Parseval，对任意模至多 1 的行列权，$N^{-2}\sum u_a v_b f_{\rm small}(h_a+k_b)$ 的绝对值至多 $t_{j+1}$（展开小部，对两个权的傅里叶系数用 Cauchy）。总计至多 $J^2Lt_{j+1}$。以上误差合计小于 $6\lambda$，故除以权上界 L 得 (217)，在有限多层中取最差常数。证明只用有限平均，并不要求 $N$ 为素数。

这也给 (212)、(216) 的自足证明（只需大模数的渐近版；小模数可直接计原相邻解）。下一步把顺序选为真实长度或值，检验三双窗远隔及两方向的相关量。

## 158. 第 158 轮：分离三段位置、长度及值，并反转相邻窗的次序 [自然语言证明]

沿 §156，$q^2\le B=o(nq)$。在 (216) 中可同时要求三个原始双窗两两秩距至少 $\gamma n$，其三个 l 两两相差至少 $\gamma q$，且任意指定两列的行次序满足预定全序。这里 $\gamma>0$ 只依赖 $\alpha$。另有常数 $D=D(\alpha)$，若 $B\ge Dq^2$，可按 h 值降序选择，得到
$$\boxed{h_a+k_b=y_d,\qquad h_a-h_d,\quad h_d-h_b,\quad h_a-k_b\ \ge\gamma B.}\tag{218}$$
三个不等式逐项成立，仍有 $\gg_\alpha nqB$ 解。按升序选择可使 $h_b-h_d,h_d-h_a,k_b-h_a\ge\gamma B$。两个方向分别保证，不说同一对行可交换。原始真延拓满足 $h_a<k_a$。

**排除坏对。** 在 §156 每个稠密带用 (217)。任意指定两列的行就确定第三行。在同带内固定一行和另一行的 l，第二个 h 随起点每步增加至少 q，故该行至多 $1+B/q$ 种。于是任一长度差小于 $\epsilon q$ 的损失为 $O(nq(1+\epsilon q)(1+B/q))$，可先固定足够小的 $\epsilon>0$。相应地，任意两行的 h 值差小于 $\epsilon B$ 损失 $O(nq(1+\epsilon B))$。若两行长度差至少 $\epsilon q$，则其首窗平均步值差至少 $\epsilon n/8-B/q\ge\epsilon n/9$（$h\ge nq/2$）。若两双窗秩距小于 $\gamma n$，较早起点后 $2\gamma n$ 步内的极差至少 $\epsilon n/9$，其中末端按实际长度截断；由总变差，至多 $O(\gamma n/\epsilon)$ 个这样的起点。每起点 q 个行、每行在任一位置至多 B 个解，取 $\gamma$ 充分小即得。最后 $|2h_d-h_a-h_b|=|(k_b-h_b)-(k_d-h_d)|\le Cq^2$，取 $D>10C/\epsilon$ 便得 (218)。因 $B=o(nq)$，该结果可把各对的窗和差压到总尺度的消失比例，同时使各自的实际秩相距为 n 的固定比例。

**次序边界。** 即使三列均单射也不能指定三个位置的任意排列。取 $h_a=a,k_a=a+1,y_a=2a+1$，$1\le a\le N/4$。任何重配必有 $2d=a+b$，所以 d 不能排在两个不同输入的同一侧。该模型不声称来自真实步列。(218) 也说明试图从反转本身得到连续和相等会缺少邻接。下一步改用同长窗平移一次、两次，把宽度从 $q^2$ 降到 q。

## 159. 第 159 轮：同一真实轨迹上两个窗的反向短移位 [自然语言证明，无需 (F)]

取 $q\to\infty,q=o(n)$，合法段如 §152。任取一族 A，行 $d=(i,l)$ 满足 $q\le l<2q,\ 0\le i,\ i+l+2\le m$。写
$$h_d=W(i,l),\quad z_d=W(i+1,l),\quad k_d=W(i+2,l),\quad e_d=h_d+k_d-2z_d.$$
给定 $\eta>0$ 和 $0<\beta\le1$，存在 $\gamma=\gamma(\eta,\beta)>0$，使得除少于 $\eta nq$ 行 d 外，**每行两个方向各至少有 $\gamma q$ 种整数 t** 满足
$$\boxed{\gamma q\le \pm t\le\beta q,\qquad h_d+t=h_a,\quad k_d-t=k_b,\quad a,b\in A,\quad e_a=e_b=e_d.}\tag{219}$$
还可要求三个原始轨迹（包括每行从 i 到 $i+l+2$ 的全部端点）两两秩距至少 $\gamma n$，l 两两相差至少 $\gamma q$，且 a,b,d 的 h 均在同一个宽 $\lfloor\beta q\rfloor$ 的格中。常数与所选族无关。这里不要求两个方向使用同一批绝对值。

**先证总量。** 对每个 $|A|\ge\alpha nq$ 及任一固定方向，证有 $\gg_{\alpha,\beta}nq^2$ 个三行解。严格递增给两次增量均至少 l，每次增量按 i 求和至多 $ln$。而
$$e_d=(a_{i+l+2}-a_{i+l+1})-(a_{i+2}-a_{i+1}),\qquad \sum_d |e_d|\le2nq.$$
故可保留至少半数的行满足 $k_d-h_d\le Cq, |e_d|\le C$，其中 C 只依赖 $\alpha$。在有限多 e 中取最大一类。此时第三列 $y_d=h_d+k_d=2z_d+e$ 单射，这是固定 e 的用途；h,k 本就分别单射。按 h 切宽 $\lfloor\beta q\rfloor$ 的格，共 $O_\beta(n)$ 格，至少 $\gg_{\alpha,\beta} n$ 格各有 $\gg_{\alpha,\beta}q$ 行。减去格左端及其两倍后在模 $2(C+3)q$ 中应用 (217) 于 $y_d-k_b=h_a$，行序按 $k_d>k_b$ 或 $k_d<k_b$，即指定 $t=k_d-k_b=h_a-h_d$ 正或负。无模回绕。每格有 $\gg_{\alpha,\beta}q^2$ 解。去掉 $|t|<\epsilon q$ 仅损失 $O(nq(1+\epsilon q))$。§158 的分离证明仍成立：固定 l 时每格至多两行，每起点至多 q 个 l，每行在指定位置至多 q 个解；取足够小的固定常数即可。

**从总量到逐行。** 若某方向有至少 $\eta nq/2$ 个坏 d，在这批行上单独应用总量结论，取 $\alpha=\eta/2$。所得每个解在原族也有效，给定 d 和 t 唯一恢复 a,b。让 $\gamma$ 不超过总量版的各间距常数且小于总量常数的一半即矛盾。两方向取并。这个论证无法将 $\beta$ 直接换成趋零量：在当前分格中，k 的范围仍为 $O(q)$，单格相对模数的密度可能趋零。

**形式化复核（§152、156 的群计数）。** `lake env lean experiments/erdos357/ShiftEnergy.lean`，Lean 4.33.0（`d8b18978322de05a8f3dba51ef03cf5461676c17`），实测 `exit 0 theorems 145 requests 145 reports 145`，无警告。新增 `memTranslated, translatedDisjoint, translatedCover, removalCount` 的 `#print axioms` 均为 `[propext, Classical.choice, Quot.sound]`。实际证明任意有限交换群的匹配平移、边不交、三角形被重配解的平移覆盖，并用 Mathlib 三角形移除引理给解数下界；只需覆盖方向。没有形式化从窗到带的筛选、(217) 的傅里叶证明或 (219) 的结论。

## 160. 第 160 轮：可预先指定短移位的生成集合 [自然语言证明]

在 (219) 中，对每个宽 $\lfloor\beta q\rfloor$ 的 h 格 v，允许预先任取 $T_v\subset\mathbb Z$，直径至多 q，大小至少 $\delta q$，$\delta>0$ 固定。记 $m_T(t)=\#\{x\in T:x+t\in T\}$。改变 $\gamma$ 使其也依赖 $\delta$，可在 (219) 保留所有结论并另要求
$$\boxed{m_{T_{v(d)}}(t)\ge\gamma q.}\tag{220}$$
例外 d 依赖所选各格的 T；不主张一个 d 同时适用于所有事后选择。

**证明。** 对 §159 中单个保留稠密格的固定 e 行集 U，写 $T=T_v$。对每个整数 u 取 $U_u=\{d\in U:h_d\in u+T\}$，至多 $2q+1$ 个非空集合且 $\sum |U_u|=|T|\,|U|\gg q^2$。故 $\gg q$ 个 u 各有 $\gg q$ 行。对每个这样的子族重复 (217)，得到指定方向共 $\gg q^3$ 个带 u 的解。给定一个解，$h_a=h_d+t$ 使其 u 重数至多 $m_T(t)$，因为 $h_d-u,h_a-u\in T$。若再要求 b 也在该子族，重数可能更小。去掉 $m_T(t)<\epsilon q$ 的三行解，带 u 计损失至多 $\epsilon q^3$，因未加权解至多 $q^2$。余者除以 $q+1$，仍有 $\gg q^2$ 个。继续 §159 的小移位、长度、间距筛选及逐行反证即得。

**回到 (1)。** 取 $q=\lfloor X/(8n)\rfloor\to\infty$，$X=o(n^2)$，$|A|\ge\alpha nq$，全部格指定同一 T。记 $P(t)$ 为满足 (219) 及 (220) 的行数除以 $nq$。两个方向分别有 $\sum_t P(t)\gg q$，从而分别有 $\gg q$ 个 t 同时满足
$$m_T(t)\gg q,\qquad P(t)\gg1,\qquad R_X(t)\ge P(t)/64.\tag{221}$$
事实上每个 d 贡献 $h_d,h_d+t$ 一项，h 单射且两值至多 $2qn\le X/4$，故 $R_X(t)\ge (9/16)(nq/X)P(t)$。四个窗中另有 $k_d,k_d-t$，没有将这两批项相加以免重复。若 T 是某个宽 q 步值带内的实际步值集合，则每个这样的 t 还同时有 $\gg q$ 个真实单步差生成对。$m\asymp n$ 时总有这样的带。即使进一步要求生成对的两步都离开这三条轨迹，也可先把输入族限制到离 T 所在秩段至少 $\epsilon n$ 的行：秩段长至多 $q+1$，损失 $O((q+\epsilon n)q)$，取 $\epsilon$ 小即可。此时三条轨迹都是这个受限族中的行。该联立条件比单个 $R_X(t)$ 下界保留了更多端点。

### 全局数学审计 32（第 156–160 轮）

1. **傅里叶归一。** §157 的正定权用群平均，非归一的频率和为 $\psi(0)$。有序主项由对称权折半前先用 g 的下界，两方向均适用。中频在每个固定 x 下用的是原始 y 单射，不需重配后的 y 单射；小频只估异组矩形。阈值虽极小，层数与 J 仅依赖密度。§159 的模数是偶数，第三列的单射在整数值域先由 $2z+e$ 推出，再由无回绕转入群内，未在偶模数中除以 2。
2. **窗口来源。** (216) 的 k 是相邻等长窗；(219) 的 k 是首窗向右滑两次，通常与首窗重叠。两者分离的对象都是三行之间。后一种需按 e 分组，有限样本中 $h+k$ 在整族确实会重复。三个 l 的间隔用 $B\ge q^2$ 或 $B\asymp q$，若直接换成 $B=o(q)$ 则每个固定 l 的计数上界中的 1 已无法忽略。单行方向也不能凭对称性翻转，见下列实测。
3. **与频谱假设的正面对照。** (221) 强迫 $Q_{2q}(\mu)\gg q$，但 (F) 下 §49 的周期模型在每个 $r\mid t,|t|\le q$ 处已贡献 $2rp^2/3+o(1)$。任意 T 都有 $\sum_{r\mid t}m_T(t)\ge |T|^2/r$，不能通过选择 T 让全部常数重数的热门差都避开周期格。若所有步均为 r 的倍数，(219) 自动只给 r 的倍数。因此尚无扣除有理主峰后的正下界，亦不能将 P 代入截断谱的系数公式。§19 有外段的对角下界、无外段的 (F) 及原题的区别不变。
4. **缺口和下一步。** 现可为任意稠密族保留同一轨迹两个锚点同时命中，但平移后两窗来自别的远端轨迹，未证明它们保有原先的同步滑动关系。下一步尝试用不同 e 或不同滑动步数的同一移位计数，对比 (F) 下的周期主项；优先检验允许的误差能否检测一个输入和输出共享的端点。三行重配不等于连续和碰撞，仍未解决原题。

**复核记录（§156–160）。** `python3 -B -W error experiments/erdos357/shift_energy_check.py` 全套通过。`ordered_recombination()` 在 16 个实际带中逐边检查 9312 个边不交三角形及全部 25568 个三角形，9 个带两方向计数不同。`opposite_shifts` 对 $(n,q)=(256,6),(2048,31),(4096,35)$ 得 `(180,0,0,0,0),(2446,1,1,0,17),(4226,2,1,1,25)`，依次为按格及 e 分组数、正负移位数、三轨迹不交数和 $T=\{0\le x<q:x\not\equiv1\pmod3\}$ 的差重数之和。最后一项也按 d,a 两行共同落入 $u+T$ 重计。未按 e 分组时，$(256,6)$ 的 189 行只有 182 个不同 $h+k$。`opposite_witness()` 得 `(151,11476,(3587,1,0,1,11))`：三段等差步用两步隔开，全部正差互异，$q=40,h_d=4561225,t=8$ 实现 (219) 的等式，三个长度分别为 53、47、43。这是稀疏有限例。`lake env lean experiments/erdos357/ShiftEnergy.lean` 同上版本，去掉两处多余的战术分支后无警告，`exit 0 theorems 149 requests 149 reports 149`。`gapCurvature, middleInjective` 的公理为 `[propext, Quot.sound]`，`oppositeShift, commonTranslateCount` 为 `[propext, Classical.choice, Quot.sound]`。只验证二阶差、中心单射的算术依据、反向等式及共同平移重数。`git diff --check` 及未跟踪研究文件的空白与证明占位符检查通过。

## 161. 第 161 轮：以一个真窗为中心，同时改变固定多个时刻的窗和 [引用线性方程组移除引理]

复查[原题](https://www.erdosproblems.com/357)与[讨论](https://www.erdosproblems.com/forum/discuss/357)。使用 [Král’, Serra, Vena, arXiv:0809.1846](https://arxiv.org/abs/0809.1846) 定理 1：有限域大小 P，固定 m 个变量、秩 k 的 k 条线性方程，若各变量集内只有 $o(P^{m-k})$ 个解，则可逐列删去 $o(P)$ 个值消灭全部解。定量常数只依赖删除比例、m、k。已核对定理陈述，未独立复审整篇证明。以下只在素域使用。

设 $J\ge1$ 固定，$q\to\infty,q=o(n)$。取任意族 A，每行 $d=(i,l)$ 满足 $q\le l<2q,\ i\ge J,\ i+l+J\le m$，记 $w_j(d)=W(i+j,l)$，$-J\le j\le J$，以及 $e_j(d)=w_{j+1}(d)-2w_j(d)+w_{j-1}(d)$（$|j|<J$）。给定 $\eta>0,0<\beta\le1$。存在 $\gamma>0$，使得除少于 $\eta nq$ 行外，每行 d 至少有 $\gamma q$ 个整数 t 满足
$$\boxed{\gamma q\le |t|\le \beta q,\qquad w_j(d_j)=w_j(d)+jt\quad(-J\le j\le J),\quad d_0=d,\ d_j\in A.}\tag{222}$$
所有 $d_j$ 的**整串二阶差相同**；任意两行的 l 相差至少 $\gamma q$，整条轨迹的秩距至少 $\gamma n$。可额外要求 (220)，以 $w_0$ 的宽 q 格指定 $T_v$。常数只依赖 $J,\eta,\beta$ 和可选的 $\delta$。不指定 t 的符号，不要求各非零 j 的输出窗来自同一个新起点。结论与 (F) 无关。

**局部化。** 先对任意 $|A|\ge\alpha nq$ 证 $\gg nq^2$ 个解。由 §159 的望远镜界及二阶差界，对固定 $2J+1$ 个时刻分别筛掉少数行，保留正比例行使所有 $|e_j|\le C$、$w_1-w_0\le Cq$；取最大的一种 e 向量。于是
$$w_j(d)=w_0(d)+jD_d+b_j,\qquad D_d=w_1(d)-w_0(d),\quad b_0=b_1=0,\quad |b_j|=O_J(C),$$
因为余项的二阶差已固定。按 $w_0$ 宽 q 分格，每格再按 $D_d$ 宽 $\lfloor\beta q\rfloor$ 分组。共有 $O(n)$ 组，每组至多 q 行，故有 $\gg n$ 组各有 $\gg q$ 行。各列 $w_j$ 分别单射：指定 j 恢复原长和起点。

**移除与恢复。** 每组 U 选格左端 H，对各列取 $X_j=\{w_j(d)-H-b_j:d\in U\}$，所有值绝对值至多 $(1+JC)q$。在 $8(1+JC)q<P<16(1+JC)q$ 的素数模下，令 $x_{j-1}-2x_j+x_{j+1}=0$。整数与模方程等价，秩为 $2J-1$，因 $x_0,x_1$ 决定全体且可任取。原行给 $\gg q$ 个逐列不交的解，消灭它们须总共删 $\gg q$ 个值。故所引定理给 $\gg q^2$ 个解。由 $x_0$ 唯一恢复 d，置 $t=x_1-x_0-D_d$。此时 $x_j=x_0+j(D_d+t)$，唯一恢复所有 $d_j$。注意 $x_1$ 与 $x_0$ 可能来自不同行，**仅按 D 分组并不保证 $|t|\le\beta q$**。故在应用上述移除之前，把 $D_d$ 以及 $w_0(d)$ 两者均再切成宽 $\lfloor\beta q/3\rfloor$ 的子格，代价为固定因子。此后 $|t|\le 2\beta q/3$。要加 (220)，对每组先用 §160 的共同平移法筛 $w_1$ 落入 $u+T_v$ 的子族，$w_1$ 极差至多 q；按 $w_1(d_1)-w_1(d)=t$ 控制重数。小 t 总共损失 $O(nq(1+\epsilon q))$。

**联合分离。** 每组固定任意两列值即决定整个解，因不同 j 的差在素域中可逆。每个 l 在一组中有至多两行。故删去长度差 $<\epsilon q$ 的解总计 $O_J(nq(1+\epsilon q))$；其后用 §158 的首窗平均步值差论证（此处用中心窗），任一原始轨迹近另一个时，存在起点附近的大极差，损失可任意小。最后按坏 d 单独应用总量下界得到逐行结论。此时改变的是轨迹的一阶差，二阶差原样保留。若要求全部 $w_j(d)+jt$ 也是同一条实际滑动轨迹，则 j=0 的正差唯一性会迫使原起点及长度不变，进而 $t=0$。所以 (222) 的解必须拆到不同轨迹。首个缺口是能否迫使至少两个时刻来自同一实际输出轨迹，或对相同长度的输出重用给出有效反向界。

## 162. 第 162 轮：同一条输出轨迹的障碍与实际稀疏对照 [确定性排除、稀疏合法构造]

**比 §161 末尾更强的排除。** 若某一输出行 a 在两个不同时刻 j,k 实现 (222)，又有相同二阶差向量，则 $w_s(a)-w_s(d)-st$ 的二阶差恒为零，在两点为零故处处为零。在 0 处用正差唯一，得 $a=d$，再得 $t=0$。而同一 $w_0$ 宽 q 格中，任何两行 l 相同也必相同，因同长首窗步进至少 q。因此不能把 (222) 的同组解改为两时刻共行；这一方向的缺口由等式本身强制，停止该尝试。另若两输出只要求共用一个前缀端点，在 §161 的有界 D 及 e 组内它们的实际窗和差 $O_J(Cq)=o(n)$；同起点或同终点的不同窗差至少 $n/2$，首尾相接时两个中心起点相距 $O(q)$，已被宏观分离筛掉。

**可实现的规模。** 固定 $J\ge1,0<\beta\le1$，取充分大的二幂 q。对预定任意 R，有合法稀疏段及一行 d，可在 $\asymp_{J,\beta} q/\log q$ 个**连续正整数** $t\asymp_{J,\beta} q,\ t\le\beta q$ 上同时实现 (222) 的等式。所有二阶差为零，全部中心在一个宽 q 格中，每个 t 内各行长度两两差 $\gg_{J,\beta} q$，不同 $(j,t)$ 的非中心输出和一个共用中心的整段秩距均大于 R。R 先于 n，未得到 $\gamma n$ 的间距。

**选长度。** 取 $a=\min(\beta/4,1/(100J))$，选中心素数 $l_0\in(1.4q,(1.4+a/10)q)$。对每个非零 $|j|\le J$ 在 $((1.4+3a)q,(1.4+4a)q)$ 预留一个互不相交、闭包有正比例间隔的子区间（宽度 $\gg_J aq$）。由素数定理每段均有 $\gg_{J,\beta}q/\log q$ 个素数。对从 $\lceil aq\rceil$ 开始的 $M=\lfloor c q/\log q\rfloor$ 个 t，逐个给每个 j 选不同素数 $l=l_{jt}$，记 $D_{jt}=j(l_0+t-l)$。令中心 $D_0=0$。所有 $|D_{jt}|<q/10$。要求不同包的
$$D_{jt}+s l_{jt}=j(l_0+t)+(s-j)l_{jt},\qquad |s|\le J\tag{223}$$
互不相等（中心为 $s l_0$）。其中 $s=j$ 的值预先固定，与中心及彼此均不同：不同 j 的主项相差至少 $l_0$，误差至多 $4Jaq$；同 j 下 t 不同。其余每一式对任一已选值及所有预先固定值至多禁止一个素数；共禁 $O_J(M)$ 个，取 c 足够小即可。

**整数实现。** 中国剩余定理选任意充分大的 H 使 $H\equiv q/2\pmod q$，且每包 $H+D\equiv0\pmod l$（含中心），因为各 l 是不同奇素数。每包取 $l+2J$ 个连续整数，以 $(H+D)/l$ 为中间步。时刻 s 的长 l 窗和恰为 $H+D+s l$，故 (223) 取 $s=j$ 即 $H+j(l_0+t)$。按 l 递减拼接各包，H 足够大时严格递增，最小步大于最大步一半。两包中长度 u,v 的窗若和相同，令 H 沿同一同余类增大，只有 $u/l=v/l'$ 可能持续；候选有限，所以充分大 H 同时排除不同系数。互素性及包长 $<2l$ 迫使 $u=l,v=l'$，已由 (223) 排除。同包由不同长度主系数不同、相同长度单调解决。包间插入 $R+1$ 个补步，各在互不交的预定有序区间中独立均匀取值，每个区间含 $\gg_{q,J,R} H$ 个整数。任一碰撞消去公共部分后，若还含补步，固定其余步时该步至多一种，有限并集概率趋零；否则是包内两窗相等或正和为零，均不可能。总步数在 q,J,R 固定时与 H 无关。此例没有正密度，且每个新输出都另建一包。下一步改查改变斜率以外的实际重用条件，尤其是固定端点两侧的步值同时出现时是否仍可分离。

## 163. 第 163 轮：同时保留两个端点的完整局部步列 [引用 §161 的外部定理]

仍取 §161 的族 A、固定 J 和 $\eta>0$。把行记为 $d=(i,l),r=i+l$，记 $H_d=S_r-S_i, A_d=a_{i+1}, B_d=a_{r+1}$（A 带下标时为数），
$$L_d(u)=S_{i+u}-S_i-uA_d,\quad R_d(v)=S_{r+v}-S_r-vB_d,\quad F_{uv}(d)=S_{r+v}-S_{i+u},\qquad |u|,|v|\le J.$$
称 $(L_d,R_d)$ 为行的两端图样。对除少于 $\eta nq$ 个 d 以外的每行，存在至少 $\gamma n^2$ 对不同的有序步值 $(x,y)$，满足
$$\boxed{x=A_a,\quad y=B_b,\qquad H_d-u x+v y+R_d(v)-L_d(u)=F_{uv}(d_{uv})\quad (|u|,|v|\le J).}\tag{224}$$
这里 $d_{00}=d$，所有行 $a,b,d_{uv}$ 均属原族，在同一宽 n 的 H 格，且两端图样完全相同。它们的完整秩段两两距至少 $\gamma n$，l 两两相差至少 $\gamma q$。还可要求 $|x-y|\ge\gamma n$。常数只依赖 $J,\eta$。例如整张表在 u 方向的连续变化就是 a 行左端的真实步列（取负号），v 方向为 b 行右端的真实步列；每个表值又真实出现于另一行的指定位置。这里 x,y 不能解释为 d 的相邻两步。

**证明。** 先对 $|A|\ge\alpha nq$ 证总量 $\gg n^3q$。由固定宽端点邻域的总变差界，除去至多 $O_J(nq/C)$ 行，两端的步极差都至多 C，故取固定一种整数图样仍有 $\gg nq$ 行。按 $\lfloor H_d/n\rfloor$ 切成 $O(q)$ 带；每带 H 单射，故 $\gg q$ 带有 $\gg n$ 行。固定带左端 h，$F_{uv}$ 每一列单射（反推 i,r），$A_d$、$B_d$ 分别最多二对一（固定一端后，另一端三种选择使 H 跨至少 n）。贪心挑 $\gg n$ 行使这两列也各自单射。以 $A_d,B_d,F_{uv}(d)-h-R_d(v)+L_d(u)$ 的各列值为变量集，要求
$$Z_{uv}=Z_{00}-u x+v y\qquad ((u,v)\ne(0,0)).$$
各变量绝对值至多 $(2J+1)n$。取 $P\asymp_J n$ 的素数大于 $10(2J+1)n$，模解即整数解；系统秩为格点数减一，恰有三个自由量。所选原行给 $\gg n$ 个逐列不交的解，故 §161 所引定理给每带 $\gg n^3$ 个解。每个解唯一恢复全部行，且由 d,x,y 唯一决定。

**复核分离。** 任两列作为 $(Z_{00},x,y)$ 的线性形式不成比例。故固定两列所用的行至多 $P=O_J(n)$ 个解。带中给定 l 至多 $1+n/q$ 行，固定 i 至多两行。于是某一对列的长度差 $<\epsilon q$ 或秩段距 $<\epsilon n$ 共损失 $O_J(n^2((1+\epsilon q)(1+n/q)+\epsilon n+q))$ 个解每带，取小常数后可删。$|x-y|<\epsilon n$ 也仅损失 $O(n^2(1+\epsilon n))$ 个解。最后按坏 d 应用总量反证。这里端点的局部相邻关系只在每一行内部保留；原行满足 $B_d-A_d=O(q)$ 的情形也容许重配后 $|y-x|\gg n$。下一步核查这种斜率改变的代价，并检验能否用固定宽 n 带的结论强迫 $|y-x|=O(q)$。

## 164. 第 164 轮：商与余数分别计数，保留宽 q 的步值差 [引用分部超图移除引理]

**有限群引理。** 固定 $s\ge3$，V 为有限交换群，$L_i:V\to G_i$ 是满同态，$|G_i|=N$，各核 $K_i$ 的和为 V。若 $E\subset V$ 有 $|E|\ge\delta N$ 且每个 $L_i$ 在 E 上单射，则
$$\boxed{\#\{v\in V:\ \forall i,\ L_i(v)\in L_i(E)\}\gg_{s,\delta}|V|.}\tag{225}$$
引用 [Tao, *A variant of the hypergraph removal lemma*, arXiv:math/0503572v2](https://arxiv.org/abs/math/0503572) 推论 1.14 的分部版本，取 s 个部、每条边缺一个部的单纯形。已核对推论陈述，未独立复审超图正则性证明。取第 i 部为 $K_i$，缺 i 边的条件是 $L_i(\sum_{j\ne i}u_j)\in L_i(E)$。令 $P=\prod_i|K_i|$。全体顶点元组的和映射满射，故每个 v 有 $P/|V|$ 个原像。E 的原像给至少 $\delta NP/|V|$ 个边不交单纯形：固定缺 i 边就恢复 $L_i(v)$，故恢复 E 中的 v，再相减恢复 $u_i$。而每类边总容量 $P/|K_i|=NP/|V|$。删除比例各小于 $\delta/(2s)$ 不能除尽，故共有 $\gg_{s,\delta}P$ 个单纯形，除以原像重数即得。这里只给使用的特殊形式，不声称一般群移除定理为新结果。

**不同宽度的整数推论。** 固定 J,C，令 $q\to\infty,q=o(n)$。有 $\ge\delta n$ 个原始三元组 $(h,x,z)$，$0\le h,x\le n,0\le z\le Cq$，下列每个坐标分别单射：
$$x,\qquad x+z,\qquad h+(v-u)x+vz\quad (|u|,|v|\le J).$$
则要求每个坐标取自相应原始值集，至少有 $\gg_{J,C,\delta} n^2 q$ 个整数三元组。给定固定 $\epsilon>0$，也可使 z 距某个原始 z 小于 $\epsilon q$，下界常数再依赖 $\epsilon$。

具体将 $h=qH+h_0,x=qX+x_0$，$0\le h_0,x_0<q$。令 $V=(\mathbb Z/P)^2\times(\mathbb Z/Q)^3$，参数为 $(H,X;h_0,x_0,z)$，取整数 $P=\lceil K n/q\rceil,Q=Kq$，K 为足够大的固定整数。上列坐标分别改为
$$ (X,x_0),\quad (X,x_0+z),\quad (H+(v-u)X,h_0+(v-u)x_0+vz).$$
模数依次为 P,Q，不做进位。每个坐标满射，中心与第一列的核已张成 V，且各像群大小 $PQ\asymp n$。每个原始坐标对的整数线性组合（首项乘 q 加次项）恢复原始值，故单射继承。由 (225) 得 $\gg |V|\asymp n^2q$ 个解。中心和第一列先恢复 $H,h_0,X,x_0$ 的普通整数代表，再由第二列恢复 $z$ 为某个原始 $x_0'+z'$ 减 $x_0$，故 $|z|\le(C+1)q$。例如 $K=100(J+1)(C+2)$ 取上整，各列两个分量与原始分量的差分别小于 P,Q，故全部提升为整数等式。恢复出的三元组互异。若需让 z 在原始斜率的 $\epsilon q$ 邻域内，先将 $x_0$ 和 z 分别切宽 $\lfloor\epsilon q/4\rfloor$ 的子格，取最大组；则 z 与选中组内任一原始斜率差 $<\epsilon q$。**不保证**精确落在原始 z 的最小闭区间内，尤其不能指定单个 z。下节用这种带余量的版本。

## 165. 第 165 轮：两端步列来自同一个短段，所有交叉窗仍可分离 [引用 §164 的外部定理]

用 §163 的记号，$D_d=B_d-A_d$，固定 $0<\beta<1/4$，J 和 $\eta>0$ 固定。除少于 $\eta nq$ 行 d 外，每行有 $\ge\gamma nq$ 对不同的 $(x,y)$ 实现 (224)，其中 $x=A_a,y=B_b$，并有
$$\boxed{\begin{gathered} |i_a-i_b|\le |A_a-A_b|<\beta q,\quad z=y-x,\quad q/2\le z\le Cq,\\ |z-D_c|\in[\gamma q,\beta q]\quad(c=a,b,\text{ 或任一 } d_{uv});\\ F_{jj}(d_{jj})=F_{jj}(d)+j(z-D_d)\quad(|j|\le J).\end{gathered}}\tag{226}$$
各行同一 H 带且两端图样相同。除 a,b 这一对外，所有行对的 l 相差至少 $\gamma q$、秩段相距至少 $\gamma n$。a,b 可以要求为不同行，$|i_a-i_b|\ge\gamma q$。常数只依赖 $J,\eta,\beta$。特别，$x,y$ 本身是同一个真实短段两端的步，$r_b-i_a\in[(1-\beta)q,(2+\beta)q]$，但没有把该段的和用作 $H_d$。这正是 (224) 中原先的 $\gg n$ 步值差无法给出的情形。

**起始筛选。** 对任意 $\ge\alpha nq$ 行先如 §163 取相同图样，并用 $\sum D_d\le 2nq^2$ 要求 $q\le D_d\le C_0q$。每个保留带以 $h=H_d-\text{带左端},x=A_d,z=D_d$ 应用 §164；保留 $A_d\bmod q$ 和 $D_d$ 各自宽 $\lfloor\beta q/4\rfloor$ 子格的最大组。每带有 $\gg n^2q$ 个解。因为第二列是 $(X,x_0+z)$，它和第一列高位相同，故 a,b 的 $A_a,A_b$ 在同一宽 q 格，且余数之差小于 $\beta q/4$。所以 $z=D_b+(A_b-A_a)$，与每个所选原始 D 相差小于 $\beta q$。各 $F_{uv}$ 列还原至 (224)，对角代入即得 (226) 最末式。

**去掉退化。** 逐带计三元组 $(h,x,z)$。固定任一列的行 c，再固定 z，至多 $O_J(n)$ 个解：步列固定 x 或 $x+z$，窗列固定 $h+(v-u)x+vz$。所以 $|z-D_c|<\epsilon q$ 的损失每列至多 $O_J(n^2(1+\epsilon q))$。同样，$|i_a-i_b|<\epsilon q$ 时选 a 后仅 $O(1+\epsilon q)$ 个 b（起点在所选行单射），再选 h，代价同阶。

**按对角分类。** 设窗列的编号为 $p=v-u$，两步列记为同一额外编号。不同编号的任两列固定两个行值后，固定 z 就决定 h,x，因而只余 $O(q)$ 个解。长度相差小于 $\epsilon q$ 的损失每对至多 $O(n(1+\epsilon q)(1+n/q)q)$，仍可略去。若两窗列编号相同，则第二列的去图样值与第一列只差 $(v'-v)z=O_J(q)$。在固定第二行长度 l 后，实际 $F_{u'v'}$ 是长 $l+p$ 的窗，随起点步进至少 $q-2J$，故至多 $O_J(1)$ 种。两列又决定 z，余下 h,x 至多 $O_J(n)$ 种。总损失 $O_J(n^2(1+\epsilon q))$。这样除 a,b 外任意两行长度均相差至少 $\epsilon q$。所有行的 $H_c$ 在同一宽 n 带内，$n=o(nq)$，故如 §158 有固定比例的平均步差。删去靠近大极差的起点时须跨带合计：至多 $O(\epsilon' nq/\epsilon)$ 个原始行，每行在任一列至多 $O_J(nq)$ 个解，取 $\epsilon'$ 充分小。得到总量 $\gg n^2q^2$，再限制到坏 d 子族即得逐行版本。

**同一 t 的重用。** 固定 d，每个 $t=z-D_d$ 至多 n 个 x，t 仅 $O(q)$ 种。故 $\gg q$ 个 t 各有 $\gg n$ 个 x 同时补全 (222) 的整个对角和其余所有格点；t 固定时每个对角格的实际输出窗已由正差唯一性固定。特别在 $|A|\gg nq$ 时有 $\gg q$ 个 t 各自对 $\gg nq$ 行 d 有上述补全，取 $q=\lfloor X/(8n)\rfloor$ 则这些 t 的每个非零 $|j|\le J$ 都有 $R_X(jt)\gg1$（用 $F_{jj}(d)$ 单射且两窗均长 l 或对应的 $l_{d_{jj}}<2q$）。这里无需 (F)。

### 全局数学审计 33（第 161–165 轮）

1. **外部定理范围。** §161、163 的有限域移除只取固定列数和秩。§164 用分部单纯形移除，相同像群大小保证 E 所对应的全体顶点元组在每类边容量里占固定比例。核和满射用于每个目标都有相同原像数，逐列单射只对 E 要求。未将不同大小模数当成同一素域；整数恢复核对两个分量后才按 q 合并。各处引文均未形式化为本项目 Lean 推论。
2. **隔离与对照。** (223) 的不同质数仅用于不同包，包内多时刻靠等差步直接计算。R 在 H 之前固定。此例可有许多 t，但一个 t 一个时刻另建一包，未实现 (226) 的多次补全。(226) 并未延续 (224) 中 a,b 彼此远隔的要求，事实上 x,y 的秩距小于 $3q$。同一对角的计数需要真实同长度单调性，直接对所有列对套不同编号的秩二估计会漏掉一个 $n/q$ 因子。
3. **主动检验邻接。** $x=a_{i_a+1},y=a_{r_b+1}$ 的秩与步值完全真实。若 $H_d=S_{r_b}-S_{i_a}$，正差唯一会强迫 $i_a=i_d,r_b=r_d$，违反已得分离。仅要求 $z=D_d$ 会令所有对角输出等于 d 行原窗，亦不在计数内；该等式在每个 d 下即使有 n 次也只占所计 $nq$ 的 $O(1/q)$。这量化了用主项恢复实际邻接的困难。
4. **目标核对。** (226) 用无谱前提实现此前的短移位多时刻计数及真实短段补全。固定 J 的 $R_X(jt)$ 联立下界仍与有理主峰相容。无外段的整段 (F) 仍未排除，§19 的对角质量仍未推出碰撞。下一步固定 d,t，查 $\gg n$ 个补全所对应实际短段的和与 $H_d$ 的偏差能否在远小于 n 的值带内集中；若同一 z 反复使用，须保留其真实步对和秩距。没有完成原题的 Lean 证明。

## 166. 第 166 轮：补全的真实整表与输出整表相距总尺度，固定短移位时也不能靠近 [确定性推论]

沿 §165 选出的每条记录，令 $U=S_{r_b}-S_{i_a}$，$\Delta=H_d-U$。因为两端图样完全相同，(224) 给
$$\boxed{F_{uv}(d_{uv})=S_{r_b+v}-S_{i_a+u}+\Delta,\qquad |\Delta|\ge n|i_a-i_b|/2-n\gg nq.}\tag{227}$$
即全部 $(2J+1)^2$ 个输出由同一块真实前缀差表平移同一个大整数得到。在对角线上还由 (226) 实现短移位。下界由 $\Delta=H_d-H_b+S_{i_a}-S_{i_b}$ 和 H 同带直接推出；充分大 q 时其符号即 $i_a-i_b$ 的符号。因而不能让这些补全偏差靠近零，哪怕只要求 $o(nq)$。

**对任意中心值的集中上界。** 固定 d 和 $t=z-D_d$，即使事后选取长 L 的任一实区间，也至多有
$$O\big(q(1+L/q)\big)=O(q+L)\tag{228}$$
个不同 $(x,y)$ 使 $\Delta$ 在其中。因为真实长度 $r_b-i_a\asymp q$，每个长度的 U 每步增加 $\gg q$，每个起点和终点恢复 x,y。故 $L=o(n)$ 时不可能覆盖固定 d,t 的正比例补全。更强：遍历 §165 的全部三元组 $(d,x,y)$，对**每个 d 预定任一长 L 的区间**，即使 $L=o(nq)$ 也只覆盖 $o(n^2q^2)$ 条。固定 d 后 (228) 不依赖 t 就成立，因 $U$ 恢复整对 x,y；总计 $O(nq(q+L))$。若区间依赖 t，上界须再乘 $O(q)$，不能无损替换。下一步应保留两种尺度，查同一大平移在许多 d 上的重复与小 t 的关系，而不再要求 (227) 的大平移消失。

**复核记录（§161–166）。** `python3 -B -W error experiments/erdos357/shift_energy_check.py` 全套通过。`tilted_witness()` 以 $J=2,q=128,t=3,4$ 构造九个整数包，中心和 `19468356606716144757440`，1559 步、1216020 个互异正差，同时检查五个时刻。第一次给大整数区间用 `random.sample` 超出机器字长，改为四个互不交区间内各用 `randrange`，种子 357。该例验证具体等式与合法性，不要求满足素数渐近筛选的区间常数。`kernel_lifts()` 得 `(72,288,1440,41)`：72 元群中每值有 288 个核元组原像，五个匹配值产生 1440 个边不交单纯形，共 41 个允许的群值。`translated_grids` 在 $(128,6),(512,9),(2048,16)$ 得 `(4332,2442,12996),(91360,59791,274080),(1836532,1499277,5509596)`，依次为三行组合数、$|\Delta|>n$ 的个数和对角恒等式数。后者检查整表平移、商余合并、偏差下界，未要求平移后的每项再次被实际占用。

`lake env lean experiments/erdos357/ShiftEnergy.lean`，Lean 4.33.0（`d8b18978322de05a8f3dba51ef03cf5461676c17`）无警告，`exit 0 theorems 154 requests 154 reports 154`。`twoTiltTimes, kernelFace` 的公理为 `[propext, Classical.choice, Quot.sound]`，`liftGrid, diagonalTilt, largeTranslation` 为 `[propext, Quot.sound]`。`kernelFace` 直接验证核元组在 E 的原像中共用一面即相等；其余四条为整系数仿射恢复、商余合并和两种平移的算术引理。未形式化 (225) 的全部计数、分部超图移除、整列极限、稀疏构造族或原题。`git diff --check` 及未跟踪文件行尾和证明占位符检查通过。

## 167. 第 167 轮：在短移位和整个对角命中条件下检验任一交叉窗 [条件性推论，假设 (F)]

回到 §49、103 的好尺度和 (F)。用 $q=\lfloor X/(8n)\rfloor$（§103 的 q 是这里的约八倍），§163 的 $J$ 固定。取实际行 $d=(i,l)$、$q\le l<2q$，和任意整数 $1\le z\le Cq$。对每个 z，$\mathcal X_z$ 可取全部或任意部分同时满足 x 与 $x+z$ 均为实际步值的 x。记 $U_z(x)$ 是这两步前缀起点之间的实际窗和，$t=z-D_d,\Delta=H_d-U_z(x)$。对固定 $u\ne v, |u|,|v|\le J$ 写
$$Y_{uv}=H_d+(v-u)x+vz+R_d(v)-L_d(u),\qquad b_B(y)=1_{0\le y\le X}(I_B(y)-rp_B1_{r\mid y}),$$
其中 B 是 §52 允许的任意选段。则对每个 z 可独立指定模至多 1 的列权 $g_z(x)$，有
$$\boxed{\sum_{z,d}\ \sup_{I\ \text{区间}}\left|\sum_{x\in\mathcal X_z:\ \Delta\in I}g_z(x)b_B(Y_{uv})\right|=o(nqX).}\tag{229}$$
尤其可以先要求 t 落入任意集合、所有 $F_{jj}(d)+jt$ 同时命中、d 属于任意族，再按每个 d,z 选择偏差区间。允许指定任意 B，但一次选定整批 B。单项的行权、列权及区间之外，不能任意挑出依赖 $(d,x)$ 的边。

**证明。** 暂时不选区间。对固定 z，矩阵项只需把 h 行移到 $H_d+vz+R_d(v)-L_d(u)$，列 k 取 $(v-u)x$。首先限制两端图样的全部步极差不超过任意固定 K，例外 $O_J(nq/K)$ 行，固定图样只有有限种，每种中 h 单射。列也单射，可统一补足至 n 个整数（任意添列、权取零）。应用 (150) 得算子范数 $o(\sqrt{nX})$，故逐行绝对值之和由 Cauchy 为 $o(nX)$，一致于 z、权、列集和 B；先取 n 再取 K。要取区间，按 $U_z(x)$ 排列 x，分成 M 个大小至多 $\lceil n/M\rceil$ 的连续组。区间选择对每行至多切开两组，其余整组的误差由 M 次固定列权结论控制。先固定 M 再令其增大。注意 $v=u$ 时所有列重合，此证法不适用。实际 $H_d\in[nq/2,2nq]$，其余项 $O_J(n+Cq)$，故充分大 n 时均在 $[0,X]$。

**主项核查。** 若列仅保留两步为 r 的倍数的 x、行仅保留 $r\mid H_d$ 且两端固定邻域各步为 r 的倍数，则 $r\mid Y_{uv}$，故主项为 $rp_B$ 乘实际加权候选数。删去的行 $o(X)$（§49 饱和及坏步最多关联 $O_J(q)$ 行）；每 z 至多删 $o(n)$ 列。对整张表中任何一个预先指定的非对角格均成立。对角全命中和非对角格的再次命中在这里分开计。下一步检验可否把 (226) 的补全数量下界转入 (229) 的候选池，而不把整表命中的边作为任意权插入。

## 168. 第 168 轮：保留同一批对角命中，任一交叉窗可指定输出位置 [条件性推论，(F) 及 §164 的外部定理]

对行 d 及 z 定义候选列 $X(d,z)$ 如下。x 和 $y=x+z$ 为实际步，其前缀起点为 $i',r'$，要求 $q/2\le r'-i'\le3q$，两个端点的完整图样按 §163 定义，与 d 的图样逐项相同。于是每个 $Y_{uv}$ 都是实际窗 $S_{r'+v}-S_{i'+u}$ 加 $\Delta$。**不在此候选定义中要求任何 $Y_{uv}$ 被占用**。记 $B=[b_1,b_2]$ 为任意连续步段，$I_B$ 只数完整包含的正窗。则在 §167 下，固定 J，
$$\boxed{\sum_{d,z}\sup_{I,B}\max_{u\ne v}\left|\sum_{x\in X(d,z),\ \Delta\in I}\big(I_B(Y_{uv})-rp_B\big)\right|=o(nqX).}\tag{230}$$
和式中 z 在 $[1,Cq]$。**B 也可逐 d,z 选择**，不能依赖 x。证明：固定 K 限制行端点的极差，按有限图样分别在 (229) 选择列集。用 §167 的整除筛换成常数主项。将步秩按 $\lceil\epsilon n\rceil$ 分格，在全部格端点确定的有限多区间上同时应用 (229)；任意 B 由内外夹逼，两个 $p_B$ 相差 $O(\epsilon+1/n)$，因每步至少 $n/2$。按 n、K、$1/\epsilon$ 的次序取极限。这个夹逼使用的是 $I_B$ 的非负性，没有对中心化误差逐点作单调假设。

**接入 (226)。** 给定 $\eta>0$，先以 $\eta/2$ 应用 §165 得常数，再由 (230) 取趋零阈值，使仅 $o(qX)$ 个 $(d,z)$ 的上确界误差超过 $o(n)$。故除少于 $\eta nq$ 行外，每行仍有 $\gg q$ 个 t 具有 §165 的全部对角输出和 $\gg n$ 个实际整表补全，同时在包含这些补全的较大候选池 $X(d,z)$ 上，**任意**保留 $\ge\epsilon n$ 个候选的偏差区间 I，任意长度 $\ge\epsilon n$ 的输出段 B 及任一非对角格，均有
$$\#\{x\in X(d,z):\Delta\in I,\ I_B(Y_{uv})=1\}=(rp_B+o_\epsilon(1))\#\{x\in X(d,z):\Delta\in I\}.$$
此处 $\epsilon>0$ 任意固定，所选 d,t 不需依赖它。所有这些候选保有相同的对角，因 $Y_{jj}=H_d+jz+R_d(j)-L_d(j)$ 不依赖 x。单格命中的 x 可能无法补全其他格；因此这是对角与一个任意交叉窗的联合主项，不是将 (230) 条件化到整表已命中的样本。

## 169. 第 169 轮：大平移逐值取绝对值，保留任意真实输入权 [条件性推论，(F)]

复查[原题](https://www.erdosproblems.com/357)与[讨论](https://www.erdosproblems.com/forum/discuss/357)。沿 §167 取 q。令 $e=(i,j)$ 表示两个前缀秩，$q/2\le j-i\le3q$，$U_e=S_j-S_i$，$h=U_e+\Delta$，$g_e$ 为模至多 1 的**任意**权，f 为支撑于 $[0,X]$ 的任意模至多 1 的函数。取固定非零整数 u，删去越界项。对 §167 的 $b_B$ 有
$$\boxed{\sum_{\Delta\in\mathbb Z}\left|\sum_e g_e f(h)b_B(S_j-S_{i+u}+\Delta)\right|=o(X^2).}\tag{231}$$
对移动右端而左端不动同样成立。该式允许按每个大平移的实际误差任意取符号，输入窗与中心命中各自可以任意筛选。此处 f 不能随 e 变化；特别不能先按每个 e 的 z 挑 d。证明只用 (84) 与正差唯一性。

**权的频谱。** 取 $N=8X$，在 $\mathbb Z/N$ 用归一化傅里叶系数，$e_N(x)=e(x/N)$。$k_i=S_i-S_{i+u}$ 随 i 严格单调，$|k_i|\le |u|n$。对每个频率 a 置
$$M_i(a)=q^{-1}\sum_j g_{ij}e_N(-aU_{ij}),\qquad D(a)=n^{-1}\sum_i|M_i(a)|^2,\qquad d_0=(nq^2)^{-1}\sum_e|g_e|^2.$$
有 $d_0=O(1/q)$ 且
$$\sum_{a\bmod N}|D(a)-d_0|^2=O(1).\tag{232}$$
事实上差 $U_{ij}-U_{ij'}=S_j-S_{j'}$ 非零时至多一种有序 $(j,j')$，无模混叠，i 至多 $3q+1$ 个，所有三元组至多 $O(nq^2)$。故 Parseval 左侧至多 $O(Nq\cdot nq^2/(nq^2)^2)=O(1)$。对右端移动，固定 j 对 i 求和即可。每个固定 $\epsilon>0$ 仅 $O(\epsilon^{-2})$ 个 a 有 $D(a)>\epsilon$，无需知道位置。

**测试任意平移权。** 将绝对值换成权 $w(\Delta)$，模至多 1，只需 $|\Delta|\le X$。改为对 h 求和后内层为 $q^{-1}\sum_j g_{ij}w(h-U_{ij})$，其频率 a 的系数是 $\widehat w(a)M_i(a)$。只留 $D\le\epsilon$ 时，按 i 与 h 的归一化均方至多 $\epsilon\sum_a|\widehat w(a)|^2\le\epsilon$，故对总量贡献 $O(\sqrt\epsilon X^2)$。其余每个 a 对应
$$q\widehat w(a)\sum_{i,h}M_i(a) f(h)e_N(ah)b_B(h+k_i)=o(X^2).$$
这是 (84) 分 $O_u(1)$ 个宽 n 带、用 $\|M\|_2=O(\sqrt n)$ 和 $\|f\|_2=O(\sqrt X)$ 的结果，一致于 a。先令 n 增大再令 $\epsilon$ 趋零。只有 w 用了周期延拓，h 与 $h+k_i$ 均按实际整数取值。若 $f=I_A1_{[0,X]}$，主项可换为 $rp_B$，因 $r\nmid h$ 的占用仅 $o(X)$，$r\nmid k_i$ 的 i 仅 $o(n)$。下一步检查能否同时控制以每个 $\Delta$ 自选的输出段，并把 (232) 的条件改为两端都移动时仍可验证的版本。

## 170. 第 170 轮：同一大平移上保留短移位的两个来源 [条件性推论，(F)]

令 e 如 §169，$z_e=a_{j+1}-a_{i+1}$，d 如 §163，$H_d=U_e+\Delta$。只用两个端点各有 J 步余量的行。令 $\mathcal P$ 是**预先固定**的筛选：可要求 e,d 各在任意预定的族中，可要求各自两端图样相同于对方相应图样。取固定的非零 u，$|u|\le J$。则
$$\boxed{\sum_\Delta\sup_{B,L,M}\left|\sum_{\substack{(e,d)\in\mathcal P,\ H_d-U_e=\Delta\\ z_e\in L,\ D_d\in M}}\big(I_B(S_j-S_{i+u}+\Delta)-rp_B\big)\right|=o(X^2).}\tag{233}$$
B 是输出步秩区间，L,M 是任意整数区间，三者可随 $\Delta$ 改变。右端移动亦同。图样一致时，这给出了 (227) 中任一指定轴上非中心格，在实际输入中心与实际输出中心都固定为命中时的主项。对任一固定 $\lambda\in\mathbb R$，还可在求和中乘 $e(\lambda t)$，$t=z_e-D_d$，误差一致于 $\lambda$，但这里只允许全局同一 $\lambda$。

**证明。** 正差唯一使 $H_d$ 恢复 d。对固定各区间及图样，(231) 取 $g_e$ 和 $f(H_d)$ 为各自的筛选指示乘相反相位即可。$S_j-S_{i+u}+\Delta=H_d+k_i$ 在 $(0,X)$ 内。$r\nmid H_d$ 或 $r\nmid k_i$ 的总损失 $o(X^2)$。固定 K 后两端步极差至多 K 时图样有限，其余每侧 $O_J(X/K)$ 行，代价 $O_J(X^2/K)$。对 L,M 先按**各自边缘计数**把值域顺序分成 $O(1/\epsilon)$ 组，每组至多 $\epsilon X$ 行（单值至多 n 行，因为固定左端后右端唯一，$n=o(X)$）。每个 $\Delta$ 下 (e,d) 是部分匹配，故各自至多两个边界组的误差共 $O(\epsilon X)$，无需假设 t 的分布。对 B 可按秩每 $\lceil\epsilon n\rceil$ 步分组。即使有复权，内外区间的差只需用**无权**两次 (231) 及 $p_{B^+}-p_{B^-}=O(\epsilon+1/n)$ 控制；为免求和时重复乘格数，先取有限格点误差绝对值总和，再加每个 $\Delta$ 仅一次的主项边界代价。依次令 n、K、$1/\epsilon$ 增大。

**与 (226) 的同尺度对照。** 取稠密 d 族并要求图样一致，e 为 (226) 的实际补全段。由 (227) 有 $\gg X^2$ 个不同 (e,d)，$|\Delta|\gg X$，每个 $\Delta$ 至多 $O(X)$ 对。按 $z_e,D_d$ 各切宽 $\lfloor\gamma q/4\rfloor$ 的格（$\gamma$ 用 (226)），有一对格容纳 $\gg X^2$ 条，整个矩形有 $|t|\gg q$ 且符号相同。因此有 $\gg X$ 个这样的大平移，各自仍有 $\gg X$ 个整表补全，且在同一对格内更大的 (233) 候选池中，每个轴上非中心格可单独指定任一正比例输出段，误差 $o(X)$。最后一句只需预先取 e 的全部可用行，未用联合的整表筛选作权。此处整表存在性仍引用 §164；(233) 本身不需移除引理。

### 全局数学审计 34（第 166–170 轮）

1. **两种行的量词。** (230) 固定 d,z 后，能够逐行选区间而不能任取 $\Delta$ 子集；(233) 固定 $\Delta$ 后，能逐行选 z 和 D 的矩形，不能把 $D=z-t$ 这条线当作宽矩形。每个 $\Delta$ 的 e,d 双向单射，对 z,D 分别作边界控制可行。若只知道两边缘分布，令两个标签相同，差就全为零；即使一维边缘无原子也不能保证斜向边界小。
2. **算子与频率。** (229) 中 $v-u\ne0$ 保证列单射，取 (150) 的 $H=n$；(231) 对 $u<0$ 仍有 $k_i$ 严格单调，(232) 中非对角重数界需要全部有符号正负差唯一。$N\asymp X$，权的频谱在 $a=0$ 也没有漏掉，对角 $d_0$ 须先扣。修正 (229) 原稿中区间下标的控制字符。
3. **主动找退化。** 若改取 $u=0$，$f=I1_{[0,X]},g=1,B$ 全段，则仅 $r\mid H_d$ 已给 $\asymp X^2$ 的正偏差，因为 $rp<1$。若两端都移，固定 $k=S_{j+v}-S_j-S_{i+u}+S_i$ 后 U 之差不再是两个单独前缀之差；无法沿用 (232) 的 $O(q)$ 重数。若允许 f 依赖任意 e，则直接按 $b_B$ 的符号筛选也会破坏抵消。未以这些退化反驳真实两端移动情形。
4. **原题与下一步。** 这些计数检验 (F) 的后果，允许同一平移的大量非相邻输出，未排除 (F)。§19 的外段下界仍缺由质量回到碰撞的推理。下一步改变检查对象：对带短移位标签的窗占用作傅里叶分析，检验 $z_e/q$ 加权后的非周期峰能否仅由 (77) 消除，及其能否控制固定大平移下 t 的集中。原题无完整证明、反例或 Lean 验证。

## 171. 第 171 轮：跨切口也计入，端点权的总变差条件 [条件性推论，(F)]

回到 $T=\lceil2X/n\rceil$。在整数秩平面给任意复数组 $|W_{ij}|\le1$，仅在 $0\le i<j\le m,\ S_j-S_i\le X$ 可能非零（其余补零）。要求固定常数 C 使
$$\mathcal V(W)=\sum_{i,j}(|W_{i+1,j}-W_{ij}|+|W_{i,j+1}-W_{ij}|)\le Cn.$$
定义实际占用及插值主项（h 取整数）
$$I_W(h)=\sum_{S_j-S_i=h}W_{ij},\qquad P_W(h)=\sum_{i<j}\frac{W_{ij}}{a_j}1_{S_{j-1}-S_i<h\le S_j-S_i},\qquad b_W=I_W-r1_{r\mid h}P_W.$$
则 §49 假设下，一致于所有这些 W，
$$\boxed{\left\|X^{-1}\sum_h b_W(h)e(h\theta)\right\|_\infty=o(1),\qquad \|(b_W(h+k))_{h\in\mathbb Z,k\in\Lambda}\|_{2\to2}=o(\sqrt{HX}).}\tag{234}$$
第二式适用于 (150) 的任意 H 元集 $n\omega=o(H)$，以及 (123) 的任意 H 连续列（$K=H$）。$\omega$ 始终取 §103 的原尺度参数。本节先证第一式与共同归约，下一节给第二式的定量转移。

**主项。** $\|P_W\|_\infty\le 2m/n$，总变差 $O_C(1)$：每一 i 行的相邻常值差先付 $2/n$ 乘行变差，再付 $1/a_j$ 单调变化的总和 $O(1/n)$。故其周期主项归一化谱在 $X\operatorname{dist}(\theta,G)>R$ 处 $O_{C,r}(1/R)$，平方积分乘 X 的尾为 $O_{C,r}(1/R)$。在 $\theta=\alpha+t/X,\ \alpha\in G,\ |t|\le R$，去除非 r 倍数真实窗只损失 $o(1)$，其余去掉有理相位；每个长 $a_j$ 的插值区间内 r 倍数个数误差至多 1，余相位变化至多 $2\pi Rn/X$。非零格数 $O(X)$，故两谱在这些弧上相差 $o_R(1)$。

**独立平均两个端点。** 固定 $0<\delta<1/4$，$Y=\lfloor\delta X\rfloor$。令 $p(x)=\max\{i:S_i\le x\}$，在 $x<0$ 取 $-1$。对 $x>S_m$ 改取 $m+1$。令 $Z_x=\sum_{x\le S_i<x+Y}e(S_i\theta)$。用
$$\widetilde U=\frac1{XY^2}\sum_{x,y\in\mathbb Z}W_{p(x),p(y)}\overline{Z_x}Z_y$$
逼近 $U=X^{-1}\sum_h I_W(h)e(h\theta)$。因非零的 $(x,y)$ 有 $|x-y|\le X+n$，用 $2|Z_x Z_y|\le |Z_x|^2+|Z_y|^2$ 得 $|\widetilde U|\le 4E_Y$（充分大 n）。展开后秩权 $\widetilde W_{ij}$ 是两独立端点 $x\in(S_i-Y,S_i],y\in(S_j-Y,S_j]$ 上的平均。$p(x)\in[i-L,i]$，$L=\lceil2Y/n\rceil+1$，y 同理。先比较 $W_{ij}$ 与 $W_{p(x),j}$，逐边望远镜损失至多 $L\mathcal V(W)$。再比较第二坐标，需注意第一坐标重数：对每个 $0\le l<m$，$\sum_i\Pr(p(x)=l)$ 至多 $(L+1)n/Y=O(1)$，因为该原像仅含 $a_{l+1}$ 个整数，l 为 m 时也成立；$-1$ 行恒零。故
$$\sum_{i,j=0}^m|W_{ij}-\widetilde W_{ij}|\ll_C nL,\quad \|U-\widetilde U\|_\infty\ll_C\delta+o(1).\tag{235}$$
除去 $i=j$ 后，差在全部有符号非零频率上单射，故这个误差去掉常数项后平方积分乘 X 为 $O_C(\delta)+o(1)$；常数项绝对值至多 $M/X$，不能直接按非对角计。

**压低远峰。** 由 [共同峰 §2](peak_growth.md) 的平滑核，$C_Y=K_{Y/X}*C_X$，$|K_{Y/X}(s)|\ll_\delta X/(1+X^2\|s\|^2)$。代 $C_X=C_0+D_*$，$\|D_*\|_\infty=o(1)$。则 $E_Y$ 在上述弧外至多 $o_\delta(1)+O_{\delta,r}((1+R)^{-2})$，因 $C_0$ 的每个分量也有同型二次衰减。先令 n 增大、再令 R 增大、最后令 $\delta$ 减小，得 (234) 第一式。此证不要求 W 分解成固定多个矩形。

## 172. 第 172 轮：转移到稀疏移位和短带，允许切段数达到 $O(n/T)$ [条件性推论，(F)]

**完成 (234)。** 定义 $\mathcal N_\Lambda(D)=\sup_V (X\int |DV|^2/H)^{1/2}$，$V=\sum_{k\in\Lambda}v_k e(-k\theta),\sum|v_k|^2=1$。它对平移不变、满足三角不等式，并有 $\mathcal N_\Lambda(D)\le\sqrt X\|D\|_2$。故 $\mathcal N_\Lambda(K*D)\le\|K\|_1\mathcal N_\Lambda(D)$。两种范围都有
$$\mathcal N_\Lambda(D_*)=o(1),\qquad n/(TH)=o(1).$$
稀疏列用 §103 对 $D_*$ 的估计及 (141)；连续列用 (115)、(123) 与 §75 的逐格上确界证明。记 $U_0$ 为 §171 的周期主项谱。在 $X\operatorname{dist}(\theta,G)\le R$ 上，$U-U_0$ 的归一化平方积分乘 X 为 $o_R(1)$。在外部对 $U-\widetilde U$ 用 (235) 的非对角估计和常数项的 $\mathcal N_\Lambda$ 上界 $M/\sqrt{XH}=o(1)$。对 $\widetilde U$ 用 $4E_Y$，其中 $M/Y$ 同样可略，$K_{Y/X}*D_*$ 由上述平移不变性控制，$K_{Y/X}*C_0$ 与 $U_0$ 的外部平方尾乘 X 分别 $O_{\delta,r}(R^{-3})$ 与 $O_{C,r}(R^{-1})$。依 §171 顺序取极限，得 $\mathcal N_\Lambda(U-U_0)=o(1)$。Parseval 恰给第二式。

**显式范围。** 将步秩任意切成 $J_n\le C_1 n/T$ 段，允许指定任意有序段对集，按窗口第一步、最后一步所处的段对赋模至多 1 的任意值，再截 $h/X$ 到任意区间。每个切口在两方向分别至多影响 T 个格，截断边界按每行每列至多两次，故总变差 $O_{C_1}(n)$。可另给每个起点 i 一个允许的终点区间，只要新边界的总变差仍是 $O(n)$，例如上下界随 i 单调不减。特别 $a_{j+1}-a_{i+1}\in L$、$j-i\in M$ 均可取任意区间（越界项去掉）；两方向都是区间截断。这样得到短移位两个标签中任一个的带权窗谱，甚至不用连续权。

**为何必须换主项。** 若只保留同一所选段内部窗，$J_n=o(n/T)$ 时按 i 用 $1/a_{i+1}$ 代替插值项 $1/a_j$，总误差一致为 $O(T/n)$（$1/a_i$ 单调且 $j-i\le T$），末尾截断及顶端值不足一格也要计入。具体地，不另截 h 时，在 $1\le h\le X-n$ 只有各段末 T 步可能遗漏，故 $P_W(h)=p_A+O(J_nT/n+T/n)$；最后 n 个 h 按有界处理，对算子归一化至多 $O(\sqrt{n/X})$。于是恢复 (150)、(117)。反之，把全列切成长度 $\lfloor X/(4n)\rfloor$ 的段及余段，选取全部段的内部窗；此时 $J_n=O(n/T)$，$P_W$ 和 $I_W$ 在 $[X/2,X]$ 上恒零，但 $p_A\to p>0$。旧常数主项在正比例区间内已经错误。这个障碍只用步长上界，对任一假想正密度列都适用。下一步把 (234) 用于按 z 与 D 同时筛选的真实短移位，查 $t=z-D$ 集中时插值主项是否也会集中。

## 173. 第 173 轮：在保留 (F) 的子尺度上同时拉直真实步值 [条件性选尺度，几何部分无谱假设]

从 §49 的 X 出发。可改在 $Y=2^{-b_n}X$，$b_n\to\infty,\ b_n=o(\log n)$，仍有 (F)、每个固定有理频率和每个固定二进层的原极限、(77) 的同一 G。以下记 $Q=Y/n$，不取整。存在长度 B 的秩分块，$Q=o(B), B=o(n)$，每个完整块有斜率 $c_P\ge1$；除覆盖 $o(n)$ 个秩的块与末尾外，若步秩 $s,s+l$ 在块 P，便一致有
$$\boxed{a_{s+l}-a_s=c_P l+o(Q)\quad(0\le l\le 3Q).}\tag{236}$$
斜率可取该块上相邻步增量的均值，$\sum_P B c_P\le n$。这里只是子尺度，不能宣称原 X 有此性质。

**选层证明。** 在 $1\le i\le m-1$ 放质量 $g_i=a_{i+1}-a_i$，以零补到长度 $N=2^{\lceil\log_2 n\rceil}$。令 $g^{(k)}$ 是长度 $2^k$ 标准块上的均值，$A_k=N^{-1}\sum_i\sqrt{g_i^{(k)}}$。由凹性 $0\le A_k\le A_{k+1}\le1$。对 $k<l$，记 $f=g^{(k)},g=g^{(l)}$，块内平均 f 为 g，故
$$A_l-A_k=\frac1N\sum_{g>0}\frac{(\sqrt f-\sqrt g)^2}{2\sqrt g}.$$
对固定 $R>1$，仅在 $g\le R$ 上，Cauchy 给 $N^{-1}\sum|f-g|1_{g\le R}\le (8\sqrt R(A_l-A_k))^{1/2}$，其余块至多占 $1/R$。没有把稀疏大跳跃的总质量当作小量。

按 [共同峰 §2](peak_growth.md) 对所有固定缩放继承 (F)，原好尺度保证各固定有理数的固定层极限。对角取 $L_n\to\infty$ 充分慢，$L_n=o(\log n)$，使 $0\le b\le L_n$ 内任取 $2^{-b}X$ 均继承这些渐近性质（为固定后续层再预留 $L_n$ 层）。由 §49 重得分类。对固定 h 取 $b\in[L_n/2,L_n]$，$k_0=\lfloor\log_2(X/n)\rfloor-b$。互不交的层区间 $[k_0-h,k_0+h]$ 个数趋于无穷，故可选 b 使两端 A 差充分小。具体要求 $R=h$ 且上述截断一次误差 $\le 2^{-4h}$，再对角使 $h\to\infty$。取 $B=2^{k_0+h}$，小格长 $D=2^{k_0-h}$。丢弃 $g>h$ 的块、跨补零边界的块和块内 $\sum|f-g|>2^{-2h}B$ 的其余块，仅损失 $o(n)$ 个秩。取 $c_P=g$，任意子区间完整小格的总误差至多 $2^{-2h}B$；至多两个边界小格，原质量各至多 $hD+2^{-2h}B$，线性预测各至多 $hD$。故误差 $O((h+1)2^{-h}Q)=o(Q)$，甚至对块内所有长度成立。块末前 $3Q+1$ 步又总计 $o(n)$ 个秩。

**归一化斜率。** 对保留起点 $i=s-1$ 置 $\lambda_i=n c_P/a_s$，其余取 1。测度 $\nu_n=\sum_{s=1}^m a_s^{-1}\delta_{\lambda_{s-1}}$ 支撑于 $[1,\infty)$，总质量趋于 p，一阶矩有界（$\sum Bc_P\le n$）。再取弱极限 $\nu$，总质量 p。对保留起点，设 $U=S_j-S_i\le Y$，$z=a_{j+1}-a_{i+1}$，则一致有
$$z/Q=\lambda_i U/Y+o(1).\tag{237}$$
因为 $j-i\le2Q$，$|U-(j-i)a_s|=O(hQ^2)$，乘 $c_P/(Qa_s)$ 后为 $O(h^2 Q/n)=o(1)$。下一步在 (234) 的相关性中代入 (237)，区分单斜率与多斜率的极限分布。

## 174. 第 174 轮：同一大平移下短移位的极限分布及其全部原子 [条件性推论，(F)]

沿 §173 的 Y、Q、$\nu$。取有右延拓余量的全部实际正窗 $e=(i,j),0<U_e\le Y$，$z_e=a_{j+1}-a_{i+1}$；d 取同族，记 $H_d,z_d$。固定实区间 $D,D'\subset[0,1]$，对有界 Lipschitz 函数 $\Phi$ 令
$$L_k=Y^{-1}\sum_{H_d-U_e=k\atop U_e/Y\in D,\ H_d/Y\in D'}\Phi(U_e/Y,(z_e-z_d)/Q),\qquad s=k/Y.$$
则对 (234) 在 **Y 尺度**允许的任一 H 列集 $\Lambda$，有
$$\boxed{\frac1H\sum_{k\in\Lambda}\left|L_k-r1_{r\mid k}\int_{D\cap(D'-s)}\iint \Phi(x,(\lambda-\mu)x-\mu s)\,d\nu(\lambda)d\nu(\mu)\,dx\right|^2=o(1).}\tag{238}$$
该式给短移位相关的标签版，$k$ 可在全尺度、长度 n 的短带或允许的更短带内；例如 $k=o(Y)$ 时积分内可令 $s=0$（含边界改动）。并非指定单个 k 的逐点定理。

**证明。** 先证对任意两个满足 §171 的窗权 W,V 有 $Y^{-1}\sum_h I_W(h) I_V(h+k)$ 可按上式的均方换成
$$r1_{r\mid k}\,Y^{-1}\sum_h P_W(h)P_V(h+k).$$
分别用 (234) 及其对 $-\Lambda$ 的形式消去两个余项，另一侧的二范数始终 $O(\sqrt Y)$，周期抽样误差由总变差为 $O(1/Y)$。删去 (237) 例外，每个 k 各损失 $o(Y)$ 对。取 $\lambda_i$ 在 $\nu$ 连续分点构成的有限区间之一且窗和在一个给定区间的权。对每个 P，$n c_P/a_s$ 单调，覆盖起点为一个区间，再删除末端余量；故切口数 $O(n/B+1)=o(n/Q)$。由 §172 的插值估计，$P_W$ 在指定窗和区间内部等于该类起点倒数和加 $o(1)$，外部为零，边界各允许宽 n 误差（$o(Y)$）。亦可直接逐 i 看唯一的插值格，并以 $1/a_s$ 替换 $1/a_j$。倒数和趋向该斜率区间的 $\nu$ 质量。对 $U_e/Y,H_d/Y$ 和两个斜率作有限矩形逼近，(237) 给出被积函数，交区间的黎曼和一致于 k。斜率超过 R 的起点只有 $O(n/R)$，其窗数 $O(Y/R)$，故先截断斜率再细分、最后令 R 增大即可。这里 $\nu$ 没有归一为概率。

**原子逐项计算。** 忽略 $r1_{r\mid k}$ 并取 $\Phi$ 只依赖第二个坐标。令 $A_s=D\cap(D'-s)$。当 $\lambda\ne\mu$ 时 x 上的像为长度 $|A_s||\lambda-\mu|$ 的区间，密度 $1/|\lambda-\mu|$。所以极限测度恰为一个绝对连续部分加
$$|A_s|\sum_{a:\nu\{a\}>0}\nu\{a\}^2\,\delta_{-as}.\tag{239}$$
特别当 $k=o(Y)$ 且 $|D\cap D'|>0$，全部差都缩入 $o(Q)$ 邻域（按 $r\mid k$ 的稠密列集、允许丢弃零比例配对）当且仅当 $\nu$ 集中于一点；若不是一点，则有两个方向各固定正比例的 $\gg Q$ 差。确实可取两段间隔为正的斜率区间，x 限在远离 0 的子区间，两种排列分别计数。反向集中用固定 $\epsilon$ 的连续上界再对角缩小 $\epsilon$。此处的独立乘积来自 (234)，并未预设各窗独立。下一步检验有原子时能否排除斜向筛选的退化，以及单点分布是否必然意味着整体指数轮廓。

## 175. 第 175 轮：逐个大平移自选短移位带，及单点轮廓的反检 [条件性推论、松弛对照]

取 §173 的新尺度 Y，在 (233) 中改用 $q=\lfloor Y/(8n)\rfloor$。记 $t=z_e-z_d$，$s=\Delta/Y$。固定 $0<c<1$，只加总 $cY\le |\Delta|\le Y$。允许在 (233) 的上确界中再对实区间 J 取上确界，内层多加条件
$$\boxed{t/Q\in J,\qquad J\subset\{v:vs\ge0\}.}\tag{240}$$
总误差仍是 $o(Y^2)$。若 $\nu$ 无原子，去掉符号和 $|\Delta|\ge cY$ 两个限制亦成立。即使有原子，仅对 $|\lambda_i-\lambda_{i_d}|\ge c'$ 的两侧作筛选时，要留意该斜率筛选本身的边界；这里不需要它。

**统一边界估计。** (238) 取 $D=D'=[0,1]$，$\Lambda=[-Y,Y]\cap\mathbb Z$。非对角斜率部分在长 $4\epsilon$ 的任意区间内质量至多
$$\iint_{\lambda\ne\mu}\min(1,4\epsilon/|\lambda-\mu|)\,d\nu(\lambda)d\nu(\mu)=o_{\epsilon\downarrow0}(1),$$
由有界收敛，且与 s 无关。原子全在 $-as$，$a\ge1$，离 (240) 半线至少 c。先截 $0\le z_e,z_d\le RQ$：每侧 $O(Y/R)$ 例外窗，因对长 $l\le2Q$ 的窗，滑动增量总和至多 $ln$。故每个 $\Delta$ 至多损失 $O(Y/R)$ 对。将两标签分别切宽 $\epsilon Q/4$ 格，保留完全在 J 内的矩形，由有限次 (233) 控制。交界格的 t/Q 落在两个端点的 $\epsilon$ 邻域；用有限网格上宽 $4\epsilon$ 的 Lipschitz 帽函数覆盖各邻域，帽高 1 且在所需邻域恒 1，取 $4\epsilon<c$。每个 $\Delta$ 只需两个帽。对有限网格的 (238) 误差取最大后仍平均趋零。先 n 后 $\epsilon\downarrow0$ 再 $R\to\infty$ 得证。无原子时所有帽无需避开任何位置。若原子存在且区间端点追随 $-as$，(238) 的弱极限不能判断该原子被切到哪一边。

**单点不等于整体指数。** 一个仅用于 (236)–(237) 的对照：$m=\lfloor n/10\rfloor$，$a_s=\lfloor n b(s/n)\exp(3s/n)\rfloor$，$b(x)=0.55$（$x\le0.05$），其后为 0.65。最小导数 $3\cdot0.55>1$，最大归一值 $0.65e^{0.3}<1$，故严格递增且在 $[n/2,n]$ 内。对任意 $1\ll Q\ll B\ll n$，远离唯一跳跃的 B 块，均值 $c_P=3a_s/n+O(B/n+1/B)$，对 $l\le3Q$ 有 $a_{s+l}-a_s=(3a_s/n)l+O(1+Q^2/n)$。因此除去 $O(B+Q)$ 个秩后 (236)、(237) 都成立，$\nu=p\delta_3$，而极限轮廓不连续。没有验证正差唯一或 (F)，故只排除由该局部几何直接推出全局连续指数形的论法。

### 全局数学审计 35（第 171–175 轮）

1. **端点和对角。** (235) 中 $p(x)$ 是向左取整，首端负指标贡献零，$x>S_m$ 不会出现在实际展开。$i=j$ 时平滑后可能得到非零秩权，已单列 $M/X$；对短带需 $n/(TH)=o(1)$，仅有 $H\to\infty$ 不够。周期主项用向前一格的插值，每格质量精确为 1，乘 r 只在 r 倍数子格，边界总变差足够控制抽样。切到 $O(n/T)$ 时旧主项有显式退化。
2. **尺度。** 先继承所有固定层的 (F) 再慢选，(236) 中高均值块只按覆盖秩数删，不能把它们的总跳跃当成小量。$Q=Y/n$，(238) 的算子条件必须重新以 Y 的 $T,\omega$ 检查；$H=n$ 或 $H\asymp Y$ 均可。不能将 Y 结论无损搬回 X。
3. **配对与边界。** (238) 用 (234) 分两次去权，$r^2$ 由共同模格密度 $1/r$ 变成 r。乘积测度的对角质量恰为原子质量平方和，$s=0$ 时这些原子合并。(240) 不允许在原子附近直接作逐平移任意窄带的相对误差估计。分段指数例不要求所有连续和互异。
4. **目标核对。** (234) 真正扩大了端点筛选范围，(238) 约束同一移位下配对窗再滑一步后的差。但 $\Delta\mapsto\Delta-t$ 保持真实配对时，唯一性只禁止正好为零的一条线，当前误差还能覆盖它。无外段 (F) 及对角质量到碰撞的步骤仍缺。下一步比较连续滑动多次的有向穿越数与被禁的零差数，先检查一次滑动能否给比 (238) 的弱极限更窄的计数。没有原题 Lean 证明。

**复核记录（§167–175）。** `python3 -B -W error experiments/erdos357/shift_energy_check.py` 全套通过。`transfer_check` 对 $(32,3),(64,4),(128,5)$ 得 `(52,7,329,-19),(143,10,955,-81),(247,12,2217,-114)`，为带权输入数、最大非对角重数、不同平移数和两次重计的有符号总和；另用 FFT 核对 (232) 的 Parseval。`endpoint_smoothing` 对 $n=32,64,128; X=12n;Y=n+1,2n-1$ 核查实际向左取整重数、插值质量、总变差、平滑误差和 24 组复相位，平滑秩表未除 $Y^2$ 的对角和依次为 `-1965,-9009,-9320,-46582,-24588,-126388`。首次复数与整数矩阵乘法触发除零警告，改为显式逐项乘积求和后重跑。`slope_law` 核对 78 对均值层、35 个等斜率格和 3690 个反像宽度界；§175 的分段指数例取 n=4096，窗口数超过不同值个数 3582，实测不合法。

`lake env lean experiments/erdos357/ShiftEnergy.lean`，Lean 4.33.0（`d8b18978322de05a8f3dba51ef03cf5461676c17`），无警告，`exit 0 theorems 159 requests 159 reports 159`。`differenceSquareCap, endpointAverage, rootBlockDefect, shiftedSlopeError, slopeFiberWidth` 各输出 `[propext, Classical.choice, Quot.sound]`。依次验证平方和界、非负矩阵行列和测试、根均值差的块恒等式、仿射误差和反像宽度。未形式化渐近转移、选尺度、极限测度或原题。

## 176. 第 176 轮：平滑宽度从平方尺度降到任意超线性尺度 [自然语言证明，无需 (F)]

用 §173 的几何选层，$Q=Y/n\ge n^{\epsilon_0}$（可缩小固定 $\epsilon_0>0$），$Q=o(n)$。**不要求 (F) 或有理好尺度**：只用 (236) 及其分块证明，无谱前提时可从任意 §1 幂次范围取初始尺度。对 $\nu$ 的连续区间 A（端点无原子，允许整个半轴），取所有 $\lambda_i\in A$ 的正窗点质量 $\sigma_A=\sum_{i<j}\delta_{S_j-S_i}$（仅限所选 i，暂不截和）。令 $J_K=1_{[0,K)}/K$。则固定 $0<b<1$，
$$\boxed{\frac1Y\int_{bY}^Y|J_K*\sigma_A(y)-\nu(A)|^2dy=o(1),\qquad Q=o(K),\quad K=o(Y).}\tag{241}$$
也有固定 $R\ge1,K=RQ$ 时左侧 $\limsup\ll_b 1/R$。这里 K 可为实数。§11 的 $Q^2=o(K)$ 用于原尺度；(241) 在所选子尺度把平滑宽度降低了近一个 Q 因子。

**真实轨迹分段插值。** 只需 $bQ/2\le l\le2Q$ 的长度。正差唯一给 $J_K*\sigma_A\le1+1/K$。取 §173 保留的 B 块，块末 $3Q+1$ 个起点删去后，按 $\lambda_i\in A$ 每块只取一段；这些删去及全部坏块的起点只损失 $o(nQ)$ 个窗。用步秩 s 记筛剩的每一段为 $[a,b')$（此处 a 为秩），块斜率为 $c_P$。对这样的 s 记 $W_s=S_{s+l-1}-S_{s-1}$。把每个 $\delta_{W_s}$ 均匀摊到 $[W_s,W_{s+1})$，再用 $J_K$ 平滑，全部一次误差至多
$$\frac2K\sum_l\sum_s(W_{s+1}-W_s)\ll nQ^2/K,$$
因为对每个 l 即使把全部起点补齐也只跨 $ln$。由 (236)，区间长度 $lc_P+o(Q)$ 一致，密度换成 $1/(lc_P)$ 每项一次误差 $o_b(1)$。每段合并后用 $[l a_a,l a_{b'})$ 替代 $[W_a,W_{b'})$，每端位移 $O(lQc_P)$，除以 $lc_P$ 每段每 l 只付 $O(Q)$，总计 $O(nQ^2/B)=o(Y)$。这里 $a_a$ 表示第 a 步。没有将单个窗口粗略移动 $O(Q^2)$ 再除以 K。

**对数变量。** 于是未平滑的替代密度为 $D(y)=\sum_l G(y/l)/l$，其中 $G=\sum_{[a,b')}c_P^{-1}1_{[a_a,a_{b'})}$。各段不交，$0\le G\le1$，变差 $O(n/B)$，且
$$\int G(v)\,dv/v=\sum_{[a,b')}c_P^{-1}\log(a_{b'}/a_a)=\nu_n(A)+o(1).$$
事实上 $a_{b'}-a_a=c_P(b'-a)+o(Q)$ 用 §173 证明中**整块任意子区间**的误差；线性化对数及将段内倒数统一取左端的总误差由 $\max_P(Bc_P/n)=o(1)$ 和 $\sum Bc_P\le n$ 控制，余下每块 $o(Q/n)$。按 §11 第二步，用 $G(ne^x)$ 作输入，长度取 $[bQ/2,2Q]$，得 D 在 $[(b-o(1))Y,Y]$（下端至少 $bY/2$）归一化均方趋向常数 $\nu(A)$。这里用的二阶导数估计可对照 [Robert 的综述，定理 1](https://doi.org/10.1016/j.indag.2015.11.009)，差分与高频尾同 §11。平滑后仍然成立，D 一致有界；真实密度与它的归一化一次距离 $O_b(Q/K)+o(1)$，由两端有界即得 (241)。

## 177. 第 177 轮：宽度 Q 上两个独立滑动产生的周期 [自然语言证明，无需 (F)]

在 (241) 的子尺度，记 $x=U_e/Y\in(0,1),\lambda=\lambda_{i_e},\mu=\lambda_{i_d},w=(H_d-U_e)/Q$，不要混同 w 与 §1 的三角权。对所有有右移余量的正窗取局部有限测度
$$\Pi_n=\frac1{YQ}\sum_{e,d}\delta_{(x,\lambda,\mu,w)}.$$
可包括 $e=d$，在紧集上只占 $O(1/Q)$。任意模糊极限 $\Pi$ 有如下结构，其中 $m_0=dx\,d\nu(\lambda)d\nu(\mu)$：
$$\boxed{d\Pi=dm_0\,d\sigma_{x,\lambda,\mu}(w),\quad \sigma\text{ 为平均密度 1 的周期测度，周期有 }x\lambda,x\mu.}\tag{242}$$
因此 $\lambda/\mu$ 无理时 $\sigma=dw$；若 $\lambda/\mu=A/B$ 既约，则 $x\lambda/A=x\mu/B$ 是周期。对角线上 $w=0$ 的总质量为零。这里的“周期”指测度平移不变，不预设密度函数或不计原子。

**紧性与不变性。** 对长度 L 的任意 w 区间，每个 e 至多 $LQ+1$ 个 d，故极限 w 边缘被 Lebesgue 测度支配。对固定有界 w，任一侧起点落在 $o(n)$ 个坏秩的贡献均为 $o(1)$，因每秩 $O(Q)$ 窗，另一窗按和单射；任一斜率超过 R 的贡献 $O_L(1/R)$。这些界给局部模糊子列与斜率紧性。分别把 e 或 d 右移一位。对紧支撑测试，删去两侧靠近块端点或坏秩的窗及其一步前像，损失 $o(1)$；无前像或无后继的端部同理。保留的连续起点在同块内，斜率变化 $o(1)$（见下面的单跳修正）。由 (237)，在有界斜率、x 位于内部时，x 变化 $o(1)$，w 分别变化 $-x\lambda+o(1)$ 或 $x\mu+o(1)$。为避免误用无界 w 的前像，可只在测试函数支撑及其像的固定加宽上比较：从支撑内出发正、反移一步均有同样的有界位移。故极限在这两种纤维平移下不变。

**单跳修正。** 逐秩的 $O(h^2/n)$ 不能只从块均值推出。实际用 $|\lambda_{i+1}-\lambda_i|\le4h(a_{i+2}-a_{i+1})/n\le4h^2 B/n=o(1)$，后一步用整块总跳跃，足够作上述替换。

**确定平均密度。** 给任意连续紧支撑测试 $f(x,\lambda,\mu)$，有
$$\lim_{R\to\infty}\frac1R\int_{0<w\le R}f\,d\Pi=\int f\,dm_0.\tag{243}$$
先对斜率连续区间和 x 的内部区间作矩形测试。在极限前，固定 e 后 d 的计数除以 $RQ$ 等于 $J_{RQ}*\sigma_{A'}(U_e+RQ)$（左开右闭），其中 $A'$ 筛选第二斜率。无后继的 d 至多 $O(Q)$ 个，各关联 $O(RQ+1)$ 个 e。由 (241) 与 Cauchy，替成 $\nu(A')$ 后的归一化平均误差 $\limsup\ll_b R^{-1/2}$：采样点 $U_e+RQ$ 互距至少 1，按宽 1 区间比较积分，平滑函数在每个这样的区间振幅 $O(1/(RQ))$。第一侧的计数除 Y 趋于 x 区间长度乘 $\nu(A)$（用 (241) 及 $RQ=o(Y)$ 后再令 R 增大，或直接按起点数长度）。有限矩形逼近连续 f，再传到极限，水平边界由 w 边缘控制。不需假设极限在斜率区间边界上为零来传递连续测试。

**分解细节。** 以变坐标 $v=w/(x\lambda)$ 取 $0\le v<1$ 为基本区间，平移不变性使全部整数带为其复制。把基本区间上测度按底投影 $\beta$ 作概率分解（标准 Borel 空间的测度分解定理；也可按有理半开子区间对 $\beta$ 求 Radon–Nikodym 导数后构造），再周期延拓。对紧底集，长 R 的 w 区间含 $R/(x\lambda)+O(1)$ 个基本区间，故 (243) 给 $d\beta=x\lambda\,dm_0$。把每个条件概率乘 $x\lambda$ 并换回 w 后即 (242)。第二平移不变性对可数稠密测试族给几乎每个纤维也以 $x\mu$ 为周期；无理比时由连续测试的平移连续性和稠密性，测度对所有平移不变。水平零集的结论是对 $w=0$，不指 $\lambda=\mu$。

## 178. 第 178 轮：有向越零数的主项 [自然语言证明，无需 (F)]

取 §173 保留的起点，固定整数 $u,v\ge0$，e 和 d 各能右移 u 和 v 步。令 $k=H_d-U_e$，$k'=H_{d+v}-U_{e+u}$（下标加数表示整窗保长平移）。固定紧支撑连续 $f(x,\lambda,\mu)$，$0<x<1$。则
$$\boxed{\frac1{YQ}\sum_{k>0>k'} f(x,\lambda,\mu)\longrightarrow\int f(x,\lambda,\mu)\,x(u\lambda-v\mu)_+\,dm_0.}\tag{244}$$
反向越零换成 $x(v\mu-u\lambda)_+$。为消除极端长窗的歧义，取两窗和均在 $(0,Y]$；$x$ 在内部时这不影响主项。允许以斜率连续区间及内部 x 区间的指示代替 f。

**论证。** 起点取在块尾前至少 $3Q+1$ 步处，故平移所用步都在块内。(236) 及 (237) 给 $k'/Q=w+v\mu H_d/Y-u\lambda x+o(1)$，在 f 支撑上越零要求 w 有界，于是 $H_d/Y=x+o(1)$。由 (242) 可用 $0<w<x(u\lambda-v\mu)$ 计数：下边界零测，上边界为下边界沿两个周期的整数平移，也零测。若区间长为正，它本身是周期，区间质量恰为长度。负向同理。每个模糊子列都给相同结果。没有把删去的 $o(n)$ 个坏起点在**无界 w** 上的穿越数也判作小量。

取 $u=v=1$，若 $\nu$ 非单点，可取两个有界、正质量、距离为正的斜率区间，得到 $\gg YQ$ 次真实次序反转。两个初和不同则同步平移后仍来自不同窗，故正差唯一使 $k'\ne0$；这个主项本身并不强迫等号。下一步尝试消去 (242) 的有理比例外，检验越零前后固定比例小带内的分布。

## 179. 第 179 轮：对数变量中的短组平均消去全部有理比例外 [自然语言证明，无需 (F)]

仍在 §173 选出的尺度。对每个固定 $b,\epsilon>0$（$b<1$），(241) 的均方趋零推广到
$$\boxed{K\ge\epsilon Q,\quad K=o(Y).\quad\text{特别，(242) 中 }\Pi_n\to dx\,d\nu(\lambda)d\nu(\mu)\,dw.}\tag{245}$$
没有对 $\nu$ 的原子作任何限制。也可筛选任意起点集合，只需其指示沿秩轴的总变差为 $o(n)$，且将 $\nu(A)$ 改成这些起点的首步倒数和。以下先证明对数频带，再回到原变量。

**短组乘子。** 长度 $l\in\mathcal L=[bQ/2,2Q]\cap\mathbb Z$。若 $G_l\in L^2(\mathbb R)$ 满足 $\|G_l\|_2\le C$，$\|G_{l+2}-G_l\|_2=o(1)$ 一致，则对任意固定 $0<c<C'<\infty$，用相位 $e^{-i\xi z}$ 的傅里叶变换，有
$$\left\|\sum_{l\in\mathcal L}\frac1l(l/Q)^{-i\xi}\widehat G_l(\xi)\right\|_{L^2(cn\le|\xi|\le C'n)}=o(1).\tag{246}$$
固定整数 H，原和与
$$\sum_{l\in\mathcal L}\frac{\widehat G_l(\xi)}{l}M_l(\xi),\qquad M_l=H^{-1}\sum_{j=0}^{H-1}((l+2j)/Q)^{-i\xi}$$
相差 $o_H(1)$ 于二范数：先平移求和指标再换回输入，边界和权差 $O_H(1/Q)$。逐频率 Cauchy，平方积分至多
$$\sup_{cn\le|\xi|\le C'n}\sum_l |M_l(\xi)|^2/l\ \cdot\sum_l\|\widehat G_l\|_2^2/l\ll_b C^2/H+o_H(1).$$
确实，展开第一因子，对角项 $O_b(1/H)$。固定 $j\ne k$，相位 $\xi\log((l+2j)/(l+2k))$ 的任意固定阶 $d\ge1$ 导数绝对值 $\asymp_{b,H,d}|\xi|/Q^{d+1}$，符号固定。用 §11 差分，初始参数是 $|\xi|/Q\to\infty$，且至多 Q 的固定幂。取最少的 $s\ge0$ 使 $U=|\xi|/Q^{s+1}\le Q^{3/2}$；固定 s 子列上 $U\to\infty$。s 次固定正移位差分后的二阶导数绝对值 $\asymp U/Q^2$，故归一化和一致为 $o_H(1)$，再分部求和。最后令 H 增大。关键是对同一个输出频率平均全部 l 的短组平方，未要求每个短组对所有频率消去。

**实现输入。** 令 $z=\log(y/Y)$，取所选起点 i，$V_{il}=W(i,l)/l$，以 $\delta>0$ 固定，将点 $V_{il}$ 向右摊宽 $\delta$。定义
$$G_l(z)=\delta^{-1}\sum_i 1_{[V_{il},V_{il}+\delta)}(ne^z),\quad D_\delta(z)=\sum_l G_l(z-\log(l/Q))/l.$$
只计存在的窗。固定 l 时平均步长间距至少 1，故 $G_l$ 一致有界且紧支撑。比较 $(i,l)$ 和 $(i-1,l+2)$，两窗中心相同。删去距好块两端 $3Q+3$ 以内及坏块的 $o(n)$ 个起点，再删筛选指示变化处，代价 $o(1)$ 于一次范数。对其余起点，(236) 给
$$V_{i-1,l+2}-V_{il}=\frac{a_i+a_{i+l+1}-2V_{il}}{l+2}=o_b(1),$$
因仿射部分严格抵消。故 $\|G_{l+2}-G_l\|_1=o_{b,\delta}(1)$，一致有界给二范数结论。$D_\delta$ 是原窗口质量逐个摊宽 $l\delta$ 后的密度在对数坐标的取值，(246) 消去固定比例 n 的频带。

**频带外与边界。** 记 $p_A$ 为筛选后的首步倒数和。这里先限于已有 (241) 的筛选，下一节另给独立证明。取 $\mathcal I=[\log b,0]$，光滑非负核 $\psi$ 支撑 $[-1,1]$、积分 1，$\psi_t=t^{-1}\psi(\cdot/t)$。固定 $R>1$，有
$$\limsup_n\|\psi_{R/n}*D_\delta-p_A\|_{L^2(\mathcal I)}\ll_{b,\delta} R^{-1/4}.$$
删宽 $O_b(R/n)$ 的端部，代价由一致有界控制。用长 $Q\sqrt R$ 的固定平均先作用在 $D_\delta$ 上（原 y 坐标），由 (241) 二范数代价 $O_b(R^{-1/4})+O_b(\delta/\sqrt R)$：把各点摊宽还原只改两个边界宽 $2\delta Q$ 的计数，由单射付 $O((\delta+1/Q)/\sqrt R)$。再作对数核平均，插入这层固定平均改变卷积至多 $O_{b,\delta}(R^{-1/2})$，由核在原坐标的一阶导数积分 $O_b(1/(RQ))$。只用固定宽度的估计，不从逐宽度均方直接推断变宽矩形的同速界。

固定 $0<t<1$，(246) 及 Plancherel 给 $\|(\psi_{t/n}-\psi_{R/n})*D_\delta\|_2=o_{t,R,\delta}(1)$：中带用 (246)，低于 cn 的乘子差 $O(cR)$，高于 $C'n$ 的差 $O(1/(tC'))$，$\|D_\delta\|_2=O_{b,\delta}(1)$。先令 n 后令 R 增大，$\psi_{t/n}*D_\delta\to p_A$ 于内部二范数。又 $\operatorname{Var}(D_\delta)=O_{b,\delta}(n)$（逐点数跳跃），去掉最后一层核的一次误差 $O_{b,\delta}(t)$。令 t 下降得 $D_\delta\to p_A$ 于内部二范数。最后取 $K\ge\epsilon Q$ 作原 y 坐标矩形平均，每点还原的总归一化一次代价 $O(\delta/\epsilon)$，原密度和平均后的替代密度均有与 $\delta<\epsilon$ 无关的常数上界（用整数单射）。令 $\delta\downarrow0$ 得 (245) 第一式。代入 §177 的抽样论证，直接对任意固定 w 区间用其长度乘 Q 作宽度，得第二式。

**筛选范围订正。** 上述仅 $o(n)$ 个切口保证 (246)；(245) 目前对 §176 的斜率筛选、$o(n/Q)$ 切口，或同时已有 (241) 和 $o(n)$ 切口的筛选成立。一般 $o(n)$ 切口的低频另需证明。下一步用 (246) 的变频版本补齐这一点，并回到 (16)。

## 180. 第 180 轮：原尺度上任意起点权的平滑定理 [自然语言证明，无需 (F)]

回到任意 $Y=nQ$，$n^\alpha\le Q\le n^{1-\alpha}$，固定 $\alpha>0$。任取 $|g_i|\le1$，令 $p_g=\sum_{i=0}^{m-1}g_i/a_{i+1}$，$\sigma_g=\sum_{i<j}g_i\delta_{S_j-S_i}$。固定 $0<b<1$。则
$$\boxed{Y^{-1}\int_{bY}^{Y}|J_K*\sigma_g-p_g|^2=o(1)\qquad(Q=o(K),\ K=o(Y)).}\tag{247}$$
在 §173 所选尺度，若另有 $\sum_i|g_{i+1}-g_i|=o(n)$，可降至 $K\ge\epsilon Q$，$K=o(Y)$。两条均按任意满足条件的参数列解释。第一条不要求秩权的变差假设，亦不要求好尺度或 (236)。

**低频独立证明。** 用 §179 的 $G_l,D_\delta$，各点乘 $g_i$，固定 $0<\delta<1$。先只留下 $i+\lceil2Q\rceil+2\le m$ 且 $a_{i+\lceil2Q\rceil+2}-a_{i+1}\le BQ$ 的起点。删去 $O(Q+n/B)$ 个起点（总跳跃望远镜），对每个 $G_l$ 和合成输出的二范数代价均 $O_{b,\delta}((Q/n+1/B)^{1/2})$，由一次范数和上确界插值。B 先固定。此处保留同一批起点用于每个 l。设 $G_*$ 把 $V_{il}$ 换成 $a_{i+1}$，保留同一权。定义
$$D_*(z)=\int_{b/2}^2 G_*(z-\log t)\,dt/t$$
（仅本节的比较函数，与 §50 的谱余项无关）。在 $\mathcal I$ 上除长 $O(1/n)$ 的端部，$D_*=\int G_*=p_g+O_\delta(1/n)$，这里 $p_g$ 暂也限于保留起点。恒有 $|\widehat D_*|\ll_{b,\delta}(1+|\xi|)^{-1}$。任意固定 $|\xi|\le L$ 上两谱相差 $o_{L,B}(1)$：各步均值相对首步偏移 $O(BQ/n)$，再用黎曼和。

对 $1\le M\le c_b Q$，有
$$\|1_{|\xi|\le2M}(\widehat G_{l+1}-\widehat G_l)\|_2\ll_{b,\delta}B M/n.$$
事实上固定 i 时 $|V_{i,l+1}-V_{il}|\ll_b B$。线性插值两批 V，沿插值路径各点仍相距至少 1。对频带内二范数 1 的测试逆变换 F，各点对偶积分是 $\delta^{-1}\int_0^\delta F(\log((V+u)/n))/(V+u)\,du$。沿路径求导付 $O_b(B/n^2)$ 乘 $|F|+|F'|$，在 u 上积分再对 i 求和，由区间不交及 $dy=y\,dz$ 得 $O_{b,\delta}(B(1+M)/n)$，用 Plancherel 即得。对 $M\le|\xi|\le2M$，取 $c_b$ 小使相邻相位增量绝对值在 $[cM/Q,1]$ 内且单调，故任意部分和 $\sum (l/Q)^{-i\xi}/l=O_b(1/M)$（几何差分望远镜或一阶导数估计）。按 l 分部求和并用上述二范数界，得
$$\|1_{M\le|\xi|\le2M}\widehat D_\delta\|_2\ll_{b,\delta}1/M+BQ/n.$$
从 L 起按二进带求和代价 $O_{b,\delta}(1/L+BQ\log n/n)$；后一项由幂次余量消失。

**中高频。** 若 $A_n\to\infty$ 任意慢且 $A_n=o(n)$，则
$$\|1_{c_b Q\le|\xi|\le A_n}\widehat D_\delta\|_2=o(1).$$
在这个频带上用 (246) 的证明，输入改成该带的正交投影；上面同一插值证明（导数部分不需 $M\le c_bQ$）给相邻投影差 $O_{b,\delta}(BA_n/n)=o(1)$。短组乘子还需检查 $|\xi|/Q$ 有界的子列。设该比趋向 $v\ge c_b$，固定 H 时，$\sum_l |M_l|^2/l$ 趋向
$$\int_{b/2}^2\left|H^{-1}\sum_{j<H}\exp(2ijv/t)\right|^2\,dt/t\ll_b (1+\log H)/(c_b H).$$
展开后非对角用代换 $1/t$ 及分部积分，界为 $O_b(1/(|j-k|v))$；比趋于无穷时仍用 §179。先对任意固定 H 取上极限，再令 H 增大。依次令 L、B 增大，补回所删起点，得到对**任意** $A_n=o(n)$，$\|1_{|\xi|\le A_n}(\widehat D_\delta-\widehat D_*)\|_2=o(1)$，此时比较函数也已补回。

**回原变量。** 取 $Q\ll K$ 且 $K/Q\to\infty$，取 $1/n\ll t_n\ll K/Y$ 且两边比均发散，例如 $t_n=\sqrt{K/Q}/n$。则 $\psi_{t_n}*D_\delta-D_*$ 二范数趋零：截于 $A_n=\sqrt{n/t_n}=o(n)$，上尾用 $t_nA_n\to\infty$ 及比较函数的谱尾。把 $D_\delta$ 换成该卷积再作原 y 矩形平均，改变至多 $O_{b,\delta}(Yt_n/K+t_n)$，因每次对数平移只伸缩积分区间及雅可比。最后还原摊宽点损失 $O((\delta Q+1)/K)$，由单射得 (247)。选层且总变差 $o(n)$ 时，**补回后**的 $G_l$ 已满足 §179 同中心慢变（变权额外一次误差 $O(\sum|\Delta g|/n)$）。于是 (246) 对 $cn$ 至 $C'n$ 也成立。结合任意 $o(n)$ 的低频结论，至 $C'n$ 的全部误差趋零（否则慢选 c 下降得到低频矛盾）。依 §179 用光滑核及总变差去掉高频尾，再令 $\delta\downarrow0$ 完成第二条。

**回到主问题。** 令 $Y=X$，$g_i=1$，按 §11 第三步，(16) 的 $T^2=o(K)$ 可在原尺度换成 $T=o(K)$，所选尺度可换成 $K\ge\epsilon T$，仍要求 $K=o(X)$。两端长 $bY$ 用单射控制，三角权与矩形平均换序只付 $O(K/Y)$。于是 (17) 在 $T=o(\sqrt n)$ 时成立，所选尺度允许 $T=O(\sqrt n)$：所需 $K\asymp n/T$。结论是这条零频带**不能**提供固定对角质量；它不排除更远频率的贡献。

### 全局数学审计 36（第 176–180 轮）

1. (241) 原证明按长度插值，段数限制影响端部；(247) 对低频独立使用秩平均，不再需要该限制。逐长度的间距由整数严格递增给出，汇总不同长度后还原点和抽样才用正差唯一。低频对任意权，固定比例 n 的频带要靠同中心，两种假设不可对换。
2. (242) 的独立平移不能预设周期测度均匀，(244) 只需区间长正好是周期。作为反检，$1+\frac12\cos(2\pi w/(x\lambda))$ 在 $\lambda=\mu$ 时是平均 1、双周期的非恒定非负密度；故仅靠周期不够。(245) 另用所有长度的相位平均，排除了它。没有用 $O(h^2/n)$ 的错误单跳界。§179 变宽平均已改成插入固定宽度的论证，实际只需 $R^{-1/4}$。
3. 对 (246) 复算：平方展开取的是同一频率的全部短组，差分次数由 $n\le Q^{1/\alpha}$ 有界；未把 H 依赖常数当成一致。§180 的低频二进带代价由 $Q/n\le n^{-\alpha}$ 控制。幂次范围外（特别对数级长度）不作结论。
4. (247) 强化的是 $R_X(k)$ 的三角加权一次平均。并没有控制 $|R_X(k)|^2$ 的零峰外贡献，更没有从 $\gg YQ$ 次越零得到恰好等号。下一步在相同宽度查非零调制的适用性，先用步值剩余类及有理频率检验。无外段 (F)、由对角下界迫出碰撞和正密度反例都未解决。

## 181. 第 181 轮：饱和带可放大，邻窗强迫余数局部一致 [自然语言证明，无需 (F)]

令 $Y=X,Q=X/n$，$P=2p^2/3$，$P_K(\alpha)=\int(F_K/K)(\theta-\alpha)\,d\mu$ 如 §12。以下称 (247) 的无权范围为：原尺度 $T=o(K)$，或 §173 所选尺度 $K\ge\epsilon T$；均要求 $K=o(X)$，K 为整数。若 $P_K(\alpha_n)\to P$，则
$$\boxed{\lim_{\eta\downarrow0}\liminf_n\mu\{K\|\theta-\alpha_n\|<\eta\}\ge P,\qquad P_{\lfloor AK\rfloor}(\alpha_n)\to P\quad(A>0\text{ 固定}).}\tag{248}$$
故可慢选 $A_n\to\infty$，以 $K'=\lfloor A_n K\rfloor=o(X)$ 仍饱和，特别 $T=o(K')$。

**证明。** 对 $0<a<1$，$L=\lfloor aK\rfloor$ 时，$P_L(0)-P_L(\alpha_n)\le(K/L)(P_K(0)-P_K(\alpha_n))$，因各移位权乘 $R(k)(1-\cos(2\pi k\alpha_n))$ 非负。由 (247)，$P_L(0)\to P$，故 $P_L(\alpha_n)\to P$。将 $\mu$ 搬到 $t=K(\theta-\alpha_n)\in[-K/2,K/2)$，任取模糊子列极限 $\zeta$。总质量有界，乘子在紧集上一致趋于 $\operatorname{sinc}^2(\pi at)$（$\operatorname{sinc} z=\sin z/z$），尾 $O_a((1+|t|)^{-2})$。对每个 $0<a\le1$ 积分等于 P。令 $a\downarrow0$ 知 $\zeta(\mathbb R)=P$；$a=1$ 时仅原点达到 1，故 $\zeta=P\delta_0$。由子列任意性得 (248)。这只定位到 $o(1/K)$，没有定位到 $O(1/X)$。

**余数。** 对固定既约 $\alpha=a/r$，若饱和，则对每个固定 $0<d<1$，
$$\#\{(i,l): W(i,l)\le(1-d)X,\ i+l<m,\ a_{i+l+1}\not\equiv a_{i+1}\pmod r\}=o_d(X).\tag{249}$$
用 $K'$ 作 §12 的抖动，以多数类 $B(y)$ 预测每窗余数。在两窗均 $\le(1-d/2)X$ 时，$W(i,l)$ 和 $W(i+1,l)$ 的抖动区间全变差至多 $(a_{i+l+1}-a_{i+1})/K'$。所有 $l\le T$ 合计 $O(nT^2/K')=o(X)$。第一窗 $\le(1-d)X$ 时第二窗至多多 n，故误判项总计 $o_d(X)$，两窗余数必须几乎处处相等。注意这里只平移一位；把该结论逐项迭代至 l 位要付增长因子，不能沿用 §12 拼窗。下一步用变窗长的相位消去非零余数。

## 182. 第 182 轮：有理饱和与短移位平方平均的改进范围 [自然语言证明，无需 (F)]

在 §181 的两个范围内，固定既约 $a/r$，
$$\boxed{P_K(a/r)\to P\ \Longrightarrow\ \#\{s:r\nmid a_s\}=o(n),\qquad \limsup Q_K(\mu)/K<4p^3/9.}\tag{250}$$
第二条无饱和前提。把 §12–13 的 $T^2=o(K)$ 降至原尺度 $T=o(K)$，在 §173 所选尺度降至 $K\ge\epsilon T$。严格缺口仍可依赖序列。

**非零类。** 固定 $1\le c<r$，$\chi=e(ac/r)\ne1$。取 $Q/8\le l\le Q/2$，起点 $a_{i+1}\equiv c\pmod r$。令 $\sigma$ 为这些窗带权 $e(aW(i,l)/r)$ 的点质量，$\sigma^+$ 去掉相位。只用 (249)，对 $T=o(K'), K'=o(X)$ 有
$$X^{-1}\int_{\mathbb R}|J_{K'}*\sigma|^2=o(1).\tag{251}$$
为证，照 §180 固定 B 删起点，$G_l$ 中对各点加相位，取固定 $\delta=1/2$。令 $P_A$ 为对数频率 $|\xi|\le A=o(n)$ 的正交投影。则
$$Q^{-1}\sum_l\|P_A(G_{l+1}-\chi G_l)\|_2=o_B(1)$$
（和只取相邻都在范围的 l）。先仅移动平均步值不换权，插值界为 $O(B(1+A)/n)$，它只需当次两批权相同。换权时除 (249) 中的例外都恰好乘 $\chi$，每个例外付一次范数 $O(1/n)$，由有界和 Cauchy 得平均二范数误差 $o(1)$。因此 §179 短组证明改用 $M_l=H^{-1}\sum_{j<H}\chi^j((l+j)/Q)^{-i\xi}$：对每个固定 j，换权误差沿 j 次三角不等式在 l 上平均仍趋零。

若 $|\xi|/Q\to\infty$，§179 差分不变，若趋向非零有限值，§180 的积分论证不变（非对角常数乘模 1）。若趋向零，固定 H 后整组去掉公共相位一致趋于 $H^{-1}\sum_{j<H}\chi^j=O_r(1/H)$。这些子列穷尽上确界，故投影后输出二范数趋零，包括零频。按 §180 取 $t_n=\sqrt{K'/Q}/n,A=\sqrt{n/t_n}$ 回到原坐标，比较函数直接取零。全部支撑在 $[X/16,X/2+O(Q)]$，无端部困难。补回例外起点代价 $O((Q/n+1/B)^{1/2})$，令 B 增大得 (251)。

**相位相反的下界。** 若饱和，取 (248) 的 $K'$，§12 的多数类误判在任意子族至多原总误判，故
$$\int |J_{K'}*\sigma-e(aB(y)/r)(J_{K'}*\sigma^+)(y)|\,dy=o(X).$$
这里 $B(y)$ 是多数类，与固定截断参数无关。由 (251) 及支撑长度 $O(X)$ 知 $\sigma^+(\mathbb R)=o(X)$。每个非末端起点贡献 $\asymp Q$，末端至多 $O(Q)$ 个起点，故此类只有 $o(n)$ 步。遍历 c 得第一条。没有由 (249) 直接断言整窗是某个步值的倍数。

**平方平均。** §13 的移动中心证明只用无权平滑、单射及 $K\to\infty$，在此仍得所有饱和移动中心距某个分母 $\le16/p$ 的有理数 $o(1/K)$（抽子列）。在实现上极限并使这些固定中心均收敛的子列上，取饱和分母最小公倍数 R。第一条给 $Rp\le\log 2$，饱和中心至多 R 个。半径 $1/(10K)$ 的并内质量至多 $RP/0.9+o(1)\le(2p/3)\log(2)/0.9+o(1)$；并外 $P_K$ 一致低于 P 固定量。对 $\mu$ 积分即为第二条。它仍比只剩零峰的 $4p^4/9$ 宽，不能据此推出 (F) 失败。

## 183. 第 183 轮：步相位趋同时，把整条带缩回到 $1/n$ 以内 [自然语言证明，无需 (F)]

取 §181 的两种范围，$K\le n$。若移动中心 $\alpha_n$ 满足 $n^{-1}\sum_s|1-e(\alpha_n a_s)|=o(1)$，则对任意固定 $c,C>0$ 有
$$\boxed{\mu\{c/n\le\|\theta-\alpha_n\|\le C/K\}=o(1),\qquad P_K(\alpha_n)-P_n(\alpha_n)=o(1).}\tag{252}$$
仅使用模趋近 1 的相位在此不够，假设是复数趋近 1。按 §13 的稠密整数相位论证，该假设本就要求抽子列后 $\alpha_n=a/r+o(1/n)$ 且几乎所有步被 r 整除。

**权在两个方向都慢变。** 在 §180 的点上乘 $e(\alpha_n W(i,l))$。固定 l，增一长度的权差绝对值之和至多 $\sum_s|1-e(\alpha_n a_s)|$；同中心增二长度的和至多其两倍。因而 (246) 和 §180 的中频论证照搬，给任意固定 $c'>0$ 及任意 $A_n=o(n)$ 有
$$\|1_{c'Q\le|\xi|\le A_n}\widehat D_\delta\|_2=o(1).$$
在选层的范围可把上限取任意固定倍 n，由 (246) 与慢选。此处 $Q=X/n$，加权输入不必在低于 $c'Q$ 处平坦。

**回到加性频率。** 固定 $0<b<1$，先只计 $bX\le W\le X$，加三角权。取 $L=\lfloor K/(4C+4)\rfloor$，在原变量用 $J_L$ 平滑，除去两端 $O(L+Q)$ 的区间。以 $D_\delta(\log(y/X))$ 替代原点质量后作此平均，归一化一次误差 $O_b(\delta Q/L)$，两输出一致有界（$\delta Q\le L$），权可移到平均外付 $O((L+Q)/X)$。如 §180，$Q=o(K)$ 时可在平均前另加 $\psi_{t_n}$，$1/n\ll t_n\ll K/X$ 且两边比发散，二范数只需看到 $A_n=o(n)$；选层时取 $t_n=t/n$，固定 t，代价 $O_b(tQ/L)$（常数可依赖 $\delta$），高于任意大固定倍 n 的尾按核衰减。故该平均输出可以归一化二范数任意逼近为对
$$1_{[bX,X]}(y)w_X(y)\,Z(\log(y/X))$$
作 $J_L$ 平滑，其中 Z 是 $D_\delta$ 在 $|\xi|\le c'Q$ 的投影，可保留核因子。为避免锐截带后点态边界问题，先在 $[bX,X]$ 上截断替代密度再作平均，端部误差用截断前的有界函数控制；取光滑频率截断（在 $|\xi|\le c'Q$ 等于 1，在 $2c'Q$ 外为零）使 Z 一致有界，$\|Z'\|_2\ll_{b,\delta}c'Q$。

对最后的表达式，先把两个截断端点在宽 $\eta X$ 内光滑化，归一化二范数代价 $O_{b,\delta}(\sqrt\eta)$。对 y 求导，由链式法则和 Plancherel，频率 $|\theta|\ge c/n$ 的归一化二范数至多 $O_{b,\delta}((c'Q+1/\eta)/(cQ))$，再作平均只减小它。先取 n 极限，令 $c'$ 下降、$\eta$ 下降，核截断误差任意小，最后令 $\delta$ 下降。负半边反射共轭同理，$|W|<bX$ 的点用单射付 $O(\sqrt b)$。连续傅里叶变换中 $J_L$ 的乘子在 $|\theta|\le C/K$ 模有正下界，原有限和除以 X 是 $C_X(\alpha_n\pm\theta)$（按符号约定），得第一式。第二式比较两个 Fejér 乘子：内圈差 $O(c^2)$，外圈均 $O(C^{-2})$，中间用第一式。

**边界反检。** 只从 (249) 得到相同的非零步余数，权沿长度方向可有非平凡固定相位；§182 的零频消去与本节结论不同。对任意调制把两个端点只移固定步数，能测的加性距离为 $O(n)$。例如 $f(y)=e(A(y/X)^2)$，$A\to\infty, A=o(Q)$，在 $[0,X]$ 内此距离的振幅变化 $O(A/Q)$，而所有全局线性相位相关归一化均为 $O(A^{-1/2})$（配方后按距驻点 $A^{-1/2}$ 分割，再分部积分）。因此固定步数的局部四角测试不能直接换成全尺度线性相关。这是测试函数对照，不是合法窗谱。下一步检验有理饱和传到 $K\gg n$ 后能否由拼窗强迫所有窗口余数为零。

## 184. 第 184 轮：按窗和等分，饱和带等价于单点饱和 [自然语言证明，无需 (F)]

取 §181 的范围及固定既约 $a/r$。则
$$\boxed{P_K(a/r)\to P\ \Longleftrightarrow\ \#\{0<h<X:I(h)=1,\ r\nmid h\}=o(X)\ \Longleftrightarrow\ C_X(a/r)\to p.}\tag{253}$$
最后两项由 $C_X(0)\to p$、有限余数相位间隔及 $w_X$ 仅在端部变小等价。中间项推出第一项，因为每个 k 计数中所有非 r 倍数差的配对至多 $o(X)$ 对（两侧各按 h 单射），$K^{-1}\sum w_K=1$，再用 (247)。

**第一项推出中间项。** $r=1$ 平凡。若 $K\le n$，由 (250)、(252) 得 $P_n(a/r)\to P$；若 $K>n$ 直接取原 K。因此由 (248) 可改在 $n=o(L), L=o(X)$ 的饱和带。令 $B(y)$ 为 §12 在宽 L 的多数余数。对每个正窗 $[i,j]$（端点为前缀秩），$h=S_j-S_i<X$，先去掉 $h\le 4rn$ 的 $O_r(n)$ 个窗。依次取
$$i_t=\max\{k:S_k\le S_i+th/r\},\quad t=0,\ldots,r.$$
则 $i_0=i,i_r=j$，$h_t=S_{i_{t+1}}-S_{i_t}$ 满足 $|h_t-h/r|\le n$，故是非空窗，且 $h_t\le3X/4$（n 充分大）。这里按**和值**等分，所以误差不随 T 增长。

固定 t 及一项子窗的两个端点 $u,v$，取 $H=S_v-S_u$。其原窗须满足
$$|S_i-(S_u-tH)|\le(t+1)n,\qquad |S_j-(S_u+(r-t)H)|\le(r-t+1)n.$$
每个区间含 $O_r(1)$ 个前缀，故子窗被用至多 $O_r(1)$ 次。取同一 $z\in[0,L)$ 均匀。$B(h_t+z)$ 预测 $h_t\bmod r$ 的错误概率按原窗求和为 $o_r(X)$，因为每个子窗三角权至少 $1/4$。把预测点改到 $h/r+z$，按全变差再付至多 $n/L$ 每窗每项。对几乎所有原窗，存在同一个 z 让全部子窗同余，因而 $r\mid h$。证明没有假设子窗长度相等或坏步个数乘 T 仍可忽略。

**移动推论。** 沿固定有理数极限存在的子列，令 $G_{\rm sat}=\{a/r:c_{a/r}=p\}$。由 (253) 它是有限子群（取公倍数和用严格递增给容量，见 §13）。于是 $P_K(\alpha_n)\to P$ 当且仅当 $K\operatorname{dist}(\alpha_n,G_{\rm sat})\to0$。必要性由 §13 的抽取及 (253)，充分性由核的导数界。一般无需 (F)；在 (F) 下这正是 (77) 的 G。尚未排除某个未饱和带中有固定正量分散小峰。

## 185. 第 185 轮：定量相位误差及原尺度的统一幂次缺口 [自然语言证明，无需 (F)]

原尺度 $T=o(K), K=o(X)$。给定固定既约 $a/r$，记 $D=D_K(a/r)$，$m_c=\#\{s:a_s\equiv c\pmod r\}$，$d_r=\sum_{1\le c<r}m_c/n$。对每个固定整数 $H\ge r^2$ 有绝对常数界
$$\boxed{d_r\ll\sqrt{r d_r/H}+H\sqrt D+o(1).}\tag{254}$$
由此同一范围有 (21)，即
$$\boxed{4p^4/9\le\liminf Q_K(\mu)/K\le\limsup Q_K(\mu)/K\le4p^3/9-c_0p^7,\quad c_0>0\text{ 绝对}.}\tag{255}$$
这里只把 §15 的适用条件从 $T^2=o(K)$ 推进到 $T=o(K)$，没有改变其指数。

**相位而非余数的损失。** 在 §12 全谱的宽 K 抖动中令 $B(y)$ 是局部相位均值的单位方向（零时任取）。写 $H_0(y)$ 为局部总密度，$Z(y)$ 为相位和密度。则 $X^{-1}\int(H_0^2-|Z|^2)=D$，且局部平方误差为 $2(H_0-|Z|)$。在 $[0,3X/4]$，由 (247) 除 $o(X)$ 的集合外 $H_0\ge p/8$。因此正窗 $W\le2X/3$ 的相位 $z_{il}=e(aW(i,l)/r)$ 与 $B(W+u)$ 的期望平方距离和除 X 为 $O(D/p)+o(1)$，u 在 $[0,K)$ 均匀。这样的窗至多 $2mQ=O(pX)$，故一次距离和除 X 为 $O(\sqrt D)+o(1)$。比较相邻窗时两均匀区间的总变差除 X 为 $O(T/K)=o(1)$，从而在 §182 长度段上
$$X^{-1}\sum_{i,l}|e(aa_{i+l+1}/r)-e(aa_{i+1}/r)|\ll\sqrt D+o(1).$$
端部缺步删去，平移长度段固定步数也只改 $O_H(n)$ 项。相加得对 $j<H$，将 $z_{i,l+j}$ 换成 $\chi_c^j z_{il}$（$\chi_c=e(ac/r)$）的归一化一次损失 $O(H\sqrt D)+o_H(1)$，已包含所有 c，不能再多付 r。

**短组重排。** 取 §182 每类的 $\sigma_c$。把 $J_K*\sigma_c$ 改成：对每个 $(i,l)$，将权 $\chi_c^j z_{il}/H$ 放在 $(l+j)V_{il}$ 并平均（即各 j 求和），再作 $J_K$ 平滑。按 l 重排，此更改对所有类合计的一次代价除 X 至多 $O(H\sqrt D)+o_H(1)$。位置误差是 $|W(i,l+j)-(l+j)V_{il}|\le j(a_{i+l+j}-a_{i+1})$，对固定 l 按 i 望远镜再对 l 求和，除 $KX$ 为 $O_H(T/K)$。长度段和末端边界均为低阶。再将 $V_{il}$ 向右摊宽 $1/2$，同理付 $O(T/K)$。这次先用一次估计换权，避免用二范数开根号损失指数。

对重排后的第 c 类，$G_l$ 只用原 $z_{il}$ 加权、宽 $1/2$，故 $\|G_l\|_2^2\ll m_c/n$。对数输出为 §179 的和，其中 $M_l=H^{-1}\sum_{j<H}\chi_c^j((l+j)/Q)^{-i\xi}$ 代替原相位（$1/(l+j)$ 换 $1/l$ 的二范数代价 $O_H(1/Q)$）。对 $c\ne0$ 有
$$\limsup_n\sup_{|\xi|\le n^3}\sum_l |M_l|^2/l\ll 1/H.$$
若 $|\xi|/Q\to\infty$，由 §179 差分。若 $\xi/Q\to v$ 有限，得到 $t\in[1/8,1/2]$ 上 $|H^{-1}\sum_{j<H}e^{ij(2\pi ac/r-v/t)}|^2$ 对 $dt/t$ 的积分。$|v|\ge 1$ 时换元 $v/t$ 后，按周期求和，用每周期积分 $2\pi/H$ 即得。$|v|<1$ 时若离共振很近，单类统一界可能损失因子 r：例如 $v\asymp1/r$，变量 $v/t$ 只扫过长 $O(1/r)$ 区间。因此这里必须修正为 $O(1/(H\|ac/r\|))$：当 $8|v|\le\pi\|ac/r\|$ 时用几何和及 $H\ge r^2$，其余用每周期积分。以下采用修正界。

**修正后的结论。** 高频 $|\xi|>n^3$ 的二范数尾由总变差 $O(n)$ 为 $o(1)$。逐频率 Cauchy 后，第 c 类归一化一次范数由二范数控制为 $O(\sqrt{m_c/(nH\|ac/r\|)})+o(1)$，用输出在固定对数区间及 $J_K$ 一次收缩。另一方面各类与 B 的一次误差合计 $O(\sqrt D)+o(1)$，故由 $\sum_{c=1}^{r-1}1/\|ac/r\|\ll r\log(2r)$，目前得到的是
$$d_r\ll\sqrt{r\log(2r)d_r/H}+H\sqrt D+o(1).\tag{256}$$
这足以推出带对数损失的统一界。对 §15 同一贪心选择的分母 $r_i$，$\sum_i r_i\ll1/p,\ \sum_i r_i^2\ll1/p^2$，用其翻倍证明。取 $H_i=\lceil C r_i\log(2r_i)/p\rceil$，C 足够大，$H_i\ge r_i^2$。从 (256) 得 $d_{r_i}\ll p/C+H_i\sqrt D+o(1)$；若选择个数增长，第一项相加仍可能付对数。可改取所有 $H_i=\lceil C\sqrt{r_i}\log(2/p)/p^{3/2}\rceil$，此时 $\sum_i\sqrt{r_i}\ll1/\sqrt p$，故 $\sum r_i\log(2r_i)/H_i\ll p/C$，$\sum H_i\ll C\log(2/p)/p^2$。用 (20)（只需 (16) 新范围），阈值取 $\tau=c p^6/\log^2(2/p)$，得 $\sum d_{r_i}\le p/40+o(1)$。§15 后半原样成立，绝对缺口为 $c_0p^7/\log^2(2/p)$。上面的 (254)、(255) 暂作为待检验目标，未据错误的无损积分界引用它们。

**联合修复，证明 (254)–(255)。** 在同一个频率上先对非零 c 求和。记 $M_{l,c}$ 如上，则只需 $H\ge r$ 即有
$$\boxed{\limsup_n\sup_{|\xi|\le n^3}\sum_{c=1}^{r-1}\sum_l|M_{l,c}(\xi)|^2/l\ll r/H.}\tag{257}$$
无穷比值的子列由固定 r,H 的差分给出。有限极限 v 时，令 $D_H(x)=|H^{-1}\sum_{j<H}e(jx)|^2$，$B(x)=\sum_{c=0}^{r-1}D_H(c/r-x)$。B 非负、周期 $1/r$，每周期积分恰为 $1/H$，因为全圆积分为 $r/H$。若 $|v|\ge 1/(10r)$，变量 $v/(2\pi t)$ 扫过长 $O(|v|)$ 的区间，积分权至多 $O(1/|v|)$，故上界 $O((1+r|v|)/(H|v|))=O(r/H)$。若 $|v|<1/(10r)$，**不能**补 c=0；各非零余数距最近整数至少 $\|ac/r\|/2$，故上界 $O(r^2/H^2)\le O(r/H)$。这解释了单类损失与联合无损并不冲突。

令 $U$ 为全部非零类重排后的密度之**和**，把 $G_{l,c}$、$M_{l,c}$ 按 $(l,c)$ 一次 Cauchy，再作 Plancherel。由 (257) 及 $\sum_{l,c\ne0}\|G_{l,c}\|_2^2/l\ll d_r$，得 $\|U\|_2\ll\sqrt{rd_r/H}+o(1)$（对数坐标，尾由总变差）。回到原坐标、平滑后归一化一次范数亦有此界。所有类用**同一个** $B(y)$ 预测，故取模前可以先加：与 $B(y)$ 乘全部非零类的无相位密度之差，归一化一次范数至多 $O(H\sqrt D)+o(1)$。后者无相位质量除 X 为 $3d_r/8+o(1)$。这就证明了 (254)，甚至只需 $H\ge r$。在上一段改取 $H_i=\lceil C\sqrt{r_i}/p^{3/2}\rceil$，$\tau=c p^6$，用 $d_{r_i}\ll r_i/H_i+H_i\sqrt{D_i}+o(1)$ 得 (255)。

### 全局数学审计 37（第 181–185 轮）

1. **范围与缩放。** (248) 用 (247) 在任意固定比例的 K 上成立，不把随 n 增长的放大因子当成一致。(249) 按固定长度平移起点，(251) 固定起点增加长度，两个动作相异。(252) 的低频转移保留了对数核和加性核的不同雅可比。用 (252) 从 K 到 n 需要几乎所有步相位为 1，先由 (250) 得到，没有循环调用 (253)。
2. **主动反检。** (253) 若按秩等分，误差可达 $O(T^2)$；按值等分后每个端点只误差 n，且固定子窗的原像为有界个。单类短组在 $v=2\pi/(4r),\ ac\equiv1\pmod r$ 时，$t=1/4$ 共振，宽 $\asymp r/H$ 的区间上乘子平方有常数下界（$H\ge r^2$）。所以无损的单类估计确实错误。(257) 只求同频率的联合界，且所有 c 的预测方向一致才允许相加。
3. **证据强度。** (255) 在原尺度要求 $T=o(K)$；$K\asymp T$ 时 (254) 的直接位置替换成本不消失，选层只已证明 (250) 的严格缺口。(255) 的上界仍允许 $4rp^4/9$ 的周期主项（$rp\le\log 2$，可减小绝对常数）。既没有迫使某个未饱和带中小峰平方质量消失，也没有给出这种集中在合法窗上可实现的例子。
4. **下一步。** 用 (257) 的共同频率思想，对任意中心按首步相位分组，在不预设 (249) 时保留首尾相位差的相关，判断能否把未饱和带约化成两端短指数和的共同集中。无外段 (F)、从对角质量到碰撞、原始题面 Lean 证明均缺。

**复核记录（§176–185）。** `python3 -B -W error experiments/erdos357/shift_energy_check.py` 全套通过。`motion_checks` 对 $(64,5),(128,8),(256,11)$ 分别得到 `(5778,13,100),(32131,112,240),(163306,670,552)`（正差配对、严格逆序、同中心检查）；`shifted_multipliers` 对 126 组短组直接平方与差分展开核对；`value_pieces` 对 $n=128,256,512$ 分别得 `(155,84,4),(805,487,7),(3287,2073,10)`（等分、非整除、固定 t 最大重数）。只核查有限恒等式及边界。

`lake env lean experiments/erdos357/ShiftEnergy.lean`，Lean 4.33.0（`d8b18978322de05a8f3dba51ef03cf5461676c17`）无警告通过，逐名比对 `exit 0 theorems 166 requests 166 reports 166`。新增 `spreadCost, directedCross, centerMeanError, meanMotion, fejerDefectOrder, equalValuePiece, recoverPieceEnds` 的 `#print axioms` 各为 `[propext, Classical.choice, Quot.sound]`。仅形式化平滑单项代价、越零、平均步长变化、核权序及等分定位的有限步骤，未形式化 (241)–(257) 的完整分析证明。

## 186. 第 186 轮：按步值分成 $o(Q)$ 个区间，平滑误差总和消失 [自然语言证明，无需 (F)]

复查[原题](https://www.erdosproblems.com/357)、[讨论](https://www.erdosproblems.com/forum/discuss/357)及 [Durcik–Roos 的三线性光滑估计](https://arxiv.org/abs/2210.01326)。其连续曲线定理不直接用于这里的离散窗长，以下只用 §11 的一维差分。写 $Q=X/n$。把 $[n/2,n]$ 按步值切成至多 $O(J)$ 个长至多 $n/J$ 的区间 P，$1\le J=o(Q)$。任给复起点权 $|g_i|\le1$，以 $a_{i+1}\in P$ 限制 §180 的 $\sigma_g,p_g$，记 $\sigma_P,p_P$。对 $Q^2=o(K), K=o(X)$，固定 $0<b<1$，有
$$\boxed{\frac1X\int_{bX}^X\sum_P|J_K*\sigma_P(y)-p_P|\,dy=o(1).}\tag{258}$$
这是对所有区间误差取绝对值再加，故测试函数可以同时依赖 P 和 y。

**联合乘子。** 设 $\mathcal L=[bQ/2,2Q]$。按整数 l 的单位格 $[l,l+1)$ 切，连续长度变量的两端可扩到完整单位格。把这些格按顺序每 $L=\lfloor Q/J\rfloor$ 格一组 B，最后可短。定义
$$m_B(\xi)=\sum_{l\in B}\frac{(l/Q)^{-i\xi}}l-\int_{\cup_{l\in B}[l,l+1)}\frac{(u/Q)^{-i\xi}}u\,du.$$
则 $\sup_{|\xi|\le n^3}\sum_B|m_B(\xi)|^2=o(1/J)$。若 $|\xi|/Q\to0$，由一阶黎曼和误差每组 $O_b(L(1+|\xi|)/Q^2)$。否则可取子列 $|\xi|\gg Q$，各组积分 $O(1/|\xi|)$，平方和乘 J 为 $o(1)$。对离散和按 §179 的固定 H 短组平均，边界及权误差每组 $O_b(H/Q)$，平方和乘 J 仍趋零。以 $M_l=H^{-1}\sum_{j<H}((l+j)/Q)^{-i\xi}$ 作 Cauchy：
$$J\sum_B\left|\sum_{l\in B}M_l/l\right|^2\ll_b \sum_{l\in\mathcal L}|M_l|^2/l.$$
由 §179–180 对无穷比和非零有限比的证明，先沿子列取上极限，再令 H 增大即得。无需任何单个长 L 的短区间指数和界。

**支撑重合。** 先按 §11 把每个窗替为 $l(a_{i+1}+u)$，$0\le u<1$，补末端缺窗；平滑后对 P 取绝对值再加，总归一化一次代价 $O(Q^2/K+Q/n)$。令 $G_P(z)=\sum_{a_{i+1}\in P}g_i1_{[a_{i+1},a_{i+1}+1)}(ne^z)$。在 $z=\log(y/X)$ 下替代密度与连续长度积分之差为 $\sum_B m_B(D)G_P$，记号表示傅里叶乘子。每一项的支撑在 $\operatorname{supp}G_P$ 平移该组的 $\log(u/Q)$ 区间内；前者直径 $O(1/J)$，后者除末组外长 $\asymp_b1/J$，故固定 P 时重合次数 $O_b(1)$。由 Plancherel，
$$\sum_P\|\sum_B m_B(D)G_P\|_2^2\ll_b\sum_P\int |\widehat G_P|^2\sum_B|m_B|^2=o(1/J).$$
这里 $\sum_P\|G_P\|_2^2=O(1)$，$\sum_P\operatorname{Var}(G_P)\le2n$，故 $|\xi|>n^3$ 部分用总平方尾 $O(1/n)$ 及 $\sum_B|m_B|^2=O_b(1/J)$。在固定对数区间用 Cauchy 就得所有 P 的一次误差和 $o(1)$。连续长度积分在 $[bX,X]$ 内为 $\int G_P=p_P+O(\#P/n^2)$（$\#P$ 表示所含步数），至多在相对宽 $O_b(1/Q)$ 的端部不完整；平滑另付端部 $O(K/X)$。这些端部的绝对总密度有界，因 G 的绝对值和至多 1。证毕。

## 187. 第 187 轮：任意调制的单弧小峰界推进到 $J=o(T)$ [自然语言证明，无需 (F)]

设 $1\le J=o(Q)$，$JQ^2=o(n)$，任给 $\eta_n\to0$。则
$$\boxed{\sup_\alpha X\int_{\|\theta-\alpha\|\le J/n,\ |C_X|\le\eta_n} C_X^2\longrightarrow0.}\tag{259}$$
这把 (122) 的 $J\le T^{(1+\gamma)/2}$ 扩展到任意 $o(T)$，暂需 $JT^2=o(n)$。核心是先对一个端点作短平均，再转移**平均的模**，避免对未必有界的平方使用 (258)。

**对偶测试。** 固定弧及任意可测小峰子集 U。写 $d\rho(\xi)=X1_U(\alpha+\xi) C_X(\alpha+\xi)^2d\xi$，$|\xi|\le J/n$，$f(y)=X\int 1_U(\alpha+\xi) C_X(\alpha+\xi)e(y\xi)d\xi$。于是 $\|f\|_{L^2(\mathbb R)}\ll\sqrt X,\ \|f'\|_2\ll (J/n)\sqrt X$。且
$$\sup_{a}\rho([a-1/n,a+1/n])=o(1).$$
事实上 $|C|\le E+d$，$X\int_I E\ll1$ 对每个长 $2/n$ 的 I 成立：以宽 $O(1/n)$、高常数的平移 Fejér 核 $F_{\lfloor n/4\rfloor}/\lfloor n/4\rfloor$ 控制，所有非对角频率绝对值至少 $n/2$。再乘 $\eta_n$ 即得。展开一个 C 有
$$\rho(\mathbb R)=\frac2X\Re\sum_{i<j}w_X(W)e(\alpha W)f(W),\quad W=S_j-S_i.$$
任意互距至少 1 的样点集上 $\sum |f(y)|^2\ll X$，由各样点长 1 邻域上的一维积分及导数界。故 $W<bX$ 可付 $O(\sqrt b)$。以下在 $[bX,X]$ 上求和。

**左端短平均。** 固定正整数 H，记 $d_{it}=S_{i+t}-S_i,\ z_{it}=e(-\alpha d_{it})$，$0\le t<H$。把左端移 t，右端不动，换回原来的求和域只损失 $o_H(1)$：无前像的首端 $O_H(Q)$ 窗，值域边界宽 $Hn$，按单射和 Cauchy 计，权差 $O(H/Q)$；内部 $j-i\ge bQ>H$。去掉公共相位、三角权后有
$$\rho(\mathbb R)\le O(\sqrt b)+o_H(1)+\frac2X\sum_{bX\le W\le X}\left|H^{-1}\sum_{t<H}z_{it}f(W-d_{it})\right|.$$
最后一个和除 X 可换成
$$\sum_i\frac1{a_{i+1}}\int_{bX}^X\left|H^{-1}\sum_{t<H}z_{it} f(y-ta_{i+1})\right|\frac{dy}X+o_{H,b}(1).\tag{260}$$
末 H 个起点可删。以下给出转移细节，尤其不能由模糊收敛直接换测试。

**转移。** 取 $J=o(J'),\ J'=o(Q),\ J'Q^2=o(n)$，$L=n/J'$，按步值切宽 L 的 P，代表 $v_P$。每个固定 t，$\sum_i|d_{it}-ta_{i+1}|\ll_H n$，删去任一偏差大于 L 的 $o_H(n)$ 个起点，所涉 $o_H(X)$ 窗用 Cauchy 删，因固定 t 的 $W-d_{it}$ 是不同的真实正差。把每项 $f(W-d_{it})$ 换成 $f(W+u-tv_P)$，$0\le u\le L$。两点相距 $O_H(L)$，由导数积分及上述互距，所有差的平方和 $\ll_H L^2\|f'\|_2^2=o_H(X)$：每个积分点至多重合 $O_H(L)$ 次。这也给替换后各样值的平方和 $O_H(X)$。对 u 均匀平均，量化相位向量 $(z_{it})_{t<H}$ 到固定 $\epsilon$ 网格，误差 $O_H(\epsilon)$。对每个网格值及 P，测试 $|H^{-1}\sum z_t f(y-tv_P)|$ 先截于固定大 R；按刚得的二阶界，样本截断损失 $O_H(1/R)$，积分模型亦同（各起点独立平移积分）。这时 (258) 以宽 L 及相应起点指示适用。抖动的两端宽 L 先按截断上界处理，单射给 $O(R(L+1)/X)$。积分端撤去截断、量化，$v_P$ 换回 $a_{i+1}$ 用平移的二范数导数界，补回删项付 $o_H(1)$。依次令 n、R、$1/\epsilon$ 增大得 (260)。

**同一步的双频率检验。** (260) 平方用 Cauchy，对 y 扩至全轴并用 Plancherel，至多常数乘
$$\frac1n\sum_i\int \left|H^{-1}\sum_{t<H}z_{it}e(-ta_{i+1}\xi)\right|^2d\rho(\xi).$$
对固定 i，令 $v_i(\xi)=H^{-1/2}(e(ta_{i+1}\xi))_{t<H}$。积分是正矩阵 $\int v_i v_i^*d\rho$ 在单位向量上的二次型，故其平方至多矩阵平方迹 $\iint D_H(a_{i+1}(\xi-\xi'))d\rho d\rho'$，其中 $D_H$ 如 §185。对 $1/n\le|s|\le 2J/n$，
$$n^{-1}\sum_i D_H(a_{i+1}s)\le n^{-1}\sum_{a=1}^n D_H(as)\le 2/H+O_H(J/n).$$
最后按步长 $|s|$ 作黎曼和，长 $n|s|\ge1$ 的区间按周期积分。小于 $1/n$ 的部分由 $\rho$ 局部质量消失。故上述平均积分上极限 $O(H^{-1/2})$。先令 H 增大，再令 b 下降，即得 (259)。整个证明没有对小峰高度规定下降速度。

## 188. 第 188 轮：步值段的联合转移，按频率分部求和 [自然语言证明，无需 (F)]

在 (258) 中可换成
$$\boxed{J=o(Q),\qquad Q^2=o(n),\qquad n/Q=o(K),\quad K=o(X).}\tag{261}$$
代回 §187，(259) 因而只需 $J=o(Q),\ Q^2=o(n)$。这里两个 J 都是无量纲的段数或弧宽参数；在应用时用稍大的 $J'$ 作段数，$K=n/J'$。不需 §173 选层。最初拟取 $JQ=o(n),Q=o(K)$，以下说明新增的两个限制来自何处。

**证明。** 用 §180 的 $G_l,G_*$，按 P 限制，标为 $G_{l,P},G_{*,P}$，摊宽 $1/2$。先固定大常数 D，删末端和 $a_{i+\lceil2Q\rceil+2}-a_{i+1}>DQ$ 的起点，归一化一次总代价 $O(Q/n+1/D)$。记 $d_P$ 为保留起点数除 n。$\|G_{l,P}\|_2,\|G_{*,P}\|_2\ll\sqrt{d_P}$。记 $P_M$ 为 $|\xi|\le M$ 的投影，§180 插值估计加强为
$$\|P_M(G_{l+1,P}-G_{l,P})\|_2\ll_b D(1+M)\sqrt{d_P}/n,\qquad \|P_M(G_{l,P}-G_{*,P})\|_2\ll_b DQ(1+M)\sqrt{d_P}/n.$$
确实路径上积分区域总长度至多 $nd_P/2$，对 $|F|+|F'|$ 用 Cauchy 得额外 $\sqrt{d_P}$；相对首步的位移界为 $DQ$。

按 §186 长度组 B，组长 $L=\lfloor Q/J\rfloor$。以
$$U_{BP}(z)=\sum_{l\in B}l^{-1}G_{l,P}(z-\log(l/Q)),\quad V_{BP}(z)=\int_{\cup_{l\in B}[l,l+1)}u^{-1}G_{*,P}(z-\log(u/Q))du$$
比较。二者支撑并直径 $O_b(1/J)$，因 $DQ/n=o(1/J)$；固定 P 时重合次数 $O_b(1)$。目标为
$$\sum_{B,P}\|P_A(U_{BP}-V_{BP})\|_2^2=o(1/J)\quad(A=o(Q^2)).\tag{262}$$
不能在投影后直接使用支撑重合；下文另用紧支撑平滑核。

* **低频 $|\xi|\le RJ$**，R 固定。先将每项输入换成 $G_{*,P}$，每组二范数代价 $O_b(DQ(1+RJ)\sqrt{d_P}/(Jn))=o_{D,R}(\sqrt{d_P}/J)$。余下由 §186 联合乘子直接控制。这里 $\sum d_P\le1$。
* **中频 $RJ\le M\le c_b Q$ 的二进带。** 连续比较项每组 $O_b(\sqrt{d_P}/M)$；离散项按 §180 分部求和，每组 $O_b(\sqrt{d_P}(1/M+DL/n))$。乘积空间 $\ell^2_{B,P}L^2$ 的范数乘 $\sqrt J$ 后，合计 $O_b(1/R+DQ\log n/n)$，先 n 后 R 取极限。最后一个带可截到 $c_b Q$。
* **高频 $c_bQ\le|\xi|\le A$。** 比较项每组 $O_b(\sqrt{d_P}/Q)$。固定 H，离散项在每组内部把相位换成 §186 的短平均 $M_l$，输入不动，换指标产生的投影二范数误差 $O_{b,H}(\sqrt{d_P}(1/Q+D(1+A)/(Jn)))=o_{D,H}(\sqrt{d_P}/J)$。组内 Cauchy 需注意 $\widehat G_{l,P}$ 依赖 l，不能直接把一组的乘子平方平均换成全体平均。具体地，对每个频率置 $R_B= L^{-1}\sum_{l\in B}|M_l|^2$。组内误差外的平方至多
$$O_b\left(\frac{R_B}{JQ}\sum_{l\in B}|\widehat G_{l,P}|^2\right).$$
若能把各组输入固定为同一个函数，§186 便够；当前只知 $J^{-1}\sum_B R_B=o_{H\to\infty}(1)$（先取 n 上极限），而上式可能逐组追随例外频率。下面直接对乘子和输入之积作分部求和。

**修复高频。** 对每组先用项数 L 作 Cauchy，故 (262) 左边的高频离散部分乘 J 至多常数乘
$$Q^{-1}\sum_{l,P}\int_{c_b Q\le|\xi|\le A}|M_l(\xi)|^2|\widehat G_{l,P}(\xi)|^2\,d\xi+o_H(1).$$
展开平方，对角贡献 $O(1/H)$。对固定 $j\ne k$，相位 $\xi\log((l+j)/(l+k))$ 的导数单调、绝对值 $\asymp_{b,H}|\xi|/Q^2=o(1)$。故指数和任意部分和 $O_b(Q^2/(|j-k||\xi|))$。分部求和后的末端项按 $|\xi|\ge c_b Q$ 及 Plancherel 控制，计入 $1/Q$ 后为 $O_b(1/|j-k|)$。为估变差项，用上面同一插值对偶证明，但测试函数换成频谱 $1_{|\xi|\ge1}\widehat F(\xi)/|\xi|$ 的逆变换，其自身和一阶导数二范数均有界。因此
$$\big\|1_{|\xi|\ge1}(\widehat G_{l+1,P}-\widehat G_{l,P})/|\xi|\big\|_2\ll_b D\sqrt{d_P}/n.$$
与相邻两项二范数和相乘，每次平方差除 $|\xi|$ 的积分 $O_b(Dd_P/n)$。合计变差项 $O_b(D Q^2/(n|j-k|))$，无二进带数损失。故先令 n 增大，后令 H 增大，高频上界 $O_b(\log(2H)/H)$ 趋零，得 (262)。实际上 $Q^2=O(n)$ 足够：固定 D 待 H 极限后再增大，且 $JQ=o(n)$ 自动成立。

**拼接。** 取 $1/Q^2=o(t), t=o(K/X), t=o(1/J)$，存在性由 (261)。紧支撑光滑对数核 $\psi_t$ 截到 $A=Q/\sqrt t=o(Q^2)$，高频乘子 $o(1)$，未投影的组平方和 $O_b(1/J)$（每组二范数 $O_b(\sqrt{d_P}/J)$）。由 (262)，加核后组误差平方和 $o(1/J)$，且支撑重合仍有界。按 §186 对 P 用 Cauchy，所有 P 一次误差和消失。连续比较项之和除端部外为相应倒数和加可忽略误差。作 y 坐标宽 K 平均后，撤掉对数核的合计一次误差 $O_b(t+Xt/K)$：每次伸缩在归一化矩形核上付此一次代价，原各 P 绝对总质量 $O(X)$。撤掉每点摊宽再付 $O(Q/K)$。令 D 增大，完成 (261)，包括 $Q^2=O(n)$ 的加强版。

## 189. 第 189 轮：短移位周期主项及临界步值分组的反检 [条件性推论、确定性障碍]

沿 §49 的全有理好尺度及 (F)。在
$$\boxed{T^2=O(n),\qquad n/T=o(K),\qquad K\le n}\tag{263}$$
有 (115)、(117) 和 (234) 的连续列结论，因而 $Q_K(\mu)/K\to4rp^4/9$。确实取 $J=n/K$，由 (77) 在 G 的慢增 $R_n/X$ 邻域外 $|C|=o(1)$，由 (259) 及模型尾去掉外部，内部按 $R_n\|D_*\|_\infty^2=o(1)$，得 $\sup_\alpha\nu_*\{\|\theta-\alpha\|\le1/K\}=o(1)$。§73 的 Fejér 双积分、§75 的窗口主项转移和 §172 的平滑转移只再用 $n/(KT)=o(1)$，故均成立。尤其可取 $T\asymp n^{1/2},K=\lceil\sqrt n\log n\rceil$。从同号窗中删去起点相距 $\le T$ 的近对，零中心均方主项仍保持，由 §73 所列 (8) 的误差逐项趋零（此处必要时将 K 限到 $n/4$）。

**临界时直接联合转移失败。** 假设任意 §1 正密度合法列，取 $Q^3=o(n)$，定 $A\ge1$，$K=An/Q$。把步值段 P 取为等宽 $\delta n/Q$（末段可短），其中 $\delta$ 是充分小的固定正数。即使只有无权正窗，也有
$$\liminf X^{-1}\int_{X/4}^{X}\sum_P|J_K*\sigma_P-p_P|\,dy\ge p/2.\tag{264}$$
事实上删去 $a_{i+\lceil 2Q\rceil+2}-a_{i+1}>DQ$ 的起点及末端，删去窗的归一化一次代价 $O(1/D+Q/n)$。保留窗长 $l\le2Q$，和都在 $l v_P$ 后长 $2Q(\delta n/Q+DQ)$ 的区间内，$v_P$ 为左端。故每个 P 平滑后的支撑长度至多 $2Q(2\delta n+2DQ^2+K)=(4\delta+o(1))X$。在支撑外对**原来**的 $p_P$ 计误差，再减删窗代价，得至少 $(3/4-4\delta)p-O(1/D)-o(1)$。先固定 $\delta<1/16$ 再令 D 增大即可，甚至只需 $Q^2=o(n)$。因此 §187 在 $J\asymp Q$ 若仍要用更细步值段来统一测试，(258) 本身会失败。这是对任意假想正密度合法列的条件性必要现象，不是这样的列已存在，也不能据此否定临界单弧结论。

## 190. 第 190 轮：整数窗长的非零谐波及双点检验 [自然语言证明]

令 $Q\to\infty$，固定实数 u。$F,B$ 是实轴上模至多 1、支撑在 $[-4Q,4Q]$ 的可测复函数，B 的 Lipschitz 常数为 J。$|g|\le1$ 支撑在 $[1/2,1]$，$J+\operatorname{Var}g=o(Q^{4/3})$。则
$$\boxed{\frac1Q\int g(a)\sum_{l\in\mathbb Z} F(la)B((l+u)a)\,da=\frac1Q\iint \frac{g(a)}a F(y)B(y+ua)\,dy\,da+o(1).}\tag{265}$$
先删 $|y|<bQ$（两边代价 $O(b+1/Q)$），最后令固定正数 b 下降。

**谐波界。** 右边的被积函数乘上 $e(my/a)$，所得归一化积分 $T_m$ 满足
$$|T_m|\ll (Q|m|)^{-1/4}\qquad (m\in\mathbb Z\setminus\{0\}).\tag{266}$$
确实按 a 作 Cauchy，展开平方，用 $y'=y+h$ 得平方上界为常数乘
$$Q^{-2}\int_{|h|\le8Q}\left|\iint_{1/2\le a\le1}F(y)\overline{F(y+h)}B(y+ua)\overline{B(y+h+ua)}e(-mh/a)\,da\,dy\right|dh.$$
两组乘积各自的二范数 $O(\sqrt Q)$。平移平均算子的乘子模至多 $\sup_\xi|\int_{1/2}^1e(\xi ua-mh/a)da|\ll\min(1,|mh|^{-1/2})$：导数绝对值小于 $\sqrt{|mh|}$ 的一段长 $O(|mh|^{-1/2})$，其余两段用单调一阶导数估计。Plancherel 后对 h 积分即得。此处去掉 $g$ 后才换元，未对 g 求导。

**恢复整数采样。** 取周期 1 的非负核 $D_M$，由 §2 的 Fejér 核平方归一化到积分 1。次数 $<2M$，系数模至多 1，且 $\int\|v\|D_M(v)dv\ll1/M$，由 $D_M(v)\ll M(1+M\|v\|)^{-4}$。在右端插入 $D_M(y/a)$，由 (266) 与原右端差 $O(Q^{-1/4}M^{3/4})$。另一方面固定 $|y|\ge bQ$，置 $s=y/a$，密度变为 $g(y/s) B(y+uy/s)/|s|$。直接用变差乘抖动宽度来估离散点采样一般无效，须先对 y 积分。写 $s=l+v$，$|v|\le1/2$，把每项换成 $v=0$ 的值。固定 l 后再置 $y=la$，$|l|\asymp_b Q$。此时 $a'=la/(l+v)$ 满足 $|a'-a|\ll_b |v|/Q$，在相关的有界 a 区间有
$$\int|g(a')-g(a)|\,da\ll_b |v|\operatorname{Var}(g)/Q,$$
由变差测度和 Fubini。B 的代价 $O_{b,u}(J|v|/Q)$，雅可比 $|l|/|l+v|$ 代价 $O_b(|v|/Q)$。共 $O(Q)$ 个 l，除 Q 后合计 $O_{b,u}((1+J+\operatorname{Var}(g))/(QM))$。取 $1+(J+\operatorname{Var}(g))/Q=o(M)$ 且 $M=o(Q^{1/3})$，即得 (265)。

### 全局数学审计 38（第 186–190 轮）

1. §186 单组的指数和没有声称一致消去，合并后才用短组。§188 高频不能用逐组不同的极大频率；(262) 最终先按项数 Cauchy，再对同一频率的加权平方作分部求和。其导数上界用 $A=o(Q^2)$，总变差代价还用 $Q^2=O(n)$。支撑重合在紧支撑卷积后用，不能用于硬截频率后的函数。
2. §187 的样点 $W-d_{it}$ 只在固定 t 时单射，足以控制有限和；各 t 不需联合单射。(260) 截断不可省略。§189 的 (234) 还要 $n/(KT)=o(1)$ 才能删对角；即使临界整列的谱结论成立，也不能照旧推出选段算子。
3. **反检。** (264) 的支持空缺容许 P 与 y 的任意联合测试，(265) 只处理两项平移乘积。若让 g 随 y 任意变化，可直接乘 $e(-my/a)$ 抹掉 (266) 的振荡。若只控制一个谐波，约 Q 个谐波的绝对和估计为 $O(Q^{1/2})$，不能直接去掉变差条件。
4. **原题。** (263) 仍容许小峰分散到增长条数的弧，短移位均方与周期模型相容。下一步把 (265) 用于 §187 的端点平均，特别核查可在完整步值区间上取平方上界的条件。无外段 (F)、碰撞及严格递增原题两方向均未闭合。

## 191. 第 191 轮：可预测端点的频带越过临界宽度 [条件性推论]

沿 §49 的 (F) 与好尺度，$Q=X/n$。任取移动中心 $\alpha$，令 $1\le J=o(Q^{4/3})$ 且 $JQ^2=o(n)$。设存在固定整数 $d_0\ge1$，对每个固定 H 有 $R_H=o(\sqrt H)$（指 $H\to\infty$）套函数 $z_{jt}:[1/2,1]\to\mathbb C$，$1\le j\le R_H,\ 0\le t<H$，可依赖 n，模至多 1，各自变差 $o_H(Q^{4/3})$，满足
$$\lim_{H\to\infty}\limsup_n\frac1n\sum_{i=0}^{m-d_0H}\min_j\frac1H\sum_{t<H}|e(-\alpha(S_{i+d_0t}-S_i))-z_{jt}(a_{i+1}/n)|=0.\tag{267}$$
则
$$\boxed{\nu_*\{\|\theta-\alpha\|\le J/n\}=o(1),\qquad d\nu_*=X|D_*|^2d\theta.}\tag{268}$$
例如 $Q\asymp n^{1/4}, J=Q^{5/4}$ 可用。若步相位由固定周期的秩类及每类一个变差 $o(Q^{4/3})$ 的步值函数以平均一次误差 $o(1)$ 给出，就有 (267)：固定 H 时把后续各步的函数输入换成首步，每项总代价至多 $O_H(1)$ 倍变差（按秩望远镜），然后按首秩类取乘积。若每 $d_0$ 步的和相位有此性质亦可。没有假定每个有理中心都满足此条件。

**有界测试。** 取实光滑 $0\le\chi\le1$ 在 $[-1,1]$ 恒 1，支撑在 $[-2,2]$。令
$$f(y)=X\int \chi(n\xi/J)D_*(\alpha+\xi)e(ny\xi)d\xi,\quad d\rho=X\chi(n\xi/J)^2|D_*(\alpha+\xi)|^2d\xi.$$
则 $\|f\|_\infty\ll1,\ \|f'\|_\infty\ll J$：由真实差单射和模型傅里叶系数，$X D_*$ 的系数有界，核的各整数平移之和由 $\sum_h (J/n)(1+|ny+h|J/n)^{-2}\ll1$ 控制。$\|f\|_2^2/Q=\rho(\mathbb R)=O(1)$。由 (263) 的局部质量结论（或 §187–188 取弧宽参数 1），任意固定倍 $1/n$ 区间的 $\rho$ 质量一致 $o(1)$。在待估积分的一个因子上把 $D_*$ 换成 C 的代价为 $o(1)$，因 $X\int|C_0|=rp$ 及 $\|D_*\|_\infty=o(1)$。故左端质量至多 $2X^{-1}\Re\sum_{i<j}w_X(W)e(\alpha W) f(W/n)+o(1)$。

**先取平方上界，再填满步值区间。** 删 $W<bX$，代价 $O(b)$。在 §187 的左端平均取位移 $d_0t$，用 (267) 的最优 j，误差至多常数乘该式平均量及 $o_{b,H}(1)$。将 $f((W-S_{i+d_0t}+S_i)/n)$ 换为 $f((l-d_0t)a_{i+1}/n)$，$l$ 为原窗长，由步值单调及 $\sum_i|W(i,l)-la_{i+1}|\ll l^2 n$，归一化代价 $O_H(JQ^2/n)$。去掉公共相位和权，应用 Cauchy；余下平均的平方至多常数乘
$$\frac1{nQ}\sum_{j\le R_H}\sum_{s=\lceil n/2\rceil}^n\sum_{l\in\mathbb Z}\left|H^{-1}\sum_{t<H}z_{jt}(s/n)F((l-d_0t)s/n)\right|^2.$$
这里 $F=f\phi(\cdot/Q)$，$0\le\phi\le1$ 光滑，支撑 $[-4,4]$，在 $[-3,3]$ 为 1；原来 $l\le 2Q$，故无更改。非负后才放大到所有 j、步值 s 和 l，利用严格递增。对每个 l，平方的变差 $O_H(1+QJ+\sum_t\operatorname{Var}z_{jt})=o_H(n)$，且只有 $O_H(Q)$ 项，故可按 $s/n$ 积分。

展开平方、平移整数 l 后逐项用 (265)，$u=d_0(t-t')$，$g=z_{jt}\overline{z_{jt'}}$，两个测试为 F 和其共轭（除固定常数）。重新拼合后每套所得为
$$Q^{-1}\int_{1/2}^1\int_{\mathbb R}\left|H^{-1}\sum_{t<H}z_{jt}(a)F(y-d_0ta)\right|^2dy\,da/a+o_{b,H}(1).$$
在这个有限和里可把截断提出为 $\phi(y/Q)$，因有界且位移固定，误差 $O_H(1/Q)$。去掉外部截断作上界，Plancherel 后正是 §187 的矩阵检验，步变量为 $nd_0a$。两频差 $|s|\ge1/n$ 时 $\int_{1/2}^1D_H(nd_0as)da\ll1/H$ 由周期性；更小时用 $\rho$ 的局部质量。故每套上极限 $O(H^{-1/2})$，常数与 j,H 无关。总上界 $O(R_H/\sqrt H)$ 趋零，(267) 的代价亦消失；最后令 b 下降即得 (268)。

**缺口。** 对任意相位向量作固定精度网格需要随 H 指数增长的套数，不能使 $R_H/\sqrt H$ 消失。当前还不能把 (268) 推到所有移动中心，也不能把它直接代入 (234) 的选段论证。

## 192. 第 192 轮：任意中心的必要条件，局部前缀原子必须分散 [条件性推论]

保留 §191 的 (F)、好尺度、J 范围，**去掉 (267)**。若沿子列 $\nu_*\{\|\theta-\alpha\|\le J/n\}\ge c>0$，则存在常数 $\delta,c'>0$ 仅依赖 c 及固定参数，使对每个充分大的固定 H，能选至少 $c'n$ 个起点 i，每个标一频率 $\beta_i\in\mathbb T$，满足
$$\boxed{\left|H^{-1}\sum_{t<H}e(-\alpha(S_{i+t}-S_i)-t\beta_i)\right|\ge\delta.}\tag{269}$$
而对任意预先指定的步值区间划分 $\mathcal P$，$|\mathcal P|=o_H(Q^{4/3})$，及各 P 任意自选一个长 w 的圆弧 $I_P$，有
$$\boxed{n^{-1}\#\{i\text{ 被选}:\beta_i\in I_{P(i)}\}\ll_c w+1/H+o_{n\to\infty;H}(1).}\tag{270}$$
其中 $a_{i+1}/n\in P(i)$。实际上允许每段自选 k 个总长 w 的弧，右边换成 $O_c(w+k/H)+o_{n;H,k}(1)$。此处 (269) 是长度 H 的局部傅里叶系数，未对固定 n 断言无限序列的谱有原子。

**整数长度的谱测度。** 用 §191 的 f。记
$$d\pi_a(\beta)=Q^{-1}\left|\sum_{l\in\mathbb Z}f(la)e(l\beta)\right|^2d\beta,\qquad 1/2\le a\le1.$$
由光滑核，$|y|\ge 2Q$ 时 $|f(y)|+J^{-1}|f'(y)|\ll_N QJ(1+J|y|)^{-N}$（系数只在 $|h|\le X$），故可用 §191 的 F 截断，任意固定次幂精度，且 $\pi_a(\mathbb T)\ll1$ 一致。对每个固定整数 $h\ne0$，
$$\sum_{P\in\mathcal P}\left|\frac1n\sum_{s/n\in P}\widehat\pi_{s/n}(h)\right|=o(1),\tag{271}$$
这里 s 遍历**所有** $[n/2,n]$ 的整数。按每段选相位令求和同向，形成 $g$，变差 $O(|\mathcal P|)$。展开 $\widehat\pi_a(h)$，由 §191 的黎曼误差、(265) 后，主项至多
$$\int_{1/2}^1\left|\int e(hna\xi)d\rho(\xi)\right|da/a+o(1)=o(1).$$
确实平方平均的核为 $O(\min(1,1/(n|\xi-\xi'|)))$，对距 $\le A/n$ 用局部质量消失，外部 $O(1/A)$。这一步给每个非零固定 h 真正的消失，§191 只用了平方迹上界。

**共同命中。** 取 $Z_i(\beta)=H^{-1}\sum_{t<H} e(-\alpha(S_{i+t}-S_i)-t\beta)$。在 §191 取 $d_0=1$，用真实相位，先不补齐步值。对全部 l 作 Parseval（若采用上面的正号定义 $\pi$，平移 $l-t$ 产生正号，故下式用 $-\beta$），得
$$n^{-1}\sum_{i\le m-H}\int |Z_i(-\beta)|^2d\pi_{a_{i+1}/n}(\beta)\gg_c1.$$
这里先固定足够小的 b，界对每个固定 H 的充分大 n 成立。因质量有界，有 $\gg_c n$ 个 i 的积分 $\gg_c1$。故在 $|Z_i(-\beta)|\ge\delta$ 上 $\pi$ 质量 $\gg_c1$。$\int|Z_i|^2=1/H$ 且导数 $O(H)$，将圆周切成 $N=\lceil C_cH\rceil$ 个等格，达标格内模至少 $\delta/2$，故仅 $O_c(1)$ 格。必有一格 $B_i$ 质量 $\gg_c1$，在其中取达标点的负数为 $\beta_i$。

**计费。** 对固定 N 的每一格 B，用连续上包络再用三角多项式从上逼近，使积分至多 $2/N$。由 (271)，在全步值格点上，任意各 P 自选的格族 $\mathcal B_P$ 满足
$$\frac1n\sum_P\sum_{s/n\in P}\sum_{B\in\mathcal B_P}\pi_{s/n}(B)\ll\max_P |\mathcal B_P|/N+o_{n;H}(1).$$
误差可在固定 N 格上相加；常数项用总质量界。取与所选负弧相交的格，每段至多 $Nw+2k$ 个。按真实步值单射及每个 $B_i$ 质量下界，得 (270)。例如若除 $o(n)$ 个起点外，局部达标频率都能按每段 $o(H)$ 个长 $O(1/H)$ 的弧覆盖，则 (268) 成立，无需逐项预测端点相位。此证没有把 l 的任意不同子集混用。

## 193. 第 193 轮：窗长量级的共同频率和两种步值分辨率 [条件性必要条件]

取 §192 假设。存在仅依赖 c 和固定参数的 $\epsilon,\delta>0$，使 **$H=\lfloor\epsilon Q\rfloor$** 的 (269) 对至少 $\delta n$ 个起点成立，且可要求
$$\boxed{\left|Q^{-1}\sum_l f(l a_{i+1}/n)e(-l\beta_i)\right|\ge\delta.}\tag{272}$$
对 $|\mathcal P|=o(Q^{4/3})$，每段任选固定 k 个总长 w 的弧，所选频率落在相应弧内的起点数除 n 至多 $O_c(w)+o_k(1)$。但若切成宽 $\gamma/(QJ)$ 的步值格，$\gamma>0$ 充分小，则每格内的全部 $\beta_i$ 可以用 $O_c(1)$ 个长 $1/Q$ 的弧覆盖。

**增长的 H。** §191 的移端代价可直接计：在 $bX\le W\le X$，位移 $t\le\epsilon Q<bQ/2$ 保正，首端至多 $O(tQ)$ 窗、值域两端至多 $O(tn+1)$ 窗，三角权差 $\le t/Q$，末 H 个起点亦至多 $O(HQ)$ 窗。用 $\|f\|_\infty\ll1$ 总代价 $O(\epsilon+Q/n)$。整数长度替换同时比较 $W(i,l)$ 和 $W(i,t)$ 与首步倍数，按 i 求和的误差上界 $(l^2+t^2)n$，故每个 t 归一化代价 $O(JQ^2/n)$ 一致，未乘 H。仍得 §192 的积分下界。取 $b,\epsilon$ 依次充分小且固定。

取 §192 的达标格，$\pi$ 质量 $\gg_c1$，格长 $O_c(1/Q)$，全格上 $|Z_i(-\beta)|\ge\delta$。由 $\pi$ 的密度公式，格内有一点使归一化和模 $\gg_c1$，取其负数即给 (272)。粗划分的结论先用**固定**的 $N_0$ 等格；每个细达标格与指定负弧相交时，全格落入把负弧扩大 $O_c(1/Q)$ 后所触的粗格。按 (271) 计费得 $O_c(w+k/N_0)+o_{k,N_0}(1)$，再令 $N_0$ 增大。没有把 (271) 用在 $h\asymp Q$。

**细划分。** 记 (272) 左端模内的函数为 $A(a,\beta)$。由 f 的衰减及导数界，$|\partial_a A|\ll QJ,\ |\partial_\beta A|\ll Q$。故细步值格内每个被选频率在格代表上仍有模 $\ge\delta/2$。而 $\int|A(a,\beta)|^2d\beta\ll1/Q$，据导数界，每个这样的点附近宽 $\gg_c1/Q$ 的区间有模 $\ge\delta/4$。取不交子族并扩大三倍即得覆盖。粗细两结论只在 $QJ=o(Q^{4/3})$ 时直接矛盾，弱于 (259)。在 $J\asymp Q$ 时两个分辨率相差 $Q^{2/3}$ 以上，必须另证中间尺度的约束。

## 194. 第 194 轮：严格递增的换频对照 [松弛构造、有明确碰撞]

取 $Q=4^j\ge16, n=Q^4,X=nQ,J=Q,r=\sqrt Q$，$m=n/4-4$，$A=n/2+2$。构造 $a_s=A+2s+b_s$，$b_s\in\{0,1\}$，故严格递增且都在 $[n/2,n]$。前 $n/8$ 项取 $b_s=0$。从秩 $n/8$ 起把前缀按 $Q^2$ 点一块分组，最后不完整块可略。第 k 块（从 0 数）置 $\beta_k=(k\bmod r)/r$，要求块内第 t 个前缀的 $(-1)^{S_i}$ 等于 $\operatorname{sgn}\cos(2\pi t\beta_k)$，零时取正。第一点取正，后续按是否换号取 $b_s$，总可实现。

对所有向右 Q 点留在块内的起点（$\gg n$ 个），(269) 在 $\alpha=1/2,H=Q$、所标 $\beta_k$ 处左端至少 $1/2$。确实乘一个单位复数后取实部，得连续 Q 点的 $|\cos|$ 平均，至少是 $\cos^2$ 平均；因 $r\mid Q$，后者等于 $1/2$ 或 1。每个完整 r 块周期中各频率起点数完全一致。步值段切出连续秩段，任意 $o(Q^{4/3})$ 段的总端部损失至多 $o(Q^{4/3})\cdot O(rQ^2)=o(n)$。所以各段自选固定 k 个总宽 w 的弧，命中比例至多 $w+O(k/r)+o(1)$。另一方面，步值宽 $\gamma/Q^2$ 的段至多交 $O_\gamma(1)$ 块。故 §193 的强前缀频率、粗段分散和细段集中可以同时成立。

**限制及纠错。** 此例没有构造满足 (272) 的同一个 f，且前段已经碰撞：取 $i=(A+8)/6$ 为整数，$i+3<n/8$，有 $S_4=4A+20=S_{i+3}-S_i=3A+6i+12$。初稿误取 $6i=A+12$，被 Python 直接求和推翻，已相应改正 A 的同余。`switching_phases` 对 $Q=16,64,256$ 核对每周期全部起点，输出 `(964,0.5,5463),(32264,0.515388,1398103),(1044496,0.515388,357913943)`（起点数、最小模、碰撞起点）。这只排除了单凭步相位取有限个值和上述分辨率信息推出矛盾的论法。下一步保留 (272)，检验能否同时筛增长分母。

## 195. 第 195 轮：增长分母的共同频率筛 [条件性必要条件]

沿用 §193 假设及同一批选择。把归一化步值区间任意切成至多 $Q^{1/100}$ 段 P，每段自选正整数 $r_P$，$\max_P r_P=o(Q)$，每段自选固定 k 个总长至多 w 的圆弧的并 $U_P$。则
$$\boxed{n^{-1}\#\{i\text{ 被选}: r_{P(i)}\beta_i\bmod1\in U_{P(i)}\}\ll_c w+o_k(1).}\tag{273}$$
特别地，§194 整个换频网格不能同时匹配 (272) 及 §193 的达标格质量：取一段、$r_P=\sqrt Q$，任意窄固定弧包含 0 即矛盾。这里不从 (269) 单独推断所标频率唯一。

**增长滞后。** 实际证明对 $1\le|h_P|\le o(Q)$ 有
$$\sum_P\left|n^{-1}\sum_{s/n\in P}\widehat\pi_{s/n}(h_P)\right|=o(1).\tag{274}$$
先把步值格点平均换成积分。由 §191–192，截去 $|l|>8Q$ 一致代价 $o(1)$，余下关于 a 的导数 $O(QJ)$，即使按段取不同滞后及相位，总代价仍只有 $O((QJ+|\mathcal P|)/n)$。以下对每段积分 $Q^{-1}\sum_l f(la)\overline{f((l+h_P)a)}$，这是 $\widehat\pi_a(h_P)$ 的共轭，不改变段和的模。删去 $|l|<bQ$ 合计 $O(b)$，其余 $l,l+h_P$ 同号，且模同阶于 Q。固定 b 后令 n 增大。

**去掉低加性频率。** 在 f 的积分里再乘 $1-\chi(n\xi/Q^{0.99})$，所得记为 $f_1$。由 (259)、(263) 及 Plancherel，$\|f-f_1\|_2^2/Q=o(1)$；上确界仍有界（减去光滑低通卷积）。对每一项用 Cauchy，合计可把 f 换成 $f_1$：任意函数 V 满足
$$Q^{-1}\int_{1/2}^1\sum_{bQ/2\le |l|\le10Q}|V(la)|^2da\ll_b\|V\|_2^2/Q,$$
而每个 a 只对应一个 P，第二因子能按整数平移重排到同一全范围。故没有把无速度的局部质量误差乘以段数。

**对数相关。** 每个符号分别令 $G(z)=\varphi(z)f_1(\pm Qe^z)$，其中光滑紧支撑的 $\varphi$ 在 $b/4\le e^z\le10$ 恒为 1。对数频率 $\xi$ 采用相位 $\exp(i\xi z)$。$\|G\|_2\ll_b1$，且 $|\xi|\notin[Q^{1.94},Q^{2.4}]$ 的二范数尾小于 Q 的任意固定负幂。确实 f 的加性频率 $\zeta=n\theta$ 截在 $Q^{0.99}\le |\zeta|\le 2J$（这里 $\theta$ 是相对中心的频差），总绝对质量 $O(QJ)$。外频时 $\pm 2\pi Q\zeta e^z-\xi$ 的模 $\gg_b Q|\zeta|+|\xi|$，重复分部积分即得此尾。

记 $L_l=\log(|l|/Q)$。改用 $z=\log a+L_l$，每项积分化为
$$\int e^{z-L_l}1_{z-L_l\in\log P}G(z)\overline{G(z+L_{l+h_P}-L_l)}dz.$$
把 l 按同号切成 $O(Q^{0.02})$ 个连续组，每组长至多 $Q^{0.98}$。在第一因子的权和指示中把 $L_l$ 冻结为该组首值，**不**改变第二个 G 的平移。每组每项每段的一次误差 $O_b(Q^{-0.02})$，用有界性和区间对称差，除 Q 后总误差 $O_b(Q^{-0.01})$。冻结后的第一因子二范数 $O_b(1)$，在第二因子上作 Plancherel，只需各组的归一化乘子在上述频带内均为 $O_b(Q^{-0.04})$，因为组段总数 $O(Q^{0.03})$。

**差分复算。** 在任意组内，$\Phi(l)=\xi\log|(l+h_P)/l|$ 的三阶导数模 $\asymp_b R/Q^3$，符号固定，$R=|\xi h_P|/Q\in[Q^{0.94},Q^{2.4}]$。对长至多 $O(Q)$ 的该组和用 van der Corput 一次差分，参数 $D=\lfloor Q^{1/4}\rfloor$。每个正差 $d<D$ 后的二阶导数模 $\asymp_b dR/Q^3$，二阶导数估计给除 Q 后的部分和 $\ll_b\sqrt{dR/Q^3}+\sqrt{Q/(dR)}$。因此
$$\left|Q^{-1}\sum_{l\text{ 在组内}}\exp(i\Phi(l))\right|^2\ll_b D^{-1}+\sqrt{DR/Q^3}+\sqrt{Q/(DR)}\ll_b Q^{-0.095}.$$
短末组可补零差分。取平方根足够。先令 n 增大再令 b 下降即得 (274)。最后将 §193 的固定粗格上包络用在映射 $\beta\mapsto r_P\beta$ 之后；每个非零固定阶 j 对应 $h_P=jr_P$，且原达标格映后直径 $O_c(\max r_P/Q)=o(1)$，故 (273) 成立。

### 全局数学审计 39（第 191–195 轮）

1. **正负号与限次。** §191 的对偶因子 f 使用正号，另一因子 C 也以正差正号展开。§192 的卷积平移使 $Z_i$ 取负自变量，标记再变号，故 (269) 与 (272) 同用 $-t\beta_i,-l\beta_i$。§193 取增长的 H 时不使用 (265) 的固定 u 估计，§195 显式另证增长滞后。$Q^2=O(n)$ 由 $JQ^2=o(n)$ 保证。
2. **振荡与误差。** (265) 中先按 a 平方才能分离两组平移乘积；(274) 则先减低频后逐组冻结。两项变换不同，前者段数容许 $o(Q^{4/3})$，后者只给 $Q^{1/100}$。删低频没有假定幂次衰减；对高频取 $D=Q^{1/4}$ 时最坏两项指数分别为 $-0.175,-0.095$，乘组段数后仍趋零。
3. **主动反检。** §194 的碰撞排除其作为原题反例。该例的指定标记被 (273) 筛掉，但分母为 Q 本身的完整等距网格仍可满足 (273)：固定倍频 $jr_P$ 最终不是 Q 的倍数，完整网格的相应傅里叶系数为零。也可用连续分布。尚未从 (269)、(272) 排除所有非消失余谱带。
4. **主问题。** 本组结果条件于 (F)，检验的是单弧，仍未达到 §26 的 $J\asymp T^2$，更未排除无外段 (F)。下一步在同一 f 的不同 a 上比较 (272) 的大值，特别是使两采样列有共同整数子列的有理比；不得假定一个频率的命中能逐项传到子列。仍需独立的从对角质量到碰撞的论证。

**反检补充。** §194 的块内序列甚至对任意满足 (269) 的标记有 $\|r\beta_i\|\ll_\delta r/H$。把长 H 的相位和乘 $1-e(-r\beta_i)$，由 r 周期只剩首尾至多 $2r$ 项。跨块起点 $O(Q^2H)=o(n)$，前段恒定，尾段可取恒定。因此 $H\asymp Q$ 时换标记也无法满足 (273)。一般地，若除 $o(n)$ 个起点外，§193 的长度 H 前缀相位与其 $r_{P(i)}$ 移位的平均一次距离是 $o(1)$（仅比较重叠项），同一相减法也迫使 (268)，不用 (267)。此处要求 $r_P=o(Q)$ 且至多 $Q^{1/100}$ 段。

**复核记录（§186–195）。** `python3 -B -W error experiments/erdos357/shift_energy_check.py` 全套通过。`block_phases` 342 次组内平方及分部求和，`sampled_harmonics` 256 组核、相位差与伸缩恒等式；`common_frequency` 对 $(64,5),(128,7),(256,9)$ 得 `(50,162,951),(74,242,2147),(116,382,4735)`（复卷积 Parseval、带符号滞后系数、移端误差），另见 §194。均为有限检验，不验证渐近界。

`lake env lean experiments/erdos357/ShiftEnergy.lean`，Lean 4.33.0（`d8b18978322de05a8f3dba51ef03cf5461676c17`）无警告通过，逐名比对 `exit 0 theorems 172 requests 172 reports 172`。六条新增 `groupedSquare, shiftedWindowError, integerJitter, harmonicPair, spectralCharge, keepFrequency` 的 `#print axioms` 各为 `[propext, Classical.choice, Quot.sound]`，全部 172 条的公理并集也只有这三项。只覆盖分组平方和、窗位移、伸缩、相位差、计数和阈值传递的有限步骤；(258)–(274) 的完整分析论证及 `Erdos357.erdos_357.parts.i` 未形式化。

## 196. 第 196 轮：同一标记在素数倍子列上的相位保留 [有限不等式、条件性推论]

对 §193 的 $A(a,\beta)=Q^{-1}\sum_l f(la)e(-l\beta)$，把 a 的定义域扩至 $[1/2,\infty)$。固定 $a\in[1/2,1]$ 和 $\beta$。对任意两两互素的整数集合 $\mathcal D\subset[2,\sqrt Q]$，有
$$\boxed{\sum_{d\in\mathcal D}\frac{|d A(da,d\beta)-A(a,\beta)|^2}{d-1}\ll1.}\tag{275}$$
同一式把 A 换成 §192 的 $Z_i(\beta)$、$d A(da,d\beta)$ 换成 $H^{-1}d\sum_{0\le t<H,d\mid t}e(-\alpha(S_{i+t}-S_i)-t\beta)$ 也成立，要求 $H\asymp Q$。因此对每个 (269)、(272) 的共同命中，除了倒数和 $O_c(1)$ 的素数外，全部 $p\le\sqrt Q$ 在**两边**同时保留模至少 $\delta/2$（用各自乘 p 的归一化），甚至复数值各自改变至多 $\delta/2$。

**证明。** $d A(da,d\beta)=\sum_{j=0}^{d-1} A(a,\beta+j/d)$ 由单位根正交，前缀同理。除去 $j=0$ 后的点在所有分母间互异，圆周间距至少 $1/Q$，因为分母互素且乘积至多 Q。同一分母内亦成立。对固定 a，$\int|A|^2\ll1/Q$，$\int|\partial_\beta A|^2\ll Q$，由 f 的有界性、尾界和 Parseval；$Z_i$ 由 $H\asymp Q$ 有同样估计。在各点的长 $1/Q$ 不交区间上用 §71 的一维上确界估计，得所有非零平移样值模平方和 $O(1)$。分母内 Cauchy 即 (275)，两侧坏集取并即推论。对任意固定 d 不能直接说保留，例如纯序列 $1-e(t/d)$ 在所有 d 倍数上恒为零，而全长度均值趋于 1。

**局限。** 例外可随起点改变。$A(pa,p\beta)$ 只保留 $\gg1/p$，不能把 $p\to\infty$ 时的下界当成常数；在 $a$ 与 $a'=pa/q$ 的比较中还需控制 q 个可能的相位平移。下一步从许多共同子列的复相位比较中寻找可累加的约束。

## 197. 第 197 轮：同一采样步值迫使多起点频率同步 [条件性必要条件]

仍在 §193。固定足够小的 $\gamma=\gamma(c)>0$，将所选的 $a_{i+1}/n$ 向右扩为长 $1/n$ 的半开格（端点 1 对应的起点可删），组成 $E\subset[1/2,1]$，格内标记 $\beta(a)=\beta_i$。则 $|E|\gg_c1$，且在 E 上 $|A(a,\beta(a))|\ge\delta/2$，由 $QJ/n=o(1)$。对任一足够大的固定 C，有一常数 $0<\eta<1/2$（可依赖 c,C），以及二进 R 满足 $Q^\eta\le R\le\sqrt Q/2$。令 $\mathcal P_R$ 是 $[R,2R)$ 内的素数，$N=|\mathcal P_R|$。则有
$$\boxed{\sum_{p\ne q\in\mathcal P_R}|\{a\in E:pa/q\in E,\ \|p\beta(a)-q\beta(pa/q)\|\le C R/Q\}|\gg_c N^2.}\tag{276}$$
甚至有长测度 $\gg_c R$ 的 s，每个这样的 s 至少有 $\gg_c N$ 个 p 满足 $s/p\in E$，所有 $p\beta(s/p)$ 在同一条长 $CR/Q$ 的弧内，并且 §196 两个素数倍子列均保留。此处 $\gamma$ 可用来选取该弧宽度的常数，下述证明只需固定 $C\ge1$。

**选素数区间。** 对每个 a 以所在格的原起点检验 §196 两个保留条件，失败的素数倒数和一致 $O_c(1)$。用素数倒数和公式 $\sum_{p\le x}1/p=\log\log x+B+o(1)$（Mertens 的经典定理；这里只引用此标准结果），先取固定 $\eta$ 足够小，使 $[2Q^\eta,\sqrt Q/2]$ 上的倒数和超过统一上界的 4 倍。积分后按完整二进区间平均，可取某个 R 使成功对 $(a,p)$ 的 $da$ 乘计数测度至少 $|E|N/4$；按素数定理 $N\asymp R/\log R$（仅需 $N\to\infty$，亦可由 Chebyshev 型二进素数下界）。

**同一 s 的容量。** 成功对有 $|p A(pa,p\beta(a))|\ge\delta/3$：从原步值移到格内时，$p A(pa,\cdot)$ 关于 a 的导数 $O(QJ)$，因为有效 l 只有 $O(Q/p)$，尾由 §192。置 $s=pa$，故
$$\int_{R/2}^{2R}\#\{p:(s/p,p)\text{ 成功}\}\,ds\gg_c RN.$$
被积函数至多 N，故在测度 $\gg_c R$ 的 s 上有 $\gg_c N$ 个 p。此时对 $T_s(\theta)=R A(s,\theta)$，
$$\|T_s'\|_\infty\ll Q/R,\qquad\int |T_s|^2\ll R/Q,$$
来自有界性和 $|l|\gg Q/R$ 后的快速衰减。所有成功的 $p\beta(s/p)$ 均有 $|T_s|\ge\delta/6$，故由 §193 的区间计费只需 $O_c(1)$ 条长 $R/Q$ 的弧覆盖。取一条最满的即得加强结论。逐 s 计有序对，删对角 $O(RN)$，再按 $ds=p\,da$ 即得 (276)。关键是放大步值时有效样本数也降到 $Q/R$，故模平方积分与强峰宽度同阶。

**限制。** (276) 的两个步值与两个频率同步缩放；(273) 是一端单独的分布界。单点均匀分布不排除这种耦合，需要再查不同素数比之间的相容性。

## 198. 第 198 轮：重选小素数区间与相位刚性的门槛

五路独立工作、基线与会话见[并行索引](parallel/r198/INDEX.md)。沿 §193、196–197，仍先取好尺度与 (F)，$J=o(Q^{4/3}),\ JQ^2=o(n)$，反设某个移动中心半径 $J/n$ 的余谱质量 $\ge c>0$。本节 $f$ 是对偶测试，原题最大长度仍写作 $f(n)$。

**[已有自然语言证明] [条件性结论]** 对每个固定 $0<\tau\le1/2$，存在 $0<\eta<\tau$，使至少 $\gg_{c,\tau}\log Q$ 个二进 $Q^\eta\le R\le Q^\tau/2$ 满足 (276) 及同 s 加强版，可共用 E 和标记。见 [E 的逐项重推](parallel/r198/E/report.md)。这允许在 $\tau=1/4$ 重选，使 $R^3/Q=o(1)$，不能把原有一个大 R 直接截短。

补足细节：同一标记两边分别以 $\delta/4$ 为 §196 复误差成功阈值，失败素数倒数和至多 $B_0=16(K_A+K_Z)/\delta^2$，其中两个 K 是 (275) 的上界。按 $p^2\partial_1 A(pa,p\beta)=O(QJ)$，格内两个 A 值（子列值已乘 p）各移动至多 $\delta/16$，故子列模至少 $11\delta/16$，相对格内原值的复误差至多 $3\delta/8$。前缀端始终指真实起点。取 $\log(\tau/\eta)>4B_0+2$。上述各二进格的总素数倒数和 $W>4B_0+1$，成功积分权超过 $3|E|W/4$。成功未加权积分 $\le |E|N/4$ 的格，成功权至多格权的 $|E|/2$ 倍，故其余格总权至少 $W/2$，每格权 $O(1/(\eta\log Q))$。逐格按 §197 计费，等弧分格、平手取最小编号保证可测，删对角后得到所述结论。

**[已发现反例，松弛条件]** 单靠同步和两种粗分散不能限制斜率：$\beta(a)=Q^{4/3}a$ 模 1 时全部可用比值精确同步，M 段自选倍数和总宽 w 的弧并，命中测度至多 $w/2+O(M/Q^{4/3})$。这没有 §193 的细格容量或同一 f。含阶梯格的版本和仅可测情形的反检见 [A §3](parallel/r198/A/report.md)。反之，固定正测度上若 $\|\beta(a)-Ta-b(a)/r\|\le u$，则 $r=O(1),u=o(1),|T|=o(Q^{4/3})$ 已足以矛盾：取 $1+|T|=o(M), M=o(Q^{4/3})$ 的等分，逐段 r 条总宽 $O(r(u+|T|/M))$ 的弧，跨格损失 $O(M/n)$。若只用 (273)，$r=o(Q)$ 时直接要求 $ru+r|T|/Q^{1/100}=o(1)$。另见[主会话调制论证](parallel/r198/main.md)，审计采用下一节的直接对数平均。

## 199. 第 199 轮：倒数坐标上的素数提升与连续强峰排除 [已有自然语言证明]

**刚性引理。** 给定常数 $B,C,A_0\ge1,\lambda>0,0<\eta<1/4$。设 $E\subset[1/2,1]$ 和 $\beta:E\to\mathbb T$ 可测，$Q\to\infty$，整数 $Q\le M_0\le Q^{A_0}$。在 $x=1/a$ 的每个标准 $1/M_0$ 格内全部标记可由至多 B 条长 $B/Q$ 的弧覆盖。若有 $Q^\eta\le R\le Q^{1/4}$ 满足 (276) 左端 $\ge\lambda N^2$，则有 $E'\subset E$ 可测、实数 T、正整数 r 及剩余类 $b(a)$，满足
$$\boxed{|E'|\gg1,\quad |T|\ll M_0/Q,\quad r\ll1,\quad \|\beta(a)-Ta-b(a)/r\|\ll Q^{-1}\quad(a\in E').}\tag{277}$$
常数只依赖固定数据。完整论证见 [A §§1.1–1.3](parallel/r198/A/report.md) 与 [E 交叉审查及补证](parallel/r198/E/review.md)。思路源自 [Walsh 引理 2.4、命题 3.7、§4](https://arxiv.org/html/2102.05564v1)，这里重做连续测度到有限配置、重数、误差与末端回代。

1. 每个底格按弧切可测类，删去 a 测度小于 $\lambda/(24BM_0)$ 者。双端损失至多 $3\lambda/24$ 倍 $N^2$。对 $a'=pa/q$，$qx=px'$，按 $z=qx/R$ 的 $1/M_0$ 格计数；单格单对的测度至多 $1/M_0$。在 $\gg M_0$ 个格中各有 $\gg N^2$ 对。给 q 的候选是 x 所在的类，给 p 的是 $x'$ 的类。每素数候选 $O_B(1)$，逐素数独立均匀抽一个，再固定达到期望的选择，仍有 $\gg N^2$ 条边满足 $\|p\alpha_q-q\alpha_p\|<\epsilon_1=O(R/Q)$。
2. 在这个不含自环的稠密图中，存在两个异点有 $\gg N$ 个共同邻居。每条边选两端的根 $p v_p=\alpha_p,q v_q=\alpha_q$，相距至多 $\epsilon_1/(pq)$，由互素性。四环每顶点两根差是该素数分母的有理数，带方向和距整数至多 $4\epsilon_1/R^2<(2R)^{-4}$，只能为整数；逐分母约化，所有根差为零模 1。用任意两共同邻居闭环，取第一点的共同根作为新标记。所得下边 $y\xrightarrow{p}v$ 在第 j 层满足
$$|y-(p/R)x_v|\le L_j/M_0,\qquad \|p\alpha_y-\alpha_v\|\le F_j/(QR^{j-1}).$$
每层有 $\gg_j M_0$ 个点，每点有 $\gg_j N$ 个不同素数下边，每素数至多一边。归纳时按共同底点 Cauchy 得 $\gg_j M_0N^2$ 个边对，同素数仅 $O_j(M_0N)$。对 $y_1\xrightarrow{p_1}v,y_2\xrightarrow{p_2}v$，下一层按 $p_2 y_1/R\approx p_1 y_2/R$ 取格，交叉相位为 $p_1\alpha_{y_1}\approx p_2\alpha_{y_2}$。每格每对至多 $O_j(1)$ 种见证，故可再抽选、再提升；可取 $L_{j+1}=4L_j+1,F_{j+1}=6F_j$。上层的误差门槛仍满足四环条件。
3. 取固定 $k=\lceil(A_0+1)/\eta\rceil+2$，$P=R^k$，从一个顶点 z 下行。每个有序元组至多给一条路径，乘积 m 至多有 $k!$ 种排列。全局每乘积只留一次，分给底点 v，得 $\gg N^k$ 个乘积，且 $|m x_v/P-z|\ll1/M_0,\ \|m\alpha_z-\alpha_v\|\ll1/Q$。同底有序乘积对数 $\gg N^{2k}/M_0$。固定最大一类中的一个乘积，其差 h 在 $[-D,D]$ 内有 $\gg D/(\log R)^k$ 个，$D\asymp P/M_0$ 为覆盖一切同底差的整数。取既约 $b/r, r\le10D,\alpha_z=b/r+\theta, |\theta|\le1/(10rD)$。因 $\|h\alpha_z\|\ll1/Q$，差只在 $O(1+r/Q)$ 个模 r 类中，故 $r\ll(\log R)^k$。此时每个同底差都有 $r\|hb/r\|\le O(r/Q)+1/10<1$，故 $r\mid h$ 且 $|h\theta|\ll1/Q$。
4. 使用 [MRT 引理 2.6](https://arxiv.org/html/1812.01224v1) 的局部范围：$3\le W\le R^{k-1},1\le u\le(\log R)^{2k}$ 时，差至多 $C_*P/W$ 且同余模 u 的有序 k 素数元组对数
$$\ll_{k,C_*}\frac{N^{2k}}{W}\left(\frac1{\varphi(u)}+\frac1{\log W}\right).$$
[E §二](parallel/r198/E/review.md) 用非负筛权放宽每侧一个素数、紧支撑傅里叶核限 $|t|\le W$，给出所用范围的独立证明；无需对无界实 t 作素数和消去。先用 $(W,u)=(M_0,r)$ 得 $\varphi(r)=O(1)$，故 $r=O(1)$；用 $(M_0,1)$ 及 Cauchy 得 $\gg M_0$ 个非空底点。再取 $(A M_0,1)$，固定 $C_*$ 不动，选足够大的固定 A 后取 Q 大，得一对同底差 $|h|\gg P/M_0$。故 $|\theta|\ll M_0/(QP)$。取 $T=Pz\theta$ 回代每个非空底点，$m\theta=T/x_v+O(1/Q)$；换回真实格付 $O(|T|/M_0+B/Q)$，每类测度已有下界，证得 (277)。

**原参数验收 [条件性结论]。** §193 取 $M_0=\lceil K_0QJ\rceil$，$K_0$ 固定充分大，倒数格在 a 轴长不超过 $1/M_0$。细格容量给 (277) 第一输入，§198 给第二输入。于是 $|T|\ll J=o(Q^{4/3})$，正测度、有界 r、误差 $O(1/Q)$ 全达到 §198 的粗分散矛盾门槛。由此在 (F) 下排除了 §§191–197 指定的非消失单弧。**下节独立放宽 J**，不用粗段估计。

## 200. 第 200 轮：多项式尺度上的小峰单弧、复权连续列与全局数学审计 40

### 小峰单弧 [已有自然语言证明，无需 (F)]

取任意合法段 $n/2\le a_1<\dots<a_m\le n$。沿 $n\to\infty$，X 为二进整数，$Q=X/n\ge n^{\epsilon_0}$，$\epsilon_0>0$ 固定。对每列 $1\le J,\ JQ^2=o(n)$ 和 $\eta_n\to0^+$，有
$$\boxed{\sup_\alpha X\int_{\|\theta-\alpha\|\le J/n,\ |C_X|\le\eta_n}|C_X|^2\,d\theta=o(1).}\tag{278}$$
没有好尺度下降或峰极限假设。与 (259) 比，去掉了 $J=o(Q)$，保留 Q 的固定幂下界及 $JQ^2=o(n)$。原始推导及分项复核：[主会话](parallel/r198/main.md)、[A 的移端恒等式](parallel/r198/A/review.md)、[D 的独立审稿](parallel/r198/D/review.md)。

**大峰一次预算。** 对每个固定 $u>0$，
$$\limsup_n X\int_{|C_X|>u}|C_X|\le1.\tag{279}$$
先对任意有限个两两 $X\|\alpha_i-\alpha_j\|\to\infty$ 的中心用[混合矩 §7](mixed_spectrum.md)的有限目标论证得 $\limsup\sum E_X(\alpha_i)\le1$。具体地，在实现上极限的子列上令各整数向量 v 的 $X\|v\cdot\alpha\|$ 取扩展极限；以极限有限的关系为子群取商 $\Gamma$。慢降二进尺度到 $Y=X/2^{b_n}$，$b_n\to\infty,Y/n\to\infty$，使无穷极限仍无穷、有界者变零。半窗单调性 $E_Y\ge E_X$。再抽极限，$C_Y(v\cdot\alpha)$ 给商群上的非负函数 c，同类一致由 $\|C_Y'\|_\infty=O(Y)$。有限非空 $B\subset\Gamma$ 选代表，以 $I(h)\le1$ 比较 $Y^{-1}w_Y(h)|\sum_{v\in B}e(hv\cdot\alpha)|^2$ 的加权和，右边异类 Fejér 交项趋零，故 $\sum_g c(g)|B\cap(B+g)|/|B|\le1$。取有限扭部乘自由部分大方盒，保留有限目标即得所需界。这里允许中心为有理数。

沿 (279) 左端实现上极限的子列，$C_X\ge-d$ 且 $d=(m+1)/X\to0$，超阈值点最终为正。逐次选与此前中心在 X 尺度分离的新点，至多 $1/u$ 个，因而再取子列后超阈值集被有限条固定半径 $A/X$ 的弧覆盖，否则最远点可再抽出。此时重新取**固定**大二进 L，$Y=X/L$；每弧内 $LF_Y\ge X(1-O(A^2/L^2))$，全圆 $E_X,F_Y\ge0$。逐中心
$$L(F_Y*E_X)(\alpha_i)=Ld+C_Y(\alpha_i)+O(1/L),$$
因为系数 $w_Y(h)w_X(h)$ 换成 $w_Y(h)$ 只付 $Y^{-1}\sum w_Y(h)|h|/X\le1/L$。固定 L 时中心仍在 Y 尺度分离，先 n 后 L 得 (279)。由对角法取 $u_n\ge\eta_n$ 足够慢趋零使 $X\int_{|C_X|>u_n}|C_X|\le2$。未断言任意趋零阈值都有这个一次界。

**移端至同步。** 反设 (278) 某移动弧质量 $\ge c>0$，令 $D=C_X1_{|C_X|\le u_n}$。§191 的光滑窗 $\chi$ 给 $X\int\chi DC_X=X\int\chi D^2\ge c$，其中窗参数为 $n(\theta-\alpha)/J$，取中心附近实代表。置
$$f(y)=X\int\chi(n\lambda/J)\overline{D(\alpha+\lambda)}e(ny\lambda)d\lambda,\qquad F(y)=\phi(y/Q)f(y)$$
（$\phi$ 同 §191）。$\|f\|_\infty+\|f'\|_\infty/J\ll1$，C 部分由 §191 光滑核与差单射，删峰部分由一次预算。**硬截的 D 不保证 f 有快速尾。** 下文只在原窗和移端所需值处用 f，再以 F 补全。

展开得正窗和 $X^{-1}\sum W_{ij}e(\alpha h_{ij})f(h_{ij}/n)$ 的模 $\ge c/2$，$h_{ij}=S_j-S_i,W_{ij}=w_X(h_{ij})$ 只计 $i<j$。以下同样适用支撑在正窗 $h_{ij}\le X$、模至多 1、补零后左变差 $O(n)$ 的复权 W，只需上述和模有固定正下界。删 $h_{ij}<bX$ 付 $O(b+1/X)$，所得权 B 左变差仍 $O(n)$。令 $L_0=\lfloor\epsilon Q\rfloor,\ 0<\epsilon<b/2$。对 $t<L_0$，$g_{ij}=e(\alpha h_{ij})f(h_{ij}/n)$ 域外补零，整和换元给
$$\sum B_{ij}g_{ij}=\sum B_{i+t,j}g_{i+t,j}=\sum B_{ij}g_{i+t,j}+O(tn).$$
主和中 $bQ\le l=j-i\le2Q$，故 $i+t<j$。相位保持真实值；仅在 f 中换 $h_{i+t,j}/n$ 为 $(l-t)a_{i+1}/n$。按 i 望远镜后，固定 t 归一化误差 $\ll(J/X)\sum_{l\le2Q}(l^2+t^2)\ll JQ^2/n=o(1)$。输入落在 $[0,2Q]$，可插入 F。先取小 b 再取小 $\epsilon$，平均 t 后取模、作 Cauchy、补全 l，按 [A (R2)](parallel/r198/A/review.md) 的离散卷积恒等式得
$$\frac1n\sum_{i\le m-L_0} Q\int |Z_i(\beta) A_F(a_{i+1}/n,\beta)|^2d\beta\gg_c1,$$
其中 $Z_i$ 用 $H=L_0$，$A_F(a,\beta)=Q^{-1}\sum_l F(la)e(-l\beta)$。每项 $O(1)$，任一因子模小于 $\delta$ 的并上每项至多 $O(\delta^2(1+Q/L_0))$。故正比例起点同点命中。右扩格、应用 (275) 和 §198 取 $\tau=1/4$；紧支撑 F 在 $1/2\le a\le2\sqrt Q$ 只有 $O(Q/a)$ 项，所需导数、Parseval 与同 s 容量全部保留。倒数格数 $M_0=\lceil K_0 QJ\rceil\le Q^{2+1/\epsilon_0}$，故 (277) 适用。固定一个最满的剩余类，用 $|\partial_\beta A_F|\ll Q$ 及有限个 $\sigma/Q$ 网格吸收 $O(1/Q)$ 误差，得 $|T|\ll J$ 和某个共同偏移 $\omega$，使正测度（有固定下界）上 $|A_F(a,Ta+\omega)|\gg1$。

**排除直线。** 删 $|l|<b_0 Q$ 付 $O(b_0+1/Q)$；$|l|>8Q$ 无项。正负分开，令 $G(z)=\psi(z)F(\pm Qe^z)e(\mp TQe^z)$，$\psi$ 光滑紧支撑，在 $b_0/2\le e^z\le8$ 为 1。取 $a=e^s$，先平方再放大到全实轴，Plancherel 给均方上界为常数乘 $\int|\widehat G(\xi)m(\xi)|^2d\xi$，其中
$$m(\xi)=Q^{-1}\sum_{b_0Q\le l\le8Q}e(\mp l\omega)(l/Q)^{i\xi}.$$
$\|G\|_2\ll_{b_0}1,\ \|G'\|_2\ll_{b_0}1+Q(J+|T|)$，故某个固定幂 $Q^B$ 外二范数尾消失。固定 $H_0$，$|\xi|\le H_0$ 时把 f 的积分代入，置 $x=e^z$，对光滑振幅分部积分两次，得
$$|\widehat G(\xi)|\ll_{b_0,H_0} X\|D\|_\infty\int_{\mathbb R}(1+Q|n\lambda-T|)^{-2}d\lambda=o(1).$$
对 $|\xi|\to\infty, |\xi|\le Q^B$，$m(\xi)=o(1)$ 一致于 $\omega$。如 §11 取最小整数 $j\ge0$ 使 $U=|\xi|/Q^j\le Q^{3/2}$，j 有界，可取固定子列且 $U\to\infty$。任意 j 次固定正步差分后相位二阶导数模 $\asymp U/Q^2$，线性项无影响；二阶导数估计除 Q 为 $O(\sqrt U/Q+1/\sqrt U)$，逐次差分倒推。故先 n 后 $H_0\to\infty$ 再 $b_0\downarrow0$ 得均方趋零，与正测度命中矛盾。这就证明 (278)。

### 余谱和复权 [条件性结论] [已有自然语言证明]

恢复 §49 的好尺度及 (F)。写 $\delta=\|D_*\|_\infty=o(1)$，取 $\eta_n=\sqrt\delta+1/Q$。在 $|C_X|>\eta_n$ 上最终 $|D_*|\le |C_0|$，故该处 $X\int|D_*|^2\le \delta X\int|C_0|=O(\delta)$。其余处 $|C_0|\le\eta_n+\delta$，由 (278) 得同范围余谱单弧消失。因而 (115) 的两式对 $Q^2=o(K),K\le n$ 成立：第一式取 $J=n/K$，第二式照 §73 的 Fejér 双积分、混合项和模型系数计算。

更一般地，按 §171 的复权、插值主项及总变差假设，令 $U=X^{-1}\sum_h I_W(h)e(h\theta)$，$U_0$ 为对应周期插值谱，$D=U-U_0$。对连续 H 列 $\Lambda$ 有
$$\boxed{Q^2=o(H),\ H\le n\quad\Longrightarrow\quad \|(b_W(h+k))_{h\in\mathbb Z,k\in\Lambda}\|_{2\to2}=o(\sqrt{HX}).}\tag{280}$$
只借 (234) 第一式 $\|D\|_\infty=o(1)$。$b_W$ 一致有界且支撑于 $[1,X]$，故 $X\int |D|^2\ll1$，上述对偶核界对 $\overline D$ 有效。在 $X\int\chi D\overline D$ 把第一个 D 换为 U：$X\operatorname{dist}(\theta,G)\le A$ 内付 $O(A\|D\|_\infty)$，外部由 §171 插值谱平方尾与 Cauchy 付 $O(A^{-1/2})$，先 n 后 A。若半径 $1/H$ 的弧质量非消失，取 $J=n/H$ 展开 U，恰得上面复权正窗和，故仍矛盾。对 $V=\sum_{k\in\Lambda}v_ke(-k\theta),\sum |v_k|^2=1$，移列号至从零开始，等分 H 格 I，$\sum_I\sup_I|V|^2\le2H\|V\|_2^2+2\|V'\|_2^2/H\ll H$。所以 $X^2\int|DV|^2=o(XH)$，Parseval 即 (280)。这避开 §172 旧转移的 $n/(QH)$ 损失；未外推到任意稀疏列。

特别 $Q^4=o(n)$ 时覆盖 §26 的 $K=\lfloor n/\lceil2Q\rceil^2\rfloor$，可取 $H=K,J=n/K\asymp Q^2$。这不处理 $Q^4\asymp n$ 时同一 K。单弧结论只给绝对 $o(1)$，无权乘上随 n 增长的弧数。

### 全局数学审计 40（§196–200，2026-12-28）

**1. 证明与依赖。** [已有自然语言证明] (275) 是两个独立的有限采样不等式；共同命中后得 §198 的多区间同步。小 R 的 (276) 加细格容量给 (277)，进而由大峰一次预算、空间截断和直接对数平均得到 (278)。其中 (279) 可独立于相位提升使用。(278) 无需 (F)；它利用每个真实正差至多一次、步值严格递增及二进 X。完整证据链及复核顺序见[并行索引](parallel/r198/INDEX.md)。

**2. 未证假设。** [条件性结论] §193 的原始余谱叙述和 (280) 保留 §49 的全有理好尺度、(F) 等前提；(280) 另用 §171 的 (234) 第一式。§1 的 (F) 是对角量级质量下界失效子列的假设，不由原题正密度推出。§19 保留外段时已有相反下界。[待独立复核] 主会话[端点备忘](parallel/r198/compatibility.md)未计入 (278)，不使用 $JQ^2=O(n)$ 代替小 o。

**3. (275)、(276)。** 交叉复算通过。异分母点的整数分子非零、格内变动与 p 一致、坏素数逐起点取并、二进区间用完整格、同 s 容量用 $R A$、回代除以 p、对角 $O(RN)$，均有余量。§197 若只要求模 $\ge\delta/3$，原证明足够；格内仍要求原复误差 $\le\delta/2$ 时采用 §198 阈值。不能指定单个 p，也不能去掉归一化 p。并非两端复数相等。

**4. 最大推进。** A 的倒数坐标与 E 的小区间、四环和筛权复核，使 Walsh 思路可用于真实连续标记。E 的 (A4) 补证中 $Z=\lfloor R^{1/10}\rfloor$、$u\le(\log R)^{2k}$，故大 t 的进程长 $Y\ge R^{0.79}$，$h=2k+2$ 时 $Y^{-h+1/4}\le |t|/Y^h\le Y^{-1/4}$；低 t 的误差 $u(1+R^{1/4})Z^4\ll_k R^{7/10}$。宽度放大倍数只进入 W，常数不随之改变。主会话结合 A、D 复核的移端与对数平均，从原 $J=o(Q^{4/3})$ 的条件矛盾推进到 (278)、(280)，首次在这里达到 §26 的带宽。没有得到新的原题一般次线性界。

**5. 直接路线和反检。** 以下均不用 (F)，证明细节与常数见[兼容性复算](parallel/r198/compatibility.md)。

- [已有自然语言证明] [B §§2–4](parallel/r198/B/report.md)：固定 $m\ge\delta n$，$L\ge L_0(\delta), D_\delta L\le K\le\lfloor\delta n/8\rfloor/2$，$T_B=n/L$。若不存在所述 $\gg_\delta n^2$ 对相隔总窗、各有两个方向各 $\gg_\delta K/L$ 个切点对，子窗各长 $\asymp_\delta T_B$、两误差异号且各 $\asymp_\delta K$、总差绝对值 $\asymp_\delta L$，则有 $\gg_\delta nT_B$ 个有序碰撞对，两长度均 $\gg_\delta\sqrt{T_B}$。这是充分条件；长度增长另需 $T_B\to\infty$。
- [已发现反例] [C 反检 B](parallel/r198/C/review.md)：$S_i=\lfloor10N^2(e^{i/N}-1)+20000i+1/2\rfloor, m=\lfloor N/10\rfloor,n=12N,\delta=1/130$。当 $r>V$，$h_1=r-s\in[.02r,.08r]$，固定 r,s 的实差 $e^{i/N}A(j-i)-20000h_1$ 在 $[-3V,3V]$ 要求 A 落长 $\le25.2r$ 的区间，$A'\ge9.2r$，故至多 4 个秩差；每个至多 $.042NV/r$ 个起点。与 $r\le V$ 的直接界合并给全部尺度 $5ntV$，足以产生 B 的配置。但 41、40 实根漂移宽度趋于 $20000(e^{-.01}-e^{-.04})/410>1.42$，固定块取整给线性多碰撞。这否定“仅由正密度和严格递增保证某尺度配置缺失”。
- [已有自然语言证明，受限模型] [C 初稿](parallel/r198/C/report.md)及 [B 复核](parallel/r198/B/review.md)：把上述 20000 换成 $|B_N|\to\infty, |B_N|=o(N)$，允许固定周期 r 的取整前偏置、幅度 $\le.1$ 的逐点扰动及 $o(N)$ 个前缀例外，长度 $41r,40r$ 有 $\gg_r N$ 对碰撞。块内保留真实二次系数的余项为 $O_H(1/N)$，换成极限系数另付 $O_H((1+|B_N|)/N)$，先 N 后 H。第二种形变 $2NB_N(e^{i/(2N)}-1)$ 代替线性项时，可抗任意固定有界前缀误差及 $o(N)$ 秩例外，某有界长度对（可随 N 变）有线性多碰撞。不同素数平方根的线性无关在这里必要；线性项的小漂移反例排除了照搬联合等分布。纯指数稀疏参数仍未排除。[研究路线失败] B 的拼接取 $T_B\asymp N^{2/3}$ 时迫使纯指数合法候选有 $\gg N$ 个长度对、各方向 $\gg N^{1/6}$ 个拆分，但总窗回归距离 $\asymp N^{-1/3}$，比所需 $N^{-2/3}$ 大一幂因子，不能用两种切法混拼。
- [已有自然语言证明，受限模型] [D (D1)–(D4)](parallel/r198/D/report.md)：任意不交前缀群 I，大小 $k_I$、值域宽 $w_I$、模 q 分布 $P_{I,q}$，对公共正整数 q,h 有 $\sum_I k_I^2 q\sum_s P_{I,q}(s)^2/(w_I+qh)\le1+m/h$。按段长 $\ge L\to\infty$ 分组，每段自选至多 $\exp((\log2-\epsilon)\log L/\log\log L)$ 个值集 $Ds=A_2 x^2+Bx+C_0$（整数系数、整数 x、$1\le|D A_2|\le L^C$），若正比例前缀命中，则 $m=o(n)$。该推论用一次公共随机合数模数和每段的二次像界。[已发现反例] D 的严格凸松弛列所有连续段长 k 及 $q\le k$ 的归一化余类平方和一致 $\le25+o(1)$，却有 $S_4=S_{m/2+3}-S_{m/2}$；单靠凸性不能迫使偏差发散。

**6. 组合的范围。** B、C 的组合确能量化纯指数剩余缺口。直接令 $T_B=Q$ 会落入 B 自动有配置的 $o(\sqrt n)$ 区间。D 的公共 q 与 A 的逐步值、逐素数标签不同，未从 (277) 得到 D 的二次覆盖。所有松弛反例都不满足原题合法性或未给出真实列。

**7. 到原题的距离。** (278) 排除单弧聚集；即使在 (F) 下，余谱可分散于增长条数的弧，现有界没有统一可累加的速率。还须排除无外段 (F) 或另行绕过它。排除后得到的对角质量也未推出真实不同区间等和；§19 有外段结论体现了这一逻辑距离。反向没有固定正密度的无穷合法族。[Lean 原题](https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/357.lean) `Erdos357.erdos_357.parts.i` 含严格递增及所有秩区间，空和为零不影响正项问题，完整命题未形式化证明。

**8. 唯一优先任务（未启动）。** 检验能否在 $Q^4=o(n)$ 把 (278) 换成对任意 $o(Q^2)$ 个标准 $1/X$ 格之并的小峰质量界。理由：在 §49 的假想 (F) 下，取慢增 $L_n$ 使 $V(L_nd)=o(1)$。按 $X$ 格及 $\|C'_X\|_2\le2\pi X\|C_X\|_2$，$\sum_I\sup_I|C_X|^2\ll X\int C_X^2\ll1$，故 $C_X>L_nd$ 只碰到 $O(Q^2/L_n^2)=o(Q^2)$ 格。§84 所用的 $m_*=2p(1-rp)/3>0$ 仍须由其中趋零的小峰承担。因此若对这样的并能证明质量消失，就会与该范围的 (F) 矛盾。这是待证目标；§83 (128) 只适用于另一总宽度条件。第 200 轮至此暂停。

**复核记录。** 根目录 `python3 -B -W error experiments/erdos357/parallel/r198/verify.py` 串行核查。Lean 4.33.0 `d8b18978322de05a8f3dba51ef03cf5461676c17`，[已形式化验证] `ShiftEnergy.lean` 原 172 条、`ArcCharge.lean` 的有限弧质量计费、`E/Audit198E.lean` 中异分母整数与圆周间距、坏集、区间预算 4 条，公理并集 `propext, Classical.choice, Quot.sound`，均非完整渐近论证。[计算实验支持] 历史 67 行测试、主会话符号 162、滞后 324、分支 486、周期 366、核与移端各 378；B 的 3520 次移位核验；C 的 25 个全窗实例；D 的 18864 次分割/模参数测试及 676 次合数检查。复现命令及详细对象见各报告，有限实验不承担渐近证明。

## 201–205. 多格问题、固定高度与真实正测度 [已独立复核的自然语言证明]

证据：[全局数学审计 41](parallel/r201/audit.md)、[主稿](parallel/r201/main.md)及[回应](parallel/r201/response.md)、[自足的对角证明](parallel/r201/diagonal.md)。以下合法步段在 $[n/2,n]$，$X=nQ$ 为整数，$Q\to\infty,Q=o(n)$。$d=(m+1)/X$，$V_X(a)=X\int_{|C_X|\le a} C_X^2$。除第一条格数比较外，均假设 $m\ge\sigma n$，$\sigma>0$ 固定。

**1. 多格归约。** 任给 $t_n\downarrow0$（也可不单调趋零），记 $T(k,t)$ 为 §200 的截低后最大 k 格质量，$H(b,t)$ 为 $b/Q<|C_X|\le t$ 的全圆质量。由 $\sum_I\sup_I|C_X|^2\le2+8\pi^2$，
$$T(k,t)\le H(b,t)+kb^2/Q^2,\qquad H(b,t)\le T(\min(X,\lfloor(2+8\pi^2)Q^2/b^2\rfloor),t).\tag{281}$$
因此 M 在其指定尺度等价于对所有 $b\to\infty,t\to0^+$ 有 $H(b,t)\to0$。反向可取 $b=(Q^2/(k+1))^{1/4}$。若 (F) 且 $p_n=\sum1/a_i\to p$，对每个固定 $B,t>0$ 有 $\liminf H(B,t)\ge2p(1-p\lfloor(\log2)/p\rfloor)/3$。这是 [P201](parallel/r201/main.md#L27) 的滑动块饱和及有限分母证明，不要求 §49 的好尺度。

**2. 对角的一次积分与平方质量。** 记 $v=V_X(a)$。对任意 $a\ge d$ 及 $K\ge1$，
$$aX\int_{C_X>a} C_X\ll_\sigma\sqrt v,\qquad V_X(Ka)\ll_\sigma K\sqrt v.\tag{282}$$
故同一子列的 (F) 等价于 $V_X(d)\to0$。对 $d\le a\le Q^{-1/2}$，
$$v\sqrt{\sqrt v+Q/n}\gg_\sigma a^2Q.\tag{283}$$
特别 $Q^{7/5}\le n$ 时 $V_X(a)\gg_\sigma(a^2Q)^{4/5}$，而 $V_X(d)\gg_\sigma Q^{-4/5}$。这在对角处依然允许 (F)。对任意可测 S，若 $k=X|S|\le c_\sigma Q^{6/5}$，同一幂次条件下
$$X\int_{S^c} C_X^2\gg_\sigma\min\{1,(Q/k)^4\}.\tag{284}$$
$k=0$ 右端取 1；其余取 $a^2Q=\min(1,(c_0 Q/(2k))^5)$，$c_0\in(0,1]$ 为幂次下界常数。取 $c_\sigma\le c_0/(2\cdot4^{1/5})$ 保证 $a\ge d$，扣除 S 内低部的 $ka^2$ 即得。

**证明链。** [组合稿 §§1–2](parallel/r201/diagonal.md) 先在平移 $2X$ 格用短差空缺得 $v\gg_\sigma1/Q$。真实正测度与峰高 1 的 Fejér 核卷积为 $C_X+d$；长 X 圆上单位区间的核导数上界由同区间核积分控制。按低分量首个单位区间计数，过阈集的 T 邻域长 $O((1+Tv)/a^2)$，取 $T=1/v$ 用盒积分及卷积乘子界得 (282)。§3 在反设 $V_X(Q^{-1/2})\to0$ 下，用 (282) 让滑动块的平移网格对角代价消失。小峰平方质量便随阈值下降而消失；另一方面每个固定正高峰在短窗迫使相位饱和。高峰只能靠近有限分母有理点，其生成群阶 r 满足 $rp\le\log2$，由 Plancherel 至多容纳 $2rp^2/3$ 质量，与总量 $2p/3$ 矛盾。因此平方根阈值有统一正量。§4 按真实测度格质量截取同一子测度，质量 $O_\sigma(\sqrt v/a)$。比较半窗、原窗与较长窗的非负重叠核，得放大至 Y 时的平方误差 $O_\sigma((Y/X)^2(\sqrt v+Q/n))$。反设 (283) 失败，取 $Y=\lfloor\eta X/(\sqrt v+Q/n)^{1/2}\rfloor$，固定充分小的 $\eta$，则仍是整数中间尺度，平方根阈值的正量给出矛盾。

**3. 同一组中心的条件结论。** 在 M 尺度，若至多 $k=o(Q^2)$ 个标准格覆盖除 $o(1)$ 外的**全部**平方质量，则任给 $g\to\infty$ 可取 $T_0\le gn\sqrt k$、$T_0/(n\sqrt k)\to\infty$，至多 k 个共同中心、非负权 $A_j$，$\sum A_j^2=p_n+o(1)$，在 $T_0\le H\le X$ 的所有整数 H 上一致满足
$$H^{-1}\sum_h w_H(h)^2\left|I(h)-\sum_j A_j e(-h\gamma_j)\right|^2=o(1).\tag{285}$$
见 [A 的证明](parallel/r201/A/proof.md)、[整除说明](parallel/r201/A/response.md) 和 [E 的复核](parallel/r201/E/recheck.md)。正密度时覆盖前提等价于 (F)，一般 M 失败只给部分质量。任意整数 X 先作整除调整，格数可翻倍，最顶端短余段须按 A 的说明比较。在 (F) 下，[P203](parallel/r201/main.md#L105) 进一步给所有固定正比例的窗长共享一个有限子群的重峰，群阶仍满足 $rp\le\log2$。这些条件结论未推出 M 或真实碰撞。
