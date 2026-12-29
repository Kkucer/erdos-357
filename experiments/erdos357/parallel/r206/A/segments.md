# §209 A 独推｜分段真差的正性模型与配对列下界

**候选结论：两项下界均成立，且各步子段可在块平均内自选。** 图的输入按独立均匀端点理解，也允许每一对从同一个大小至少 $\alpha q$ 的任意块内子集独立均匀抽样，不同对可用不同子集。更一般地，每列的秩概率至多 $A/q$（A 固定），配对列同分布即可。若只规定配对同分布而完全不限制原子大小，则有文末的退化障碍。本稿未读当批新增主稿、local.md 或他组新稿。仅用题给 P208e、[P208d](../main.md#L214) 的有限群配对、[加权 D207](review.md) 及 [r201 差计数](../../r201/diagonal.md#L15)，不假设 (F)，不取 P203 子列。

## 1. 量词和目标

合法正密度上半段 $n/2\le a_1<\cdots<a_m\le n$，$m\ge\sigma n$，前缀 $S_0=0,S_i=\sum_{l\le i}a_l$，所有正差互异。沿 M 的二进尺度 $X=nQ$，$Q\ge n^{\epsilon_0}$，$Q^4=o(n)$。固定 $\beta>0$，$q=\lfloor\beta Q\rfloor$，按秩切不交 q 点块 U，尾略；块数 $\asymp_\sigma n/q$。块内写 $P_i$（$0\le i<q$），首步 $a_U=P_1-P_0$。$J=(l,r]$ 指连续步段，前缀为 $S_l,\ldots,S_r$，$I_J(h)$ 为非零有符号差指示，$I_J(0)=0$，$p_J=\sum_{i\in J}1/a_i$。空段也可取。$e(t)=\exp(2\pi it)$。

固定整数矩阵 $C=(C_0,-C_0)$，行数 d，$C_0$ 有两组不交的有理列基，列数 a。令 $x_i\in U$ 为 $2a$ 个独立端点，$x_i$ 与 $x_{i+a}$ 同分布，记这些满足上述原子界的分布为 $\pi$。置 $Y=C(x_i-P_0)_i$，固定简单图的顶点对应 Y 各坐标，定向任意，$L_j=e_{u_j}^t-e_{v_j}^t$ 为各边行。固定非零整数 $b_j$。下证

$$\mathbb E_U\sup_{(J_j),\pi}\left(\prod_j p_{J_j}-\mathbb E_\pi\prod_j I_{J_j}(b_jL_jY)\right)_+=o(1).\tag{S1}$$

单式允许 $d=1$、唯一行 $L=1$、$C_0=(1,1)$，两列各为一组基；取端点顺序 $(x,z,y,w)$，前后配对的分布分别为 W、V 上的均匀分布，$A=1/\alpha$，即得

$$\mathbb E_U\sup_{J,\ |W|,|V|\ge\alpha q}\left(p_J-\mathbb E_{x,y\in W;\ z,w\in V} I_J\big(b(x-y+z-w)\big)\right)_+=o(1).\tag{S2}$$

两式中各系数、维数、图、$\sigma,\beta,A$ 先固定。单式和图式的比较基准都不依赖块的多数剩余类。

## 2. 与子段一致的正性模型

下面对每个 J 建造实偶周期函数 $K_J$。对任意固定 $C'>0$，它满足

* $0\le K_J\le1+o(1)$，所有归一 Fourier 系数非负，零频系数 $p_J+o(1)$；
* 存在模一致有界、支撑于 $|h|\le 2C'X$ 的整数函数 $f_J$，在 $|h|\le C'X$ 等于 $I_J-K_J$，且 $\sup_\theta|\sum_h f_J(h)e(h\theta)|=o(X)$。

两个小量都对 J 一致。下文的模型群与配对时用的秩、余项群相互独立。

### 2.1 三角窗按自身长度周期化

取整数 $R=\max(2,\lfloor(\log Q)^{1/6}\rfloor)$、$H=RX$，$w_H(h)=(1-|h|/H)_+$，$M_J=r-l+1$。在 $\mathbb Z/H$ 上令

$$D_J(h)=\sum_{u\equiv h\ (H)}w_H(u)I_J(u),\qquad T_J(h)=D_J(h)+M_J1_{h=0\ (H)}.$$

每个剩余类上的三角权和为 1，故 $0\le D_J\le1$，$D_J(0)=0$。在 $|h|\le2C'X<H$ 上

$$|D_J(h)-I_J(h)|\le |h|/H\le 2C'/R.\tag{S3}$$

此处特意取周期 H，若改用 $2H$，零频常数会少一半。在循环群上用 $\widehat T(k)=H^{-1}\sum_h T(h)e(-kh/H)$。因真差唯一，$I_J(h)+M_J1_{h=0}$ 是前缀指示的自相关，乘三角权后仍正定。具体有

$$\widehat T_J(k)=\int_{\mathbb T} L_H(\theta-k/H)\left|\sum_{i=l}^r e(S_i\theta)\right|^2d\theta\ge0,\quad L_H(t)=\left|H^{-1}\sum_{u=0}^{H-1}e(ut)\right|^2.$$

对每个步子段，$\sum_{1\le h\le y}I_J(h)=p_J y+O(n+(y/n)^2)$ 一致：上界按首步，下界按末步，取整至多 n，子段左边界至多 $2y/n$ 个末点各损 $2y/n$，即使 J 很短也成立。对正负差分部求和并计入对角，

$$\widehat T_J(0)=p_J+O(n/H+H/n^2)=p_J+o(1).\tag{S4}$$

### 2.2 平滑对角，同时保住大 Fourier 系数

设 $\delta=R^{-2}$，$\Lambda=\{k:|\widehat D_J(k)|>\delta\}$。Parseval 给 $|\Lambda|\le R^4$。取

$$B_J=\{x\bmod H:\ \|kx/H\|\le\delta\ (k\in\Lambda)\},\qquad \omega_J=1_{B_J}/|B_J|.$$

按所有 $kx/H$ 的小数部分切边长 $\delta$ 的盒，最大盒内各点减去同一盒中固定点即嵌入 $B_J$，故 $|B_J|\ge H R^{-2R^4}$。特别 $M_J/|B_J|\ll R^{2R^4}/(RQ)=o(1)$，因为 $R^4\log R=o(\log Q)$。令 $\widetilde\omega(x)=\omega(-x)$，以求和卷积定义

$$K_J=T_J*\omega_J*\widetilde\omega_J.$$

这是两次概率平均。来自 $D_J$ 的部分在 $[0,1]$，来自对角的部分在 $[0,M_J/|B_J|]$；故一致有界。又

$$\widehat K_J(k)=\widehat T_J(k)\left|\sum_x\omega_J(x)e(-kx/H)\right|^2\ge0.$$

零频保持 (S4)。在 $\Lambda$ 上乘子为 $1+O(\delta)$，外面 $|\widehat D_J|\le\delta$，零点脉冲的每个系数为 $M_J/H$，所以

$$\|\widehat D_J-\widehat K_J\|_\infty\ll\delta+n/H.\tag{S5}$$

取固定光滑 $0\le\psi\le1$ 在 $[-C',C']$ 上为 1、支撑于 $[-2C',2C']$，置 $f_J(h)=\psi(h/X)(I_J(h)-K_J(h))$。由 (S3)，将 $I_J$ 换到 $D_J$ 的 Fourier 代价 $O_{C'}(X/R)$。余项用循环群反演，光滑求和两次给

$$\sup_\theta\sum_{k\bmod H}\left|\sum_{h\in\mathbb Z}\psi(h/X)e(h(\theta+k/H))\right|\ll_{C'}\sup_\theta\sum_{k\bmod H}X(1+X\|\theta+k/H\|)^{-2}\ll_{C'} H.$$

故 (S5) 的代价 $O_{C'}(H\delta+n)=o(X)$。这是连续频率上确界。既未对未平滑的 $T_J$ 使用有界函数黑盒，也未在截短时按所有频率逐个付 $O(X)$。

## 3. 从 P208e 到联合乘积的误差

先固定每行的子段序列 $J_j=J_j(n)$，对所有块共用。固定 D，只在好块（内部步极差 $\le Dq$）操作。取 $R_i=P_i-P_0-i a_U$，$0\le R_i\le Dq^2$。以 $i_s$ 为端点秩，形成二维坐标

$$y=C((i_s,R_{i_s}))_s,\qquad L_j y=(l_j,t_j),\qquad b_jL_jY=b_j(l_j a_U+t_j).$$

各 $L_jy$ 落入 $|l|\le Lq,|t|\le Lq^2$ 的固定矩形，L 依赖 D、C、图。选 $C'$ 足够大，使矩形全体 $|b_j(l a_U+t)|\le C'X$。对整数 $b\ne0$，$f_J(bh)$ 仍有连续 Fourier 上确界 $o(X)$：$b>0$ 时对原变换在 $(\theta+k)/b$、$0\le k<b$ 求均值即得，负号由反射处理。于是对每行用题给 **P208e**（$k=0$）可得

$$\mathbb E_U1_{\rm good}\eta_{j,U}=o(1),\quad \eta_{j,U}=q^{-3}\sup_{\gamma,\theta}\left|\sum_{|l|\le Lq,\ |t|\le Lq^2} f_{J_j}(b_j(la_U+t))e(l\gamma+t\theta)\right|.\tag{S6}$$

这里不要求 $b_j$ 在 $\mathbb Z/H$ 上可逆。只使用整数抽取和 P208e；$f_{J_j}$ 不依赖 U。

**有限群配对的核查。** 逐行将 $I_{J_j}$ 换成 $K_{J_j}$。每次只有一行误差，其余行在同一矩形截断，模至多 2。根据 [P208d](../main.md#L218)，取分别与 $q,q^2$ 同阶的足够大素数为周期，得到群 G，使 y 和各 $L_jy$ 不回绕。令 g 为这一项的所有截断行函数在 $G^d$ 上的乘积。均匀概率 Fourier 变换满足

$$\|\widehat g\|_\infty\ll\eta_{j,U},\qquad \sum|\widehat g|^2\ll1.$$

确实误差边 uv 以外各边分为不遇 u 和遇 u 的两组，后一组不遇 v，分别平移 u、v，剩余两项为分离权；误差行的系数为 $1,-1$，故 Fourier 反演和 Parseval–Cauchy 适用。单式只有一行，直接用 (S6)。因 $|G|\asymp q^3$，矩形归一与群归一只差常数。

令 $\mu$ 为 y 的概率分布，变换按质量求和。端点相互独立，单列权 $q\pi(i)\le A$；加权 D207 的 $t>6$ 界经 P208d 网点采样，给每列归一指数和在对偶群上的 t 次幂和 $O_{D,A,t}(1)$。$C_0$ 的两组基及其负副本是四组不交基，固定非零行列式对充分大的两素数均可逆。取 $3/2<p<2$，则 $4p>6$，四组基 Hölder 后 $\sum |\widehat\mu|^p\ll1$，未用列仅以概率变换模 $\le1$ 控制。于是

$$\left|\int g\,d\mu\right|\ll\eta_{j,U}^{1-2/p'},\qquad p'=p/(p-1)>2.$$

全式对逐块自选分布一致。由 (S6)、Jensen 和固定有限次代换，

$$\mathbb E_U1_{\rm good}\sup_\pi\left|\mathbb E_\pi\prod_j I_{J_j}(b_j L_jY)-\mathbb E_\pi\prod_j K_{J_j}(b_j L_jY)\right|=o_D(1).\tag{S7}$$

此处两组基不足以只用初等 $t>10$，采用 D207 含 Cushman–Demeter–Wu 三重能量输入的版本。各子段及各行模型可彼此不同，均匀性至此只指先选一组子段序列再对块平均。

## 4. 每块的正性与子段选择顺序

对每一块、每组配对分布，写 $Y=Y_+-Y_-$，其中两向量独立同分布，由 $C_0$ 分别作用于前半、后半端点（各减首点）。在 $\mathbb Z/H$ 展开所有模型，得到精确恒等式

$$\mathbb E_\pi\prod_j K_{J_j}(b_j L_jY)=\sum_{(k_j)\bmod H}\left(\prod_j\widehat K_{J_j}(k_j)\right)\left|\mathbb E_\pi e\left(H^{-1}\sum_j k_j b_j L_jY_+\right)\right|^2\ge\prod_j\widehat K_{J_j}(0).\tag{S8}$$

各项非负，取全零项即可，不需不同边的频率独立。由 (S4) 右侧为 $\prod_j p_{J_j}+o(1)$，对短段同样是绝对误差。这里没有任意平移，否则会多出不能保号的相位。由 (S7) 得对共用子段的平均正部界，坏块比例 $O_\sigma(1/D)$ 只在原有界式处理，先 n 后 D。

**把子段也放到块内上确界。** 固定 $0<\varepsilon<1$，以秩步长 $\lceil\varepsilon n\rceil$ 取网格，含 0 和 m。每个 J 缩到网格端点的内段 $J^-$，容许空段；则 $I_{J^-}\le I_J$ 逐点，$0\le p_J-p_{J^-}\le4(\varepsilon+1/n)$，因步长至少 $n/2$。所有 p 一致有界，各行命中非负，故任意组合的负偏差至多对应内段组合的负偏差加 $O_{\rm graph}(\varepsilon+1/n)$。网格组合数仅依赖 $\varepsilon$ 和行数，可以对每个组合应用上段共用子段结论并将非负误差相加。先 n 后 $\varepsilon\downarrow0$，得到 (S1)、(S2)，包括 W、V 完全重合、按实际命中表逐块选择等情形。无需让 P208e 同时控制随块变化的任意误差函数。

**边界。** 配对独立同分布用于 (S8)，原子上界用于 (S7)。若允许任意同分布且无原子限制，所有端点都取首点的点质量，则 $Y=0$，非空图的联合命中率为零，全段各 $p_J\ge\sigma$；沿题设假想正密度序列将有固定缺额。故本稿对图采用 P208d 的均匀端点或上述有界密度版本。全篇是无 (F) 的条件性纸笔推导，P208e 按题设作为黑盒，未验证其证明，未运行构建。
