# §207 E｜独立加强稿：在频率 1 检测局部核尾

仅据题给加强命题、本组 `proof.md` 和准用的 `r201/diagonal.md`（D）、`r201/A/review.md`（A）。未读本批他稿或共享进度。**候选自然语言证明，待非作者核对。** 下面得到题给全部界。与前稿的整数平移相同，核心是 $L_X$ 的振荡；这里用光滑局部 Fourier 系数，并让同一半径内各峰采用不同的积分长度。整个小格平方和只付一次近对误差。

## 0. 设定与目标

固定 $\sigma>0$，$m\ge\sigma n$，$n/2\le a_1<\cdots<a_m\le n$ 整数，所有非空连续区间和两两不同。$X=nQ$ 为整数，$Q\to\infty$，$q=Q/n\to0$，$d=(m+1)/X\le a\le Q^{-1/2}$，$v=V_X(a)\to0$。记

$$E=(\sqrt v+q)^{1/3},\qquad \delta=v^{4/7}+q,\qquad S=v^{-1/3}.$$

沿 D 的真实前缀测度 $\mu$、$4X$ 等分格截取 $\nu=1_{\cup\{J:\mu(J)>10a\}}\mu$、$u=\nu(\mathbb T)$，$G_H=L_H*\nu$。D §§1、2、4 给

$$v\gg_\sigma Q^{-1},\qquad au+aX\int_{C_X>a}C_X\ll_\sigma\sqrt v,\qquad P_H=H\int C_H^2=2p/3+O(n/H+H/n^2),\quad p=\sum_i1/a_i.$$

以下将圆周放至周长 X，$x=X\theta$，用 Lebesgue 测度和未归一卷积，$\mu,\nu$ 也表示推前（质量不变）。$D(x)=\operatorname{dist}(x,X\mathbb Z)$，$k(x)=L_X(x/X)$，$f(x)=C_X(x/X)$，则

$$f+d=k*\mu,\quad k=\frac{\sin^2(\pi x)}{X^2\sin^2(\pi x/X)}\ll(1+D(x)^2)^{-1},\quad \int k=1,\qquad \xi=\mu-\nu.$$

原格 J 长 $1/4$，$M_J=\nu(J)$。每个单位区间上 $\xi$ 质量 $O(a)$。$M_J>0$ 时 J 上 $f\ge(4/\pi^2-1/10)M_J>a$。记 $A_+=\{f>a\}$。本稿主引理是对任意 $K\ge1$ 一致有

$$\boxed{W(K):=\sum_{0<M_J\le Ka}M_J^2\ll_\sigma E+v^{2/5}K^{3/5}.}\tag{A}$$

以下隐常数只依赖 $\sigma$ 及固定绝对选项。没有假定二进整除、好尺度或 (F)。

## 1. 三个有限预算

### 1.1 离零相关

写 $f_+=\max(f,0)$。对 $2\le R\le 2S$，

$$\iint_{R/4\le D(x-y)\le 6R} f_+(x)f_+(y)dxdy\ll 1/R.\tag{1}$$

证明：固定非负偶光滑函数 $\rho$，支撑 $1/8\le|s|\le7$，在 $[1/4,6]$ 上至少为 1。令 $P_R$ 为 $\rho(\cdot/R)/R$ 周期化。由 $I^2=I$，$\langle f,P_R*f\rangle=X^{-1}\sum_h w_X(h)^2I(h)\widehat\rho(Rh/X)$。沿 A §14 的累计误差法，D §1 给正半轴累计差 $O(n+Q^2 t^2)$（截到 $Xt,0\le t\le1$），测试函数 $(1-t)^2\widehat\rho(Rt)$ 导数 $\ll R(1+Rt)^{-4}$，分部求和后误差 $O(1/Q+q/R^2)$。主项 $p\int_{-1}^1(1-|t|)^2\widehat\rho(Rt)dt=O(R^{-2})$，因 $\rho$ 避零，三角权平方的 Fourier 变换为 $O((1+|s|)^{-2})$。又 $\|P_R*f\|_2^2\ll R^{-1}$ 由乘子界，$\|f_+-f\|_2^2\le v$，故正部平均相关至多

$$O(R^{-2}+1/Q+q/R^2+\sqrt{v/R}+v)=O(R^{-2})$$

（$R\le 2v^{-1/3}$）。乘 R 即得 (1)。特别当 $R\to\infty$，以归一格质量 $M_J\ll\int_J f_+$ 代替一个或两个积分变量，可在 $[R/3,5R]$ 使用同阶上界，端点留有原格直径的余量。

### 1.2 高值单位格的总数与连续段数

按整数端点分成 X 个单位格，标记所有遇 $A_+$ 的格，记其并为 U。由 D §2，任意单位格 I 有 $\sup_I|f'|\ll d+\int_I|f|$。若标记格满足 $\int_I|f|>2a$，则 $\int_I f_+\ge a$；否则从超 a 点有一侧固定长度保持 $f\ge a/2$。故每个标记格 $\int_I f_+\gg a$。另有 $|U|\ll a^{-2}=o(X)$，因为 $a\ge\sigma/Q$、$Q=o(n)$。每段连续标记格的首格前低格有 $|f|\le a$，其上导数 $O(a)$，相邻首格上亦有此界：由 D §2 的核估计，导数上界可用相邻单位格的 $k*\mu$ 积分，距离移 1 只改常数。若低格不全 $\ge a/2$，从其中低于 $a/2$ 的点走向首格超 a 点，取首次达 a 及此前最后一次达 $a/2$ 的区间，长 $\gg1$，全计入 v；否则低格全可收费。各对格互不重叠，故连续段数 $\ll v/a^2$。

每段除末尾 $\lceil 3S\rceil$ 格外，每格向右都有 $\gg S$ 个同段标记格，格距在 $[S,2S]$。用 (1) 及每格一次积分下界，得

$$a^2 |U|\ll Sv+1/S^2\ll v^{2/3},\qquad \#\{\text{连续段}\}\ll v/a^2.\tag{2}$$

因此把长圆等分为 $\lfloor X/S\rfloor$ 段时，遇 $\nu$ 的段数 $\ll v/a^2$（每段长 $[S,2S]$；按 U 的每个连通段付长度除 S 加 2）。这里不需对数因子。

### 1.3 短程配对和远尾

记 $N_H=H\int_{\mathbb T}G_H^2=\iint K_H((x-y)/X)d\nu(x)d\nu(y)$，$D=D(x-y)$，$d\nu^2=d\nu(x)d\nu(y)$。由 D §4 或本组 `proof.md` (3) 的原理，在 $2\le B\le100 S$ 有

$$0\le N_{\lfloor X/B\rfloor}-N_X\ll B\sqrt v+q.\tag{3}$$

确实 $N_X\ge P_X-O(\sqrt v)$，$N_H\le P_H+2d_Hu$，$B/Q\ll Bv$。核差非负；取 $H=\lfloor X/(4B)\rfloor$，在 $1/4\le D\le B$ 的差有绝对正下界：D (5) 闭式中导数项在 $[\pi HD/X,\pi D]$ 积分，若 $D\le1$ 该区间含 $[\pi D/2,\pi D]$，若 $D\ge1$ 则含 $[\pi/4,\pi/2]$，且 $y\cot y$ 一致趋 1（$y=\pi D/X$）。对 $D\ge B$ 取 $H=\lfloor X/B\rfloor$，有 $K_H((x-y)/X)\gg B^2/D^2$，$K_X\ll D^{-2}$，对增长 B 可相减。于是

$$\iint_{1/4\le D\le12S}d\nu^2\ll E,\qquad \iint_{D\ge 3R} D^{-2}d\nu^2\ll E/R^2\quad(1\ll R\le S).\tag{4}$$

因为 $S\sqrt v=v^{1/6}\le E$，$q\le E$。另有 $\sum M_J^2\ll1$，由同格 $f\gg M_J$。无需在各距离层重复计 E。

## 2. 统一半径内的局部振荡检验

证明 (A)。若 $K\ge v^{-2/3}$，右端至少 1，平凡成立。设 $1\le K\le v^{-2/3}$，取

$$R=(K/v)^{1/5},\qquad v^{-1/5}\le R\le S,\qquad K/R^2=vR^3\le1.\tag{5}$$

以下 B 为充分大的**固定绝对常数**。$M_J\le100B a R$ 的格平方和至多 $100B a R u\ll R\sqrt v\ll E$。在其余 $100B aR<M_J\le Ka$ 的格中，按质量从大到小贪心取格心 $x_i$，每次删除距离至多 $10R$ 的候选。记取出的格为 $J_i$、质量 $M_i$。距所选中心小于 1 的被删格至多常数个，每个平方可计入 $M_i^2$；其余被删格 $J$ 满足 $M_J^2\le M_i M_J$，两格所有点的距离在 $[1/4,12S]$，因此由 (4) 总计 $O(E)$。只须估所选平方和。各 $x_i$ 距离大于 $10R$。

对每个 i 令

$$L_i=B aR^2/M_i,\qquad B\le L_i<R/100.$$

固定非负光滑 $\psi$ 支撑 $[-1,1]$，积分 1，$\psi_L(t)=\psi(t/L)/L$（在长圆周期化）。对 $R\le s\le2R$，考察

$$T_i(s)=-\int\psi_{L_i}(t-s)\cos(2\pi t) f(x_i+t)dt.\tag{6}$$

### 2.1 核估计

令 $b$ 是相对 $x_i$ 的坐标，取最短代表。以 $k(t-b)$ 代替 (6) 中的 f，记所得为 $H_L(s,b)$。有绝对 $c>0$，

$$\begin{aligned}
H_L(s,b)&\ge c/R^2 &&(|b|\le1/8),\\
H_L(s,b)&\ge0 &&(|b|\le 1/6),\\
|H_L(s,b)|&\ll (L+D(s-b))^{-2} &&(\text{全部 }b).
\end{aligned}\tag{7}$$

前两式：在支撑上 $D(t-b)\asymp R$，把 $k(t-b)$ 写成 $[1-\cos(2\pi(t-b))]/[2X^2\sin^2(\pi(t-b)/X)]$。乘 $-\cos(2\pi t)$ 后常数项为 $\cos(2\pi b)/(4X^2\sin^2(\pi(t-b)/X))\gg R^{-2}$，其余频率 1、2 项分部积分一次，误差 $O(R^{-2}/L+R^{-3})$，因分母倒数的导数 $O(R^{-3})$。取 B 大即得。

第三式：$D(s-b)>2L$ 直接用核尾；其余用频率端点。$k=X^{-1}\sum_{|h|<X}w_X(h)e(ht/X)$，调制为频率 $\pm1$ 后，取任一符号，有 $w_X(h)\le |h\pm X|/X$。光滑平均使绝对值至多

$$\frac C X\sum_{j=1}^{2X}\frac j X(1+Lj/X)^{-4}\ll L^{-2}.$$

故对 s 在整个长圆积分 $|H_L(s,b)|\ll 1/L$（此处指积分的上界）。这一阶额外衰减来自三角权在频率边缘为零。

### 2.2 负误差及相邻格的处理

代 $f=k*\mu-d$。本格贡献至少 $c M_i/R^2$。$\xi$ 每单位质量 $O(a)$，由 (7) 得其绝对贡献 $O(a/L_i)$，常数 d 的贡献也为 $O(d/L_i)$，二者可由选大 B 吸收。对其他 $\nu$，$|b|\le1/6$ 仍非负。记 $b=y-x_i$ 按最短代表，定义

$$e_i(s)=\int_{|b|>1/6}|H_{L_i}(s,b)|d\nu(y).$$

从而 $c' M_i/R^2\le |T_i(s)|+e_i(s)$。我们有

$$\sum_i M_i R^2\,\frac1R\int_R^{2R} e_i(s)ds\ll E+K/R^2.\tag{8}$$

逐域验证：

* $1/6<|b|<R/2$ 用 $O(R^{-2})$。将 $M_i$ 写作原格积分时，$x\in J_i$ 至 y 的距离至少 $1/6-1/8=1/24$。因此此处用 (4) 的 $1/24$ 版本：完全相同的证明只将固定紧区间左端换成 $1/24$，常数放大。这避免把毗邻两格的公共边界误作分离。各 $J_i$ 不交，总付 $O(E)$。
* $|b|>4R$ 用 $O(|b|^{-2})$，以 $x\in J_i$ 代格心后 $D(x-y)>3R$，同 (4) 第二式，付 $O(E)$。
* $R/2\le |b|\le4R$，对 s 积分 (7) 至多 $O(1/L_i)$，又 $1/L_i\le K/(BR^2)$。由 (1) 的两变量原格版本，$\sum_i M_i\nu\{y:R/2\le |y-x_i|\le4R\}\ll1/R$，故总付 $O(K/R^2)$。此处至关重要的是用离零相关，不能把全域的 E 乘 $R/L_i$。

### 2.3 将局部检验交给低峰积分

记 $D_i\subset[R,2R]$ 为 $[x_i+s-L_i,x_i+s+L_i]$ 遇到 U 的 s。设 $I_i^*=[x_i+R/2,x_i+3R]$，彼此不交。由单位标记格的段结构，

$$|D_i|\le |I_i^*\cap U|+2L_i b_i,$$

其中 $b_i$ 可取在 $I_i^*$ 内起始的标记段数加 1（允许自左侧进入的一段）。更精确地，若 U 有一段从 $I_i^*$ 左端进入且在扩张后能触及 $[x_i+R,x_i+2R]$，其在 $I_i^*$ 内长度至少 $R/2-L_i\ge R/3$，故这一额外的 $2L_i$ 可吸收到第一项的常数倍。于是下式可只计真正段首，$\sum b_i\ll v/a^2$，第一项带绝对常数。由 (1) 的单变量原格版本，标记单位格的一次质量下界给 $\sum_i M_i |I_i^*\cap U|\ll 1/(aR)$（端点部分格用整个单位格，仍在距离余量内）。故

$$\sum_i M_i^2|D_i|/R\ll K/R^2+\frac{\max_i(M_i^2L_i)}R\frac v{a^2}\ll K/R^2+vKR\ll K/R^2+vR^3.\tag{9}$$

在剩余 s 上，积分支撑内全部 $|f|\le a$。用 (7) 后的 $c'M_i/R^2\le |T_i|+e_i$，乘 $M_iR^2$，Young 吸收一半 $M_i^2$，得 $M_i^2\ll R^4|T_i|^2+M_iR^2 e_i$。对好 s，Jensen 和 Fubini 给

$$\sum_i\int_{[R,2R]\setminus D_i}|T_i(s)|^2ds\le\sum_i\int_{I_i^*\cap\{|f|\le a\}}f^2\le v.$$

结合 (8)(9) 即得 $\sum_i M_i^2\ll E+K/R^2+vR^3$。由 (5) 后二项均为 $v^{2/5}K^{3/5}$，证明 (A)。

## 3. 一次质量

由 (A) 按倍增层求和，$K\ge1$ 时

$$a\sum_{M_J>Ka}M_J\le\sum_{j\ge0}\frac{W(2^{j+1}K)}{2^j K}\ll E/K+v^{2/5}K^{-2/5}.\tag{10}$$

小格部分记为 $\nu_{\le K}$。按 §1.2 的 S 块切分，其非空块数至多 $O(v/a^2)$。各块质量平方和由 (4) 和 (A) 至多 $O(E+W(K))$：距离小于 $1/4$ 的两点只能在同格或邻格，$2xy\le x^2+y^2$ 求和即可；其他距离至多 $2S$，一次用 (4)。故

$$a\nu_{\le K}(\mathbb T_X)\ll \sqrt{vE}+v^{7/10}K^{3/10}.\tag{11}$$

取 $K=\max(v^{-3/7},\sqrt{E/v})$。$E/K\le\sqrt{vE}$，$v^{2/5}K^{-2/5}\le v^{4/7}$，且 $v^{7/10}K^{3/10}\le v K$（因 $K\ge v^{-3/7}$）。由 $\sqrt{vE}\ll v^{7/12}+\sqrt v q^{1/6}$，得到 $au\ll v^{4/7}+\sqrt v q^{1/6}$。再由 $|f-k*\nu|\ll a$、(2) 及 $\int k=1$，

$$\boxed{au+aX\int_{C_X>a} C_X\ll_\sigma v^{4/7}+\sqrt v q^{1/6}.}\tag{12}$$

## 4. 向较长尺度传递并限制低峰

右侧 $\ll\delta$，因为 $\sqrt v q^{1/6}\ll v^{3/5}+q$。照 D §4 用 (12) 替代旧一次界，$N_X\ge P_X-O(\delta)$，$N_{\lfloor X/2\rfloor}-N_X\ll\delta$。核差比较对同一测度积分，对任何整数 $Y\ge X$，$r=Y/X$，

$$Y\int|C_Y-G_Y|^2\ll_\sigma r^2\delta.\tag{13}$$

取 $K=\max(1,t/a)$，按原格质量把 $G_Y$ 拆为非负的 $G_{Y,\le K},G_{Y,>K}$。由 D 的逐点核单调性，

$$Y\int G_{Y,\le K}^2\le X\int G_{X,\le K}^2\ll W(K)+E.$$

最后一步按 $D<1/4$ 的同格邻格、$1/4\le D\le12S$ 的 (4)、更远的 $O(D^{-2})$ 核尾加 (4) 第二式（$R=S$）分开。大格部分 $tY\int G_{Y,>K}\le Ka\sum_{M_J>Ka}M_J\ll E+v^{2/5}K^{3/5}$，由 (10)。在 $|C_Y|\le t$ 上以 $C_Y^2\le |C_Y-G_{Y,>K}|^2+2tG_{Y,>K}$，结合 (A)(13)，得到

$$\boxed{V_Y(t)\ll_\sigma r^2\delta+E+v^{2/5}\max(1,t/a)^{3/5}.}\tag{14}$$

这里 $G$ 和 $V$ 的积分已恢复到圆周概率测度。所有 Y 与 t 共用同一顶层截取，未在增长的层数上相加 E。

## 5. 反演

取固定小 $\eta=\eta(\sigma)>0$，$Y=\lfloor\eta X/\sqrt\delta\rfloor$。因 $\delta\to0$，最终 $Y\ge X$，且 $Y/n^2\le\eta q/\sqrt\delta\le\eta\sqrt\delta\to0$。准用 D §3 任意整数中间尺度下界，$V_Y(\sqrt{n/Y})\gg_\sigma1$。在 (14) 里先取 $\eta$ 充分小，再令 n 大，$E=o(1)$、$v=o(1)$，因此

$$1\ll_\sigma v^{2/5}\left(\frac{\sqrt{n/Y}}{a}\right)^{3/5},\qquad \boxed{v^{4/3}\sqrt\delta\gg_\sigma a^2 Q.}$$

若 $n\ge Q^{23/17}$，则 $q\le Q^{-6/17}\ll_\sigma(a^2Q)^{6/17}$，用 $a\ge\sigma/Q$。写 $b=a^2Q$、$v=z b^{21/34}$，代入得 $z^{4/3}\sqrt{z^{4/7}+O_\sigma(1)}\gg_\sigma1$，故 $v\gg_\sigma(a^2Q)^{21/34}$。

**反检和待核。** 旧整数平移法若按格高逐层扣自相关基线，可能对每层重付 q，任意慢降 q 时不能吸收。本稿改为 (A) 一次估完所有小格。最需独审的是 (7) 的频率端点衰减、(8) 区分邻近格与远处、(9) 对高值段的覆盖损失。结论仍为趋零量级的必要下界，未推出某对真实窗等和。未作构建或形式化验证。
