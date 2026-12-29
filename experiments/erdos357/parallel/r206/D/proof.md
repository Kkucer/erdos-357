# §207 D｜凸整数图的极大值、去掉六阶以上的幂损失、短块总重数

独立稿，未读本批其他初稿和共享进度，未做构建。以下是待复核的自然语言证明。§1、§2 及 §6 中明确标出的初等版本不依赖外部分析定理；§3–5 的加强使用 Cushman–Demeter–Wu 的三重加法能量定理。全篇圆周取概率测度，$e(x)=\exp(2\pi ix)$，圆距离记 $\|x\|$。

## 0. 结论和量词

任给 $q\ge1$ 个整数 $P_0,\ldots,P_{q-1}$，相邻增量严格递增，最大增量减最小增量至多 $Dq$，固定 $D\ge1$。设

$$F(\theta,\gamma)=q^{-1}\sum_{i<q}e(\theta P_i+\gamma i),\qquad M(\theta)=\sup_\gamma|F(\theta,\gamma)|.$$

1. 初等界：$|\{M>\tau\}|\ll_D q^{-2}\tau^{-10}$（$\tau>0$），$\iint|F|^t\ll_{D,t}q^{-3}$ 对每个 $t>12$。
2. 加强：对**每个固定实数 $t>6$**，
   $$\boxed{\iint |F|^t\ll_{D,t}q^{-3},\qquad\int M^t\ll_{D,t}q^{-2}.}\tag{D207.1}$$
   证明先得 $|\{|F|>\tau\}|\ll_{D,\epsilon}q^{-3}\tau^{-6-\epsilon}$。这是在 q 上没有额外幂损失的结论。没有声称 $t=6$ 强型。
3. 在 #357 的严格递增正整数步序列、步上界 n 中，取任意秩上互不相交的 q 点连续前缀块，只保留块内增量极差 $\le Dq$ 者。固定 $s\ge4$，非零整数 $c_1,\ldots,c_s$，$\sum c_j=0$。每块按当地下标 $0\le i_j<q$ 有序任取（可重复），计
   $$g=\sum_j c_j P_{i_j},\qquad l=\sum_j c_j i_j.$$
   $N(g)$ 为所有块合计、剔除 $l=0$ 后的重数。则
   $$\boxed{\sum_g N(g)^2\ll_{D,c_1,\ldots,c_s} n q^{2s-3}.}\tag{D207.2}$$
   仅用初等版本即可取 $s\ge8$（实际 §6 还给初等改进）。不依赖全窗和互异。若另要求下标互异或仅保留一部分元组，非负重数单调性使上界仍成立。

下文处理 q 足够大；有界 q 的积分与极大值可直接放宽常数。对单块可减去 $P_0+i(P_1-P_0)$，这只引起整剪切 $\gamma\mapsto\gamma+(P_1-P_0)\theta$ 和模一因子。于是可假设 $P_0=0$、斜率 $A_i=P_{i+1}-P_i\in[0,Dq]$，且 $A_{i+1}-A_i\ge1$。§6 恢复各块的原始斜率。

## 1. 初等的两种差长比较及大值所遇细格数

对 $1\le h<q$ 记 $B_h=q^{-1}\sum_{i<q-h}e(\theta(P_{i+h}-P_i))$。其频率范围长至多 $Dhq$，相邻频率间距至少 h。于是 $\int|B_h|^2\le1/q$。对任意 $h,r$，还有

$$\int |B_h B_r|^2\ll_D q^{-2}(1+rq/h).\tag{3}$$

确实，两频率之和给定时，第一种频率限制在长 $Drq$ 的区间中，至多 $1+Drq/h$ 个选择，第二个随之唯一。用此最大重数乘总对数再除 $q^4$ 即得。

取 $0<\tau\le1$，$H=\lceil8\tau^{-2}\rceil$。若 $H>q$，所求极大值尾界由测度至多 1 成立。否则对 $M>\tau$ 有

$$H^{-1}\sum_{r=1}^{H-1}|B_r|\gg\tau^2,\qquad q^{-1}\sum_{h=1}^{q-1}|B_h|\gg\tau^2.$$

第一式：将指数项零延拓，先对 H 个相邻移位求和，再对至多 $q+H-1$ 个起点用 Cauchy，展开得 $|F|^2\le 2/H+(4/H)\sum_{r<H,r>0}|B_r|$。第二式直接展开 $|F|^2\le1/q+(2/q)\sum_h|B_h|$。两式相乘，在 $L^2(d\theta)$ 用三角不等式和 (3)，利用 $q^{-1}\sum_{h<q}\sqrt{q/h}\le2$，得

$$\tau^4|\{M>\tau\}|^{1/2}\ll_D q^{-1}\sqrt H.$$

这给 $q^{-2}\tau^{-10}$。另 $\int |F(\theta,\gamma)|^2d\gamma=1/q$，故

$$|\{|F|>\tau\}|\ll_D q^{-3}\tau^{-12}.\tag{4}$$

分层积分给 $t>12$ 的初等界。以下仅需要 (4) 中 $\tau^{-1}$ 的某个固定幂。

记 $E=\{|F|>\tau\}$。按 $\theta,\gamma$ 分割为边长 $1/q^2,1/q$ 的标准格。因剪切后 $|\partial_\theta F|\le2\pi Dq^2,|\partial_\gamma F|\le2\pi q$，每个遇 E 的格中至少 $\gg_D\tau^2/q^3$ 的面积有 $|F|>\tau/2$（见证点任选，向两维较长侧伸展）。由 (4)，遇 E 的格数

$$\le C_D\tau^{-14}.\tag{5}$$

## 2. 局部六阶界：任意系数、任意长至多 $1/q$ 的 $\theta$ 弧

对任意复 $b_i$ 和长 $\le1/q$ 的弧 J，

$$\int_J\int_{\mathbb T}\left|q^{-1}\sum_{i<q}b_i e(\theta P_i+\gamma i)\right|^6d\gamma d\theta\ll_D q^{-3}\left(q^{-1}\sum |b_i|^2\right)^3.\tag{6}$$

**几何计数。** 给定整数 m 和实数 y，满足 $i+j+k=m$、$|P_i+P_j+P_k-y|\le q$ 的有序三元组至多 $O_D(q)$ 个。将 $P_i-i^2/2$ 分段线性插值，因二阶差非负而凸，两端沿最后相邻段的斜率线性延拓。加回 $x^2/2$ 得 $p(x)$。在 $[-2,q+2]$ 上 Lipschitz 常数 $O_D(q)$。令 $G(x,z)=p(x)+p(z)+p(m-x-z)$，则 $G-(x^2+z^2)/2$ 凸，G 强凸、趋于无穷，取唯一极小点 o。在每个 $(i,j)$ 周围放边长 1 的单位正方形，内部不交，且整个正方形满足 $|G-y|\le C_D q$。沿从 o 出发的任一单位方向，半径 $0\le r_1\le r_2$ 的函数值增量至少 $(r_2^2-r_1^2)/2$：减去半径平方的一半后是凸函数且在 0 的右导数非负。因此该值带沿射线的 $\int r\,dr$ 至多 $2C_Dq$，积分角度即得计数。

**积分。** 可把 J 平移至以 0 为心（吸收入系数）。以常数倍 $q^{-2}|\sum_{j<q}e(j\theta)|^2$ 控制其指示，核 Fourier 系数模至多 $1/q$ 且支撑 $|h|<q$。展开六次方，$\gamma$ 积分要求两个三元组秩和相等，核要求纵坐标和差小于 q。每个三元组最多有 $O_D(q)$ 个伙伴，用 $2|uv|\le|u|^2+|v|^2$，得 $O_D(q^{-6}(\sum|b_i|^2)^3)$，即 (6)。没有对 b 作光滑或非负假设。

## 3. 短块六阶输入与采样

外部输入：A. Cushman、C. Demeter、S. Wu，[Near optimal three-fold additive energy bound for points on convex curves，arXiv:2608.12316v3，Theorem 1.1](https://arxiv.org/html/2608.12316v3#S1.Thmtheorem1)。对每个 $\eta>0$、任意有限实集 X、任意严格凸实函数 p，图上有序三重和等式解数 $J_3(\{(x,p(x)):x\in X\})\le C_\eta |X|^{3+\eta}$，常数独立于 p。这里 §2 的强凸延拓即给严格凸函数。此处使用论文定理，未自行复核全文。由二维正交，任意长度 m 的连续块 I 和模不超过 1 的系数有

$$\iint\left|m^{-1}\sum_{i\in I} b_i e(\theta P_i+\gamma i)\right|^6\ll_\eta m^{-3+\eta}.\tag{7}$$

对任意 $1\le R\le q/2$，把秩分成长度 $R\le m_I<2R$ 的连续块（最后不足 R 项并入前块）。$i_I$ 为块首，$a_I=A_{i_I}$，$D_I=1+ (\max_{i,i+1\in I} A_i-a_I)/R$；下文 R 至少为 2。则

$$\sum_I(m_I/q)D_I\le1+2D,\qquad a_{I'}-a_I\ge R\quad(I'\text{ 在 I 之后}).\tag{8}$$

对一批样点 $(\theta_g,\gamma_g)$，若任两点之差 $(x,y)$ 满足

$$\|x\|>R^{-2}\quad\text{或}\quad\|y+a_Ix\|>R^{-1},\tag{9}$$

则 (7) 左侧被积函数在这些样点的值之和至多 $O_\eta(D_I R^\eta)$。事实上以 $(\theta,\gamma+a_I\theta)$ 为新坐标，去除块首相位，次数分别为 $O(D_I R^2),O(R)$，用到 $|P_i-P_{i_I}-a_I(i-i_I)|\le 2D_I R^2$。将多项式立方后在样点周围放边长 $c/(D_I R^2),c/R$ 的不交矩形。对每个方向依次用 $|f(x)|^2\le2|J|^{-1}\int_J |f|^2+2|J|\int_J|f'|^2$，求和后以 Parseval 估两个一阶及混合导数，得 $O(D_I R^3)$ 倍全圆平方积分。代入 (7) 即得。此处 b 可随块和幂次变化，但在同块对所有 g 相同。

## 4. 选物理格的尺度，控制短块样点重合

固定 $0<\epsilon<1$，证 $|E|\ll_{D,\epsilon}q^{-3}\tau^{-6-\epsilon}$。只需 $0<\tau\le1/2$，更大阈值用 $1/2$，$|E|=0$ 无事。取整数 $N\ge 100/\epsilon$，$H=\lceil\tau^{-40}\rceil$。若 $q<2H^N$，直接对全块用 (7) 及 Chebyshev，取 $\eta>0$ 足够小使 $41N\eta<\epsilon/2$ 即够。下设 $q\ge2H^N$。在 $R=1,H,\ldots,H^N$ 各层，用长 $1/(qR),1/R$ 的 $\theta,\gamma$ 半开格分割圆环面。各层嵌套。每格均比 §1 的细格大，故每层遇 E 的格数至多 $4C_D\tau^{-14}$，不要求 R 整除 q。

对 $R>1$ 称格 g 为保留格，当 $|E\cap g|>0$ 且至少为其父格中 E 质量的 $\tau^{\epsilon/2}$ 倍。每个父格至多有 $\tau^{-\epsilon/2}$ 个保留子格。**某一层的保留格承载至少一半 E。** 否则以 E 归一化为概率空间，每层落在非保留格的概率超过一半，各层子父质量比的负对数期望总和至少 $N\epsilon\log(1/\tau)/4$。乘积望远镜给该和不超过末层概率分布的熵，至多 $\log(4C_D\tau^{-14})$。对充分小的 $\tau$（阈值仅依赖 D）矛盾。其余固定有下界的 $\tau$ 用 (4) 即够。固定该层 R，取所有保留格的左下角为样点 g，个数 $P\ll_D\tau^{-14}$。

对 §3 的每个短块 I 考察这些样点在 (9) 中的距离。对一对 g、g'，称其为邻近对若

$$\|x\|\le H/(qR),\qquad\|y\|\le (D+2)H/R.$$

每点至多 $C_D\tau^{-\epsilon/2}$ 个邻近点，因为这只涉及 $O_D(1)$ 个父格。其余称为远对。若固定远对在块 I 违反 (9)，则 $\|x\|\le R^{-2}$ 且 $\|x\|>H/(qR)$（否则 $|a_I|\le Dq$ 强迫邻近）。写 $x$ 为近零代表，$a_I\in[0,Dq]$ 间距至少 R，所以满足 $\|y+a_I x\|\le1/R$ 的块数至多

$$O_D\big((1+q|x|)(1+1/(R^2|x|))\big).$$

这是按所遇整数个数乘每个整数允许的斜率区间内点数。按 $m_I/q$ 加权，该对违反 (9) 的块总权

$$\ll_D R/q+R|x|+1/(qR|x|)+1/R\ll_D1/H,$$

最后用 $R\ge H$，及此时 $R/q<1/H$（由 $H/(qR)<R^{-2}$）。删掉有任一远对违反 (9) 的块，删块总权 $O_D(P^2/H)$。在每个余块把违反 (9) 者连边，最大度 $O_D(\tau^{-\epsilon/2})$，贪心着色后按颜色用 §3 的采样。对删块只用被积函数 $\le1$，得到对任意共同短块系数 $|b_i|\le1$，

$$\sum_g\sum_I\frac{m_I}{q}\left|\frac1{m_I}\sum_{i\in I} b_i e(\theta_g P_i+\gamma_g i)\right|^6
\ll_{D,\eta} \tau^{-\epsilon/2}R^\eta + P^3/H.\tag{10a}$$

**修正删块损失。** 这里若只用 (10a) 的 $P^3/H$，按 $P\ll_D\tau^{-14}$ 仍可能亏 $\tau^{-2}$。不必把涉及一对冲突的整个块都删去：每个 I 仅删去该块内参与冲突远对的**两个端点**，每个被删的 $(I,g)$ 以 1 计。故总权损失至多远对逐对计费的两倍，即 $O_D(P^2/H)$；余下样点仍满足同一着色界。于是实际使用

$$\boxed{\sum_g\sum_I\frac{m_I}{q}\left|\frac1{m_I}\sum_{i\in I} b_i e(\theta_g P_i+\gamma_g i)\right|^6\ll_{D,\epsilon}\tau^{-\epsilon}.}\tag{10}$$

这里 $R^\eta\le H^{N\eta}\le\tau^{-41N\eta}$，且 (8) 吸收 $D_I$。没有要求每一块的增量极差均为 $O_D(R)$。

## 5. 将短块采样传回每个物理格

格 g 内写 $\Delta=(\theta-\theta_g,\gamma-\gamma_g)$，$U=Dq(2R)\Delta_1, V=2R\Delta_2$，故 $|U|\le2D,|V|\le2$。每个 $i\in I$ 置 $x_i=(P_i-P_{i_I})/(2DqR),\ y_i=(i-i_I)/(2R)$，都在 $[0,1]$。记 $b_{Ig}^{j,k}$ 为 (10) 中取 $b_i=x_i^j y_i^k$ 时的块内复均值。插入同一块内另一个指标 l 的均值，得到恒等式

$$F(\theta,\gamma)=\frac1q\sum_{I}\sum_{l\in I}e(\Delta_1P_l+\Delta_2 l)\,\frac1{m_I}\sum_{i\in I} e(\theta_g P_i+\gamma_g i)\,e\big(Ux_i+Vy_i-Ux_l-Vy_l\big).$$

因为最后一个相位恰是 $\Delta_1(P_i-P_l)+\Delta_2(i-l)$。将末因子的四个指数分别泰勒展开。每个 $(j,k,j',k')$ 项除一个格内有界标量外，正是 (6) 的和，其中第 l 个系数为 $b_{Ig}^{j,k}x_l^{j'}y_l^{k'}$。标量的上确界对全部四元组求和至多 $\exp(8\pi(D+1))$。对每个四元组用 (6)（格的 $\theta$ 长度至多 $1/q$，$\gamma$ 可放宽为全圆）和 Jensen，得到所有保留格合计六阶积分至多

$$C_D q^{-3}\sum_g\left(\sum_I\frac{m_I}q|b_{Ig}^{j,k}|^2\right)^3\le C_D q^{-3}\sum_g\sum_I\frac{m_I}q|b_{Ig}^{j,k}|^6\ll_{D,\epsilon}q^{-3}\tau^{-\epsilon}.$$

这是去掉标量后的估计。对格的不交并使用 $L^6$ 三角不等式后再按上述标量总和合并，得 $\tau^6|E|/2\ll_{D,\epsilon}q^{-3}\tau^{-\epsilon}$，证毕。取 $0<\epsilon<t-6$ 分层积分。最后一维 Bernstein 给 $\sup_\gamma |\partial_\gamma F|\le2\pi q M(\theta)$，每个非零最大值附近长 $\gg1/q$ 的弧上 $|F|\ge M/2$，故 $\int M^t\ll_t q\iint|F|^t$，即 (D207.1)。

## 6. 跨块总重数：小秩差用 Hausdorff–Young

记块为 B，$N_B(g,l)$ 计块内二元组重数。$q=1$ 时 $l=0$ 全被排除，以下 $q\ge2$。先固定 $1\le L\ll_c q$ 二进，带 $L\le |l|<2L$。设 $F_B$ 用原始 $P_i$，$G_B(\theta,\gamma)=\prod_{j=1}^s F_B(c_j\theta,c_j\gamma)$，则其 Fourier 系数为 $q^{-s}N_B(g,l)$。乘非零整数保持圆概率测度，逐因子 Hölder 和 (D207.1) 给

$$\int_\gamma |G_B|^{2/s}\le1/q,\qquad \iint |G_B|^{(2s-1)/s}\ll_{D,c}q^{-3}$$

第二式用 $2s-1>6$。对固定 $\theta$ 在 $\gamma$ 上 Hausdorff–Young，后对带上至多 $O(L)$ 个 l 用 Cauchy，再对 $\theta$ 积分 Parseval，得

$$q^{-2s}\sum_{g,\ L\le|l|<2L}N_B(g,l)^2\ll L^{1/2}\int_\theta\left(\int_\gamma |G_B|^{4/3}\right)^{3/2}.$$

由 $4/3=(2/s)/3+2((2s-1)/s)/3$，右边至多

$$L^{1/2}q^{-1/2}\iint |G_B|^{(2s-1)/s}\ll_{D,c}(L/q)^{1/2}q^{-3}.\tag{11}$$

注意 $2/s<1$ 时只对幂的积分做 Hölder，不用拟范数的三角不等式。

恢复各块首增量 $a_B$。因 $\sum c_j=0$，$|g-a_Bl|\le C_c Dq^2$。不同块的首增量按原秩至少相隔 q，故给定 $g,l$ 命中块数至多 $1+O_{D,c}(q/|l|)\ll_{D,c}q/L$。再计带内 l 的个数，给定 g 可贡献的 $(B,l)$ 对至多 $O_{D,c}(q)$。所有块数至多 $(n+1)/q$。对固定 g 用 Cauchy，后求和并用 (11)，得

$$\sum_g\left(\sum_{B,\ L\le |l|<2L}N_B(g,l)\right)^2\ll_{D,c} n q^{2s-3}(L/q)^{1/2}.$$

对各带取平方根后用 $\ell^2_g$ 三角不等式，$\sum_{L\ll_c q}(L/q)^{1/4}=O_c(1)$，故无对数损失。这证明 (D207.2)。$l=0$ 时首增量定位失效，确未计入。

**不依赖外部定理的范围。** 单用 §1，(11) 在 $2s-1>12$ 即 $s\ge7$ 时亦成立，已包含所问 $s\ge8$。另可直接改进初等联合尾：对 $E_\tau=\{M>\tau\}$，§1 的短差判据和 (3) 给

$$\int_{E_\tau}|B_h|^2\ll_D \tau^{-4}q^{-2}(1+Hq/h).$$

从 $|F|^2=q^{-1}+q^{-1}\sum_{h\ne0}B_he(h\gamma)$（负 h 用共轭）删掉 $|h|\le c\tau^2q$，在 $|F|>\tau$ 处所删部分至多 $\tau^2/2$，假定 $q\ge 10\tau^{-2}$，$c=1/10$。对余项平方在 $E_\tau\times\mathbb T$ 用 $\gamma$ 正交，得

$$|\{|F|>\tau\}|\ll_D \tau^{-4} q^{-2}\sum_{h>c\tau^2q}\int_{E_\tau}|B_h|^2\ll_D q^{-3}\tau^{-10}\log(2/\tau).$$

若 $q<10\tau^{-2}$，该式平凡。故初等法也给所有 $t>10$，进而 $s\ge6$。加强到 $t>6,s\ge4$ 用了 §3–5 的外部输入及局部化，不能只将 (7) 的 $q^\eta$ 置为常数。

## 7. 边界与下一核验点

本阶段最需非作者核验的是 §4–5 的独立去损失步骤：一处是选层后对每个短块仅按冲突远对删两个端点，另一处是用同块另一个指标插入均值，把局部系数放回 q 点图以应用 (6)。本稿没有使用跨块 $l=0$ 的任何估计，也没有推出 #357 的次线性上界。$s=3$ 时 (11) 需临界六阶附近的新输入，当前证明未覆盖。
