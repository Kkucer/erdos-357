# H 与 2H 的混合四阶矩：平均下降及模 3 修正

## [已有严格数学证明] 主结论

沿用 [局部频谱](prefix_spectrum.md)。可先截取任意连续步长段，平移首前缀为 0。以下假定步长在 $[\lambda n,n]$ 内严格递增，$\lambda>0$ 固定，正差唯一。若原题有 $m\ge\delta n$ 的反例，取最后一半即可满足此假设。写 $p=\sum_i1/a_i$。记 $E_H(\alpha)$ 为实际频率 $\alpha$ 的局部能量（旧文的 $E_H(k)$ 在此写为 $E_H(k/H)$），$C_H(\alpha)=E_H(\alpha)-(m+1)/H$。

固定 $0<\epsilon<1/2$，在 $n^{1+\epsilon}\le X=2^s\le n^{2-\epsilon}$ 内除 $o(\log n)$ 个 s 外，令 $u=E_X(1/2),v=E_X(1/3)$。下列平均均对整数 $X\le H<2X$ 等权，频率 $k/H$ 共用，包含零频。记
$$M_{ij}(H)=\sum_{k=0}^{H-1}C_{iH}(k/H)C_{jH}(k/H),\qquad i,j\in\{1,2\}.$$
则
$$\begin{aligned}
\overline M_{11}&=2p/3+p^2/3+o(1),\\
\overline M_{12}&=5p/12+7p^2/12+u^2/12+o(1),\\
\overline M_{22}&=p/3+2p^2/3+u^2/6+v^2/24+o(1).
\end{aligned}\tag{1}$$
所以写 $A_H(k)=E_H(k/H)-E_{2H}(k/H)$，有
$$\boxed{\frac1X\sum_{H=X}^{2X-1}\sum_{k=0}^{H-1}\left(A_H(k)-\frac{m+1}{2H}\right)^2=\frac{p(1-p)}6+\frac{v^2}{24}+o(1).}\tag{2}$$
零频在 (2) 中可删。前文互补差扣除项的同一平均为 $p(1-p)/3+o(1)$。此处为去掉对角后的下降；不允许把原下降的平方和直接代入。

### 1. 差值在中间尺度的总密度

写 $I(d)$ 为正差指示，偶延拓至负数，$I(0)=0$。对 $y\ge0$，按右端点计窗口，上界按左端第一步计，得
$$py-O_\lambda(n+(y/n)^2)\le\sum_{1\le d\le y}I(d)\le py.$$
确实右端 i 可用 $\min(i,\lfloor y/a_i\rfloor)$ 个窗口，整部损失至多 m，边界截断仅在 $i<y/(\lambda n)$ 时发生。左端第一步为 $a_i$ 则长 t 窗至少为 $ta_i$。故 $X^{-1}\sum_d I(d)\delta_{d/X}$ 在有界区间上与 $p\,dx$ 弱差趋零，一致适用于上述所有 X，$C_H(0)=p+o(1)$，$p\le1+o(1)$。

### 2. 不假设剩余类随机：在大多数尺度上得到平坦极限

对 $\alpha=1/2,1/3$，记 $V_h(z)=\sum_{z\le S_i<z+h}e(\alpha S_i)$，$e(x)=\exp(2\pi i x)$。$E_h=\|V_h/h\|_{\ell^2(\mathbb Z)}^2$ 一致有界（$E_h(\alpha)\le E_h(0)\le1+(m+1)/h$）。由 [半窗差公式](prefix_spectrum.md)（配方对任意实频率成立），
$$\|V_h(\cdot+h)-V_h\|_2^2/(4h^2)=E_h-E_{2h}.$$
任意固定整数 $b\ge0$，取 $h=X/2^b$，随 s 求和望远镜有界。对任意固定有限组 b 和两个频率，除 $o(\log n)$ 个 s 外上述下降一致为 $o(1)$（例如阈值 $(\log n)^{-1/3}$）。对角化令允许的 b 缓慢增长，仍只丢 $o(\log n)$ 个 s。下称保留的 X 为好尺度。

对每个固定正整数 a，将 $V_{ah}/(ah)$ 写成 a 个平移 $V_h/h$ 的均值。相邻平移的范数差趋零，故 $E_{ah}=E_h+o(1)$。取 $a=2^b$ 再比较得 $E_{rX}=E_X+o(1)$ 对每个固定正二进有理数 r 成立。

考虑有符号偶测度 $\mu_\alpha=X^{-1}\sum_d I(d)\cos(2\pi\alpha d)\delta_{d/X}$。沿任意好尺度子列再抽子列使 $p,u,v$ 收敛，并在紧区间上取弱极限（变差被格点测度控制，极限有界密度）。三角核积分
$$\int(r-|x|)_+d\mu_\alpha(x)=r^2 C_{rX}(\alpha)$$
在正二进有理 r 上趋于 $r^2\lim E_X(\alpha)$。由连续性延至所有正 r；在 r 上取二阶分布导数并用偶性，知极限为 $\lim E_X(\alpha)\,dx$。此步单独不能推出模 3 正负类分别均匀。

**平移三角核同时处理正弦。** 直接换为复测度 $\nu_\alpha=X^{-1}\sum_d I(d)e(\alpha d)\delta_{d/X}$，$r=2^{-b}$，$h=rX$。任意固定整数 a，
$$\int(r-|x-ar|)_+d\nu_\alpha=X^{-2}\sum_z V_h(z+ah)\overline{V_h(z)}-X^{-2}(m+1)(h-|ah|)_+.$$
右边由平移范数估计及 Cauchy 为 $r^2 E_X(\alpha)+o(1)$，即与常密度 $E_X(\alpha)$ 的积分一致。各网格上的帽函数线性组合可一致逼近任意紧支撑连续函数（分段线性插值），故复测度本身亦有该极限。模 $l=1,2,3$ 的各剩余类由有限傅里叶反演得到常密度 $b_{l,r}$，满足
$$l\sum_{r=0}^{l-1} b_{l,r}^2=\begin{cases}p^2&l=1,\\p^2+u^2&l=2,\\p^2+2v^2&l=3.\end{cases}$$
此处以 p,u,v 代表相应子列极限，模 3 另一频率为共轭。下文沿任意收敛子列计算，返回原列即得一致 $o(1)$。

### 3. 同网格混合矩的求和次序

令 $f_i(x)=(i-|x|)_+/i^2$，$K_{ij}(l)=\int f_i(x)f_j(x-l)dx$。由正交性（第二个实数因子取共轭），有精确式
$$M_{ij}(H)=\frac1H\sum_{l\in\mathbb Z}\sum_{d-e=lH}I(d)I(e) f_i(d/H)f_j(e/H).$$
$l=0$ 项用 $I^2=I$ 及第 1 节得 $pK_{ij}(0)+o(1)$。正负 l 对称，只需 $1\le l<i+j$。固定正 l，先对 H 平均，令 $x=d/X,y=e/X,h=(x-y)/l$。只余 $d\equiv e\pmod l$，对应项为
$$X^{-2}\sum_{d\equiv e\bmod l} I(d)I(e)\,1_{1\le h<2}\, h^{-1}f_i(x/h)f_j(y/h),$$
其中区间外权重定义为零。各类测度的乘积弱收敛，边界两直线零测；不需要同一 H 内的差值独立。换元 $(x,y)=(hz,h(z-l))$，雅可比绝对值为 $lh$，故极限恰为 $l\sum_r b_{l,r}^2 K_{ij}(l)$。分段积分给

|ij|0|1|2|3|
|---|---|---|---|---|
|11|2/3|1/6|0|0|
|12|5/12|1/4|1/24|0|
|22|1/3|23/96|1/12|1/96|

代入即得 (1)、(2)。尤其 $K_{11}(2)-2K_{12}(2)+K_{22}(2)=0$。互补差公式由 $\overline M_{11}$ 扣掉 $p^2$ 后对照 [单尺度恒等式](prefix_spectrum.md) 得到。

### 4. [研究路线失败] 直接将每尺度的常数下界累加

若 $p$ 与 0、1 都保持正距离，(2) 确有常量下界，但它按每个 H 的完整网格求和，且扣除对角。固定频率的二进下降预算约束的是未扣对角的量，不同 H 还引入新频率。精确地 $\sum_{k=0}^{H-1}(C_H-C_{2H})(k/H)=-I(H)/2$（只有 $\pm H$ 折回零），故
$$\sum_k A_H(k)^2=M_{11}-2M_{12}+M_{22}+\frac{(m+1)^2}{4H}-\frac{m+1}{2H}I(H).$$
在正密度中间尺度，对角平方项发散。即使取完整网格的初始未中心化预算，也有 $(m+1)^2/H$ 量级，不能从 (2) 推出违反容量。另由 $0\le v\le p+o(1)$ 及模 3 的零类密度 $(p+2v)/3\le1/3$，有 $v\le(1-p)/2+o(1)$；右侧常数本身与非负性相容。

### 5. [已有严格数学证明] 固定初始网格：任意固定层数的累计界

令 q 为固定正整数，$g_q=f_q-f_{2q}=q^{-1}g_1(\cdot/q)$，$K_q(l)=\int g_q(x)g_q(x-l)dx$，$K_q(0)=1/(6q)$。写
$$T_q(H)=\sum_{k=0}^{H-1}|C_{qH}(k/H)-C_{2qH}(k/H)|^2,\quad W_b=\sum_{1\le a<b,(a,b)=1} E_X(a/b)^2\quad(b\ge2).$$
对所有固定 q 可同时选好尺度（第 2 节对有限多个有理频率再对角化）。定义
$$R_q(b)=\sum_{j\in\mathbb Z} K_q(jb)=\int_0^b\left(\sum_{j\in\mathbb Z}g_q(x+jb)\right)^2dx.$$
则有
$$\boxed{\overline T_q=\frac{p(1-p)-\sum_{2\le b<4q}W_b}{6q}+\sum_{2\le b<4q}W_b R_q(b)+o(1).}$$
证明：第 3 节以 $g_q$ 替代两个核。非零移位 l 的系数由模 $|l|$ 的 Parseval 为 $p^2+\sum_{b\mid l,b\ge2}W_b+o(1)$。零移位系数是 p；按分母重排即得，因为 $R_q(1)=0$。事实上当 $b\mid q$ 时，$f_q$ 是两个长 q 的归一化区间指示（其中一个反射）的卷积，其 b 周期化恒为 $1/b$，$f_{2q}$ 亦然。$b\ge4q$ 时无重叠，$R_q(b)=K_q(0)$。

对任意固定 B，取 $L=\operatorname{lcm}(1,\ldots,B)$，模 L 各类极限密度在 $[0,1/L]$，和为 p，故由 Parseval
$$p^2+\sum_{2\le b\le B}W_b\le p+o(1).$$
此外 $R_q(b)\le 2/q$：对任意平移的步长 b 格点，矩形求和与 $b^{-1}\int g_q=0$ 的误差至多 $\operatorname{Var}(g_q)\le3/q$，而周期化的 $L^1$ 范数至多 $\int |g_q|$。这里 $g_1$ 在 $|x|\le1$ 为 $1/2-3|x|/4$，在 $1\le|x|\le2$ 为 $-(2-|x|)/4$，正部积分 $1/3$，故绝对积分 $2/3$。于是
$$0\le\overline T_q\le 2p(1-p)/q+o(1),\qquad \sum_{s=0}^{J-1}\overline T_{2^s}\le4p(1-p)+o_J(1)$$
对每个固定 J 成立。故即使剔除对角再固定初始网格，带平均也不会逐层保留常量。不能据此对 $J\asymp\log n$ 交换极限。

更精确地，沿好尺度子列使 p 和各固定 $W_b$ 收敛，以原符号记极限，则
$$\lim_{q\to\infty}q\lim_{n\to\infty}\overline T_q=(p(1-p)-\sum_{b\ge2}W_b)/6.$$
因为固定 b 时 $R_q(b)\le9b/q^2$，而 $qR_q(b)\le2$，可用可和支配。此式区分了固定有理频率所解释的方差与余量。

### 6. [已有严格数学证明] 剩余方差为零的刚性与后半区间排除

沿好尺度子列再取极限 $c_\alpha=\lim E_X(\alpha)$（所有 $\alpha\in\mathbb Q/\mathbb Z$）。$c_0=p$，$0\le c_\alpha\le p$。任取固定 L，由模 L 的零类密度至多 $1/L$，反演给 $\sum_{a=0}^{L-1} c_{a/L}\le1$。取阶乘 L，由非负性知 $\sum_\alpha c_\alpha\le1$。因而
$$D=p(1-p)-\sum_{b\ge2} W_b=p(1-\sum_\alpha c_\alpha)+\sum_\alpha c_\alpha(p-c_\alpha)\ge0.$$
若 $D=0,p>0$，则每个非零系数都等于 p，总和为 1。令 $G=\{\alpha:c_\alpha=p\}$。这是子群：以 $X^{-1}I(d)(1-|d|/X)_+$ 作权，$|1-e(\alpha d)|^2$ 的加权和为 $2(C_X(0)-C_X(\alpha))$，对 G 内频率趋零。由三角不等式及平方和界，两个这样的频率之差仍在 G。故 $G=\{a/r:0\le a<r\}$，$r=1/p$ 为正整数。模 r 零类密度为 $1/r=p$，故在每个固定 $[1,AX]$ 上，差值集合与 r 的倍数集合的对称差仅 $o(X)$。

**从差值转回步长。** 设 $T=\lfloor X/(2n)\rfloor\to\infty$，$T=o(n)$。对每个 $i\le m-T$ 且 $r\nmid a_i$，以及每个 $1\le j\le T$，$S_{i+j}-S_i$ 与 $S_{i+j}-S_{i-1}$ 至少一个不被 r 整除，且均不超过 X。按正差唯一性，每个坏差最多被选两次（其左端点只有两种角色）。故这样的 i 有 $o(X)/T=o(n)$ 个，末尾 T 个亦可舍。若 $a_i\in[\lambda n,n]$，则严格递增性给
$$p\le\limsup_n\sum_{\lambda n\le a\le n,\ r\mid a}1/a=\log(1/\lambda)/r.$$
因此 $\lambda>1/e$ 时与 $p=1/r$ 矛盾。特别地任一假想正密度反例可按步长二进区间截取正密度段（先丢掉 $a_i<\delta n/2$，余下仅有限段），重设上界后取 $\lambda=1/2$。这时 **必有 $D>0$**，固定网格的迭代极限严格为正，但衰减 $1/q$ 仍可求和。不能由此排除反例。

另外当 $p>0$，记 $k=\lfloor1/p\rfloor,t=1-kp$，则 $D\ge t(p-t)$：在 $[0,p]$ 内总量至多 1 的数列，平方和至多 $kp^2+t^2$（有限截断中把两项向边界挪动直到至多一项在内部，再取极限）。这对 $1/p$ 非整数给出显式下界。

### 7. [已有严格数学证明] 移动频率也不能用尽方差

仍沿第 6 节子列，取任意有限或可数个随 n 变化的实际频率 $\theta_j$，满足 $X\|\theta_i-\theta_j\|\to\infty$（不同 j）及 $X\|\theta_j-a/b\|\to\infty$（每个固定有理频率）。抽子列令 $z_j=\lim E_X(\theta_j)$。则
$$\sum_j z_j+\sum_\alpha c_\alpha\le1,\qquad \sum_j z_j^2\le (1-\kappa_p)D\quad(p>0)$$
其中 $\kappa_p>0$ 只依赖 p。这里的频率分离条件避免把宽度 $1/X$ 内的同一峰重复计数。距某固定有理频率 $\alpha$ 仅 $O(1/X)$ 的情形，若 $X(\theta-\alpha)\to t$（模 1 取近零代表），第 2 节复测度给 $\lim E_X(\theta)=c_\alpha(\sin(\pi t)/(\pi t))^2$，零处取连续值。

证明第一式：任选有限个目标频率 $\beta_1,\ldots,\beta_J$（包括所选有理频率）。抽子列使每个 $h\in\mathbb Z^J$ 的 $X\|h\cdot\beta\|$ 均有扩展极限。令 $\Gamma$ 为 $\mathbb Z^J$ 模去该极限有限的子群。各目标对应不同元素。**近碰撞不能在 X 上当成完全重合**。改取 $Y=X/2^{b_n}$，让 $b_n\to\infty$ 足够慢，使 $Y/n\to\infty$ 且所有原来趋于无穷的量改乘 Y 后仍趋于无穷（可数对角化）。原有有限极限则全变成零。由半窗单调性 $E_Y\ge E_X$。

再抽子列使 $C_Y(h\cdot\beta)$ 都有极限 $c(h)$，它非负且只依赖 $\Gamma$ 中的类（相位误差一致为 $o(1)$）。把 I 换成恒 1 包括零点时，对应极限为 $1_{h=0\text{ in }\Gamma}$，由归一化 Fejér 核公式。故对任意有限非空 $F\subset\Gamma$，取各元素代表，用 $I\le1$ 对三角权乘 $|\sum_{h\in F}e(d h\cdot\beta)|^2$ 求和取极限，得
$$\sum_{g\in\Gamma} c(g)\,|F\cap(F+g)|/|F|\le1.$$
由有限生成阿贝尔群结构定理，取有限扭部分乘自由部分的大立方体，任意固定 g 的交叠比例趋于 1。非负性给全部目标极限之和至多 1。任取有限子集即得第一式。

令 $K=\lceil 2/p\rceil$。每个移动频率的 $0,\theta_j,\ldots,K\theta_j$ 两两分离，否则违反与固定有理数的分离（有限多个分母至多 K 的有理数）。同一总和界适用。由 $|1-e(kx)|\le k|1-e(x)|$，$E_X(k\theta_j)\ge E_X(0)-k^2(E_X(0)-E_X(\theta_j))$。求和得
$$p-z_j\ge ((K+1)p-1)/\sum_{k=1}^K k^2=:p\kappa_p>0.$$
故 $\sum z_j^2\le(1-\kappa_p)p(1-\sum c_\alpha)\le(1-\kappa_p)D$。这只控制分离峰的极限值；大量趋零的小项仍可携带方差。

### 8. [已有严格数学证明] 整个频率邻域与小项的必要贡献

沿上述子列，固定 $R>0$。对任意固定有限组第 7 节的移动频率，
$$\limsup X\sum_j\int_{\|\alpha-\theta_j\|\le R/X}|C_X(\alpha)|^2d\alpha\le\tfrac23(1-\kappa_p)D.$$
取实现上极限的子列。取 $Y=X/2^{b_n}$ 缓慢缩小，使各分离条件在 Y 仍成立，抽子列使 $E_Y(\theta_j)\to z'_j$ 及所有固定有理频率的 Y 能量收敛。第 7 节总和与倍数论证只用尺度远大于 n、零频趋于 p 和二进单调性，故可在 Y 重用；有理频率极限至少为 $c_\alpha$。于是 $\sum_j(z'_j)^2\le(1-\kappa_p)D$。

第 2 节的复测度改用移动频率 $\theta_j$，仍在 X 缩放。取弱极限 $F_j(x)dx$。对任意固定二进网格 $r=2^{-b}$，平移帽函数的积分绝对值由 Cauchy 至多 $r^2 E_{rX}(\theta_j)+o(1)\le r^2 E_Y(\theta_j)+o(1)$。分段线性插值即得 $|F_j|\le z'_j$ 几乎处处。于是 $C_X(\theta_j+t/X)$ 逐点趋于 $(1-|x|)_+F_j(x)$ 的傅里叶变换（正号约定）。在 $[-R,R]$ 上有界收敛，再由实线 Plancherel 得积分至多 $2(z'_j)^2/3$。有理中心则由第 2 节得上界 $2c_\alpha^2/3$。

**推论。** 对 $[n/2,n]$ 的假想正密度合法段，任意固定 $\tau>0$，
$$\liminf X\int_{|C_X(\alpha)|<\tau}|C_X(\alpha)|^2d\alpha\ge\tfrac23\kappa_p D>0.$$
确实全圆积分乘 X 由 Parseval 与第 1 节趋于 $2p/3$。沿实现小项下极限的子列，从 $|C_X|\ge\tau$ 中依次选与已选中心缩放距离趋于无穷的新中心，允许再取子列。若不能继续，则某固定 R 的邻域最终覆盖该集合（否则最远距离可沿子列趋于无穷）。因 $C_X\ge-o(1)$，每个所选中心能量极限至少为 $\tau$，第 7 节有限目标总和证明对任意两两分离的中心适用，故选择至多 $1/\tau$ 次。再对每个有理数抽取缩放距离极限；有限距离者换成对应有理中心并增大固定 R，其余满足移动频率条件。合并上述两界即得。此处先固定阈值取极限，未给随 n 衰减的阈值速率。小项必须承担正比例，但仍未证明其超出容量。
### 9. 阈值边界与复核

[已有严格数学证明] $E_X\ge0$ 且积分为 $(m+1)/X$，故 $X\int_{|C_X|<t}|C_X|^2\le2t(m+1)$。因此第 8 节绝不能对 $t=o(1/n)$ 一致成立。反过来，取 $c=\kappa_p D/12$，则对每个固定 $\tau>0$，$c/n\le|C_X|<\tau$ 区域的缩放平方积分下极限至少为 $\kappa_p D/2$。在 $X=o(n^2)$ 时 $1/n=o(n/X)$，这还没有定位到对角尺度。

[已发现反例] 合法步长 $(1,2,4,5)$，前缀 $(0,1,3,7,12)$，十个正差为 $1,2,3,4,5,6,7,9,11,12$。$H=11$ 时第 4 节的中心化下降总和为 $-1/2$，故逐频率非负性在去对角后失效。

[计算实验支持] `python3 -B experiments/erdos357/mixed_spectrum_check.py` 用有理数分段积分复核第 3 节表格和 $1\le q\le16,1\le b\le4q$ 的周期化核上界及整除消失。穷举 $[1,12]$ 内四项合法列，对八个尺度共 2488 组检查整数折叠公式、对角修正，并独立用浮点余弦和核对三个混合矩。未将有限值用于推断渐近极限。

[已形式化验证] `lake env lean experiments/erdos357/MixedSpectrum.lean` 的 `cancellation`、`residual`、`multipleGap`、`smallMass` 验证模 2 抵消、方差不等式、倍数间隙及小项下界的代数步骤。公理输出仅 `propext, Classical.choice, Quot.sound`。未形式化弱收敛、频率选择、完整渐近结论或原题。本轮复查 [题面](https://www.erdosproblems.com/357) 和 [外部下界合并记录](https://github.com/1337isnot1337/solved-conjectures/pull/3087)，上述推导不依赖该下界。
